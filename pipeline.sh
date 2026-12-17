#!/usr/bin/env bash
#
# pipeline.sh — HLA typing from short reads, written out step by step in plain
# bash.
#
# This is a LEARNING script, not the deliverable. It runs the same tools, in the
# same order, with the same flags as rules/*.smk. One function here corresponds
# to one rule there.
#
# What bash does NOT give you, and why Snakemake replaces this file later:
#   * no dependency graph  (here: order is hard-coded by the order of calls)
#   * no resume            (here: faked with the `done_already` guard)
#   * no parallelism over samples, no cluster submission, no provenance
#
# Usage:
#   ./pipeline.sh all                  # resources, then every sample
#   ./pipeline.sh resources            # IMGT reference + bowtie2 index only
#   ./pipeline.sh optitype CI01        # one step, one sample (debugging)
#
# Inputs:  config/samples.ci.tsv -> one sample name per line (header: sample)
#          $FASTQ_DIR/<sample>_R{1,2}.fastq.gz
# Outputs: results/<step>/<sample>/...

set -euo pipefail

# Numeric parsing and byte ordering must not depend on the machine's locale. In a
# comma-decimal locale (e.g. tr_TR) `sort -g` reads "0.96869" as 0 and every row
# ties, which silently corrupts any "pick the largest value" step.
export LC_ALL=C

# ------------------------------------------------------------------------------
# Config. In the Snakemake version every value below lives in config/config.yaml
# (or a profile's configfile) and is read as config["..."]; nothing here may be
# hard-coded inside a rule.
# ------------------------------------------------------------------------------
THREADS=${THREADS:-4}
SAMPLES_TSV=${SAMPLES_TSV:-config/samples.ci.tsv}
FASTQ_DIR=${FASTQ_DIR:-data/ci}
RESULTS=${RESULTS:-results}
LOGS=${LOGS:-logs}

# IPD-IMGT/HLA release. Pin it: allele names and the number of known alleles
# change with every release, so a typing result is only interpretable next to
# the release it was called against.
IMGT_RELEASE=${IMGT_RELEASE:-3.66.0}

HLA_FASTA=${HLA_FASTA:-resources/hla/hla_gen.fasta}
HLA_INDEX=${HLA_INDEX:-resources/hla/hla_gen}

# OptiType's ILP solver. cbc is the open one; glpk also works and is slower.
OPTITYPE_SOLVER=${OPTITYPE_SOLVER:-cbc}

# ClinPGx HLA risk-allele annotations and the evidence levels to flag.
# 1A is "guideline-level"; widening this to 1B/2A raises recall and lowers the
# certainty of each flag, which is a clinical decision and so lives in config.
PGX_ANNOTATIONS=${PGX_ANNOTATIONS:-data/clinpgx/hla_summary_annotations.tsv}
PGX_LEVELS=${PGX_LEVELS:-1A}

# HLA-HD is installed by hand (registration required), so it is off by default.
RUN_HLAHD=${RUN_HLAHD:-false}
HLAHD_DIR=${HLAHD_DIR:-resources/hlahd.1.7.1}
HLAHD_DICT=${HLAHD_DICT:-resources/hlahd_dictionary}
HLAHD_GENE_SPLIT=${HLAHD_GENE_SPLIT:-$HLAHD_DIR/HLA_gene.split.3.50.0.txt}
# Shortest read HLA-HD keeps. The reads here are 101 bp; set it from the data,
# not from habit, or HLA-HD silently discards the whole library.
HLAHD_MIN_LENGTH=${HLAHD_MIN_LENGTH:-100}

# ------------------------------------------------------------------------------
# Small helpers. In Snakemake these disappear: `log:` replaces run_logged's
# redirect, and the DAG replaces done_already.
# ------------------------------------------------------------------------------

say() { printf '\n=== %s\n' "$*"; }

# The guard must name the LAST artifact the step writes: name an earlier one and
# an interrupted run leaves a directory that looks finished, so the rerun skips
# work that never happened. Even then this only catches a missing file, never a
# truncated one — for that, write to a temp path and rename it after checking a
# postcondition.
done_already() {
    if [[ -e "$1" ]]; then
        echo "    skip: $1 exists"
        return 0
    fi
    return 1
}

run_logged() {
    local log=$1
    shift
    mkdir -p "$(dirname "$log")"
    echo "    log: $log"
    ( "$@" ) >"$log" 2>&1
}

sample_names() {
    awk '$1 != "" && $1 !~ /^#/ && $1 != "sample" { print $1 }' "$SAMPLES_TSV"
}

# ------------------------------------------------------------------------------
# Step 1 — the HLA reference: IMGT hla_gen.fasta + bowtie2 index
#
# Typing is alignment to an allele database, not to GRCh38. The reference genome
# carries ONE haplotype per HLA gene, so reads from any other allele mismatch it
# and either map with a pile of mismatches or not at all — which is why standard
# alignment under-calls exactly the most polymorphic genes in the genome.
# hla_gen.fasta holds the full genomic sequence of every known allele instead.
# ------------------------------------------------------------------------------
step_resources() {
    say "[1/5] IPD-IMGT/HLA $IMGT_RELEASE reference + bowtie2 index"
    mkdir -p "$(dirname "$HLA_FASTA")" "$LOGS"
    if ! done_already "$HLA_FASTA"; then
        local url="https://raw.githubusercontent.com/ANHIG/IMGTHLA/v${IMGT_RELEASE}-alpha/fasta/hla_gen.fasta.zip"
        wget -nv -O "$HLA_FASTA.zip" "$url" 2>"$LOGS/download_hla_ref.log"
        unzip -p "$HLA_FASTA.zip" >"$HLA_FASTA" 2>>"$LOGS/download_hla_ref.log"
        rm -f "$HLA_FASTA.zip"
        printf '    alleles in hla_gen.fasta: %s\n' "$(grep -c '^>' "$HLA_FASTA")"
    fi
    if ! done_already "$HLA_INDEX.1.bt2"; then
        run_logged "$LOGS/bowtie2_index.log" \
            bowtie2-build --threads "$THREADS" "$HLA_FASTA" "$HLA_INDEX"
    fi
}

# ------------------------------------------------------------------------------
# Step 2 — read trimming: fastp
#
# Adapter and quality trimming only. No length filter beyond fastp's default:
# HLA-HD's -m already sets the minimum read length downstream, and trimming
# reads shorter here would throw away the exon-spanning reads that resolve
# 6-digit alleles.
# ------------------------------------------------------------------------------
step_fastp() {
    local s=$1 out=$RESULTS/fastp
    say "[2/5] fastp — adapter and quality trimming: $s"
    done_already "$out/${s}_R1.fastq.gz" && return 0
    mkdir -p "$out"
    run_logged "$LOGS/fastp/${s}.log" \
        fastp \
            -i "$FASTQ_DIR/${s}_R1.fastq.gz" \
            -I "$FASTQ_DIR/${s}_R2.fastq.gz" \
            -o "$out/${s}_R1.fastq.gz" \
            -O "$out/${s}_R2.fastq.gz" \
            --detect_adapter_for_pe \
            --thread "$THREADS" \
            --html "$out/${s}.html" \
            --json "$out/${s}.json"
}

# ------------------------------------------------------------------------------
# Step 3 — HLA read extraction: bowtie2 against the allele database
#
# A speed step, not an accuracy one: OptiType's ILP is expensive, so it should
# see HLA reads and nothing else. Whole-exome input at this stage is ~1% HLA.
#
#   --very-sensitive   a divergent allele still has to align, so the default
#                      preset's seed policy is too strict here
#   -G 12              samtools flag filter: drop reads where the read itself
#                      (0x4) or its mate (0x8) failed to align, i.e. keep only
#                      pairs with at least one HLA hit. Keeping the mate matters:
#                      OptiType types from pairs.
# ------------------------------------------------------------------------------
step_filter_hla() {
    local s=$1 out=$RESULTS/hla_reads
    say "[3/5] bowtie2 — pull HLA reads out of the library: $s"
    done_already "$out/${s}_R1.fastq.gz" && return 0
    mkdir -p "$out" "$LOGS/filter_hla"
    bowtie2 \
        -p "$THREADS" \
        --very-sensitive \
        -x "$HLA_INDEX" \
        -1 "$RESULTS/fastp/${s}_R1.fastq.gz" \
        -2 "$RESULTS/fastp/${s}_R2.fastq.gz" 2>"$LOGS/filter_hla/${s}.log" |
        samtools view -u -G 12 - |
        samtools fastq -1 "$out/${s}_R1.fastq.gz" -2 "$out/${s}_R2.fastq.gz" \
            -0 /dev/null -s /dev/null 2>>"$LOGS/filter_hla/${s}.log"
    echo "    log: $LOGS/filter_hla/${s}.log"
    printf '    HLA read pairs kept: %s\n' \
        "$(( $(gzip -dc "$out/${s}_R1.fastq.gz" | wc -l) / 4 ))"
}

# ------------------------------------------------------------------------------
# Step 4 — class I typing: OptiType
#
# OptiType does not pick the best-matching allele per read pile. It solves an
# integer linear program over the whole read set: choose the pair of alleles per
# locus (A, B, C) that explains the most observed reads, under the constraint
# that a diploid sample has exactly two. That global constraint is what stops the
# classic failure mode of greedy typing — reporting a third allele at a locus
# because a few reads from a paralogue matched it better.
#
# --dna selects the DNA (not RNA) configuration; the solver comes from config.
# ------------------------------------------------------------------------------
step_optitype() {
    local s=$1 out=$RESULTS/typing/$1
    say "[4/5] OptiType — HLA class I typing (A, B, C): $s"
    done_already "$out/optitype_result.tsv" && return 0
    mkdir -p "$out" "$LOGS/optitype"
    run_logged "$LOGS/optitype/${s}.log" \
        pixi run -e optitype optitype run \
            -i "$RESULTS/hla_reads/${s}_R1.fastq.gz" \
            -i "$RESULTS/hla_reads/${s}_R2.fastq.gz" \
            --dna \
            --solver "$OPTITYPE_SOLVER" \
            --threads "$THREADS" \
            --prefix optitype \
            --outdir "$out"
    column -t "$out/optitype_result.tsv"
}

# ------------------------------------------------------------------------------
# Step 4b — class I and II typing: HLA-HD (optional)
#
# HLA-HD types class II as well (DRB1, DQB1, DPB1), which is what transplant
# matching and most drug-hypersensitivity associations outside HLA-B need, and
# it reports up to 6 digits. It needs a dictionary built from the SAME IMGT
# release as the reference above — its per-gene exon counts are release-specific,
# so a mismatched dictionary produces confidently wrong calls rather than an error.
# ------------------------------------------------------------------------------
step_hlahd() {
    local s=$1 out=$RESULTS/typing/hlahd
    say "[4b/5] HLA-HD — class I and II typing: $s"
    if [[ $RUN_HLAHD != true ]]; then
        echo "    skip: RUN_HLAHD=false (HLA-HD needs a manual, registered install)"
        return 0
    fi
    done_already "$out/$s/result/${s}_final.result.txt" && return 0
    mkdir -p "$out" "$LOGS/hlahd"
    # hlahd.sh calls its helper binaries by bare name, so its bin/ must be on PATH.
    PATH="$(cd "$HLAHD_DIR/bin" && pwd):$PATH" \
        run_logged "$LOGS/hlahd/${s}.log" \
            hlahd.sh \
                -t "$THREADS" \
                -m "$HLAHD_MIN_LENGTH" \
                -f "$HLAHD_DIR/freq_data" \
                "$RESULTS/hla_reads/${s}_R1.fastq.gz" \
                "$RESULTS/hla_reads/${s}_R2.fastq.gz" \
                "$HLAHD_GENE_SPLIT" \
                "$HLAHD_DICT" \
                "$s" \
                "$out"
}

# ------------------------------------------------------------------------------
# Step 5 — drug hypersensitivity flags
#
# The clinical payload. A called allele is matched against the curated ClinPGx
# risk-allele table (HLA-B*57:01 abacavir, HLA-B*15:02 carbamazepine,
# HLA-B*58:01 allopurinol, ...). Only the configured evidence levels are used,
# and the match is on the allele string, which is why the typing resolution and
# the IMGT release both matter: B*15:02 and B*15:03 differ by one field and only
# one of them contraindicates carbamazepine.
# ------------------------------------------------------------------------------
step_pgx_flags() {
    local s=$1 out=$RESULTS/pgx
    say "[5/5] ClinPGx — drug hypersensitivity flags: $s"
    done_already "$out/${s}_flags.tsv" && return 0
    mkdir -p "$out" "$LOGS/pgx_flags"
    run_logged "$LOGS/pgx_flags/${s}.log" \
        pixi run python scripts/pgx_flags.py \
            "$RESULTS/typing/$s/optitype_result.tsv" \
            "$PGX_ANNOTATIONS" \
            "$PGX_LEVELS" \
            "$out/${s}_flags.tsv"
    local n
    n=$(( $(wc -l <"$out/${s}_flags.tsv") - 1 ))
    printf '    level %s flags: %s\n' "$PGX_LEVELS" "$n"
    [[ $n -gt 0 ]] && column -t -s$'\t' "$out/${s}_flags.tsv" | cut -c1-160
    return 0
}

# ------------------------------------------------------------------------------
# Not in this script, and why.
#
#   Concordance between OptiType and HLA-HD, accuracy against the 1000 Genomes
#   HLA gold standard, tumour HLA LOH (LOHHLA) and neoantigen prediction
#   (pVACseq) are the repo's later phases; rules/concordance.smk,
#   rules/benchmark.smk and rules/report.smk are still stubs. Until benchmark.smk
#   has run, the README's accuracy table stays "not yet benchmarked".
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# Dependency check — fail early and loudly, with the fix.
# ------------------------------------------------------------------------------
check_tools() {
    local missing=() t
    for t in fastp bowtie2 bowtie2-build samtools wget unzip pixi; do
        command -v "$t" >/dev/null || missing+=("$t")
    done
    if ((${#missing[@]})); then
        echo "Missing tools: ${missing[*]}" >&2
        echo "Install with: pixi install --all && pixi shell" >&2
        exit 1
    fi
    [[ -f $SAMPLES_TSV ]] || { echo "Missing $SAMPLES_TSV (one sample per line)" >&2; exit 1; }
    [[ -f $PGX_ANNOTATIONS ]] || { echo "Missing $PGX_ANNOTATIONS" >&2; exit 1; }
    local s
    for s in $(sample_names); do
        local r
        for r in 1 2; do
            [[ -f $FASTQ_DIR/${s}_R${r}.fastq.gz ]] || {
                echo "Missing FASTQ: $FASTQ_DIR/${s}_R${r}.fastq.gz" >&2; exit 1; }
        done
    done
}

# ------------------------------------------------------------------------------
# Dispatcher
# ------------------------------------------------------------------------------
sample_steps() {
    local s=$1
    step_fastp "$s"
    step_filter_hla "$s"
    step_optitype "$s"
    step_hlahd "$s"
    step_pgx_flags "$s"
}

main() {
    local what=${1:-all} sample=${2:-}
    check_tools

    case $what in
        all)
            step_resources
            for s in $(sample_names); do sample_steps "$s"; done
            ;;
        resources) step_resources ;;
        fastp|filter_hla|optitype|hlahd|pgx_flags)
            [[ -n $sample ]] || { echo "need a sample name: ./pipeline.sh $what CI01" >&2; exit 1; }
            "step_$what" "$sample"
            ;;
        *) sed -n '3,23p' "$0"; exit 1 ;;
    esac
    say "Done. Outputs in $RESULTS/"
}

main "$@"
