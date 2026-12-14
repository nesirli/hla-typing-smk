# hla-typing-smk

High-resolution HLA class I and class II typing from WGS/WES, with concordance analysis between two independent typers and CPIC pharmacogenomic risk-allele flagging.

[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A58.0-brightgreen.svg)](https://snakemake.github.io)
[![Pixi](https://img.shields.io/badge/deps-pixi-yellow.svg)](https://pixi.sh)
<!-- Add once CI is green: [![CI](https://github.com/<you>/hla-typing-smk/actions/workflows/ci.yml/badge.svg)](...) -->

HLA genes are the most polymorphic in the human genome, and standard reference alignment performs badly on them — reads from divergent alleles mismap or fail to map at all. Dedicated typers sidestep this by aligning to the IPD-IMGT/HLA allele database instead of to GRCh38. This workflow runs two typers with different algorithms and independent allele references, then reports where they disagree, because agreement between methods is the only accuracy signal available when no lab typing exists for a sample.

---

## Results

Per-locus allele accuracy at 2-field resolution. `Measured` is this workflow; `Published` is the accuracy reported for the same tool and data type in independent benchmarks, as a sanity target.

| Tool | Locus | Measured | n | Published (WES) | Source |
|---|---|---|---|---|---|
| OptiType | HLA-A | — | — | 98.0% (class I pooled) | Claeys 2023 |
| OptiType | HLA-B | — | — | — | |
| OptiType | HLA-C | — | — | — | |
| HLA-HD | HLA-A | — | — | — | |
| HLA-HD | HLA-B | — | — | — | |
| HLA-HD | HLA-C | — | — | — | |
| HLA-HD | HLA-DRB1 | — | — | 96.2% (class II pooled) | Claeys 2023 |
| HLA-HD | HLA-DQB1 | — | — | — | |
| HLA-HD | HLA-DPB1 | — | — | — | |

Accuracy is reported per locus rather than pooled because benchmarks consistently find locus-dependent performance — HLA-B is typically the hardest class I locus, and the effect of sequencing depth differs by both tool and locus (Evaxion 2022). A single pooled number hides this.

**Inter-tool concordance** (OptiType vs HLA-HD, class I only): — / — alleles.

> Numbers are populated by `pixi run validate`. Empty cells mean not yet measured, not inapplicable.

---

## Quick start

```bash
git clone https://github.com/nesirli/hla-typing-smk.git
cd hla-typing-smk
pixi install --all
pixi run dry-run
pixi run test          # OptiType path only; ~10 min, no registration needed
```

`pixi run ci` runs the OptiType path end to end on `CI01`, a 20,000-pair HLA-enriched sample (see [Data sources](#data-sources)); it is what CI runs. `pixi run test` runs the same path on the full NA06985 exome, downloaded from ENA.

HLA-HD requires a registration-gated download and cannot be bundled. Once installed (see below), the full path runs with:

```bash
pixi run test-full     # adds HLA-HD, class II, and concordance
```

---

## Pipeline

```
BAM or FASTQ
    |
    v
extract.smk  -- MHC region chr6:28.5-33.5Mb + unmapped reads -> FASTQ
    |
    +--> typing.smk: OptiType  (class I, 2-field)      --+
    |                                                    |
    +--> typing.smk: HLA-HD    (class I+II, to 3-field) --+
                                                          |
                             +----------------------------+
                             |                            |
                             v                            v
                   concordance.smk              pgx_flags.smk
              (2-field normalisation,        (CPIC risk alleles,
               G-group collapsing)            allele-group aware)
                             |                            |
                             +-------------+--------------+
                                           v
                              benchmark.smk -> report.smk
                                 (vs truth)    (Quarto)
```

Extracting MHC-mapped and unmapped reads before typing is not just a tidiness step — filtering to HLA-relevant reads has been shown to cut HLA-HD runtime by roughly 31% on WGS (consHLA 2025). On 30x WGS this is the difference between a workflow that is testable and one that is not.

---

## Installation

### Automatic

`pixi install --all` resolves four locked environments:

| Environment | Contents |
|---|---|
| `default` | Snakemake, samtools, bowtie2, bwa |
| `optitype` | OptiType and its ILP solver |
| `report` | Quarto, R, tidyverse |
| `dev` | linting, pytest, pre-commit |

All environments are `linux-64` only. OptiType is single-threaded unless given a config file, so `threads:` in `typing.smk` is set accordingly.

### Manual: HLA-HD

HLA-HD is free for academic and non-commercial use but is distributed by request, not via bioconda. It cannot be included in `pixi.lock`.

1. Request the source from the [HLA-HD download page](https://w3.genome.med.kyoto-u.ac.jp/HLA-HD/)
2. Build it (requires a GNU C++ compiler; bowtie2 comes from the `default` environment)
3. Install to `tools/hla-hd/` and set `hla_hd.path` in `config/config.yaml`

**Use v1.7.1 or newer.** From that release onward, pairing HLA-HD with a current IPD-IMGT/HLA database requires both updating the binary and rebuilding the allele dictionary. An older binary with a new dictionary produces silently wrong calls.

---

## Configuration

### Reference versions are tracked per tool, not globally

The two typers ship independent allele references pinned to different IPD-IMGT/HLA releases, so a single `imgt_version` field would be wrong:

```yaml
references:
  optitype:
    imgt_release: "3.14.0"      # bundled with OptiType; predates most current alleles
    has_intron_sequence: false  # see note
  hla_hd:
    imgt_release: "3.59.0"      # whatever dictionary you built
    hlahd_version: "1.7.1"
  truth:
    source: "abi-rached-2018"
    method: "in-silico (PolyPheMe)"
```

Two consequences this workflow reports rather than hides:

- OptiType's allele set lacks intron sequence, which degrades DNA-seq typing relative to a reference that includes it.
- Part of any OptiType–HLA-HD disagreement is reference-release drift, not algorithmic disagreement — an allele named after 3.14.0 cannot be called by OptiType at all. `concordance.smk` separates *mismatch* from *not-callable-by-reference* for this reason, and the report states both.

---

## Data sources

### CI data (`data/ci/`)

`CI01` is 20,000 read pairs of HLA-enriched reads from 1000 Genomes sample NA06985 (exome, ENA run SRR709972). It exists to check that the pipeline runs end to end in a few minutes. It is never used for benchmarking.

To rebuild it:

1. Run quality trimming and HLA read filtering on NA06985 with the test profile:

   ```bash
   pixi run snakemake --profile profiles/test --cores all \
       results/hla_reads/NA06985_R1.fastq.gz results/hla_reads/NA06985_R2.fastq.gz
   ```

2. Subsample 20,000 pairs with [seqtk](https://github.com/lh3/seqtk) (not in the pixi environments: `pixi global install -c conda-forge -c bioconda seqtk`). Both mates use the same seed, so pairs stay in sync; `gzip -n` leaves out the timestamp, so a rebuild gives identical files.

   ```bash
   seqtk sample -s 42 results/hla_reads/NA06985_R1.fastq.gz 20000 | gzip -n > data/ci/CI01_R1.fastq.gz
   seqtk sample -s 42 results/hla_reads/NA06985_R2.fastq.gz 20000 | gzip -n > data/ci/CI01_R2.fastq.gz
   ```

### Pharmacogenomic annotations (`data/clinpgx/`)

`hla_summary_annotations.tsv` holds the [ClinPGx](https://www.clinpgx.org) (formerly PharmGKB) clinical annotations for HLA-A and HLA-B, downloaded 2026-12-14.

To rebuild it:

1. On clinpgx.org, open the HLA-A gene page, go to *Clinical Annotations* and download the table (`clinpgx-summary-annotations.tsv`). Repeat for HLA-B.
2. Merge the two exports, keeping one header line:

   ```bash
   awk 'NR==1 || FNR>1' hla_a.tsv hla_b.tsv > data/clinpgx/hla_summary_annotations.tsv
   ```

3. Update the download date in this section.

Only annotations at the evidence levels listed in `pgx.levels` raise a flag. The default is `1A`: the allele–drug pair is backed by a prescribing guideline (CPIC, DPWG or other) or a drug label.

---

## Outputs

| Path | Contents |
|---|---|
| `results/typing/{sample}/optitype_result.tsv` | class I calls, 2-field |
| `results/typing/{sample}/hlahd.txt` | class I + II calls, up to 3-field |
| `results/concordance/per_locus.tsv` | agreement, disagreement, not-callable |
| `results/pgx/{sample}_flags.tsv` | matched ClinPGx clinical annotations |
| `results/benchmark/accuracy.tsv` | per-locus accuracy vs truth |
| `results/report.html` | Quarto report |

---

## Validation

### Truth set provenance

The 1000 Genomes HLA types most often used for benchmarking (Abi-Rached et al. 2018, 2,693 samples, on the [IGSR FTP site](https://www.internationalgenome.org/category/hla/)) were themselves produced computationally, by applying PolyPheMe to 1000 Genomes exome data. Benchmarking an in-silico typer against an in-silico truth set measures agreement between two prediction methods, not accuracy.

This workflow therefore supports two truth sources and labels which was used in every output:

- `abi-rached-2018` — broad coverage, in-silico derived. Reported as **reference calls**, not as a gold standard.
- `sanger-1000g` — Sanger sequencing exists for 930 of the 1,092 phase I samples and is genuinely orthogonal to short-read typing (Brandt et al. 2015). Smaller n, stronger claim. **Preferred for the headline accuracy number.**

### Nomenclature normalisation

Comparison happens at 2-field resolution, which is what clinical labs report and what both tools can reach. The concordance script handles:

- **Field truncation** — `A*01:01:01:01` to `A*01:01`
- **G-group collapsing** — alleles in one G group share an identical sequence across the exons routinely sequenced (exons 2–3 for class I, exon 2 for class II) and are not distinguishable from short reads. Treating them as mismatches inflates the error rate.
- **Expression suffixes** — `N` marks a null allele; `L`, `S`, `C`, `A`, `Q` mark other non-standard expression. These are preserved, not stripped, because a null allele is clinically meaningful.

This repo uses field terminology (2-field, 3-field) rather than the pre-2010 digit counts.

---

## Pharmacogenomic flags

Called alleles are matched against ClinPGx clinical annotations at the evidence levels listed in `pgx.levels` (default `1A`; see [Data sources](#data-sources)). In the 2026-12-14 export, these are the level 1A annotations:

| Allele | Drug | Phenotype | ClinPGx ID |
|---|---|---|---|
| HLA-B\*57:01 | abacavir | hypersensitivity | 981419257 |
| HLA-B\*57:01 | flucloxacillin | drug-induced liver injury | 1184996860 |
| HLA-B\*15:02, HLA-B\*15:11 | carbamazepine | SJS/TEN, DRESS, MPE | 981419263 |
| HLA-B\*15:02 | oxcarbazepine | SJS | 1184996903 |
| HLA-B\*15:02 | phenytoin | SJS/TEN, DRESS | 981419266 |
| HLA-B\*15:02 | lamotrigine | SJS/TEN | 1447676595 |
| HLA-B\*58:01 | allopurinol | SJS/TEN, DRESS | 981419260 |
| HLA-A\*31:01 | carbamazepine | SJS/TEN, DRESS, MPE | 1183701224 |

Matching is exact at 2-field resolution. When one annotation lists several alleles, as the carbamazepine annotation does for B\*15:02 and B\*15:11, each is matched. Alleles that ClinPGx annotates only at lower evidence levels (for example B\*15:21 with carbamazepine, level 3) are not flagged unless that level is added to `pgx.levels`.

`results/pgx/{sample}_flags.tsv` has one row per matched annotation, with the ClinPGx columns unchanged. An empty table (header only) means no flagged allele was called. A flag marks a documented association; it is not a contraindication.

---

## Limitations

- **DNA only.** Typing is from WGS/WES. Allele-specific expression, which can differ substantially between an individual's HLA alleles, is invisible here.
- **No class II for OptiType**, so class II has a single caller and no concordance check. Benchmarks place HLA\*LA ahead of HLA-HD at DRB1 and DQB1 on WES, so a third typer would strengthen class II; not currently implemented.
- **DPB1, DQA1, DRB3/4/5** are typed by HLA-HD but not validated here — the truth sets cover A, B, C, DRB1 and DQB1.
- **Reference drift** affects OptiType's recall of recently named alleles, as described under Configuration.
- **Not reproducible end to end from the lockfile.** The OptiType path is; the HLA-HD path depends on a manually installed binary and a locally built dictionary. Both versions are recorded in the report.


Built for bioinformatics portfolio demonstration and research benchmarking with public data. HLA calls and pharmacogenomic flags from this workflow are **not** validated for transplant matching, prescribing, or any clinical decision.
