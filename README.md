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

The test profile runs on MHC-region BAM slices for 3 samples and exercises extraction → OptiType → CPIC flags end to end using only conda-installable tools. It is what CI runs.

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

## Outputs

| Path | Contents |
|---|---|
| `results/typing/{sample}/optitype.tsv` | class I calls, 2-field |
| `results/typing/{sample}/hlahd.txt` | class I + II calls, up to 3-field |
| `results/concordance/per_locus.tsv` | agreement, disagreement, not-callable |
| `results/pgx/{sample}_flags.tsv` | matched CPIC risk alleles |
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

Called alleles are matched against a curated CPIC/DPWG actionable risk-allele table:

| Allele | Drug(s) | Reaction |
|---|---|---|
| HLA-B\*57:01 | abacavir, flucloxacillin | hypersensitivity syndrome |
| HLA-B\*15:02 | carbamazepine, oxcarbazepine, lamotrigine, phenytoin | SJS/TEN |
| HLA-A\*31:01 | carbamazepine | DRESS, SJS/TEN |
| HLA-B\*58:01 | allopurinol | SJS/TEN, DRESS |
| HLA-B\*15:11 | carbamazepine | SJS/TEN |

Matching is **allele-group aware, not string equality.** Carbamazepine SJS/TEN risk extends to other B75-serotype alleles including B\*15:21 and B\*15:08, and possibly B\*15:30 and B\*15:31, so the table carries group membership and the matcher resolves it.

Flag output includes test characteristics, because they vary by orders of magnitude across these pairs and a flag is not a contraindication. B\*57:01 reaches near-100% sensitivity for immunologically confirmed abacavir hypersensitivity with a positive predictive value around 50%; B\*15:02 for lamotrigine-induced SJS/TEN has been reported between 0% and 33% sensitivity, and PPV is low for every pair except B\*57:01.

---

## Limitations

- **DNA only.** Typing is from WGS/WES. Allele-specific expression, which can differ substantially between an individual's HLA alleles, is invisible here.
- **No class II for OptiType**, so class II has a single caller and no concordance check. Benchmarks place HLA\*LA ahead of HLA-HD at DRB1 and DQB1 on WES, so a third typer would strengthen class II; not currently implemented.
- **DPB1, DQA1, DRB3/4/5** are typed by HLA-HD but not validated here — the truth sets cover A, B, C, DRB1 and DQB1.
- **Reference drift** affects OptiType's recall of recently named alleles, as described under Configuration.
- **Not reproducible end to end from the lockfile.** The OptiType path is; the HLA-HD path depends on a manually installed binary and a locally built dictionary. Both versions are recorded in the report.


Built for bioinformatics portfolio demonstration and research benchmarking with public data. HLA calls and pharmacogenomic flags from this workflow are **not** validated for transplant matching, prescribing, or any clinical decision.
