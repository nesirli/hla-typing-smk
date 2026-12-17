configfile: "config/config.yaml"


include: "rules/common.smk"
include: "rules/resources.smk"
include: "rules/preprocess.smk"
include: "rules/typing.smk"
include: "rules/pgx_flags.smk"


# include: "rules/benchmark.smk"
# include: "rules/concordance.smk"
# include: "rules/report.smk"


rule all:
    default_target: True
    input:
        "resources/hla/hla_gen.fasta",
        "resources/hla/hla_gen.1.bt2",
        # temporary: remove once fastp takes the FASTQs as input
        expand(
            "{dir}/{sample}_R{read}.fastq.gz",
            dir=config["fastq_dir"],
            sample=SAMPLES,
            read=[1, 2],
        ),
        expand("results/fastp/{sample}_R{read}.fastq.gz", sample=SAMPLES, read=[1, 2]),
        expand(
            "results/hla_reads/{sample}_R{read}.fastq.gz", sample=SAMPLES, read=[1, 2]
        ),
        expand("results/typing/{sample}/optitype_result.tsv", sample=SAMPLES),
        expand("results/pgx/{sample}_flags.tsv", sample=SAMPLES),
        expand(
            "results/typing/hlahd/{sample}/result/{sample}_final.result.txt",
            sample=SAMPLES if config["run_hlahd"] else [],
        ),
        # "results/benchmark/accuracy.tsv",
