configfile: "config/config.yaml"

include: "rules/common.smk"
include: "rules/resources.smk"
include: "rules/preprocess.smk"
include: "rules/typing.smk"
# include: "rules/pgx_flags.smk"
# include: "rules/benchmark.smk"
# include: "rules/concordance.smk"
# include: "rules/report.smk"

rule all:
    default_target: True
    input:
        expand("results/typing/{sample}/optitype.tsv", sample=SAMPLES),
        # expand("results/pgx/{sample}_flags.tsv", sample=SAMPLES),
        # "results/benchmark/accuracy.tsv",
