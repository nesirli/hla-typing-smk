rule pgx_flags:
    input:
        calls="results/typing/{sample}/optitype_result.tsv",
        annotations=config["pgx"]["annotations"],
    output:
        "results/pgx/{sample}_flags.tsv",
    log:
        "logs/pgx_flags/{sample}.log",
    params:
        levels=",".join(config["pgx"]["levels"]),
    shell:
        """
        (
            pixi run python scripts/pgx_flags.py \
                {input.calls} \
                {input.annotations} \
                {params.levels} \
                {output}
        ) >{log} 2>&1
        """
