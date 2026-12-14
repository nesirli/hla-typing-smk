rule optitype:
    input:
        r1="results/hla_reads/{sample}_R1.fastq.gz",
        r2="results/hla_reads/{sample}_R2.fastq.gz",
    output:
        tsv="results/typing/{sample}/optitype_result.tsv",
        pdf="results/typing/{sample}/optitype_coverage_plot.pdf",
    log:
        "logs/optitype/{sample}.log",
    threads: 4
    params:
        outdir="results/typing/{sample}",
        solver=config["optitype"]["solver"],
    shell:
        """
        (
            pixi run -e optitype optitype run \
                -i {input.r1} \
                -i {input.r2} \
                --dna \
                --solver {params.solver} \
                --threads {threads} \
                --prefix optitype \
                --outdir {params.outdir}
        ) >{log} 2>&1
        """


# rule hlahd:
#     input:
#     output:
#     log:
#     shell:
#         """
#         """
