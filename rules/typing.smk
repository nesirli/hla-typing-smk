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


# HLA-HD's own gz handling calls zcat, which on macOS only reads .Z files
rule gunzip_hla_reads:
    input:
        "results/hla_reads/{sample}_R{read}.fastq.gz",
    output:
        temp("results/hla_reads/{sample}_R{read}.fastq"),
    wildcard_constraints:
        read="[12]",
    shell:
        "gzip -dc {input} >{output}"


rule hlahd:
    input:
        r1="results/hla_reads/{sample}_R1.fastq",
        r2="results/hla_reads/{sample}_R2.fastq",
        gene_split=HLAHD_GENE_SPLIT,
        dictionary=HLAHD_DICT,
    output:
        "results/typing/hlahd/{sample}/result/{sample}_final.result.txt",
    log:
        "logs/hlahd/{sample}.log",
    threads: 4
    params:
        outdir="results/typing/hlahd",
        freq_data=HLAHD_FREQ_DATA,
        min_length=config["hlahd"]["min_length"],
        bin_dir=HLAHD_BIN,
    shell:
        """
        (
            export PATH={params.bin_dir}:$PATH
            hlahd.sh \
                -t {threads} \
                -m {params.min_length} \
                -f {params.freq_data} \
                {input.r1} {input.r2} \
                {input.gene_split} \
                {input.dictionary} \
                {wildcards.sample} \
                {params.outdir}
        ) >{log} 2>&1
        """
