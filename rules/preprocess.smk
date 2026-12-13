rule fastp:
    input:
        r1=config["fastq_dir"] + "/{sample}_R1.fastq.gz",
        r2=config["fastq_dir"] + "/{sample}_R2.fastq.gz",
    output:
        r1="results/fastp/{sample}_R1.fastq.gz",
        r2="results/fastp/{sample}_R2.fastq.gz",
        html="results/fastp/{sample}.html",
        json="results/fastp/{sample}.json",
    log:
        "logs/fastp/{sample}.log",
    threads: 4
    shell:
        """
        (
            fastp \
                -i {input.r1} \
                -I {input.r2} \
                -o {output.r1} \
                -O {output.r2} \
                --detect_adapter_for_pe \
                --thread {threads} \
                --html {output.html} \
                --json {output.json}
        ) >{log} 2>&1
        """


rule filter_hla:
    input:
        r1="results/fastp/{sample}_R1.fastq.gz",
        r2="results/fastp/{sample}_R2.fastq.gz",
        idx=HLA_INDEX_FILES,
    output:
        r1="results/hla_reads/{sample}_R1.fastq.gz",
        r2="results/hla_reads/{sample}_R2.fastq.gz",
    log:
        "logs/filter_hla/{sample}.log",
    threads: 4
    params:
        prefix=HLA_INDEX,
    shell:
        """
        (
            bowtie2 \
                -p {threads} \
                --very-sensitive \
                -x {params.prefix} \
                -1 {input.r1} \
                -2 {input.r2} 2>{log} \
                | samtools view -u -G 12 - \
                | samtools fastq -1 {output.r1} -2 {output.r2} \
                    -0 /dev/null -s /dev/null 2>>{log}
        )
        """
