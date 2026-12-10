HLA_FASTA = "resources/hla/hla_gen.fasta"
HLA_INDEX = "resources/hla/hla_gen"
HLA_INDEX_FILES = multiext(
    HLA_INDEX, ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"
)


rule download_hla_ref:
    output:
        HLA_FASTA,
    params:
        url=f"https://raw.githubusercontent.com/ANHIG/IMGTHLA/v{config['imgt_release']}-alpha/fasta/hla_gen.fasta.zip",
    log:
        "logs/download_hla_ref.log",
    shell:
        """
        wget -O {output}.zip {params.url} 2> {log}
        unzip -p {output}.zip > {output} 2>> {log}
        rm {output}.zip
        """


rule bowtie2_index:
    input:
        HLA_FASTA,
    output:
        HLA_INDEX_FILES,
    params:
        prefix=HLA_INDEX,
    log:
        "logs/bowtie2_index.log",
    threads: 4
    shell:
        "bowtie2-build --threads {threads} {input} {params.prefix} > {log} 2>&1"


def fastq_url(wildcards):
    run = config["fastq"][wildcards.sample]["run"]
    return f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{run[:6]}/{run}/{run}_{wildcards.read}.fastq.gz"


def fastq_md5(wildcards):
    return config["fastq"][wildcards.sample]["md5"][int(wildcards.read) - 1]


# Downloads to .part so an interrupted run resumes instead of starting over
rule download_fastq:
    output:
        "data/fastq/{sample}_R{read}.fastq.gz",
    params:
        url=fastq_url,
        md5=fastq_md5,
    wildcard_constraints:
        read="[12]",
    log:
        "logs/download_fastq/{sample}_R{read}.log",
    shell:
        """
        wget -nv -c -O {output}.part {params.url} 2> {log}
        md5=$(openssl dgst -md5 -r {output}.part | cut -d' ' -f1)
        if [ "$md5" != "{params.md5}" ]; then
            echo "Bad checksum: $md5" >> {log}
            rm {output}.part
            exit 1
        fi
        mv {output}.part {output}
        """
