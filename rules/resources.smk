HLA_FASTA = "resources/hla/hla_gen.fasta"
HLA_INDEX = "resources/hla/hla_gen"
HLA_INDEX_FILES = multiext(
    HLA_INDEX, ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"
)
HLAHD_DICT = "resources/hlahd_dictionary"


rule download_hla_ref:
    output:
        HLA_FASTA,
    log:
        "logs/download_hla_ref.log",
    params:
        url=f"https://raw.githubusercontent.com/ANHIG/IMGTHLA/v{config['imgt_release']}-alpha/fasta/hla_gen.fasta.zip",
    shell:
        """
        wget -O {output}.zip {params.url} 2>{log}
        unzip -p {output}.zip >{output} 2>>{log}
        rm {output}.zip
        """


rule bowtie2_index:
    input:
        HLA_FASTA,
    output:
        HLA_INDEX_FILES,
    log:
        "logs/bowtie2_index.log",
    threads: 4
    params:
        prefix=HLA_INDEX,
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
    log:
        "logs/download_fastq/{sample}_R{read}.log",
    wildcard_constraints:
        read="[12]",
    params:
        url=fastq_url,
        md5=fastq_md5,
    shell:
        """
        wget -nv -c -O {output}.part {params.url} 2>{log}
        md5=$(openssl dgst -md5 -r {output}.part | cut -d' ' -f1)
        if [ "$md5" != "{params.md5}" ]; then
            echo "Bad checksum: $md5" >>{log}
            rm {output}.part
            exit 1
        fi
        mv {output}.part {output}
        """


rule hlahd_dictionary:
    input:
        f"{config['hlahd']['dir']}/bin/create_fasta_from_dat",
    output:
        directory(HLAHD_DICT),
    log:
        "logs/hlahd_dictionary.log",
    params:
        url=f"https://raw.githubusercontent.com/ANHIG/IMGTHLA/v{config['imgt_release']}-alpha/hla.dat.zip",
        shipped=f"{config['hlahd']['dir']}/dictionary",
    shell:
        """
        (
            mkdir -p {output}
            wget -nv -O {output}/hla.dat.zip {params.url}
            unzip -o -d {output} {output}/hla.dat.zip
            {input} {output}/hla.dat {output}/ 150
            cat {params.shipped}/full_U_seq.fasta >>{output}/all_exon_N150.fasta
            cat {params.shipped}/full_U_seq.convert.list >>{output}/convert.list
            cd {output}
            sh create_dir.sh
            sh move_file.sh
            sh bw_build.sh
            rm hla.dat hla.dat.zip
        ) >{log} 2>&1
        """
