import os
import pandas as pd

SAMPLES = pd.read_csv(config["samples"], sep="\t", dtype=str)["sample"].tolist()
HLA_FASTA = "resources/hla/hla_gen.fasta"
HLA_INDEX = "resources/hla/hla_gen"
HLA_INDEX_FILES = multiext(
    HLA_INDEX, ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"
)
HLAHD_DICT = config["hlahd"]["dict"]
HLAHD_FREQ_DATA = os.path.join(config["hlahd"]["dir"], config["hlahd"]["freq_data"])
HLAHD_GENE_SPLIT = os.path.join(config["hlahd"]["dir"], config["hlahd"]["gene_split"])
HLAHD_BIN = os.path.abspath(
    os.path.join(config["hlahd"]["dir"], config["hlahd"]["bin_dir"])
)


def fastq_url(wildcards):
    run = config["fastq"][wildcards.sample]["run"]
    return f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{run[:6]}/{run}/{run}_{wildcards.read}.fastq.gz"


def fastq_md5(wildcards):
    return config["fastq"][wildcards.sample]["md5"][int(wildcards.read) - 1]
