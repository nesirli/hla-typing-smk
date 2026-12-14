"""Flag HLA alleles with ClinPGx clinical annotations in one sample's OptiType calls."""

import sys

import pandas as pd

calls_path, annotations_path, levels, out_path = sys.argv[1:]

calls = pd.read_csv(calls_path, sep="\t", index_col=0)
alleles = "HLA-" + calls[["A1", "A2", "B1", "B2", "C1", "C2"]].iloc[0]

annotations = pd.read_csv(
    annotations_path,
    sep="\t",
    dtype=str,
)
annotations = annotations[annotations["Level"].isin(levels.split(","))]
annotations["Variant"] = annotations["Variant"].str.split("; ")
annotations = annotations.explode("Variant")

flags = annotations[annotations["Variant"].isin(alleles)]
flags.to_csv(out_path, sep="\t", index=False)
