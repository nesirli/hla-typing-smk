import pandas as pd

SAMPLES = pd.read_csv(config["samples"], sep="\t", dtype=str)["sample"].tolist()
