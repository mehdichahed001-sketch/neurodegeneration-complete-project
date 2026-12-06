"""Collect validated association tables in a deterministic row order."""

import pandas as pd

from seismic_ts2.io import write_json

tables = [pd.read_csv(path, sep="\t", float_precision="round_trip") for path in snakemake.input]
frame = pd.concat(tables, ignore_index=True)
keys = ["trait", "spec_variant", "analysis", "cell_type"]
if frame.duplicated(keys).any() or not frame.label.isin(["primary", "sensitivity", "diagnostic"]).all():
    raise ValueError("Invalid or duplicated association rows")
frame.to_csv(snakemake.output[0], sep="\t", index=False, na_rep="NA")
write_json(snakemake.log[0], {"tests": {"input": sum(map(len, tables)), "output": len(frame)},
                             "genes_per_test": {"min": int(frame.n_genes.min()),
                                                "max": int(frame.n_genes.max())}})
