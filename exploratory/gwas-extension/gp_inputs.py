"""Build the endpoint-specific MAGMA gene property input after coverage passes."""
import numpy as np
import pandas as pd

from seismic_ts2.io import write_json

i, o = snakemake.input, snakemake.output
s = pd.read_csv(i.specificity, sep="\t", dtype={"entrez": str}).set_index("entrez")
expr = pd.read_csv(i.mean, sep="\t", dtype={"entrez": str}).set_index("entrez")
keys = [f"ct_{j:03d}" for j in range(1, len(s.columns)+1)]
if len(keys) != 147 or not np.isfinite(expr.loc[s.index, "mean_log_expr"]).all():
    raise ValueError("Missing primary model covariates")
pd.DataFrame({"VARIABLE": keys, "cell_type": s.columns}).to_csv(o.labels, sep="\t", index=False)
s.columns = keys
s.join(expr.loc[s.index]).rename_axis("GENE").to_csv(o.covar, sep="\t")
write_json(snakemake.log[0], {"groups": len(keys), "genes": len(s)})
