from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from seismic_ts2.gates import compare
from seismic_ts2.io import write_json

inputs = snakemake.input
candidate = pd.read_parquet(inputs.streaming)
package = pd.read_csv(inputs.package_scores, sep="\t", index_col=0, float_precision="round_trip")
scran = pd.read_csv(inputs.scran_scores, sep="\t", index_col=0, float_precision="round_trip")
result = compare(package, candidate)
common_genes = package.index.intersection(scran.index)
common_types = package.columns.intersection(scran.columns)
correlations = []
for label in common_types:
    x = package.loc[common_genes, label].to_numpy()
    y = scran.loc[common_genes, label].to_numpy()
    use = np.isfinite(x) & np.isfinite(y)
    if len(np.unique(x[use])) > 1 and len(np.unique(y[use])) > 1:
        correlations.append(spearmanr(x[use], y[use]).statistic)
result["scran_sensitivity"] = {"shared_genes": len(common_genes), "shared_groups": len(common_types),
                              "groups_compared": len(correlations),
                              "median_spearman": float(np.median(correlations)) if correlations else None}
result["genes"] = {"streaming": len(candidate), "package": len(package), "scran": len(scran)}
result["groups"] = {"streaming": candidate.shape[1], "package": package.shape[1]}
write_json(snakemake.log[0], result)
if not result["passed"]:
    raise ValueError("G1 numerical equivalence failed; see logged diagnostics")
if not correlations:
    raise ValueError("G1 scran sensitivity lacks a finite comparison")
Path(snakemake.output[0]).parent.mkdir(parents=True, exist_ok=True)
write_json(snakemake.output[0], result)
