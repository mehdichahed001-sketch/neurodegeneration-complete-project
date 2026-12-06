"""Align a specificity variant to the verified common disease ID universe."""

import numpy as np
import pandas as pd

from seismic_ts2.io import write_json

u = pd.read_csv(snakemake.input.universe, sep="\t", dtype={"entrez": str}).set_index("ensembl_id")
s = pd.read_parquet(snakemake.input.specificity)
if u.index.has_duplicates or u.entrez.duplicated().any() or s.index.has_duplicates:
    raise ValueError("Duplicate identifiers in disease specificity inputs")
eligible = u.loc[u.index.isin(s.index)]
scores = s.loc[eligible.index]
if scores.empty or not np.isfinite(scores.to_numpy()).all():
    raise ValueError("Disease specificity has empty or nonfinite data")
scores.index = pd.Index(eligible.entrez, name="entrez")
scores.to_csv(snakemake.output[0], sep="\t")
write_json(snakemake.log[0], {"genes": {"input": len(u), "output": len(scores),
                                        "outside_variant_eligibility": len(u) - len(scores)},
                             "groups": {"input": s.shape[1], "output": scores.shape[1]}})
