"""Record separate endpoint decisions plus the frozen secondary cross-endpoint family."""
import json

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from seismic_ts2.io import write_json

i, o = snakemake.input, snakemake.output
table = pd.concat([pd.read_csv(x, sep="\t") for x in i.associations], ignore_index=True)
keys = ["trait", "spec_variant", "analysis", "cell_type"]
if table.duplicated(keys).any():
    raise ValueError("Duplicate planned association tests")
table.to_csv(o.associations, sep="\t", index=False, na_rep="NA", compression="gzip")
primary = table[table.label.eq("primary")].copy()
if not primary.groupby("trait").size().eq(147).all() or set(primary.trait) != set(snakemake.params.endpoints):
    raise ValueError("Cross-endpoint slots do not cover the admission manifest")
primary["fdr_across_admitted_primary"] = np.where(primary.p.notna(),
    false_discovery_control(primary.p.fillna(1.0)), np.nan)
primary.sort_values(["trait", "p", "cell_type"]).to_csv(o.primary, sep="\t", index=False, na_rep="NA")
lodo = table[table.spec_variant.str.startswith("lodo_")].copy()
primary_hits = primary[primary.fdr.lt(.05)][["trait", "cell_type"]]
rows = []
for hit in primary_hits.itertuples(index=False):
    tests = lodo.loc[lodo.trait.eq(hit.trait) & lodo.cell_type.eq(hit.cell_type)]
    rows.append({"trait": hit.trait, "cell_type": hit.cell_type, "planned_donors": 24,
                 "estimable": int(tests.p.notna().sum()), "retained_fdr": int(tests.fdr.lt(.05).sum()),
                 "fraction_of_24": tests.fdr.lt(.05).sum() / 24})
pd.DataFrame(rows, columns=["trait", "cell_type", "planned_donors", "estimable",
                           "retained_fdr", "fraction_of_24"]).to_csv(o.lodo, sep="\t", index=False)
complement = pd.concat([pd.read_csv(x, sep="\t") for x in i.complement], ignore_index=True)
notes = []
for trait, p in primary.groupby("trait"):
    gp = complement.loc[complement.trait.eq(trait)]
    n_sig = int(p.fdr.lt(.05).sum())
    selected = p[p.fdr.lt(.05)] if n_sig else p.nsmallest(3, "p")
    notes.append({"trait": trait, "primary_tests": len(p), "primary_fdr_lt_0_05": n_sig,
                  "cross_endpoint_fdr_lt_0_05": int(p.fdr_across_admitted_primary.lt(.05).sum()),
                  "magma_gene_property_fdr_lt_0_05": int(gp.fdr.lt(.05).sum()),
                  "both_fdr_lt_0_05": int(p.loc[p.fdr.lt(.05), "cell_type"].isin(
                      gp.loc[gp.fdr.lt(.05), "cell_type"]).sum()),
                  "reported_primary_rows": json.loads(selected[["cell_type", "n_genes", "beta",
                      "se", "p", "fdr", "r2"]].to_json(orient="records"))})
write_json(o.summary, {"endpoint_summaries": notes, "tests": len(table)})
write_json(snakemake.log[0], {"tests": len(table), "primary_tests": len(primary), "endpoints": len(notes)})
