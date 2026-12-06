"""Summarize donor-omission support for every significant primary association."""

import pandas as pd

from seismic_ts2.io import write_json

d = pd.read_csv(snakemake.input[0], sep="\t")
threshold = snakemake.config["stats"]["fdr"]
primary = d.loc[d.label.eq("primary") & d.fdr.lt(threshold), ["trait", "cell_type", "p", "fdr", "beta"]]
donors = {name for name in snakemake.params.variants if name.startswith("lodo_")}
lodo = d.loc[d.spec_variant.isin(donors) & d.analysis.eq("primary")]
rows = []
for hit in primary.itertuples(index=False):
    tests = lodo.loc[lodo.trait.eq(hit.trait) & lodo.cell_type.eq(hit.cell_type)]
    support = tests.fdr.lt(threshold)
    rows.append({
        "trait": hit.trait, "cell_type": hit.cell_type, "primary_p": hit.p, "primary_fdr": hit.fdr,
        "primary_beta": hit.beta, "total_omissions": len(donors), "tested_omissions": len(tests),
        "significant_omissions": int(support.sum()), "fraction_significant": support.sum() / len(donors),
        "missing_omissions": "|".join(sorted(donors - set(tests.spec_variant))) or "none",
    })
pd.DataFrame(rows, columns=["trait", "cell_type", "primary_p", "primary_fdr", "primary_beta",
                             "total_omissions", "tested_omissions", "significant_omissions",
                             "fraction_significant", "missing_omissions"]).to_csv(snakemake.output[0], sep="\t", index=False)
write_json(snakemake.log[0], {"primary_significant": len(primary), "output": len(rows), "omissions": len(donors)})
