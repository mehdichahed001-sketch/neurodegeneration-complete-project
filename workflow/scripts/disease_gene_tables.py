"""Collect descriptive risk and influential genes for the report."""

import pandas as pd

from seismic_ts2.io import write_json

universe = pd.read_csv(snakemake.input.universe, sep="\t", dtype={"entrez": str})
if universe.empty or universe.entrez.duplicated().any():
    raise ValueError("Empty or duplicated gene universe")
alpha = snakemake.config["stats"]["fdr"]
gene_rows = []
for trait, path in zip(snakemake.params.traits, snakemake.input.magma, strict=True):
    scores = pd.read_csv(path, sep=r"\s+", dtype={"GENE": str}).set_index("GENE")
    scores = scores.loc[universe.entrez]
    significant = scores.loc[scores.P < alpha / len(universe), ["ZSTAT", "P"]].reset_index()
    significant = significant.rename(columns={"GENE": "entrez", "ZSTAT": "z", "P": "p"})
    significant = significant.merge(universe[["entrez", "symbol"]], on="entrez", validate="one_to_one")
    gene_rows.append(significant.assign(trait=trait, n_genes=len(universe), bonferroni=alpha / len(universe)))
risks = pd.concat(gene_rows, ignore_index=True).sort_values(["trait", "p"])

influence = []
for (trait, variant), path in zip(snakemake.params.fits, snakemake.input.influence, strict=True):
    genes = pd.read_csv(path, sep="\t", dtype={"gene": str})
    flagged = genes.loc[genes.is_influential.eq(True)].rename(columns={"gene": "entrez"})
    flagged = flagged.merge(universe[["entrez", "symbol"]], on="entrez", validate="many_to_one")
    influence.append(flagged.assign(trait=trait, spec_variant=variant))
flagged = pd.concat(influence, ignore_index=True)
risks.to_csv(snakemake.output.risk, sep="\t", index=False)
flagged.to_csv(snakemake.output.influence, sep="\t", index=False)
write_json(snakemake.log[0], {"genes": {"universe": len(universe), "risk_by_trait": risks.groupby("trait").size().to_dict(),
                                        "influential_rows": len(flagged)}})
