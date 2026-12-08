"""Build the primary report tables from the released association and influence fits."""

import json
from pathlib import Path

import pandas as pd

from seismic_ts2.io import write_json


i = snakemake.input
association = pd.read_csv(i.associations, sep="\t")
primary = association.loc[association.label.eq("primary")].copy()
primary["disease"] = primary.trait.str.split("_").str[0]
threshold = snakemake.config["stats"]["fdr"]
ad = primary.loc[primary.disease.eq("AD")].sort_values("p")
hits = ad.loc[ad.fdr.lt(threshold)]

g1 = json.loads(Path(i.g1).read_text())
controls = pd.read_csv(i.control_tests, sep="\t").set_index(["trait", "cell_type"])
targets = []
for control in json.loads(Path(i.g2).read_text())["controls"]:
    for target in control["target_results"]:
        label = target["cell_type"]
        row = controls.loc[(control["trait"], label)]
        label = {"type b pancreatic cell": "pancreatic beta cell"}.get(label, label)
        targets.append(f"{control['trait'].split('_')[0]} {label} (rank {int(row['rank'])}, q = {row.FDR:.3g})")

predictions = {"AD": "Myeloid enrichment", "PD": "Weak or null enrichment", "ALS": "Likely null in TS2"}
lines = [
    f"The sparse specificity implementation agreed with seismicGWAS across {len(g1['spearman'])} tested cell types "
    f"(maximum absolute difference {g1['max_abs_delta']:.3g}). Both prespecified controls passed: "
    + " and ".join(targets) + ". The leading LDL cell was the duodenal enterocyte. Intestinal synthesis of "
    "apolipoprotein B48 makes this ranking biologically plausible. [Human enterocyte study](https://pubmed.ncbi.nlm.nih.gov/1472017/)",
    "",
    "**Predictions recorded before analysis and observed primary results**",
    "",
    "| Trait | Prediction | Hits / tested | Leading cell type | Slope (SE) | One-sided p | BH q |",
    "|:---|:--------------------|:------|:--------------------------|------:|-----:|-----:|",
]
for trait, prediction in predictions.items():
    tests = primary.loc[primary.disease.eq(trait)].sort_values("p")
    lead = tests.iloc[0]
    lines.append(f"| {trait} | {prediction} | {tests.fdr.lt(threshold).sum()}/{len(tests)} | {lead.cell_type} | "
                 f"{lead.beta:.2f} ({lead.se:.2f}) | {lead.p:.3g} | {lead.fdr:.3g} |")
lines.extend([
    "", "**All primary AD associations**, ranked by one-sided p. Cell and donor counts describe the tested TS2 group. "
    "R² is the fraction of variance in gene-level MAGMA scores explained by specificity.", "",
    "| Rank | Cell type | Cells | Donors | BH q | R² (%) |",
    "|---:|:----------------------------------|--------:|-----:|--------:|-----:|",
])
for rank, row in enumerate(hits.itertuples(), start=1):
    label = {"microglial cell": "ocular microglial cell", "b cell": "B cell",
             "regulatory t cell": "regulatory T cell", "cd4-positive, alpha-beta thymocyte": "CD4-positive, alpha-beta thymocyte",
             "langerhans cell": "Langerhans cell"}.get(row.cell_type, row.cell_type)
    lines.append(f"| {rank} | {label} | {row.n_cells:,} | {row.n_donors} | {row.fdr:.3g} | {100 * row.r2:.3f} |")

influence = pd.read_csv(i.influence, sep="\t")
labels = ["intermediate monocyte", "macrophage"]
selected = influence.loc[influence.trait.eq(ad.trait.iloc[0]) & influence.spec_variant.eq("primary")
                         & influence.cell_type.isin(labels) & influence.is_influential]
top = selected.sort_values("dfbetas", ascending=False).drop_duplicates("entrez").head(10)
slopes = selected.pivot(index="entrez", columns="cell_type", values="dfbetas")
lines.extend([
    "", "{{< pagebreak >}}", "", "### Which genes contribute to the AD slopes?", "",
    "A positive DFBETAS measures how much the fitted slope falls when one gene is removed, in standard-error units. "
    "The table ranks ten distinct genes by their largest positive DFBETAS in either of the two leading cell types. "
    "MAGMA z is shared across cells. The influence threshold is $2/\\sqrt{N}$.", "",
    "| Gene | MAGMA z | Intermediate monocyte DFBETAS | Macrophage DFBETAS |",
    "|:---------|------:|------------------:|------------------:|",
])
for row in top.itertuples():
    values = [slopes.at[row.entrez, label] for label in labels]
    shown = ["—" if pd.isna(v) else f"{v:.3f}" for v in values]
    lines.append(f"| {row.symbol} | {row.zstat:.2f} | {shown[0]} | {shown[1]} |")
lines.extend([
    "", "Several of these genes lie at established AD loci, including *CR1*, *TREM2*, the *MS4A* cluster and "
    "*SLC24A4*. A high influence value identifies a contributor to this regression. Correlated neighbours can share "
    "the same GWAS signal, so the table alone cannot resolve causal genes. "
    "[Bellenguez et al.](https://doi.org/10.1038/s41588-022-01024-z)", "",
    "![Primary TS2 expression specificity for the ten genes above, across the 18 AD-associated groups and three "
    "non-immune comparisons. The score measures concentration of expression across the primary atlas groups.]"
    "(figures/F8_gene_specificity.png){width=72%}",
])
Path(snakemake.output[0]).write_text("\n".join(lines) + "\n", encoding="utf-8")
write_json(snakemake.log[0], {"primary_tests": len(primary), "associations": len(association),
                              "ad_hits": len(hits), "influential_genes_displayed": len(top)})
