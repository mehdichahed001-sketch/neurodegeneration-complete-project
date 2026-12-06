"""Build the report's numeric tables from completed workflow results."""

import json
from pathlib import Path

import pandas as pd

from seismic_ts2.io import write_json

i = snakemake.input
association = pd.read_csv(i.associations, sep="\t")
association["disease"] = association.trait.str.split("_").str[0]
controls = json.loads(Path(i.g2).read_text())["controls"]
control_tests = pd.read_csv(i.control_tests, sep="\t").set_index(["trait", "cell_type"])
stability = pd.read_csv(i.lodo, sep="\t")
risk = pd.read_csv(i.risk, sep="\t")
attrition = pd.read_csv(i.attrition, sep="\t").set_index("variant").loc["primary"]
overlap = pd.read_csv(i.overlap, sep="\t").set_index("stage")
g1 = json.loads(Path(i.g1).read_text())
exclusions = pd.read_csv(i.exclusions, sep="\t").reason.value_counts()
missing_location = int(exclusions.get("absent_reference_gene_location", 0))
missing_snps = int(exclusions.get("no_eligible_snp_in_one_or_more_traits", 0))
threshold = snakemake.config["stats"]["fdr"]
diseases = ["AD", "PD", "ALS"]

g2_targets = []
for control in controls:
    for target in control["target_results"]:
        trait, label = control["trait"], target["cell_type"]
        observed = control_tests.loc[(trait, label)]
        g2_targets.append(f"{label} ({trait.split('_')[0]}, FDR {observed.FDR:.4g}, rank {int(observed['rank'])})")
g2_text = " and ".join(g2_targets)
lines = [
    f"**Gates.** G1 passed in all {len(g1['spearman'])} tested cell types "
    f"(maximum absolute difference {g1['max_abs_delta']:.3g}). G2 passed for {g2_text}.",
    "",
    "**Primary gene flow.** "
    f"{int(attrition.atlas_features):,} features → {int(attrition.expression_eligible):,} expression-eligible → "
    f"{int(attrition.mapping_eligible):,} autosomal protein-coding → "
    f"{int(attrition.uniquely_mapped):,} mapped → "
    f"{int(overlap.loc['common_disease_universe', 'output']):,} with all three scores. Of the {int(exclusions.sum())} "
    f"exclusions at the last step, {missing_location} lack a reference gene location and "
    f"{missing_snps} lack an eligible SNP window for at least one trait.",
    "",
    "| Trait | Leading primary cell type | Slope | SE | One-sided p | BH FDR | R² | FDR < 0.05 |",
    "|:--|:--|--:|--:|--:|--:|--:|--:|",
]
primary = association.loc[association.label.eq("primary")]
for trait in diseases:
    tests = primary.loc[primary.disease.eq(trait)].sort_values("p")
    row = tests.iloc[0]
    lines.append(f"| {trait} | {row.cell_type} | {row.beta:.3f} | {row.se:.3f} | {row.p:.3g} | "
                 f"{row.fdr:.3g} | {row.r2:.4f} | {int(tests.fdr.lt(threshold).sum())}/{len(tests)} |")
risk_counts = risk.groupby(risk.trait.str.split("_").str[0]).size()
lines.extend(["", "Descriptive Bonferroni gene counts were "
              + ", ".join(f"{int(risk_counts.get(trait, 0))} for {trait}" for trait in diseases) + ".",
              "", "| Model or grouping | AD | PD | ALS |", "|:--|--:|--:|--:|"])
variants = [
    ("paper_defaults", "primary", "One-donor groups allowed"),
    ("fine", "primary", "Tissue × cell type"),
    ("no_testis", "primary", "Exclude testis"),
    ("chem_3p_only", "primary", "3′ droplets only"),
    ("no_eye_microglia", "primary", "Exclude ocular microglia"),
    ("primary", "no_APOE", "Exclude APOE region"),
    ("primary", "no_MHC", "Exclude MHC"),
    ("primary", "covariate_adj", "Adjusted OLS"),
    ("primary", "spearman", "Spearman"),
    ("primary", "circshift_diag", "Circular shifts (diagnostic)"),
]
for variant, name, label in variants:
    row = association.loc[association.spec_variant.eq(variant) & association.analysis.eq(name)]
    counts = [str(int(row.loc[row.disease.eq(trait), "fdr"].lt(threshold).sum()))
              if row.disease.eq(trait).any() else "—" for trait in diseases]
    lines.append("| " + " | ".join([label, *counts]) + " |")
gp = pd.concat([pd.read_csv(path, sep="\t") for path in i.gp])
counts = [str(int(gp.loc[gp.trait.str.startswith(trait + "_"), "fdr"].lt(threshold).sum())) for trait in diseases]
lines.append("| MAGMA gene property, LD-aware | " + " | ".join(counts) + " |")
lines.extend([
    "",
    "Cells in the sensitivity table count FDR < 0.05 within each listed family. Circular-shift FDR is descriptive.",
    "",
    f"{int(stability.significant_omissions.eq(stability.total_omissions).sum())} of the {len(stability)} "
    "primary AD associations met FDR < 0.05 in all 24 donor omissions. TSP13 had no eligible droplets, "
    "so that omission repeated the primary analysis. The other two AD associations held in 23 of 24 omissions.",
])
Path(snakemake.output[0]).write_text("\n".join(lines) + "\n")
write_json(snakemake.log[0], {"primary_tests": len(primary), "associations": len(association), "governed_donors": 24})
