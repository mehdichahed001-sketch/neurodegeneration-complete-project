"""Create table-only figures for the completed enrichment analysis."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from seismic_ts2.io import write_json

i, out = snakemake.input, snakemake.output
colors = {"AD": "#0072B2", "PD": "#E69F00", "ALS": "#009E73"}
labels = {"microglial cell": "ocular microglial cell"}
threshold = snakemake.config["stats"]["fdr"]
assoc = pd.read_csv(i.associations, sep="\t")
assoc["disease"] = assoc.trait.str.split("_").str[0]
primary = assoc.loc[assoc.label.eq("primary")].sort_values("p")
groups = pd.read_csv(i.groups, sep="\t")
chemistry = pd.read_parquet(Path(i.cube, "groups.parquet"), columns=["n", "assay"]).groupby("assay").n.sum()
controls = pd.read_csv(i.controls, sep="\t")
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "figure.dpi": 140})


def save(fig, path):
    fig.savefig(path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


fig, (ax, bx) = plt.subplots(1, 2, figsize=(9, 3.3), layout="constrained")
ax.scatter(groups.n_cells, groups.n_donors, s=19, alpha=0.55, color="#0072B2")
ax.set(xscale="log", xlabel="Cells per cell type", ylabel="Donors per cell type",
       title=f"Primary atlas groups (n = {len(groups)})")
bars = bx.barh(["3′ droplet" if "3Prime" in label else "5′ droplet" for label in chemistry.index],
               chemistry.to_numpy() / 1000, color=["#0072B2", "#009E73"])
bx.bar_label(bars, fmt="%.0f", padding=2)
bx.set(xlabel="Eligible cells (thousands)", title="Chemistry after cell QC")
save(fig, out.atlas)

fig, axes = plt.subplots(1, 2, figsize=(10, 3.7), layout="constrained")
for ax, (trait, target) in zip(axes, [("T2D_bundled", "type b pancreatic cell"), ("LDL_zenodo", "hepatocyte")],
                               strict=True):
    table = controls.loc[controls.trait.eq(trait)].nsmallest(6, "pvalue")
    if target not in set(table.cell_type):
        table = pd.concat([table, controls.loc[controls.trait.eq(trait) & controls.cell_type.eq(target)]])
    ax.barh(table.cell_type, -np.log10(table.FDR), color=np.where(table.cell_type.eq(target), "#0072B2", "#B5BDC6"))
    ax.invert_yaxis()
    ax.axvline(-np.log10(threshold), ls="--", color="#4B5563")
    ax.set(xlabel="−log₁₀ BH FDR", title="Type 2 diabetes" if trait.startswith("T2D") else "LDL cholesterol")
save(fig, out.controls)

top = list(dict.fromkeys(name for trait in colors for name in primary.loc[primary.disease.eq(trait), "cell_type"].head(4)))
p = primary.pivot(index="disease", columns="cell_type", values="p").loc[list(colors), top]
q = primary.pivot(index="disease", columns="cell_type", values="fdr").loc[list(colors), top]
fig, ax = plt.subplots(figsize=(8.5, 4.2), layout="constrained")
heat = ax.imshow(-np.log10(p), aspect="auto", cmap="Blues")
ax.set_xticks(range(len(top)), [labels.get(x, x) for x in top], rotation=45, ha="right")
ax.set_yticks(range(3), p.index)
for y, x in zip(*np.where(q.to_numpy() < threshold), strict=True):
    ax.text(x, y, "*", color="white" if -np.log10(p.iloc[y, x]) > 9 else "#182331", ha="center", va="center")
fig.colorbar(heat, ax=ax, label="−log₁₀ one-sided p")
ax.set_title("Primary associations across trait-leading cell types (* BH FDR < 0.05)")
save(fig, out.heatmap)

fig, axes = plt.subplots(1, 3, figsize=(10, 3.1), sharey=True, layout="constrained")
for ax, (trait, color) in zip(axes, colors.items(), strict=True):
    d = primary.loc[primary.disease.eq(trait)]
    rank = np.arange(1, len(d) + 1)
    ax.scatter(rank, -np.log10(d.p), s=11, color=np.where(d.fdr.lt(threshold), color, "#98A2B1"))
    ax.plot(rank, -np.log10(threshold * rank / len(d)), color="#4B5563", ls="--", linewidth=1)
    ax.set(title=trait, xlabel="Rank by p")
axes[0].set_ylabel("−log₁₀ one-sided p")
save(fig, out.ranked)

models = [
    ("primary", "primary", "Primary"),
    ("primary", "no_APOE", "Exclude APOE region"),
    ("primary", "no_MHC", "Exclude MHC"),
    ("primary", "covariate_adj", "Covariate-adjusted"),
    ("no_testis", "primary", "Exclude testis"),
    ("chem_3p_only", "primary", "3′ droplets only"),
    ("no_eye_microglia", "primary", "Exclude ocular microglia"),
]
fig, axes = plt.subplots(1, 3, figsize=(9, 3.6), sharex=True, sharey=True, layout="constrained")
for ax, cell_type in zip(axes, primary.loc[primary.disease.eq("AD"), "cell_type"].head(3), strict=True):
    ad = assoc.loc[assoc.disease.eq("AD") & assoc.cell_type.eq(cell_type)].set_index(["spec_variant", "analysis"])
    rows = ad.loc[[(variant, analysis) for variant, analysis, _ in models]]
    pos = np.arange(len(models))
    ax.errorbar(rows.beta, pos, xerr=rows.se, fmt="o", color=colors["AD"], capsize=3, ms=4)
    ax.set(xlabel="Slope ± SE", title=cell_type)
axes[0].set_yticks(np.arange(len(models)), [name for _, _, name in models])
axes[0].invert_yaxis()
save(fig, out.forest)

fig, axes = plt.subplots(1, 3, figsize=(9.3, 3.1), layout="constrained")
for ax, (trait, color), path in zip(axes, colors.items(), i.influences, strict=True):
    top_type = primary.loc[primary.disease.eq(trait), "cell_type"].iloc[0]
    d = pd.read_csv(path, sep="\t").query("cell_type == @top_type")
    called = d.is_influential.eq(True)
    ax.scatter(d.zstat, d.dfbetas, s=4, alpha=.35, c=np.where(called, color, "#98A2B1"), rasterized=True)
    ax.axhline(2 / np.sqrt(len(d)), ls="--", color="#4B5563", linewidth=1)
    ax.set(title=f"{trait}\n{top_type}", xlabel="MAGMA z")
axes[0].set_ylabel("Slope DFBETAS")
save(fig, out.influence)
write_json(snakemake.log[0], {"associations": len(assoc), "primary_tests": len(primary),
                             "groups": len(groups), "figures": len(out)})
