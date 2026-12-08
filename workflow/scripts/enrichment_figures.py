"""Create table-only figures for the completed enrichment analysis."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap, PowerNorm
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from seismic_ts2.io import write_json

i, out = snakemake.input, snakemake.output
colors = {"AD": "#0072B2", "PD": "#E69F00", "ALS": "#009E73"}
labels = {"microglial cell": "ocular microglial cell",
          "supporting cell of vestibular epithelium": "vestibular supporting cell"}
threshold = snakemake.config["stats"]["fdr"]
assoc = pd.read_csv(i.associations, sep="\t")
assoc["disease"] = assoc.trait.str.split("_").str[0]
primary = assoc.loc[assoc.label.eq("primary")].sort_values("p")
groups = pd.read_csv(i.groups, sep="\t")
chemistry = pd.read_parquet(Path(i.cube, "groups.parquet"), columns=["n", "assay"]).groupby("assay").n.sum()
controls = pd.read_csv(i.controls, sep="\t")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "figure.dpi": 140})


def save(fig, path):
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


fig, (ax, bx) = plt.subplots(1, 2, figsize=(9, 3.3), layout="constrained")
small = groups.n_cells.lt(100) | groups.n_donors.eq(2)
ax.scatter(groups.loc[~small, "n_cells"], groups.loc[~small, "n_donors"], s=19, alpha=.65,
           color="#577f91", label="Other primary groups")
ax.scatter(groups.loc[small, "n_cells"], groups.loc[small, "n_donors"], s=23,
           color="#a94f31", marker="^", label=f"2 donors or <100 cells (n = {small.sum()})")
ax.set_yticks([2, 5, 10, 15, 20, int(groups.n_donors.max())])
ax.legend(frameon=False, fontsize=7.5, loc="upper left")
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
    target_row = table.loc[table.cell_type.eq(target)].iloc[0]
    control_name = "Type 2 diabetes" if trait.startswith("T2D") else "LDL cholesterol"
    target_name = "Pancreatic beta cell" if trait.startswith("T2D") else "Hepatocyte"
    rank = int(controls.loc[controls.trait.eq(trait), "pvalue"].lt(target_row.pvalue).sum()) + 1
    ax.set(xlabel="−log₁₀ BH FDR", title=f"{control_name}\n{target_name} ranked {rank} (q = {target_row.FDR:.2g})")
fig.legend(handles=[Line2D([], [], marker="s", ls="", color="#0072B2", label="Prespecified target"),
                    Line2D([], [], ls="--", color="#4B5563", label="BH FDR = 0.05")],
           loc="outside lower center", ncol=2, frameon=False)
save(fig, out.controls)

top = list(dict.fromkeys(name for trait in colors for name in primary.loc[primary.disease.eq(trait), "cell_type"].head(4)))
p = primary.pivot(index="disease", columns="cell_type", values="p").loc[list(colors), top]
q = primary.pivot(index="disease", columns="cell_type", values="fdr").loc[list(colors), top]
display_p, display_q = p.T, q.T
fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
heat = ax.imshow(-np.log10(display_p), aspect="auto", cmap="Blues")
ax.set_xticks(range(len(display_p.columns)), display_p.columns)
ax.set_yticks(range(len(top)), [labels.get(x, x) for x in top])
for y, x in np.ndindex(display_p.shape):
    value = display_p.iloc[y, x]
    mark = "*" if display_q.iloc[y, x] < threshold else ""
    ax.text(x, y, f"{value:.2g}{mark}", color="white" if heat.norm(-np.log10(value)) > .58 else "#182331",
            ha="center", va="center", fontsize=8)
fig.colorbar(heat, ax=ax, label="−log₁₀ one-sided p", shrink=.85)
ax.set_title("Leading four cell types per trait  ·  one-sided p (* BH q < 0.05)")
save(fig, out.heatmap)

fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.8), layout="constrained")
for ax, (trait, color) in zip(axes, colors.items(), strict=True):
    d = primary.loc[primary.disease.eq(trait)]
    rank = np.arange(1, len(d) + 1)
    hits = d.fdr.lt(threshold).to_numpy()
    signal = -np.log10(d.p.to_numpy())
    boundary = -np.log10(threshold * rank / len(d))
    ax.scatter(rank[~hits], signal[~hits], s=11, color="#98A2B1")
    ax.scatter(rank[hits], signal[hits], s=14, color=color)
    ax.plot(rank, boundary, color="#9d4f32", ls="--", linewidth=1)
    leaders = [f"{n}  {labels.get(name, name)}" for n, name in enumerate(d.cell_type.head(3), 1)]
    ax.text(.98, .96, "\n".join(leaders), transform=ax.transAxes, ha="right", va="top",
            fontsize=7.3, linespacing=1.45)
    ax.set(title=f"{trait} · {hits.sum()}/{len(d)}", xlabel="Cell-type rank by p",
           ylabel="−log₁₀ one-sided p", ylim=(0, max(signal.max(), boundary.max()) * 1.08))
fig.legend(handles=[Line2D([], [], marker="o", ls="", color="#98A2B1", label="Primary test"),
                    Line2D([], [], marker="o", ls="", color="#0072B2", label="BH FDR < 0.05"),
                    Line2D([], [], ls="--", color="#9d4f32", label="BH 0.05 boundary")],
           loc="outside lower center", ncol=3, frameon=False)
save(fig, out.ranked)

ad = assoc.loc[assoc.disease.eq("AD")]
ad_primary = primary.loc[primary.disease.eq("AD")]
ad_hits = ad_primary.loc[ad_primary.fdr.lt(threshold), "cell_type"].tolist()
models = [
    ("primary", "no_APOE", "Exclude\nAPOE"),
    ("primary", "no_MHC", "Exclude\nMHC"),
    ("primary", "covariate_adj", "Adjust\ncovariates"),
    ("chem_3p_only", "primary", "3′ assay\nonly"),
    ("no_testis", "primary", "Exclude\ntestis"),
    ("no_eye_microglia", "primary", "Exclude ocular\nmicroglia"),
]
columns = {}
for variant, analysis, name in models:
    frame = ad.loc[ad.spec_variant.eq(variant) & ad.analysis.eq(analysis)].set_index("cell_type", verify_integrity=True)
    columns[name] = frame.fdr.reindex(ad_hits)
gp = pd.read_csv(i.gp, sep="\t").set_index("cell_type", verify_integrity=True)
columns["LD-aware\nMAGMA"] = gp.fdr.reindex(ad_hits)
q_grid = pd.DataFrame(columns, index=ad_hits)
lodo = ad.loc[ad.spec_variant.str.startswith("lodo_") & ad.analysis.eq("primary")]
cell_counts = lodo.groupby("spec_variant").n_cells.sum()
informative = cell_counts.index[cell_counts.ne(ad_primary.n_cells.sum())]
donor_q = lodo.pivot(index="cell_type", columns="spec_variant", values="fdr").loc[ad_hits, informative]
tile = np.where(q_grid.isna(), 2, np.where(q_grid.lt(threshold), 1, 0))
fig, ax = plt.subplots(figsize=(10.5, 6.9), layout="constrained")
palette = ["#eef1f3", "#286781", "#d0c8bd"]
ax.imshow(tile, cmap=ListedColormap(palette), vmin=0, vmax=2, aspect="auto")
for y, x in zip(*np.where(q_grid.isna()), strict=True):
    ax.text(x, y, "—", ha="center", va="center", color="#433b34")
for y, cell in enumerate(ad_hits):
    passed = donor_q.loc[cell].lt(threshold).sum()
    tested = donor_q.loc[cell].notna().sum()
    ax.text(len(columns)+.1, y, f"{passed}/{tested}", ha="center", va="center",
            fontsize=8.5, weight="bold" if passed == len(informative) else "normal")
ax.set_xlim(-.5, len(columns)+.75)
ax.set_xticks([*range(len(columns)), len(columns)+.1],
              [*columns, "Donor omissions\npassed/tested"], fontsize=8)
ax.set_yticks(range(len(ad_hits)), [labels.get(name, name) for name in ad_hits], fontsize=8)
ax.xaxis.tick_top()
ax.tick_params(axis="both", length=0)
ax.set_xticks(np.arange(-.5, len(columns), 1), minor=True)
ax.set_yticks(np.arange(-.5, len(ad_hits), 1), minor=True)
ax.grid(which="minor", color="white", linewidth=1.4)
ax.tick_params(which="minor", length=0)
ax.spines[:].set_visible(False)
ax.set_title(f"Robustness of the {len(ad_hits)} primary AD associations", pad=12, weight="bold")
fig.legend(handles=[Line2D([], [], marker="s", ls="", color=c, label=l, markersize=9)
                    for c, l in zip(palette, ["BH q < 0.05", "BH q ≥ 0.05", "Group omitted"], strict=True)],
           loc="outside lower center", ncol=3, frameon=False)
save(fig, out.forest)

genes = pd.read_csv(i.genes, sep="\t")
symbols = genes[["entrez", "symbol"]].drop_duplicates().set_index("entrez", verify_integrity=True).symbol
genes = genes.loc[genes.trait.str.startswith("AD_") & genes.spec_variant.eq("primary")]
fig, axes = plt.subplots(1, 3, figsize=(11.6, 4.3), width_ratios=[1.6, 1, 1], layout="constrained")
for ax, trait, path in zip(axes, colors, i.influences, strict=True):
    trait_primary = primary.loc[primary.disease.eq(trait)]
    top_type = trait_primary.cell_type.iloc[0]
    has_hit = trait_primary.fdr.lt(threshold).any()
    d = pd.read_csv(path, sep="\t").query("cell_type == @top_type").copy()
    if has_hit:
        d = d.sort_values("specificity")
        points = ax.scatter(d.zstat, d.dfbetas, s=5, c=d.specificity, cmap="viridis",
                            norm=PowerNorm(.5, vmin=0), alpha=.75, linewidth=0)
        fig.colorbar(points, ax=ax, location="bottom", shrink=.8, aspect=24, pad=.025,
                     ticks=MaxNLocator(nbins=4), label="Cell-type specificity")
        drivers = d.nlargest(8, "dfbetas").sort_values("dfbetas")
        ax.set_xlim(d.zstat.min()-1, d.zstat.max()+6.5)
        targets = np.linspace(drivers.dfbetas.min()-.028, drivers.dfbetas.max()+.033, len(drivers))
        for (_, gene), y in zip(drivers.iterrows(), targets, strict=True):
            ax.annotate(symbols.loc[gene.gene], xy=(gene.zstat, gene.dfbetas),
                        xytext=(d.zstat.max()+2.0, y), fontsize=7.7, va="center",
                        arrowprops={"arrowstyle": "-", "color": "#53636d", "lw": .6, "shrinkA": 1})
    else:
        ax.scatter(d.zstat, d.dfbetas, s=4, c="#828a91", alpha=.35, linewidth=0)
    ax.axhline(2 / np.sqrt(len(d)), ls="--", color="#59636a", linewidth=.9)
    ax.set(title=f"{trait} · {top_type}\n{'Primary association' if has_hit else 'No primary association'}",
           xlabel="MAGMA gene z-score")
    ax.title.set_fontsize(9)
axes[0].set_ylabel("Influence on slope (DFBETAS)")
fig.supxlabel("Dashed line = 2/√N. Genes with near-zero specificity form the narrow diagonal band.",
              fontsize=8)
save(fig, out.influence)

# Rank unique genes across the two leading myeloid groups using positive slope influence.
leading_groups = ad_primary.cell_type.head(2)
drivers = (genes.loc[genes.cell_type.isin(leading_groups)].sort_values("dfbetas", ascending=False)
           .drop_duplicates("entrez").head(10))
contrasts = ["hepatocyte", "type i pneumocyte", "retinal bipolar neuron"]
specificity = pd.read_csv(i.specificity, sep="\t", usecols=["entrez", *ad_hits, *contrasts])
matrix = specificity.set_index("entrez", verify_integrity=True).loc[drivers.entrez, [*ad_hits, *contrasts]].T
if not np.isfinite(matrix).all().all() or not ((matrix >= 0) & (matrix <= 1)).all().all():
    raise ValueError("Specificity scores must be finite and lie between zero and one")
fig, ax = plt.subplots(figsize=(8.3, 7.0), layout="constrained")
heat = ax.imshow(matrix, cmap="YlGnBu", norm=PowerNorm(.5, vmin=0), aspect="auto")
ax.set_xticks(range(len(drivers)), drivers.symbol, rotation=40, ha="left", rotation_mode="anchor", fontsize=8)
ax.xaxis.tick_top()
ax.set_yticks(range(len(matrix)), [labels.get(name, name).replace("type i pneumocyte", "type I pneumocyte")
                                  for name in matrix.index], fontsize=8)
ax.tick_params(length=0)
ax.axhline(len(ad_hits)-.5, color="#25313b", lw=1.8)
ax.set_title("Specific expression of genes driving AD myeloid enrichment", weight="bold", pad=10)
ax.set_ylabel("Primary AD hits in p-value order, then three nonimmune contrasts", fontsize=8)
fig.colorbar(heat, ax=ax, shrink=.67, label="Primary seismic specificity")
save(fig, out.specificity)
write_json(snakemake.log[0], {"associations": len(assoc), "primary_tests": len(primary),
                             "groups": len(groups), "limited_groups": int(small.sum()),
                             "ad_primary_hits": len(ad_hits), "informative_donors": len(informative),
                             "specificity_genes": len(drivers), "figures": len(out)})
