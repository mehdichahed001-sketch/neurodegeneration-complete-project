"""Build the extension figures and report tables from completed model outputs."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from seismic_ts2.io import write_json


def read_tsv(path):
    return pd.read_csv(path, sep="\t")

i, o = snakemake.input, snakemake.output
primary = read_tsv(i.primary)
associations = read_tsv(i.associations)
lodo = read_tsv(i.lodo)
stats = json.loads(Path(i.summary).read_text())
traits = snakemake.params.endpoints
annotations = pd.read_parquet(i.annotations, columns=["entrez", "symbol"]).dropna()
symbols = annotations.drop_duplicates("entrez", keep=False).set_index("entrez").symbol
complement = pd.concat([read_tsv(path) for path in i.complement], ignore_index=True)
display_names = {"lbd": "LBD", "ftd": "FTD", "hd": "HD modifier"}
palette = dict.fromkeys(display_names, "#21648a")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.spines.top": False, "axes.spines.right": False})

figures = Path(o.ranked).parent
figures.mkdir(parents=True, exist_ok=True)
ranked_fig, ranked_axes = plt.subplots(1, len(traits), figsize=(10, 3.3), layout="constrained")
sensitivity_fig, sensitivity_axes = plt.subplots(1, len(traits), figsize=(10, 3.7), layout="constrained")
influence_fig, influence_axes = plt.subplots(1, len(traits), figsize=(10, 3.4), layout="constrained")
qc_rows, primary_rows, complement_rows, bonf_tables = [], [], [], []
for idx, trait in enumerate(traits):
    name, color = display_names[trait], palette[trait]
    p = primary.loc[primary.trait.eq(trait)].sort_values("p")
    a = associations.loc[associations.trait.eq(trait)]
    lead = p.iloc[0]
    selected = p.loc[p.fdr.lt(.05)] if p.fdr.lt(.05).any() else p.head(3)
    gp = complement.loc[complement.trait.eq(trait)].set_index("cell_type")
    magmaqc = json.loads(Path(i.magma_qc[idx]).read_text())
    coverage = json.loads(Path(i.gene_gate[idx]).read_text())
    equivalence = json.loads(Path(i.equivalence[idx]).read_text())
    gene_qc = next(row for row in coverage["variants"] if row["variant"] == "primary")
    snps = magmaqc["snps"]
    qc_rows.append([name, f"{snps['eligible_common']:,}", f"{snps['magma_valid_reference']:,}",
                    f"{magmaqc['total_loss_fraction']:.2%}",
                    f"{gene_qc['scored']:,} / {gene_qc['denominator']:,}",
                    f"{gene_qc['loss_fraction']:.2%}", f"{equivalence['traits'][0]['max_beta_delta']:.2g}"])

    ranked = ranked_axes[idx]
    ranks = np.arange(1, len(p) + 1)
    signal = -np.log10(p.p.to_numpy())
    boundary = -np.log10(.05 * ranks / len(p))
    ranked.plot(ranks, boundary, color="#9d4f32", linestyle="--", linewidth=1)
    hits = p.fdr.lt(.05)
    ranked.scatter(ranks[~hits], signal[~hits], s=10, color="#98A2B1")
    ranked.scatter(ranks[hits], signal[hits], s=18, color=color, zorder=3)
    ranked.set(title=f"{name} · {hits.sum()}/{len(p)}", xlabel="Cell-type rank by p",
               ylabel="−log₁₀ one-sided p", ylim=(0, max(signal.max(), boundary.max()) * 1.08))

    sensitivity = sensitivity_axes[idx]
    family = a.loc[a.cell_type.eq(lead.cell_type) & a.beta.notna() & a.label.ne("diagnostic")]
    variants = {"primary": "Primary", "paper_defaults": "One-donor minimum",
                "no_testis": "Exclude testis", "chem_3p_only": "3′ chemistry"}
    masks = {"no_APOE": "Exclude APOE", "no_MHC": "Exclude MHC",
             "no_MAPT_region": "Exclude 17q inversion", "no_HTT_region": "Exclude HTT",
             "covariate_adj": "Covariate-adjusted"}
    non_lodo = family.loc[family.spec_variant.isin(variants)]
    labels, rows = [], []
    for mapping, column in ((variants, "spec_variant"), (masks, "analysis")):
        for key, label in mapping.items():
            candidate = non_lodo.loc[non_lodo[column].eq(key)]
            if column == "spec_variant":
                candidate = candidate.loc[candidate.analysis.eq("primary")]
            if len(candidate):
                rows.append(candidate.iloc[0])
                labels.append(label)
    fits = pd.DataFrame(rows)
    for j, row in enumerate(fits.itertuples()):
        sensitivity.errorbar(row.beta, j, xerr=row.se, fmt="o", markersize=4,
                             color=color if row.fdr < .05 else "#737b84", capsize=2)
    sensitivity.axvline(0, color="#9ca3ab", linewidth=1)
    sensitivity.set(yticks=range(len(labels)), yticklabels=labels, xlabel="OLS slope ± SE",
                    title=f"{name} · {lead.cell_type}")
    sensitivity.title.set_fontsize(9)
    sensitivity.invert_yaxis()
    sensitivity.tick_params(axis="y", labelsize=7.5)

    influence = influence_axes[idx]
    genes = pd.read_csv(i.influence[idx], sep="\t", dtype={"gene": str})
    leading_genes = genes.loc[genes.cell_type.eq(lead.cell_type)]
    flagged = leading_genes.is_influential
    influence.scatter(leading_genes.zstat[~flagged], leading_genes.dfbetas[~flagged],
                      s=3, color="#a0a8af", alpha=.4, rasterized=True)
    influence.scatter(leading_genes.zstat[flagged], leading_genes.dfbetas[flagged],
                      s=7, color=color, alpha=.6)
    influence.axhline(2 / np.sqrt(lead.n_genes), color="#737b84", linestyle="--", linewidth=1)
    influence.set(title=f"{name} · {lead.cell_type}\n{'primary FDR hit' if hits.any() else 'no primary FDR hit'}",
                  xlabel="MAGMA gene z-score")
    influence.title.set_fontsize(9)

    for row in selected.itertuples():
        gp_row = gp.loc[row.cell_type]
        primary_rows.append([name, row.cell_type, f"{row.beta:.3f}", f"{row.se:.3f}", f"{row.p:.3g}",
                             f"{row.fdr:.3f}", f"{row.fdr_across_admitted_primary:.3f}",
                             f"{row.r2:.3g}", f"{row.n_genes:,}"])
        flagged_genes = row.top_influential.split("|") if isinstance(row.top_influential, str) else []
        gene_names = ", ".join(symbols.get(gene, gene) for gene in flagged_genes[:3])
        complement_rows.append([name, row.cell_type, f"{gp_row.fdr:.3f}", int(row.n_influential), gene_names])

    scores = pd.read_csv(i.scores[idx], sep=r"\s+", dtype={"GENE": str})
    universe = pd.read_csv(i.specificities[idx], sep="\t", usecols=["entrez"], dtype={"entrez": str})
    selected_scores = scores.loc[scores.GENE.isin(universe.entrez)].copy()
    if len(selected_scores) != lead.n_genes:
        raise ValueError(f"{trait} gene-level reporting denominator differs from the primary fit")
    cutoff = .05 / len(selected_scores)
    bonf = selected_scores.loc[selected_scores.P.lt(cutoff), ["GENE", "ZSTAT", "P"]].sort_values("P")
    bonf.insert(0, "trait", trait)
    bonf.insert(2, "symbol", bonf.GENE.map(symbols))
    bonf["threshold"] = cutoff
    bonf_tables.append(bonf)

ranked_fig.legend(handles=[Line2D([], [], marker="o", ls="", color="#98A2B1", label="Primary test"),
                           Line2D([], [], marker="o", ls="", color="#21648a", label="BH FDR < 0.05"),
                           Line2D([], [], ls="--", color="#9d4f32", label="BH 0.05 boundary")],
                  loc="outside lower center", ncol=3, frameon=False)
sensitivity_fig.legend(handles=[Line2D([], [], marker="o", ls="", color="#737b84", label="q ≥ 0.05"),
                                Line2D([], [], marker="o", ls="", color="#21648a", label="q < 0.05")],
                       loc="outside lower center", ncol=2, frameon=False)
influence_axes[0].set_ylabel("DFBETAS")
for fig, path in ((ranked_fig, o.ranked), (sensitivity_fig, o.sensitivity), (influence_fig, o.influence)):
    fig.savefig(path, dpi=220, facecolor="white")
    plt.close(fig)
pd.concat(bonf_tables).to_csv(o.bonferroni, sep="\t", index=False, na_rep="NA")


def markdown_table(headers, rows):
    return "\n".join(["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
                     + ["| " + " | ".join(map(str, row)) + " |" for row in rows])


pieces = [
    markdown_table(["Endpoint", "Eligible SNPs", "EUR matches", "SNP loss", "Scored / eligible genes",
                    "Gene loss", "Max slope difference"], qc_rows),
    markdown_table(["Endpoint", "Cell type", "β", "SE", "p", "FDR", "Pooled FDR", "R²", "Genes"], primary_rows),
    markdown_table(["Endpoint", "Cell type", "MAGMA FDR", "Flagged genes", "Leading genes"], complement_rows),
]
for path, content in zip((o.qc_table, o.primary_table, o.influence_table), pieces, strict=True):
    Path(path).write_text(content + "\n")
write_json(snakemake.log[0], {"endpoints": len(traits), "input_tests": stats["tests"],
                             "reported_rows": len(primary_rows), "lodo_hit_rows": len(lodo),
                             "bonferroni_genes": {t: len(b) for t, b in zip(traits, bonf_tables, strict=True)},
                             "figures": 3})
