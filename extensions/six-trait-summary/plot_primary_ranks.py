"""Plot all primary seismic tests for the six frozen GWAS endpoints."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


OUTPUT = Path("results/integrated-synthesis/figures/six_endpoint_primary_ranks.png")
FAMILIES = (
    ("AD", "AD_bellenguez2022", Path("results/associations.tsv.gz")),
    ("PD", "PD_nalls2019", Path("results/associations.tsv.gz")),
    ("ALS", "ALS_vanrheenen2021_EUR", Path("results/associations.tsv.gz")),
    ("LBD", "lbd", Path("results/gwas-extension/associations.tsv.gz")),
    ("FTD", "ftd", Path("results/gwas-extension/associations.tsv.gz")),
    ("HD modifier", "hd", Path("results/gwas-extension/associations.tsv.gz")),
)
REQUIRED = {"trait", "spec_variant", "analysis", "label", "cell_type", "p", "fdr"}
ALPHA = 0.05


def load_families():
    cached = {}
    families = []
    for title, trait, path in FAMILIES:
        if path not in cached:
            cached[path] = pd.read_csv(path, sep="\t")
        table = cached[path]
        missing = REQUIRED - set(table.columns)
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        rows = table.loc[
            table.trait.eq(trait)
            & table.spec_variant.eq("primary")
            & table.analysis.eq("primary")
            & table.label.eq("primary")
        ].sort_values("p").reset_index(drop=True)
        if rows.empty or rows.cell_type.duplicated().any():
            raise ValueError(f"{path}: missing or duplicated primary rows for {trait}")
        if not (np.isfinite(rows.p) & rows.p.gt(0) & rows.p.le(1)
                & np.isfinite(rows.fdr) & rows.fdr.between(0, 1)).all():
            raise ValueError(f"{path}: invalid p or FDR for {trait}")
        rank = np.arange(1, len(rows) + 1)
        bh = np.minimum(1, np.minimum.accumulate((rows.p.to_numpy() * len(rows) / rank)[::-1])[::-1])
        if not np.allclose(bh, rows.fdr.to_numpy(), rtol=1e-9, atol=1e-12):
            raise ValueError(f"{path}: stored FDR does not match BH for {trait}")
        families.append((title, rows))
    return families


def main():
    families = load_families()
    pooled_p = np.sort(np.concatenate([rows.p.to_numpy() for _, rows in families[3:]]))
    pooled_rank = np.arange(1, len(pooled_p) + 1)
    pooled_q = np.minimum(1, np.minimum.accumulate((pooled_p * len(pooled_p) / pooled_rank)[::-1])[::-1])
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9,
        "text.color": "#1e2b33", "axes.labelcolor": "#1e2b33",
        "axes.edgecolor": "#87939b", "xtick.color": "#35454e", "ytick.color": "#35454e",
    })
    fig, axes = plt.subplots(3, 2, figsize=(9.6, 8.3), layout="constrained")
    fig.suptitle("Original GWAS (left) and post-hoc extension (right)",
                 fontsize=12, fontweight="bold")
    summary = []
    for number, (ax, (title, rows)) in enumerate(zip([*axes[:, 0], *axes[:, 1]], families, strict=True)):
        rank = np.arange(1, len(rows) + 1)
        signal = -np.log10(rows.p.to_numpy())
        if number < 3:
            cutoff = -np.log10(ALPHA * rank / len(rows))
            selected = rows.fdr.to_numpy() < ALPHA
        else:
            ranks_in_pool = np.searchsorted(pooled_p, rows.p.to_numpy(), side="right")
            cutoff = -np.log10(ALPHA * ranks_in_pool / len(pooled_p))
            selected = pooled_q[ranks_in_pool - 1] < ALPHA
        summary.append(f"{title}: {selected.sum()}/{len(rows)}")
        ax.plot(rank, cutoff, color="#b04e2f", linestyle="--", linewidth=1.1, zorder=1)
        ax.scatter(rank, signal, s=10, color="#8b9aa3", linewidth=0, zorder=2)
        if selected.any():
            ax.scatter(rank[selected], signal[selected], s=17, color="#21648a", linewidth=0, zorder=3)
        ax.set_title(f"{title}  ·  {selected.sum()}/{len(rows)}",
                     loc="left", fontsize=10, fontweight="bold")
        ax.set_xlim(0, len(rows) + 1)
        ax.set_ylim(0, max(signal.max(), cutoff.max()) * 1.07)
        leaders = [f"{idx}  {name.replace('type i pneumocyte', 'type I pneumocyte').replace('supporting cell of vestibular epithelium', 'vestibular supporting cell')}"
                   for idx, name in enumerate(rows.cell_type.head(3), 1)]
        ax.text(.98, .96, "\n".join(leaders), transform=ax.transAxes, ha="right", va="top",
                fontsize=7.4, linespacing=1.4)
        ax.set_xticks([1, 50, 100, len(rows)])
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=3)
    for ax in axes[-1]:
        ax.set_xlabel("Cell-type rank by one-sided p")
    for ax in axes[:, 0]:
        ax.set_ylabel("−log₁₀(one-sided p)")
    fig.supxlabel("BH correction within each original trait (147 tests) and jointly across the extension (441 tests).",
                  fontsize=8)
    fig.legend(handles=[
        Line2D([], [], marker="o", linestyle="", color="#8b9aa3", markersize=5, label="Primary test"),
        Line2D([], [], marker="o", linestyle="", color="#21648a", markersize=5, label="BH FDR < 0.05"),
        Line2D([], [], linestyle="--", color="#b04e2f", label="BH 0.05 boundary"),
    ], loc="outside lower center", ncol=3, frameon=False)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT, dpi=300, facecolor="white")
    plt.close(fig)
    print("; ".join(summary))


if __name__ == "__main__":
    main()
