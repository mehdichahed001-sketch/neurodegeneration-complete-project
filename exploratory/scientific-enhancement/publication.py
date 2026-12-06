"""Figures and a table-backed summary on the prespecified display axes."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import load, require, sha, tsv

NAMES = dict(zip(["AD_bellenguez2022", "PD_nalls2019", "ALS_vanrheenen2021_EUR", "lbd", "ftd", "hd"],
                 ["AD", "PD", "ALS", "LBD", "FTD", "HD"], strict=True))
FEATURED = {"AD_bellenguez2022": "intermediate monocyte", "lbd": "myeloid dendritic cell",
            "hd": "type i pneumocyte"}


def hollow(ax, text):
    ax.set_axis_off()
    ax.text(.5, .5, text, transform=ax.transAxes, ha="center", va="center", wrap=True)


def save(fig, path):
    fig.savefig(path, dpi=200, facecolor="white")
    plt.close(fig)


def publish(i, o, cfg):
    traits = cfg["endpoints"]
    alpha = cfg["shared"]["alpha"]
    ld_qc = [load(path) for path in i.ld_qc]
    for status, path in zip(ld_qc, i.ld_gate, strict=True):
        if status["passed"]:
            gate = load(path)
            require(gate["passed"] and any(row["status"] == "passed" for row in gate["direct_refits"].values()),
                    "LD publication requires executed direct-refit evidence for each accepted endpoint")
    magma = tsv(i.magma)
    controls = tsv(i.control)
    cg = load(i.control_qc)
    donors = [load(path) for path in i.donor_qc]
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "font.size": 9})

    fig, axes = plt.subplots(3, 1, figsize=(9, 6.3), layout="constrained")
    highlighted = []
    for ax, (trait, label) in zip(axes, FEATURED.items(), strict=True):
        table = pd.read_parquet(i.ld[traits.index(trait)], filters=[("cell_type", "=", label)])
        ax.set_title(f"{NAMES[trait]} · {label}", loc="left")
        if table.empty:
            hollow(ax, "Held at the LD validation gate")
            continue
        table = table.sort_values(["chr", "start"])
        y = table.standardized_change.to_numpy()
        color = np.where(table.chr % 2, "#2a637e", "#6392a7")
        ax.scatter(np.arange(len(y)), y, c=color, s=6, alpha=.85, linewidth=0)
        ax.axhline(0, color="#404852", linewidth=.65)
        ax.axhline(1, color="#82868b", linewidth=.65, linestyle="--")
        ax.axhline(-1, color="#82868b", linewidth=.65, linestyle="--")
        ticks = table.reset_index(drop=True).groupby("chr").apply(lambda g: np.mean(g.index), include_groups=False)
        ax.set(xticks=ticks.to_numpy(), xticklabels=ticks.index, ylabel="Slope change / full SE")
        top = table.loc[table.absolute_rank.eq(1)].iloc[0]
        highlighted.append((NAMES[trait], label, f"chr{int(top.chr)}:{int(top.start):,}–{int(top.stop):,}",
                            f"{top.standardized_change:.3g}", int(top.genes_removed)))
    axes[-1].set_xlabel("GRCh37 chromosome")
    save(fig, o.ld)

    fig, ax = plt.subplots(figsize=(11, 3.6), layout="constrained")
    q = magma.pivot(index="trait", columns="contrast", values="q").loc[traits]
    score = magma.pivot(index="trait", columns="contrast", values="beta_std").loc[traits].to_numpy(dtype=float)
    vmax = max(.005, np.nanmax(np.abs(score))) if np.isfinite(score).any() else .005
    cmap = matplotlib.colormaps["RdBu_r"].copy()
    cmap.set_bad("#d9dde1")
    img = ax.imshow(score, aspect="auto", cmap=cmap, vmin=-vmax, vmax=vmax)
    labels = magma.loc[magma.trait.eq(traits[0])].sort_values("contrast")
    ax.set(xticks=range(len(labels)),
           xticklabels=[f"{r.target}\n| {r.comparator}" for r in labels.itertuples()],
           yticks=range(len(traits)), yticklabels=[NAMES[t] for t in traits])
    for row in range(len(traits)):
        for col in range(len(labels)):
            fdr = q.iloc[row, col]
            ax.text(col, row, f"{fdr:.2g}" if np.isfinite(fdr) else "held",
                    ha="center", va="center", fontsize=8,
                    color="white" if abs(score[row, col]) > .55 * vmax else "#202328")
    fig.colorbar(img, ax=ax, label="Standardized partial slope")
    ax.set_title("Conditional MAGMA · labels show q from the 36-test family", loc="left")
    save(fig, o.magma)

    fig, ax = plt.subplots(figsize=(7.4, 2.7), layout="constrained")
    if controls.empty:
        hollow(ax, "Controls held at the donor specificity gate")
    else:
        for j, row in enumerate(cg["controls"]):
            if row["q"] is not None:
                ax.scatter(row["q"], j, s=45, color="#217787" if row["passed"] else "#b15a2d")
        ax.axvline(alpha, linewidth=.8, color="#404852", linestyle="--")
        ax.set(xscale="log", xlim=(max(1e-16, min([.01]+[r["q"] for r in cg["controls"] if r["q"] is not None])/4), 1.1),
               yticks=range(len(cg["controls"])), yticklabels=[r["target"] for r in cg["controls"]],
               xlabel="Within-control BH q", title="Donor-balanced positive controls")
    save(fig, o.controls)

    fig, axes = plt.subplots(2, 3, figsize=(9, 5.4), layout="constrained")
    for ax, path, qc in zip(axes.ravel(), i.donor, donors, strict=True):
        ax.set_title(NAMES[qc["trait"]], loc="left")
        table = tsv(path)
        if table.empty:
            hollow(ax, "Held at donor control gate")
        else:
            ax.scatter(table.frozen_beta, table.beta, s=8, color="#217787", alpha=.6)
            ax.axvline(0, linewidth=.55, color="#68737d")
            ax.axhline(0, linewidth=.55, color="#68737d")
            ax.set(xlabel="Frozen cell-weighted slope", ylabel="Donor-balanced slope")
    save(fig, o.donor)

    rows = ["# Scientific enhancement results", "",
            "The frozen design governs three follow-up tracks on the existing data. "
            "The original primary decisions remain in their respective releases.", "",
            "## LD-block influence", "",
            "| Endpoint | Genes | Occupied blocks | Deletions | Flagged | Unestimable |", "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for row in ld_qc:
        name = NAMES[row["trait"]]
        if row["passed"]:
            rows.append(f"| {name} | {row['genes']:,} | {row['occupied_blocks']:,} | {row['deletions']:,} | "
                        f"{row['flagged']:,} | {row['unestimable']:,} |")
        else:
            rows.append(f"| {name} | Held | Held | 0 | — | — |")
    rows += ["", "The table flags absolute slope changes of at least one frozen full-fit SE. "
             "Block deletions are descriptive gene-row sensitivity checks. Coordinates are zero-based and half-open.", "",
             "| Prespecified comparison | Most influential block | Signed change / SE | Genes removed |",
             "| --- | --- | ---: | ---: |"]
    rows.extend(f"| {name} · {label} | {block} | {effect} | {n} |" for name, label, block, effect, n in highlighted)
    rows += ["", "[LD influence figure](figures/ld_blocks.png)", "", "## Conditional MAGMA", "",
             f"The single declared family has {len(magma)} slots, {magma.p.notna().sum()} estimable contrasts, "
             f"and {magma.q.lt(alpha).sum()} results at FDR < {alpha:g}. "
             "Each contrast adjusts for the reciprocal cell property and mean expression.", ""]
    for row in magma.loc[magma.q.lt(alpha)].itertuples():
        rows.append(f"- {NAMES[row.trait]} · {row.target} given {row.comparator} (β {row.beta:.4g}, SE {row.se:.4g}, q {row.q:.4g}).")
    if (~magma.status.eq("estimated")).any():
        for reason, group in magma.loc[~magma.status.eq("estimated")].groupby("reason", dropna=False):
            rows.append(f"- {len(group)} held slots · {reason}.")
    rows += ["", "[Conditional results](conditional_magma.tsv) · [Figure](figures/conditional_magma.png)", "",
             "## Donor-balanced seismic", ""]
    for row in cg["controls"]:
        value = f"{row['q']:.4g}" if row["q"] is not None else "missing"
        rows.append(f"- {row['target']} ({row['donors']} paired donors), q {value}. Gate {'pass' if row['passed'] else 'fail'}.")
    if cg["passed"]:
        rows += ["", "| Endpoint | Planned tests | Estimated | FDR <0.05 |", "| --- | ---: | ---: | ---: |"]
        rows.extend(f"| {NAMES[row['trait']]} | {row['tests']} | {row['estimated']} | {row['hits']} |" for row in donors)
    else:
        rows += ["", "The donor-balanced control gate held the disease track. No donor-balanced disease tests were run."]
    rows += ["", "[Control tables](donor/controls.tsv) · [Control figure](figures/donor_controls.png) · "
             "[Disease track figure](figures/donor_sensitivity.png)", "",
             "## Provenance", "",
             "[Frozen design, implementation and verified inputs](qc/provenance.json) · "
             "[Output checksums](checksums.sha256)", ""]
    Path(o.report).write_text("\n".join(rows))
    files = sorted(set(map(str, i)) | {str(o[name]) for name in ("report", "ld", "magma", "controls", "donor")})
    Path(o.manifest).write_text("".join(f"{sha(path)}  {path}\n" for path in files))
    return {"files": len(files), "figures": 4, "ld_deletions": sum(row["deletions"] for row in ld_qc),
            "magma_planned": len(magma), "donor_control_tests": len(controls),
            "donor_disease_tests": sum(row["tests"] for row in donors)}
