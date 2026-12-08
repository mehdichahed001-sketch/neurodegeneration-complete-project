"""Figures and a table-backed summary on the prespecified display axes."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import load, require, sha, tsv

NAMES = dict(zip(["AD_bellenguez2022", "PD_nalls2019", "ALS_vanrheenen2021_EUR", "lbd", "ftd", "hd"],
                 ["AD", "PD", "ALS", "LBD", "FTD", "HD modifier"], strict=True))
FEATURED = {"AD_bellenguez2022": "intermediate monocyte", "lbd": "myeloid dendritic cell",
            "hd": "type i pneumocyte"}
BLUE, RUST, DARK, GRAY = "#21648a", "#b04e2f", "#1e2b33", "#8b9aa3"


def hollow(ax, text):
    ax.set_axis_off()
    ax.text(.5, .5, text, transform=ax.transAxes, ha="center", va="center", wrap=True)


def save(fig, path):
    fig.savefig(path, dpi=300, facecolor="white")
    plt.close(fig)


def ld_summary(highlighted, path):
    """Show the strongest deleted block for each prespecified comparison."""
    records = {(name, label): (block, float(effect), genes)
               for name, label, block, effect, genes in highlighted}
    fig, ax = plt.subplots(figsize=(9.2, 3.5))
    fig.subplots_adjust(left=.34, right=.74, top=.83, bottom=.28)
    labels = []
    for y, (trait, cell_type) in enumerate(FEATURED.items()):
        name = NAMES[trait]
        labels.append(f"{name} · {cell_type}")
        row = records.get((name, cell_type))
        if row is None:
            ax.text(.05, y, "Held at LD gate", va="center", color=GRAY)
            continue
        _, change, genes = row
        ax.plot([0, change], [y, y], color=BLUE if abs(change) >= 1 else GRAY, linewidth=1.5)
        ax.scatter(change, y, s=55, color=BLUE if abs(change) >= 1 else GRAY, zorder=3)
        ax.text(1.04, y, f"{change:+.3g} SE · {genes} genes removed",
                transform=ax.get_yaxis_transform(), va="center", fontsize=8)
    ax.axvline(0, color=DARK, linewidth=.8)
    for bound in (-1, 1):
        ax.axvline(bound, color=RUST, linewidth=.9, linestyle="--")
    ax.set(yticks=range(len(labels)), yticklabels=labels, xlim=(-1.2, 1.2),
           xlabel="Signed change in slope / full-fit SE")
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0, pad=8)
    ax.grid(axis="x", color="#e7edf0", linewidth=.6)
    ax.set_axisbelow(True)
    fig.suptitle("LD-block deletion · strongest block per prespecified cell type", fontweight="bold")
    fig.text(.5, .05, "Dashed lines: descriptive |change| = 1 SE threshold; no p-value is implied",
             ha="center", fontsize=8)
    save(fig, path)


def publish(i, o, cfg, *, figures_only=False, skip_ld=False):
    if skip_ld and not figures_only:
        raise ValueError("LD figure can only be skipped for figure-only rendering")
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
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "text.color": DARK, "axes.labelcolor": DARK,
                         "xtick.color": DARK, "ytick.color": DARK,
                         "axes.edgecolor": GRAY, "axes.spines.top": False,
                         "axes.spines.right": False})

    highlighted = []
    if not skip_ld:
        for trait, label in FEATURED.items():
            table = pd.read_parquet(i.ld[traits.index(trait)], filters=[("cell_type", "=", label)])
            if table.empty:
                continue
            top = table.loc[table.absolute_rank.eq(1)].iloc[0]
            highlighted.append((NAMES[trait], label, f"chr{int(top.chr)}:{int(top.start):,}–{int(top.stop):,}",
                                f"{top.standardized_change:.3g}", int(top.genes_removed)))
        ld_summary(highlighted, o.ld)

    fig, ax = plt.subplots(figsize=(11, 3.8), layout="constrained")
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
            ax.text(col, row, (f"{fdr:.2g}*" if fdr < alpha else f"{fdr:.2g}") if np.isfinite(fdr) else "held",
                    ha="center", va="center", fontsize=8,
                    fontweight="bold" if fdr < alpha else "normal",
                    color="white" if abs(score[row, col]) > .55 * vmax else "#202328")
    fig.colorbar(img, ax=ax, label="Standardized partial slope")
    ax.set_title("Conditional MAGMA · cell text is BH q; * marks q < 0.05 across 36 contrasts", loc="left")
    save(fig, o.magma)

    fig, ax = plt.subplots(figsize=(7.4, 2.7), layout="constrained")
    if controls.empty:
        hollow(ax, "Controls held at the donor specificity gate")
    else:
        for j, row in enumerate(cg["controls"]):
            if row["q"] is not None:
                ax.scatter(row["q"], j, s=45, color=BLUE if row["passed"] else RUST)
                ax.annotate(f"q={row['q']:.2g}; {row['donors']} donors", (row["q"], j),
                            xytext=(8, 0), textcoords="offset points", va="center", fontsize=8)
        ax.axvline(alpha, linewidth=.8, color=RUST, linestyle="--")
        ax.set(xscale="log", xlim=(max(1e-16, min([.01]+[r["q"] for r in cg["controls"] if r["q"] is not None])/4), 1.1),
               yticks=range(len(cg["controls"])), yticklabels=[r["target"] for r in cg["controls"]],
               xlabel="Within-control BH q · dashed line at 0.05", title="Donor-balanced positive-control gate")
        ax.set_ylim(len(cg["controls"]) - .5, -.5)
    save(fig, o.controls)

    fig, axes = plt.subplots(2, 3, figsize=(9, 6.1), layout="constrained")
    for ax, path, qc in zip(axes.ravel(), i.donor, donors, strict=True):
        ax.set_title(NAMES[qc["trait"]], loc="left", fontweight="bold")
        table = tsv(path)
        if table.empty:
            hollow(ax, "Held at donor control gate")
        else:
            ax.scatter(table.frozen_beta, table.beta, s=10, color=BLUE, alpha=.55, linewidth=0)
            extent = max(np.nanmax(np.abs(table[["frozen_beta", "beta"]].to_numpy())) * 1.08, .1)
            ax.plot([-extent, extent], [-extent, extent], color=RUST, linewidth=.8, linestyle="--")
            ax.axvline(0, linewidth=.5, color=GRAY)
            ax.axhline(0, linewidth=.5, color=GRAY)
            ax.set(xlim=(-extent, extent), ylim=(-extent, extent), aspect="equal")
    fig.supxlabel("Frozen cell-weighted slope")
    fig.supylabel("Donor-balanced slope")
    fig.suptitle("Donor weighting sensitivity · dashed line is unchanged slope", fontweight="bold")
    save(fig, o.donor)

    if figures_only:
        return {"figures": 3 if skip_ld else 4}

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
