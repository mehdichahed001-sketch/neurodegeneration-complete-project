"""Render report figures as PNGs from checked evidence tables."""
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path("results/integrated-synthesis")
BLUE, RED, DARK, GRAY = "#21648a", "#ad492c", "#172c3b", "#687884"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"text.color":DARK,"axes.labelcolor":DARK,
                     "axes.edgecolor":"#adbdc7","xtick.color":DARK,"ytick.color":DARK,
                     "axes.titleweight":"bold"})


def save(fig, stem):
    output = ROOT / "figures" / f"{stem}.png"
    fig.savefig(output, dpi=300, facecolor="white")
    plt.close(fig)


def f1(facts):
    columns = ["primary","gene_property","donor_balanced","hpa_centered","hpa_rank","ts2_centered","ts2_rank"]
    display = ["Seismic", "LD-aware\nMAGMA", "Donor-\nbalanced", "Centered", "Rank", "Centered", "Rank"]
    rows = facts["counts_table"]
    fig, ax = plt.subplots(figsize=(10, 3.95))
    fig.subplots_adjust(left=.02, right=.98, top=.97, bottom=.05)
    ax.axis("off")
    ax.set(xlim=(-1.45, 6.55), ylim=(-1.18, 7.5))
    for x, title in [(1, "TS2 specificity"), (3.5, "HPA brain expression"), (5.5, "TS2 expression")]:
        ax.text(x, 7.08, title, weight="bold", ha="center")
    ax.text(-1.4, 6.4, "Endpoint", weight="bold", va="center")
    for j, label in enumerate(display):
        ax.text(j, 6.4, label, ha="center", va="center")
    for i, row in enumerate(rows):
        y = 5.35 - i - (.30 if i >= 3 else 0)
        ax.text(-1.4, y, row["endpoint"], va="center")
        for j, key in enumerate(columns):
            n = facts["basics"][row["trait"]]["slots"][key]
            ax.text(j, y, f"{row[key]} / {n}", ha="center", va="center")
    for y in [5.85, 2.7, -.43]:
        ax.axhline(y, color="#aab9c3", lw=.75)
    ax.text(-1.4, -.97, "Rows below the divider are exploratory. No cell type passed the pooled extension threshold (441 tests).", fontsize=8.5)
    save(fig, "fig1_endpoint_discoveries")


def f2(facts):
    rows = facts["plot_data"]["selected_ad"]
    fig, axes = plt.subplots(2, 2, figsize=(8.8, 4.2))
    fig.subplots_adjust(left=.26, right=.97, top=.80, bottom=.17, wspace=.28, hspace=.95)
    panels = [
        ("hpa_brain", "HPA brain", ["microglia", "macrophages & monocytes"]),
        ("ts2_body_ocular", "TS2 body and ocular", ["intermediate monocyte", "macrophage"]),
    ]
    for i, (atlas, title, labels) in enumerate(panels):
        for j, (predictor, xlabel) in enumerate([("primary", "Centered log expression"), ("rank_sensitivity", "Centered fractional rank")]):
            ax = axes[i, j]
            points = {r["cell_type"]: r for r in rows if r["atlas"] == atlas and r["predictor"] == predictor}
            beta = np.array([points[label]["beta"] for label in labels])
            se = np.array([points[label]["se"] for label in labels])
            ax.axvline(0, color=GRAY, ls="--", lw=.8, zorder=1)
            ax.errorbar(beta, [0, 1], xerr=1.96 * se, fmt="o", color=BLUE, capsize=3, ms=5)
            ax.set_ylim(1.6, -.6)
            ax.set_yticks([0, 1], labels if j == 0 else ["", ""])
            ax.tick_params(axis="y", length=0)
            ax.spines[["left", "top", "right"]].set_visible(False)
            ax.tick_params(axis="x", labelsize=8)
            ax.grid(axis="x", color="#e8edef", zorder=0)
            ax.margins(x=.12)
            if i == 0:
                ax.set_title(xlabel, fontsize=10, pad=20)
            if j == 0:
                ax.text(-.73, 1.09, title, transform=ax.transAxes, weight="bold", fontsize=10)
    fig.text(.61, .02, "MAGMA slope (change in gene Z per unit of predictor), 95% CI", ha="center", fontsize=9)
    save(fig, "fig2_ad_myeloid")


def f3(facts):
    hd = facts["hd"]["row"]
    masks = {item["analysis"]:item["fdr"] for item in facts["plot_data"]["hd"]}
    lines = [("Within HD (147 tests)",masks["primary"]),("Exclude HTT region",masks["no_HTT_region"]),
             ("Exclude MHC",masks["no_MHC"]),("Donor-balanced seismic",hd["donor_q"]),
             ("Pooled extension (441 tests)",hd["extension_pooled_primary_q"]),("Mean-adjusted MAGMA",hd["gp_q"]),
             ("TS2 aggregate · centered",hd["aggregate_primary_q"]),("TS2 aggregate · rank",hd["aggregate_rank_q"])]
    fig, (a,b) = plt.subplots(1,2,figsize=(10.4,4.3),gridspec_kw={"width_ratios":[1,1.45]})
    fig.subplots_adjust(left=.215,right=.98,wspace=.92,top=.89,bottom=.21)
    for ax in (a,b):
        ax.grid(axis="x",color="#edf0f2")
        ax.set_axisbelow(True)
        ax.spines[["top","right","left"]].set_visible(False)
        ax.tick_params(axis="y",length=0,pad=5,labelsize=8)
    a.set_title("A   HD modifier · Type I pneumocyte",loc="left",fontsize=9.5)
    a.axvline(.05,color=GRAY,ls="--",lw=1)
    a.scatter([q for _,q in lines],np.arange(len(lines)),color=GRAY,s=26)
    a.set_yticks(np.arange(len(lines)),[name for name,_ in lines])
    a.invert_yaxis()
    a.set_xscale("log")
    a.set_xticks([.01,.05,.1,.5,1],[".01",".05",".1",".5","1"],fontsize=8)
    a.set_xlim(.004,1)
    a.set_xlabel("Adjusted p-value (q)")
    panel = sorted(facts["plot_data"]["pd_ts2_primary_hits"], key=lambda r:r["primary_beta_std"], reverse=True)
    b.set_title("B   PD · TS2 centered discoveries",loc="left",fontsize=9.5)
    for i,row in enumerate(panel):
        p,r = row["primary_beta_std"],row["rank_beta_std"]
        b.scatter(p,i,color=BLUE,s=22)
        b.scatter(r,i,marker="D",color=RED,s=20)
    b.set_yticks(range(len(panel)),[r["cell_type"].replace(" cell of ", " · ") for r in panel])
    b.tick_params(axis="y",labelsize=7.5)
    b.invert_yaxis()
    b.set_xlabel("Standardized coefficient")
    b.set_xlim(0, .037)
    b.legend(handles=[Line2D([],[],marker="o",color=BLUE,ls="",label="Centered"),
                      Line2D([],[],marker="D",color=RED,ls="",label="Rank")],
             loc="upper center",bbox_to_anchor=(.48,-.15),ncol=2,frameon=False,fontsize=8)
    save(fig, "fig3_model_sensitivity")


def main():
    facts = json.loads((ROOT / "facts.json").read_text())
    (ROOT / "figures").mkdir(exist_ok=True)
    for render in (f1, f2, f3):
        render(facts)


if __name__ == "__main__":
    main()
