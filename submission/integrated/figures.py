"""Render vector figures from checked report inputs, with PNG copies for the PDF."""
from pathlib import Path
import json
import os

os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path("results/integrated-synthesis")
BLUE, RED, DARK, GRAY = "#21648a", "#ad492c", "#172c3b", "#687884"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"text.color":DARK,"axes.labelcolor":DARK,
                     "axes.edgecolor":"#adbdc7","xtick.color":DARK,"ytick.color":DARK,
                     "svg.fonttype":"none","svg.hashsalt":"integrated-synthesis","pdf.fonttype":42,"axes.titleweight":"bold"})


def save(fig, stem):
    for suffix in ("pdf", "svg", "png"):
        output = ROOT / "figures" / f"{stem}.{suffix}"
        fig.savefig(output, dpi=300, facecolor="white", metadata={"Creator":"Integrated synthesis"})
        if suffix == "svg":
            output.write_text("\n".join(line.rstrip() for line in output.read_text().splitlines()) + "\n")
    plt.close(fig)


def f1(facts):
    columns = ["primary","gene_property","donor_balanced","hpa_centered","hpa_rank","ts2_centered","ts2_rank"]
    display = ["Seismic","MAGMA\nmean-adjusted","Seismic\ndonor-balanced","HPA\ncentered","HPA\nrank","TS2\ncentered","TS2\nrank"]
    display_counts = facts["counts_table"]
    a = np.array([[r[k] for k in columns] for r in display_counts])
    totals = facts["basics"][display_counts[0]["trait"]]["slots"]
    fig, ax = plt.subplots(figsize=(9.05,3.55))
    fig.subplots_adjust(left=.20, right=.98, bottom=.07, top=.66)
    shades = ["#f0f3f5","#cfe2ec","#84b5cf","#32769b","#1a5372"]
    ax.imshow(a, cmap=ListedColormap(shades), norm=BoundaryNorm([-.5,.5,2.5,7.5,15.5,22], len(shades)), aspect="auto")
    ax.set_xticks(range(len(columns)), [f"{title}\n({totals[k]} tests)" for title,k in zip(display,columns)], fontsize=9, linespacing=1.3)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(a)), [r["endpoint"] for r in display_counts])
    ax.tick_params(length=0, pad=8)
    ax.set_xticks(np.arange(-.5,len(columns)), minor=True)
    ax.set_yticks(np.arange(-.5,len(a)), minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(which="minor", length=0)
    for (row,col), count in np.ndenumerate(a):
        ax.text(col,row,str(count),ha="center",va="center",weight="bold", color="white" if count >= 8 else DARK)
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.text(1.5/7,1.42,"Original TS2 and enhancement", transform=ax.transAxes, weight="bold",ha="center",fontsize=10)
    ax.text(5/7,1.42,"Aggregated-expression MAGMA", transform=ax.transAxes,weight="bold",ha="center",fontsize=10)
    ax.axvline(2.5,color=DARK,lw=1)
    save(fig, "fig1_endpoint_discoveries")


def f2(facts):
    rows = facts["plot_data"]["selected_ad"]
    fig, axes = plt.subplots(2,1,figsize=(8.5,3.0))
    fig.subplots_adjust(left=.28,right=.94,bottom=.27,top=.88,hspace=.85)
    for ax, atlas, title, labels in [
        (axes[0],"hpa_brain","A   HPA brain",["microglia","macrophages & monocytes"]),
        (axes[1],"ts2_body_ocular","B   TS2 body and ocular",["intermediate monocyte","macrophage"]),
    ]:
        ax.axvline(0,color="#b4bdc4",lw=1)
        ax.grid(axis="x",color="#ebeff2")
        for j,label in enumerate(labels):
            points = [r for r in rows if r["atlas"] == atlas and r["cell_type"] == label]
            xs = [r["beta_std"] for r in points]
            ax.plot(xs,[j,j],color="#82939e",lw=1.2,zorder=1)
            for r in points:
                is_rank = r["predictor"] != "primary"
                chosen = r["q"] < .05
                ax.scatter(r["beta_std"],j,marker="D" if is_rank else "o",s=46,zorder=2,
                           facecolor=(RED if is_rank else BLUE) if chosen else "white",
                           edgecolor=RED if is_rank else BLUE, linewidth=1.1)
        ax.set_title(title,loc="left",fontsize=10,pad=5)
        ax.set_yticks(range(len(labels)), labels)
        ax.set_ylim(len(labels)-.5,-.5)
        ax.set_xlim(-.002,.075)
        ax.spines[["top","right","left"]].set_visible(False)
        ax.tick_params(axis="y",length=0,pad=10)
    axes[1].set_xlabel("Standardized coefficient")
    fig.legend(handles=[Line2D([],[],marker="o",color=BLUE,ls="",label="Centered"),
                        Line2D([],[],marker="D",color=RED,ls="",label="Rank"),
                        Line2D([],[],marker="o",color=DARK,mfc="white",ls="",label="q ≥ 0.05")],
               loc="lower center",bbox_to_anchor=(.60,-.005),ncol=3,frameon=False,fontsize=9)
    save(fig, "fig2_ad_myeloid")


def f3(facts):
    hd = facts["hd"]["row"]
    masks = {item["analysis"]:item["fdr"] for item in facts["plot_data"]["hd"]}
    lines = [("Primary seismic",masks["primary"]),("Exclude HTT region",masks["no_HTT_region"]),
             ("Exclude MHC",masks["no_MHC"]),("Donor-balanced seismic",hd["donor_q"]),
             ("Pooled extension primary",hd["extension_pooled_primary_q"]),("Mean-adjusted MAGMA",hd["gp_q"]),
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
    a.scatter([q for _,q in lines],np.arange(len(lines)),color=[BLUE if q < .05 else GRAY for _,q in lines],s=26)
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
        b.plot([p,r],[i,i],color="#a2abb2",lw=1)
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


def f4(facts):
    mol = facts["molecular"]
    c = mol["candidate_counts"]
    fig, axes = plt.subplots(2,1,figsize=(8.5,2.55))
    fig.subplots_adjust(left=.28,right=.97,top=.91,bottom=.08,hspace=.85)
    for i,(ax,lengths,title,labels,colors) in enumerate([
        (axes[0],(c["primary_eligible"],c["complex_region_hold"]),"Frozen gene selection",
         ("eligible","held"),(BLUE,RED)),
        (axes[1],(mol["unavailable"],mol["held"]),"Candidate–source decisions",
         ("unavailable","held"),(GRAY,RED)),
    ]):
        total = sum(lengths)
        ax.set_xlim(0,total)
        ax.set_ylim(-.6,1.25)
        ax.barh(0,lengths[0],height=.6,color=colors[0])
        ax.barh(0,lengths[1],left=lengths[0],height=.6,color=colors[1])
        ax.text(lengths[0]/2,0,f"{lengths[0]} {labels[0]}",ha="center",va="center",color="white",weight="bold")
        if i == 0:
            ax.text(lengths[0]+lengths[1]/2,0,f"{lengths[1]} {labels[1]}",ha="center",va="center",color="white",weight="bold")
        else:
            ax.annotate(f"{lengths[1]} {labels[1]}",xy=(total-.5,.25),xytext=(total,.85),ha="right",va="center",
                        arrowprops={"arrowstyle":"-","color":RED},color=RED,weight="bold")
            ax.text(0,-.50,f"Production colocalization fits  {mol['prod']}",va="top",weight="bold")
        ax.text(-.025,.29,title,transform=ax.transAxes,ha="right",va="center",weight="bold",fontsize=9)
        ax.axis("off")
    save(fig,"fig4_molecular_coverage")


def main():
    facts = json.loads((ROOT / "facts.json").read_text())
    (ROOT / "figures").mkdir(exist_ok=True)
    for render in (f1,f2,f3,f4):
        render(facts)


if __name__ == "__main__":
    main()
