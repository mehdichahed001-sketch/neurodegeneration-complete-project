"""Assemble the frozen families and plot the complete results."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analysis import DIR, HPA_ID, LOG, PREDICTORS, TS2_ID, bh, load, read, require, sha, write

ATLAS = {HPA_ID: "HPA brain", TS2_ID: "TS2 body and ocular"}
TRAIT = {"AD_bellenguez2022": "AD", "PD_nalls2019": "PD", "ALS_vanrheenen2021_EUR": "ALS",
         "lbd": "LBD", "ftd": "FTD", "hd": "HD modifier"}
TARGETS = {
    "AD_bellenguez2022": {HPA_ID: ["microglia", "macrophages & monocytes"],
                        TS2_ID: ["intermediate monocyte", "macrophage"]},
    "PD_nalls2019": {HPA_ID: ["dopaminergic"]},
    "lbd": {HPA_ID: ["microglia", "macrophages & monocytes", "dopaminergic"],
            TS2_ID: ["myeloid dendritic cell"]},
    "ftd": {HPA_ID: ["forebrain excitatory", "forebrain projection neurons"]},
    "hd": {HPA_ID: ["medium spiny neurons (msn)"], TS2_ID: ["type i pneumocyte"]},
}
COLORS = {HPA_ID: "#276386", TS2_ID: "#92482e"}
DARK, GRAY = "#1e2b33", "#8b9aa3"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "text.color": DARK, "axes.labelcolor": DARK,
                     "xtick.color": DARK, "ytick.color": DARK,
                     "axes.edgecolor": GRAY, "axes.spines.top": False,
                     "axes.spines.right": False})


def save(fig, path):
    fig.savefig(path, dpi=300, facecolor="white")
    plt.close(fig)


def panels(effects, config, path, sensitivity=False):
    fig, axes = plt.subplots(6, 2, figsize=(9.4, 10.8))
    fig.subplots_adjust(left=.14, right=.98, top=.90, bottom=.09, hspace=.42, wspace=.25)
    for j, display in enumerate(ATLAS.values()):
        axes[0, j].set_title(display, fontweight="bold", pad=8)
    for i, endpoint in enumerate(config["endpoints"]):
        for j, (atlas, display) in enumerate(ATLAS.items()):
            ax = axes[i, j]
            selected = effects.loc[effects.endpoint.eq(endpoint) & effects.atlas.eq(atlas)]
            main = selected.loc[selected.predictor.eq("primary")].set_index("VARIABLE")
            rank = selected.loc[selected.predictor.eq("rank_sensitivity")].set_index("VARIABLE")
            if j == 0:
                ax.set_ylabel(TRAIT[endpoint], rotation=0, labelpad=23, fontweight="bold")
            ax.grid(axis="y", color="#e9eef1", linewidth=.6)
            ax.tick_params(labelsize=8)
            if not main.status.eq("tested").any():
                ax.text(.5, .5, "Held at input gate", transform=ax.transAxes, ha="center", va="center")
            elif sensitivity:
                joined = main[["beta_std", "fdr_positive"]].join(rank[["beta_std", "fdr_positive"]], rsuffix="_rank")
                joined = joined.dropna(subset=["beta_std", "beta_std_rank"])
                positive = joined.fdr_positive | joined.fdr_positive_rank
                extent = max(np.abs(joined[["beta_std", "beta_std_rank"]].to_numpy()).max() * 1.08, .001)
                ax.plot([-extent, extent], [-extent, extent], lw=.8, color=GRAY, linestyle="--", zorder=0)
                ax.scatter(joined.beta_std, joined.beta_std_rank,
                           c=np.where(positive, COLORS[atlas], "#b4bec5"), s=12, alpha=.85, linewidth=0)
                ax.set(xlim=(-extent, extent), ylim=(-extent, extent))
            else:
                ordered = main.loc[main.status.eq("tested")].sort_values("p", ascending=False)
                ax.scatter(np.arange(len(ordered))+1, -np.log10(ordered.p.clip(lower=np.finfo(float).tiny)),
                           c=np.where(ordered.fdr_positive, COLORS[atlas], "#b4bec5"), s=12, alpha=.85, linewidth=0)
                ax.set_xlim(0, len(ordered) + 1)
                ax.set_ylim(0, max(0.1, (-np.log10(ordered.p.clip(lower=np.finfo(float).tiny))).max() * 1.12))
                ax.text(.03, .95, f"{ordered.fdr_positive.sum()} / {len(main)} q < 0.05",
                        transform=ax.transAxes, va="top", fontsize=7.5, color=DARK)
    fig.suptitle("Aggregated-expression gene-property analysis", fontsize=12, fontweight="bold", y=.985)
    fig.text(.5, .94, "Colored: positive BH q < 0.05 in either family" if sensitivity else
             "Colored: positive BH q < 0.05 within each endpoint and atlas", ha="center", fontsize=9)
    fig.supxlabel("Centered standardized β" if sensitivity else "Cell-type rank by p (strongest at right)", y=.035)
    fig.supylabel("Rank standardized β" if sensitivity else "−log₁₀(one-sided p)", x=.015)
    if sensitivity:
        fig.text(.5, .015, "Dashed line: unchanged standardized coefficient", ha="center", fontsize=8)
    save(fig, path)


def control_figure(controls, path):
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.4), layout="constrained")
    names = {"hpa_archived_scz": "Schizophrenia · HPA", "T2D_bundled": "Type 2 diabetes · TS2",
             "LDL_zenodo": "LDL cholesterol · TS2"}
    for ax, (key, caption) in zip(axes, names.items()):
        one = controls.loc[controls.control.eq(key)].sort_values("q", ascending=False)
        x = np.arange(len(one))+1
        y = -np.log10(one.q.clip(lower=np.finfo(float).tiny))
        ax.scatter(x, y, color="#b4bec5", s=12, linewidth=0)
        targets = one.prespecified_target.to_numpy()
        ax.scatter(x[targets], y[targets], color=COLORS[one.atlas.iloc[0]], s=30, marker="D")
        ax.axhline(-np.log10(.05), ls="--", lw=.8, color=GRAY)
        ax.set_title(caption, fontsize=9, fontweight="bold")
        ax.set_xlim(0, len(one) + 1)
        ax.set_ylim(0, y.max() * 1.08)
        ax.tick_params(labelsize=8)
    fig.suptitle("Mean-adjusted OLS positive controls · diamonds mark prespecified targets", fontsize=11, fontweight="bold")
    fig.supxlabel("Cell-type rank by BH q (strongest at right)")
    fig.supylabel("−log₁₀(BH q)")
    save(fig, path)


def get_families(effects, records, config):
    out = []
    for (endpoint, atlas, predictor), frame in effects.groupby(["endpoint", "atlas", "predictor"], sort=False):
        family = ".".join((endpoint, atlas, predictor))
        slots = config["atlases"][atlas]["labels"]
        evidence = records[family]
        fitted = frame.loc[frame.status.eq("tested")].sort_values(["p", "VARIABLE"])
        require(len(frame) == slots == evidence["slots"] and frame.VARIABLE.is_unique
                and frame.family.eq(family).all() and frame.family_slots.eq(slots).all()
                and frame.universe_genes.eq(config["universe"]["size"]).all(), f"Unexpected family {family}")
        require(frame.status.isin(["tested", "unestimable_property", "held_gate"]).all()
                and fitted.n_genes.eq(config["universe"]["size"]).all()
                and fitted[["beta", "beta_std", "se", "p", "q"]].notna().all().all()
                and frame.loc[~frame.status.eq("tested"), ["n_genes", "beta", "beta_std", "se", "p", "q"]].isna().all().all(),
                f"Unexpected effect or status {family}")
        np.testing.assert_allclose(frame.q, bh(frame.p, config["multiplicity"]["unestimable_adjustment_p"]),
                                   atol=0, rtol=1e-13, equal_nan=True)
        sig = frame.q.lt(config["multiplicity"]["alpha"]) & frame.beta.gt(0)
        require(frame.fdr_positive.eq(sig).all() and int(sig.sum()) == evidence["discoveries"]
                and len(fitted) == evidence["tested"], f"Unexpected FDR calls in {family}")
        top = fitted.iloc[0] if len(fitted) else pd.Series(dtype=float)
        out.append({"family": family, "endpoint": endpoint, "atlas": atlas, "predictor": predictor,
                    "status": "completed" if evidence["passed"] else "held_gate", "slots": slots,
                    "tested": len(fitted), "unestimable": evidence["unestimable"], "discoveries": int(sig.sum()),
                    "top_label": top.get("cell_type"), "top_beta_std": top.get("beta_std"), "top_p": top.get("p"),
                    "top_q": top.get("q")})
    summary = pd.DataFrame(out)
    count = config["multiplicity"]
    for key, expected in zip(PREDICTORS, (count["primary_families"], count["sensitivity_families"])):
        part = summary.loc[summary.predictor.eq(key)]
        require(len(part) == expected and part.slots.sum() == count["planned_slots_per_grid"], "Frozen grid size changed")
    return summary


def report(inputs, output, config):
    effects = pd.concat([read(path) for path in inputs.family], ignore_index=True)
    effects["p_rank_within_family"] = effects.groupby("family").p.rank(method="min").astype("Int64")
    for column in ("n_genes", "n_cells", "n_donors"):
        effects[column] = effects[column].astype("Int64")
    records = {row["family"]: row for row in map(load, inputs.family_qc)}
    summaries = get_families(effects, records, config)
    control_data = pd.concat([read(path) for path in inputs.controls], ignore_index=True)
    gates = {Path(path).stem.removesuffix(".qc"): load(path) for path in inputs.gates}
    scope = effects[["endpoint", "atlas", "cell_type"]].apply(tuple, axis=1)
    targets = [(e, a, label) for e, selection in TARGETS.items() for a, labels in selection.items() for label in labels]
    motivated = effects.loc[scope.isin(targets)]
    require(len(motivated) == 2*len(targets), "A prespecified descriptive label is missing")
    for frame, path in ((effects, output.effects), (summaries, output.families), (motivated, output.targets)):
        write(frame, path)
    panels(effects, config, output.disease)
    panels(effects, config, output.sensitivity, sensitivity=True)
    control_figure(control_data, output.controls)
    benchmarks = {p.stem: read(p).replace({np.nan: None}).iloc[0].to_dict()
                  for p in sorted((LOG / "benchmarks").glob("*.tsv"))}
    provenance = {"gates": gates, "magma_families": records, "benchmarks": benchmarks,
                  "numerical_test_log": (LOG / "numerical.pytest.log").read_text(),
                  "reporting_code_sha256": sha(DIR / "reporting.py"),
                  "input_intake": load(DIR / "intake.qc.json")}
    Path(output.provenance).write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
    Path(output.report).write_text("\n".join(narrative(summaries, effects, motivated, control_data, gates)) + "\n")
    paths = [*output, *inputs.family, *inputs.controls, inputs.markers]
    Path(output.checksum).write_text("".join(f"{sha(path)}  {path}\n" for path in sorted(set(paths) -
                                                             {output.checksum, output.qc})))
    return {"passed": summaries.status.eq("completed").all().item(), "families": len(summaries),
            "slots": len(effects), "tested": int(summaries.tested.sum()), "held_families": int(summaries.status.eq("held_gate").sum()),
            "discoveries": {k: int(summaries.loc[summaries.predictor.eq(k), "discoveries"].sum()) for k in PREDICTORS}}


def number(value):
    return f"{value:.3g}" if pd.notna(value) else "—"


def narrative(summary, effects, motivated, controls, gates):
    n = int(summary.tested.sum())
    complete = int(summary.status.eq("completed").sum())
    ad = gates["magma_baseline"]["row"]
    lines = ["# Central–peripheral aggregated-expression gene-property analysis", "",
             f"Frozen design ebfebba. Completed {complete} of {len(summary)} families and estimated "
             f"{n:,} of {len(effects):,} planned effects on 14,746 shared genes per tested slot.", "",
             "## Inputs and checks", "",
             "HPA v26.0 supplied all 48 brain aggregate profiles. TS2 supplied all 147 frozen body and ocular "
             "labels from 954,287 retained droplets and 23 donors. Of 14,785 genes shared across the six frozen "
             "primary score universes, 39 exact Ensembl keys were absent from HPA and 77 complete zero profiles "
             "were retained. HPA used log₂(1+nCPM). TS2 used the cell-weighted mean of the cube’s precomputed "
             "normalized log₂ expression within each label. Both predictors center the gene across labels, "
             "using either transformed expression or fractional midranks, and both condition on unweighted "
             "atlas mean expression.", "",
             f"The numerical suite and synthetic MAGMA check passed. The 14,857-gene AD intermediate-monocyte "
             f"replay returned β={ad['BETA']}, standardized β={ad['BETA_STD']}, SE={ad['SE']} and p={ad['P']}. "
             "Each matched the original saved row to its printed precision. All four HPA marker pairs "
             "passed. The control table below reports the frozen target labels.", "",
             "| Control | Target | Genes | β | p | q | Target passed |",
             "| --- | --- | ---: | ---: | ---: | ---: | --- |"]
    for row in controls.loc[controls.prespecified_target].itertuples():
        lines.append(f"| {row.control} | {row.cell_type} | {row.n_genes} | {number(row.beta)} | "
                     f"{number(row.p)} | {number(row.q)} | {'Yes' if row.target_passed else 'No'} |")
    lines += ["", "The archived schizophrenia gene-count fingerprint matches the Lai et al. supplement’s "
              "Trubetskoy et al. study entry. The exact SNP file, accession and ancestry subset remain unresolved. "
              "Schizophrenia, T2D and LDL provide gene-score-only inputs, so their frozen tests use mean-adjusted "
              "OLS. The synthetic and original AD replays check MAGMA compatibility separately. "
              "[Source evidence](../../exploratory/central-peripheral/SOURCES.md)", "",
              "## All 24 disease families", "",
              "MAGMA v1.10 used the exact frozen endpoint gene-level LD inputs, default internal covariates "
              "and truncation, and a positive one-sided test conditional on mean expression. Each row below "
              "uses its own BH family. A completed family with zero discoveries had no label with positive "
              "β and q < 0.05. Top label refers to the smallest p-value within that family.", "",
              "| Endpoint | Panel | Property | Status | Tested / planned | q < 0.05 | Top label | Standardized β | p | q |",
              "| --- | --- | --- | --- | ---: | ---: | --- | ---: | ---: | ---: |"]
    for row in summary.itertuples():
        lines.append(f"| {TRAIT[row.endpoint]} | {ATLAS[row.atlas]} | {row.predictor} | {row.status} | "
                     f"{row.tested} / {row.slots} | {row.discoveries if row.status == 'completed' else '—'} | "
                     f"{row.top_label or '—'} | {number(row.top_beta_std)} | {number(row.top_p)} | {number(row.top_q)} |")
    calls = effects.loc[effects.fdr_positive]
    ad_calls = calls.loc[calls.endpoint.eq("AD_bellenguez2022")]
    ad_overlaps = ad_calls.groupby(["atlas", "cell_type"]).predictor.nunique().eq(2).groupby(level=0).sum()
    pd_calls = calls.loc[calls.endpoint.eq("PD_nalls2019") & calls.atlas.eq(TS2_ID)]
    lbd_calls = calls.loc[calls.endpoint.eq("lbd") & calls.atlas.eq(TS2_ID)]
    lines += ["", "## Six-endpoint reading", "",
              f"- AD had {ad_overlaps.get(HPA_ID, 0)} HPA and {ad_overlaps.get(TS2_ID, 0)} TS2 labels below "
              "FDR in both properties. The frozen brain microglia and macrophage/monocyte profiles and the "
              "TS2 intermediate monocyte and macrophage profiles were among them. This is consistent with "
              "a shared myeloid expression component. A gene-level program comparison and locus sensitivity "
              "would be needed to assess whether the same genes drive the central and body associations.",
              f"- PD had {pd_calls.predictor.eq('primary').sum()} TS2 primary discoveries and "
              f"{pd_calls.predictor.eq('rank_sensitivity').sum()} rank discoveries. The strongest primary "
              "label by p was retinal blood vessel endothelial cell. HPA dopaminergic estimates were negative "
              "with large positive-test q-values.",
              f"- LBD had {lbd_calls.predictor.eq('rank_sensitivity').sum()} TS2 rank-only discoveries, "
              "Langerhans cell and the ocular microglial cell annotation. The frozen LBD brain targets "
              "and TS2 myeloid dendritic cell had no FDR discoveries in either property.",
              "- ALS, sporadic FTD and the HD modifier endpoint had zero discoveries across both atlases "
              "and both properties.", "",
              "## Motivated comparisons", "",
              "The cross-atlas comparisons are descriptive. HPA aggregates across brain datasets and regions. "
              "The TS2 microglial cell label is ocular and TS2 contains no brain or spinal cord. "
              "HPA has no verified spinal motor-neuron label. HD concerns a CAG-adjusted clinical modifier "
              "among expansion carriers. Cell-type associations localize expression patterns correlated with "
              "gene-level signal and cannot establish a causal cell type.", "",
              "| Endpoint | Panel | Label | Primary standardized β | Primary q | Rank standardized β | Rank q |",
              "| --- | --- | --- | ---: | ---: | ---: | ---: |"]
    for (endpoint, atlas, label), part in motivated.groupby(["endpoint", "atlas", "cell_type"], sort=False):
        by_model = part.set_index("predictor")
        main, rank = (by_model.loc[k] for k in PREDICTORS)
        lines.append(f"| {TRAIT[endpoint]} | {ATLAS[atlas]} | {label} | {number(main.beta_std)} | "
                     f"{number(main.q)} | {number(rank.beta_std)} | {number(rank.q)} |")
    lines += ["", "## Deliverables", "",
              "- [All effects with family membership, β, standardized β, SE, p, q and gate status](effects.tsv)",
              "- [Family counts](families.tsv) and [motivated comparison effects](motivated_labels.tsv)",
              "- [Full HPA controls](controls/hpa_brain.tsv), [full TS2 controls](controls/ts2_body_ocular.tsv) "
              "and [HPA marker pairs](hpa_marker_pairs.tsv)",
              "- [Disease families](figures/disease.png), [rank sensitivity](figures/sensitivity.png) "
              "and [control figure](figures/controls.png)",
              "- [Run provenance, numerical tests and checks](provenance.json) and [SHA256 ledger](checksums.sha256)",
              "- [Reproduction and acceptance checks](../../exploratory/central-peripheral/RUN.md)"]
    return lines
