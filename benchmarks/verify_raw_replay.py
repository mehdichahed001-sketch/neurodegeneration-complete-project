"""Compare original-analysis outputs from a reference run and an isolated replay."""

import hashlib
import json
from pathlib import Path
import sys

import pandas as pd


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(reference, replay):
    if reference.samefile(replay):
        raise ValueError("Reference and replay must be separate directories")
    paths = [
        "data/universe.tsv",
        "report/_results.qmd",
        "results/influential/genes.tsv",
        "results/influential/go.tsv",
    ]
    for trait in ("AD_bellenguez2022", "PD_nalls2019", "ALS_vanrheenen2021_EUR"):
        paths.extend([
            f"data/gwas/{trait}.primary.pval",
            f"data/magma/{trait}.genes.out",
            f"data/magma/{trait}.genes.raw",
            f"results/gp/{trait}.tsv",
        ])
    paths.extend(f"results/qc/{name}" for name in (
        "control_associations.tsv", "g1_passed.json", "g2_controls.json", "gates_report.md",
        "gene_attrition.tsv", "gene_attrition_by_biotype.tsv", "gene_attrition_score_overlap.tsv",
        "gene_loss_denominators.tsv", "gene_loss_passed.json", "gene_overlap.tsv",
        "lodo_stability.tsv", "primary_score_exclusions.tsv", "risk_genes.tsv",
        "track_b_equivalence.json",
    ))
    paths.extend(f"results/figures/{name}.png" for name in (
        "F2_atlas_qc", "F3_positive_controls", "F4_primary_heatmap", "F5_ranked_primary",
        "F6_sensitivity", "F7_influential_genes",
    ))
    for path in paths:
        if sha256(reference / path) != sha256(replay / path):
            raise ValueError(f"Different content: {path}")

    # Compare serialized values, including missing-value tokens and row order.
    frames = [
        pd.read_csv(root / "results/associations.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
        for root in (reference, replay)
    ]
    pd.testing.assert_frame_equal(
        *(frame.drop(columns=["git_commit", "utc"]) for frame in frames), check_exact=True
    )
    decisions = [pd.to_numeric(frame["fdr"]) < 0.05 for frame in frames]
    pd.testing.assert_series_equal(*decisions)
    return {
        "association_rows": len(frames[1]),
        "families": frames[1].groupby(["trait", "spec_variant", "analysis"]).ngroups,
        "rows_below_fdr_0_05": int(decisions[1].sum()),
        "identical_files": len(paths),
    }


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python benchmarks/verify_raw_replay.py REFERENCE_DIR REPLAY_DIR")
    print(json.dumps(verify(*map(Path, sys.argv[1:])), sort_keys=True))
