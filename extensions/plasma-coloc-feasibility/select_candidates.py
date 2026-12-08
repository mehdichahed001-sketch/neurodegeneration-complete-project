"""Materialize the frozen registry from previous results without molecular input."""
import hashlib
import json
from pathlib import Path
import subprocess

import pandas as pd
import yaml

ROOT = Path("exploratory/ad-myeloid-plasma")
CP = Path("results/central-peripheral")
DATA = Path("data/central-peripheral")
AXIS = Path("exploratory/central-peripheral/common_genes.tsv")
BLOCKS = Path("results/scientific-enhancement/ld/AD_bellenguez2022.genes.tsv")
INFLUENCE = Path("results/influential/genes.tsv")


def read(path):
    return pd.read_csv(path, sep="\t", dtype={"entrez": str}, float_precision="round_trip")


def digest(path):
    with Path(path).open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def select(out, log):
    plan = ROOT / "selection.yaml"
    cfg = yaml.safe_load(plan.read_text())
    require(cfg["molecular_inputs_allowed_for_selection"] == [], "Molecular input is forbidden")
    endpoint = cfg["endpoint"]
    genes_path = Path(cfg["frozen_gene_list"])
    ad = read(genes_path).query("trait == @endpoint").rename(columns={"p": "magma_gene_p", "z": "magma_gene_z"})
    require(ad.entrez.is_unique and ad.magma_gene_p.lt(ad.bonferroni).all(), "Frozen AD gene list changed")
    roster = ad.merge(read(AXIS), on="entrez", how="left", validate="one_to_one")
    roster = roster.merge(read(BLOCKS), on="entrez", how="left", validate="one_to_one")
    protocol = ROOT / "PROTOCOL.md"
    self_path = Path(__file__).resolve().relative_to(Path.cwd())
    paths = [plan, protocol, self_path, genes_path, AXIS, BLOCKS, INFLUENCE, CP / "effects.tsv"]
    stable = read(CP / "effects.tsv").query("endpoint == @endpoint")
    groups = {"hpa_brain": ("central", cfg["central_labels"]), "ts2_body_ocular": ("body", cfg["body_labels"])}
    label_records = {}
    for atlas, (side, labels) in groups.items():
        matrices = {}
        for model in ["primary", "rank_sensitivity"]:
            path = DATA / f"{atlas}.{model}.parquet"
            paths.append(path)
            matrices[model] = pd.read_parquet(path).set_index("GENE")
            require(list(matrices[model].index) == read(AXIS).entrez.tolist(), f"Axis changed: {path}")
        eligible = {}
        for index, label in enumerate(labels, start=1):
            selected = stable.loc[stable.atlas.eq(atlas) & stable.cell_type.eq(label)].set_index("predictor")
            require(set(selected.index) == set(matrices) and selected.VARIABLE.nunique() == 1, f"Label changed: {label}")
            passed = (selected.q.lt(.05) & selected.beta.gt(0) & selected.status.eq("tested")).all()
            variable = selected.VARIABLE.iloc[0]
            for model, mat in matrices.items():
                roster[f"{side}_{index}_{model}"] = roster.entrez.map(mat[variable])
            eligible[label] = (roster[f"{side}_{index}_primary"].gt(0)
                               & roster[f"{side}_{index}_rank_sensitivity"].gt(0) & passed)
            label_records[f"{side}_{index}"] = {"label": label, "eligible": bool(passed)}
        roster[f"{side}_eligible_labels"] = pd.DataFrame(eligible).apply(
            lambda row: "|".join(row.index[row]), axis=1)
    inf = read(INFLUENCE).query('trait == @endpoint and spec_variant == "primary"')
    for index, label in enumerate(cfg["body_labels"], start=1):
        frame = inf.loc[inf.cell_type.eq(label)].set_index("entrez")
        require(frame.index.is_unique, f"Duplicate influence gene: {label}")
        roster[f"body_{index}_published_dfbetas"] = roster.entrez.map(frame.dfbetas)
        roster[f"body_{index}_positive_dfbetas_flag"] = roster.entrez.isin(
            frame.loc[frame.is_influential & ~frame.descriptive_fallback & frame.dfbetas.gt(0)].index)
    roster["selected"] = (roster.hpa_ensembl_id.notna() & roster.central_eligible_labels.ne("")
                          & roster.body_eligible_labels.ne(""))
    require(roster.loc[roster.selected, ["block", "chr", "tss0"]].notna().all().all(), "Missing selected gene TSS or block")
    tss = roster.tss0 + 1
    for region, (chrom, lo, hi) in cfg["region_flags"].items():
        pad = cfg["cis_flank_bp"]
        roster[f"cis_window_touches_{region}"] = roster.chr.eq(chrom) & (tss+pad).ge(lo) & (tss-pad).le(hi)
    roster["candidate_status"] = "eligible_for_future_primary_molecular_analysis"
    masked = roster[[f"cis_window_touches_{key}" for key in cfg["region_flags"]]].any(axis=1)
    roster.loc[roster.selected & masked, "candidate_status"] = "complex_region_hold"
    roster.loc[~roster.selected, "candidate_status"] = "excluded_by_frozen_expression_rule"
    roster.loc[roster.hpa_ensembl_id.isna(), "candidate_status"] = "outside_common_axis"
    roster = roster.sort_values("entrez", key=lambda x: x.astype(int))
    out.mkdir(parents=True, exist_ok=True)
    log.parent.mkdir(parents=True, exist_ok=True)
    for key in ["block", "chr", "start", "stop", "tss0"]:
        roster[key] = roster[key].astype("Int64")
    roster.to_csv(out / "selection_decisions.tsv", sep="\t", index=False, na_rep="NA")
    roster.loc[roster.selected].to_csv(out / "candidates.tsv", sep="\t", index=False, na_rep="NA")
    counts = {"frozen_gene_list": len(roster), "common_axis": int(roster.hpa_ensembl_id.notna().sum()),
              "central_expression": int(roster.central_eligible_labels.ne("").sum()),
              "body_expression": int(roster.body_eligible_labels.ne("").sum()),
              "selected": int(roster.selected.sum()), "complex_region_hold": int((roster.selected & masked).sum()),
              "primary_eligible": int((roster.selected & ~masked).sum())}
    protocol_refs = {}
    for file in (plan, protocol):
        revision = subprocess.check_output(["git", "log", "-1", "--format=%H", "--", file], text=True).strip()
        require(subprocess.check_output(["git", "show", f"{revision}:{file}"]) == file.read_bytes(),
                f"Uncommitted design file {file}")
        protocol_refs[str(file)] = revision
    payload = {"counts": counts, "label_columns": label_records, "frozen_release": cfg["central_peripheral"],
               "design_commits": protocol_refs,
               "molecular_inputs_read": [], "molecular_tests_run": 0,
               "input_sha256": {str(path): digest(path) for path in paths},
               "output_sha256": {name: digest(out / name) for name in ("candidates.tsv", "selection_decisions.tsv")}}
    text = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    (out / "candidate_freeze.json").write_text(text)
    log.write_text(text)


if __name__ == "__main__":
    import sys
    select(Path(sys.argv[1]), Path(sys.argv[2]))
