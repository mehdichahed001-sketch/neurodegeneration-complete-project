"""Audit the frozen enhancement and join its evidence without fitting association models."""
import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile
from zoneinfo import ZoneInfo

import numpy as np
import pandas as pd
import yaml

from seismic_ts2.commit_ids import remap_commit

HERE = Path("exploratory/scientific-enhancement")
SOURCE = Path("results/scientific-enhancement")
RUNLOG = Path("logs/scientific-enhancement")
DATA = Path("data/scientific-enhancement")
BUNDLE = Path("data/deliverables/scientific-enhancement-3cc9a8e-results.zip")
RELEASE = "9f12082332387ba99b8e75b9d45297b97dcf95d1"
FIX_LD = "edf9755"
FIX_DONOR = "0d5eb8d"
KEY = ["trait", "cell_type"]
FEATURES = {"AD_bellenguez2022": "intermediate monocyte", "lbd": "myeloid dendritic cell",
            "hd": "type i pneumocyte"}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with Path(path).open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def git(*args):
    return subprocess.check_output(["git", *args])


def read(path, **kwargs):
    return pd.read_csv(path, sep=kwargs.pop("sep", "\t"), float_precision="round_trip", **kwargs)


def indexed(frame, keys):
    keys = list(keys)
    check(not frame[keys].isna().any().any() and not frame.duplicated(keys).any(), f"Invalid keys: {keys}")
    return frame.set_index(keys)


def load(path):
    return json.loads(Path(path).read_text())


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=2e-11, atol=2e-13, equal_nan=True)


def verify_release(cfg):
    run = load(SOURCE / "qc/provenance.json")
    check(run["release_refs"] == cfg["release_refs"], "Release references differ from design")
    refs = {"master": cfg["release_refs"]["anchor"], "extension-fc3de24^{}": cfg["release_refs"]["extension"],
            "refs/heads/audit/extension-fc3de24": cfg["release_refs"]["audit"],
            "scientific-enhancement-design-v1^{}": run["design_commit"],
            "refs/heads/scientific-enhancement/design": RELEASE}
    for ref, digest in refs.items():
        check(git("rev-parse", ref).decode().strip() == remap_commit(digest), f"Changed release ref {ref}")
    check(remap_commit(run["implementation_commit"]).startswith(FIX_DONOR), "Unexpected implementation revision")
    check(sha(HERE / "models.yaml") == run["models_sha256"], "Model provenance does not match frozen YAML")
    for name in ("PROTOCOL.md", "models.yaml", "inputs.sha256", "cube-manifest.sha256"):
        path = HERE / name
        check(path.read_bytes() == git("show", f"{remap_commit(run['design_commit'])}:{path}"), f"Changed design file: {path}")
    ledgers = [*run["input_ledgers"], str(SOURCE / "checksums.sha256")]
    counts = {}
    for ledger in ledgers:
        rows = [line.split(maxsplit=1) for line in Path(ledger).read_text().splitlines()]
        for digest, path in rows:
            check(sha(path) == digest, f"Checksum mismatch: {path}")
        counts[ledger] = len(rows)
    for name, digest in run["input_ledgers"].items():
        check(sha(name) == digest, f"Changed ledger: {name}")
    for name, digest in run["code_sha256"].items():
        check(sha(name) == digest
              and hashlib.sha256(git("show", f"{remap_commit(run['implementation_commit'])}:{name}")).hexdigest() == digest,
              f"Code bytes do not match executed commit: {name}")
    # Verify the committed enhancement outputs against the release object as well as the output ledger.
    committed = git("ls-tree", "-r", "--name-only", RELEASE, str(SOURCE)).decode().splitlines()
    for name in committed:
        check(Path(name).read_bytes() == git("show", f"{RELEASE}:{name}"), f"Changed released artifact: {name}")
    check(sha(BUNDLE) == BUNDLE.with_suffix(".sha256").read_text().split()[0], "Enhancement archive differs")
    with ZipFile(BUNDLE) as zf:
        recorded = dict((name, digest) for digest, name in
                        (line.split(maxsplit=1) for line in zf.read("PACKAGE_SHA256.txt").decode().splitlines()))
        for log in (RUNLOG / "run.out", RUNLOG / "run-corrected.out"):
            check(sha(log) == recorded[str(log)] ==
                  hashlib.sha256(zf.read(str(log))).hexdigest(), f"Changed chronology source {log}")
    return run, counts


def trace(log):
    """Read start/finish UTC values from the checksummed local-time Snakemake transcript."""
    lines = log.read_text().splitlines()
    event = re.compile(r"^localrule (\w+):")
    finish = re.compile(r"^Finished jobid: (\d+) \(Rule: (\w+)\)")
    jobs, complete, now = {}, {}, None
    tz = ZoneInfo("Africa/Lagos")
    for index, line in enumerate(lines):
        if line.startswith("[") and line.endswith("]"):
            try:
                now = datetime.strptime(line[1:-1], "%a %b %d %H:%M:%S %Y").replace(tzinfo=tz)
            except ValueError:
                continue
        if match := event.match(line):
            chunk = "\n".join(lines[index+1:index+13])
            job = re.search(r"^    jobid: (\d+)", chunk, re.M)
            target = re.search(r"^    wildcards: trait=([^,\n]+)", chunk, re.M)
            check(job is not None and now is not None, f"Could not read job at line {index+1}")
            jobs[int(job[1])] = (match[1], target[1] if target else "", now, index+1)
        if match := finish.match(line):
            complete[int(match[1])] = (now, index+1)
    result = {}
    for job, (rule, trait, start, line) in jobs.items():
        end, end_line = complete.get(job, (None, None))
        if rule != "unit_checks":
            result[(rule, trait)] = dict(job=job, start=start, finish=end, start_line=line, finish_line=end_line)
    return result, lines


def chronology(run, cfg):
    original, lines = trace(RUNLOG / "run.out")
    corrected, final_lines = trace(RUNLOG / "run-corrected.out")
    check(any("LD publication requires executed direct-refit evidence" in row for row in lines),
          "Missing provisional publication guard evidence")
    check(original[("publish", "")]["finish"] is None and corrected[("publish", "")]["finish"] is not None,
          "Unexpected publication chronology")
    def epoch(ref):
        return datetime.fromisoformat(git("show", "-s", "--format=%cI", ref).decode().strip())
    start = datetime.fromisoformat(next(line.split("Date:", 1)[1].strip() for line in final_lines
                                        if line.startswith("  Date:"))).replace(tzinfo=ZoneInfo("Africa/Lagos"))
    check(epoch(FIX_LD) < epoch(FIX_DONOR) < start <= datetime.fromisoformat(run["utc"]), "Fix/run sequence differs")
    check(epoch(FIX_LD) < original[("publish", "")]["start"] < epoch(FIX_DONOR),
          "Provisional publication guard timeline differs")
    rows = []
    for name, events, logfile in (("provisional", original, "run.out"), ("corrected", corrected, "run-corrected.out")):
        for (rule, trait), values in events.items():
            if rule == "all":
                continue
            rows.append({"run": name, "rule": rule, "trait": trait, "source": f"logs/scientific-enhancement/{logfile}",
                         **values})
    for trait in cfg["endpoints"]:
        for gate, job, key in (("ld_gate", "ld_fit", trait), ("magma_baseline", "magma_fit", trait),
                               ("donor_controls", "donor_fit", "")):
            g, f = corrected[(gate, key)], corrected[(job, trait)]
            check(g["finish"] <= f["start"] and g["finish_line"] < f["start_line"], f"Gate followed fit: {trait}/{job}")
        smoke, base = corrected[("magma_smoke", "")], corrected[("magma_baseline", trait)]
        check(smoke["finish_line"] < base["start_line"], f"MAGMA smoke-test order: {trait}")
    check(corrected[("donor_atlas", "")]["finish_line"] < corrected[("donor_controls", "")]["start_line"],
          "Donor atlas/control order differs")
    return pd.DataFrame(rows).sort_values(["source", "start_line"])


def donor_crosswalk(run, cfg):
    attrition = pd.read_parquet("data/stats/qc/gene_attrition_mapped.parquet")
    check(list(attrition.columns) == ["entrez", "variant"], "Unexpected frozen attrition schema")
    initial_code = git("show", f"f7e6eb5:{HERE}/donor.py").decode()
    check('["ensembl_id", "entrez"]' in initial_code and "ensembl_id" not in attrition.columns,
          "Original Ensembl-column error is no longer explained by the saved data")
    path = "data/gwas-extension/atlas/full_map.tsv"
    manifest = load("exploratory/gwas-extension/admission_manifest.json")
    check(sha(path) == run["atlas_crosswalk_sha256"] == manifest["analysis_assets_sha256"][path],
          "Crosswalk digest mismatch")
    primary = indexed(attrition.loc[attrition.variant.eq("primary"), ["entrez"]].astype(str), ["entrez"])
    crosswalk = indexed(read(path, dtype=str), ["entrez"]).loc[primary.index].reset_index()
    check(crosswalk.ensembl_id.is_unique, "Nonunique primary Ensembl crosswalk")
    cube_path = Path("data/stats/cube.zarr")
    axis = pd.read_parquet(cube_path / "genes.parquet")
    cube_genes = indexed(axis[["ensembl_id", "entrez"]], ["ensembl_id"])
    independently_linked = cube_genes.loc[crosswalk.ensembl_id, "entrez"].astype(str)
    check(np.array_equal(independently_linked, crosswalk.entrez), "Cube annotations disagree with release crosswalk")
    matrix = pd.read_parquet(SOURCE / "donor/specificity.parquet")
    atlas_labels = read("data/spec/primary.groups.tsv").group
    check(len(primary) == len(crosswalk) == len(matrix) == 15095 and matrix.index.is_unique
          and set(matrix.index) == set(crosswalk.entrez) and list(matrix.columns) == list(atlas_labels),
          "Donor matrix axes differ")
    assays = yaml.safe_load(Path("config/analysis.yaml").read_text())["atlas"]["droplet_assays"]
    groups = pd.read_parquet(cube_path / "groups.parquet")
    cells = groups.loc[groups.assay.isin(assays) & groups.cell_type.isin(atlas_labels)]
    donor_counts = cells.groupby("donor").n.sum()
    pairs = cells.groupby(["cell_type", "donor"]).n.sum().rename("target_cells").reset_index()
    pairs["rest_cells"] = pairs.donor.map(donor_counts) - pairs.target_cells
    pairs = pairs.loc[pairs.rest_cells.ge(cfg["donor_balanced_seismic"]["min_cells_per_arm_per_donor"])]
    keys = ["cell_type", "donor"]
    expected = indexed(pairs, keys).sort_index()
    saved = indexed(read(SOURCE / "donor/pairs.tsv"), keys).sort_index()
    pd.testing.assert_frame_equal(expected, saved, check_dtype=False)
    control = load(SOURCE / "qc/donor_controls.json")
    eq = load(SOURCE / "qc/donor_equivalence.json")
    check(control["passed"] and eq["passed"] and eq["max_cell_weighted_delta"] <= 1e-10
          and eq["max_donor_delta"] <= 1e-10, "Failed donor atlas or control gate")
    return {"crosswalk_sha256": sha(path), "mapped_primary_genes": len(primary),
            "independent_cube_entrez_matches": len(independently_linked), "cells": int(cells.n.sum()),
            "donors": len(donor_counts), "primary_cell_types": len(atlas_labels), "paired_donor_labels": len(saved)}


def extract_conditional(cfg, gp):
    table = read(SOURCE / "conditional_magma.tsv")
    records = []
    alpha = cfg["shared"]["alpha"]
    pairs = [tuple(p) for p in cfg["conditional_magma"]["reciprocal_pairs"]]
    for trait, endpoint in table.groupby("trait", sort=False):
        baseline = load(SOURCE / f"qc/magma/{trait}.baseline.json")
        check(baseline["passed"], f"MAGMA baseline failed {trait}")
        gd = Path(f"data/gwas-extension/{trait}") if trait in {"lbd", "ftd", "hd"} else Path("data/gp")
        names = read(gd / ("cell_type_labels.tsv" if gd == Path("data/gp") else "gp_labels.tsv"))
        labels = indexed(names, ["cell_type"]).VARIABLE
        planned = [labels[c] for pair in pairs for c in pair]
        frozen = read(gd / ("primary.tsv" if gd == Path("data/gp") else "gp_covar.tsv"),
                      usecols=["GENE", "mean_log_expr", *planned], dtype={"GENE": str})
        ids = None
        for row in endpoint.itertuples(index=False):
            root = DATA / f"magma/{trait}/contrast_{row.contrast:02}"
            path = Path(f"{root}.covar.tsv")
            values = read(path, dtype={"GENE": str})
            check(values.GENE.is_unique and len(values) == row.n_genes, f"Invalid gene axis for {root}")
            axis = pd.Index(values.GENE)
            if ids is None:
                ids = axis
            check(ids.equals(axis) and np.array_equal(axis, frozen.GENE), f"Contrast gene axis differs for {root}")
            x = values[["target_spec", "comparator_spec", "mean_log_expr"]].to_numpy()
            close(x, frozen[[labels[row.target], labels[row.comparator], "mean_log_expr"]])
            r = np.corrcoef(x, rowvar=False)
            vifs = []
            for j in range(x.shape[1]):
                others = np.delete(x, j, axis=1)
                design = np.column_stack((np.ones(len(x)), others))
                res = x[:, j] - design @ np.linalg.lstsq(design, x[:, j], rcond=None)[0]
                vifs.append(np.square(x[:, j] - x[:, j].mean()).sum() / np.square(res).sum())
            close(vifs, [row.target_vif, row.comparator_vif, row.mean_expr_vif])
            check(max(vifs) <= cfg["conditional_magma"]["maximum_qc_vif"], f"VIF gate exceeded {root}")
            raw = pd.read_csv(f"{root}.gsa.out", sep=r"\s+", comment="#")
            check(len(raw) == 1 and raw.iloc[0].VARIABLE == "target_spec" and raw.iloc[0].NGENES == row.n_genes,
                  f"Wrong raw MAGMA model {root}")
            close(raw.iloc[0][["BETA", "BETA_STD", "SE", "P"]].to_numpy(dtype=float), [row.beta, row.beta_std, row.se, row.p])
            counterpart = endpoint.loc[endpoint.target.eq(row.comparator) & endpoint.comparator.eq(row.target)]
            check(len(counterpart) == 1, f"Missing reciprocal contrast {root}")
            reverse = counterpart.iloc[0]
            gp_row = gp.loc[(trait, row.target)]
            close([row.target_vif, row.comparator_vif, row.mean_expr_vif],
                  [reverse.comparator_vif, reverse.target_vif, reverse.mean_expr_vif])
            check(row.n_genes == gp_row.gp_genes, f"Baseline/conditional gene count differs for {root}")
            pair_id = pairs.index(next(pair for pair in pairs if set(pair) == {row.target, row.comparator})) + 1
            records.append({**row._asdict(), "pair": pair_id, "reciprocal_contrast": reverse.contrast,
                "reciprocal_beta": reverse.beta, "reciprocal_q": reverse.q,
                "gp_mean_only_beta": gp_row.gp_beta, "gp_mean_only_beta_std": gp_row.gp_beta_std,
                "gp_mean_only_q": gp_row.gp_q, "conditional_minus_mean_only_beta": row.beta - gp_row.gp_beta,
                "conditional_minus_mean_only_beta_std": row.beta_std - gp_row.gp_beta_std,
                "conditional_discovery": row.q < alpha, "corr_target_comparator": r[0, 1],
                "corr_target_mean_expr": r[0, 2], "corr_comparator_mean_expr": r[1, 2],
                "max_raw_vif": max(vifs), "covariate_sha256": sha(path)})
    output = pd.DataFrame(records)
    check(len(output) == cfg["conditional_magma"]["planned_tests"], "Conditional family size differs")
    return output


def gp_table(traits):
    columns = {"BETA": "gp_beta", "BETA_STD": "gp_beta_std", "SE": "gp_se", "P": "gp_p",
               "fdr": "gp_q", "NGENES": "gp_genes"}
    tables = []
    for trait in traits:
        path = (f"results/gwas-extension/{trait}.gp.tsv" if trait in ("lbd", "ftd", "hd")
                else f"results/gp/{trait}.tsv")
        tables.append(read(path)[KEY + list(columns)].rename(columns=columns))
    return indexed(pd.concat(tables, ignore_index=True), KEY)


def ld_evidence(cfg):
    tops, drivers, catalog_genes = [], [], []
    raw_loc = read("ref/NCBI37.3.gene.loc", header=None, dtype={"entrez": str, "chr": str},
                   names=["entrez", "chr", "lo", "hi", "strand", "symbol"])
    loc = indexed(raw_loc, ["entrez"])
    blocks = read(cfg["ld_block_influence"]["catalog"], sep=r"\s+")
    blocks["chr"] = blocks.chr.str.removeprefix("chr").astype(int)
    blocks = blocks.sort_values(["chr", "start", "stop"]).reset_index(drop=True)
    labels = set(read("data/spec/primary.groups.tsv").group)
    for trait in cfg["endpoints"]:
        base = SOURCE / f"ld/{trait}"
        ld = pd.read_parquet(base.with_suffix(".parquet"))
        members = indexed(read(base.with_suffix(".genes.tsv"), dtype={"entrez": str}), ["entrez"])
        annot = loc.loc[members.index]
        tss = np.where(annot.strand.eq("+"), annot.lo, annot.hi) - 1
        check(np.array_equal(tss, members.tss0) and np.array_equal(annot.chr.astype(int), members.chr)
              and ((members.tss0 >= members.start) & (members.tss0 < members.stop)).all(), "Invalid TSS assignments")
        np.testing.assert_array_equal(blocks.loc[members.block, ["chr", "start", "stop"]].to_numpy(),
                                      members[["chr", "start", "stop"]].to_numpy())
        check(set(ld.cell_type) == labels and len(ld) == members.block.nunique()*len(labels)
              and not ld.duplicated(["cell_type", "block"]).any(), f"Invalid LD census {trait}")
        check(ld.flagged.eq(ld.absolute_change.ge(cfg["ld_block_influence"]["descriptive_flag_absolute_effect_at_least"])).all(),
              f"LD flags differ {trait}")
        close(ld.standardized_change, (ld.beta_full - ld.beta_deleted)/ld.se_full)
        first = ld.loc[ld.absolute_rank.eq(1)].copy()
        check(set(first.cell_type) == labels and len(first) == len(labels), f"Invalid LD rank-one census {trait}")
        actual_top = (ld.sort_values(["absolute_change", "chr", "start"], ascending=[False, True, True])
                      .drop_duplicates("cell_type").set_index("cell_type"))
        np.testing.assert_array_equal(first.block, actual_top.loc[first.cell_type, "block"])
        gate = load(SOURCE / f"qc/ld/{trait}.gate.json")
        check(gate["passed"] and set(gate["direct_refits"]) == {"first_chr1", "HTT", "APOE"}
              and all(row["status"] == "passed" and row["labels"] == len(labels) and row["max_beta_delta"] <= 1e-10
                      for row in gate["direct_refits"].values()), f"LD direct refit evidence differs for {trait}")
        extremes = ld.groupby("cell_type").agg(ld_occupied_blocks=("block", "size"),
                                               ld_flagged_blocks=("flagged", "sum"),
                                               ld_sign_changes=("sign_change", "sum"),
                                               ld_estimable_blocks=("beta_deleted", "count"))
        tops.append(first.drop(columns=["absolute_rank", "status"]).rename(
            columns={f: f"ld_top_{f}" for f in first.columns if f not in KEY + ["absolute_rank", "status"]})
            .join(extremes, on="cell_type"))
        focus = ld.cell_type.eq(FEATURES.get(trait, ""))
        audit_blocks = [int(members.loc[g, "block"]) for g in ("3064", "348") if g in members.index] + [0]
        subset = ld.loc[ld.flagged | (focus & (ld.absolute_rank.eq(1) | ld.block.isin(audit_blocks)))].copy()
        subset["prespecified_cell"] = subset.cell_type.eq(FEATURES.get(trait, ""))
        subset["prespecified_block"] = subset.block.isin(audit_blocks)
        subset["top_ranked"] = subset.absolute_rank.eq(1)
        drivers.append(subset)
        anchor = trait not in {"lbd", "ftd", "hd"}
        magma_path = (f"data/magma/{trait}.genes.out" if anchor else f"data/gwas-extension/{trait}/magma.genes.out")
        magma = indexed(read(magma_path, sep=r"\s+", dtype={"GENE": str}).rename(columns={"GENE": "entrez"}), ["entrez"])
        spec_path = "data/spec/primary.disease.tsv" if anchor else f"data/gwas-extension/{trait}/specificity/primary.tsv"
        spec = indexed(read(spec_path, dtype={"entrez": str}), ["entrez"])
        check(set(members.index) == set(spec.index), f"LD membership differs from primary gene axis for {trait}")
        if anchor:
            inf = read("results/influential/genes.tsv", dtype={"entrez": str})
            inf = inf.loc[inf.trait.eq(trait) & inf.spec_variant.eq("primary")]
        else:
            inf = read(f"data/gwas-extension/{trait}/influence.primary.tsv", dtype={"gene": str}).rename(
                columns={"gene": "entrez"})
        influence = indexed(inf[["cell_type", "entrez", "dfbetas"]], ["cell_type", "entrez"])
        for row in subset.itertuples(index=False):
            m = members.loc[members.block.eq(row.block)].copy()
            check(len(m) == row.genes_removed, "Block driver gene census differs")
            m = m.join(loc[["symbol"]]).join(magma[["ZSTAT", "P"]].rename(columns={"ZSTAT": "magma_z", "P": "magma_gene_p"}))
            m["primary_specificity"] = spec.loc[m.index, row.cell_type]
            m = m.assign(trait=trait, cell_type=row.cell_type).reset_index()
            m = m.join(influence.rename(columns={"dfbetas": "published_primary_dfbetas"}), on=["cell_type", "entrez"])
            m["block_absolute_rank"] = row.absolute_rank
            m["block_flagged"] = row.flagged
            catalog_genes.append(m)
    return (indexed(pd.concat(tops, ignore_index=True), KEY),
            pd.concat(drivers, ignore_index=True), pd.concat(catalog_genes, ignore_index=True))


def primary_matrix(traits, alpha):
    anchor = read("results/associations.tsv.gz")
    extension = read("results/gwas-extension/primary.tsv")
    source = pd.concat([anchor.loc[anchor.label.eq("primary")], extension], ignore_index=True)
    cols = {"n_genes": "primary_genes", "n_cells": "primary_cells", "n_donors": "primary_donors",
            "beta": "primary_beta", "se": "primary_se", "p": "primary_p", "fdr": "primary_q", "r2": "primary_r2",
            "fdr_across_admitted_primary": "extension_pooled_primary_q"}
    prim = indexed(source[KEY + ["accession", "atlas_release"] + list(cols)].rename(columns=cols), KEY)
    anchor_lodo = read("results/qc/lodo_stability.tsv").rename(columns={
        "total_omissions": "lodo_planned", "tested_omissions": "lodo_estimable",
        "significant_omissions": "lodo_retained", "fraction_significant": "lodo_retained_fraction"})
    extension_lodo = read("results/gwas-extension/lodo_stability.tsv").rename(columns={
        "planned_donors": "lodo_planned", "estimable": "lodo_estimable", "retained_fdr": "lodo_retained",
        "fraction_of_24": "lodo_retained_fraction"})
    lodo = indexed(pd.concat([anchor_lodo, extension_lodo]), KEY)
    lodo = lodo[["lodo_planned", "lodo_estimable", "lodo_retained", "lodo_retained_fraction"]]
    for col in ("lodo_planned", "lodo_estimable", "lodo_retained"):
        lodo[col] = lodo[col].astype("Int64")
    combined = []
    for trait in traits:
        model = read(SOURCE / f"donor/{trait}.tsv")
        beta = prim.loc[trait]
        check(len(beta) == len(model) == 147 and set(beta.index) == set(model.cell_type), "Donor family axis differs")
        for donor_column, primary_column in (("frozen_beta", "primary_beta"), ("frozen_p", "primary_p"),
                                              ("frozen_q", "primary_q"), ("n_genes", "primary_genes")):
            close(model[donor_column], beta.loc[model.cell_type, primary_column])
        check(model.family_slots.eq(147).all() and model.status.eq("estimated").all(), "Incomplete donor family")
        rename = {x: f"donor_{x}" for x in ["n_genes", "n_paired_donors", "target_cells_paired", "rest_cells_paired",
                                              "small_donor_count", "beta", "se", "p", "q", "r2"]}
        combined.append(model[KEY + list(rename)].rename(columns=rename))
    donor = indexed(pd.concat(combined, ignore_index=True), KEY)
    matrix = prim.join(lodo).join(donor, validate="one_to_one")
    matrix["primary_discovery"] = matrix.primary_q.lt(alpha)
    matrix["donor_discovery"] = matrix.donor_q.lt(alpha)
    matrix["donor_discovery_overlap"] = np.select(
        [matrix.primary_discovery & matrix.donor_discovery, matrix.primary_discovery, matrix.donor_discovery],
        ["shared", "primary_only", "donor_only"], default="neither")
    for field in ("beta", "se", "r2"):
        matrix[f"donor_minus_primary_{field}"] = matrix[f"donor_{field}"] - matrix[f"primary_{field}"]
    matrix["donor_beta_sign_change"] = (matrix.donor_beta * matrix.primary_beta).lt(0)
    return matrix


def build(out):
    cfg = yaml.safe_load((HERE / "models.yaml").read_text())
    traits, alpha = cfg["endpoints"], cfg["shared"]["alpha"]
    run, counts = verify_release(cfg)
    timing = chronology(run, cfg)
    crosswalk = donor_crosswalk(run, cfg)
    gp = gp_table(traits)
    conditional = extract_conditional(cfg, gp)
    top, drivers, genes = ld_evidence(cfg)
    matrix = primary_matrix(traits, alpha)
    for other in (gp, top):
        check(set(matrix.index) == set(other.index), "Full evidence axis differs")
        matrix = matrix.join(other, validate="one_to_one")
    close(matrix.primary_beta, matrix.ld_top_beta_full)
    close(matrix.primary_se, matrix.ld_top_se_full)
    fields = ["contrast", "pair", "comparator", "beta", "beta_std", "se", "p", "q", "reciprocal_q",
              "max_raw_vif", "conditional_minus_mean_only_beta", "conditional_minus_mean_only_beta_std"]
    c = indexed(conditional.rename(columns={"target": "cell_type"})[KEY + fields], KEY)
    matrix = matrix.join(c.rename(columns={x: x if x.startswith("conditional_") else f"conditional_{x}" for x in fields}),
                         validate="one_to_one")
    for col in ["conditional_contrast", "conditional_pair"]:
        matrix[col] = matrix[col].astype("Int64")
    matrix["conditional_model_status"] = np.where(matrix.conditional_contrast.notna(), "estimated", "not_planned")
    check(len(matrix) == len(traits) * cfg["shared"]["planned_cell_types"] == 882
          and matrix.conditional_q.notna().sum() == 36, "Unexpected evidence matrix or contrast slots")
    overlap = (matrix.groupby(level="trait").agg(primary_hits=("primary_discovery", "sum"),
        donor_hits=("donor_discovery", "sum"), sign_changes=("donor_beta_sign_change", "sum"),
        median_signed_beta_change=("donor_minus_primary_beta", "median")))
    crosstab = matrix.groupby(level="trait").donor_discovery_overlap.value_counts().unstack(fill_value=0)
    overlap = overlap.join(crosstab).loc[traits].reset_index()
    matrix = matrix.reindex(traits, level="trait").reset_index()
    check(matrix.groupby("trait").size().eq(147).all(), "Endpoint rows were lost")
    deviations = matrix.loc[matrix.donor_discovery_overlap.ne("neither"),
                            KEY + ["primary_beta", "donor_beta", "donor_minus_primary_beta", "primary_q", "donor_q",
                                   "donor_discovery_overlap", "donor_n_paired_donors"]]
    table_map = {"evidence_matrix": matrix, "conditional_reciprocals": conditional, "ld_drivers": drivers,
                 "ld_driver_genes": genes, "donor_overlap": overlap, "donor_discovery_union": deviations,
                 "gate_chronology": timing}
    out.mkdir(parents=True, exist_ok=True)
    for name, table in table_map.items():
        table.to_csv(out / f"{name}.tsv", sep="\t", index=False, na_rep="NA")
    qc = {"source_release": RELEASE, "executed_implementation": run["implementation_commit"],
          "verified_ledger_entries": counts, "donor_crosswalk": crosswalk,
          "ld_gates_with_direct_refits": sum(
              all(r["status"] == "passed" for r in load(SOURCE / f"qc/ld/{t}.gate.json")["direct_refits"].values())
              for t in traits),
          "output_rows": {name: len(table) for name, table in table_map.items()},
          "old_provisional_qc_status_files": "superseded by corrected run",
          "new_enrichment_models": 0, "new_significance_tests": 0}
    (out / "audit.qc.json").write_text(json.dumps(qc, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    build(parser.parse_args().output)
