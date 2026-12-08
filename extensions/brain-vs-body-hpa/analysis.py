"""Frozen aggregate expression properties and gated MAGMA analysis."""
from datetime import datetime, timezone
from decimal import Decimal
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import false_discovery_control, rankdata, t as student_t
import yaml
import zarr

from seismic_ts2.commit_ids import remap_commit
from inspect_inputs import audit, read_hpa, EXPRESSION, HPA, raw_ids

DIR = Path("exploratory/central-peripheral")
OUT = Path("results/central-peripheral")
DATA = Path("data/central-peripheral")
LOG = Path("logs/central-peripheral")
BINARY = "ref/bin/magma"
EXT = {"lbd", "ftd", "hd"}
HPA_ID = "hpa_brain"
TS2_ID = "ts2_body_ocular"
PREDICTORS = ("primary", "rank_sensitivity")
REFS = {"master": "refs/heads/master", "extension": "refs/tags/extension-fc3de24^{}",
        "extension_audit": "refs/heads/audit/extension-fc3de24",
        "enhancement_design": "refs/tags/scientific-enhancement-design-v1^{}",
        "enhancement": "refs/heads/scientific-enhancement/design",
        "enhancement_audit": "refs/heads/audit/scientific-enhancement-35ec08f"}


def require(valid, message):
    if not valid:
        raise ValueError(message)


def read(path, **kwargs):
    return pd.read_csv(path, sep=kwargs.pop("sep", "\t"), float_precision="round_trip", **kwargs)


def load(path):
    return json.loads(Path(path).read_text())


def sha(path, method="sha256"):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, method).hexdigest()


def write(table, output):
    table.to_csv(output, sep="\t", index=False, na_rep="NA")


def indexed(frame, column):
    require(frame[column].is_unique and frame[column].notna().all(), f"Duplicate/missing {column}")
    return frame.set_index(column)


def prefix(trait):
    return Path(f"data/gwas-extension/{trait}/magma" if trait in EXT else f"data/magma/{trait}")


def verify(config):
    design = subprocess.check_output(["git", "rev-parse", "refs/tags/central-peripheral-design-v1^{}"],
                                     text=True).strip()
    require(design.startswith("86b4e75") and config == yaml.safe_load((DIR / "design.yaml").read_text()),
            "Frozen central–peripheral design differs")
    for name in ("PROTOCOL.md", "design.yaml", "inputs.sha256", "common_genes.tsv", "intake.qc.json",
                 "hpa_labels.tsv", "hpa_unmatched.tsv", "inspect_inputs.py"):
        path = DIR / name
        require(path.read_bytes() == subprocess.check_output(["git", "show", f"{design}:{path}"]),
                f"Frozen input changed: {path}")
    for key, ref in REFS.items():
        got = subprocess.check_output(["git", "rev-parse", ref], text=True).strip()
        require(got == remap_commit(config["source_refs"][key]), f"Release {ref} changed")
    ledgers = [DIR / "inputs.sha256", Path("exploratory/scientific-enhancement/cube-manifest.sha256")]
    ledgers += [Path(f"results/{d}/checksums.sha256") for d in (
        "gwas-extension", "scientific-enhancement", "scientific-enhancement-audit")]
    counts = {}
    for ledger in ledgers:
        records = [line.split(maxsplit=1) for line in ledger.read_text().splitlines()]
        for digest, path in records:
            require(sha(path) == digest, f"Input checksum differs: {path}")
        counts[str(ledger)] = len(records)
    # Rebuild the existing intake QC from the exact source data and compare byte-for-byte.
    with TemporaryDirectory(prefix="central-peripheral-intake-") as raw:
        temp = Path(raw)
        audit(temp)
        for path in temp.iterdir():
            require(path.read_bytes() == (DIR / path.name).read_bytes(), f"Intake replay differs: {path.name}")
    for name in ("g1_passed", "g2_controls", "gene_loss_passed", "track_b_equivalence"):
        require(load(f"results/qc/{name}.json")["passed"], f"Frozen {name} status failed")
    gs = config["universe"]["maximum_technical_gene_loss"]
    snp = config["universe"]["maximum_technical_snp_loss"]
    require(all(row["passed"] and row["loss_fraction"] <= gs
                for row in load("results/qc/gene_loss_passed.json")["stages"]), "Anchor gene-loss QC")
    require(read("results/qc/independent_magma.tsv").loss_fraction.le(snp).all(), "Anchor SNP-loss QC")
    for trait in EXT:
        gate = load(f"data/gwas-extension/{trait}/gene_gate.json")
        require(gate["status"] == "passed" and all(s["passed"] and s["loss_fraction"] <= gs for s in gate["variants"])
                and gate["legacy_primary_check"]["passed"], f"Frozen extension gene gate: {trait}")
        stats = load(f"logs/gwas-extension/{trait}.magma.qc.json")
        require(stats["status"] == "gene_analysis_complete" and stats["total_loss_fraction"] <= snp
                and load(f"data/gwas-extension/{trait}/equivalence.json")["passed"],
                f"Frozen extension SNP or equivalence gate: {trait}")
    require(sha(BINARY, "md5") == config["model"]["binary_md5"], "MAGMA binary differs")
    return {"passed": True, "design_commit": design, "source_refs": config["source_refs"],
            "implementation_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
            "utc": datetime.now(timezone.utc).isoformat(), "genes": config["universe"]["size"],
            "ledger_counts": counts, "ledger_sha256": {str(p): sha(p) for p in ledgers},
            "code_sha256": {str(p): sha(p) for p in sorted(DIR.glob("*.py")) + [DIR / "Snakefile"]},
            "software": {pkg: version(pkg) for pkg in ("numpy", "pandas", "scipy", "zarr", "snakemake", "matplotlib")},
            "magma_md5": sha(BINARY, "md5")}


def properties(expression):
    x = np.asarray(expression, dtype=np.float64)
    require(x.ndim == 2 and x.shape[1] > 1 and np.isfinite(x).all() and (x >= 0).all(),
            "Invalid aggregate expression values")
    mean = x.mean(axis=1)
    centered = x - mean[:, None]
    constant = np.ptp(x, axis=1) == 0
    centered[constant] = 0
    ranks = (rankdata(x, method="average", axis=1) - (x.shape[1]+1)/2) / (x.shape[1]-1)
    require(all((np.abs(p.sum(axis=1)) <= 1e-10).all() and (p[constant] == 0).all()
                for p in (centered, ranks)), "Centered-property validation failed")
    return mean, centered, ranks


def prepare(atlas, config, output):
    common = indexed(read(DIR / "common_genes.tsv", dtype={"entrez": str}), "entrez")
    if atlas == HPA_ID:
        labels = read(DIR / "hpa_labels.tsv")[["Cell type", "Cell type class"]].rename(
            columns={"Cell type": "cell_type", "Cell type class": "label_context"})
        raw, asset = read_hpa(EXPRESSION)
        matrix = raw.pivot(index="Gene", columns="Cell type", values="nCPM")
        require(set(matrix.columns) == set(labels.cell_type), "HPA cell-type label membership changed")
        linear = matrix.loc[common.hpa_ensembl_id, labels.cell_type].to_numpy()
        require(np.count_nonzero((linear == 0).all(axis=1)) == config["universe"]["expected_shared_all_zero_hpa_genes"],
                "HPA observed zero census differs")
        e = np.log2(1+linear)
        n_cells = None
    else:
        labels = read("data/spec/primary.groups.tsv").rename(columns={"tissues": "label_context"})
        root = Path("data/stats/cube.zarr")
        groups = pd.read_parquet(root / "groups.parquet")
        gene_ids = pd.Index(pd.read_parquet(root / "genes.parquet").ensembl_id)
        assays = yaml.safe_load(Path("config/analysis.yaml").read_text())["atlas"]["droplet_assays"]
        rows = groups.loc[groups.cell_type.isin(labels.cell_type) & groups.assay.isin(assays)]
        label_axis = pd.Index(labels.cell_type)
        code = label_axis.get_indexer(rows.cell_type)
        counts = rows.groupby("cell_type").agg(n_cells=("n", "sum"), n_donors=("donor", "nunique")).loc[label_axis]
        require(np.array_equal(counts, labels[["n_cells", "n_donors"]])
                and int(rows.n.sum()) == 954287 and rows.donor.nunique() == 23, "TS2 primary support changed")
        indicator = sparse.csr_matrix((np.ones(len(rows)), (code, np.arange(len(rows)))),
                                      shape=(len(labels), len(rows)))
        array = zarr.open_group(root, mode="r")["S1"]
        positions = gene_ids.get_indexer(common.ensembl_id)
        require(gene_ids.is_unique and (positions >= 0).all(), "TS2 common genes changed")
        e = np.empty((len(common), len(labels)))
        for start in range(0, len(gene_ids), array.chunks[1]):
            stop = start + array.chunks[1]
            keep = (positions >= start) & (positions < stop)
            if keep.any():
                stats = array.oindex[rows.index.to_numpy(), slice(start, stop)]
                e[keep] = (indicator @ stats)[:, positions[keep]-start].T / counts.n_cells.to_numpy()
        labels = labels[["cell_type", "label_context", "n_cells", "n_donors"]]
        n_cells = int(rows.n.sum())
    k = len(labels)
    require(len(common) == config["universe"]["size"] and k == config["atlases"][atlas]["labels"]
            and labels.cell_type.is_unique, "Frozen genes or label counts differ")
    keys = [f"ct_{i:03}" for i in range(1, k+1)]
    labels = labels.assign(VARIABLE=keys)
    write(labels, output.labels)
    mean, centered, ranks = properties(e)
    for path, values in ((output.primary, centered), (output.ranks, ranks)):
        frame = pd.DataFrame(values, index=common.index, columns=keys)
        frame.assign(mean_expr=mean).rename_axis("GENE").reset_index().to_parquet(path, index=False)
    return {"passed": True, "genes": len(common), "labels": k, "cells": n_cells,
            "mean_expr_max": float(mean.max()), "max_centered_row_sum": float(abs(centered.sum(axis=1)).max()),
            "max_rank_row_sum": float(abs(ranks.sum(axis=1)).max()),
            "constant_expression_rows": int(np.count_nonzero(np.ptp(e, axis=1) == 0))}


def bh(values, missing=1):
    p = np.array(values, dtype=float)
    valid = np.isfinite(p)
    require(((0 <= p[valid]) & (p[valid] <= 1)).all(), "Invalid p-values")
    out = false_discovery_control(np.where(valid, p, missing))
    out[~valid] = np.nan
    return out


def control_ols(x, mean, z):
    """FWL partial regression with one-sided Student t p-values."""
    x, mean, z = map(lambda values: np.asarray(values, dtype=float), (x, mean, z))
    design = np.column_stack((np.ones(len(z)), mean))
    require(len(z) > 3 and np.linalg.matrix_rank(design) == 2, "Unestimable mean expression control")
    u, _ = np.linalg.qr(design)
    yc = z - u @ (u.T @ z)
    xc = x - u @ (u.T @ x)
    sxx = np.square(xc).sum(0)
    good = (np.ptp(x, axis=0) > 0) & (sxx > np.finfo(float).eps * np.square(x).sum(0))
    with np.errstate(divide="ignore", invalid="ignore"):
        beta = (xc.T @ yc) / sxx
        se = np.sqrt(np.square(yc[:, None] - xc * beta).sum(0) / (len(z)-3) / sxx)
        t = beta/se
        p = student_t.sf(t, len(z)-3)
    good &= np.isfinite(p) & np.isfinite(se) & (se > 0)
    return pd.DataFrame({key: np.where(good, value, np.nan)
                         for key, value in (("beta", beta), ("se", se), ("t", t), ("p", p))})


def markers(config):
    expr, _ = read_hpa(EXPRESSION)
    rows = []
    for target, pair in config["controls"]["hpa_markers"].items():
        test = []
        for marker in pair:
            data = indexed(expr.loc[expr["Gene name"].eq(marker)], "Cell type")
            require(data.Gene.nunique() == 1 and len(data) == 48, f"Invalid marker {marker}")
            value = float(data.loc[target, "nCPM"])
            rank = int(data.nCPM.gt(value).sum()) + 1
            test.append({"gene_symbol": marker, "hpa_gene": data.loc[target, "Gene"], "target": target,
                         "target_nCPM": value, "rank": rank})
        passed = (min(r["target_nCPM"] for r in test) >= config["controls"]["marker_min_positive_target_nCPM"]
                  and min(r["rank"] for r in test) <= config["controls"]["marker_max_rank_for_one_of_pair"])
        rows.extend({**row, "pair_passed": passed} for row in test)
    return pd.DataFrame(rows), {"passed": all(row["pair_passed"] for row in rows), "markers": len(rows), "pairs": len(rows)//2}


def controls(atlas, matrix_path, labels_path, config):
    table = indexed(pd.read_parquet(matrix_path), "GENE")
    labels = read(labels_path)
    keys = list(labels.VARIABLE)
    rules = config["controls"]["genetic"]
    overlap = load(DIR / "intake.qc.json")["control_overlap"]
    families, evidence = [], []
    for control, setting in rules.items():
        if setting["atlas"] != atlas:
            continue
        if control == "hpa_archived_scz":
            scores = indexed(read(HPA / "Scz_new.genes.out", sep=r"\s+", dtype={"GENE": str}), "GENE").ZSTAT
        else:
            scores = indexed(read(f"data/magma/{control}.z.tsv", dtype={"entrez": str}), "entrez").z
        genes = table.index.intersection(scores.index, sort=False)
        require(len(genes) == overlap[control]["shared"] and len(keys) == setting["slots"], "Control axis changed")
        x = table.loc[genes]
        stats = control_ols(x[keys], x.mean_expr, scores.loc[genes])
        stats["q"] = bh(stats.p, config["multiplicity"]["unestimable_adjustment_p"])
        result = pd.concat([labels, stats], axis=1).assign(
            atlas=atlas, control=control, n_genes=len(genes), family_slots=len(keys),
            prespecified_target=labels.cell_type.isin(setting["pass_any_target"]))
        result["target_passed"] = result.prespecified_target & result.beta.gt(0) & result.q.lt(config["multiplicity"]["alpha"])
        targets = result.loc[result.prespecified_target, ["cell_type", "beta", "p", "q", "target_passed"]]
        families.append(result)
        evidence.append({"control": control, "passed": bool(targets.target_passed.any()), "tests": len(result),
                         "genes": len(genes), "targets": json.loads(targets.to_json(orient="records", double_precision=15))})
    return pd.concat(families, ignore_index=True), {"passed": all(row["passed"] for row in evidence), "controls": evidence,
                                                   "tests": sum(map(len, families))}


def schizophrenia_provenance():
    archive_path = Path("data/raw/zenodo/all_data.zip")
    member = "all_data/processed_gwas/tm_gwas/zscore/Scz_new.genes.out"
    path = HPA / "Scz_new.genes.out"
    with ZipFile(archive_path) as archive:
        raw_members = [name for name in archive.namelist() if name.lower().endswith(".genes.raw")]
        with archive.open(member) as scores:
            require(hashlib.file_digest(scores, "sha256").hexdigest() == sha(path)
                    == "cfb22995bf3ae9fa178ec4fd4aadbf80d67c3b7042c35e62d2d931ad870b6273", "SCZ archive differs")
    scores = indexed(read(path, sep=r"\s+", dtype={"GENE": str}), "GENE")
    fingerprint = {"genes": len(scores), "nominal_genes": int(scores.P.lt(.05).sum()),
                   "fdr_genes": int((bh(scores.P) < .05).sum())}
    require(fingerprint == {"genes": 18449, "nominal_genes": 6383, "fdr_genes": 4068}
            and not raw_members, "SCZ source fingerprint or archive inventory differs")
    return {"passed": True, "source": "Trubetskoy et al. (2022), Nature, 10.1038/s41586-022-04434-5",
            "snp_accession": None, "snp_accession_status": "exact input and ancestry subset unverified",
            "scz_gene_score_sha256": sha(path), "archive_doi": "10.5281/zenodo.15582078", "archive_member": member,
            "archive_genes_raw_members": len(raw_members), "score_gene_n_min": int(scores.N.min()),
            "score_gene_n_max": int(scores.N.max()), "study_level_sample_size": 320404, **fingerprint,
            "source_supplement": "41467_2025_63753_MOESM5_ESM.xlsx (Sheet1 row 13)",
            "supplement_sha256": "5c6f5f556b76187bb225bde3ae3a4abb029e563efe9090b9c4ee7d3454dbd4c6",
            "ld_aware_compatible": False,
            "compatibility_reason": "All three control inputs provide gene scores without matching gene correlations"}


def run_magma(raw, matrix, target, config, internal):
    target.parent.mkdir(parents=True, exist_ok=True)
    require(matrix.index.is_unique and set(matrix.index).issubset(raw_ids(raw))
            and np.isfinite(matrix).all().all(), "MAGMA covariate gene axis changed")
    covar = Path(f"{target}.covar.tsv")
    matrix.rename_axis("GENE").to_csv(covar, sep="\t")
    cmd = [BINARY, "--gene-results", str(raw), "--gene-covar", str(covar),
           "--model", *config["model"]["model_flags"], "--out", str(target)]
    with Path(f"{target}.console.log").open("w") as stream:
        subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, check=True)
    output = Path(f"{target}.gsa.out")
    source = output.read_text()
    headers = source.splitlines()
    required = [f"# TOTAL_GENES = {len(matrix)}", "# CONDITIONED_HIDDEN = mean_expr (covar)",
                "# TEST_DIRECTION = one-sided, positive (set), one-sided, positive (covar)",
                internal]
    require(all(value in headers for value in required),
            f"MAGMA metadata differs for {target}: {[line for line in required if line not in headers]}")
    tests = indexed(read(output, sep=r"\s+", comment="#", dtype=str), "VARIABLE")
    require(set(tests.index) == set(matrix.columns) - {"mean_expr"} and tests.TYPE.eq("COVAR").all()
            and tests.NGENES.astype(int).eq(len(matrix)).all(), f"MAGMA test or gene count differs for {target}")
    values = tests[["BETA", "BETA_STD", "SE", "P"]].astype(float)
    require(np.isfinite(values).all().all() and values.SE.gt(0).all() and values.P.between(0, 1).all(),
            f"MAGMA model could not be estimated for {target}")
    log = Path(f"{target}.log")
    log_text = log.read_text()
    require(all(item in log_text for item in ("Welcome to MAGMA v1.10",
                "truncating Z-scores 3 points below zero or 6 standard deviations above the mean",
                "truncating covariate values more than 5 standard deviations from the mean")),
            f"Unexpected MAGMA version or truncation for {target}")
    warnings = [line.strip() for line in log_text.splitlines() if re.search("warn|collinear|singular", line, re.I)]
    return tests, {"command": cmd, "genes": len(matrix), "tests": len(tests), "header": required, "warnings": warnings,
                   "raw_sha256": sha(raw), "covariate_sha256": sha(covar), "magma_output_sha256": sha(output),
                   "magma_log_sha256": sha(log)}


def frozen_internal(trait):
    file = Path(f"results/gwas-extension/{trait}.gp.gsa.out" if trait in EXT else f"results/gp/{trait}.gsa.out")
    return next(line for line in file.read_text().splitlines() if line.startswith("# CONDITIONED_INTERNAL ="))


def smoke(config):
    where = DATA / "magma/synthetic"
    where.mkdir(parents=True, exist_ok=True)
    raw = where / "fixture.genes.raw"
    rng = np.random.default_rng(20261205)
    n = 160
    x = rng.normal(size=(n, 2))
    z = 0.65*x[:, 0] + 0.4*x[:, 1] + rng.normal(size=n)
    ids = [str(200000+i) for i in range(n)]
    with raw.open("w") as handle:
        handle.write("# VERSION = 110\n# COVAR = NSAMP MAC\n")
        for i, gene in enumerate(ids):
            lo = 100001 + 10000000*(i%8)
            handle.write(f"{gene} {1+i//8} {lo} {lo+1000} {10+i%7} {3+i%4} 10000 {50+i%37} {z[i]:.17g}\n")
    x = pd.DataFrame(x, index=ids, columns=["target_property", "mean_expr"])
    tests, qc = run_magma(raw, x, where / "positive", config,
                          "# CONDITIONED_INTERNAL = gene size, gene density, inverse mac, log(gene size), log(gene density), log(inverse mac)")
    row = tests.loc["target_property"].to_dict()
    require(float(row["BETA"]) > 0 and float(row["P"]) < .05, "Synthetic MAGMA direction check failed")
    return {**qc, "passed": True, "row": row}


def baseline(config):
    saved = indexed(read("results/gp/AD_bellenguez2022.tsv", dtype=str), "cell_type").loc["intermediate monocyte"]
    key = saved.VARIABLE
    x = indexed(read("data/gp/primary.tsv", dtype={"GENE": str}), "GENE")
    expected = read("data/spec/primary.disease.tsv", usecols=["entrez"], dtype=str).entrez
    require(len(x) == 14857 and set(x.index) == set(expected), "Unexpected AD baseline gene axis")
    x = x[[key, "mean_log_expr"]].rename(columns={"mean_log_expr": "mean_expr"})
    tests, qc = run_magma(Path(f"{prefix('AD_bellenguez2022')}.genes.raw"), x, DATA / "magma/baseline/ad",
                          config, frozen_internal("AD_bellenguez2022"))
    actual = tests.loc[key].to_dict()
    deltas = {}
    for col in ("BETA", "BETA_STD", "SE", "P"):
        printed = Decimal(saved[col])
        unit = Decimal(1).scaleb(printed.as_tuple().exponent)
        delta = abs(Decimal(actual[col]) - printed)
        require(delta <= unit, f"AD MAGMA baseline delta exceeds printed precision for {col}")
        deltas[col] = {"delta": str(delta), "maximum": str(unit), "saved": saved[col], "replay": actual[col]}
    return {**qc, "passed": True, "cell_type": saved.name, "numerical_replay": deltas, "row": actual}


def fit(trait, atlas, predictor, inputs, config):
    labels = read(inputs.labels)
    n = config["universe"]["size"]
    family = f"{trait}.{atlas}.{predictor}"
    gates = {str(path): load(path) for path in inputs.gates}
    held = [path for path, result in gates.items() if not result["passed"]]
    result = labels.assign(endpoint=trait, atlas=atlas, predictor=predictor, family=family,
                           universe_genes=n, family_slots=len(labels), n_genes=np.nan,
                           beta=np.nan, beta_std=np.nan, se=np.nan, p=np.nan, q=np.nan,
                           fdr_positive=False, status="held_gate" if held else "unestimable_property",
                           reason=";".join(held) if held else "constant_or_collinear_with_mean_expr")
    require(len(result) == config["atlases"][atlas]["labels"], f"Wrong number of slots for {family}")
    evidence = {"family": family, "passed": not held, "held_gates": held, "slots": len(result),
                "gate_sha256": {path: sha(path) for path in gates}}
    result = result.assign(**{"gate_record": str(LOG / "families" / f"{family}.qc.json")})
    if held:
        return result, {**evidence, "tested": 0, "discoveries": 0, "unestimable": 0}
    x = indexed(pd.read_parquet(inputs.properties), "GENE")
    axis = read(DIR / "common_genes.tsv", dtype={"entrez": str}).entrez
    raw = Path(f"{prefix(trait)}.genes.raw")
    require(list(x.index) == list(axis) and list(x) == [*labels.VARIABLE, "mean_expr"], f"Axis changed for {family}")
    mean = x.mean_expr.to_numpy()
    design = np.column_stack((np.ones(n), mean))
    require(np.linalg.matrix_rank(design) == 2, f"Constant conditioner for {family}")
    keys = [key for key in labels.VARIABLE if np.linalg.matrix_rank(np.column_stack((design, x[key]))) == 3]
    qc = {}
    if keys:
        values, qc = run_magma(raw, x[[*keys, "mean_expr"]], DATA / "magma/families" / family,
                               config, frozen_internal(trait))
        values = values.loc[keys, ["NGENES", "BETA", "BETA_STD", "SE", "P"]].astype(float)
        mask = result.VARIABLE.isin(keys)
        result.loc[mask, ["n_genes", "beta", "beta_std", "se", "p"]] = values.to_numpy()
        result.loc[mask, ["status", "reason"]] = ["tested", ""]
    result["q"] = bh(result.p, config["multiplicity"]["unestimable_adjustment_p"])
    result["fdr_positive"] = result.q.lt(config["multiplicity"]["alpha"]) & result.beta.gt(0)
    return result, {**evidence, **qc, "tested": len(keys), "discoveries": int(result.fdr_positive.sum()),
                    "unestimable": len(result)-len(keys), "property_sha256": sha(inputs.properties)}
