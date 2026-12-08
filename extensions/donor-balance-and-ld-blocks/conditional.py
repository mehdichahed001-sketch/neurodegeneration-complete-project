"""Gated MAGMA gene-property contrasts."""
from decimal import Decimal
from pathlib import Path
import re
import subprocess

import numpy as np
import pandas as pd

from common import DATA, EXT, NGENES, adjust, endpoint, require, tsv, unique, write_table

BINARY = "ref/bin/magma"


def contrasts(cfg):
    return [(target, other) for pair in cfg["conditional_magma"]["reciprocal_pairs"]
            for target, other in (pair, pair[::-1])]


def covariates(trait, cfg):
    paths = endpoint(trait)
    axis = unique(tsv(paths["spec"], usecols=["entrez"], dtype={"entrez": str}), ["entrez"]).index
    labels = unique(tsv(paths["labels"]), ["cell_type"]).VARIABLE
    data = unique(tsv(paths["covar"], dtype={"GENE": str}), ["GENE"])
    raw_genes = set(pd.read_csv(paths["raw"], sep=r"\s+", comment="#", usecols=[0], header=None,
                               dtype=str)[0])
    require(len(data) == len(axis) == NGENES.get(trait, 14857) and set(data.index) == set(axis)
            and set(axis).issubset(raw_genes) and np.isfinite(data).all().all()
            and len(labels) == cfg["shared"]["planned_cell_types"] and labels.is_unique,
            f"MAGMA raw data, covariates and frozen genes disagree for {trait}")
    return paths, labels, data


def run_magma(raw, covar, prefix, conditioners):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    path = Path(f"{prefix}.covar.tsv")
    covar.rename_axis("GENE").to_csv(path, sep="\t")
    cmd = [BINARY, "--gene-results", str(raw), "--gene-covar", str(path),
           "--model", "direction-covar=greater", "condition-hide=" + ",".join(conditioners), "--out", str(prefix)]
    with Path(f"{prefix}.console.log").open("w") as handle:
        subprocess.run(cmd, check=True, stdout=handle, stderr=subprocess.STDOUT)
    return parse_magma(f"{prefix}.gsa.out", f"{prefix}.log", len(covar), conditioners)


def parse_magma(output, log, count, conditioners):
    header = Path(output).read_text()
    actual = re.search(r"^# CONDITIONED_HIDDEN = (.*)$", header, re.MULTILINE)
    require(actual is not None and set(re.findall(r"(\w+) \(covar\)", actual[1])) == set(conditioners)
            and "# TEST_DIRECTION = one-sided, positive (set), one-sided, positive (covar)" in header,
            "MAGMA conditions or direction differ")
    tests = pd.read_csv(output, sep=r"\s+", comment="#", dtype=str)
    require(len(tests) == 1 and tests.iloc[0].VARIABLE == "target_spec" and tests.iloc[0].TYPE == "COVAR",
            "Expected one MAGMA target-spec test")
    row = tests.iloc[0].to_dict()
    require(int(row["NGENES"]) == count and all(np.isfinite(float(row[x])) for x in ("BETA", "BETA_STD", "SE", "P"))
            and float(row["SE"]) > 0 and 0 <= float(row["P"]) <= 1, "MAGMA test counts or values differ")
    warnings = [line.strip() for line in Path(log).read_text().splitlines()
                if re.search(r"warn|collinear|singular", line, re.I)]
    return row, warnings


def smoke():
    """Independent synthetic genes in MAGMA's v1.10 raw format with no off-diagonal LD."""
    where = DATA / "magma/smoke"
    where.mkdir(parents=True, exist_ok=True)
    raw = where / "synthetic.genes.raw"
    rng = np.random.default_rng(20261205)
    n = 160
    x = rng.normal(size=(n, 3))
    z = 0.35 * x[:, 0] + 0.4 * x[:, 1] + rng.normal(size=n)
    with raw.open("w") as handle:
        handle.write("# VERSION = 110\n# COVAR = NSAMP MAC\n")
        for i in range(n):
            chrom, position = 1 + i // 8, 100001 + 10000000 * (i % 8)
            handle.write(f"{200000+i} {chrom} {position} {position+1000} {10+i%7} "
                         f"{3+i%4} 10000 {50+i%37} {z[i]:.17g}\n")
    matrix = pd.DataFrame(x, index=range(200000, 200000 + n),
                          columns=["target_spec", "comparator_spec", "mean_log_expr"])
    row, warnings = run_magma(raw, matrix, where / "conditional", ["mean_log_expr", "comparator_spec"])
    return {"passed": True, "genes": n, "tests": 1, "row": row, "warnings": warnings}


def baseline_gate(trait, cfg):
    paths, labels, data = covariates(trait, cfg)
    key = labels.loc["intermediate monocyte"]
    x = data[[key, "mean_log_expr"]].rename(columns={key: "target_spec"})
    row, warnings = run_magma(paths["raw"], x, DATA / f"magma/{trait}/baseline", ["mean_log_expr"])
    saved = tsv(paths["gp"]).set_index("VARIABLE").loc[key]
    require(int(row["NGENES"]) == int(saved.NGENES), "Baseline gene counts differ")
    checks = {}
    for name in ("BETA", "BETA_STD", "SE", "P"):
        delta = abs(float(row[name]) - float(saved[name]))
        unit = float(Decimal(1).scaleb(Decimal(row[name]).as_tuple().exponent))
        require(delta <= unit, f"Conditional MAGMA baseline differs: {trait}/{name} delta={delta}")
        checks[name] = {"delta": delta, "printed_precision": unit}
    return {"passed": True, "genes": len(x), "tests": 1, "row": row, "baseline_deltas": checks,
            "warnings": warnings}


def calculate_vif(values):
    x = values - values.mean(axis=0)
    scale = np.linalg.norm(x, axis=0)
    if (scale == 0).any():
        return None, "constant_custom_covariate"
    x /= scale
    if np.linalg.matrix_rank(x) != x.shape[1]:
        return None, "rank_deficient_custom_covariates"
    # Diagonal of the inverse correlation matrix equals 1/(1-R²) for each column.
    return np.diag(np.linalg.inv(x.T @ x)).tolist(), None


def run_endpoint(trait, cfg, baseline, smoke_qc):
    pairs = contrasts(cfg)
    rows = []
    n = NGENES.get(trait, 14857)
    passed = baseline["passed"] and smoke_qc["passed"]
    if passed:
        paths, labels, data = covariates(trait, cfg)
    for number, (target, other) in enumerate(pairs, start=1):
        row = {"trait": trait, "contrast": number, "target": target, "comparator": other,
               "planned_genes": n, "n_genes": None, "beta": None, "beta_std": None, "se": None, "p": None,
               "target_vif": None, "comparator_vif": None, "mean_expr_vif": None,
               "status": "held", "reason": None, "warnings": None}
        rows.append(row)
        if not passed:
            row["reason"] = "MAGMA_synthetic_gate" if not smoke_qc["passed"] else "MAGMA_baseline_gate"
            continue
        target_key, other_key = labels.loc[target], labels.loc[other]
        x = data[[target_key, other_key, "mean_log_expr"]].rename(
            columns={target_key: "target_spec", other_key: "comparator_spec"})
        vif, reason = calculate_vif(x.to_numpy())
        if reason:
            row["reason"] = reason
            continue
        row.update(zip(("target_vif", "comparator_vif", "mean_expr_vif"), vif, strict=True))
        if max(vif) > cfg["conditional_magma"]["maximum_qc_vif"]:
            row["reason"] = "VIF_above_10"
            continue
        try:
            model, warnings = run_magma(paths["raw"], x, DATA / f"magma/{trait}/contrast_{number:02}",
                                         ["mean_log_expr", "comparator_spec"])
        except (ValueError, OSError, subprocess.CalledProcessError) as error:
            row["reason"] = f"MAGMA_model_failed: {error}"
            continue
        row.update(status="estimated", n_genes=int(model["NGENES"]), beta=float(model["BETA"]),
                   beta_std=float(model["BETA_STD"]), se=float(model["SE"]), p=float(model["P"]),
                   warnings=" | ".join(warnings))
    data = pd.DataFrame(rows)
    return data, {"passed": passed, "planned": len(rows), "estimated": int(data.status.eq("estimated").sum()),
                  "held": data.loc[data.status.eq("held"), ["contrast", "reason"]].to_dict("records"), "genes": n}


def collect(paths, cfg):
    data = pd.concat([tsv(path) for path in paths], ignore_index=True)
    require(len(data) == cfg["conditional_magma"]["planned_tests"]
            and not data.duplicated(["trait", "contrast"]).any()
            and set(data.trait) == set(cfg["endpoints"]), "Conditional family membership differs")
    template = contrasts(cfg)
    for _, rows in data.groupby("trait"):
        expected = list(rows.sort_values("contrast")[["target", "comparator"]].itertuples(index=False, name=None))
        require(expected == template, "Conditional family contrast labels differ")
    data["q"] = adjust(data.p, cfg["shared"]["unestimable_adjustment_p"])
    data["family_slots"] = len(data)
    return data, {"planned": len(data), "estimated": int(data.p.notna().sum()),
                  "held": int(data.p.isna().sum()), "fdr_hits": int(data.q.lt(cfg["shared"]["alpha"]).sum())}
