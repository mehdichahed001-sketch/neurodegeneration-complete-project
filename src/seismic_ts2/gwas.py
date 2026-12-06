"""Prepare audited SNP-wise MAGMA inputs from the selected GWAS releases."""

import gzip
import re

import numpy as np
import pandas as pd
from scipy.special import log_ndtr

GWAS_COLUMNS = {
    "AD_bellenguez2022": ("hm_rsid", ["n_cas", "n_con"]),
    "PD_nalls2019": ("rsid", ["N_cases", "N_controls"]),
    "ALS_vanrheenen2021_EUR": ("hm_rsid", []),
    "ALS_vanrheenen2021_EUR_original": ("rsid", ["N_effective"]),
}


def harmonize(path, key, p_floor, cohort_size, report, chunksize=250_000):
    """Read the complete gzip stream, preserving each record's sample size."""
    rsid, n_columns = GWAS_COLUMNS[key]
    if not n_columns:
        raise ValueError(f"{key}: no verified sample-size field")
    with gzip.open(path, "rt") as source:
        header = source.readline().rstrip("\r\n").split("\t")
    needed = {rsid, "p_value", "beta", "standard_error", *n_columns}
    info_fields = [field for field in header if re.search(r"info|imputation", field, re.I)]
    if len(set(header)) != len(header) or not needed.issubset(header):
        raise ValueError(f"{key}: unexpected GWAS header {header}")
    if info_fields not in ([], ["INFO"]):
        raise ValueError(f"{key}: ambiguous INFO fields {info_fields}")

    sample = {"columns": n_columns, "cohort_size_upper_bound": cohort_size,
              "field_ranges": {name: {} for name in n_columns}}
    report.update(header=header, sample_size=sample, info_fields=info_fields,
                  frequency_fields=[field for field in header if "frequency" in field.lower()], snps={
        "input": 0, "non_rsid": 0, "duplicates": 0, "invalid_p": 0, "invalid_n": 0,
        "info_below_0_8_or_missing": 0, "zero_p_recomputed": 0, "p_floored": 0, "output": 0,
    })
    qc = report["snps"]
    frames = []
    for chunk in pd.read_csv(path, sep="\t", usecols=needed.union(info_fields),
                             dtype={rsid: str}, chunksize=chunksize):
        qc["input"] += len(chunk)
        ids = chunk[rsid].str.extract(r"^rs([1-9][0-9]{0,17})$", expand=False)
        qc["non_rsid"] += int(ids.isna().sum())

        p = pd.to_numeric(chunk["p_value"], errors="coerce").to_numpy(dtype=float)
        valid_raw_p = p[(p >= 0) & (p <= 1)]
        if len(valid_raw_p):
            report["min_raw_p"] = min(report.get("min_raw_p", 1.0), float(valid_raw_p.min()))
        beta = pd.to_numeric(chunk["beta"], errors="coerce").to_numpy(dtype=float)
        se = pd.to_numeric(chunk["standard_error"], errors="coerce").to_numpy(dtype=float)
        recover = (p == 0) & np.isfinite(beta) & np.isfinite(se) & (se > 0) & (beta != 0)
        with np.errstate(over="ignore"):
            log_p = np.log(2) + log_ndtr(-np.abs(beta[recover] / se[recover]))
        floor = (p > 0) & (p < p_floor)
        p[recover] = np.where(log_p < np.log(p_floor), p_floor, np.exp(log_p))
        qc["zero_p_recomputed"] += int(recover.sum())
        qc["p_floored"] += int(floor.sum() + (log_p < np.log(p_floor)).sum())
        p[floor] = p_floor
        invalid_p = ~np.isfinite(p) | (p <= 0) | (p > 1)
        qc["invalid_p"] += int(invalid_p.sum())

        n_values = chunk[n_columns].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        for name, values in zip(n_columns, n_values.T):
            positive = values[np.isfinite(values) & (values > 0)]
            if len(positive):
                observed = sample["field_ranges"][name]
                observed["min"] = min(observed.get("min", np.inf), float(positive.min()))
                observed["max"] = max(observed.get("max", 0), float(positive.max()))
        n = n_values.sum(axis=1)
        valid_n = (np.isfinite(n_values) & (n_values > 0)).all(axis=1) & (n <= cohort_size)
        if len(n_columns) == 2:
            valid_n &= (n_values == np.rint(n_values)).all(axis=1)
        qc["invalid_n"] += int((~valid_n).sum())

        bad_info = np.zeros(len(chunk), dtype=bool)
        if info_fields:
            info = pd.to_numeric(chunk["INFO"], errors="coerce").to_numpy(dtype=float)
            bad_info = ~np.isfinite(info) | (info < .8) | (info > 1)
        qc["info_below_0_8_or_missing"] += int(bad_info.sum())

        # Retain IDs of invalid rows until duplicate detection across chunk boundaries.
        keep = ids.notna().to_numpy()
        frames.append(pd.DataFrame({"SNP": ids[keep].to_numpy(dtype=np.int64), "P": p[keep], "N": n[keep],
                                    "valid": (valid_n & ~invalid_p & ~bad_info)[keep]}))

    records = pd.concat(frames, ignore_index=True)
    duplicate = records["SNP"].duplicated(keep=False)
    qc["duplicates"] = int(duplicate.sum())
    output = records.loc[~duplicate & records["valid"], ["SNP", "P", "N"]].copy()
    qc["output"] = len(output)
    qc["loss_fraction"] = 1 - len(output) / qc["input"] if qc["input"] else 1.0
    if not output.empty:
        sample.update(min=float(output["N"].min()), max=float(output["N"].max()))
        report["min_prepared_p"] = float(output["P"].min())
    if qc["loss_fraction"] > .2:
        raise ValueError(f"{key}: SNP loss exceeds 20%; inspect the harmonization QC")
    if qc["invalid_n"]:
        raise ValueError(f"{key}: ambiguous sample sizes; inspect the harmonization QC")
    return output


def _bim_rsids(path):
    with open(path) as handle:
        for line in handle:
            snp = line.split()[1]
            if snp.startswith("rs") and snp[2:].isdigit():
                yield int(snp[2:])


def _contains(sorted_ids, ids):
    locations = sorted_ids.searchsorted(ids)
    locations = np.minimum(locations, len(sorted_ids) - 1)
    return sorted_ids[locations] == ids


def ld_coverage(table, bim, synonyms):
    """Count direct and potential synonym matches to the verified EUR panel."""
    panel = np.fromiter(_bim_rsids(bim), dtype=np.int64)
    if not len(panel):
        raise ValueError("No rsIDs found in the LD panel")
    panel.sort()
    with open(table) as handle:
        if handle.readline().strip().split() != ["SNP", "P", "N"]:
            raise ValueError("Unexpected harmonized MAGMA header")
        query = np.fromiter((int(line.split(maxsplit=1)[0][2:]) for line in handle), dtype=np.int64)

    direct = _contains(panel, query)
    unmatched = np.sort(query[~direct])
    aliases = 0
    if not len(unmatched):
        return {"prepared": len(query), "direct": len(query), "synonym_candidates": 0, "unmatched": 0}
    with open(synonyms) as handle:
        if handle.readline().strip() != "# PREFIX = rs":
            raise ValueError("Unexpected LD synonym prefix")
        for line in handle:
            if line.startswith("#"):
                continue
            ids = np.fromstring(line, dtype=np.int64, sep=" ")
            candidates = _contains(unmatched, ids)
            if candidates.any() and _contains(panel, ids).any():
                aliases += int(candidates.sum())
    return {"prepared": len(query), "direct": int(direct.sum()), "synonym_candidates": aliases,
            "unmatched": len(unmatched) - aliases}
