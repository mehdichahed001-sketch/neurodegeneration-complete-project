"""Reconcile source statistics and write auditable, independently LD-matched inputs."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from full_file_qc import BIM_MD5, FILES, base_codes, chrom_code, read_panel, read_release, verify
from seismic_ts2.common_coverage import exact_matches
from seismic_ts2.pd_coverage import bounds

ROOT = Path("data/raw/gwas-extension")
HARMONIZED = {
    "lbd": "33589841-GCST90001390-EFO_0006792.h.tsv.gz",
    "hd": "GCST90565350.h.tsv.gz",
}
ORIGINAL = {
    "lbd": ("GCST90001390_buildGRCh38.tsv.gz", "e36c385c380de655fc23f86228a3490f", 237286354),
    "hd": ("GCST90565350.tsv", "895b0d13f03654964f1728345df6e039", 843260486),
}
FTD = ("SUM-STATS-Discovery-full.txt", "e260aff7d3795b36cbce3e647fe36518", 345185729)
COLS = ["chromosome", "base_pair_location", "effect_allele", "other_allele",
        "p_value", "standard_error", "beta", "effect_allele_frequency"]


def eligible(chrom, pos, snv, frequency):
    return (chrom >= 1) & (chrom <= 22) & (pos > 0) & snv & (frequency > .01) & (frequency < .99)


def source_ledger(path):
    frames = []
    for c in pd.read_csv(path, sep="\t", usecols=COLS, chunksize=400_000, low_memory=False):
        chrom = chrom_code(c.chromosome.astype("string"))
        pos = pd.to_numeric(c.base_pair_location, errors="coerce").fillna(0).astype("u4")
        a, b = c.effect_allele.str.upper(), c.other_allele.str.upper()
        reverse = a.gt(b)
        low, high = a.where(~reverse, b), b.where(~reverse, a)
        freq = pd.to_numeric(c.effect_allele_frequency, errors="coerce").to_numpy()
        af = np.where(reverse, 1 - freq, freq)
        stats = c[["p_value", "standard_error", "beta"]].apply(pd.to_numeric, errors="coerce")
        snv = (low.str.fullmatch("[ACGT]", na=False) & high.str.fullmatch("[ACGT]", na=False)
               & low.ne(high)).to_numpy()
        key = pd.DataFrame({"chr": chrom, "pos": pos, "low": low, "high": high})
        locus = pd.util.hash_pandas_object(key, index=False).to_numpy()
        # Add unsigned association statistics to disambiguate repeated coordinate/allele records.
        key["p"] = stats.p_value
        key["se"] = stats.standard_error
        rows = pd.util.hash_pandas_object(key, index=False).to_numpy()
        frames.append(pd.DataFrame({"row": rows, "locus": locus, "chr": chrom,
                                    "snv": snv, "af": af, "beta": stats.beta.where(~reverse, -stats.beta),
                                    "eligible": eligible(chrom, pos, snv, freq),
                                    "frequency_unclassified": ((chrom >= 1) & (chrom <= 22) & snv
                                                               & ~((freq >= 0) & (freq <= 1))) }))
    return pd.concat(frames, ignore_index=True)


def case_control_ftd(panel):
    path = ROOT / FTD[0]
    verify(path, FTD[1], FTD[2])
    d = pd.read_csv(path, sep=r"\s+", dtype={"SNP": "string"})
    if list(d) != ["CHR", "BP", "SNP", "PVALUE", "A1", "OR", "SE", "T"]:
        raise ValueError("Unexpected FTD header")
    a = d.SNP.str.slice(-3, -2)
    b = d.SNP.str.slice(-1)
    chrom = d.CHR.to_numpy(dtype="u8")
    pos = d.BP.to_numpy(dtype="u8")
    code_a, code_b = base_codes(a), base_codes(b)
    same_key = d.CHR.astype(str) + ":" + d.BP.astype(str) + ":" + a + ":" + b
    if not d.SNP.eq(same_key).all() or not (d.A1.eq(a) | d.A1.eq(b)).all() or not d["T"].eq("ADD").all():
        raise ValueError("FTD keys, effect allele, or additive model label failed validation")
    positive_stats = (np.isfinite(d.OR) & d.OR.gt(0) & np.isfinite(d.SE) & d.SE.gt(0)).to_numpy()
    valid_p = np.isfinite(d.PVALUE) & d.PVALUE.gt(0) & d.PVALUE.le(1)
    keep = (chrom > 0) & (chrom <= 22) & (pos > 0) & (pos < 2**32)
    keep &= (code_a > 0) & (code_b > 0) & (code_a != code_b)
    if int(keep.sum()) != len(d):
        raise ValueError("FTD public denominator differs from approved autosomal SNV scope")
    pair = 5 * np.minimum(code_a, code_b) + np.maximum(code_a, code_b)
    keys = chrom * 2**37 + pos * 32 + pair
    ref_keys = panel["chr"].astype("u8") * 2**37 + panel["pos"].astype("u8") * 32 + panel["pair"]
    rs = pd.Series(panel["rsid"])
    ref_ok = rs.ne(0) & ~rs.duplicated(keep=False) & (panel["pair"] > 0)
    selected = np.flatnonzero(ref_ok.to_numpy())
    order = selected[np.argsort(ref_keys[selected])]
    left, right = bounds(ref_keys[order], keys)
    unique = ~pd.Series(keys).duplicated(keep=False).to_numpy()
    matched = (left + 1 == right) & unique & positive_stats & valid_p.to_numpy()
    ref_rows = order[left[matched]]
    if pd.Series(panel["rsid"][ref_rows]).duplicated().any():
        raise ValueError("FTD matched rsIDs are not one-to-one")
    return panel["rsid"][ref_rows], d.PVALUE.to_numpy()[matched], {
        "rows": len(d), "eligible_common": int(keep.sum()),
        "no_per_snp_maf_or_n": True, "maf_provenance": "approved upstream study MAF >1%",
        "ambiguous_source_key_rows": int((~unique).sum()),
        "unusable_p_or_effect_statistics": int((~valid_p.to_numpy() | ~positive_stats).sum()),
        "unique_reference_key_after_id_validation": int((left + 1 == right).sum()),
        "input_md5": {path.name: FTD[1]}, "nominal_n": 14989,
    }


def ebi_study(key, panel):
    expected_h, hbytes, field, n = FILES[key]
    original_name, md5, raw_bytes = ORIGINAL[key]
    raw_path, h_path = ROOT / original_name, ROOT / HARMONIZED[key]
    verify(raw_path, md5, raw_bytes)
    verify(h_path, expected_h, hbytes)
    raw, h = source_ledger(raw_path), source_ledger(h_path)
    source_eligible, harmonized_eligible = int(raw.eligible.sum()), int(h.eligible.sum())
    source_duplicate = raw.row.duplicated(keep=False)
    harmonized_duplicate = h.row.duplicated(keep=False)
    order = np.argsort(raw.row.to_numpy())
    left, right = bounds(raw.row.to_numpy()[order], h.row.to_numpy())
    paired = (left + 1 == right) & ~harmonized_duplicate.to_numpy()
    dest = np.flatnonzero(paired)
    counterparts = order[left[dest]]
    stats_agree = np.isclose(raw.af.to_numpy()[counterparts], h.af.to_numpy()[dest], atol=1e-8, rtol=1e-7)
    stats_agree &= np.isclose(raw.beta.to_numpy()[counterparts], h.beta.to_numpy()[dest], atol=1e-8, rtol=1e-7,
                              equal_nan=True)
    same_eligibility = raw.eligible.to_numpy()[counterparts] == h.eligible.to_numpy()[dest]
    bad = dest[~(stats_agree & same_eligibility)]
    paired[bad] = False
    resolved = paired & h.eligible.to_numpy()
    reconciled_eligible = int(resolved.sum())
    if source_duplicate.any():
        duplicated_rows = int(source_duplicate.sum())
    else:
        duplicated_rows = 0
    if raw.frequency_unclassified.any():
        raise ValueError("Missing study allele frequency in original autosomal biallelic SNVs")
    data, _ = read_release(h_path, key, field)
    if not len(data) == len(h):
        raise ValueError("Harmonized row order/length disagrees across readers")
    aligned, _ = exact_matches(data, panel, data.rsid.duplicated(keep=False).to_numpy())
    candidate = aligned >= 0
    same_pair = np.zeros(len(h), dtype=bool)
    same_pair[candidate] = panel["pair"][aligned[candidate]] == data.panel_pair.to_numpy()[candidate]
    p = data.p.to_numpy()
    technical = (data.chrom.eq(data.source_chrom).to_numpy() & data.pos.ne(0).to_numpy()
                 & ~h.locus.duplicated(keep=False).to_numpy() & np.isfinite(p) & (p > 0) & (p <= 1))
    matched = resolved & candidate & same_pair & technical
    return panel["rsid"][aligned[matched]], p[matched], {
        "rows": len(raw), "harmonized_rows": len(h), "eligible_common": source_eligible,
        "harmonized_eligible_by_its_fields": harmonized_eligible,
        "harmonized_rows_without_unique_source_key": int((left + 1 != right).sum()),
        "original_nonunique_rows": duplicated_rows,
        "harmonized_nonunique_rows": int(harmonized_duplicate.sum()),
        "unique_source_harmonized_row_pairs": len(dest),
        "paired_rows_with_allele_oriented_beta_or_frequency_or_eligibility_change": len(bad),
        "reconciled_eligible": reconciled_eligible,
        "original_to_harmonized_technical_loss": source_eligible - reconciled_eligible,
        "harmonized_to_panel_technical_loss": reconciled_eligible - int(matched.sum()),
        "original_to_harmonized_loss_fraction": 1 - reconciled_eligible / source_eligible,
        "harmonized_to_panel_loss_fraction": 1 - int(matched.sum()) / reconciled_eligible,
        "harmonization_codes": {int(k): int(v) for k, v in data.hm_code.value_counts().items()},
        "input_md5": {raw_path.name: md5, h_path.name: expected_h}, "nominal_n": n,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key", choices=["lbd", "ftd", "hd"])
    parser.add_argument("pval", type=Path)
    parser.add_argument("qc", type=Path)
    args = parser.parse_args()
    panel_path = Path("ref/g1000_eur.bim")
    verify(panel_path, BIM_MD5)
    panel = read_panel(panel_path)
    ids, p, report = case_control_ftd(panel) if args.key == "ftd" else ebi_study(args.key, panel)
    if len(ids) != len(np.unique(ids)) or not len(ids) or not np.isfinite(p).all() or (p <= 0).any() or (p > 1).any():
        raise ValueError("Malformed MAGMA input after admission")
    n = report["nominal_n"]
    denominator = report["eligible_common"]
    total_loss = 1 - len(ids) / denominator
    passed = max(total_loss, report.get("original_to_harmonized_loss_fraction", 0),
                 report.get("harmonized_to_panel_loss_fraction", 0)) <= .20
    args.pval.parent.mkdir(parents=True, exist_ok=True)
    args.qc.parent.mkdir(parents=True, exist_ok=True)
    digest = None
    if passed:
        pending = args.pval.with_suffix(".tmp")
        pd.DataFrame({"SNP": "rs" + pd.Series(ids).astype(str), "P": np.maximum(1e-300, p), "N": n}).to_csv(
            pending, sep="\t", index=False, float_format="%.17g")
        pending.replace(args.pval)
        with args.pval.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
    report.update(trait=args.key, status="input_qc_passed" if passed else "blocked",
                  sha256=digest, total_loss_fraction=total_loss, p_floor_count=int((p < 1e-300).sum()),
                  snps={"eligible_common": denominator, "primary_input": len(ids)},
                  ancestry="European", reference_bim_md5=BIM_MD5)
    args.qc.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    if not passed:
        raise SystemExit("Admission stopped by the frozen 20% technical SNP loss limit")


if __name__ == "__main__":
    main()
