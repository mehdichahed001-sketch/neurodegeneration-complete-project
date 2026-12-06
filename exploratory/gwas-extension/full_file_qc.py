"""Audit checksum-verified EBI files against the frozen EUR BIM; no GWAS models."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from seismic_ts2.common_coverage import CHROM, exact_matches, gene_windows

FILES = {
    "lbd": ("e04988c46ee51f7a32c7e50e9978f782", 391918252, "hm_rsid", 6618),
    "hd": ("8a7aa92cda2b185df9c8e43cdec7cc0d", 406505151, "rsid", 11185),
}
BIM_MD5 = "48fbc06e2ec736fbcc58989cb1727322"
GENE_LOC_MD5 = "1d4965f002978f969511dd3a5145ab9e"


def verify(path, expected, size=None):
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "md5").hexdigest()
    if digest != expected or (size is not None and path.stat().st_size != size):
        raise ValueError(f"Input checksum or byte length mismatch: {path}")
    return digest


def base_codes(series):
    return series.str.upper().map({"A": 1, "C": 2, "G": 3, "T": 4}).fillna(0).to_numpy(dtype="u1")


def allele_pair(a, b):
    return 5 * np.minimum(a, b) + np.maximum(a, b)


def chrom_code(series):
    return series.str.upper().str.removeprefix("CHR").map(CHROM).fillna(0).to_numpy(dtype="u1")


def read_release(path, key, rsid):
    original = ["chromosome", "base_pair_location", "effect_allele", "other_allele",
                "effect_allele_frequency", "p_value", "hm_code", rsid]
    with gzip.open(path, "rt") as handle:
        header = handle.readline().rstrip().split("\t")
    if len(set(header)) != len(header):
        raise ValueError("Duplicate headers in EBI payload")
    if any(field.lower() in {"n", "sample_size", "n_cases", "n_controls", "info"} for field in header):
        raise ValueError("Found per-variant N or INFO; review release-specific eligibility")
    lookup = ["hm_chrom", "hm_effect_allele", "hm_other_allele"] if key == "lbd" else [
        "chromosome", "effect_allele", "other_allele"]
    parts = []
    for chunk in pd.read_csv(path, usecols=sorted(set(original + lookup)), sep="\t",
                             chunksize=300_000, dtype="string"):
        a, b = [base_codes(chunk[c]) for c in original[2:4]]
        hm_a, hm_b = [base_codes(chunk[c]) for c in lookup[1:]]
        pos = pd.to_numeric(chunk[original[1]], errors="coerce")
        pos = pos.where(pos.gt(0) & pos.lt(2**32) & pos.mod(1).eq(0), 0).fillna(0)
        p = pd.to_numeric(chunk["p_value"], errors="coerce")
        freq = pd.to_numeric(chunk["effect_allele_frequency"], errors="coerce")
        ids = chunk[rsid].str.extract(r"^rs([1-9][0-9]{0,17})$", expand=False)
        parts.append(pd.DataFrame({
            "source_chrom": chrom_code(chunk["chromosome"]),
            "chrom": chrom_code(chunk[lookup[0]]),
            "pos": pos.to_numpy(dtype="u4"),
            "snv": (a > 0) & (b > 0) & (a != b),
            "source_pair": allele_pair(a, b),
            "panel_pair": allele_pair(hm_a, hm_b),
            "complement_pair": allele_pair(5 - hm_a, 5 - hm_b),
            "rsid": ids.fillna("0").to_numpy(dtype="i8"),
            "p": p.to_numpy(dtype="f8", na_value=np.nan),
            "freq": freq.to_numpy(dtype="f8", na_value=np.nan),
            "hm_code": pd.to_numeric(chunk.hm_code, errors="coerce").fillna(-1).to_numpy(dtype="i2"),
        }))
    return pd.concat(parts, ignore_index=True), header


def read_panel(path):
    def records():
        bases = {"A": 1, "C": 2, "G": 3, "T": 4}
        with path.open() as handle:
            for row in handle:
                chrom, rsid, _, pos, first, second = row.split()
                a, b = sorted((bases.get(first.upper(), 0), bases.get(second.upper(), 0)))
                id_value = rsid[2:] if rsid.startswith("rs") else ""
                yield (int(id_value) if id_value.isascii() and id_value.isdigit() else 0,
                       CHROM.get(chrom.upper(), 0), int(pos), 5 * a + b if a and a != b else 0)
    return np.fromiter(records(), dtype=[("rsid", "i8"), ("chr", "u1"), ("pos", "u4"), ("pair", "u1")])


def counts(group, eligible, matched):
    frame = pd.DataFrame({"group": group, "eligible": eligible, "exact": matched})
    return frame.groupby("group", observed=True)[["eligible", "exact"]].sum().reset_index().to_dict("records")


def audit(data, panel, gene_loc):
    autosomal = data.source_chrom.between(1, 22).to_numpy()
    snv = data.snv.to_numpy()
    position = data.pos.ne(0).to_numpy()
    freq = data.freq.to_numpy()
    p = data.p.to_numpy()
    candidate = autosomal & snv & position
    valid_freq = np.isfinite(freq) & (freq >= 0) & (freq <= 1)
    eligible = candidate & valid_freq & (freq > 0.01) & (freq < 0.99)
    valid_p = np.isfinite(p) & (p > 0) & (p <= 1)
    repeats = data.duplicated(["source_chrom", "pos", "source_pair"], keep=False).to_numpy()
    id_repeats = data.rsid.duplicated(keep=False).to_numpy()
    aligned, reason_masks = exact_matches(data, panel, id_repeats)
    found = aligned >= 0
    panel_pair = np.zeros(len(data), dtype="u1")
    panel_pair[found] = panel["pair"][aligned[found]]
    harmonized_chromosome_agrees = data.chrom.eq(data.source_chrom).to_numpy()
    exact_pair = found & harmonized_chromosome_agrees & (panel_pair != 0) & (panel_pair == data.panel_pair)
    compatible = eligible & valid_p & ~repeats & exact_pair
    failures = [
        ("invalid_p", ~valid_p),
        ("duplicate_source_variant", repeats),
        *reason_masks,
        ("source_harmonized_chromosome_disagreement", ~harmonized_chromosome_agrees),
        ("complementary_alleles_only", found & ~exact_pair & (panel_pair != 0)
         & (panel_pair == data.complement_pair)),
        ("other_allele_mismatch_or_non_snv_panel_record", ~exact_pair),
    ]
    remaining = eligible & ~compatible
    reason_counts = {}
    for label, mask in failures:
        reason_counts[label] = int((remaining & mask).sum())
        remaining &= ~mask
    denominator, matched = int(eligible.sum()), int(compatible.sum())
    if remaining.any() or sum(reason_counts.values()) != denominator - matched or not denominator:
        raise ValueError("Eligible denominator or exclusive losses could not be reconciled")
    maf = np.minimum(freq, 1 - freq)
    support = gene_windows(gene_loc, panel, aligned, candidate & valid_p & ~repeats & exact_pair,
                           compatible, (35000, 10000))
    p_values = p[candidate & valid_p]
    return {
        "rows": len(data), "autosomal_rows": int(autosomal.sum()),
        "autosomal_biallelic_snv_rows": int((autosomal & snv).sum()),
        "autosomal_biallelic_snv_rows_without_usable_position": int((autosomal & snv & ~position).sum()),
        "unclassified_maf_autosomal_snv": int((candidate & ~valid_freq).sum()),
        "maf_at_or_below_1pct": int((candidate & valid_freq & ~eligible).sum()),
        "invalid_or_zero_p_autosomal_snv": int((candidate & ~valid_p).sum()),
        "zero_p_autosomal_snv": int((candidate & (p == 0)).sum()),
        "min_positive_p_autosomal_snv": float(p_values.min()) if p_values.size else None,
        "eligible_p_to_floor": int((eligible & valid_p & (p < 1e-300)).sum()),
        "harmonization_code_counts": {int(k): int(v) for k, v in data.hm_code.value_counts().items()},
        "eligible_before_technical_checks": denominator, "exact_ld_matches": matched,
        "technical_loss_fraction_of_harmonized_eligible": (denominator - matched) / denominator,
        "exceeds_twenty_percent_harmonized_eligible_loss": (denominator - matched) / denominator > .20,
        "mutually_exclusive_technical_losses": reason_counts,
        "by_chromosome": counts(data.source_chrom, eligible, compatible),
        "by_study_maf_bin": counts(pd.cut(maf, [0, .01, .02, .05, .1, .2, .5],
                                         include_lowest=True).astype(str), eligible, compatible),
        "gene_windows_with_exact_common_snp": int(support.common_exact_snps.gt(0).sum()),
        "autosomal_gene_windows_with_exact_common_snp": int((support.chromosome.astype(str).isin(
            [str(i) for i in range(1, 23)]) & support.common_exact_snps.gt(0)).sum()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key", choices=FILES)
    parser.add_argument("source", type=Path)
    parser.add_argument("bim", type=Path)
    parser.add_argument("gene_loc", type=Path)
    args = parser.parse_args()
    md5, size, field, n = FILES[args.key]
    digest = verify(args.source, md5, size)
    verify(args.bim, BIM_MD5)
    verify(args.gene_loc, GENE_LOC_MD5)
    data, header = read_release(args.source, args.key, field)
    result = audit(data, read_panel(args.bim), args.gene_loc)
    result.update(verified_md5=digest, verified_bytes=size, header=header,
                  nominal_n=n, per_snp_n_field=None, per_snp_info_field=None,
                  scope="full harmonized payload; original-to-harmonized and analysis gates separate")
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
