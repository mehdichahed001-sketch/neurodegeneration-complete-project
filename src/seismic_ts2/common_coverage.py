"""Independent MAF eligibility and exact EUR reference coverage diagnostics."""

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import log_ndtr

from .gwas import GWAS_COLUMNS
from .pd_coverage import RSID

CHROM = {str(i): i for i in range(1, 26)}
CHROM.update(X=23, Y=24, M=25, MT=25)
P_LABELS = ["p<5e-8", "5e-8<=p<1e-5", "1e-5<=p<0.05", "p>=0.05", "invalid"]
AD = "AD_bellenguez2022"


def read_release(path, key, cohort_size, maf=0.01):
    id_field, n_fields = GWAS_COLUMNS[key]
    coordinate = ["chromosome", "base_pair_location", "effect_allele", "other_allele",
                  "effect_allele_frequency"]
    if key == AD:
        coordinate = ["hm_chrom", "hm_pos", "hm_effect_allele", "hm_other_allele",
                      "hm_effect_allele_frequency"]
    cols = [id_field, *coordinate, "p_value", "beta", "standard_error", *n_fields]
    with gzip.open(path, "rt") as handle:
        header = handle.readline().rstrip().split("\t")
    if len(header) != len(set(header)):
        raise ValueError("Duplicate GWAS header names")
    info_fields = [field for field in header if "info" in field.lower() or "imputation" in field.lower()]
    if info_fields not in ([], ["INFO"]):
        raise ValueError(f"Ambiguous INFO fields {info_fields}")
    chunks, allele_pairs = [], {}
    n_ranges = {field: [float("inf"), 0] for field in n_fields}
    n_joint_max = 0
    n_max_components = set()
    min_reported_p = None
    for raw in pd.read_csv(path, sep="\t", usecols=cols + info_fields, chunksize=250_000,
                           dtype={field: "string" for field in [id_field, *coordinate]}):
        chrom, pos, a, b, freq = (raw[column] for column in coordinate)
        ch = chrom.str.upper().str.removeprefix("CHR").map(CHROM).fillna(0).astype("uint8")
        pos = pd.to_numeric(pos, errors="coerce").fillna(0)
        a, b = a.str.upper().fillna(""), b.str.upper().fillna("")
        locus_ok = (ch.gt(0) & pos.gt(0) & pos.lt(2**32) & pos.mod(1).eq(0)
                    & a.str.fullmatch("[ACGT]+") & b.str.fullmatch("[ACGT]+") & a.ne(b))
        pair = a.where(a <= b, b) + "/" + b.where(a <= b, a)
        codes, levels = pd.factorize(pair)
        ids = np.array([allele_pairs.setdefault(x, len(allele_pairs)) for x in levels], dtype=np.uint32)
        ef = pd.to_numeric(freq, errors="coerce").to_numpy(dtype=float, na_value=np.nan)
        freq_ok = np.isfinite(ef) & (ef >= 0) & (ef <= 1)
        common = freq_ok & (ef > maf) & (ef < 1 - maf)
        id_num = raw[id_field].str.extract(r"^rs([1-9][0-9]{0,17})$", expand=False).fillna("0").astype("int64")

        p = pd.to_numeric(raw["p_value"], errors="coerce").to_numpy(dtype=float, copy=True)
        finite_p = p[np.isfinite(p) & (p >= 0) & (p <= 1)]
        if len(finite_p):
            chunk_min = float(finite_p.min())
            min_reported_p = chunk_min if min_reported_p is None else min(min_reported_p, chunk_min)
        beta = pd.to_numeric(raw["beta"], errors="coerce").to_numpy(dtype=float)
        se = pd.to_numeric(raw["standard_error"], errors="coerce").to_numpy(dtype=float)
        recover = (p == 0) & np.isfinite(beta) & (beta != 0) & np.isfinite(se) & (se > 0)
        p_ok = (np.isfinite(p) & (p > 0) & (p <= 1)) | recover
        p_bin = np.searchsorted([5e-8, 1e-5, 0.05], p, side="right").astype("uint8")
        with np.errstate(over="ignore"):
            recovered = np.log(2) + log_ndtr(-np.abs(beta[recover] / se[recover]))
        p_bin[recover] = np.searchsorted(np.log([5e-8, 1e-5, 0.05]), recovered, side="right")
        p_bin[~p_ok] = 4
        zero_p = p == 0
        p[recover] = np.exp(recovered)
        n = raw[n_fields].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        valid_components = np.isfinite(n) & (n > 0)
        for j, field in enumerate(n_fields):
            present = n[valid_components[:, j], j]
            if len(present):
                n_ranges[field] = [min(n_ranges[field][0], float(present.min())),
                                   max(n_ranges[field][1], float(present.max()))]
        total = n.sum(axis=1)
        n_ok = valid_components.all(axis=1) & (total <= cohort_size)
        if len(n_fields) > 1:
            n_ok &= (n == np.rint(n)).all(axis=1)
        if n_ok.any():
            chunk_max = float(total[n_ok].max())
            if chunk_max > n_joint_max:
                n_max_components.clear()
                n_joint_max = chunk_max
            if chunk_max == n_joint_max:
                n_max_components.update(map(tuple, n[n_ok & (total == n_joint_max)].tolist()))
        info_ok = np.ones(len(raw), dtype=bool)
        if info_fields:
            info = pd.to_numeric(raw["INFO"], errors="coerce").to_numpy(dtype=float)
            info_ok = np.isfinite(info) & (info >= .8) & (info <= 1)

        chunks.append(pd.DataFrame({
            "chrom": ch.to_numpy(), "pos": pos.where(locus_ok, 0).astype("uint32").to_numpy(),
            "alleles": ids[codes], "rsid": id_num.to_numpy(), "freq_missing": freq.isna().to_numpy(),
            "freq_ok": freq_ok, "common": common, "p_bin": p_bin, "p_ok": p_ok,
            "n_ok": n_ok, "info_ok": info_ok, "zero_p": zero_p,
            "magma_p": p, "magma_n": total,
        }))
    data = pd.concat(chunks, ignore_index=True)
    locus_ok = data["pos"].ne(0).to_numpy()
    variant_repeat = data.duplicated(["chrom", "pos", "alleles"], keep=False).to_numpy() & locus_ok
    has_id = data["rsid"].ne(0).to_numpy()
    id_repeat = data["rsid"].duplicated(keep=False).to_numpy() & has_id
    first = data["freq_missing"].to_numpy()
    freq_ok = data["freq_ok"].to_numpy()
    common = data["common"].to_numpy()
    p_ok, n_ok, info_ok = (data[x].to_numpy() for x in ("p_ok", "n_ok", "info_ok"))
    failures = [
        ("unusable_variant_position_or_alleles", ~locus_ok),
        ("duplicate_variant_rows", variant_repeat),
        ("missing_frequency", first),
        ("invalid_frequency", ~freq_ok & ~first),
        ("maf_at_or_below_cutoff", freq_ok & ~common),
        ("invalid_p", ~p_ok),
        ("invalid_n", ~n_ok),
        ("low_or_invalid_info", ~info_ok),
    ]
    keep = np.ones(len(data), dtype=bool)
    flow = {}
    for label, failed in failures:
        flow[label] = int((keep & failed).sum())
        keep &= ~failed
    baseline = locus_ok & ~variant_repeat & p_ok & n_ok & info_ok
    report = {
        "input_rows": len(data), "header": header, "rsid_field": id_field,
        "frequency_field": coordinate[-1], "info_fields": info_fields,
        "min_reported_p": min_reported_p,
        "raw_qc_counts_overlap": {
            label: int(mask.sum()) for label, mask in
            [*failures, ("missing_rsid", ~has_id), ("duplicate_rsid_rows", id_repeat), ("zero_p_rows", data["zero_p"])]
        },
        "excluded_sequentially": flow,
        "sample_size": {"fields": n_fields,
                        "field_ranges": {k: v if np.isfinite(v[0]) else None for k, v in n_ranges.items()},
                        "max_per_variant_sum": n_joint_max, "components_at_max": sorted(n_max_components)},
    }
    return data, keep, baseline, id_repeat, report


def read_panel(path):
    def rows():
        with Path(path).open() as handle:
            for line in handle:
                chrom, name, _, pos, _, _ = line.split()
                rsid = RSID.fullmatch(name)
                yield (int(rsid[1]) if rsid else 0, CHROM.get(chrom.upper(), 0), int(pos))

    return np.fromiter(rows(), dtype=[("rsid", "i8"), ("chr", "u1"), ("pos", "u4")])


def exact_matches(data, panel, id_repeat):
    order = np.flatnonzero(panel["rsid"] > 0)
    order = order[np.argsort(panel["rsid"][order])]
    ids = panel["rsid"][order]
    query = data["rsid"].to_numpy()
    first = ids.searchsorted(query)
    overlap = first < len(ids)
    overlap[overlap] = ids[first[overlap]] == query[overlap]
    # A match starts at the first copy, so an equal neighbor means a repeated rsID.
    panel_repeat = np.empty(len(ids), dtype=bool)
    np.equal(ids[:-1], ids[1:], out=panel_repeat[:-1])
    panel_repeat[-1:] = False
    repeat = overlap.copy()
    repeat[overlap] = panel_repeat[first[overlap]]
    unique = overlap & ~repeat & ~id_repeat
    aligned = np.full(len(data), -1, dtype=np.int32)
    candidate = order[first[unique]]
    aligned[unique] = candidate
    same = np.zeros(len(data), dtype=bool)
    same[unique] = panel["chr"][candidate] == data["chrom"].to_numpy()[unique]
    aligned[~same] = -1
    reasons = [
        ("missing_rsid", data["rsid"].eq(0).to_numpy()),
        ("repeated_release_rsid", id_repeat),
        ("no_exact_reference_rsid", ~overlap),
        ("repeated_reference_rsid", repeat),
        ("chromosome_disagreement", unique & ~same),
    ]
    return aligned, reasons


def distribution(values, keep, matched):
    frame = pd.DataFrame({"value": values, "release_rows": np.ones(len(keep), dtype=np.uint8),
                          "eligible_common": keep, "exact_matches": keep & matched})
    grouped = frame.groupby("value", sort=True).sum()
    grouped["unmatched_common"] = grouped["eligible_common"] - grouped["exact_matches"]
    return grouped.reset_index()


def gene_windows(path, panel, aligned, baseline, selected, window):
    genes = pd.read_csv(path, sep="\t", header=None, names=["entrez", "chromosome", "start", "end", "strand", "symbol"])
    chroms = genes["chromosome"].astype(str).str.upper().map(CHROM).fillna(0)
    upstream, downstream = window
    if not genes["strand"].isin(["+", "-"]).all() or (genes["start"] > genes["end"]).any():
        raise ValueError("Invalid NCBI37.3 gene interval or strand")
    plus = genes["strand"].eq("+")
    left = np.maximum(1, genes["start"] - np.where(plus, upstream, downstream))
    right = genes["end"] + np.where(plus, downstream, upstream)
    covered = aligned >= 0
    for name, indexes in (("eur_bim_snps", np.arange(len(panel))),
                          ("all_frequency_exact_snps", aligned[baseline & covered]),
                          ("common_exact_snps", aligned[selected & covered])):
        totals = np.zeros(len(genes), dtype=np.int64)
        for chrom in sorted(set(chroms) - {0}):
            keep = chroms.eq(chrom)
            positions = np.sort(panel["pos"][indexes[panel["chr"][indexes] == chrom]])
            totals[keep] = positions.searchsorted(right[keep], side="right") - positions.searchsorted(left[keep])
        genes[name] = totals
    return genes


def published_leads(path, data, keep, matched):
    score = pd.read_csv(path, sep="\t", comment="#")
    ids = score["rsID"].str.extract(r"^rs([1-9][0-9]{0,17})$", expand=False)
    if len(ids) != 90 or ids.isna().any() or ids.duplicated().any():
        raise ValueError("Expected 90 distinct published PGS000902 rsIDs")
    ids = ids.astype("int64")
    rows = data["rsid"].isin(ids).to_numpy()
    statuses = pd.DataFrame({
        "rsid": data.loc[rows, "rsid"], "rows_in_release": 1,
        "common_eligible": keep[rows], "common_exact": (keep & matched)[rows],
        "public_p_lt_5e_8": data.loc[rows, "p_bin"].eq(0),
    }).groupby("rsid").sum().reindex(ids, fill_value=0).rename_axis("rsid").reset_index()
    return statuses


def audit(path, key, cohort_size, bim, gene_loc, window, maf, max_loss, leads=None,
          candidate_path=None, p_floor=1e-300):
    data, keep, baseline, repeats, report = read_release(path, key, cohort_size, maf)
    panel = read_panel(bim)
    mapped, reasons = exact_matches(data, panel, repeats)
    matched = mapped >= 0
    unmatched = keep & ~matched
    pending = unmatched.copy()
    losses = {}
    for label, mask in reasons:
        losses[label] = int((pending & mask).sum())
        pending &= ~mask
    if pending.any() or not keep.any():
        raise ValueError("Common eligibility or unmatched counts could not be resolved")
    proportion = float(unmatched.sum() / keep.sum())
    report.update(eligible_common=int(keep.sum()), exact_matches=int((keep & matched).sum()),
                  unmatched_common=int(unmatched.sum()), unmatched_fraction=proportion, unmatched_reasons=losses,
                  all_frequency_eligible=int(baseline.sum()), all_frequency_exact=int((baseline & matched).sum()),
                  status="blocked" if proportion > max_loss else "coverage_below_threshold",
                  maf_strictly_greater_than=maf, max_unmatched_fraction=max_loss, panel_rows=len(panel))
    label = {i: str(i) for i in range(1, 23)} | {0: "unknown", 23: "X", 24: "Y", 25: "MT"}
    chrom = distribution(data["chrom"], keep, matched)
    chrom["value"] = chrom["value"].map(label)
    p = distribution(data["p_bin"], keep, matched)
    p["value"] = p["value"].map(dict(enumerate(P_LABELS)))
    report["by_chromosome"] = chrom.to_dict("records")
    report["by_significance"] = p.to_dict("records")
    loci = None
    if leads is not None:
        loci = published_leads(leads, data, keep, matched)
        report["published_pd_leads"] = {"total": len(loci)} | {
            field: int(loci[field].gt(0).sum()) for field in loci.columns if field != "rsid"
        }
    genes = gene_windows(gene_loc, panel, mapped, baseline, keep, window)
    columns = ["eur_bim_snps", "all_frequency_exact_snps", "common_exact_snps"]
    report["genes"] = {"intervals": len(genes), **{
        col: {"genes_with_snps": int(genes[col].gt(0).sum()), "snp_gene_pairs": int(genes[col].sum())}
        for col in columns
    }}
    if candidate_path is not None:
        selected = data.loc[keep & matched, ["rsid", "magma_p", "magma_n"]]
        selected.columns = ["SNP", "P", "N"]
        report["magma_candidate"] = {
            "snps": len(selected),
            "p_floored": int(selected["P"].lt(p_floor).sum()),
            "n_below_magma_minimum": int(selected["N"].lt(50).sum()),
            "n_min": float(selected["N"].min()) if len(selected) else None,
            "n_max": float(selected["N"].max()) if len(selected) else None,
        }
        with Path(candidate_path).open("w") as handle:
            handle.write("SNP\tP\tN\n")
            for start in range(0, len(selected), 250_000):
                block = selected.iloc[start:start + 250_000].copy()
                block["SNP"] = "rs" + block["SNP"].astype(str)
                block["P"] = block["P"].clip(lower=p_floor)
                block.to_csv(handle, index=False, header=False, sep="\t")
    return report, genes, loci
