"""Count overlap with the released EUR BIM without reading association ranks."""

import argparse
import json

import numpy as np
import pandas as pd


def pair_code(first, second):
    bases = {"A": 0, "C": 1, "G": 2, "T": 3}
    a = first.str.upper().map(bases)
    b = second.str.upper().map(bases)
    return (4 * np.minimum(a, b) + np.maximum(a, b)).where(a != b)


def inspect(key, source, bim, rows):
    ftd = key == "ftd"
    if ftd:
        data = pd.read_csv(source, sep=r"\s+", nrows=rows)
        marker = data.pop("SNP").str.split(":", expand=True, regex=False)
        if marker.shape[1] != 4:
            raise ValueError("Expected FTD marker format CHR:BP:ALLELE:ALLELE")
        first, second = marker[2], marker[3]
        chrom = pd.to_numeric(data["CHR"], errors="coerce")
        pos = pd.to_numeric(data["BP"], errors="coerce")
        p = pd.to_numeric(data["PVALUE"], errors="coerce")
        marker_ok = (
            (pd.to_numeric(marker[0], errors="coerce") == chrom)
            & (pd.to_numeric(marker[1], errors="coerce") == pos)
            & (data["A1"].eq(first) | data["A1"].eq(second))
            & data["T"].eq("ADD")
        )
    else:
        data = pd.read_csv(source, sep="\t", nrows=rows, low_memory=False)
        prefix = "hm_" if key == "lbd" else ""
        chrom = pd.to_numeric(data[prefix + ("chrom" if prefix else "chromosome")], errors="coerce")
        first, second = data[prefix + "effect_allele"], data[prefix + "other_allele"]
        p = pd.to_numeric(data["p_value"], errors="coerce")
        eaf = pd.to_numeric(data["effect_allele_frequency"], errors="coerce")
        id_col = data[prefix + "rsid"].astype("string")
        marker_ok = id_col.str.fullmatch(r"rs[0-9]+", na=False)
        maf = np.minimum(eaf, 1 - eaf)
    alleles = pair_code(first, second)
    autosomal = chrom.between(1, 22) & alleles.notna()
    eligible = autosomal if ftd else autosomal & maf.gt(0.01)
    valid_p = p.gt(0) & p.le(1)
    clinical = {
        "rows": len(data),
        "autosomal_biallelic_snv_rows": int(autosomal.sum()),
        "maftest": "unavailable; FTD denominator uses all observed autosomal SNVs" if ftd
        else "reported study EAF; strict MAF > 0.01",
        "overlap_denominator": int(eligible.sum()),
        "valid_p_in_denominator": int((eligible & valid_p).sum()),
        "valid_marker_in_denominator": int((eligible & marker_ok).sum()),
    }
    if not ftd:
        clinical["missing_or_invalid_eaf_autosomal_snv"] = int((autosomal & ~eaf.between(0, 1)).sum())
        clinical["maf_at_most_0_01_autosomal_snv"] = int((autosomal & maf.between(0, 0.01)).sum())
    sample = eligible & marker_ok & valid_p
    if ftd:
        join_columns = ["chrom", "pos", "alleles"]
        candidates = pd.DataFrame({"chrom": chrom[sample], "pos": pos[sample], "alleles": alleles[sample]})
    else:
        join_columns = ["rsid"]
        candidates = pd.DataFrame({"rsid": id_col[sample], "chrom": chrom[sample], "alleles": alleles[sample]})
    unique = candidates.drop_duplicates(join_columns, keep=False)
    panel_reader = pd.read_csv(
        bim, sep="\t", header=None, usecols=[0, 1, 3, 4, 5],
        names=["chrom", "rsid", "pos", "a1", "a2"], dtype={"chrom": "string"},
        chunksize=1_000_000,
    )
    panel_parts = []
    for block in panel_reader:
        if not ftd:
            block = block[block.rsid.isin(unique.rsid)].copy()
        panel_parts.append(block)
    panel = pd.concat(panel_parts, ignore_index=True)
    panel = panel[panel.rsid.str.fullmatch(r"rs[0-9]+", na=False)].copy()
    panel = panel[~panel.rsid.duplicated(keep=False)].copy()
    panel["chrom"] = pd.to_numeric(panel.chrom, errors="coerce")
    panel = panel[panel.chrom.between(1, 22)].copy()
    panel["alleles"] = pair_code(panel.pop("a1"), panel.pop("a2"))
    reference = panel.drop_duplicates(join_columns, keep=False)
    joined = unique.merge(reference, on=join_columns, how="inner", suffixes=("", "_ref"), validate="one_to_one")
    if ftd:
        matched = len(joined)
    else:
        same_chrom = joined.chrom.eq(joined.chrom_ref)
        clinical["unique_rsid_matches_same_chromosome"] = int(same_chrom.sum())
        matched = int((same_chrom & joined.alleles.eq(joined.alleles_ref)).sum())
    clinical.update({
        "scope": "full supplied file" if rows is None else f"first {rows} data rows",
        "usable_unique_source_keys": len(unique),
        "reference_matches_with_exact_unordered_alleles": matched,
        "reference_match_fraction": matched / int(eligible.sum()) if eligible.any() else None,
    })
    return clinical


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key", choices=["lbd", "ftd", "hd"])
    parser.add_argument("source")
    parser.add_argument("bim")
    parser.add_argument("--rows", type=int)
    args = parser.parse_args()
    print(json.dumps(inspect(args.key, args.source, args.bim, args.rows), indent=2))


if __name__ == "__main__":
    main()
