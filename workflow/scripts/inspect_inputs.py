#!/usr/bin/env python3
"""Verify the manifest and inspect acquired inputs before full-atlas processing."""

import argparse
import csv
import gzip
import hashlib
import re
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import yaml
from anndata.io import read_elem

from seismic_ts2.gwas import GWAS_COLUMNS
from seismic_ts2.io import annotate_genes, inspect_atlas, read_gencode, write_json
from seismic_ts2.stats_cube import task_seed

DIRECTORIES = {"atlas": "data/raw/atlas", "gwas": "data/raw/gwas", "mapping": "ref",
               "reference": "ref", "zenodo": "data/raw/zenodo"}


def manifest_rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def verify(rows, log="logs/verify_inputs.qc.json"):
    verified = []
    missing = []
    errors = []
    for row in rows:
        path = Path(DIRECTORIES[row["kind"]], row["filename"])
        if not path.is_file():
            partial = path.with_name(path.name + ".part")
            missing.append({"key": row["key"], "partial_bytes": partial.stat().st_size if partial.exists() else 0})
            continue
        with path.open("rb") as handle:
            md5 = hashlib.file_digest(handle, "md5").hexdigest()
        size = path.stat().st_size
        if md5 != row["md5_expected"] or (row["bytes"] and size != int(row["bytes"])):
            errors.append({"key": row["key"], "actual_md5": md5, "actual_bytes": size})
            continue
        row["md5_observed"] = md5
        row["bytes"] = str(size)
        if not row["retrieved_utc"]:
            row["retrieved_utc"] = datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat(timespec="seconds")
        verified.append(row["key"])
    qc = {"files_requested": len(rows), "files_verified": len(verified), "verified": verified,
          "pending": missing, "mismatches": errors}
    write_json(log, qc)
    return set(verified), errors


def inspect_gwas(path, key, row):
    with gzip.open(path, "rt") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
    rsid, n_cols = GWAS_COLUMNS[key]
    n_min, n_max = {}, {}
    n_missing = dict.fromkeys(n_cols, 0)
    count = rsid_count = zeros = invalid = 0
    min_p = 1.0
    selected = [rsid, "p_value", *n_cols]
    # Iterating to EOF also checks the gzip integrity trailer.
    for chunk in pd.read_csv(path, sep="\t", usecols=selected, chunksize=250_000, dtype={rsid: str}):
        count += len(chunk)
        rsid_count += int(chunk[rsid].str.fullmatch(r"rs\d+", na=False).sum())
        p = pd.to_numeric(chunk["p_value"], errors="coerce")
        min_p = min(min_p, float(p.min()))
        zeros += int(p.eq(0).sum())
        invalid += int((p.isna() | (p < 0) | (p > 1)).sum())
        for col in n_cols:
            n = pd.to_numeric(chunk[col], errors="coerce")
            n_missing[col] += int((~np.isfinite(n) | (n <= 0)).sum())
            valid = n[np.isfinite(n) & (n > 0)]
            if not valid.empty:
                n_min[col] = min(n_min.get(col, np.inf), float(valid.min()))
                n_max[col] = max(n_max.get(col, 0), float(valid.max()))
    return {"header": header, "build": row["genome_build"], "ancestry": row["ancestry"],
            "snps": {"input": count, "output": count, "single_rsid": rsid_count,
                     "zero_p": zeros, "invalid_or_missing_p": invalid},
            "min_p": min_p if count > invalid else None,
            "frequency_fields": [col for col in header if "frequency" in col],
            "info_fields": [col for col in header if re.search(r"info|imputation", col, re.I)],
            "sample_size": {"columns": n_cols, "min": n_min, "max": n_max,
                            "missing_or_nonpositive": n_missing}}


def inspect_reference(path):
    with zipfile.ZipFile(path) as archive:
        bad_member = archive.testzip()
        if bad_member:
            raise ValueError(f"Bad LD reference archive member: {bad_member}")
        members = {Path(name).name: name for name in archive.namelist() if not name.endswith("/")}
        result = {}
        for name in sorted(members):
            with archive.open(members[name]) as stream:
                result[name] = {"bytes": archive.getinfo(members[name]).file_size,
                                "md5": hashlib.file_digest(stream, "md5").hexdigest()}
        for ext in ("bed", "bim", "fam", "synonyms"):
            name = f"g1000_eur.{ext}"
            out = Path("ref", name)
            with archive.open(members[name]) as source, out.with_suffix(f".{ext}.tmp").open("wb") as target:
                while block := source.read(1024 * 1024):
                    target.write(block)
            out.with_suffix(f".{ext}.tmp").replace(out)
    with Path("ref/g1000_eur.bim").open() as source:
        count = 0
        for line in source:
            _, snp, _, bp, _, _ = line.split()
            if not snp or int(bp) <= 0:
                raise ValueError("Invalid SNP location in EUR reference BIM")
            count += 1
    with Path("ref/g1000_eur.fam").open() as source:
        samples = sum(1 for line in source if line.strip())
    bed = Path("ref/g1000_eur.bed")
    with bed.open("rb") as stream:
        if stream.read(3) != b"\x6c\x1b\x01":
            raise ValueError("Expected SNP-major PLINK BED header")
    if bed.stat().st_size != 3 + count * ((samples + 3) // 4):
        raise ValueError("PLINK BED size disagrees with BIM and FAM")
    return {"snps": {"input": count, "output": count}, "samples": samples, "members": result}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, default=Path("config/inputs.tsv"))
    parser.add_argument("--scope", choices=("all", "atlas", "ld"), default="all")
    parser.add_argument("--checksums-only", action="store_true")
    parser.add_argument("--update-manifest", action="store_true")
    parser.add_argument("--partial", action="store_true", help="Inspect available inputs without granting M3 clearance")
    args = parser.parse_args()
    config = yaml.safe_load(Path("config/analysis.yaml").read_text())
    manifest = manifest_rows(args.manifest)
    rows = manifest
    if args.scope == "atlas":
        rows = [row for row in manifest if row["kind"] in ("atlas", "mapping")]
    elif args.scope == "ld":
        rows = [row for row in manifest if row["key"] in ("g1000_eur_archive", "NCBI37.3_gene_loc")]
    prefix = "" if args.scope == "all" else f"{args.scope}_"
    verified, errors = verify(rows, f"logs/verify_{prefix}inputs.qc.json")
    if args.update_manifest:
        temporary = args.manifest.with_suffix(".tmp")
        with temporary.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(manifest)
        temporary.replace(args.manifest)
    if errors:
        raise ValueError(f"Payload checksum mismatch: {errors}")
    if args.checksums_only:
        if len(verified) != len(rows):
            raise ValueError(f"Required {args.scope} input files are pending")
        return

    result = {"files": {"input": len(rows), "verified": len(verified)}, "atlas": {}, "gwas": {}}
    gencode = hgnc = None
    for row in rows:
        key = row["key"]
        path = Path(DIRECTORIES[row["kind"]], row["filename"])
        if key == "GENCODE_v41" and key in verified:
            gencode = read_gencode(path)
        if key == "HGNC_complete_set" and key in verified:
            hgnc = path

    axes = []
    try:
        for row in rows:
            key = row["key"]
            if key not in verified:
                continue
            path = Path(DIRECTORIES[row["kind"]], row["filename"])
            if row["kind"] == "atlas":
                with h5py.File(path) as handle:
                    obs = read_elem(handle["obs"])
                # Discover exact values for review from the independently encoded assay and method fields.
                assay_method = obs[["assay", "method"]].drop_duplicates()
                droplet = sorted(map(str, assay_method.loc[assay_method["method"].eq("10X"), "assay"].unique()))
                other = sorted(map(str, assay_method.loc[~assay_method["method"].eq("10X"), "assay"].unique()))
                if set(droplet) & set(other) or not droplet:
                    raise ValueError(f"Ambiguous assay/method pairs in {key}")
                atlas = dict(config["atlas"], droplet_assays=droplet, other_assays=other)
                report, genes = inspect_atlas(path, atlas, task_seed(config["project"]["seed"], key))
                report["assay_methods"] = assay_method.astype(str).to_dict("records")
                axes.append(genes)
                result["atlas"][key] = report
            elif row["kind"] == "gwas":
                result["gwas"][key] = inspect_gwas(path, key, row)
            elif key == "g1000_eur_archive":
                result["ld_reference"] = inspect_reference(path)
            elif key == "seismic_all_data":
                with zipfile.ZipFile(path) as archive:
                    result["zenodo"] = {"members": len(archive.namelist()),
                                        "ldl_members": [name for name in archive.namelist() if "ldl" in name.lower()]}

        if axes:
            union = pd.concat(axes, ignore_index=True).drop_duplicates()
            if union["ensembl_id"].duplicated().any():
                raise ValueError("Conflicting symbols for the same versioned atlas gene")
            result["atlas_totals"] = {
                "droplet": sum(report["cells"]["droplet"] for report in result["atlas"].values()),
                "corrected_stored_entries": sum(report["arrays"][f'layers/{config["atlas"]["counts_layer"]}']["nnz"]
                                                for report in result["atlas"].values()),
                "gene_union": len(union), "missing_features_per_tissue": [len(union) - len(axis) for axis in axes],
            }
            result["atlas_totals"]["exceeds_int32_nnz"] = result["atlas_totals"]["corrected_stored_entries"] > 2**31 - 1
            if gencode is not None and hgnc is not None:
                annotated, result["mapping"] = annotate_genes(union, gencode, hgnc)
        if not args.partial and len(verified) != len(rows):
            raise ValueError(f"Required {args.scope} input files are pending")
        if not args.partial and args.scope in ("all", "atlas"):
            if ({report["file"] for report in result["atlas"].values()} != set(config["atlas"]["files"])
                    or len(result["atlas"]) != len(config["atlas"]["files"])):
                raise ValueError("Verified tissue inputs differ from the configured full atlas")
            if gencode is None or hgnc is None:
                raise ValueError("Verified GENCODE and HGNC input files are required")
            if result["atlas_totals"]["droplet"] != config["atlas"]["expected_droplet_cells"]:
                raise ValueError("Full-atlas droplet count differs from the brief")
            if any(result["atlas_totals"]["missing_features_per_tissue"]):
                raise ValueError("Tissue gene axes differ; inspect whether zero-filling is justified")
            if any(report["reference"] != ["Gencode_v41"] for report in result["atlas"].values()):
                raise ValueError("Tissue annotation differs from GENCODE v41")
            assay_pairs = {(pair["assay"], pair["method"]) for report in result["atlas"].values()
                           for pair in report["assay_methods"]}
            droplet = {assay for assay, method in assay_pairs if method == "10X"}
            other = {assay for assay, method in assay_pairs if method != "10X"}
            atlas_config = config["atlas"]
            if (atlas_config["droplet_assays"] == "AUTO" or "other_assays" not in atlas_config
                    or droplet != set(atlas_config["droplet_assays"])
                    or other != set(atlas_config["other_assays"]) or droplet & other):
                raise ValueError(f"Resolve observed assay and method pairs in the config: {sorted(assay_pairs)}")
            for key in ("T2D_bundled", "LDL_zenodo"):
                label = config["traits"][key]["expected_cell_type"]
                if not any(label in report["droplet_labels"] for report in result["atlas"].values()):
                    raise ValueError(f"Verify the exact TS2 positive-control label for {key}")
        if axes and gencode is not None and hgnc is not None:
            filename = "gene_annotations.partial.parquet" if args.partial else "gene_annotations.parquet"
            annotated.to_parquet(Path("data/raw/metadata", filename), index=False)
    finally:
        write_json(f"logs/inspect_{prefix}inputs.qc.json", result)


if __name__ == "__main__":
    main()
