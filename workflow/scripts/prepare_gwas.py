"""Verify a selected GWAS payload before writing its MAGMA p-value table."""

import argparse
import hashlib
from pathlib import Path

from inspect_inputs import manifest_rows
from seismic_ts2.gwas import harmonize
from seismic_ts2.io import write_json


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("key")
    parser.add_argument("manifest", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("qc", type=Path)
    parser.add_argument("--p-floor", type=float, required=True)
    parser.add_argument("--cohort-size", type=int, required=True)
    args = parser.parse_args()

    row, = (row for row in manifest_rows(args.manifest) if row["key"] == args.key)
    report = {"key": args.key, "accession": row["accession"], "ancestry": row["ancestry"],
              "genome_build": row["genome_build"], "expected_md5": row["md5_expected"]}
    try:
        if (row["kind"] != "gwas" or row["filename"] != args.source.name
                or row["ancestry"] != "EUR"):
            raise ValueError("Expected the configured European GWAS manifest entry")
        size = args.source.stat().st_size
        with args.source.open("rb") as source:
            digest = hashlib.file_digest(source, "md5").hexdigest()
        report.update(bytes=size, observed_md5=digest)
        if digest != row["md5_expected"] or (row["bytes"] and size != int(row["bytes"])):
            raise ValueError("GWAS payload failed manifest verification")
        table = harmonize(args.source, args.key, args.p_floor, args.cohort_size, report)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        temporary = args.output.with_suffix(".tmp")
        with temporary.open("w") as target:
            target.write("SNP\tP\tN\n")
            # Keep the numeric rsIDs compact in memory until serialization.
            for start in range(0, len(table), 250_000):
                block = table.iloc[start:start + 250_000].copy()
                block["SNP"] = "rs" + block["SNP"].astype(str)
                block.to_csv(target, sep="\t", index=False, header=False)
        temporary.replace(args.output)
        report["status"] = "prepared"
    except Exception as error:
        report.update(status="blocked", error=str(error))
        raise
    finally:
        write_json(args.qc, report)


if __name__ == "__main__":
    main()
