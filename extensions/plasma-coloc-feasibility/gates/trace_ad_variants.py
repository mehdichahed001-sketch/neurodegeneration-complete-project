"""Extract source allele and N evidence for the published sentinel and the N outlier."""
import csv
import gzip
import hashlib
import json
from pathlib import Path

SOURCE = Path("data/raw/gwas/35379992-GCST90027158-MONDO_0004975.h.tsv.gz")
OUTPUT = Path("data/ad-molecular-gates/meta/ad_frozen_source_variants.json")
MD5 = "e2c8be73b5aa7698c5e8878ae607fe85"
COLUMNS = ("hm_rsid", "hm_chrom", "hm_pos", "hm_variant_id", "hm_effect_allele", "hm_other_allele", "n_cas", "n_con")
POSITIONS = {"58764824", "59274068"}


def main():
    with SOURCE.open("rb") as handle:
        if hashlib.file_digest(handle, "md5").hexdigest() != MD5:
            raise ValueError("Frozen AD source digest differs")
    evidence = {}
    with gzip.open(SOURCE, "rt") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["hm_chrom"] == "15" and row["hm_pos"] in POSITIONS:
                evidence[row["hm_rsid"]] = {key: row[key] for key in COLUMNS}
                if {"rs602602", "rs75277548"} <= evidence.keys():
                    break
    if set(evidence) != {"rs602602", "rs75277548"}:
        raise ValueError("Unexpected source rows at the two audited positions")
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(list(evidence.values()), indent=2) + "\n")


if __name__ == "__main__":
    main()
