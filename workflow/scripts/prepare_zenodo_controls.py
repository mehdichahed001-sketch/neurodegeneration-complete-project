"""Verify the authors' archive and standardize its precomputed controls."""

import hashlib
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from seismic_ts2.io import write_json

members = {
    "ldl": ("all_data/processed_gwas/tm_gwas/zscore/LDL_q.genes.out", 0x1f9853ca),
    "lymphocyte": ("all_data/processed_gwas/tm_gwas/zscore/Lymphocyte_count.genes.out", 0xa6aeffe4),
}
report = {"status": "blocked", "controls": {}}
try:
    with Path(snakemake.input.archive).open("rb") as handle:
        digest = hashlib.file_digest(handle, "md5").hexdigest()
    report["archive_md5"] = digest
    if digest != snakemake.params.md5:
        raise ValueError("The complete Zenodo archive failed the publisher MD5 check")
    tables = {}
    with zipfile.ZipFile(snakemake.input.archive) as archive:
        for key, (name, crc) in members.items():
            member = archive.getinfo(name)
            if member.CRC != crc or archive.namelist().count(name) != 1:
                raise ValueError(f"Unresolved archive member identity for {key}")
            with archive.open(member) as source:
                raw = pd.read_csv(source, sep=r"\s+", usecols=["GENE", "ZSTAT", "NSNPS"],
                                  dtype={"GENE": "string"})
            table = raw.rename(columns={"GENE": "entrez", "ZSTAT": "z", "NSNPS": "nsnps"})
            valid = (table["entrez"].str.fullmatch(r"[1-9]\d*").fillna(False)
                     & np.isfinite(table["z"]) & np.isfinite(table["nsnps"])
                     & table["nsnps"].gt(0) & table["nsnps"].mod(1).eq(0))
            duplicate = table["entrez"].duplicated(keep=False)
            report["controls"][key] = {"member": name, "member_crc32": f"{crc:08x}",
                                       "genes": {"input": len(table), "invalid": int((~valid).sum()),
                                                 "duplicate_rows": int(duplicate.sum()), "output": 0}}
            if table.empty or not valid.all() or duplicate.any():
                raise ValueError(f"{key} score table contains missing, invalid or duplicate values")
            tables[key] = table[["entrez", "z", "nsnps"]]
    for key, table in tables.items():
        table.to_csv(snakemake.output[key], sep="\t", index=False)
        report["controls"][key]["genes"]["output"] = len(table)
    report["status"] = "prepared"
except Exception as error:
    report["error"] = str(error)
    raise
finally:
    write_json(snakemake.log[0], report)
