"""Verify the frozen manifest, upstream pipeline evidence and trait admission checks."""
import hashlib
import json
from pathlib import Path

from freeze_manifest import ACCESSIONS, ANCHOR, anchored_files, sha256
from seismic_ts2.io import write_json

i = snakemake.input
record = json.loads(Path(i.manifest).read_text())
if record["anchor_commit"] != ANCHOR or record["anchored_evidence_sha256"] != anchored_files():
    raise ValueError("Release G1/G2 or attrition evidence differs from the frozen manifest")
if set(record["endpoints"]) != set(ACCESSIONS) or set(record["eligible_endpoints"]) != {
        key for key, endpoint in record["endpoints"].items() if endpoint["status"] == "input_qc_passed"}:
    raise ValueError("Frozen endpoint membership is inconsistent")
for name, path in (("extension_protocol_sha256", i.protocol), ("ftd_amendment_sha256", i.amendment)):
    if sha256(path) != record[name]:
        raise ValueError("Protocol bytes differ from the frozen manifest")
for path, digest in record["analysis_assets_sha256"].items():
    if sha256(path) != digest:
        raise ValueError(f"Analysis input changed: {path}")
raw_root = Path("data/raw/gwas-extension")
for key in record["eligible_endpoints"]:
    for name, expected in record["endpoints"][key]["input_md5"].items():
        with (raw_root / name).open("rb") as handle:
            if hashlib.file_digest(handle, "md5").hexdigest() != expected:
                raise ValueError(f"Publisher artifact changed: {name}")
    if sha256(f"logs/gwas-extension/{key}.admission.qc.json") != record["endpoints"][key]["admission_qc_sha256"]:
        raise ValueError(f"Eligibility evidence changed: {key}")
write_json(snakemake.output[0], {"passed": True, "manifest_sha256": sha256(i.manifest),
                                 "endpoints": record["eligible_endpoints"]})
