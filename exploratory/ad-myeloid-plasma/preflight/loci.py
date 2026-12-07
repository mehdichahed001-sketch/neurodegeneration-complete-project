"""Freeze eligible cis coordinates against the original TSS and assembly chain."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path("results/ad-myeloid-plasma")
ANCHOR = "80beae0"
REF = Path("ref/pd-coordinate-audit")
CHAIN = REF / "hg19ToHg38.over.chain.gz"
REVERSE = REF / "hg38ToHg19.over.chain.gz"
LIFT = REF / "lift-env/bin/liftOver"
ANNOTATION = Path("ref/gencode.v41.annotation.gtf.gz")
REGIONS = {19: (44400000, 46500000), 6: (25000000, 34000000)}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def tsv(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def freeze_candidates():
    path = ROOT / "candidates.tsv"
    flag = "eligible_for_future_primary_molecular_analysis"
    manifest = json.loads((ROOT / "candidate_freeze.json").read_text())
    for name, sha in manifest["output_sha256"].items():
        item = ROOT / name
        require(digest(item) == sha and item.read_bytes() == subprocess.check_output(
            ["git", "show", f"{ANCHOR}:{item}"]), f"Frozen registry changed: {item}")
    require(subprocess.check_output(["git", "rev-parse", "ad-myeloid-plasma-candidates-v1^{}"]) ==
            subprocess.check_output(["git", "rev-parse", ANCHOR]), "Candidate tag changed")
    rows = tsv(path)
    eligible = [row for row in rows if row["candidate_status"] == flag]
    held = [row for row in rows if row["candidate_status"] == "complex_region_hold"]
    require(len(rows) == 75 and len(eligible) == 64 and len(held) == 11
            and len({row["entrez"] for row in rows}) == 75, "Wrong candidate partitions")
    return eligible


def lifts(rows, chain):
    with TemporaryDirectory() as directory:
        a, b, lost = [Path(directory) / name for name in ("in.bed", "out.bed", "lost.bed")]
        a.write_text("".join("\t".join(map(str, row)) + "\n" for row in rows))
        subprocess.run([LIFT, "-multiple", a, chain, b, lost], check=True, capture_output=True)
        mappings = {}
        for line in b.read_text().splitlines():
            chrom, start, end, key, _, strand, *_ = line.split("\t")
            mappings.setdefault(key, []).append((chrom, int(start), int(end), strand))
        return mappings


def annotate(keys):
    rows = {}
    with gzip.open(ANNOTATION, "rt") as handle:
        for line in handle:
            fields = line.split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            match = re.search(r'gene_id "([^"]+)"', fields[8])
            key = match[1] if match else ""
            if key in keys:
                require(key not in rows, f"Duplicate GENCODE gene: {key}")
                rows[key] = (fields[0], int(fields[3]), int(fields[4]), fields[6])
    return rows


def loci():
    eligible = freeze_candidates()
    annotations = annotate({row["ensembl_id"] for row in eligible})
    inputs = []
    for row in eligible:
        c, tss, key = int(row["chr"]), int(row["tss0"]), row["entrez"]
        interval = REGIONS.get(c)
        require(interval is None or tss+1+1000000 < interval[0] or tss+1-1000000 > interval[1],
                f"Held locus entered the query plan: {key}")
        inputs.append((f"chr{c}", tss, tss+1, key, 0, "+"))
    forward = lifts(inputs, CHAIN)
    # Use a reciprocal single-base mapping to preserve the frozen GRCh37 TSS definition.
    reverse_inputs = [(c, s, e, gene, 0, st) for gene, values in forward.items() if len(values) == 1
                      for c, s, e, st in values]
    back = lifts(reverse_inputs, REVERSE)
    results = []
    for source, row in zip(inputs, eligible, strict=True):
        chrom, s, e, key, _, st = source
        hit = forward.get(key, [])
        ok = len(hit) == 1 and hit[0][0] == chrom and hit[0][2] == hit[0][1]+1 and back.get(key) == [(chrom,s,e,st)]
        tss = hit[0][1]+1 if ok else None
        gene = annotations.get(row["ensembl_id"])
        require(gene is not None and gene[0] == chrom, f"Versioned GENCODE mapping differs: {key}")
        g_tss = gene[1] if gene[3] == "+" else gene[2]
        results.append({"entrez": key, "symbol": row["symbol"], "ensembl_id": row["ensembl_id"],
                        "stable_ensembl": row["hpa_ensembl_id"], "chrom": chrom, "grch37_tss": s+1,
                        "grch38_tss": tss, "grch38_start": max(1,tss-1000000) if ok else None,
                        "grch38_end": tss+1000000 if ok else None, "gencode_v41_tss": g_tss,
                        "lift_minus_gencode": tss-g_tss if ok else None,
                        "signed_chain_orientation": hit[0][3] if ok else None,
                        "status":"pinned" if ok else "held_nonunique_or_nonreciprocal"})
    return results


def main(table, qc):
    rows = loci()
    for path in (table, qc):
        path.parent.mkdir(parents=True, exist_ok=True)
    with table.open("w") as handle:
        writer = csv.DictWriter(handle, rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    evidence = {"eligible": len(rows), "held_excluded": 11,
                "loci_pinned": sum(row["status"] == "pinned" for row in rows),
                "source_sha256": {str(path): digest(path) for path in (CHAIN, REVERSE, LIFT, ANNOTATION)}}
    qc.write_text(json.dumps(evidence, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
