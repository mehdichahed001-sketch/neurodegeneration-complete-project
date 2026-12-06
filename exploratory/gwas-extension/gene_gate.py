"""Check endpoint score coverage on each anchored variant's original mapped denominator."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from seismic_ts2.io import write_json

i, o = snakemake.input, snakemake.output
legacy = pd.read_csv(i.legacy_universe, sep="\t", dtype={"entrez": str})
mapped = pd.read_parquet(i.mapped)
atlas = pd.read_csv(i.audit, sep="\t").set_index("variant")
scores = pd.read_csv(i.genes, sep=r"\s+", dtype={"GENE": str})
magma_qc = json.loads(Path(i.magma_qc).read_text())
if magma_qc["status"] != "gene_analysis_complete" or scores.GENE.duplicated().any():
    raise ValueError("MAGMA output QC failed")
autosomal = scores.CHR.between(1, 22) & np.isfinite(scores.ZSTAT) & (scores.NSNPS > 0)
supported_genes = set(scores.loc[autosomal, "GENE"])
tested_snps = set(pd.read_csv(i.pval, sep="\t", usecols=["SNP"]).SNP)
in_annotation, supported_in_preflight = set(), set()
with Path(i.magma_annotation).open() as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        gene, _, variants = line.rstrip().split("\t", 2)
        in_annotation.add(gene)
        if not tested_snps.isdisjoint(variants.split("\t")):
            supported_in_preflight.add(gene)
ledger = []
selected = mapped[mapped.variant.isin(snakemake.params.variants)]
for variant, rows in selected.groupby("variant", sort=True):
    expected = set(rows.entrez.astype(str))
    if len(expected) != len(rows) or len(expected) != atlas.loc[variant, "uniquely_mapped"]:
        raise ValueError(f"Invalid mapped denominator for {variant}")
    missing = expected - supported_genes
    absence = len(missing - in_annotation)
    no_support = len((missing & in_annotation) - supported_in_preflight)
    missing_with_support = len(missing & supported_in_preflight)
    retained = len(expected) - len(missing)
    ledger.append({"variant": variant, "denominator": len(expected), "scored": retained,
                   "missing_annotation": absence, "no_matched_snp": no_support,
                   "missing_score_despite_snp_support": missing_with_support,
                   "loss": len(missing), "loss_fraction": len(missing) / len(expected),
                   "passed": bool(retained and len(missing) / len(expected) <= .10)})
old = set(legacy.entrez)
old_lost = len(old - supported_genes)
if len(old) != 14857:
    raise ValueError("Unexpected anchored primary common universe")
legacy_check = {"denominator": len(old), "loss": old_lost, "loss_fraction": old_lost / len(old),
                "passed": old_lost / len(old) <= .10}
report = {"status": "passed" if all(row["passed"] for row in ledger) and legacy_check["passed"] else "blocked",
          "trait": snakemake.wildcards.trait, "variants": ledger, "legacy_primary_check": legacy_check}
write_json(snakemake.log[0], report)
if report["status"] != "passed" or {x["variant"] for x in ledger} != set(snakemake.params.variants):
    raise ValueError("Extension score coverage failed the anchored 10% gate")
write_json(o.gate, report)
selected[selected.entrez.astype(str).isin(supported_genes)].to_parquet(o.genes, index=False)
