"""Run the independent MAGMA gene model after trait input checks."""

import hashlib
import json
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from seismic_ts2.io import write_json
from seismic_ts2.stats_cube import task_seed

inputs, outputs = snakemake.input, snakemake.output
trait = snakemake.wildcards.trait
seed = 1 + task_seed(snakemake.params.project_seed, f"magma_gene:{trait}") % (2**31 - 1)
qc = {"trait": trait, "status": "blocked", "magma_seed": seed}
try:
    prep = json.loads(Path(inputs.preparation).read_text())
    if prep["status"] != "input_qc_passed" or prep["trait"] != trait:
        raise ValueError("Approved trait input QC has not passed")
    for path, method, expected in ((inputs.binary, "md5", "cd606493fbdce8c6c9e7374725b7d72d"),
                                   (inputs.pval, "sha256", prep["sha256"])):
        with Path(path).open("rb") as handle:
            if hashlib.file_digest(handle, method).hexdigest() != expected:
                raise ValueError(f"Checksum mismatch for {path}")
    reference = snakemake.config["magma"]["reference"]
    output_dir = Path(outputs.genes).parent
    with TemporaryDirectory(prefix="magma-gene-", dir=output_dir) as directory:
        prefix = Path(directory, "trait")
        result = subprocess.run([inputs.binary, "--bfile", reference, "--pval", inputs.pval,
                                 "use=SNP,P", "ncol=N", "--gene-annot", inputs.annotation,
                                 "--out", str(prefix), "--seed", str(seed)],
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        console_log = Path(snakemake.log[0]).with_suffix(".out")
        console_log.parent.mkdir(parents=True, exist_ok=True)
        console_log.write_text(result.stdout)
        result.check_returncode()
        log = prefix.with_suffix(".log")
        text = log.read_text()
        matched = int(re.search(r"valid SNP p-values for (\d+) SNPs in data", text)[1])
        eligible = prep["snps"]["eligible_common"]
        submitted = prep["snps"]["primary_input"]
        if not 0 < matched <= submitted <= eligible:
            raise ValueError("MAGMA SNP counts disagree with the eligible and submitted counts")
        qc.update(snps={"eligible_common": eligible, "submitted": submitted, "magma_valid_reference": matched},
                  total_loss_fraction=(eligible - matched) / eligible)
        limit = snakemake.config["common_variant_diagnostic"]["max_unmatched_fraction"]
        if qc["total_loss_fraction"] > limit:
            raise ValueError("MAGMA's actual SNP loss exceeds the 20% threshold")
        genes_out = prefix.with_suffix(".genes.out")
        genes = pd.read_csv(genes_out, sep=r"\s+", dtype={"GENE": str})
        if (genes.empty or genes["GENE"].isna().any() or genes["GENE"].duplicated().any()
                or not np.isfinite(genes[["ZSTAT", "P"]].to_numpy()).all()
                or not genes["P"].between(0, 1).all()):
            raise ValueError("Missing or duplicate MAGMA gene scores")
        qc["genes"] = {"with_valid_snps": int(re.search(r"found (\d+) genes containing valid SNPs", text)[1]),
                       "scored": len(genes), "snp_gene_pairs": int(genes["NSNPS"].sum())}
        symbols = pd.read_csv(inputs.locations, sep="\t", header=None, usecols=[0, 5],
                              dtype={0: str}).drop_duplicates()
        if symbols[0].duplicated().any():
            raise ValueError("Ambiguous symbol in the MAGMA gene-location source")
        top = genes.sort_values("P", kind="stable").head(10)[["GENE", "ZSTAT", "P"]].copy()
        top["symbol"] = top["GENE"].map(symbols.set_index(0)[5]).fillna("")
        qc["top_genes"] = top.to_dict("records")
        qc["status"] = "gene_analysis_complete"
        genes_out.replace(outputs.genes)
        prefix.with_suffix(".genes.raw").replace(outputs.raw)
        log.replace(outputs.magma_log)
except Exception as error:
    qc["error"] = str(error)
    raise
finally:
    write_json(snakemake.log[0], qc)
