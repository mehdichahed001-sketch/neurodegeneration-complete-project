"""Annotate the verified reference once with MAGMA v1.10."""

import hashlib
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from seismic_ts2.io import write_json

inputs = snakemake.input
qc = {"status": "blocked", "checksums": {}}
try:
    for path, expected in ((inputs.binary, "cd606493fbdce8c6c9e7374725b7d72d"),
                           (inputs.bim, "48fbc06e2ec736fbcc58989cb1727322"),
                           (inputs.genes, snakemake.params.gene_md5)):
        with Path(path).open("rb") as handle:
            observed = hashlib.file_digest(handle, "md5").hexdigest()
        qc["checksums"][Path(path).name] = {"md5": observed}
        if observed != expected:
            raise ValueError(f"Reference or executable checksum mismatch for {path}")
    window = snakemake.params.window
    qc.update(magma_version="1.10", window_kb=window)
    output = Path(snakemake.output.annot)
    with TemporaryDirectory(prefix="magma-reference-", dir=output.parent) as directory:
        prefix = Path(directory, "reference")
        result = subprocess.run([inputs.binary, "--annotate", f"window={window}",
                                 "--snp-loc", inputs.bim, "--gene-loc", inputs.genes, "--out", str(prefix)],
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        Path(snakemake.log[0]).with_suffix(".out").write_text(result.stdout)
        result.check_returncode()
        log = prefix.with_suffix(".log")
        counts = log.read_text()
        snps = int(re.search(r"(\d+) SNP locations read from file", counts)[1])
        annotated = int(re.search(r"of those, (\d+) .* mapped to at least one gene", counts)[1])
        genes = int(re.search(r"(\d+) gene locations read from file", counts)[1])
        annotation = prefix.with_suffix(".genes.annot")
        with annotation.open() as handle:
            gene_rows = sum(line.strip() != "" and not line.startswith("#") for line in handle)
        if not 0 < annotated <= snps or not 0 < gene_rows <= genes:
            raise ValueError("MAGMA did not produce consistent annotation counts")
        qc.update(snps={"reference": snps, "annotated": annotated, "outside_windows": snps - annotated},
                  genes={"input": genes, "annotation_rows": gene_rows}, status="reference_annotation_complete")
        annotation.replace(output)
        log.replace(snakemake.output.magma_log)
except Exception as error:
    qc["error"] = str(error)
    raise
finally:
    write_json(snakemake.log[0], qc)
