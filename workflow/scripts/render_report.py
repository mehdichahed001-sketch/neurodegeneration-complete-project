"""Render the table-backed Quarto report as a PDF."""

from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from seismic_ts2.io import write_json

log = Path(snakemake.log[0])
console = log.with_suffix(".out")
console.parent.mkdir(parents=True, exist_ok=True)
pdf = Path(snakemake.output[0])
with TemporaryDirectory(prefix="seismic-report-") as directory:
    root = Path(directory)
    figures = root / "figures"
    figures.mkdir()
    source = Path(snakemake.input.source)
    shutil.copy2(source, root)
    shutil.copy2(snakemake.input.tables, root)
    for figure in snakemake.input.figures:
        shutil.copy2(figure, figures)
    with console.open("w") as output:
        subprocess.run(["quarto", "render", source.name, "--to", "typst"], cwd=root,
                       stdout=output, stderr=subprocess.STDOUT, check=True)
    shutil.copy2(root / source.with_suffix(".pdf").name, pdf)
if not pdf.exists() or not pdf.stat().st_size:
    raise ValueError("Quarto did not render the expected PDF")
write_json(log, {"pdf_bytes": pdf.stat().st_size, "figures_available": len(snakemake.input.figures)})
