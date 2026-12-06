"""Render the extension report from staged tables and figures."""
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from seismic_ts2.io import write_json

i = snakemake.input
log = Path(snakemake.log[0])
log.parent.mkdir(parents=True, exist_ok=True)
source = Path(i.source)
pdf = Path(snakemake.output[0])
with TemporaryDirectory(prefix="seismic-extension-report-") as directory:
    root = Path(directory)
    figures = root / "figures"
    figures.mkdir()
    for path in [source, *i.tables]:
        shutil.copy2(path, root)
    for path in i.figures:
        shutil.copy2(path, figures)
    with log.with_suffix(".out").open("w") as console:
        subprocess.run(["quarto", "render", source.name, "--to", "typst"], cwd=root,
                       stdout=console, stderr=subprocess.STDOUT, check=True)
    shutil.copy2(root / source.with_suffix(".pdf").name, pdf)
write_json(log, {"pdf_bytes": pdf.stat().st_size, "tables": len(i.tables), "figures": len(i.figures)})
