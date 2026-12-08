"""Render the primary report from its saved tables and plots, directly or via Snakemake."""

from contextlib import nullcontext
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory


def render(source, tables, figures, pdf, log=None):
    with TemporaryDirectory(prefix="seismic-report-") as directory:
        root = Path(directory)
        (root / "figures").mkdir()
        for file in (source, tables):
            shutil.copy2(file, root)
        for figure in figures:
            shutil.copy2(figure, root / "figures")
        with log.open("w") if log else nullcontext(None) as console:
            subprocess.run(["quarto", "render", source.name, "--to", "typst"], cwd=root,
                           stdout=console, stderr=subprocess.STDOUT, check=True)
        rendered = root / source.with_suffix(".pdf").name
        if not rendered.stat().st_size:
            raise ValueError("Quarto produced an empty PDF")
        shutil.copy2(rendered, pdf)


if "snakemake" in globals():
    from seismic_ts2.io import write_json

    log = Path(snakemake.log[0])
    log.parent.mkdir(parents=True, exist_ok=True)
    pdf = Path(snakemake.output[0])
    render(Path(snakemake.input.source), snakemake.input.tables, snakemake.input.figures, pdf, log.with_suffix(".out"))
    write_json(log, {"pdf_bytes": pdf.stat().st_size, "figures_available": len(snakemake.input.figures)})
elif __name__ == "__main__":
    project = Path(__file__).resolve().parents[2]
    source = project / "report" / "report.qmd"
    render(source, source.with_name("_results.qmd"), sorted((project / "results/core/figures").glob("*.png")),
           source.with_suffix(".pdf"))
