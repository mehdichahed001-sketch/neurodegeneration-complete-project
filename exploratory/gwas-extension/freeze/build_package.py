"""Build a review ZIP from the frozen commit and selected saved audit evidence."""
import argparse
from pathlib import Path
import shutil
import subprocess
import tarfile
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

from audit import DATA, EXT, EXTENSION, RESULTS, sha256, verify

ROOT = Path(__file__).resolve().parents[3]
FREEZE = EXT / "freeze"
NAME = "gwas-extension-fc3de24"
TRAITS = ("lbd", "ftd", "hd")


def copy(relative, destination):
    target = destination / relative
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(ROOT / relative, target)


def build(output):
    output = output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="extension-review-", dir=output.parent) as temp:
        temp = Path(temp)
        stage = temp / NAME
        stage.mkdir()
        tar = temp / "frozen.tar"
        subprocess.run(["git", "archive", "--format=tar", f"--output={tar}", EXTENSION],
                       cwd=ROOT, check=True)
        with tarfile.open(tar) as snapshot:
            snapshot.extractall(stage, filter="data")

        ledger = stage / RESULTS / "checksums.sha256"
        frozen_runtime = [Path(line.split(maxsplit=1)[1]) for line in ledger.read_text().splitlines()
                          if line.split(maxsplit=1)[1].startswith("data/")]
        evidence = frozen_runtime + [
            DATA / "provenance.json", DATA / "verified_admission.json",
            DATA / "hd/specificity/primary.tsv", "data/spec/primary.groups.tsv",
            "data/stats/cube.zarr/groups.parquet", "data/stats/qc/global_target.json",
            "data/raw/metadata/gene_annotations.parquet",
        ]
        evidence += [DATA / trait / name for trait in TRAITS for name in
                     ("influence.primary.tsv", "spearman.tsv", "gp_labels.tsv")]
        evidence += [Path("logs/gwas-extension") / f"{trait}.{job}.qc.json"
                     for trait in TRAITS for job in ("admission", "magma", "robustness", "gp")]
        evidence += [Path("logs/gwas-extension") / f"{job}.qc.json"
                     for job in ("atlas_inputs", "provenance", "collect", "publication", "report")]
        for file in evidence:
            copy(file, stage)
        for name in ("AUDIT.md", "START_HERE.md", "audit.py", "build_package.py",
                     "requirements.txt", "six_phenotypes.qmd", "verify_files.py"):
            copy(FREEZE / name, stage)
        shutil.copyfile(stage / FREEZE / "START_HERE.md", stage / "START_HERE.md")

        review = stage / "review"
        verify(stage, review / "tables")
        source = review / "six_phenotypes.qmd"
        shutil.copyfile(stage / FREEZE / source.name, source)
        subprocess.run(["quarto", "render", source.name, "--to", "typst"], cwd=review, check=True)
        source.unlink()

        files = sorted(path for path in stage.rglob("*") if path.is_file())
        package_ledger = stage / "PACKAGE_SHA256.txt"
        package_ledger.write_text("".join(f"{sha256(p)}  {p.relative_to(stage).as_posix()}\n" for p in files))
        archive = temp / output.name
        with ZipFile(archive, "w", compression=ZIP_DEFLATED, compresslevel=6) as bundled:
            for file in [*files, package_ledger]:
                bundled.write(file, arcname=file.relative_to(temp).as_posix())
        archive.replace(output)
        print(f"Packaged {len(files) + 1} files in {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    build(parser.parse_args().output)
