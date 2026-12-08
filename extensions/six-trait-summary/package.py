"""Build and verify portable archives after the synthesis commit."""
import hashlib
from pathlib import Path, PurePosixPath
import subprocess
import tarfile
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

DEST = Path("data/deliverables")
RESULT = "results/integrated-synthesis/"
SCRIPTS = "submission/integrated/"
DESIGN = "exploratory/"
REVIEW_PREFIXES = (RESULT, "results/ad-molecular-gates/", "results/ad-molecular-preflight/",
                   "results/ad-myeloid-plasma/", "results/central-peripheral-audit/",
                   "results/scientific-enhancement-audit/", "results/central-peripheral/controls/",
                   "results/gp/", "results/influential/", "results/gwas-extension/",
                   DESIGN + "central-peripheral/", DESIGN + "gwas-extension/freeze/",
                   DESIGN + "scientific-enhancement/", "docs/")
REVIEW_FILES = {
    SCRIPTS + "INDEX.md", SCRIPTS + "REPRODUCIBILITY.md", "report/report.pdf", "AGENTS.md",
    "config/inputs.tsv", "results/associations.tsv.gz", "results/central-peripheral/effects.tsv",
    "results/central-peripheral/families.tsv", "results/central-peripheral/REPORT.md",
    DESIGN + "gwas-extension/admission_manifest.json",
}


def git(*args):
    return subprocess.check_output(["git", *args]).decode().strip()


def sha_file(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def write(archive, name, source):
    info = ZipInfo(name, (2026, 12, 7, 0, 0, 0))
    info.compress_type = ZIP_DEFLATED
    info.external_attr = 0o100644 << 16
    digest = hashlib.sha256()
    with archive.open(info, "w") as member:
        while block := source.read(1 << 20):
            member.write(block)
            digest.update(block)
    return digest.hexdigest()


def packaged_inputs():
    ledger_inputs = {line.split(maxsplit=1)[1]
                     for ledger in Path("results").glob("*/checksums.sha256")
                     for line in ledger.read_text().splitlines()}
    archived_magma = sorted(Path("data/central-peripheral/magma/families").glob("*.gsa.out"))
    assert len(archived_magma) == 24
    return ledger_inputs | {p.as_posix() for p in archived_magma}


def make_zip(target, tree, extras, review=False):
    inventory = {}
    with ZipFile(target, "w", compression=ZIP_DEFLATED) as archive, tarfile.open(tree) as source:
        for entry in source:
            if not entry.isfile():
                assert entry.isdir(), f"Unsupported source tree entry {entry.name}"
                continue
            name = entry.name
            if review and name not in REVIEW_FILES and not name.startswith(REVIEW_PREFIXES):
                continue
            with source.extractfile(entry) as handle:
                inventory[name] = write(archive, name, handle)
        if not review:
            for name, path in sorted(extras.items()):
                if name not in inventory:
                    with path.open("rb") as handle:
                        inventory[name] = write(archive, name, handle)
        landing = ("# Integrated neurodegeneration submission\n\n"
                   "Open [the manuscript](results/integrated-synthesis/synthesis.pdf) or "
                   "[the package index](submission/integrated/INDEX.md).\n\n"
                   + ("This reviewer copy contains the manuscript, figures and core evidence. "
                      "The separate reproducibility archive adds the complete saved-output replay "
                      "and all Git refs.\n" if review else
                      "Use [the replay instructions](submission/integrated/REPRODUCIBILITY.md) "
                      "from this archive root.\n"))
        archive.writestr("START-HERE.md", landing)
        inventory["START-HERE.md"] = hashlib.sha256(landing.encode()).hexdigest()
        archive.writestr("PACKAGE-MANIFEST.sha256", "".join(f"{digest}  {name}\n" for name,digest in sorted(inventory.items())))
    verify_zip(target)
    return len(inventory)


def verify_zip(path):
    with ZipFile(path) as archive:
        rows = archive.read("PACKAGE-MANIFEST.sha256").decode().splitlines()
        assert set(archive.namelist()) == {
            "PACKAGE-MANIFEST.sha256", *(line.split(maxsplit=1)[1] for line in rows)
        }
        assert len(archive.namelist()) == len(rows) + 1
        for line in rows:
            digest, name = line.split(maxsplit=1)
            member = PurePosixPath(name)
            assert not member.is_absolute() and ".." not in member.parts
            with archive.open(name) as source:
                assert hashlib.file_digest(source, "sha256").hexdigest() == digest, name


def main():
    assert not git("status", "--porcelain", "--untracked-files=no"), "Commit tracked changes before packaging"
    freeze = git("rev-parse", "ad-molecular-audit-0177000^{commit}")
    assert freeze.startswith("75cdd32")
    assert git("rev-parse", "master").startswith("cb15d25")
    assert git("rev-parse", "extension-fc3de24^{commit}").startswith("6e27488")
    subprocess.run(["git", "merge-base", "--is-ancestor", freeze, "HEAD"], check=True)
    refs = {ref: sha for sha,ref in (line.split() for line in git("show-ref").splitlines())}
    DEST.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="integrated-package-") as work:
        tmp = Path(work)
        bundle, tree, ref_file = (tmp / name for name in ("project-history.bundle", "source.tar", "FROZEN-REFS.tsv"))
        subprocess.run(["git", "archive", "--output", str(tree), "HEAD"], check=True)
        subprocess.run(["git", "bundle", "create", str(bundle), "--all"], check=True)
        subprocess.run(["git", "bundle", "verify", str(bundle)], check=True, capture_output=True)
        bundle_refs = {ref: sha for sha,ref in (line.split() for line in git("bundle","list-heads", str(bundle)).splitlines())}
        assert all(bundle_refs.get(ref) == sha for ref,sha in refs.items())
        ref_file.write_text("ref\tobject_id\n" + "".join(f"{ref}\t{sha}\n" for ref,sha in sorted(bundle_refs.items())))
        extras = {name:Path(name) for name in packaged_inputs()}
        extras.update({bundle.name:bundle,ref_file.name:ref_file})
        targets = []
        for name, review in (("integrated-review.zip",True),("integrated-reproducibility.zip",False)):
            target = DEST / name
            temp_target = DEST / (name + ".tmp")
            members = make_zip(temp_target, tree, extras, review)
            temp_target.replace(target)
            targets.append(target)
            print(f"{target} ({members} verified members)")
        (DEST / "integrated-packages.sha256").write_text("".join(f"{sha_file(path)}  {path.name}\n" for path in targets))


if __name__ == "__main__":
    main()
