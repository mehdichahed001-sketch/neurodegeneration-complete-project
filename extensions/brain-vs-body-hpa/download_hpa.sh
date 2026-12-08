#!/usr/bin/env bash
set -euo pipefail

dest=data/raw/central-peripheral
mkdir -p "$dest"
base=https://www.proteinatlas.org/download/tsv
for item in rna_single_nuclei_cell_type.tsv.zip rna_single_nuclei_cell_type_cell_types.tsv.zip; do
    curl --fail --location --retry 2 --silent --show-error "$base/$item" --output "$dest/$item.incoming"
done
(
    cd "$dest"
    sha256sum -c - <<'SUMS'
e3b09b5d8feab271eb4e82489f6d20d91ef515295bdbdd6ebb33983a4784be1c  rna_single_nuclei_cell_type.tsv.zip.incoming
cd481dc86dc055c6cc656ef643373369e6f1d5d0689c48acd1978200111c2796  rna_single_nuclei_cell_type_cell_types.tsv.zip.incoming
SUMS
)
for item in rna_single_nuclei_cell_type.tsv.zip rna_single_nuclei_cell_type_cell_types.tsv.zip; do
    mv "$dest/$item.incoming" "$dest/$item"
done

# Extract the exact already-acquired published control artifact.
python3 - <<'PY'
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

member = "all_data/processed_gwas/tm_gwas/zscore/Scz_new.genes.out"
with ZipFile("data/raw/zenodo/all_data.zip") as archive:
    contents = archive.read(member)
expected = "cfb22995bf3ae9fa178ec4fd4aadbf80d67c3b7042c35e62d2d931ad870b6273"
if sha256(contents).hexdigest() != expected:
    raise SystemExit("Archived schizophrenia control checksum differs.")
Path("data/raw/central-peripheral/Scz_new.genes.out").write_bytes(contents)
PY
