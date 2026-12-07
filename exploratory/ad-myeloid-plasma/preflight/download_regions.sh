#!/usr/bin/env bash
set -euo pipefail

meta=data/ad-molecular-preflight/meta
mkdir -p "$meta"
download_index() {
  local study="$1" dataset="$2" checksum="$3" path
  path="$meta/$dataset.all.tsv.gz.tbi"
  if ! printf '%s  %s\n' "$checksum" "$path" | sha256sum --check --status; then
    curl --fail --silent --show-error --connect-timeout 10 --max-time 120 \
      --max-filesize 3000000 --output "$path.part" \
      "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/$study/$dataset/$dataset.all.tsv.gz.tbi"
    printf '%s  %s\n' "$checksum" "$path.part" | sha256sum --check
    mv "$path.part" "$path"
  fi
}
download_index QTS000002 QTD000021 9e1da70c6e0c2a51459bcde4284a71f8a0cef040a3ec739ddcabeeece145cfcd
download_index QTS000001 QTD000001 ae3540bda2377b00c2f47d2aef35cb57bdca06d54ebcb774ec566aeef37e1439

export PATH="$PWD/data/runtime/py-atlas/bin:$PATH"
snakemake -s exploratory/ad-myeloid-plasma/preflight/Snakefile --cores 1 --resources ebi_requests=1 \
  all --rerun-incomplete --forcerun catalogue_regions
