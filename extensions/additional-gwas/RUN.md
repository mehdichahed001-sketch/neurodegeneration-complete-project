# Reproduce the extension

Run from the repository root. The workflow reads the frozen release's
atlas, controls, LD panel and gene annotations. The root Snakefile and
its release outputs are independent of these targets.

The raw files and staging segments live under `data/raw/gwas-extension/`.
The source and harmonized files must match their publisher checksums.
Python analysis environments and the pinned seismicGWAS R package are
the same ones used by the release. Add both runtime environments to
`PATH` and expose the shared Python helpers and extension scripts.

```bash
export PATH="$PWD/data/runtime/py-atlas/bin:$PWD/data/runtime/r-seismic/bin:$PATH"
export PYTHONPATH="$PWD/src:$PWD/exploratory/gwas-extension"
export OPENBLAS_NUM_THREADS=1
for trait in lbd ftd hd; do
  python exploratory/gwas-extension/admission.py "$trait" \
      "data/gwas-extension/$trait/input.pval" \
      "logs/gwas-extension/$trait.admission.qc.json"
done
```

The admission audit logs row and variant attrition and produces a MAGMA
input only when the input gate passes. Execute each audit independently
so a held endpoint does not prevent recording the other admission decisions.
The one-time `freeze_manifest.py` command freezes all three completed
admission decisions and verifies the original G1/G2 and attrition evidence.
Use the committed manifest for a replay.

For an interrupted run, continue from the existing admission files and
Snakemake metadata. Include Quarto 1.11.9 with Typst support on `PATH` for
the report.

```bash
snakemake --snakefile exploratory/gwas-extension/Snakefile \
    --cores 6 --resources mem_mb=19000 --rerun-incomplete --keep-going all
```

Shared atlas preparation may also run as `atlas_preflight` while acquiring
input GWAS. The extension workflow verifies each admitted trait's immutable
SNP input before independent MAGMA scoring and requires its gene-coverage
gate before fitting any cell-type model. Track B requires agreement with
Track A for that endpoint. The aggregate release records separate primary
and secondary FDR families. The runtime tables retain raw statistics and
QC, including nulls, underneath the isolated `data/gwas-extension/`,
`logs/gwas-extension/` and `results/gwas-extension/` directories.

Run the repository and extension output checks from the root with the
same runtime paths.

```bash
python -m pytest -q tests exploratory/gwas-extension/test_release.py
Rscript -e 'testthat::test_dir("tests/testthat", stop_on_failure = TRUE)'
```

The extension's [report](../../results/extensions/additional-gwas/extension_report.pdf),
[full association table](../../results/extensions/additional-gwas/associations.tsv.gz),
and [gene-level hits](../../results/extensions/additional-gwas/bonferroni_genes.tsv)
accompany the admission manifest. After a circular-shift diagnostic was interrupted,
Snakemake resumed the three robustness jobs and aggregation. Checksums matched
before and after the restart for the admission manifest, MAGMA outputs and gate
records. The [release checksums](../../results/extensions/additional-gwas/checksums.sha256)
identify the saved inputs and outputs used for the report.
