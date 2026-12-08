# Portable extension package · `fc3de24`

The original portable archive documented the extension at `fc3de24`. In this checkout, the [five-page primary report](../../../report/report.pdf) includes an extension appendix. The [supporting extension PDF](../../../results/extensions/additional-gwas/extension_report.pdf) gives the endpoint-specific results.

The [six-phenotype summary](../../../provenance/archived-extension-audit/six_phenotypes.pdf), [numerical table](../../../provenance/archived-extension-audit/tables/six_phenotypes.tsv) and [audit notes](AUDIT.md) explain the donor denominator and the HD phenotype. The verification commands below describe the original portable archive. For this checkout, use the [supporting analysis instructions](../../README.md).

## Verify offline

From the extracted package root, first verify the exact files in the distribution.

```bash
python exploratory/gwas-extension/freeze/verify_files.py
```

Python 3.11 or later is required for the verifier. It uses the standard library. The numeric audit uses the pinned review dependencies and the saved aggregate evidence included in the archive. To run it from a fresh Python environment:

```bash
python -m pip install -r exploratory/gwas-extension/freeze/requirements.txt
python exploratory/gwas-extension/freeze/audit.py --output review-replay
```

Compare the resulting TSVs with `review/tables/`. The package includes aggregate atlas groups, the saved HD primary specificity matrix, primary influence vectors, MAGMA gene scores and gene-correlation outputs, exact admission and coverage QC, and selected workflow logs. These support the 147-cell-type HD OLS and region-mask replay, recalculation of the seven reported primary influence fits, and the FDR audit across all six phenotypes. Reproducing the entire upstream workflow requires the original consortium and GWAS payloads, the LD reference, pinned software environments and the MAGMA binary. The archive does not redistribute those inputs or the binary.

The two freeze points are the extension `fc3de2484842da2ec26f2fd350a55c81d98bf9b9` and its anchor `2e882f1f4072cb839326e4d443b41cbbc8999097`. `PACKAGE_SHA256.txt` covers the exact copies and the supplemental review materials. `results/gwas-extension/checksums.sha256` is the original, narrower extension ledger.
