# Portable extension package · `fc3de24`

1. Read the [six-phenotype summary](review/six_phenotypes.pdf) and the [audit and corrections](exploratory/gwas-extension/freeze/AUDIT.md).
2. Open the [frozen extension report](results/gwas-extension/extension_report.pdf) and [anchor report](report/report.pdf). The audit corrects the primary donor count and qualifies the HD phenotype and provenance fields in the frozen extension PDF. Both original PDFs are supplied byte for byte.
3. Use [the six-phenotype TSV](review/tables/six_phenotypes.tsv) for exact values. The review directory includes the full family census, HD locus and donor-omission tables, leading influence diagnostics, and an audit QC record. The original association and MAGMA gene-property tables remain under `results/`. The original inputs manifest, protocol, FTD amendment and analysis workflow are included.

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
