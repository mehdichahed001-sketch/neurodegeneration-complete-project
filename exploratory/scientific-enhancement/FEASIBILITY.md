# Asset review and execution prerequisites

The design is tracked separately on `scientific-enhancement/design`, based on the audit commit `49150fc`. This review opened file headers, metadata and gene identifiers, checked exact label support, and checked the published LD block coordinates. It used no enhanced association or model fit. [Frozen models and thresholds](models.yaml) · [Protocol](PROTOCOL.md)

| Track | Assets inspected | Readiness and unresolved checks |
| --- | --- | --- |
| LD-block influence | Six MAGMA `.genes.out` files, four frozen primary specificity axes, the frozen association tables, and the unexpanded GRCh37 Entrez gene locations. | The official EUR hg19 catalog is staged and pinned. Assignment and deleted-fit equivalence are implementable using arrays already present. Baseline refits, direct deletion parity, and run-time memory use remain untested. |
| Conditional MAGMA | Six MAGMA `.genes.raw` files with correlation information, MAGMA 1.10 binary, frozen mean expression and label maps, and existing baseline Track C results. The six proposed labels occur exactly once on the 147-label frozen primary axis. | MAGMA's manual documents multiple comma-separated conditioners in `condition-hide`. The baseline used this modifier with a single conditioner. The binary's synthetic multi-condition check, exact baseline parity and covariate collinearity diagnostics remain pending. A failed VIF or MAGMA model gate can leave an individual contrast unestimable. |
| Donor-balanced seismic | The Zarr cube, its donor and gene sidecars, the mapped-atlas ledger, both control score files, frozen G1/G2 evidence and primary specificity. | Eligible from the existing aggregate expression counts. The direct reference check and the new donor-balanced T2D and LDL gate remain pending. T2D has two paired donors and LDL three, so the controls and some disease labels can be sensitive to individual donor contrasts. |

## Metadata findings

- `groups.parquet` has donor, tissue, cell type, assay, sex and cell count. The `S1`, `S2`, and `NZ` arrays are float64 with shape 2,606 × 61,806 and chunks 32 × 4,096. The primary labels retain 2,573 base rows, 954,287 cells and 23 donors. Each of the 147 labels has at least two donors with a target and rest arm. Seventeen labels have exactly two. The pancreatic beta-cell target has 37 cells from two donors and hepatocytes have 2,446 cells from three donors. Type I and II pneumocytes each have four donors.
- Both susceptibility and modifier GWAS outputs are already available. The anchor input property design lives in `data/gp/primary.tsv` and `data/gp/cell_type_labels.tsv`. Extension inputs use `data/gwas-extension/{trait}/gp_covar.tsv` and `gp_labels.tsv`. Score-stage sample sizes and LD remain the ones from each frozen MAGMA run.
- The LD catalog contains 1,703 intervals across 22 autosomes. The observed header is `chr start stop`. The source is tab-separated with whitespace around fields. There are no overlapping intervals within a chromosome. The gene-location file has unique Entrez keys and six tab-separated fields (ID, chromosome, start, stop, strand, symbol). There were zero missing or multiply assigned TSS records across the four unique primary gene universes. They occupy 1,528 blocks for the anchor, 1,527 for LBD, and 1,531 each for FTD and HD. `models.yaml` pins the upstream revision and byte digest. [Original LD block catalog and file](https://bitbucket.org/nygcresearch/ldetect-data/src/ac125e47bf7ff3e90be31f278a7b6a61daaba0dc/EUR/fourier_ls-all.bed)
- The local host has six available cores, about 23 GiB RAM and over 800 GiB free disk. The compressed cube is about 671 MiB. A gene-chunked pass through `S1` and `NZ` can reuse the existing cube without revisiting per-cell files. Adjacent genes remain LD-correlated in the OLS score. Published block boundaries and the aggregate donor method address different sources of sensitivity.

## Input integrity and implementation status

`inputs.sha256` covers the frozen outputs and gate evidence, model inputs, MAGMA binary, and staged block catalog. `cube-manifest.sha256` covers every cube payload file (excluding Snakemake's directory timestamp marker). Both lists contain repository-relative paths and can be verified with `sha256sum -c` from the root. The local MAGMA 1.10 manual used to inspect conditional syntax has SHA-256 `2528587cb151177ab693aacc274bb5c528974e3ceee77f4cb6b60e2e9b4d4ffe`. [MAGMA 1.10 manual](https://github.com/cadeleeuw/MAGMA/blob/main/documentation/manual_v1.10.pdf)

For another workspace, stage the official reference at the frozen path and verify its digest before running any code that uses it.

```bash
mkdir -p ref/scientific-enhancement
curl -fsSL 'https://api.bitbucket.org/2.0/repositories/nygcresearch/ldetect-data/src/ac125e47bf7ff3e90be31f278a7b6a61daaba0dc/EUR/fourier_ls-all.bed' \
  -o ref/scientific-enhancement/eur-grch37.ldetect.bed
sha256sum -c exploratory/scientific-enhancement/inputs.sha256
sha256sum -c exploratory/scientific-enhancement/cube-manifest.sha256
```

No required input was missing after staging the catalog. No enhancement Snakefile or data product has been generated. Implementation and the frozen protocol's smoke, equivalence and control checks are prerequisites for execution. Neither covariate estimability nor positive-control success can be established from the file inventory. A later run that fails a gate must record its diagnosis and stop the affected track before inference.
