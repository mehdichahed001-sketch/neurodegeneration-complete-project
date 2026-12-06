# M2 HUMAN REVIEW AND AUTHORIZED DECISIONS

M0 accepted provisionally: commit 3d34cab.
M1 accepted: commit 13136cc.
M2 partially complete: commit 7ecc08e.

Preserve these commits and AGENTS.md.
Record the following amendments in docs/DECISIONS.md,
docs/DEVIATIONS.md and the analysis plan before
examining any disease association results.

## 1. Gene annotation

Verify the exact TS2 droplet reference annotation.
Prefer GENCODE release 41 GRCh38 if confirmed.

Official source:
https://www.gencodegenes.org/human/release_41.html

Download and checksum the appropriate GTF.
Extract gene-level Ensembl IDs, biotypes,
chromosomes and gene names.

Use GENCODE for gene biotype and autosomal status.
Use the dated HGNC mapping for Entrez identifiers.

Audit identifier versions, ambiguous mappings,
duplicates and unmatched genes.

Do not infer biotype from gene names.
Do not mix GRCh38 and GRCh37 coordinates.

## 2. Atlas expression and normalization

Use verified DecontX-corrected counts as the
primary expression input.

Official documentation:
https://tabula-sapiens.sf.czbiohub.org/organs

Do not use obs.total_counts as the corrected
library size without validating its meaning.

Compute corrected library sizes directly from
the verified expression layer.

Use a two-pass streaming architecture:

Pass 1:
- Identify eligible droplet cells.
- Calculate cell-level QC.
- Calculate corrected library sizes across
  all measured genes before gene filtering.
- Save eligible cells and corrected totals.
- Calculate one global median library size.

Pass 2:
- Apply the frozen global normalization target.
- Normalize using corrected library sizes.
- Apply log2(x + 1).
- Accumulate the sufficient-statistics cube.

Freeze normalization before sensitivity runs.

Document library-size normalization as a
deviation from the paper's scran approach.
Compare with scran on a representative subset.

Verify gene coverage before zero-filling
features across tissue matrices.

## 3. Seismic source-code corrections

Inspect the pinned installed calc_specificity
implementation and record its Git commit.

Public reference:
https://github.com/ylaboratory/seismic/blob/master/R/calc_specificity.R

The public implementation divides sample
variances by n-1 in the relative-expression
denominator. Verify this in the installed source.

The expression filter uses the unweighted mean
of cell-type mean expressions, not the overall
cell-weighted expression mean.

Set min_avg_exp_ct explicitly to 0.01 to follow
the paper. The public function default is 0.1.

Update the streaming specification and tests.

Match package handling of zero variance,
missing values, gene filtering, group filtering
and matrix ordering.

Require numerical equivalence using identical
normalized input, cells, genes and parameters.

Do not claim equivalence based on correlation alone.

## 4. ALS GWAS

Use the original European-ancestry GWAS
corresponding to GCST90027164.

Reference:
https://doi.org/10.1038/s41588-021-00973-1

Acquire the original file containing N_effective.

Verify its definition and suitability for MAGMA
v1.10 against the documentation.

Prefer verified per-variant sample information.
Do not silently replace it with a constant.

If joining original and harmonised files,
validate variant identities and audit overlap,
duplicates and p-value agreement.

Never substitute the cross-ancestry dataset.

## 5. Checksum discrepancies

Re-download affected GWAS metadata sidecars.

Distinguish metadata checksums from the
expected biological payload checksums.

Verify complete GWAS payloads against
official published checksums.

Test gzip integrity and verify actual headers,
row counts, phenotype, ancestry and release.

A failed payload checksum blocks analysis.

Unresolved metadata discrepancies must be
documented and essential study metadata
independently confirmed before proceeding.

## 6. R package warning

Investigate the stack-imbalance warning.

Run the package example in a fresh R process.
Record sessionInfo(), package versions,
warnings and reproducibility evidence.

Do not suppress the warning or claim
that it has been resolved without evidence.

## 7. MAGMA input safeguards

Resume the partial EUR LD reference download.

Verify archive integrity and extracted files.

Check the required SNP-location input format.
If needed, convert the reference BIM into
SNP ID, chromosome and base-position columns.

Verify the sample-size convention separately
for AD, PD and ALS.

Log SNP losses by reason, distinguishing
invalid records from expected LD-panel
coverage limitations.

## 8. Execution authorization

Resume all mandatory M2 acquisitions now.
Reuse verified files and retained partial downloads.

Limit concurrency according to measured RAM,
physical storage and network availability.

While downloads proceed, implementation and
unit testing of M3 on verified small fixtures
are authorized.

Full-atlas M3 processing is authorized only
after the mandatory atlas inputs and scientific
decisions have been verified.

Do not bypass the M3 equivalence gate.
Do not perform disease enrichment analyses.

Prioritize mandatory work over optional datasets,
additional algorithms and new frameworks.

Return:
- Updated manifest and access log.
- Scientific decision amendments.
- Dataset verification status.
- GENCODE mapping statistics.
- Corrected library-size summaries.
- GWAS sample-size decisions.
- R warning investigation.
- Streaming implementation and unit tests.
- Numerical equivalence results, if completed.
- Git commits and unresolved blockers.

Stop at the end of M3 for human review.
