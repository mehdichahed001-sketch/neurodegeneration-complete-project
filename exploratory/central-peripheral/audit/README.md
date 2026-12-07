# Reproduce the post-release audit

Run from the repository root with the frozen central–peripheral outputs, archived controls, the Lai Supplementary Data 1 workbook, the original R package object and both existing Python and R environments staged. The complete frozen reference map and source checksum counts are recorded in the audit QC. The supplement workbook checksum and access URL are documented in the frozen [control provenance](../SOURCES.md).

~~~bash
export PATH="$PWD/data/runtime/py-atlas/bin:$PWD/data/runtime/r-seismic/bin:$PATH"
export OPENBLAS_NUM_THREADS=1
snakemake -s exploratory/central-peripheral/audit/Snakefile --cores 1 --rerun-incomplete all
sha256sum -c results/central-peripheral-audit/checksums.sha256
~~~

The audit matches each published effect, family, gene axis and covariate artifact to the frozen MAGMA files. It recomputes BH within each family and verifies that required gates passed before the corresponding raw run. The analysis exports one [evidence atlas](../../../results/central-peripheral-audit/evidence_atlas.tsv) keyed by endpoint, atlas and exact label. The previously released evidence matrix retains its separate frozen file and all values. The new atlas uses the fields aggregate_primary and aggregate_rank for the two new evidence dimensions. Blank legacy fields in brain rows mean that the historical TS2 analysis did not cover those rows. There are no new tests of association.

The [AD molecular design](../../ad-myeloid-plasma/PROTOCOL.md) and [frozen candidate registry](../../../results/ad-myeloid-plasma/candidates.tsv) use archived expression and gene-level AD statistics, without retrieving molecular summary statistics. The registry manifest contains the design commits, annotated label order, counts and exact input and output hashes. See the [selection decisions](../../../results/ad-myeloid-plasma/selection_decisions.tsv) for all starting genes, including holds and exclusions.
