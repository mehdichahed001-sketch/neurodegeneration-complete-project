# Reproduce the eligibility audit

The isolated workflow consumes the frozen result ledgers and the metadata snapshots staged under data/ad-molecular-gates/meta. Rerunning can add completed nominal regions to the new checkpoint. No model rule is present because the current evidence has no eligible pair.

~~~bash
export PATH="$PWD/data/runtime/py-atlas/bin:$PATH"
snakemake -s exploratory/ad-myeloid-plasma/gates/Snakefile --cores 2 --resources ebi_requests=1 --rerun-incomplete all
sha256sum -c results/ad-molecular-gates/checksums.sha256
~~~

To retry the two nominal sources after a connection failure, append --forcerun cached_regions. The source ETags and TBI hashes are part of each cache namespace under data/ad-molecular-gates/blocks. The prior complete ADAM10 eQTL payload is accepted only when its digest equals the frozen preflight manifest. New complete locus payloads are copied into this checkpoint, separate from preflight outputs. Temporary and validated cache files are local and excluded from Git.

The author workbooks are 41588_2022_1024_MOESM4_ESM.xlsx and 41588_2021_924_MOESM4_ESM.xlsx via the articles below. Current lead validation depends on Supplementary Tables 3–5 in the Bellenguez workbook. The Catalogue workbook supplies study population and dataset counts in Supplementary Tables 1–2. The regional eQTL credible-set metadata was attempted from the pinned r7 QTS000001/QTD000001 folder. A partial artifact cannot establish absence. To reproduce the Stage I comparison extract, run trace_ad_variants.py from the repository root using the known checksum-verified GWAS source.

Alternative data audit inputs are public Box directory metadata for INTERVAL and SCALLOP INF1, the Synapse Fenland folder metadata and a representative GWAS Catalog study record. The audit does not download those studies' association files. Cohort numbers in the output are study-level and not per-assay sample sizes. Exact metadata byte hashes are included in the QC tables. [Bellenguez publication](https://doi.org/10.1038/s41588-022-01024-z) · [eQTL Catalogue publication](https://doi.org/10.1038/s41588-021-00924-w) · [INTERVAL and SCALLOP publisher directory](https://www.phpc.cam.ac.uk/research/departmental-research-units/ceu/molecular-epidemiology/proteins) · [Fenland Synapse](https://www.synapse.org/Synapse:syn51761394)
