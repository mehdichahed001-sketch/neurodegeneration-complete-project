# AD molecular preflight

This workflow has no production model rule. The pinned intake configuration records the 64 eligible loci, cohort and model gates inherited from candidate freeze 80beae0. The result ledger includes the shared reference hashes, release IDs, source-by-gene coverage, assay mapping and synthetic evidence.

From the repository root with the pinned Python environment and the existing preflight metadata staged, run:

~~~bash
export PATH="$PWD/data/runtime/py-atlas/bin:$PATH"
export OPENBLAS_NUM_THREADS=1
snakemake -s exploratory/ad-myeloid-plasma/preflight/Snakefile --cores 2 --resources ebi_requests=1 --rerun-incomplete all
sha256sum -c results/ad-molecular-preflight/checksums.sha256
~~~

To retry public eQTL Catalogue access, use:

~~~bash
bash workflow/scripts/download_all.sh ad_molecular_regions
~~~

The staged metadata directory is data/ad-molecular-preflight/meta. The local snapshot hashes are in preflight.qc.json.

- EBI release metadata were read at commit 34c9328f9222750b227f9e09fb52e8d990476134. The two indexes use the exact nominal URLs in intake.yaml with .tbi appended. Their complete SHA256 hashes are pinned in the same file. The region reader refuses a bulk data response and requests only indexed BGZF chunks for eligible windows. The uploader BGZF blocks can contain other genes' lines because the file is coordinate-indexed. Only eligible exact gene IDs within their own windows are retained.
- The Synapse public listing uses POST /repo/v1/entity/children at repo-prod.prod.sagebase.org, parent syn51365303, includeTypes file, and cursor pagination. The exact Olink annotation is Sun 2023 Supplementary Table 3 in 41586_2023_6592_MOESM3_ESM.xlsx. The EUR discovery object ID and version for each matched assay are stored in assays.tsv.
- Ferkingstad 2021 annotation is ST01, worksheet xl/worksheets/sheet1.xml in 41588_2021_978_MOESM4_ESM.xlsx. The selected ZIP metadata members were extracted using publisher byte ranges. The portal download token was absent. Assay SeqId is pinned even where an underlying file ID cannot be established.
- Reviewed protein mappings use UniProtKB's REST search field set accession, reviewed, gene_primary, xref_geneid and xref_ensembl. The requested accessions came from the unchanged HGNC crosswalk for eligible genes. A protein qualified only with one exact reviewed UniProt-to-Entrez assignment. Only genes present in the frozen registry can enter this check.
- The IGSR phase-3 donor metadata are release/20130502/integrated_call_samples_v3.20130502.ALL.panel in the public 1000 Genomes S3 archive. The reference genotype files are the existing checksummed EUR MAGMA reference.

[Results and source-specific blockers](../../../results/ad-molecular-preflight/PREFLIGHT.md) · [EBI access](https://www.ebi.ac.uk/eqtl/Data_access/) · [Synapse Discovery EUR folder](https://www.synapse.org/Synapse:syn51365303) · [Sun source supplement](https://www.nature.com/articles/s41586-023-06592-6#Sec21) · [Ferkingstad source supplement](https://doi.org/10.1038/s41588-021-00978-w)
