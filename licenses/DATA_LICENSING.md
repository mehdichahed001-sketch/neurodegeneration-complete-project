# Data provenance and redistribution

The submission carries first-party results, scientific code, and selected
archived model outputs that can be shared for this review. The software
license scope is recorded separately. The package manifest and restored
evidence ledger identify each shipped artifact. Input manifests give the
exact release IDs, filenames, builds and checksums. Preserve original
attribution and check provider terms before obtaining any input.
[Software notices](THIRD_PARTY_NOTICES.md) · [Original input manifest](../config/inputs.tsv) ·
[Extension admission manifest](../extensions/additional-gwas/admission_manifest.json) ·
[Restored evidence](../provenance/RESTORED-EVIDENCE.tsv)

| Material | Access and submission treatment |
| --- | --- |
| Tabula Sapiens 2.0 v1 | The Figshare release lists CC BY 4.0. Cite the Tabula Sapiens Consortium and DOI 10.6084/m9.figshare.27921984. The package includes project-derived specificity, tissue or group summaries, and the released donor-balanced outputs. H5ADs, individual cell rows and the full expression cube are obtained separately. |
| Human Protein Atlas brain aggregates | HPA copyrightable database content is CC BY 4.0 subject to its exceptions. The submission retains the attribution, aggregate model results and the frozen gene and label axes. Download the exact bulk atlas files as described in the aggregate intake guide. |
| Original and extension GWAS files | Catalog accessions GCST90027158, GCST009325, GCST90027164, GCST90001390 and GCST90565350 are pinned by filename and checksum. Catalog terms vary by accession. The UCL FTD record 10.5522/04/25600692.v1 explicitly lists CC0 1.0. Original and harmonized SNP-level payloads, staged p-value inputs, and per-variant score or harmonization files are excluded. Included MAGMA outputs are archived project gene-score, reference-derived gene-correlation and gene-property summaries. |
| Reference and annotation | Obtain the published 1000 Genomes EUR LD panel, NCBI37.3 gene positions, GENCODE v41, HGNC and PGS000902 separately under their terms. PLINK genotypes, raw LD inputs, reference payloads and PGS weights are excluded. Derived gene annotation, gene block assignments and block sensitivity results are included. |
| Controls | The frozen tables report T2D, LDL and the HPA schizophrenia benchmark. Obtain the exact source inputs from the pinned seismicGWAS installation, Zenodo 15582078 and the separately documented archive. The Zenodo payload, schizophrenia gene-score input and other provider control files are excluded. |
| Molecular eligibility | The submission includes the 64-candidate registry, source and assay inventories, harmonization and QC code, synthetic fixture code, and final gate decisions. It excludes provider workbooks, nominal eQTL regional chunks and indexes, local LD/cache blocks, protein-QTL association payloads, credentials, and materials that require controlled access or separate permission. The source tables identify the access failure or other hold for each affected slot. |
| Software and runtime | MAGMA binaries, installed Python/R/Conda environments, vendor libraries, local runtime caches, editor files and private workspace state are excluded. Use the checked-in environment definitions and source-specific installation instructions. |

Sources for the terms and attribution include the
[TS2 v1 record](https://figshare.com/articles/dataset/Tabula_Sapiens_v2/27921984/1),
[HPA license](https://www.proteinatlas.org/about/licence),
[GWAS Catalog terms](https://www.ebi.ac.uk/gwas/docs/faq/),
[UCL FTD rights record](https://api.datacite.org/dois/10.5522/04/25600692.v1),
[IGSR usage conditions](https://www.internationalgenome.org/IGSR_disclaimer/),
and [HGNC license](https://www.genenames.org/about/license/).

The Git checkout preserves the project’s historical branches, tags and author attribution. The [ref inventory](../provenance/FROZEN-REFS.tsv) lists the exact release objects. The access records document provider restrictions and molecular eligibility. [AD gate report](../results/extensions/plasma-coloc-eligibility/GATE_REPORT.md) · [Control provenance](../results/extensions/brain-vs-body-hpa-audit/control_provenance.tsv)
