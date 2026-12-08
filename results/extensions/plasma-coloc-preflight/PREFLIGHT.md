# AD molecular preflight and access audit

Production fitting remains held. The 64 frozen eligible windows mapped uniquely by reciprocal lift. All 11 APOE/MHC holds were excluded from the query lists. The 64 windows merge to 23 GRCh38 reference intervals. No molecular association model was run.

## Source coverage

| Source | Cohort size | Metadata-eligible candidate slots | Loci with regional payload |
| --- | ---: | ---: | ---: |
| bellenguez | 487,511 | 64 | 64 |
| blueprint | 191 | 64 | 0 |
| alasoo | 84 | 64 | 1 |
| miga_mfg | 63 | 64 | 0 |
| miga_stg | 55 | 64 | 0 |
| miga_tha | 53 | 64 | 0 |
| miga_svz | 45 | 64 | 0 |
| ukb_ppp | 34,557 | 14 | 0 |
| decode | 35,559 | 16 | 0 |

Metadata eligibility indicates a pinned gene query or eligible reviewed assay. It is distinct from a molecular association, assay performance, or variant coverage. The 64 × 8 molecular source grid is fully listed, with unavailable variant counts left blank. There are 1 completed molecular regional files and zero production-ready pairs. UKB-PPP and deCODE have 9 matched candidate genes in common at the annotation level. Primary assays were chosen by the frozen lexical assay-ID rule, with the additional eligible deCODE assay retained for sensitivity.

- **eQTL Catalogue.** Both release-7 Tabix indexes were obtained, checksummed and parsed. The BLUEPRINT BGZF header also matched the published format. Indexed GETs were intermittent and the complete 64-locus retrieval failed from this workspace. The 191 BLUEPRINT and 84 Alasoo samples do not yet have certified source-subset ancestry, effect SD scales, and publisher-defined independent cis leads for these pairs. [eQTL Catalogue access](https://www.ebi.ac.uk/eqtl/Data_access/)
- **MiGA.** The open publisher entry names MFG, STG, THA and SVZ nominal EUR files with N of 63, 55, 53 and 45 samples. Cohorts overlap across regions. There is no published coordinate index for these specific files. Full-file transfer was outside the requested scope. [MiGA release](https://zenodo.org/records/4118605) · [Authors’ sample counts](https://github.com/RajLabMSSM/MiGA_public_release)
- **UKB-PPP.** The public Synapse folder metadata enumerate 2,940 versioned Discovery EUR objects. Publisher ST3 and the inventory identify 14 primary reviewed targets among the eligible genes. Anonymous AWS returned 403 and Synapse file-handle access reported READ only. A regional export under the provider’s access terms and an overlap determination with Bellenguez are still required. [UKB-PPP data registry](https://registry.opendata.aws/ukbppp/) · [Study](https://doi.org/10.1038/s41586-023-06592-6)
- **deCODE.** Ferkingstad ST01 identifies 16 primary eligible target aptamers. The portal requires a publisher token for file access, and the underlying region-serving format and accession paths were not verified. Icelandic signed LD and AD cohort overlap are unresolved. [Study and supplement](https://doi.org/10.1038/s41588-021-00978-w) · [Portal](https://download.decode.is/form/folder/proteomics)

## Harmonization and LD

The checksum-pinned local AD file yielded 132,483 distinct ALT-oriented usable SNPs across all 64 intervals. The audit recorded 372 technical exclusions after the prespecified biallelic, frequency and palindromic filters (0.28%). Every retained REF matched the scoped hg38 reference. AD source SNP sample sizes varied within every planned window. The pairwise conditional N gate must therefore be reapplied on the eventual matched and conditioned axis.

All 503 frozen reference samples matched the IGSR phase-3 European panel. A total of 130,405 AD SNPs (98.43%) had an orientable GRCh37 BIM row after assembly conversion. This is an AD–LD metadata check. No paired molecular signed LD matrix was available. The EUR panel remains provisional for compatible EUR pairs and cannot establish strong Icelandic confirmation. Real nominal pairs underwent genomic-key, ALT-frequency and reference-LD coverage checks in 1 windows. 1 met the preliminary 100-SNP and 80%-coverage gates. The independent-lead and conditional gates remain pending. [IGSR phase 3](https://www.internationalgenome.org/category/phase-3/)

Synthetic checks passed for allele orientation, duplicate handling, reviewed single-gene assay selection, shared-lead coverage, direct conditional-regression equivalence, singular LD rejection, and discrimination of shared versus distinct signals. The Python fixtures also verified Tabix virtual offsets and regional reference coordinates. The frozen posterior priors, thresholds, ancestry and coverage rules are listed in the intake config. Source-specific independence leads, effect scales, participant overlap and candidate-pair LD coverage still need evidence before production.

[Source ledger](source_access.tsv) · [All per-gene coverage](coverage.tsv) · [Pinned assays](assays.tsv) · [AD variant coverage](ad_coverage.tsv) · [Paired harmonization](paired_harmonization.tsv) · [Synthetic controls](synthetic.qc.json) · [Provenance](preflight.qc.json)
