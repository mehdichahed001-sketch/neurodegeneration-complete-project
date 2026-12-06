# Public GWAS intake audit

6 December 2026. The comparison panel is the reference released at `2e882f1`.
MD5 of `ref/g1000_eur.bim` is `48fbc06e2ec736fbcc58989cb1727322`. This
audit records access, phenotype, sample and variant metadata and reference
overlap. Every endpoint remains gated. No gene scores or cell-type tests
were run.

## Named public releases

| Release | Published phenotype and ancestry | N and MAF evidence | LD assessment |
| --- | --- | --- | --- |
| LBD `GCST90001390` | Chia et al. WGS case-control Lewy body dementia with aged neurologically healthy controls, European. GRCh38. | 2,591 cases and 4,027 controls (6,618 total). EAF in the release, with both original and harmonized EAF columns. The paper used MAF >1% in cases for its common-variant GWAS. Neither inspected LBD header contains per-SNP N or INFO. | EUR ancestry agrees with the panel. GRCh38 requires a verified identifier and allele match to the GRCh37 BIM. |
| Sporadic FTD `25600692.v1` | Manzoni et al. sporadic FTD discovery, excluding known Mendelian variants and pathogenic C9orf72 expansions. Central/Nordic and Mediterranean genetic ancestry subgroups of European ancestry. GRCh37/hg19. | 3,756 cases and 11,233 controls in discovery (14,989 total). The paper applies MAF >1% and HWE mid-p >1e-4. The file has no frequency, per-SNP N, or INFO field. | EUR reference is plausible, with substructure and imputation differences. The file uses coordinate/allele markers and requires matching at the GRCh37 sequence level. |
| HD `GCST90565350` | GeM-HD European clinical modifier GWAS. Age at estimated Total Functional Capacity score 6 in HTT-expansion carriers, standardized for CAG and sex. Genetically determined European ancestry. GRCh38, TOPMed-imputed. | 11,185 participants, quantitative endpoint. EAF is available; depositor metadata lists lower MAF limit 0.001 and the study presents both >0.1% and >1% analyses. Neither inspected HD header contains per-SNP N or INFO. | EUR ancestry agrees with the panel despite the all-population imputation panel. GRCh38 requires verified IDs and allele pairs. The separate motor-onset and cross-ancestry files describe other endpoints. |

Sources for the cohorts and methods are [Chia et al.](https://pubmed.ncbi.nlm.nih.gov/33589841/),
[Chia full methods](https://research-information.bris.ac.uk/files/267351440/LBD_manuscript_revised.pdf),
[Manzoni et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11267522/), and
[GeM-HD full methods and data availability](https://orca.cardiff.ac.uk/id/eprint/178833/1/Gem_HD_NG-A66156R2_%20Complete.pdf).

The LBD original file has a `variant_id` column carrying rsIDs in the checked
records. The HD original header supplies coordinates and alleles, and the
harmonized file adds an `rsid` column. An rsID column alone does not
establish genome-wide coverage.

The UCL file is specifically the discovery GWAS. The study's discovery and
replication combined totals of 4,685 cases and 15,308 controls describe a larger
set than the public file. Its observed header is
`CHR BP SNP PVALUE A1 OR SE T`. The observed marker encoding is
`CHR:BP:ALLELE:ALLELE`, and `T` contains the additive test label in verified
records. The reported HRC imputation filter used Rsq 0.3. The exact UCL file matches the published discovery estimates at two
independent loci. Its nominal cohort N is 14,989. The published MAF >1%
method is documented and artifact-level frequency confirmation remains
pending. The cohort totals for all three files are release-level counts.
See the [FTD evidence and N justification](FTD_EVIDENCE.md).

| Study | Source file | Publisher MD5 | Access |
| --- | --- | --- | --- |
| LBD original | `GCST90001390_buildGRCh38.tsv.gz` | `e36c385c380de655fc23f86228a3490f` | [Open GWAS Catalog directory, original metadata and checksum](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90001001-GCST90002000/GCST90001390/) |
| LBD harmonized | `33589841-GCST90001390-EFO_0006792.h.tsv.gz` | `e04988c46ee51f7a32c7e50e9978f782` | [Open file, harmonized metadata and checksum](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90001001-GCST90002000/GCST90001390/harmonised/) |
| FTD discovery | `SUM-STATS-Discovery-full.txt` (345,185,729 bytes) | `e260aff7d3795b36cbce3e647fe36518` | [Open CC0 deposit](https://doi.org/10.5522/04/25600692.v1) · [Direct file](https://ndownloader.figshare.com/files/45643512) · [Deposit metadata](https://api.figshare.com/v2/articles/25600692) |
| HD original | `GCST90565350.tsv` | `895b0d13f03654964f1728345df6e039` | [Open GWAS Catalog directory, original metadata and checksum](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90565001-GCST90566000/GCST90565350/) |
| HD harmonized | `GCST90565350.h.tsv.gz` | `8a7aa92cda2b185df9c8e43cdec7cc0d` | [Open file, harmonized metadata and checksum](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90565001-GCST90566000/GCST90565350/harmonised/) |

## Initial reference matching checks

| Release | Scope and denominator | Unique exact reference matches |
| --- | --- | --- |
| LBD | First 100,000 harmonized data rows. 93,468 autosomal biallelic SNV rows with study MAF >1%. | 91,398 (97.79%) |
| FTD | Complete released file, 6,341,525 autosomal biallelic SNV rows, with study MAF unavailable. | 6,280,184 (99.03%). |
| HD | First 100,000 harmonized data rows. 55,815 autosomal biallelic SNV rows with study MAF >1%. | 54,373 (97.42%) |

The UCL file's byte length and locally computed MD5 match the deposit. The
EBI directories, original and harmonized headers, sidecar metadata and published
digests were accessible. The initial audit ended before the EBI transfers completed.
The EBI overlap counts are ordered-prefix checks from the harmonized files.
They cannot establish full-release SNP coverage, completeness of harmonization,
or the input gate. The complete harmonized-file verification is recorded below. The FTD overlap uses the GRCh37 coordinate/allele keys across
the complete file and cannot certify the MAF-restricted denominator while
study EAF is absent from the public file.

The intake check keeps unique source keys, tests the p-value domain, and asks
for an exact unordered allele pair and a unique reference rsID. FTD adds
same-build coordinate matching; LBD and HD use same-chromosome rsID matching.
The exact-match diagnostic excludes complementary-only allele pairs. The
[intake script](inspect_ld.py) takes the source and the frozen BIM and emits
JSON counts. `--rows 100000` reproduces the prefix scope from the harmonized
files. See [observed counts and checksum status](intake.qc.json).

## Complete harmonized file verification

Both EBI transfers finished on 6 December 2026. The local byte lengths,
publisher MD5s and gzip integrity checks passed. Each file was then scanned
to EOF and compared with the checksummed EUR BIM and gene locations.

| File | Bytes | Rows | Autosomal biallelic SNVs | Eligible at study MAF >1% | Exact EUR LD matches | Technical loss in harmonized eligible rows |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| LBD | 391,918,252 | 7,654,310 | 7,248,250 | 7,126,421 | 6,969,721 | 2.20% |
| HD | 406,505,151 | 14,770,928 | 14,040,609 | 8,065,590 | 7,875,161 | 2.36% |

Both files had complete in-range study frequency values and no zero or invalid
p-values within the autosomal biallelic SNVs with usable positions. The
reference matching used unique same-chromosome rsIDs and exact unordered
allele pairs. The records provide counts by chromosome, study MAF and loss
reason, plus gene-window support. The technical loss check here applies to
the harmonized eligible denominators. [LBD full QC](lbd.full.qc.json) ·
[HD full QC](hd.full.qc.json)

The HD Catalog log counts 15,109,981 input records and 339,053 failed
harmonizations. The difference agrees with the verified file and all four
success code counts agree independently. If every missing row had been an
otherwise eligible technical loss, the combined loss would be at most
6.30%. The original HD file's checksum and the study MAF
eligibility of the omitted rows were outside this two-file verification.
The LBD legacy harmonized release retained records with failed harmonization
codes and its original-to-harmonized eligible row counts still require
reconciliation. These checks do not authorize gene scoring or enrichment.
[HD Catalog harmonization log](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90565001-GCST90566000/GCST90565350/harmonised/GCST90565350.running.log)

## Ataxias and spinal muscular atrophy

The search covered the NHGRI-EBI GWAS Catalog, FinnGen endpoints and public study
deposits or supplements for hereditary and cerebellar ataxia, SCA1/2/3/6,
Friedreich ataxia, RFC1/CANVAS and 5q SMA. No phenotype-matched public
genome-wide payload eligible for this protocol was identified.

| Candidate | Cohort, MAF and access evidence | Decision |
| --- | --- | --- |
| SCA3/Machado–Joseph age at onset | Akçimen et al. analyzed CAG-adjusted age at onset in 700 affected participants after QC, from cohorts in Portugal, Brazil, North America, Germany and Australia. The paper reports GRCh37, HRC imputation, genotyped marker MAF >5%, and a post-imputation rule described as allele count 30 (MAF >2%) with quality >0.3. Open supplement reports 204 suggestive variants. A complete public genome-wide file and the ancestry composition needed to justify EUR LD were unverified. | Hold. A modifier analysis would require the full release, sample-level ancestry summary and an appropriate LD panel. [Akçimen et al.](https://www.aging-us.com/article/102825/text) |
| SCA1/2/3/6 candidate modifiers | The cross-disorder polyglutamine study tested 22 selected SNPs. It provides targeted age-at-onset evidence. | Hold for a subtype-specific genome-wide payload with study MAF, N and an ancestry-compatible reference. [Bettencourt et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4914895/) |
| Friedreich ataxia and RFC1/CANVAS | Molecular definitions and cohort studies exist. The FA-COMS abstract describes modifier testing for onset, frataxin and severity. The RFC1 paper transfers a polygenic score rather than releasing an independently eligible genome-wide modifier GWAS. | Hold. No suitable full public payload was located, so per-variant MAF/N and LD overlap could not be audited. [Friedreich ataxia GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1281/) · [FA-COMS abstract book](https://www.curefa.org/wp-content/uploads/2024/03/2022_ICAR_AbstractBook-1.pdf) · [RFC1 polygenic score study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13686117/) |
| FinnGen R13 hereditary ataxia `G6_HERATAXIA` | Broad ICD-10 G11 and historical equivalents. Risteys reports 466 coded cases after genotype QC, which is a registry count. FinnGen summary releases are free via its request form and document an alternate-allele frequency field. Endpoint control N and full variant-level MAF were not independently verified. | Hold. Multiple molecular subtypes are pooled, and Finnish founder LD would need separate justification and matching. [Endpoint](https://r13.risteys.finngen.fi/endpoints/G6_HERATAXIA) · [Access and frequency documentation](https://www.finngen.fi/en/access_results) |
| 5q SMA and FinnGen proxies | Molecularly confirmed Brazilian cohort has 450 participants and targeted SMN1/SMN2 analyses. FinnGen R13 `G6_INFAMUSC` is a non-core infantile SMA billing-code phenotype, with 23 coded cases after genotype QC and basic statistics only. `G6_SPINAMUSCOTH` is an other/unspecified registry phenotype (G12.8/G12.9/G13 variants), with 311 cases after genotype QC on the R13 page. | Hold. No eligible full 5q SMA susceptibility or modifier file was found. Study-wide MAF, per-variant N and EUR LD compatibility are unverified for 5q SMA, and each proxy would require a separate phenotype and Finnish LD decision. [Molecular cohort](https://pubmed.ncbi.nlm.nih.gov/33062891/) · [Infantile code](https://r13.risteys.finngen.fi/endpoints/G6_INFAMUSC) · [Other and unspecified codes](https://risteys.finngen.fi/endpoints/G6_SPINAMUSCOTH) |

## Decision

LBD and HD passed the checks on their complete harmonized files. Remaining
source-to-harmonized checks and analysis gates are separate. FTD has
verified discovery identity and nominal N. The [approved amendment](FTD_AMENDMENT.md)
accepts published upstream MAF filtering for its checksum-pinned artifact. Ataxias and 5q SMA remain gated pending a named eligible dataset.
Ancestry metadata establish a plausible LD population for the three named
files. The frozen threshold is applied only to independently eligible variants
over the complete release, after resolving harmonization and identifiers.

See the [frozen pre-analysis protocol](PROTOCOL.md) for the exact gates,
denominators, models and reporting rules.
