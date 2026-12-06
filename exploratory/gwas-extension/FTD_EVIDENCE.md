# Sporadic FTD release identity, frequency and sample size

Verified 6 December 2026 against Manzoni et al., the UCL versioned
deposit, the downloaded file, and MAGMA v1.10 documentation. This
is input provenance and eligibility QC.

## Release identity resolved

UCL version 1 DOI `10.5522/04/25600692.v1` cites paper DOI
`10.1016/j.ajhg.2024.05.017` and contains one CC0 file, Figshare
file ID `45643512`, named `SUM-STATS-Discovery-full.txt`. The file
has 345,185,729 bytes and observed MD5
`e260aff7d3795b36cbce3e647fe36518`, agreeing with the supplied and
repository-computed values. The deposit description gives whole-study
totals and does not label the exact cohort in that description. The
filename and the payload fingerprint identify pooled discovery.
[Versioned deposit API](https://api.figshare.com/v2/articles/25600692/versions/1) ·
[Study PDF, Results and Tables 1–2](https://discovery.ucl.ac.uk/id/eprint/10193780/1/PIIS0002929724001800.pdf)

| Published GRCh37 marker | File p | Discovery p in paper | Discovery plus replication p |
| --- | ---: | ---: | ---: |
| rs199443, 17:44819565 C/T | 1.030e-9 | 1.03e-9 | 2.50e-12 |
| rs6857, 19:45392254 C/T | 6.216e-10 | 6.2e-10 | 1.31e-12 |

Both keys were independently identified in the frozen GRCh37 BIM and
looked up by coordinate and alleles in the file. The MAPT row uses T as
A1 and OR 0.7956, consistent with the reciprocal effect for the paper's
C allele. The APOE row uses T and OR 1.27. All 6,341,525 data rows
are autosomal biallelic additive tests, and 6,280,184 match the EUR
BIM by the immutable coordinate/allele diagnostic. These checks
identify the discovery analysis and its representation.

## MAF provenance and admission

The authors explicitly report `MAF >1%` and HWE mid-p `>10^-4`
for the PLINK case-control association step. The paper also reports
removal of palindromic variants after HRC imputation. Independent
inspection found zero A/T or C/G allele pairs in the supplied file.
These checks support consistency with the published methods. The
deposit has no allele frequency or HWE fields and gives no
file-specific filter manifest. The paper's approximately 18 million
post-imputation overlapping discovery markers describe an earlier
stage than the public file's 6,341,525 additive tests. The
published information does not permit independent row-level MAF
verification or a count reconciliation at the MAF step. The initial freeze held FTD for artifact-level confirmation. The project
owner subsequently accepted documented upstream filtering for this
exact file in the [approved amendment](FTD_AMENDMENT.md). Per-SNP study
MAF remains unobserved, and panel frequencies are excluded as evidence
of study MAF.
[Study PDF, Variant-level QC and Association analyses](https://discovery.ucl.ac.uk/id/eprint/10193780/1/PIIS0002929724001800.pdf#page=6) ·
[Versioned deposit API](https://api.figshare.com/v2/articles/25600692/versions/1)

## Nominal N resolved for discovery

The study reports 3,756 cases and 11,233 controls for the analysis
pooling cohorts I and III on post-imputation overlapping markers.
Its two ancestry strata independently reconcile those counts
(2,359 + 1,397 cases and 8,371 + 2,862 controls). The public file
matches the discovery estimates. Its nominal study N is therefore
14,989. The 19,993 aggregate includes cohort II replication, and
11,259.23 is the imbalance-adjusted effective N for the discovery
case/control counts. The v1.10 manual specifies total N for the
constant case-control `N=` input and `ncol` when usable per-variant
N is available. Freeze `N=14989` as the documented constant
fallback for this precise discovery release if admitted. The
file cannot measure per-SNP missingness. Record that caveat in
any eventual run and review the fallback if release-specific
variable sample counts become available.
[Study PDF, Discovery cohort merge and population analysis](https://discovery.ucl.ac.uk/id/eprint/10193780/1/PIIS0002929724001800.pdf) ·
[MAGMA v1.10 manual, page 8](https://github.com/cadeleeuw/MAGMA/blob/main/documentation/manual_v1.10.pdf)
