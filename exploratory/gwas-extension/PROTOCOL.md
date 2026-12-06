# Proposed exploratory GWAS extension protocol

Version 1, 6 December 2026. Anchor release **2e882f1**. The proposal is recorded
before extension gene scoring or enrichment and requires approval before
execution. Endpoint and file eligibility are determined from the accompanying
[intake audit](GWAS_AUDIT.md) and the gates below. Record an approval commit and
a checksummed input manifest before opening any extension results.

## Endpoints and inference

| Candidate | Frozen phenotype | Eligibility decision |
| --- | --- | --- |
| LBD GCST90001390 | Lewy body dementia case-control susceptibility | Candidate pending full intake, including the sample-size decision and LD gate. |
| Sporadic FTD UCL 25600692 v1 | Discovery case-control susceptibility after excluding known Mendelian carriers | Held pending study frequency, verification of effective sample size, and the coordinate-to-reference audit. |
| HD GCST90565350 | CAG-adjusted age at estimated Total Functional Capacity score 6 in European-ancestry HTT expansion carriers | Separate clinical modifier endpoint, pending full intake including the sample-size decision and LD gate. |
| Ataxias and 5q SMA | Separate molecularly defined subtypes, with susceptibility and within-disease modifiers specified separately | Held. Admission of a named dataset requires a dated, approved amendment before any scoring. |

A held endpoint contributes zero tests. Its status is reported as unavailable or
ineligible. All results are exploratory. Keep susceptibility and modifier
interpretation separate and report any known cohort overlap with the release
traits. Evaluate a trigger for locus dependence using fixed masks below. The
atlas has retina and peripheral tissues. It lacks brain and spinal cord,
including the cell populations most directly implicated in these disorders.
Peripheral signals support follow-up in a relevant CNS atlas. Null results are
bounded by tissue coverage, GWAS power, and the common SNP analysis.

## Variant eligibility and technical loss

1. Verify the release checksum, total and autosomal row counts, exact column
   semantics, phenotype, cohort, accession, ancestry and build. Pin the original
   and harmonized file identities and document retention between them. If a
   harmonized file omits or changes records, reconcile those changes against
   the original before applying the loss gate. Save raw files outside Git.
2. Apply autosomal biallelic SNV eligibility, study `min(EAF, 1 - EAF) > 0.01`,
   and INFO ≥0.8 when a suitable per-SNP INFO field exists. An absent INFO
   field is recorded along with publisher QC. Missing or unverified EAF
   prevents a gate pass. Accept a frequency-free file only after the publisher
   verifies that the exact public artifact was already restricted to the
   required study MAF threshold, documented and approved before scoring.
   EUR reference frequencies are a matching diagnostic. Require finite valid
   p in (0, 1], floor positive p below 1e-300, and log zero or invalid values,
   technical exclusions and ambiguous or conflicting duplicate records.
3. Prefer verified per-SNP N within the documented cohort bound. Without it,
   require release-specific justification for a constant input. For LBD the
   proposed constant is case-control effective N = 6,306 (nearest integer);
   for FTD it is 11,259, calculated as `4/(1/cases + 1/controls)`; for HD the
   proposed constant is 11,185 for the quantitative phenotype. These are
   conditional on confirmation that the counts apply to the public file and
   that variable per-SNP missingness or cohort coverage does not invalidate
   the constant. Record the N basis explicitly and hold the endpoint if it
   cannot be established.
4. Use the release's 1000 Genomes EUR GRCh37 panel, MAGMA 1.10, NCBI37.3 gene
   locations and 35 kb upstream / 10 kb downstream windows. For GRCh38 input,
   require a unique rsID and matching chromosome and allele pair. Resolve
   missing identifiers only with a pinned, unique build-aware map with
   reciprocal coordinate and allele verification. For GRCh37 FTD, require an
   unambiguous chromosome, position and allele match to a unique reference
   rsID. Repeated IDs, unresolved allele or strand ambiguity and cross-chromosome
   matches are technical losses. The annotation and locus masks use only
   verified GRCh37 positions. Cross-ancestry and Finnish founder endpoints
   would require separate justification and ancestry-matched LD under an
   approved amendment.
5. Count intentional variant eligibility exclusions separately. For technical
   SNP coverage report the denominators before mapping and before each
   technical transition, and the cumulative matched share of original
   independently eligible source variants. Gate at >20% technical SNP loss at
   any transition or cumulatively. Missing p, N, identifier or allele data
   among independently eligible variants count as losses. Unclassifiable
   source rows are reconciled before the gate can pass. Report chromosome,
   MAF-bin and genic support summaries to show whether missingness is
   concentrated. Use independent per-endpoint MAGMA QC. Variant loss or
   unverified N prevents downstream inference for that endpoint.

## Gene denominators and enrichment gates

Reuse the released TS2 cube, specificity matrices and filters. The primary
variant uses retained droplet cells, the frozen mitochondrial filter, ≥20
cells and ≥2 donors per label, and both original gene expression filters
(≥10 detected cells and mean log-expression ≥0.01). Keep the release
atlas annotations, retained populations, normalization and group definitions.

Verify G1, G2, the stage loss ledger and both positive controls against the
anchor release digests. Archive the original failed gene-loss audit with the
existing amendment and score exclusions. Reapply the [approved 10% technical
gene-loss rule](../../docs/GENE_LOSS_AMENDMENT.md) per stage and per retained
variant. The score-coverage denominator is every uniquely mapped, eligible
autosomal protein-coding Entrez ID before reading the extension scores
(15,095 in the released primary atlas). Report gene-annotation absence, no
preflight SNP support and score failures separately. Also check retention of
the 14,857 released primary common genes from their own denominator, applying
the same 10% cap to this comparison. A separate extension universe for each
endpoint and atlas variant is the set of eligible genes with usable scores.
The release's AD/PD/ALS universe and gate evidence stay pinned. Intentional
region exclusions are logged as sensitivity denominators. A >10% technical
loss, unresolved ambiguity, missing evidence or an empty denominator blocks
the affected enrichment.

## Prespecified analyses and reporting

- Track A uses continuous MAGMA gene z-scores and the release's primary
  one-sided OLS slope test with BH FDR 0.05 over the 147 primary cell types
  within each admitted endpoint. Report tested counts and any unestimable
  groups. Provide separate BH across all admitted primary tests as an
  exploratory multiplicity summary. Prespecify all admitted endpoints in the
  approval commit before opening results.
- Reuse paper defaults and fine groups as sensitivities. Require Track B to
  reproduce Track A on each endpoint before the vectorized robustness grid.
  Run the released MHC exclusion for all admitted endpoints, the released
  APOE exclusion for both case-control endpoints, and 24 leave-one-donor-out
  runs, no-testis, 3′ chemistry, Spearman and covariate-adjusted sensitivity.
  Report the fraction of LODO runs retaining FDR <0.05 for each primary hit
  and the relevant denominators. Keep the 1,000 within-chromosome shifts
  diagnostic and outside significance decisions.
- Prespecify a chromosome 17 inversion sensitivity for FTD (GRCh37 chr17
  43,000,000–46,000,000 inclusive) and a broad HTT-region sensitivity for HD
  (GRCh37 chr4 2,000,000–5,000,000 inclusive), in addition to the release
  MHC/APOE masks. Restrict masks to genes with annotated intervals
  overlapping the declared regions, as in the release. The HD primary
  interpretation emphasizes trans modifiers because the clinical genotyping
  can mismeasure CAG length in noncanonical alleles at HTT. A positive
  specificity slope reflects stronger gene-level association; it does not
  identify whether individual alleles accelerate or delay the milestone.
- Keep the one-sided MAGMA gene-property model with mean expression as the
  LD-aware complement. Compare it with Track A for concordance. Report
  β, SE, p, FDR, R², gene count, and influence for the significant
  associations or the three smallest primary p-values per endpoint if
  none pass. Record null findings explicitly. Publish tables with file,
  panel, config and code digests, exact scripts, logs and benchmark records.
