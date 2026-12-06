# Frozen exploratory GWAS extension protocol

Version 1.0, frozen by the project owner on 6 December 2026 before any
extension gene scoring or enrichment. Anchor release **2e882f1**. Record
a checksummed input manifest and an explicit admission list before scoring.
This freeze fixes the protocol and error-rate families. All validation and
admission gates remain in force. Changes require a dated amendment
recorded before viewing extension outcomes.

## Endpoints and inference

| Candidate | Frozen phenotype | Eligibility decision |
| --- | --- | --- |
| LBD GCST90001390 | Lewy body dementia case-control susceptibility | Candidate pending full intake, including the sample-size decision and LD gate. |
| Sporadic FTD UCL 25600692 v1 | Discovery case-control susceptibility after excluding known Mendelian carriers | Candidate under the [approved FTD frequency provenance amendment](FTD_AMENDMENT.md), pending remaining admission QC. |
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
   The [FTD amendment](FTD_AMENDMENT.md) accepts published filtering for
   the exact verified UCL file. EUR reference frequencies are a matching diagnostic. Require finite valid
   p in (0, 1], floor positive p below 1e-300, and log zero or invalid values,
   technical exclusions and ambiguous or conflicting duplicate records.
3. Use verified per-SNP study N when available. For these headers without
   per-SNP N, the MAGMA v1.10 `N=` fallback is the documented nominal study
   total for this precise endpoint, conditional on release identity and
   evidence for a common analyzed cohort. The constants are LBD 6,618
   (2,591 + 4,027), FTD 14,989 (3,756 + 11,233), and HD 11,185
   (quantitative endpoint). These are cohort totals. Document unobserved
   per-SNP missingness, and hold when there is evidence of materially
   variable study coverage or the nominal total cannot be tied to the
   payload. Case-control effective N values are provenance diagnostics.
   The pre-freeze draft suggested them as constant inputs. The version 1.10
   manual specifies cases plus controls for constant case-control N.
   [MAGMA manual, page 8](https://github.com/cadeleeuw/MAGMA/blob/main/documentation/manual_v1.10.pdf)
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

## Frozen multiple-testing families

All models use one-sided positive association tests where prescribed.
Use Benjamini–Hochberg at FDR 0.05 with the following fixed membership.

| Family | Membership and use |
| --- | --- |
| Primary seismic | One family per admitted endpoint, primary variant × primary analysis, with all 147 released primary cell types. This controls the primary endpoint-specific decision. |
| Sensitivity | One separate family per endpoint × specificity variant × sensitivity analysis, including one for each LODO run. It describes robustness and does not change the primary decision. |
| Primary MAGMA gene-property | One separate family across the 147 primary cell properties per endpoint, using the mean-expression-conditioned model. This is an LD-aware complement. |
| Cross-endpoint primary summary | One secondary BH calculation over all primary seismic tests of all endpoints admitted before scoring. Cases and modifiers keep their own endpoint labels. This summary does not replace the per-endpoint decision. |
| Circular-shift and influence | Circular-shift empirical p-values are diagnostic, outside the BH families above. Influence uses the fixed DFBETAS diagnostic and does not contribute tests to these families. |

Held endpoints contribute zero tests. Planned cell types that cannot
be estimated retain a family slot as p=1 for BH accounting only. Report
their estimates and raw p-values as missing, with the reason. A run with
an unresolved gate failure is reported as held instead. Preserve the
planned family sizes and list all unestimable cell types. Never pool
extension p-values with the frozen AD, PD and ALS release.

## Prespecified analyses and reporting

- Track A uses continuous MAGMA gene z-scores and the released seismic
  one-sided OLS slope test. Retain full tables including null results.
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
