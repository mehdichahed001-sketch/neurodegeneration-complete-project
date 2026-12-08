# Decisions

- M0 selected versioned HGNC mapping for human Ensembl-to-Entrez IDs. The
  seismicGWAS translator can aggregate mappings, while the TS2 universe
  requires unique links and auditable losses in both directions.

## M2 scientific review amendments

- The consortium identifies the droplet alignment reference as GENCODE v41
  Cell Ranger. Ear records `Gencode_v41`. Check every tissue's annotation.
  Use the official GENCODE v41 GRCh38 GTF for biotype, names, chromosomes,
  and source IDs. Use dated HGNC for Entrez and audit both mapping directions.
  Keep MAGMA reference coordinates in GRCh37.
- Stream verified DecontX data twice. Persist eligible cell IDs and corrected
  totals in the first pass. Freeze one global median before the second pass.
  Verify tissue feature coverage before introducing zeros for absent features.
- Use the installed seismicGWAS 1.0.0 function pinned to commit
  `1d29b5dea9f51132c246e6587d5eb7f4c2b769c2` as the comparator. Set
  `min_avg_exp_ct=0.01` explicitly. Compare numeric values, missingness,
  and named axes on identical inputs. Run scran separately on the G1 sample.
- Use the original GCST90027164 European file to preserve its per-variant
  `N_effective`. Inspect the three GWAS sample-size conventions separately.
  Verify biological payload checksums and gzip integrity independently of
  metadata sidecar checksums. Verify the EUR reference archive and members.
- The review authorizes M3 implementation and fixture tests during M2
  acquisition. Full-atlas processing requires verified mandatory atlas inputs
  and resolved scientific decisions. Stop at G1 for human review.

## Independent acquisition and preflight on 6 December

- The current authorization allows the full-atlas M3 workflow to proceed
  once its own 28 tissue files and annotation inputs are verified and the
  full atlas checks pass. The all-input checksum rule remains available.
  The seismic archive is still mandatory for obtaining LDL and finishing G2.
- Prepare the MAGMA case/control sum for AD and PD and the published
  per-variant effective N for the original European ALS file. Require
  valid sample-size fields on the complete, checksum-verified GWAS file.
  The MAGMA manual and the ALS publisher's methods support the selected
  inputs with the qualification recorded in [INSPECTION.md](INSPECTION.md).

## Trait-specific PD coverage hold

- The 6 December recovery authorization limits the PD coverage stop to
  PD. Independent input acquisition, atlas verification and AD and
  European ALS input preflight can proceed. Production G1, G2 and the
  common-gene-universe requirements still govern enrichment.
- Keep the harmonised GCST009325 payload, the EUR LD panel and all
  SNP association fields fixed. Use the full payload row count as
  the denominator. Report harmonization losses, then direct rsID
  overlap, unique MAGMA reference synonym matches, and additional
  coordinate-and-allele matches. The diagnostic uses the prepared
  rows for all three match stages and counts the original harmonization
  exclusions as losses. An LD target can be assigned once.
- For the coordinate diagnostic, use checksum-pinned UCSC hg38→hg19
  and hg19→hg38 chains. Restrict this rescue attempt to autosomal,
  biallelic SNVs with a valid position. Require a unique forward
  lift and a unique reverse lift back to the original base and
  strand. Compare unordered nucleotide pairs after applying the
  mapped strand. Require one unique reference record at the lifted
  base with that pair. Reject target collisions and all unresolved
  ambiguity. Use exact rsID hits as positive controls for this check.
- Keep the diagnostic separate from the MAGMA input. Keep PD blocked
  if loss exceeds 20% using the original denominator. Any later use of
  a remapped identifier requires review of the diagnostic and a
  documented workflow change before analysis.

## Proposed common-variant GWAS diagnostic

Use a strict GWAS-reported MAF greater than 0.01 for all three selected
trait payloads. This threshold has published precedent for MAGMA SNP-wise
mean tests in PD. It changes the target SNP universe and can omit genuine
low-frequency signals, so this diagnostic requires review before any
definitive PD MAGMA run. [Prioritizing Parkinson's disease risk genes in GWAS loci](https://doi.org/10.1038/s41531-025-00933-0)

Establish eligibility before inspecting reference matches. Require a
valid chromosome, positive base position and two distinct nucleotide
sequence alleles. Remove every occurrence of a repeated build-specific
chromosome/position/unordered allele pair. Audit repeated rsIDs separately
and retain each independently eligible distinct variant in the denominator
when an rsID is shared or missing. Exclude missing or invalid GWAS
frequencies and require effect allele frequency strictly between 0.01
and 0.99. Require valid summary p and sample size and INFO >= 0.8 where
available. A reported zero p is eligible only with finite nonzero beta
and finite positive standard error, as in the existing harmonization.
Tabulate each exclusion and all remaining losses on the original and
eligible denominators. Use the same rules for AD, PD and European ALS.

For the common-variant coverage estimate, require one unique exact rsID
in both release and EUR BIM on the same chromosome. Keep the
20% unmatched threshold among every independently eligible common
variant. Stratify exact coverage by chromosome and prespecified p-value
bins. Audit the 90 published Nalls lead signals by exact rsID, with counts
for release presence, frequency eligibility, reference overlap and
p < 5e-8 in the public release. Keep the sentinel set fixed regardless
of the coverage result.

For gene-level SNP coverage use the fixed GRCh37 EUR BIM and NCBI37.3
gene intervals, extended 35 kb upstream and 10 kb downstream by strand.
Report full reference counts, all-frequency eligible exact counts and
common eligible exact counts for each gene. These are positional
coverage counts. The positional per-gene denominator for unmatched
GRCh38 rows is unavailable. Diagnostic output paths are distinct from
the prepared GWAS inputs and gate stamps.

## Approval of the primary common-variant protocol

The human approved the 6 December common-variant protocol for PD and
directed use of the same SNP eligibility, exact matching and 20% loss
threshold for AD and European ALS. The dated amendment in
[analysis_plan.md](../analysis_plan.md) freezes the common primary input
and release-specific sample-size fields. The earlier 22.77% all-variant
PD failure stays archived. Production G1, trait QC and the verified
reference annotation are prerequisites for definitive gene analysis.
G1 and G2 remain prerequisites for disease enrichment.

## Production positive-control execution

G2 uses the approved primary specificity variant and a trait-specific
gene intersection for each precomputed control. Both intersections
start from the uniquely mapped protein-coding autosomal atlas genes
retained for primary specificity. The common disease gene universe is
assembled first from the three completed MAGMA runs. The positive
control test uses the pinned package's `get_ct_trait_associations`
linear model and its within-control BH correction.

If the prespecified pancreatic beta-cell label fails the group
eligibility check, use the bundle's lymphocyte-count control as the
second control alongside LDL. Require FDR < 0.05 for at least one
of the exact eligible `b cell` and `t cell` labels. The fallback
depends on group eligibility. A failed T2D test in an eligible beta-cell
group remains a gate failure. Store the numeric control evidence
before writing the separate G2 pass stamp.

## Independent MAGMA and gene attrition review

Following the full-atlas specificity stop, the human authorized the
GWAS-only MAGMA model to run on each trait that passes its own checks.
The original atlas QC results and G1 pass remain the production record.
Specificity production, G2 and enrichment still follow their existing
gates. The variant audits use the frozen cell and expression filters and
produce counts for review of the [approved gene-loss denominators](GENE_LOSS_AMENDMENT.md).
