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
