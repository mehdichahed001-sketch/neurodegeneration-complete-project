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
