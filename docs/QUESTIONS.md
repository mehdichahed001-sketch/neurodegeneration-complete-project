# Questions for human review

## M2 stop conditions

- The verified Figshare Ear H5AD lacks the gene-type column expected by
  M2 and the per-tissue stats contract. Decide whether to use a versioned
  GENCODE v41 gene annotation keyed by the atlas Ensembl IDs, or to obtain
  a publisher-provided annotation for those same genes.
- The brief calls for computing the global normalization target from
  `obs` totals while normalizing the DecontX counts. In the Ear file's
  32 sampled cells, `obs.total_counts` exactly matched raw-library totals
  and differed from all DecontX totals. Decide which count scale defines
  the target before resolving the config. A corrected-library target
  would require corrected totals from the publisher or a measured pass
  over the corrected counts.

The EUR download was paused with its partial file retained. The full atlas
cell count and gene losses remain unmeasured. M3 was not started.

## Other review items

- The harmonised ALS header has no sample-size column. The original
  GRCh37 European file has variant-specific `N_effective` in its header.
  Determine whether to join this field by rsID after checking coverage
  and uniqueness, or use the aggregate fallback in the brief. The European
  accession remains GCST90027164.
- The three GWAS YAML sidecars have MD5 values that differ from their sidecar
  entries in the directory ledgers. Each YAML names the same expected data
  payload MD5 as its directory ledger. The full payload checks are pending.
- R 4.5.3 reported a stack-imbalance warning while loading
  SingleCellExperiment 1.32.0. The bundled example reproduced the recorded
  numbers. Recheck the warning in the G1 comparator environment.
