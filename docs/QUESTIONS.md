# Questions for human review

## M2 stop on the mandatory seismic archive

The publisher record and its checksum ledger are reachable. A full
download and bounded range requests to both official Zenodo file routes
returned zero bytes in this session. The independent range requests
timed out after 35 or 45 seconds. The archive is required to identify
and verify the LDL control. M2 remains incomplete. Production atlas
processing and G1 have not started.

The official archive is `all_data.zip` (6,256,534,587 bytes, MD5
`cbb0b82b2ef0dfa4d7ebdfeed3930a28`). Can the publisher archive be
acquired from another connection or provided with this checksum?
The executable download helper uses the exact registered URLs and
expected checksums, verifies retained files, and resumes partial files.
See [ACCESS_LOG.md](ACCESS_LOG.md).

## Items pending after access is restored

- Verify the remaining 25 tissue files, the full droplet count, atlas-wide
  corrected nnz, feature coverage, and exact assay and positive-control
  labels against the H5ADs. The previous GENCODE and library-size decisions
  are recorded in [DECISIONS.md](DECISIONS.md).
- Complete biological GWAS checksum and gzip validation and per-variant
  sample-size QC. Refetched metadata checksums still differ from the
  sidecar ledgers. The biological payload expectations agree.
- Before M4, confirm the MAGMA input convention for the original ALS
  file. Its publisher supplies per-variant effective N, and the v1.10
  manual recommends per-SNP N but does not explicitly discuss this scale.
  See [INSPECTION.md](INSPECTION.md).
- Recheck the reproducible R stack-imbalance warning in the production
  G1 run. The package smoke test and the fixture comparison completed.
