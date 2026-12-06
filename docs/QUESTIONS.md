# Questions for human review

## M2 stop on the mandatory Zenodo archives

The latest 6 December retry returned HTTP 504 from the public download
routes for the seismic and 1000 Genomes EUR LD archives. The seismic
file API timed out after 85 seconds without supplying bytes, and the
record's download-all route returned HTTP 403. M2 remains incomplete.
Production M3 and the full-atlas G1 check are pending.

Can the two publisher archives be acquired from another connection or
provided with these checksums?

| Local path | Bytes | Publisher MD5 |
| --- | ---: | --- |
| `data/raw/zenodo/all_data.zip` | 6,256,534,587 | `cbb0b82b2ef0dfa4d7ebdfeed3930a28` |
| `ref/g1000_eur.zip` | 505,745,085 | `b1d7683fad0b02a9b3e5c192b5e2a9c3` |

From the repository root, the download helper uses the URLs and MD5
values in the manifest. It also verifies archives already placed at the
paths above and preserves resumable partial files.

```bash
bash workflow/scripts/download_all.sh seismic_all_data g1000_eur_archive
```

See [ACCESS_LOG.md](ACCESS_LOG.md) for the retry outcomes.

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
