# Data access log

M2 discovery began after the analysis plan commit. The manifest records
the dated file inventory and published checksums.

| Source | Access observed | Initial state |
| --- | --- | --- |
| Figshare 27921984 v1 | Public file inventory and article metadata returned HTTP 200. | 28 H5AD entries registered. |
| GWAS Catalog GCST90027158, GCST009325, GCST90027164 | Legacy study REST routes returned HTTP 410. Official HTTPS file directories, checksums, and three harmonised metadata sidecars returned HTTP 200. | GRCh38 harmonised inputs identified. |
| Zenodo 15582078 | Public article API returned HTTP 200. | Published bundle verified at metadata level. LDL archive member pending. |
| MAGMA reference | CTG-linked Zenodo API and author repository's GitHub Contents API returned HTTP 200. | EUR archive and GRCh37 gene location selected. |
| HGNC | Public Google Cloud archive index returned HTTP 200. | Dated 2026-12-04 complete set selected. |

Optional Kunkle, Kim and lymphocyte input acquisition was outside this
M2 initiation checkpoint. Download outcomes are recorded separately below.

### M2 stop checkpoint

| Input | Local outcome |
| --- | --- |
| Ear H5AD | 199,624,331 bytes, MD5 matched. HDF5 metadata and 32 cells' count summaries inspected. |
| HGNC complete set 2026-12-04 | 17,067,523 bytes, MD5 matched. Header inspected. |
| MAGMA NCBI37.3 gene location | 678,086 bytes, verified against the official Git blob and locally recorded MD5. |
| 1,000 Genomes EUR | Acquisition paused at 274,386,944 of 505,745,085 bytes. Partial data retained at `ref/g1000_eur.zip.part`. No archive checksum or member inspection yet. |
| AD, PD and ALS | Headers readable from prefix requests. Full downloads, checksums, and file-level QC pending. |
| Remaining 27 atlas tissues and the seismic Zenodo bundle | Inventoried with publisher checksums. Local payload acquisition pending. |

Acquisition was paused for the atlas schema discrepancies below. See
[QUESTIONS.md](QUESTIONS.md). The download helper uses the publisher URLs and
MD5 values in [config/inputs.tsv](../config/inputs.tsv) and preserves resumable
partial files.
