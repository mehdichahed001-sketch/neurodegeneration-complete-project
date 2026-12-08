# Research software v1.0.1 verification

**Candidate** `ab34ac32a40e5a4261c20794e6a7876408299720`  
**Tag** `research-software-v1.0.1`

The isolated Conda replay of the original AD, PD and ALS workflow completed
147 jobs in 1:05:09. All 37
staged manifest payloads passed verification. GNU time recorded a peak
process RSS of 7,373,492 KiB. The workflow used six cores,
an 18,000 MB scheduling budget, one thread per BLAS runtime, four concurrent
Zarr operations and four Zarr worker threads. The MAGMA seeds resolved
before execution were 1819860813 (AD), 325044068 (PD) and 587634674 (ALS). An independent
second native MAGMA invocation for each trait reproduced its full gene
output and raw file byte for byte. The native logs and rule QC agree
with the recorded seeds.

| Evidence | Comparison with the frozen original analysis |
| --- | --- |
| Original replay verifier | 36 files matched by SHA-256. All 16,098 ordered association rows across 103 analysis families matched after excluding the Git revision and timestamp. |
| Atlas | All 28 tissue QC tables, sparse G1 samples and sufficient statistics agreed. All 3,942 saved cube checksums passed. All 30 specificity tables and group axes matched exactly. |
| Gates and inference | G1, G2, gene-loss and Track A–B equivalence files matched. The same 878 rows met FDR < 0.05 across all labels. Primary discoveries were 18 AD, 0 PD and 0 ALS. |
| Report | The four-page report and one-page rule graph matched frozen extracted text and rendered pixels at 96 dpi. Run-specific PDF metadata may differ. |

The accompanying package manifest verifies archive members. The file
`equivalence.sha256` records selected outputs relative to the complete
replay checkout.

## Cell denominators

| Population | Cells |
| --- | ---: |
| Rows in the 28 pinned H5ADs | 1,136,218 |
| 10x droplet rows | 1,093,048 |
| Non-droplet rows | 43,170 |
| Droplet cells excluded above 10% mitochondrial counts | 122,337 |
| Zero-library droplet cells | 0 |
| QC-eligible droplets in the cube | 970,711 |
| Droplets retained in 147 primary cell-type groups | 954,287 |
| Seeded G1 sample before donor and group filters | 20,000 |
| G1 after the donor filter | 19,523 |
| G1 after both filters | 19,193 |

Among the verified droplets, 1,025,717 used
3′ v3.1 and 67,331 used 5′ v2. The pinned
files contain 41,501 SS2 and 1,669 SS3 cells. The combined Smart-seq count
is 117 below the background brief's 43,287. The exact 10x denominator
matches the prespecified atlas gate. The cube contains 2,606 base
groups. Primary group eligibility removes 16,424 additional
cells. Atlas metadata list 24 donors, and eligible droplets
come from 23. TSP13 contributed Smart-seq cells only, so its
prespecified omission repeats the primary population. The primary disease
universe contains 14,857 genes.

## Provenance and scope

All 14 optimization commit subjects
since v1.0.0 follow the repository's Conventional Commit format.
Earlier subjects and scientific release objects were preserved. All
association rows record the candidate Git revision and input and config
digests. The same 441 Spearman sensitivity rows have a missing UTC value
in the frozen and replayed tables. Both run-level provenance records and
all MAGMA seed records are complete.
The separate MIT archive repeats the previously authorized first-party
scope of 65 files, after removal of the retired atlas wrapper. Its license and notices were added
for distribution after the tagged commit. Third-party software and data
retain their own terms. Submission archives carry project results with
no new data license. Raw inputs, sensitive molecular data, installed
software and gene-level MAGMA/LD intermediates are excluded.

The replay used previously acquired inputs and the pinned Conda and R
environments. It verifies the original three traits, without network
reacquisition or experimental reruns of the exploratory analyses. The
included integrated synthesis is the existing frozen report. The atlas
lacks sampled brain and spinal cord, and the associations do not establish
causality.
