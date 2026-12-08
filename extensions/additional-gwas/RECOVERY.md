# Extension recovery from `bacbe4a`

The process audit found no active Snakemake, MAGMA or R jobs. The last
completed commands were recorded in `logs/gwas-extension/run.out` and
`logs/gwas-extension/resume.out`. All three endpoints had completed admission,
MAGMA gene and gene-property scoring, 29 variant-specific gene coverage
checks, Track A fits, Track A–B equivalence and Spearman. The first resume
attempt stopped when the circular-shift diagnostic tried to sort on a gene
index whose name had been dropped during row selection.

The pending DAG contained three robustness jobs and one aggregation job.
The extension restores the index name before sorting by chromosome, start
and gene ID. The collector summarizes the saved Track A influence rows
because the shared R wrapper's result column named `label` shadows the
loop variable in its summary assignment. These are execution and reporting
fixes. The frozen tests, masks, inputs, and significance thresholds apply.

| Run or verification | Scope and result |
| --- | --- |
| Recovery with `--rerun-incomplete` | Three robustness jobs and one aggregation job. 36.29 s wall time on WSL2, six available cores and approximately 23 GiB RAM. |
| Publication pass | Recollected the saved output tables with influence annotations, generated figures and rendered the report. 10.34 s wall time for the first complete publication pass. |
| Final Snakemake dry-run | All requested targets present and current. |
| Python checks | 22 passed, including independent BH, planned-family, diagnostic, donor-omission and influence checks on the completed tables. |
| R checks | Eight assertions passed. The package-example process emitted stack-imbalance warnings while loading SingleCellExperiment and binding the example results. |
| Report replay | A separate staging directory rendered the published tables and figures. All four PDF pages had matching extracted text and embedded figures. |
| Raw-workflow replay | Outside this restart. No completed scoring or gate jobs were rescheduled. |

The pre- and post-restart SHA-256 checks agreed for the admission manifest,
release G1/G2, gate stamp and gene-loss and Track B evidence, all endpoint
MAGMA gene and gene-property outputs and logs, and the endpoint coverage and
Track A–B gate artifacts. The anchor release remains `master` at `2e882f1`.
The admission manifest pins the source payload identities, LD reference and
atlas assets. Each association row retains the run's original input and
configuration provenance. The [release checksums](../../results/extensions/additional-gwas/checksums.sha256)
also record the saved model outputs and the code and outputs used to publish
this restart.
