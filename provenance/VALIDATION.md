# Submission verification

The supporting reporting workflow completed all six Snakemake jobs in 57 seconds using saved inputs in the reorganized checkout. It verified 345 numerical claims, 244 multiple-testing families, 24 native MAGMA outputs and 185 release-checksum entries. The primary report contains five pages. The source influence tables supplied the counts and leading Entrez IDs for all 180 groups where the original workflow ran influence analysis, including 24 primary groups. The other cells have missing influence summaries because this analysis was not run for them.

The current test run passed 55 Python tests and eight R assertions with the original input files, saved intermediate data and tagged history available. Comparison with the archived association table found changes confined to the two influence-summary fields. All 16,098 rows retained their original statistical estimates. A forced run of the two association collection rules in a temporary checkout rebuilt both published tables. The historical table paths continued to resolve after running the replay setup a second time.

From the repository root, `sha256sum -c provenance/PACKAGE-MANIFEST.sha256` verifies the compact Git submission. The seven native analysis ledgers additionally cover local intermediates and can be verified from the prepared replay directory.

## Historical validation

The original AD, PD and ALS analysis has a complete seeded raw-to-report
Conda replay at `ab34ac3`. It verified 37 inputs and completed 147 jobs.
G1, both G2 controls and the Track A/B equivalence check passed. All 36
required files and 16,098 ordered scientific association rows matched
the frozen analysis. All three independent MAGMA repeats matched the
frozen gene outputs and raw files byte for byte. The pre-existing 441
missing UTC values in Spearman sensitivity rows are documented separately.
[Raw replay evidence](validation/ab34ac3/RELEASE-VERIFICATION.md)

The integrated reporting workflow ran from a fresh extraction and fresh
CPython 3.11 environment with the pinned reporting dependencies. All five
jobs completed. It checked 329 numerical values, 244 FDR families, 24
native MAGMA family outputs, and 185 entries across seven release ledgers.
The regenerated synthesis directory matched the archived directory byte
for byte, including Markdown, PDF and figures. The run consumed the
32,199 association records, 2,340 aggregate effects and 1,170 evidence
atlas rows in the native tables.
[Reporting verification](validation/submission-archive/reporting-verification.json)

The portable six-endpoint extension audit also ran from the fresh
extraction using the pinned analysis Python environment. Its nine audit
files match the frozen audit byte for byte. This check repeats the
published arithmetic on archived fits and does not admit any new input
or change any model. To run this optional audit with the listed review
dependencies installed, use the following command from the project root.

```bash
python exploratory/gwas-extension/freeze/audit.py --output extension-audit-replay
```

Its expected files are under [archived-extension-audit/tables](archived-extension-audit/tables/).
The release's older [extension entry point](../extensions/additional-gwas/freeze/START_HERE.md)
describes that release's package layout. This combined submission uses the
root package manifest and the `archived-extension-audit/` location.
[Extension verification](validation/submission-archive/extension-verification.json)

The eight included Snakemake entry points compiled. The shipped Python
and workflow shell files parsed. The Git bundle cloned successfully at
`research-software-v1.0.1` and passed Git object integrity checks. The
history audit scanned 117 commits and 747 unique file blobs reachable
from 23 refs. The retired atlas wrapper is also available for direct
inspection under [historical-source](historical-source/workflow/scripts/atlas_specificity.py).
[Frozen refs](FROZEN-REFS.tsv)

LBD, FTD, HD clinical modifier, donor balance, conditional MAGMA,
LD-block deletion and central–peripheral estimation are archived
exploratory results. This submission replay verifies their reported
evidence using saved artifacts. It does not run their raw-input workflows.
No molecular association or colocalization was fitted. The archived
molecular audit records 512 eligible candidate-by-source slots, of which
one had a regional payload and remained on hold, while 511 lacked a
usable payload or a qualified assay. The 11 complex-region exclusions
are separate. [Molecular decisions](../results/extensions/plasma-coloc-eligibility/GATE_REPORT.md) ·
[Materials not redistributed](../licenses/DATA_LICENSING.md)

## Commit ID mapping

Author and committer metadata was updated across the repository history on 8 December 2026. The commit IDs changed; `provenance/COMMIT_REMAP.tsv` maps the IDs recorded by prior runs to commits with the same file trees. Saved run outputs retain their original provenance IDs.
