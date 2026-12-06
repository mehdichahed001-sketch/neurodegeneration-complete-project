# Run the frozen enhancement

From the repository root, use the existing pinned Python runtime and the local MAGMA 1.10 binary. The workflow reads the release checksums, exact runtime inputs, design tag, and existing endpoint evidence before any model job. The frozen operating limits and family definitions are in [the design](PROTOCOL.md).

```bash
export PATH="$PWD/data/runtime/py-atlas/bin:$PATH"
export PYTHONPATH="$PWD/src:$PWD/exploratory/scientific-enhancement"
export OPENBLAS_NUM_THREADS=1
snakemake -s exploratory/scientific-enhancement/Snakefile --cores 6 \
  --resources mem_mb=15000 --rerun-incomplete --keep-going all
```

Use `ld_track`, `conditional_track` or `donor_track` as the target for one branch. The branches have separate numerical tests and gates and share the read-only input verification. A failed validation is recorded as a hold. A hold creates no disease inference for the affected track or endpoint. The conditional table preserves held slots in the 36-test family. The donor control table is available even if a positive control fails.

Find endpoint tables, gates, figures, a generated report and a checksum list under `results/scientific-enhancement/`. LD results use Parquet to preserve the full block-by-cell-type diagnostic. Each endpoint has a separate gene-to-block ledger. Donor specificity is stored on the full mapped atlas before endpoint score overlap. MAGMA's exact local input and output files are under `data/scientific-enhancement/magma/`. Logs and Snakemake benchmark tables are under `logs/scientific-enhancement/`. The figures feature the comparisons in the fixed protocol and use the complete result tables.
