# Central–peripheral run

The workflow consumes the frozen input assets in place and writes to the three central-peripheral output prefixes. Use the [frozen protocol](PROTOCOL.md), [input audit](INSPECTION.md), [schizophrenia and LD source evidence](SOURCES.md), and [results](../../results/extensions/brain-vs-body-hpa/REPORT.md).

Run from the repository root after staging the frozen assets described in the design and intake README.

~~~bash
export PATH="$PWD/data/runtime/py-atlas/bin:$PWD/data/runtime/r-seismic/bin:$PATH"
export PYTHONPATH="$PWD/src:$PWD/exploratory/central-peripheral"
export OPENBLAS_NUM_THREADS=1
snakemake -s exploratory/central-peripheral/Snakefile --cores 6 --resources mem_mb=18000 --rerun-incomplete all
sha256sum -c results/central-peripheral/checksums.sha256
python -m pytest -q exploratory/central-peripheral/test_analysis.py exploratory/central-peripheral/test_export.py
~~~

The first original-AD replay returned the exact saved numerical row. An execution assertion expected the internal-covariate list from the synthetic fixture and rejected the real-sample header, which additionally used sample size. No disease fit ran at that point. Commit c881ede changed the check to compare each endpoint against its own frozen MAGMA header. The rerun passed the numerical, input, marker, control and MAGMA checks. The latest run also checks its default truncation against the MAGMA log. The scientific protocol, scores, inputs, hypotheses and BH families remained fixed.

The export tests independently recompute BH with statsmodels for all 24 families, match every effect against the original MAGMA output, and verify the evidence and timestamps for each required gate before disease execution. They also refit the six frozen OLS target slopes using statsmodels and check both properties against the source for five genes across all 195 labels. The full results and figures are checksummed. Untracked work products include the atlas Parquets, MAGMA covariates, raw run output and per-rule QC logs. The committed provenance captures the commands, software versions, input/output hashes, bench timings and gate evidence needed to identify those files.

The combined Python regression run, with both project environments on PATH, passed all 40 tests across the anchor, extension, enhancement and this analysis. All 24 family exports and all files in the central-peripheral result ledger matched. Frozen Git references were rechecked after execution.
