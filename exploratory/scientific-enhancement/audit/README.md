# Build the post-release evidence audit

This code runs from the repository root using the pinned Python runtime already used for `35ec08f`. It needs the frozen releases, the aggregate workspace inputs and the checksummed enhancement archive. Source references remain at their original revisions.

```bash
OPENBLAS_NUM_THREADS=1 data/runtime/py-atlas/bin/python \
  exploratory/scientific-enhancement/audit/build_evidence.py \
  --output results/scientific-enhancement-audit
sha256sum -c results/scientific-enhancement-audit/checksums.sha256
```

The audit verifies artifact SHA-256 values, checks Git history and the saved Snakemake job logs, checks the published model inputs against their frozen axes, and extracts and joins the result dimensions. Covariate-only regressions independently verify VIF. No new outcome model, significance test or FDR adjustment is run. The [audit report](../../../results/scientific-enhancement-audit/AUDIT.md) describes the output columns and all selection rules.
