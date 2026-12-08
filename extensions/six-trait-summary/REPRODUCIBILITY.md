# Rebuild the supporting synthesis

Run the commands below from the repository root using Linux or WSL2 and CPython 3.11. The synthesis reads the saved model outputs, including the larger Parquet and MAGMA intermediates. Obtain those from the study workspace or regenerate them with the [supporting workflows](../README.md). The compact Git checkout is sufficient to rebuild the six-endpoint ranks.

```bash
python3 workflow/scripts/prepare_replay.py
python3.11 -m venv .replay
source .replay/bin/activate
python -m pip install -r extensions/six-trait-summary/requirements.txt
cd .replay-work
python submission/integrated/plot_primary_ranks.py
python -m snakemake -s submission/integrated/Snakefile --cores 2 --forceall --rerun-incomplete
```

The workflow verifies the saved claims and FDR families before producing the manuscript. Outputs are visible in the [six-trait results](../../results/extensions/six-trait-summary/). The seven checksum files use the relative path names at the time the analyses ran. For the original protocols and software versions, inspect the [tag inventory](../../provenance/FROZEN-REFS.tsv) and use Git to open the named revision.
