# Central–peripheral design and intake

The [frozen protocol](PROTOCOL.md) defines aggregated-expression gene-property models against the six existing GWAS score sets. The [input audit](INSPECTION.md) records HPA v26.0 data and overlap. The shared gene axis and exact HPA labels are stored in this directory.

From the repository root, the following commands stage the pinned HPA files and archived control if needed and verify the intake reproducibly. Use the existing Python environment with pandas, NumPy, PyArrow and PyYAML.

```bash
bash exploratory/central-peripheral/download_hpa.sh
sha256sum -c exploratory/central-peripheral/inputs.sha256
sha256sum -c --quiet exploratory/scientific-enhancement/cube-manifest.sha256

intake_replay=$(mktemp -d)
data/runtime/py-atlas/bin/python exploratory/central-peripheral/inspect_inputs.py --output "$intake_replay"
for name in common_genes.tsv hpa_unmatched.tsv hpa_labels.tsv intake.qc.json; do
    cmp "$intake_replay/$name" "exploratory/central-peripheral/$name"
done
```

All scientific model fitting is downstream of the frozen protocol and pending controls. The intake script reads expression, membership and file structure and checks finite scores. It generates no trait–cell-type associations.
