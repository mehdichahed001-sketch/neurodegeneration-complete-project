# Method deviations

| Item | Decision and reason | Expected effect |
| --- | --- | --- |
| Specificity standard error | Follow seismicGWAS 1.0.0 source for the G1 comparator, including division of the sample variances by `n−1` and `n_rest−1` in the normal score. The brief specifies division by the cell counts and gives custom zero handling. G1 will compare the source behavior on identical inputs, and explicitly inspect degenerate scores. | Small groups receive a modestly larger standard error. Degenerate genes may require explicit QC. |
| Gene expression filter | Apply seismicGWAS's unweighted mean of retained cell-type means with explicit `min_avg_exp_ct=0.01`. This replaces the brief's cell-weighted filter and the package default of 0.1. | Genes concentrated in small groups can differ in eligibility. |
| Influence threshold | The package uses positive slope DFBETAS strictly greater than `2/sqrt(N)`. The brief says greater than or equal to the same threshold. Track A uses the package behavior. | Only ties at the exact cutoff can change classification. |
| Library-size normalization | The TS2 plan uses a global median library-size target and log2 transform to support stable aggregation across variants. The publication used scran size factors. Compare the two normalizations on the G1 sample. | Relative expression and specificity ranks can change. |
| Donor support | Require two donors for each primary group. The one-donor sensitivity relaxes that threshold. | Drops groups exclusively represented by one donor. |
| MAGMA | Use v1.10 as specified in the brief. The publication reports a v1.09b workflow. | Version-related changes can affect gene z-scores. |

| Atlas passes | Derive the global median from verified DecontX library sizes over all measured genes in eligible droplet cells. Persist eligibility and totals in pass 1. Apply the frozen median in pass 2. | Uses the same count scale in both passes and adds one streaming scan. |
| Gene annotation | Use the comprehensive GENCODE v41 GRCh38 GTF for biotype and autosomes and the dated HGNC set for Entrez. Verify source coverage before aligning tissue matrices. | Ambiguous or missing metadata is explicitly audited. |
| ALS source | Use the original European analysis with the author's stratum-summed per-variant effective N. Check suitability with the MAGMA manual before finalizing the sample-size parameter. | Preserves differences in sample support across variants and keeps the ancestry matched to the EUR reference. |
| M3 intermediate identifier | Preserve versioned Ensembl feature IDs in the M3 specificity parquet. Retain the GENCODE and HGNC audit in a sidecar and defer Entrez universe restrictions to M5. | Every retained M3 expression row remains traceable through the equivalence test and the later mapping loss audit. |
