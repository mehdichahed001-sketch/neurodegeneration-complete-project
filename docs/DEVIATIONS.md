# Method deviations

| Item | Decision and reason | Expected effect |
| --- | --- | --- |
| Specificity standard error | Follow seismicGWAS 1.0.0 source for the G1 comparator, including division of the sample variances by `n−1` and `n_rest−1` in the normal score. The brief specifies division by the cell counts and gives custom zero handling. G1 will compare the source behavior on identical inputs, and explicitly inspect degenerate scores. | Small groups receive a modestly larger standard error. Degenerate genes may require explicit QC. |
| Gene expression filter | Apply the brief's cell-weighted mean log-expression threshold of 0.01 outside the package for TS2. Use the same prefiltered genes for G1 and relax the package's nonnegative group-mean screen for that comparison. Its default is an unweighted group-mean threshold of 0.1. | The two filters admit different genes when expression is low or group sizes differ. |
| Influence threshold | The package uses positive slope DFBETAS strictly greater than `2/sqrt(N)`. The brief says greater than or equal to the same threshold. Track A uses the package behavior. | Only ties at the exact cutoff can change classification. |
| Library-size normalization | The TS2 plan uses a global median library-size target and log2 transform to support stable aggregation across variants. The publication used scran size factors. Compare the two normalizations on the G1 sample. | Relative expression and specificity ranks can change. |
| Donor support | Require two donors for each primary group. The one-donor sensitivity relaxes that threshold. | Drops groups exclusively represented by one donor. |
| MAGMA | Use v1.10 as specified in the brief. The publication reports a v1.09b workflow. | Version-related changes can affect gene z-scores. |
