# Scientific enhancement results

The frozen design governs three follow-up tracks on the existing data. The original primary decisions remain in their respective releases.

## LD-block influence

| Endpoint | Genes | Occupied blocks | Deletions | Flagged | Unestimable |
| --- | ---: | ---: | ---: | ---: | ---: |
| AD | 14,857 | 1,528 | 224,616 | 14 | 0 |
| PD | 14,857 | 1,528 | 224,616 | 6 | 0 |
| ALS | 14,857 | 1,528 | 224,616 | 4 | 0 |
| LBD | 14,891 | 1,527 | 224,469 | 3 | 0 |
| FTD | 14,915 | 1,531 | 225,057 | 7 | 0 |
| HD | 14,891 | 1,531 | 225,057 | 6 | 0 |

The table flags absolute slope changes of at least one frozen full-fit SE. Block deletions are descriptive gene-row sensitivity checks. Coordinates are zero-based and half-open.

| Prespecified comparison | Most influential block | Signed change / SE | Genes removed |
| --- | --- | ---: | ---: |
| AD · intermediate monocyte | chr19:54,602,362–55,728,080 | 1.03 | 37 |
| LBD · myeloid dendritic cell | chr19:9,238,393–11,284,028 | 0.194 | 50 |
| HD · type i pneumocyte | chr19:49,282,227–51,532,567 | 0.82 | 74 |

[LD influence figure](figures/ld_blocks.png)

## Conditional MAGMA

The single declared family has 36 slots, 36 estimable contrasts, and 2 results at FDR < 0.05. Each contrast adjusts for the reciprocal cell property and mean expression.

- AD · intermediate monocyte given macrophage (β 3.178, SE 1.144, q 0.04918).
- AD · monocyte given myeloid dendritic cell (β 3.905, SE 1.066, q 0.004494).

[Conditional results](conditional_magma.tsv) · [Figure](figures/conditional_magma.png)

## Donor-balanced seismic

- type b pancreatic cell (2 paired donors), q 0.0002503. Gate pass.
- hepatocyte (3 paired donors), q 5.517e-07. Gate pass.

| Endpoint | Planned tests | Estimated | FDR <0.05 |
| --- | ---: | ---: | ---: |
| AD | 147 | 147 | 21 |
| PD | 147 | 147 | 0 |
| ALS | 147 | 147 | 0 |
| LBD | 147 | 147 | 0 |
| FTD | 147 | 147 | 0 |
| HD | 147 | 147 | 1 |

[Control tables](donor/controls.tsv) · [Control figure](figures/donor_controls.png) · [Disease track figure](figures/donor_sensitivity.png)

## Provenance

[Frozen design, implementation and verified inputs](qc/provenance.json) · [Output checksums](checksums.sha256)
