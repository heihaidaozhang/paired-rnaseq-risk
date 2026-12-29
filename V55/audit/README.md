# Independent post-fit audit

Run this check only after all five original studies have completed fitting and scoring. From the V55 directory, with the same Python dependencies installed, use

```text
python audit/check55.py . PATH_TO_COMPLETED_V54
python audit/aggregate55.py .
```

The V54 argument enables a comparison with the original coefficient table, frozen functions and source file, plus independent reconstruction of all five training error Gram matrices. Without it, the program still checks the archived Gram matrices and weight optimality conditions but cannot reconstruct the historical errors. Original filesystem modification times are required for the chronology assertions.

The checker imports no study code. It reads the original count matrices, source probabilities, signs, source-panel history, locked coefficients and thresholds, public split seed, and the fixed V55 simplex weights. It rebuilds all 18 rules in each of 24 assignments per study. It computes the rate consensus by sorting the five rates per pilot. It applies Brent's method to recover each clipped additive projection or odds offset. The all-psoriasis sensitivity changes only the diagnosis term in the Main linear predictor and projects the alternative vector to the same rate. The five studies all have a psoriasis fraction of zero for the actual predictions.

The stack check estimates the exact quadratic solution on the support of the archived weights and tests the remaining directions for convex optimality. Scoring uses the archived vectors to preserve exact finite-precision ties. It estimates AUROC as the probability of strict ordering plus half the probability of ties, and compares each output with the recorded score. It also directly verifies Brier and mean absolute panel error from the independently reconstructed vectors. For panel error the absolute value is taken within each source pilot before averaging.

The outcome check reconstructs the masked count filter and reads adjusted P-values and fold changes from the saved quasi-likelihood outputs. It checks the number of retained rows, the excluded rows, rejection counts, mapped gene indices and signed binary events. It does not repeat the edgeR fits or independently adjudicate sample pairing or study provenance. The lock checks verify stored file hashes and output order by local timestamps. These checks can detect inconsistencies but cannot provide external timestamp certification.

## Completed check

The original run passed. The 42 entries in the global manifest, all 24 primary and three secondary entries per study, 90 method digests and 240 split digests agreed. The 18 methods across 24 assignments and five studies gave 2,160 method-by-assignment rows. The first saved quasi-likelihood output appeared 27.46 seconds after the global lock. The five reconstructed training Gram matrices agreed within 3.56 × 10⁻¹⁵. The maximum difference between archived weights and the analytic active-face solution was 8.81 × 10⁻⁸, with an objective difference below 5.0 × 10⁻¹⁶. All forecast values agreed within 4.60 × 10⁻¹³. The largest discrepancy in a recorded score was below 5.02 × 10⁻¹⁴.

The recorded five common-rate methods agreed on mean absolute rate error within 5.01 × 10⁻¹³. Checks covered 468 summary rows, 120 paired contrasts, 10 quantile rows and 16 decision rows. Neither the first assignment nor the 24-assignment mean met the joint criterion for any study. Three of 120 assignments achieved both lower losses against all three controls, all from GSE330551. Across the five study pools, each of the 110 within-study patient indices appeared as an auxiliary observation and as an evaluation observation on different assignments. No assignment used a patient in both roles at once. The repeated assignments are dependent.

| Study | Pairs | Mapped genes | Marker genes | Nonempty intersections of evaluation and auxiliary sets across different assignments, out of 552 ordered pairs |
| --- | ---: | ---: | ---: | ---: |
| GSE330551 | 19 | 4,881 | 13 | 552 |
| GSE193309 | 27 | 4,445 | 12 | 540 |
| GSE151243 | 20 | 4,411 | 14 | 552 |
| GSE155176 | 20 | 4,297 | 14 | 552 |
| GSE311770 | 24 | 4,447 | 14 | 549 |

The numeric checks are in checks55.csv, stack_check.csv, scores55.csv and joint_study.csv. The second script independently regenerates and compares group, study, and leave-one-study-out results from scores55.csv.
