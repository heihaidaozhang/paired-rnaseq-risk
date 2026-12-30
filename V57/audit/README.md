# Secondary implementation of the V57 audit

Use the environment pinned in requirements.txt. After a fresh V57 run with fitted R binaries retained, run the following commands from the project root with assertions enabled.

```sh
python -B audit/inputs57.py
python -B audit/check57.py
python -B audit/external57.py
```

The scripts locate older releases under upstream/. In a development checkout set V54, V55 and V56 to the corresponding release directories if necessary. The first script verifies the 39 and 26 SHA256 entries in the two frozen input lists. The scripts write inputs.json, historic.json and external.json here. A nonzero exit signals failure. For the two score scripts the optional `--preflight` checks available inputs, roles, projections and hashes, and checks R binaries that already exist. It skips outcome table comparisons and produces no report. Use this option only after the protocol lock.

| Comparison | Earlier series | Additional series |
|---|---:|---:|
| Assignments | 99 | 48 |
| Forecast matrices | 594 | 288 |
| Panel records with paired edgeR and voom fits | 297 | 144 |
| Score rows | 1,782 | 864 |
| Contrast rows | 990 | 480 |
| Bound rows | 594 | 288 |
| Summary rows | 240 | 120 |

The audit regenerates assignments, exclusion masks, the scored family, features, six forecasts and interval endpoints from the prepared inputs, frozen source rows, coefficients and weights. It verifies the design and forecast tables by key. The two reciprocal tasks use different series for auxiliary and evaluation roles. For local tasks those roles are disjoint within each draw. Repeated draws can share participants.

The statistics are calculated separately from the production code. Projections use a sorted active set. CSV weights use Python floating-point parsing. A second run of the frozen bisection rules and weight parsing serves only to reproduce the archived forecast digests. Each independently solved entry must differ from the replay by less than 1e-12. Rounding to ten decimals can place nearly equal entries on opposite sides of a boundary. Consequently solver_hash_agreements can be lower than the matrix count. The audit requires stopping_convention_hash_agreements to equal the matrix count. Platform changes to numerical libraries may affect this check.

From the prepared counts the audit checks eligibility using integer thresholds. From each saved set of raw P values it recomputes adjusted values with SciPy, including the common family. The checks cover all six endpoint definitions for Main versus Gene and four further comparisons against Gene for QL. They use direct residual losses, tied ranks based on sorted positives and negatives, and full-panel bounds enumerated by the number of calls in the 00 stratum. They check reversals, swap distances and all summary fields. A contrast tuple must have the same keys, with numerical differences below 1e-9 and identical indicator values. The field predicted_gain tests whether the Brier contrast change has sign opposite to the mean forecast gap with product below -1e-10. This alone does not establish a reversal or a smaller absolute error.

These checks share the prepared inputs and fitted tests with the original analysis. They do not retest sample identities, fit the RNA-seq models from scratch, or provide a separate laboratory or third-party replication.
