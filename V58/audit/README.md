# Independent replay of the two primary models

Run python audit/refit.py from the V58 directory after analysis to rerun three primary R fits in each new application and compare the output arrays under private/refit. The same statistical implementation is used for these refits.

Run from the V58 root after the historical and external score files exist.

```sh
python -B audit/primary.py all --report private/audit.json
```

The script uses the supplied R fit binaries, the V55 pilot matrices and source coefficients, and the prepared count inputs. It imports no V58 prediction, calibration, scoring or decision functions. It never downloads files. V57 defaults to upstream/V57 and can be set via the V57 environment variable. V54 and V55 default to its upstream directories. Use the same pinned Python, NumPy and SciPy versions as the main analysis.

## Available stages

- `preflight` validates the historical input digests and the full planned role grid, reconstructs 288 V57 Gene and Main probability fingerprints and 864 role-level QL scores, then tests the independent solver on whichever development fits exist. This requires the historical V57 R binaries. The solver check here is a smoke test.
- `calibration` requires all supervised development fits through size 12. It estimates the 10 primary intercept and slope pairs using analytic two-variable Newton steps. If the saved calibration coefficients exist, it verifies the objective values and gradients and reconstructs the calibration-stage holdouts.
- `historical` adds all historical score, contrast, substitution, summary and selection checks.
- `lock` validates role allocation and recomputes the external primary prediction fingerprints. It requires the external lock and calibration files but reads no new outcome fits.
- `external` checks the external results plus the calibration step. The set of eligible external studies comes from external/inputs.csv. It checks the two guide sizes, their separation from the first 18 participants and any further disjoint 18-person blocks. The panels and blocks can overlap across different analyses.
- `all` runs the historical and external checks together. Optional --report writes one JSON record after all selected checks pass. No participant-level output is written.

## Comparisons and scope

The primary replay covers Gene and Main wherever present and their size-specific Cal versions at 4, 6, 8, 10 and 12. It computes Brier by directly averaging squared residuals. For absolute rate error it first computes each pilot's absolute forecast-rate error and then averages across pilots. Each score row is indexed by study, assignment, role, panel size, model and endpoint. The index check rejects duplicates and missing rows. Absolute tolerance is 1e-10 for the supplied parameters. The script checks the primary QL endpoint and, for the two halves and pooled fit, voom and the QL effect threshold. It separately reconstructs the multiple testing adjustment for the original V57 panels from retained unadjusted P values. Other fits provide adjusted values directly.

For the original and calibrated models it reconstructs changes in both directions, the separate-half indicator and means in each reporting scope. For MainCal versus GeneCal it verifies the target-based and development-based decision rows and historical substitutions. Conditional on the supplied parameters it checks the independent guide losses in scores.csv. It does not validate additional model families or low-rank summaries.

The Newton implementation uses the per-gene cyclic pilot and weights each development assignment equally at a given size. The intercept is unpenalized. Acceptance limits are 1e-6 on the archived maximum absolute first derivative, 1e-9 on the absolute objective discrepancy, 1e-4 on each parameter discrepancy, and 2e-5 on held-out losses when independently optimized. The decision is checked directly even when optimizers differ slightly. The 20 held-out scores pertain only to the calibration stage. The original Gene and Main coefficients are already trained on the five development studies. Thus this diagnostic does not measure full leave-study-out prediction performance. The historical and external outcomes have no role in the Newton estimates.

This audit is a separate downstream implementation. It shares the statistical fits and underlying count sources. Its agreement cannot validate the truth of the differential expression model, prove donor independence or replace review of cohort provenance.
