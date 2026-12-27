# Paired RNA-seq risk, V52

Full workflow archive for *External validation of replication forecasts in paired transcriptome studies*. The workflow covers three questions.

1. At the same evaluation budget, does direct variance correction have less squared disagreement with a disjoint reference than learning whether to correct on part of the sample? See `results/primary.csv`. Each large study uses its own discoveries and paired assays under a rule fixed in advance. Empty lists count against the five-study criterion.
2. How well do historical gene probabilities predict new outcomes without any local fitting? See `results/transfer_summary.csv`. Select the two rows marked `primary`. The fixed probabilities must outperform their own forecast means in both. A separate historical comparison tests a different claim.
3. Do the forecasts overpredict in three designated atopic dermatitis series? See `results/decisions.csv`. This follow-up was specified after a mixed inflammatory skin study. It does not change the two primary tests. All three signs match, but only two series can contribute external evidence. The article for GSE65832 identified a prior microarray cohort, GSE58558, used in earlier work. See `payload/population_review.csv` and `plan/Deviations.md`. Column numericalPass preserves the original numerical decision. The met column also requires the full planned number of independent studies and reports failure for both follow-up rows.

For the project-wide assessment of study independence read the article and Supplementary Note 1. An optional public record audit is documented in RUNBOOK.md. It illustrates the failure of a simple accession screen to detect population reuse.

## Check the denominators without reading predictions or outcomes

Run `python audit_cohorts.py` (or add `--json`) first. Only the Python standard library is required. The script verifies the assignments against dated local manifests and checks the role constraints on each sequence of anonymous within-study positions. It derives the eligible counts, first use, union across the 8 or 24 main assignments, repeated use and number left out. The mixed subgroups add no positions to the main comparison. A study can pass the file checks and still be unsuitable as independent evidence. The last two lines of the numerical summary also exclude studies seen in historical title searches. This post hoc subset is descriptive. The classification comes from a separate review in `payload/population_review.csv`. Local digests document file consistency and do not prove dates or person-level disjointness.

## Check the two primary decisions with Python alone

In a fresh extraction run `python audit_primary.py`. It uses the Python standard library, reads only the distributed score summaries, annotations, cohort records and their recorded checksums, and writes no files. No external packages, downloaded matrices, R installation or network are needed. It implements the 28 allocations and 15 roles directly. For the historical transfer it recomputes squared errors and ranks including ties from individual feature scores. Use `python audit_primary.py --json` for machine-readable values. The program does not read the precomputed result tables in `expected/`.

The primary decisions are 3 of 5, not met, and 2 of 2, met against each pilot's own mean. A stronger historical constant gave smaller Brier errors on both primary transfer studies. The later directional follow-up had three positive signs but only two of the planned three studies with external credit. This quick route checks the arithmetic conditional on the derived inputs. It does not verify the provenance judgments or the count processing.

## Check what the forecasts alone permit

Run `python count_bounds.py --series 141571` before using any target labels. It combines only the historical data with the fixed feature map, using exact arithmetic for the decimal inputs. To inspect the published example run `python count_bounds.py --series 141571 --counts 36 248`. The tool also accepts your own forecast CSV. See [COUNT_BOUNDS.md](COUNT_BOUNDS.md) for input format, testing and interpretation. This exploratory calculation does not set a validation rule.

## First steps

Download and extract the entire archive. Use a private working folder with read and write access. The offline calculations need no account, internet connection, R packages or patient-level files after software installation. Run the following commands in the extracted root with 64-bit CPython 3.11 and, for the independent numerical check, Rscript on the path. The reference interpreters are Python 3.11.4 and R 4.5.1. Prefer a short path on Windows. Use an isolated Python environment and keep assertions enabled.

```text
python -m pip install -r requirements.txt
python run.py verify
python run.py offline
python run.py figures
```

To omit the separate base-R implementation only, use `python run.py offline --skip-r`. The figure step produces vector PDF and PNG, and with `--tiff` also produces LZW-compressed 600 dpi TIFF files. All axes, legends and panel letters are generated from the scripts.

The software first checks the packaged hashes, the available subset of the time-ordered records, the historical forecast fingerprint and the assignment schedules. In offline mode it generates the numeric results from stored analysis inputs. Reference tables in `expected/` are used to compare the outputs. Nine provenance and input-design tables are carried forward as inputs. They are listed in `scripts/replay.py`. The test compares every numeric table field with an absolute tolerance of 5 × 10⁻¹², checks missingness and text, and records errors in `checks/offline.csv`. Base R reads the scoring inputs separately and verifies the comparisons in `checks/independent_R.csv`.

## Reconstruct the count analyses

Start from another fresh extraction. Full instructions, interrupted-run recovery and the partial audit commands are in [RUNBOOK.md](RUNBOOK.md). The raw route retrieves 36 public files for 12 studies, authenticates them, rebuilds the paired matrices and runs the frozen assays. It starts from deposited count-level data. It performs no alignment and no training of new calibration coefficients.

The code includes 8,079 scheduled fits in the base workflow and 19,588 additional fits for the exploratory assignment audit, with 6,144 separate fits to check Monte Carlo precision, plus 27 reconstructions for the BH threshold diagnostic. These are computational counts. The 11 scheduled targets include ten studies with no identified population reuse (1,248 eligible pairs) and one sensitivity-only cohort (19 pairs). No participant is counted as independent each time an assignment reuses that person.

## Trace the prior release

Run `python verify_v51.py` to check the frozen implementation, including line 42 of extract51.py, against the archived release manifest. Use `python verify_v51.py --public` for an optional check against the GitHub release and exact commit. This is evidence about the earlier software only. The December 26 validation decisions were local records.

## Historical coefficients

For a separate, retrospective audit, see [DEVELOPMENT.md](DEVELOPMENT.md). Run `python run.py history` in a fresh extraction to check the fixed coefficients against reconstructed historical data. The historical studies contribute no independent external evidence. This command does not optimize a predictor, call any network service or use outcomes from the validation studies. The optional 15-study historical count retrieval and assay reconstruction have their own directory and instructions.

## What to inspect

| Location | Contents |
|---|---|
| `plan/Protocol.md`, `plan/Roster.md` | Primary decisions and final pre-fit eligibility |
| `plan/Deviations.md`, `expected/lock_index.csv` | Timing, qualifications and later additions |
| `plan/*.sha256` | Historical file digests, including local-only files |
| `payload/` | GEO links, annotations, matrix and fit digests, search and source provenance |
| `frozen/v51/`, `refit51.R` | Preserved analysis files from the previous release |
| `ext/`, `work/` | Integer assignment indices, dimensions and feature maps |
| `replay/` | Block summaries, packed event calls and predictions for offline verification |
| `expected/` | Reference tables and provenance inputs |
| `scripts/` | Calculation, audit and figure code |
| `results/`, `checks/`, `paper/figures/` | New results, verification reports and graphics after a run |

For definitions and evidence levels see Additional files 1 and 2. References to local submission archives in the original scripts document provenance. Use the portable entry points above. The previous submission, human count matrices, sample accession tables and original analysis environments are excluded from this distribution.

Only the original project code is under the [MIT licence](LICENSE). See [DATA_NOTICE.md](DATA_NOTICE.md) for third-party inputs and limits. The workflow is for statistical research. No output is an individual prognosis or a treatment recommendation.
