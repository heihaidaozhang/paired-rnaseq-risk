# Checking the two fixed coefficients

This separate historical audit is provided for readers who want to trace the fixed prediction rule. All baseline analyses use the same previously released probabilities or coefficients. The audit was designed after seeing the external results. It cannot supply evidence of external validation.

## Fast audit of the historical objective

From a clean extraction with the Python requirements installed, run

```
python run.py history
```

This checks the archive manifest, reconstructs interval bounds in Python and verifies a direct computation of the objective, dual lower bound and gradient in base R. It uses no network and reads no external outcomes in the calculation. Manifest checking covers the whole distribution. The Python-only command is `python run.py history --skip-r`. Open `checks/development_certificate.csv` and `checks/development_numerical.csv`. The latter file requires R. Only the former uses outward integer bounds. A floating-point subtraction of nearly equal numbers can return zero or a small negative value. Use the certified upper endpoint for the bound.

## Data

The inputs in this section are historical oncology data. They are distinct from the inflammatory skin source, the ten external studies and one reused cohort. They include 11 public TCGA projects from the [UCSC Xena GDC hub](https://xenabrowser.net/datapages/?host=https%3A%2F%2Fgdc.xenahubs.net) and the four GEO accessions listed in [DATA_NOTICE.md](DATA_NOTICE.md). There are 788 eligible pairs across the 15 historical archives. Exact source paths and fingerprints are in `payload/development_sources.csv`. The reconstruction uses an archived copy of these files. A public hub can replace a file under the same URL.

* `development_matrices.csv` records matrix dimensions and two hashes per study. The first covers the paired count array in little-endian column order. The second covers the exact 48 sets of integer indices in the historical file.
* `development_groups.npy` is an integer projection for the 60,660 Xena rows. A positive value indexes a row of the 36,295-row aggregated matrix. Zero discards an unmapped row. The projection uses the historical NCBI Gene annotation snapshot, retaining unambiguous Ensembl mappings and summing by numeric gene identifier. It requires the exact Xena input order. It contains no names, identifiers or counts.
* `development_splits.csv` covers 360 candidate splits, including 12 with fewer than 200 discoveries. Each split uses 12 discovery pairs and six additional pilot pairs, then 12 disjoint validation pairs. The pilot test includes the discovery pairs. Subjects and features recur across splits.
* `development_index.csv` maps the 348 eligible splits to slices of the two score arrays. Each slice starts at the zero-based offset `first` and has length `sampled`. `archivedHits` recovers an integer from the recorded full-list rate, `rebuiltHits` is the reconstructed full-list total, and `sampledHits` counts events in the sample. The split weight is `weight`. Each sampled row receives that weight divided by the sample size.
* `development_scores.npz` contains exactly two arrays. `z` holds the aligned, clipped pilot statistic in binary64. `y` holds a directional outcome as zero or one. We sorted each slice by z and then y and removed feature keys. These 550,561 row occurrences are neither distinct genes nor independent observations. They are reconstructed inputs. Agreement with historical totals cannot establish equality of every historical row.
* `development_archive_digests.csv` preserves digests of the prior local series matrices, pair tables, designs, calculation scripts, training record, annotation and fitted model. The historical serialized model and individual data are not distributed. The archived file contained both coefficients as consecutive double-precision values. No model deserialization is needed.

## Model and optimization

The historical procedure applied a paired t test to differences of log2(1 + counts per million) in the discovery pairs. Rows with standard deviation at most 1e-10 were ineligible. The Benjamini-Hochberg cutoff was 0.05. Each eligible split contributed a sample without replacement of up to 1,600 discoveries. The source domains, predictor and scoring units are given in Supplementary Note 2. Its design and evaluation documentation follows the topics in [DOME](https://pubmed.ncbi.nlm.nih.gov/34316068/).

The historical objective was the mean logistic loss, first averaged over rows, then over eligible splits, then over studies, with a penalty of 0.0005 times the squared slope. The archived implementation used SciPy BFGS starting at two zeros, with an analytic gradient, gtol of 1e-7, a limit of 1,000 iterations and a final Euclidean gradient norm check below 1e-5. These are historical settings. No optimizer or model-selection step runs in the new evaluation or this audit. Elapsed time for the original two-parameter training alone is not available. The old log records count assays rather than optimization time.

For a fixed pilot statistic z, truncated to [−12, 12], the probability is the logistic transformation of −2.9197880475487454 + 0.7340060990725358 z. The release uses the QL discovery rule rather than the historical t test. Replacing a selection rule can change calibration. Passing the coefficient check would not establish calibration even on a new study from a similar domain.

## Optional reconstruction from earlier public files

Use a separate extraction. Start with the pinned packages and R setup described in [RUNBOOK.md](RUNBOOK.md). Use a single process per script. Allow 6 GB of extra disk space. The 19 compressed or text input files total 733,016,204 bytes. A local cache is a flat directory with the filenames listed in `development_sources.csv`. No original matrices are included. To prepare from a cache, run

```
python run.py verify
python scripts/development_raw.py prepare --input-cache PATH_TO_FILES
```

Alternatively, run `python scripts/development_raw.py prepare --fetch` to retrieve the original files at the recorded addresses. A digest mismatch stops reconstruction. Check for a changed archive before attempting to interpret differences. The fast audit above remains usable without this step.

For TCGA, keep a unique primary tumour and solid-tissue normal for a case, sample types 01 and 11, reversing log2(count + 1) only after checking integer recovery to within 1e-4. For GEO, use the recorded titles and tissue fields, requiring a unique matched pair with both columns. Order by the original text key and put all tumour columns ahead of all comparison columns. The procedure verifies each matrix, split list and discovery count against the frozen historical reconstruction. It does not write sample names into the output tables.

```
python scripts/development_raw.py fit
python scripts/development_raw.py extract
python scripts/development_certificate.py --input work/development --output checks/from_counts.csv
Rscript --vanilla scripts/development_check.R work/development checks/from_counts.csv checks/numerical_from_counts.csv
```

The fit command reruns 720 historical differential-expression assays. It estimates no prediction parameters. The original R script is unmodified. Only its edgeR/voom branch is used. Re-running the command resumes complete fits with completion markers. Extraction compares the two recovered arrays and full-list event totals against the historical reconstruction. The checks are deliberately strict. Near ties can change the order of sorted values across platforms. Preserve and investigate any differences. The full count run is unnecessary for the main validation.

## Sensitivity of the two primary margins

To examine whether more accurate minimization of exactly this historical objective could change the observed comparison, run

```
python test_development.py
python scripts/optimization_sensitivity.py --certificate checks/development_certificate.csv
```

The first command checks enclosures, exact rational scalings, second moments and 480 constructed, independent mathematical examples with known optima. These tests do not use historical or evaluation data. The second command computes the coefficient certificate again before reading the two first target assignments. It retains the original features, clips, probability transformation, feature mapping, labels, full historical weights and regularization. It changes no forecast. Within these restrictions, it bounds how much the source probabilities and the two mapped comparisons could change with exact minimization.

The calculation uses the two by two curvature lower matrix from Supplementary Note 2. For the source it uses `payload/source_statistics.npy`, which contains the clipped feature-level values for the 14 original pilots, and the archived gene-level forecasts in `payload/frozen_source.npz`. The previous local archive retained the 14 pilot means (`payload/v51_means.npy`), directions via the count procedure and event labels. The per-gene forecasts were regenerated by the released function before target fitting. Binary64 inputs are taken as exact dyadics. Logistic values are enclosed with integer arithmetic and stored forecast discrepancies are included in the final bound. Historical reference probabilities represent event fractions and remain fixed. The calculations compare with exact rational Brier margins, using a sign tolerance of 1e-14. See `checks/development_transfer.csv`.

These results condition on the reconstructed data. They say nothing about a change to study weights, model family, feature selection, assay processing or transport to a future population. Agreement within this calculation does not establish exact historical row recovery.

## Evaluation and hardware

The analytic certificate evaluates a fixed objective. See Supplementary Note 2 for the dual lower bound and the approximation error calculation. A second implementation in R reads the arrays directly, forms weights from split counts and computes the dual and primal values without using the Python objective implementation. Both checks operate on the same historical data.

The verification computer had an Intel Core i7-10875H processor, eight physical cores, 16 logical processors and about 16 GiB of RAM. The reference execution used 64-bit Windows, Python 3.11.4, R 4.5.1, edgeR 4.4.1 and limma 3.62.1. The earlier historical log recorded R 4.4.1. CPU time for reanalysis depends on other work on the host. No graphics processor is required.

For the actual external tests, use `audit_primary.py` or the routes in [README.md](README.md). Each uses the fixed coefficients or their original forecasts. Neither treats the historical model check as a validation outcome.

## Checking a small difference between two losses

After `python run.py history`, run `python scripts/development_decimal.py` from the workflow root. The second program reads the reconstructed inputs and evaluates the penalized Bernoulli loss and a feasible dual objective using 50 significant decimal digits. It uses no interval code. The subtraction is ill-conditioned in binary64 because the losses are nearly equal. Compare the difference with the independent divergence calculation in `checks/development_numerical.csv`, allowing for rounding. The separate integer and rational implementation in `scripts/development_certificate.py` gives the actual upper bound. The decimal calculation is a numerical check only. Output is in `checks/development_decimal.csv`. Running `--precision 65` with another `--output` path gives a second precision check.
