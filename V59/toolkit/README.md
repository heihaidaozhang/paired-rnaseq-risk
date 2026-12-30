# PairGuide 0.1.0

PairGuide compares fixed gene-level replication forecasts when a lab has paired RNA-seq data and wants to know whether a separate set of patients would have helped choose a model. It reports how often the preferred model changes with validation size, how much a guide-based decision gains or loses on different patients, and how sensitive the first split is to individual substitutions.

This standalone tool accepts the user's own predictions. The paper's frozen research scripts use a different design, including historical pilots, auxiliary patients and specific gene masks. Use the archived study workflow to reproduce the paper. The example here is entirely synthetic.

## Quick start

Use a writable copy of this directory. Install Python 3.11, R with Rscript on PATH, limma and edgeR 4.4.1 or later. The tested environment used Python 3.11, NumPy 1.26.4, SciPy 1.11.4, R 4.5.1, edgeR 4.4.1 and limma 3.62.1. Other numerical environments can change results near thresholds. If needed, install R dependencies from R with `BiocManager::install(c("edgeR", "limma"))`.

```sh
python -m pip install -r requirements.txt
python -m pairguide --version
python -m unittest discover -s tests -v
python -m pairguide --study Demo --counts example/counts.csv --pairs example/pairs.csv --forecasts example/forecasts.csv --development example/development.csv --sizes 4,8 --guides 0,4 --draws 3 --seed 59001 --influence --out demo-results
```

The demo uses 15 people, 500 genes, 90 discovery genes and three synthetic development studies. It fits 25 distinct edgeR panels, including the first-draw perturbations. Open `demo-results/summary.csv` first. Three draws demonstrate the workflow and yield wide bounds. Rebuild only the bundled synthetic inputs with `python example/generate.py`. To install a local console command use `python -m pip install .` and replace `python -m pairguide` with `pairguide`.

Without development panels, omit --development and supply a default fixed before examining the target data, for example `--default-model Local`. This keeps the original probabilities at every size. A default specified together with development data overrides the no-guide model choice while retaining external calibration.

## Input contract

Files are UTF-8 CSVs with headers. Identifiers are case-sensitive. Use anonymous identifiers and one pair per person. The output directory must be new.

| Input | Header example | Meaning |
|---|---|---|
| --counts | gene,C1,C2,N1,N2 | Entire nonnegative integer count matrix, one row per unique gene, one column per library. Include genes outside the discovery list for filtering, normalization and multiple testing. |
| --pairs | person,case,control | One row per person. Match every library exactly once. Case minus control defines positive expression change. |
| --forecasts | gene,direction,Local,Context | One unique discovery gene per row, a direction of 1 or -1, and fixed probabilities in [0,1] from two or more models. Every gene must exist in counts. |
| --development | study,panel,size,gene,label,Local,Context | Optional independent panels with concordant-call labels 0 or 1, and out-of-sample predictions in the same column order. A panel is identified by study, size and panel name. |

Choose model names starting with a letter, followed by letters, digits, periods, underscores or hyphens. Freeze their order in advance. Ties within 1e-10 of the minimum favour the earliest listed model. Keep development studies and any data used for fitting the candidate forecasts disjoint from the target people. The tool rejects a matching development and target study ID. It cannot detect overlapping donors under unrelated identifiers or probabilities trained on the evaluation outcomes. Outcome definitions, case direction and gene eligibility should be comparable across datasets. Use a separate run for a different calling rule, with corresponding development labels.

## Design

1. Each draw independently shuffles the rows of the pairing file using NumPy default_rng. The first max(sizes) participants supply nested validation prefixes. The next max(guides) participants supply nested guide prefixes. The two sets never overlap in the same decision. A person can recur in another draw. The zero-guide comparison is always included. Set --guides 0 for no additional participants. Use at least two distinct evaluation sizes, each at least three. Each positive guide size must also be at least three. Required pairs equal the largest evaluation size plus the largest guide size. Influence analysis requires one additional pair.
2. For each supplied size, each model has a separate logistic recalibration of its log odds, with probabilities clipped to [0.000001, 0.999999] before transformation. Training minimizes equally weighted study means of equally weighted panel means of gene log loss plus 0.0005 times squared slope. Slopes are unconstrained. A negative slope reverses gene order. At least two development studies per size and both classes in every training fold are required. Leave-one-development-study-out calibration loss selects the no-guide choice separately for each metric at the intended evaluation size. These folds hold out calibration labels only. Target data never train calibrators.
3. For each unique panel the R backend retains genes with CPM at least one in at least half the libraries. It uses TMM normalization, patient fixed effects, a case coefficient, edgeR quasi-likelihood testing and Benjamini–Hochberg adjustment over retained genes. A scored gene must pass --fdr (default 0.05), match direction and meet --logfc (minimum absolute log2 fold change, default 0). The magnitude screen follows significance testing. A filtered discovery gene remains in the denominator with label zero. Failures to fit stop the run. Changing panel size changes the call definition through detectability and the testing family.
4. Brier loss averages squared probability errors across discovery genes. Rate loss is the absolute difference between the mean probability and realized fraction called. A guide selects the candidate minimizing each loss at its own size. The selected model is evaluated using its calibration for the target size. The comparison with the target winner is retrospective. Guide and target decisions share the fixed input forecasts.
5. Gain equals no-guide loss minus guide-selected loss on the same target. Net gain subtracts guide size times --brier-cost or --rate-cost in corresponding loss units per extra pair, default zero. A second comparison uses the model with the lowest mean target probability, chosen without target labels. This provides context for near-zero call panels. The formal decision bounds apply only to gain relative to the designated default.

## Interpretation and uncertainty

The repeated draws estimate a distribution over random allocations of the supplied patient pool. For each target size and metric, let [L,U] span all possible no-guide minus candidate losses for binary call vectors. For Brier, write d for default minus candidate probabilities and c for their mean squared-probability difference. A contrast is c minus twice the mean of d times the calls. Assigning calls at all positive or all negative d yields its extrema. For rate error the extrema are plus and minus the absolute gap in mean probabilities. Including every candidate gives a finite support interval.

For D independent shuffles and K combinations of target size, positive guide size and metric, the simultaneous Monte Carlo half-width is (U−L) times sqrt(log(2K/alpha)/(2D)), using Hoeffding's inequality and a union bound. Intersect the interval with [L,U] and subtract the stated cost. The default --alpha is 0.05. The resulting conditional decision favours a guide if its lower net bound exceeds zero and the default if its upper bound is below zero. Otherwise the comparison remains unresolved. Prespecify draws and costs. Repeated stopping or changing the comparison after seeing results invalidates this interpretation.

These bounds quantify randomization error given the observed patients, development data, forecasts and calling procedure. They do not describe between-population uncertainty. The 5th and 95th percentiles describe split variation. With --influence, PairGuide replaces each occupied slot of the first draw in turn with the same next unused donor. Unaffected slots can give unchanged results. The range is a sensitivity diagnostic. Patient reuse, processing differences and biological heterogeneity preclude causal claims about extra recruitment or patient savings.

## Outputs

| File | Contents |
|---|---|
| summary.csv | Loss, regret, gain, costs, split quantiles, simultaneous Monte Carlo limits and conditional decision per guide, size and loss. The baseline row has zero gain by construction. |
| choices.csv | Draw-level selections, the target oracle among the supplied candidates, low-rate comparator, number of guide calls and realized regret relative to the target minimum. |
| scores.csv | Input and evaluated probabilities summarized by model, draw and validation size, with observed counts and both losses. The two stages coincide without calibration. |
| stability.csv | Pairwise changes in strict model preference between sizes. Joint requires both metrics to agree at each size and switch together. Either counts changes in at least one metric. The last field counts draws with a tie or opposing preferences at either size. |
| calibration.csv | Intercepts, slopes and held-out calibration errors, when development labels were supplied. |
| influence.csv | First-draw substitution outcomes when requested. Positions start at one. |
| run.json | Input SHA-256 digests, configuration, panel counts and software versions. |

Results contain aggregate scores and no donor IDs. The chosen study label and model names are retained. Temporary count files are created beside the output folder during processing. Use a private working directory and review small-group disclosure risk before sharing outputs.

## Container and licensing

The Dockerfile is an **untested reference recipe**. Docker was unavailable on the development host. It uses a Bioconductor release image and can resolve different R package versions. Build from this directory with `docker build -t pairguide:0.1.0 .`. To run the example, mount a writable folder at /data and pass the same flags after `docker run --rm -v "$PWD:/data" pairguide:0.1.0`, setting --out to /data/demo-results. Choose a previously unused output path.

Original code is distributed under the MIT license. R, edgeR, limma, NumPy, SciPy and container components retain their own licenses. Cite the relevant methods when reporting an analysis, including [edgeR](https://bioconductor.org/packages/edgeR/) and [TMM normalization](https://doi.org/10.1186/gb-2010-11-3-r25).
