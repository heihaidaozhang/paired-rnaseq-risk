# Sensitivity of the scored panel and testing family

This retrospective analysis uses only the five completed V55 studies. It does not select a model, estimate a prospective bound or amend an archived prediction. No additional participants are recruited. Access to the completed [V55 full reconstruction](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v55.0.0/V55) is required for regeneration. Follow its README first. Use its Python dependencies, R 4.5.1, edgeR 4.4.1 and limma 3.62.1.

## Reproduction

Run in a fresh working copy from this directory with Python assertions enabled. Replace V55_ROOT with the completed full reconstruction path. The first command launches three R processes by default. Set WORKERS to 1 for sequential execution.

    python refit.py V55_ROOT
    python sensitivity.py V55_ROOT
    python common.py V55_ROOT
    python markers.py V55_ROOT

All calculations read V55 files without modifying them. The scripts rebuild tables in tables/. Keep the generated private/ directory local. It includes intermediate statistics, sample sequences and mapping indices. It must be excluded from any public copy. Run in a fresh folder if you need to preserve the distributed tables for comparison. The command below performs a consistency check using the summary tables alone.

    python verify_tables.py

## Design and provenance

Source data definitions and sample keys follow V55, including its original marker exclusion, CPM filter and lesion-minus-comparator orientation. The input folders are skin, geo54/inputs, work, fit, ext, base52/payload, expected and the five exclude files. The [V55 cohort manifest](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v55.0.0/V55/plan/cohorts.csv) identifies [GSE330551](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330551), [GSE193309](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193309), [GSE151243](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151243), [GSE155176](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155176) and [GSE311770](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311770). V55 supplies frozen probabilities and original gene directions from GSE154200. The two dermatitis series have imperfect comparability of biopsy material or anatomy. The two hidradenitis studies used perilesional and nonlesional control skin respectively. The vitiligo samples were paired with within-person healthy skin.

### Endpoint reconstruction

The R driver recomputes 120 paired edgeR quasi-likelihood tests on the original 12-person validation samples. It checks the adjusted P values and fitted log fold changes against V55 before retaining raw P values. The Python scoring code checks exact binary identity and compares the Projected scores with the archived table to absolute tolerance 1e-10. All genes are linked by identical nonempty unambiguous symbols. Scoring uses the frozen probabilities for those genes. No classifier or rate projection is refitted on a subset.

The seven scenarios separate the following changes.

- native retains each mapped historical panel. Genes outside the native CPM testing filter contribute zero events.
- mapped scores 4,282 discovery genes shared by the five cohorts, preserving all native calls.
- tested scores 3,619 of these genes tested in every assignment, preserving native calls.
- common keeps these 3,619 genes and applies Benjamini-Hochberg (BH) within the same 10,484 testable symbols in every study. Fit, normalization and dispersion estimation still use the original analysis. Eligibility for this comparison uses expression from all studies and assignments, so the restriction is retrospective and favours consistently detectable genes.
- common01 and common10 change the BH threshold from 0.05 to 0.01 and 0.10.
- commonFC also requires an absolute fitted log2 fold change of at least log2(1.5) after the common BH threshold of 0.05. This additional effect filter is descriptive.

A separate R check rebuilds common BH counts for all 120 combinations using p.adjust and a second implementation of symbol eligibility. It also refits the first assignments after restricting the raw input matrices themselves to the same 10,484 features. This means library totals, TMM scaling, dispersion and tests are all recomputed. We retain the fixed common family throughout, without repeating the expression filter.

### Material and deposited-count sensitivities

For GSE330551 we retained the 15 Gene-labelled pairs. For GSE193309 we retained the 24 pairs matched by anatomical region. Each original permutation was restricted to eligible participants and the first 12 were taken again. Composition can change. These are outcome sensitivities without forecast comparisons. Separately we sampled 1,500,000 unmasked integer count units per library without replacement in the first assignment of each study. The target was chosen below the smallest available library total. We used sequential hypergeometric draws in native row order and three seeds per study. In both cases we re-applied CPM filtering, TMM, quasi-likelihood fitting and native BH correction. Subsampling estimated counts is a numerical stress test and does not reconstruct equally deep sequencing or harmonize upstream quantification.

### Biological descriptions

For each participant, average log2(CPM + 0.5) within each panel and subtract the matched control score from the lesion score. CPM uses the original deposited total before masking genes. All eligible pairs enter each study mean once. The percentile interval uses 10,000 resamples of participants within study. The additional reference score subtracts the within-sample median log expression of RPLP0, RPL13A, RPS18, PPIA, TBP, HPRT1, GUSB and YWHAZ. Leave-one-marker-out results use the primary CPM scale.

We selected pigmentation markers TYRP1, PMEL, DCT, TYR and MLANA from [Yang et al.](https://doi.org/10.3389/fimmu.2021.613031) and epidermal inflammatory markers IL36G, DEFB4A, S100A7, S100A8, S100A9 and PI3 using [skin expression evidence](https://doi.org/10.1111/bjd.14034) and [single-cell data](https://doi.org/10.3389/fimmu.2023.1250504). These small panels reflect a post hoc choice. The second overlaps the prediction model's marker set. Neither expression score is an independent assay of a pathway, immune cell abundance or causation. We did not use these retrospective analyses to change a forecast. Gene-level pigmentation contrasts use the original study-wide BH call as archived by V55.

## Table dictionary

- counts.csv reports numbers of available tests and scored genes per assignment.
- scores.csv and overview.csv contain draw-level and aggregated performance. Each of the 14 historical predictions is scored separately, then averaged. Each observation uses one validation group of 12. The 24-draw summaries include draw 1. Multiple draws overlap. The denominator is the number of scored genes. The mean number of hits is generally non-integer. Rates and absolute errors are fractions.
- direction.csv and orientation.csv contain draw-level and mean signed concordance, concordant and discordant significant fractions among the 3,619 common genes, their median signed and absolute log2 fold changes and log2 CPM, plus the significant fraction across all 10,484 tests. The sign refers to the original discovery direction, independent of statistical significance.
- common_refit.csv compares first-assignment counts after the BH restriction and after refitting on the common input family.
- extras.csv and extra_means.csv give the separate composition and thinning experiments relative to the corresponding original assignments.
- markers.csv gives unweighted patient means and percentile intervals by program for the full eligible cohort. The loo columns give the minimum and maximum when deleting one gene at a time. programs.csv and program_means.csv give separate summaries within the overlapping validation assignments.
- pigmentation.csv gives the archived first validation log2 fold change and BH-adjusted P value for each pigmentation marker. Source direction zero denotes exclusion from the source panel. The two draw counts track lower and higher significant lesion expression across 24 overlapping assignments.

Study, disease, control tissue, quantification pipeline and sample processing remain partially confounded. The analyses address specific alternative explanations. They cannot estimate an isolated causal disease effect. All original data remain at their repositories under their respective terms.
