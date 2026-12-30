# Paired RNA-seq risk v61.0.0

Can an apparent gain survive a different allocation of patients to roles? This extension uses archived comparisons. **The separate external experiment remains unevaluated.** No unrelated untreated cohort with verified paired integer counts was available.

* [Frozen V60 protocol](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v60-plan/V60-protocol) and unchanged hashes in plan/. Commit a10099acc4f4773336aabb39dbc7f8dca3f8df86.
* [Underlying analysis and Figures 1–4](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v60.0.0/V60). Use the ZIP for the complete prior workflow.
* [PairGuide CLI](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v59.0.0/V59/toolkit) accepts user probabilities. The research forecasts depend on V59.
* search/ and spain/ describe the extended screen. No expression outcomes entered this search. To update it install requests and follow the local notes.

## Regenerate the results offline

Use the [ZIP](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v61.0.0/V61-downloads/Paired_RNAseq_V61.zip) with original line endings. Extract into a short, writable path. Use 64-bit Python 3.11 with assertions. No R or network is needed after dependency installation.

    python -m pip install -r requirements.txt
    python -B reproduce.py

The two source tables in data/ are exact V59 CC0 copies. The scripts regenerate the following files in generated/.

* allocations.csv gives counts and fractions of combinations with Brier (B), absolute rate (A) and simultaneous gains. rho is the maximum transferable study mass. All uses the minimum across comparators for each loss. The mean columns average these minima for All. Gains are comparator minus VoomPlus in fraction units. Values above 1e-10 favour VoomPlus.
* variance.csv checks a finite product-law covariance decomposition. Each component includes squared weights. PSORT is the sum of its arms.
* coupling.csv bounds simultaneous gains on the QL endpoint under arbitrary dependence with uniform allocation margins. packing.csv and cover.csv give feasible masses and prices for each event and complement. Different optima can certify the same bound. The verifier checks all constraints and objective gaps. independent.py checks the aggregated results separately using integer arithmetic.
* Figure5.pdf plots these sensitivities. Read design.md before interpreting. Recombining overlapping splits cannot increase the number of observed patients.

## Prepare a new study

Use the [V59 ZIP](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v59.0.0/V59-downloads/Paired_RNAseq_V59.zip) with SHA-256 243f4966f67b45a53af06ee782fa3ebfd67bde57274c025e48fbe83d38cebc2f and follow its README through prepare. Use R 4.5.1, edgeR 4.4.1 and limma 3.62.1. Substitute the extraction path for V59 below. To test both designs with generated counts, choose a nonexistent TESTDIR.

    python -B exercise.py V59 TESTDIR

Check the frozen protocol first. Document independent enrolment, treatment and washout, permissions, reference, units and source. A technical run cannot make a cohort eligible. Reserve 61000024 and 61000060 for tests. The full protocol requires 30 pairs. At 24–29 pairs only the exploratory run without the 12-person guide is available. Run each stage separately.

1. After prepare, document eligible pairs, order and hashes before predictions.
2. After lock, publish the allowed prediction digests with a timestamp before scoring. If terms prevent this, stop.
3. Only then run score. Inspect assignment-level scores separately from additional disjoint blocks. Software cannot verify chronology, consent, cross-study identity or treatment status.


Eligibility and independence require source documentation before running this procedure. Use a new folder. Provide counts.csv with a first column called symbol, one column per library and integer values, preserving the full testing family including unmapped genes (empty symbol). Supply pairs.csv with exactly subject,lesion,control in that order. Each row is one verified patient with the exact sample column names. Never infer pairs by ordering. Use a numeric accession suffix and check it does not collide with the historical series. Use a private work directory.

    python -B external.py prepare V59 NEW ID CSV_DIRECTORY
    python -B external.py lock V59 NEW ID CSV_DIRECTORY
    python -B external.py score V59 NEW ID CSV_DIRECTORY

Original software is MIT. See RIGHTS.md for the exact scope of the CC0 dedication.
