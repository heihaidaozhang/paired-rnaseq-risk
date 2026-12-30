# Paired RNA-seq risk v60.0.0

This release asks how reliably a gene-level gain translates into lower error in the total fraction of replication calls. VoomPlus was selected after V59. The V60 external test remains **unevaluated**. No eligible new untreated baseline count cohort with verified pairs was obtained. Previous applications and two technical replays cannot satisfy that test.

* [Frozen protocol and digests](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v60-plan/V60-protocol), commit a10099acc4f4773336aabb39dbc7f8dca3f8df86.
* [Original study implementation and historical inputs](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v59.0.0/V59). The models and training coefficients are unchanged. See plan/frozen.sha256 for exact V59 file hashes.
* [PairGuide 0.1.0 for your own forecasts](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v59.0.0/V59/toolkit). The CLI and its seven tests are included under toolkit. This general-purpose tool does not supply the study forecasts.
* Read the two screening directories and theory/README.md for search limits, funding of guide panels in loss units and prior work. Screening metadata identify source repositories. They are not patient records.

## Start with the offline audit

Use an extracted copy of the versioned ZIP with original line endings in a short writable directory. On Windows x64 we used CPython 3.11.4 with assertions enabled.

    python -m pip install -r requirements.txt
    python -B reproduce.py

The audit checks digests, reproduces 15 summary tables using prior releases and the replay scores, independently checks primary arithmetic, exercises 600 transport problems and 200 pricing games, and renders the figures. The two components in the sixteenth table need the original fitted arrays. Offline tests check their sum and bounds. The input tables under data are unchanged CC0 copies with version and digest recorded in CC0_TABLES.csv. The two previous releases use the same losses in the overlapping skin comparisons. The comparison script checks agreement and counts each once.

## From counts

Use the [pinned V59 ZIP](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v59.0.0/V59-downloads/Paired_RNAseq_V59.zip), SHA-256 243f4966f67b45a53af06ee782fa3ebfd67bde57274c025e48fbe83d38cebc2f. In that directory follow V59 README through prepare and fits. R 4.5.1, edgeR 4.4.1 and limma 3.62.1 are required. For older non-psoriasis outcomes see the V58 workflow. Return to this directory. Replace V59 with the path to that extraction.

    python -B partition.py V59 rebuilt
    python -B trial.py prepare V59 work1 197056
    python -B trial.py lock V59 work1 197056
    python -B trial.py score V59 work1 197056
    python -B verdict.py work1 rebuilt
    python -B theory/check_replay.py work1

Repeat the final five commands with work2 and 268958. Rscript must find both packages in its library or in a lib directory inside each work folder after prepare. Use WORKERS=1 for low memory. The V60 seeds differ from V59. These two replays use the archived donor order and previously examined cohorts. They test software and allocation sensitivity. No expression file belongs in the public archive.

## A new complete cohort

Eligibility and independence require source documentation before running this procedure. Use a new folder. Provide counts.csv with a first column called symbol, one column per library and integer values, preserving the full testing family including unmapped genes (empty symbol). Supply pairs.csv with exactly subject,lesion,control in that order. Each row is one verified patient with the exact sample column names. Never infer pairs by ordering. Use a numeric accession suffix and check it does not collide with the historical series. The complete trial interface requires 30 or more pairs. No reduced cohort was evaluated.

    python -B external.py prepare V59 NEW ID CSV_DIRECTORY
    python -B external.py lock V59 NEW ID CSV_DIRECTORY
    python -B external.py score V59 NEW ID CSV_DIRECTORY

Stop after prepare to record the input lock and eligibility. After lock publish the allowable prediction digests and timestamp before score. Do not publish participant identifiers or working matrices. Scoring verifies the digests. Inspect summaries. A conditional arithmetic result cannot establish external eligibility. The new-cohort wrapper is provided for reuse, not as evidence of new validation.

## Reading the results

Study codes use the GEO suffix except 145091 and 145092 for PSORT-D and PSORT-R. The separate treated study is 132195. All errors are fractions. Positive gains mean lower errors under VoomPlus or the named procedure. Twelve allocations share participants.

* expected/means, contrasts and joint give model means, gains and counts of strict joint wins. The QL endpoint has sixteen applications, with sensitivity endpoints for six. The two PSORT arms and two reciprocal auxiliary transfers each form one analysis cluster in cluster.csv. The 14 clusters are a weighting convention. They do not imply statistical independence.
* partition splits Brier errors into squared mean and centred components. sensitivity shows the smallest weight transfer erasing a gain. Infinity concerns only the finite set of represented studies. transport and portfolio compare procedures in the three skin studies that support both guide sizes and additional sensitivity sets.
* replay contains the archived technical test scores, decisions, switches and prediction digests. The eight tables named with study numbers give V60 replay summaries. criterion records the conditional arithmetic test. The two replays are ineligible for external validation.
* The non-psoriasis stress tests include different designs, two reciprocal applications and an inferred donor grouping. They are not new psoriasis cohorts. Do not pool the search counts from different archives.

Original code is MIT. Only the listed team-created tables have the CC0 dedication. See RIGHTS.md.
