# V55 | External assessment of an archived projection

The candidate is the Projected rule in [V54](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v54.0.0/V54). Read the [plan](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v55-plan/V55-protocol) and [prediction digests](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v55-predictions/V55-protocol/PREDICTIONS.sha256) recorded before the five new outcome fits. These Git tags document the analysis sequence. This was a secondary study on public data.

## Reproduce

Download the [tagged ZIP](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v55.0.0/V55-downloads/Paired_RNAseq_V55.zip), preserve file bytes and extract to a new local folder. Use 64-bit Python 3.11 with assertions enabled. Then run

    python -m pip install -r requirements.txt
    python run.py check
    python plot55.py

Check is offline after installation. It reads expected/ for all 18 prediction rules, reconstructs both decision tests and verifies the original prediction records and stacking weights. The plot command redraws the new study figure. To check the mathematical examples, including the exact certificate calculations, run

    python run.py theory

For full reconstruction start from a clean extraction. The complete command is

    python run.py full

The full command also needs Rscript on PATH, edgeR 4.4.1 and limma 3.62.1 plus dependencies including locfit installed in the R library or in lib/. The reference environment was 64-bit Windows, Python 3.11.4 and R 4.5.1. Use the archived versions because the historical R code checks them. Three R workers run within a study. Memory, network and numerical-library behavior can differ by platform. A full reconstruction retrieves the V52 ZIP by SHA-256, reconstructs all five target matrices, makes all predictions before fitting, fits 120 validation panels, recomputes scores, runs the explanatory calculations and compares tables. Count data and metadata remain at source. No sequencing reads are needed. The original source list, pilot forecasts, coefficients, bin cutoffs and stacking weights are fixed inputs.

Caches can be supplied before a full run. Set ARCHIVE to the full path of Paired_RNAseq_V52.zip. Put the exact downloads listed in skin/sources55.csv and geo55/sources.csv beside their respective manifests. Public records are mutable. If a digest fails, obtain that snapshot or investigate and document any source revision in a separate version. Keep newly generated working data private.

## Training provenance

The V54 estimation programs are included verbatim where needed. The historical five-study coefficient table is results/parameters.csv. To reconstruct the Stack quadratic loss matrix independently, use python code/stack.py PATH_TO_COMPLETED_V54 with a completed V54 full run. No outcomes from the V54 test series enter the stack. The optional audit/check55.py uses completed runs of V55 and V54 and requires original file times. Use the command shown in that script.

Study assignments are paired and overlapping across repeats. See DICTIONARY.md and the cohort notes for units and limits. The separate reporting and fixed-rank analyses are retrospective theory experiments. The file plan/Exploratory.md describes the earlier V54 work. The decision rule for this release is in plan/Protocol55.md. Original code is MIT licensed. For data terms see RIGHTS.md.
