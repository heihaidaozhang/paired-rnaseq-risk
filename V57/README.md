# V57 | Comparing replication forecasts across validation sizes

The two-study psoriasis reversal criterion failed. In the newer hidradenitis transfers neither direction reversed the joint comparison. Larger panels more often favoured the higher-rate method in relative Brier performance than changed the joint winner. All contrasts subtract Gene from its comparator. The underlying statistical event is allowed to change with panel size. This workflow tests fixed forecasts. It does not estimate the accuracy of a retrained model.

## Start with the results

Download [the release ZIP](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v57.0.0/V57-downloads/Paired_RNAseq_V57.zip) and unpack into a new directory. Preserve bytes and use CPython 3.11.4 with assertions enabled. The first five commands work without R or patient records. After package installation no network is needed for these checks.

    python -m pip install -r requirements.txt
    python reproduce.py check
    python diagnostics.py
    python figures.py
    python compare_panels.py example.json

The last command compares two models from fixed forecasts and two known half lists without individual full-panel labels. For your own JSON give q and p as candidate and reference probabilities (pilot rows, genes in identical order), x1 and x2 as binary vectors of half calls and k, r1, r2 as the full count and its two overlaps. The output distinguishes a forced joint winner, the absence of any strict joint winner, and a comparison requiring more information. In the nine-gene example the half average favours the reference, the full count alone leaves the winner unresolved, and both overlaps force the candidate to win. The computation is retrospective. It cannot infer unknown future margins.

## Recreate the analysis

Use R 4.5.1 with Rscript on PATH, edgeR 4.4.1, limma 3.62.1, locfit and dependencies available in the R library or lib/ at the extracted root. The reference operating system is 64-bit Windows. Use the exact numerical package versions. A change as small as one unit in the last place can change the frozen 10-decimal digest. Use Windows LANG and LC_ALL set to en_US.UTF-8. Set WORKERS and NEW_WORKERS to 1 for sequential execution on a low-memory host. Allow several GB of free storage. Run from a fresh extraction.

    python reproduce.py full

This calls prepare then fit, scoring, comparison and plots. For separate steps use python reproduce.py prepare followed by python reproduce.py fit. The score action can be used after successful fitting. The compare action reads the regenerated outputs. A full run first downloads the pinned V52, V54, V55 and V56 ZIP versions and verifies their SHA-256 digests. The upstream importers and frozen_importers/prepare.py retrieve public files. If GEO records change, inspect their digests before proceeding. Never replace the frozen digests to make a comparison pass. A subsequent fit verifies input and forecast hashes before R analysis and refuses to overwrite fitted panels. In a completed run see audit/README.md for independent recomputation of the tables from saved tests. The earlier article analyses and earlier figures are reproduced by [V56](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v56.0.0/V56).

## Design and interpretation

* [Historical plan](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v57-plan/V57-protocol) fixes the eight previously evaluated series. [Separate transfer plan](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v57-external/V57-protocol) fixes four additional targets. See plan/ and external/ for the paired assignments and forecasts represented by hashes. The supplementary HS transfer explicitly allows a smaller remote cohort, separately from the local minimum of 18. The two transfer tasks depend on each other.
* frozen_importers/COHORTS.md documents metadata sources and exclusions. Repeated assignments reuse participants. The two 6-person halves are complementary and the union is refitted. Technical checks use the same source observations. No assignment is a new study.
* expected/results and expected/additional each hold four tables. scores.csv contains the primary endpoint by study, assignment, method and role (A, B or full). n is the mapped scoring denominator. count and observed give concordant calls and their fraction. forecast is the mean probability. bias subtracts observed. brier and mae average squared gene error and absolute panel rate error over pilots. auc, ap, p100 and lift describe ranking. Undefined metrics are blank. covered checks the frozen count interval. moved indicates any SafeGene adjustment, shared by the methods on that assignment.
* contrasts.csv gives candidate minus Gene. db and da mean Brier and absolute rate differences in fraction units. 6 averages the two losses, 12 uses a single pooled fit. QL uses directional edgeR BH 0.05. voom changes the fitting method. strict and relaxed use BH 0.01 and 0.10. effect adds absolute log2 change at least one. common recalculates BH within the intersection after separate fits. reverse is Gene to candidate on both losses. strict as a column also requires separate wins for Gene in both halves. opposite reverses the comparison. flipB and flipA allow either direction for one loss. gap is the mean probability difference. rate_term and alignment sum to change in Brier contrast. predicted_gain flags the higher-rate method gaining relative Brier performance, with the locked product tolerance.
* bounds.csv covers Main versus Gene. b_count and b_overlap give sharp Brier endpoints under the two levels of information. See theory/PRIOR_ART.md for the scope and swap conventions. summary.csv reports first, repeat (first 12, including first) and separate (first-permutation disjoint blocks including first). Event counts are sums. mean_dual and mean_opposite classify signs after averaging. Missing additional blocks contribute no new evidence. diagnostics.py also shows a descriptive post hoc extension of the bounds to the opposite direction.
* RIGHTS.md and CC0_TABLES.csv identify all newly dedicated aggregate results. Original code is MIT licensed. The input sources retain their own terms.
