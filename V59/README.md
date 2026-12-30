# Does an extra panel improve selection of RNA-seq replication forecasts?

This is the reproducible analysis for the V59 paired RNA-seq study. For your own paired data see [PairGuide](toolkit/README.md), a separate CLI with synthetic inputs. The research scripts include frozen discovery forecasts and a specific patient allocation scheme.

## Main question and answer

A laboratory has two candidate forecasts of which genes will pass a directional test in twelve new pairs. Would six more patients help choose between them? In the held-out PSORT-D group, following the six-person winner increased mean Brier loss by 0.00258 and absolute rate error by 1.37 percentage points relative to both prespecified defaults. This result concerns a particular decision rule. An optimal user of extra information can always choose to ignore it.

* The [plan](plan/Protocol.md), [PSORT-D lock](freeze/predictions.csv), [implementation clarification](plan_note.md) and [treated skin extension](residual_lock/Design.md) are dated in tags v59-plan, v59-lock, v59-clarification and v59-residual. PSORT-D and PSORT-R are enrollment groups within the same UK study. Treatment, batch, tissue and sequencing differences limit interpretation. See psoriasis/COHORTS.md and residual/COHORTS.md. The extra GSE132195 analysis uses harmonized NCBI counts, not the submitter's TPM table.
* The primary endpoint is edgeR quasi-likelihood (QL) BH at 0.05 in the discovery direction. Effect adds absolute log2 change at least one. Voom changes the testing procedure. Keep the three endpoints separate. Development and proxy choices stay fixed across endpoints. Multiple assignments and pilots reuse observations.
* The 12 historical targets from V58 were examined before this project. The four psoriasis applications here are retrospective. PSORT-D is the held-out group. GSE132195 is a separate post-plan stress test. No clinical utility, causal mechanism, or savings in numbers of patients are inferred.

## Offline audit

Use a short writable path. Keep Python assertions enabled. Extract the full ZIP with line endings unchanged. Install requirements with CPython 3.11.4 (64 bit). Run python reproduce.py check with dependencies installed. This checks file hashes, reconstructs choices from aggregate scores, tests theory including independent rational arithmetic and generates vector figures in paper/figures. It does not download or refit any study. To test PairGuide, install R and edgeR, enter toolkit, and follow its README.

## Rebuild from counts

Our host was Windows x64 with Rscript 4.5.1, edgeR 4.4.1 and limma 3.62.1. Install compatible binary packages and dependencies in that R library or in a private lib directory in the research root. For a low-memory host set WORKERS=1. Network access to GitHub, GEO and BioStudies is required. Use a fresh extraction.

    python reproduce.py prepare
    python reproduce.py fits
    python reproduce.py score
    python reproduce.py compare
    python figures.py

Alternatively run python reproduce.py full. The upstream public releases (52, 54, 55, 58) are SHA-256 pinned. This workflow begins at the archived pilot and development coefficients. For retraining the calibrations use the version 58 workflow. Working matrices and patient fits remain local. The historical permutation scheme is retained where outcomes were known. The analysis checks held-out predictions at nine decimals before target scoring. A changed repository file, package version or numerical platform can fail a check. Diagnose the cause instead of updating locks. Never reuse stale private fits with changed data. Source count matrices and clinical data are excluded.

## Reading expected/

Each CSV has a header. Study codes are GEO digits, except 145091 (PSORT-D) and 145092 (PSORT-R). In all summary files "mean" uses assignments 1–12. Block2 is PSORT-D assignment 13, disjoint from 1 only. Units are fractions, except for counts and explicitly labelled quantities.

* scores and target give per-role losses and mean twelve-person performance. A and B are complementary halves of full. aux is the training-free local feature panel. guide6 and guide12 are extra panels disjoint from full and aux. The smaller guide is nested.
* choices and policies describe decisions for each metric. main=1 selects MainCal. For summary rows main is a count. margin is MainCal loss minus GeneCal loss. regret is loss minus the better realized candidate loss. A positive gain in gain.csv is a lower loss with a guide. The empirical break-even charge is measured in loss units per additional pair. Negative values cannot justify positive costs. gate compares selective recruitment with random purchase at the same expected patient count. sign_budget is a retrospective contrast against the better constant choice. Its radius is the positive margin before a perturbation of the two group contributions could erase superiority, not an uncertainty estimate.
* proxies and clarification show the protocol and implemented rate proxy margins. All choices agree. proxy_definition is a second arithmetic check. Stability and switches count strict sign changes on each metric, either and both jointly. A is absolute rate error in those tables.
* biology and association describe the five planned applications. partial is a post hoc six-application rank analysis controlling for epidermal score and the log ratio of paired library sizes. Paired bootstrap intervals are descriptive.
* residual_* includes only GSE132195. Local and PSORT-R feature sets use different common genes. With PSORT-R features the six local participants act as guides. The local design cannot allocate an extra six. Keep the two designs separate.

See RIGHTS.md for terms. Original code is MIT. Only listed team-created tables are dedicated under CC0 1.0.
