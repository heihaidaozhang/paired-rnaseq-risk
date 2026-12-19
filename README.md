# Patient budgets and variance correction in paired RNA sequencing

V51 is a computational study of risk estimates for replication forecasts. Each block consists of 12 paired participants. Its pilot forecast uses an independent discovery sample and the first six block participants. The replication fraction comes from the entire block. Scores cross pilots with other blocks.

The central distinction is between estimating squared error for the next observed panel and for the average across future panels of the same size. A positive gain in these tables means that full variance subtraction improved squared agreement with a disjoint reference relative to the raw estimator. It does not mean the underlying predictions improved. A single discovery can strongly influence this comparison.

## Quick replay

Use a fresh extraction on a short path, without changing line endings. The tested analysis environment is 64-bit Python 3.11.4 on Windows with the versions in requirements.txt. Use Python assertions. For the independent R calculation use R 4.5.1 on PATH. Run from the top-level directory.

    python -m venv .venv
    ./.venv/Scripts/python.exe -m pip install -r requirements.txt
    $env:PYTHONUTF8='1'
    ./.venv/Scripts/python.exe run51.py --r --sim

The default command without flags checks the manifest, verifies exact finite laws, computes all main V51 comparisons from compact summary arrays, writes plots and checks tables against expected. The --r flag re-evaluates the QL contrasts, shifts and patient perturbations, and exhaustively enumerates weight decisions at six blocks in a separate R implementation. The --sim flag repeats the four 48-participant simulation cells. These options are offline once dependencies are installed. Figure 2 shows the original studies. Its source is figures.py in the original replication archive. The remaining figures come from fig51.py. The printed final PASS line counts validated result tables.

The directories legacy/original and legacy/extension in the public repository are earlier offline analyses. They correspond to the original study and first revision. Use their respective working directories and the same Python environment to run reproduce.py and run50.py --r --sim. The supplement ZIP of V51 alone does not include those directories. See NOTICE.md for details of the public snapshot.

## Refit the two latest series

Use a fresh extraction and network access to NCBI GEO. Prespecified versions are edgeR 4.4.1, limma 3.62.1 and DESeq2 1.48.1. The first two can be installed locally into lib as in the original analysis. The per-study fits also require the normal dependencies for these packages. Use an R library accessible to Rscript. The pinned earlier package revisions are listed in the original archive. This route checks downloaded metadata and matrix digests. If NCBI changes a file, review it before making a new lock.

    python run51.py --external --workers 2

The external action downloads GSE93326 and GSE150961 and tests recovered fixed-list summaries. It uses no original study files beyond the bundled summaries. The remaining comparisons still use those summaries. DESeq2 models are fitted serially to reduce peak RAM. Empty discovery lists have no score. New outcome data never fit the calibration maps.

## R example starting from public counts

Use a separate directory or extraction from the full reconstruction. Install the package with R CMD INSTALL pairRisk_0.2.0.tar.gz if desired. The demonstration sources the same code directly. From this directory run

    python demo51.py
    Rscript demo51.R

The first command downloads GEO metadata and counts, checks the locked hashes and writes local pairing keys and assignments. The second reads the deposited matrix into paired matrices, validates participant disjointness, refits discovery, pilots and outcomes with edgeR, and checks the eligible list and all eight block-level forecast and outcome values for the first pancreas partition against the archived study. Do not upload local pairing or count files.

## Full historical reconstruction

To regenerate every input use a fresh Windows extraction of each of Additional files 3, 4 and 5 in separate directories. Run the full command in Additional file 3 and retain its fits. Next run the raw command in Additional file 4, pointing at the first directory. The original study needs its matching version of the annotation. The public offline directory omits that third-party snapshot. In Additional file 5 or a new copy of this repository run

    python run51.py --prior "D:/analysis/original" "D:/analysis/extension" --workers 4

This route requires the completed fits of both earlier analyses and their input matrices. It runs the 100 completely random redraws, conditional skin resampling, individual replacements, new studies, Wald pilot fits, table checks, R comparisons and new simulation. Allow several GB of free space and substantial CPU time. Fewer workers reduce memory use. The bootstrap refits each changed pilot and outcome with independent position labels, preserving a paired specimen as the resampling unit. Bootstrap positions can repeat original identities. The separate replacement analysis never duplicates a person within a partition.

The initial study locks and two subsequent specifications are internal records of analysis order. They are not public registrations. The local history screening record is reported, but reconstructing it requires the earlier project inventories. Reconstructing the original historical forecast training is outside scope. The coefficients are fixed. The archive does not establish population coverage or offer clinical predictions.

## Study records

- [GSE154200](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154200), paired skin lesions and non-lesional tissue
- [GSE190923](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190923), ECHO
- [GSE201284](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201284), prostate tumour and benign tissue, deposited fractional estimates
- [GSE96783](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96783), URECA
- [GSE181143](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181143), whole blood
- [GSE292059](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292059), nasal samples
- [GSE93326](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93326), pancreatic epithelium and stroma
- [GSE150961](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150961), paired rectal biopsies

Original project code uses the MIT license. Data, external packages, annotations and publication materials are outside this grant. See the data dictionary and NOTICE.md.

The post hoc pair-reference calculation in common51.py uses all disjoint two-block references to compare budgets. Within any budget, this changes every method's loss by the same amount. See dictionary51.md for the distinction between loss and pairLoss. fetch51.py verifies downloaded files against new51.lock before analysis. An incomplete download will be retried. A persistent digest mismatch requires checking the upstream version.

