**Public offline snapshot.** The original instructions below also describe the full journal supplement. See ../../NOTICE.md for omissions in this copy. Use the top-level R package.

# Replication risk in paired RNA sequencing

This package reproduces the statistical analysis of a fixed forecast. Run all commands from a fresh extraction. Retain the line endings in this zip. Python assertions must be enabled. Suffixes in the filenames preserve the original checksums and the order of internal analysis plans. No registration or external blinding is implied.

## 1. Offline analysis

Use 64-bit Python 3.11.4 on Windows. Create a new environment and install the pinned versions in requirements.txt. In PowerShell run

    python -m venv .venv
    ./.venv/Scripts/python.exe -m pip install -r requirements.txt
    $env:PYTHONUTF8='1'
    ./.venv/Scripts/python.exe reproduce.py

The program first verifies checksums.txt. It recalculates the study comparisons from compact fixed summaries, checks calculations using a second formula, runs the 24 simulation settings and exact rational checks, compares 12 tables with expected results and generates four vector PDF plots in replay. It also writes intermediate diagnostic tables. Expect a final PASS line. Allow several minutes. The 16 check fits and block-level transcriptome counts require the full run below. Offline replay does not prove that count fitting was reproduced.

The archive includes no expression matrix, restricted sequence data, name, address, public sample accession list or participant-level clinical records. Numerical indices in layout caches describe the randomization only. The cache contains the design positions, fixed feature indices, forecasts, block outcomes and bit-packed feature indicators. The gene annotation file is the frozen human gene information table used for the mapping in GSE96783. Its SHA-256 is recorded in extension.lock. A live annotation download could change the mask.

## 2. Full reconstruction from public count matrices

Use a second fresh extraction on a local Windows disk. Allow 8 GB of free space and at least 16 GB RAM for eight workers. Fewer workers reduce peak memory. Install the Python environment above. The historic lock compares bytes, including Windows text line endings. The tested system uses R 4.5.1, Rtools45, edgeR 4.4.1, limma 3.62.1, locfit 1.5-9.12, statmod 1.5.1 and lattice 0.22-7. Have Rscript, curl.exe and tar on PATH. Preinstall the last three R dependencies. To build pinned edgeR and limma from the two source revisions in revisions.txt into a local lib directory, run the PowerShell helper in a fresh directory.

    $env:PYTHONUTF8='1'
    $env:LC_ALL='en_US.UTF-8'
    $env:LANG='en_US.UTF-8'
    ./install48.ps1
    ./.venv/Scripts/python.exe reproduce.py --full 8

Use --prepare instead of --full 8 for data retrieval, pairing and lock verification alone. A full run can reuse files fetched by --prepare. It needs an empty fit path. Four series are retrieved from NCBI GEO. SOFT metadata and six submitted matrices are checked against the original lock files. The paired source tables are reconstructed locally. The exact byte checks are intentionally strict. If a provider updates a file, retain the diagnostic and compare versions before making any change. Do not regenerate the locks to force a match. For a different operating system, prefer the offline route. The raw inputs are the submitted count matrices, including fractional RSEM estimates for GSE201284, not primary sequence reads.

The full route performs 1,204 fits (449, 353, 145 and 257), including one discovery fit and one pooled and one validation fit for each of the 600 block assignments. It also refits four selected designs in each study using a separately coded design matrix. It compares 14 tables including validation_qc.csv and refit48.csv. Use --from-fits only with completed fits, their original inputs and refit48.csv. This will repeat the post-fit stage. A local working directory after a full run contains participant-related metadata downloaded from GEO. Keep it separate from any redistribution package.

## 3. Traceability

- plan48.md and plan.lock record the first three applications. extension48.md and extension.lock add URECA after the empty primary discovery. Use reproduce.py to ensure that the extension is included.
- design48.py, extend48.py, riskdesign47.py and markers43.py construct the layouts and control masks. A few inherited functions in locked source files concern older applications. The entry point never invokes those analyses. count48.R, fit48.py, gather48.py and independent48.R fit and check the paired models. The coefficients in gather48.py are fixed inputs. Historical forecast training is outside this package.
- statistics48.py, person48.py, risks47.py, moments47.py, boundary48.py and sensitivity47.py estimate the risks, compare controls and assess uncertainty. In particular, the mse field in scores48.csv denotes mean squared disagreement with a noisy reference. absolute_loss.csv gives the alternative calculation with the estimated variance of the reference removed.
- diagnose.py independently computes pair scores and gains using residual products and the feature covariance decomposition. qc.py checks the transcriptome-wide calls from completed fits. verify_math.py, exact48.py and switch48.py check finite laws. coverage48.py simulates participant archives. figures.py draws all plots from numerical results. See the data dictionary in Additional file 2.
- Exact matches are required for input digests. Numeric tables use absolute tolerance 1e-11 and relative tolerance 1e-7. The raw route separately checks the summaries with tighter thresholds. The original scripts also compare the overlap formula with all feasible complementary assignments.
- Public data are available from https://www.ncbi.nlm.nih.gov/geo/ under GSE154200, GSE190923, GSE201284 and GSE96783. Annotation provenance is the NCBI Gene human gene_info table. See https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/ for current versions. Third-party data and packages retain their own terms. See the repository LICENSE and NOTICE.md.

