# V54 | Patient information and replication risk

How much does observing six extra participants tell us about a disjoint 12-pair panel? Three previously unscored external studies, a smaller sensitivity series, five development series, and finite experiments on a fixed patient archive. All results describe a selected gene list and a thresholded statistical event. The primary interaction model passed **0 of 3** external first assignments against both equal-cost controls. Do not select a winner on these targets and claim fresh validation.

## Run

Download [the tagged ZIP](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v54.0.0/V54-downloads/Paired_RNAseq_V54.zip) and extract it into a new writable directory. Preserve original bytes. From there run

    python -m pip install -r requirements.txt
    python run.py check
    python code/plot.py

Check uses aggregate data and no network after installation. It tests the joint-risk dual, the binary bound and synthetic tensor channels, reconstructs aggregate.csv from all score tables and checks the partition minima and recorded local hashes. Plot redraws the comparison. It does not refit an assay. For full reconstruction run once per fresh extraction

    python run.py full

Tested with 64-bit CPython 3.11.4, Windows, Rscript 4.5.1 on PATH, edgeR 4.4.1 and limma 3.62.1 with their dependencies (including locfit). Install the R packages in a visible R library or copy installed packages to lib as in the V52 release. Use the archived versions for exact digests. Do not disable Python assertions. Three R workers fit panels. Different numeric libraries, BLAS, optimization or rounding may affect digests and borderline ties. Compare the numeric results before interpreting any failed hash. Keep the working directory on a local filesystem with reliable timestamps.

The full command downloads the pinned [V52 archive](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v52.0.0/V52-downloads) and selected public GEO inputs. It rebuilds five development count matrices, reuses the frozen source and archived development labels, refits the logistic rules, reconstructs four new series, locks predictions and computes 96 paired QL analyses. It scores the predictions, checks the linear programs, redraws the figure, independently recalculates the three external score sets and compares the results with expected/. This is a reconstruction from public counts and historical inputs, not a reanalysis from FASTQ. A full rerun creates patient-derived local working files. Keep those private.

For offline input reuse set ARCHIVE to the local V52 ZIP and PREVIOUS to the absolute V52 working directory containing raw/ and metadata/. Put the files named in geo54/sources54.csv directly in geo54/. SHA-256 is enforced. If an online record has changed, obtain its matching snapshot. Never bypass a digest. The NCBI Gene symbol lookup is frozen for repeatability. See geo54/COHORTS.md for provenance. Checksum comparisons refer to file contents, not a trusted timestamp.

## Design and outputs

The original local plan is in plan/. The record/ folder holds pre-scoring manifests, with the machine-specific path prefix removed from the V52 R script name. Each main forecast was frozen before its own outcome fit. Projected, GeneProjection and Flat were developed after seeing ARROW. The full command computes them ahead of scoring for convenience. It cannot reproduce historical blinding. Fitted probabilities are pilot-specific. Tables average scores over the 14 pilots. Read DICTIONARY.md for units, study roles and exclusions. The source release supplies the common endpoint and the 13 matched patient compositions. Files in review54/ and atg54/ document mathematical checks. See RIGHTS.md before reuse.
