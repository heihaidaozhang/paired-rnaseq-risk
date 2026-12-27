# Reproducing the count-level analysis

## Runtime and separation of routes

Use the extracted directory as the working directory. Keep the original ZIP read-only. The offline route already has all derived score inputs. The raw reconstruction consumes only public count files, the recorded design, original source targets for checking, and reference outputs for comparison. Before count processing it moves the packaged target scoring inputs into `prefit/` within the fresh working copy. Only the historical source score file remains for comparison. The final check regenerates the inputs in `replay/`. Keep the two modes in separate extractions. Use a separate fresh extraction for the raw route. File-level checks of the distributed archive are intended to run before reconstruction replaces anything.

Use a 64-bit, little-endian operating system. The reference system used CPython 3.11.4 and R 4.5.1 on Windows, with a compiler toolchain for source installation. Use a new virtual environment. Keep R, Rscript and the compiler tools on PATH. Plan for at least 30 GB of free working storage and a long CPU run. Two workers are the default. On constrained systems start with one. Do not interpret the choice of worker count as part of the model.

```text
python -m pip install -r requirements.txt
python run.py verify
python scripts/environment.py --install
python run.py raw --workers 2
python run.py figures
python run.py audit
```

Installation compiles the checked R sources into the local `lib/` directory. Skip the installation command if exact versions are available and `python scripts/environment.py` verifies them. To supply a mirror of the five tarballs use `--r-source-cache FOLDER` with the installation command. To supply a local mirror of the 36 GEO files use `--input-cache FOLDER` with raw mode. Preserve the relative paths in `payload/sources.csv`. A source edited since collection may fail byte verification, even when an edit appears minor. Record the new version and compare it separately. Do not quietly suppress a failed check.

## Optional public series audit

The main workflow takes the historical inventory and the reviewed population classifications as inputs. To inspect whether their series-level evidence can be recovered from NCBI, run `python scripts/lineage_records.py --download` from the review bundle root. This optional step fetches 332 GEO series descriptions, with bounded concurrency and locally cached copies in `work/public_records/`. Alternatively provide the 332 original files (S followed by the numerical accession and .txt) with `--cache PATH` and omit `--download`. A regenerated `checks/public_records.csv` flags edits and shared identifiers. The script stops on record changes so they can be examined. It checks linked publications, explicit trial and series references, BioProjects and public sample accessions. It does not repeat the original historical file search or the separate BioSample and experiment identifier inventory.

The archived descriptions alone miss the reuse of GSE58558 participants. Review the linked publications and population review before interpreting the numerical decision columns. The earlier 16-pair analysis of GSE58558 is a project provenance statement. No historical participant file is required for the reviewed classifications.

## Raw stages and safe recovery

The stages below give the normal order. After installation use these commands instead of the single raw-mode command for a staged run. A step can be repeated after an interrupted process has ended. Keep the same directory, version and inputs. Avoid concurrent runs on the same jobs.

```text
python scripts/raw52.py prepare
python scripts/check_matrices.py
python scripts/raw52.py --workers 2 source skin
python scripts/raw52.py --workers 2 main redraw influ
python scripts/raw52.py --workers 2 mix finite swap precise
python scripts/raw52.py --workers 2 panels
python scripts/raw52.py check
python scripts/fit_audit.py
Rscript --vanilla scripts/assay_audit.R
```

* `prepare` checks all 36 downloaded files, reads both members of each selected pair and verifies 12 binary matrices. The optional check rereads count columns independently. The source table used named row positions. The historical index and the post-result population review are manual audit inputs. They are not derived from the expression measurements. See `payload/population_review.csv` and `payload/lineage_catalogue.csv` for the complete classification. GSE283313 uses an XML workbook reader.
* `source` repeats 29 paired assays in GSE154200 and checks the 5,141 selected features, signs, 14 vectors of probabilities and 14 vectors of historical outcomes. `skin` runs 312 target assays, including the two subgroup views of GSE306437.
* `main` includes 645 discovery, pilot and validation jobs. `redraw` repeats discovery with 24 full draws per study in 2,040 jobs. `influ` replaces participants with the designated spare in 720 jobs. `mix` executes 301 unique panels. `finite` runs 1,536 assays on 32 additional assignments in three studies. `swap` performs 2,496 affected assay jobs in the transfer sensitivity. `precise` reruns the conditional-error check with 128 new assignments per evaluable study and 6,144 more assays.
* `panels` checks the assignment schedule and executes 103 batches. Complete batches retain a checksum for each full assay array and the exact packed outcome calls. They are verified before intermediate assay files are removed. To split this step into ranges, use `python scripts/panels.py run --workers 2 --start 0 --stop 10`, then the next ranges with an inclusive start and exclusive stop until 103. After all ranges run `python scripts/panels.py export` once. Check all batches before proceeding.
* `check` reconstructs the scoring files, repeats 27 diagnostic fits to recover the original BH thresholds, regenerates tables, compares with expected outputs and invokes the base-R checks. `python scripts/fit_audit.py` additionally compares all 33,811 scheduled fit digests with the reference platform. The last column of `fit_checksums.tsv.gz` covers the base job completion marker or the extended job's packed calls.
* `assay_audit.R` fits 28 sentinels twice each. Inspect the complete `checks/sentinel.csv`, including alternative encodings, after it finishes. Several alternative fits differ numerically even on the reference system. A nominal-encoding success message does not imply every alternate encoding met the numeric tolerance.

## Historical development check

[DEVELOPMENT.md](DEVELOPMENT.md) is a separate route that requires no new study outcomes. In a clean extraction run `python run.py history`. For a complete historical reconstruction, use the additional input and assay steps listed there. These 720 historical assays do not enter the V52 count of 33,811 jobs.

## Optional audit in a second computing environment

Read plan/Portability.md first. Use a separate fresh extraction. Do not run these checks inside either full reconstruction. Install the dependencies as in the full route. The three commands below check the release files, rebuild and verify the 12 matrices, and repeat 986 fits for the two primary comparisons and their original skin assignments. The optional input cache argument for preparation has the same meaning as above.

```
python run.py verify
python scripts/raw52.py prepare
python scripts/platform_core.py --workers 1
```

The platform check recomputes the historical forecasts for comparison. It uses the archived source probabilities and labels in transfer and tests all target calls against the frozen signs. To inspect the results, see checks/platform_scores.csv for lists, label counts, numerical discrepancies and decision changes, then checks/platform_fits.csv for binary file differences. A missing gap is expected when the discovery list is empty. The mixed cohort contributes three views with overlapping participants. One study is retained solely for sensitivity. The additional 128 assignments, the exchange series and the panel census are part of the full route only. Repeated runs on one computer provide no independent biological sample.

For a full offline replay, use a separate clean extraction with `python run.py offline`. The release stores the original archived ZIP container of six public historical arrays under payload/frozen_source.npz. The verifier checks its original SHA-256 digest and compares every uncompressed member with the arrays regenerated from the source list, labels and historical score table. A ZIP made by a Linux writer may differ in the host-system byte even when all six members are identical. The original digest and the historical prediction rule remain unchanged.

To inspect the numerical differences between the two count-level runs in more detail, make both output directories accessible in one environment. Run `python scripts/platform_detail.py WINDOWS_ROOT LINUX_ROOT` with their actual directories. It reads only the fit arrays and the matching assay schedules, dimensions and masks. It reports `checks/platform_native.csv`. A completed fit directory and its companion marker files are needed. The original input digests should be verified first. This extra diagnostic includes the QL outputs of all 986 fits and the accompanying voom values where present. It checks row positions before aggregation. A small floating-point difference need not change any call. The table distinguishes differences in numerical values, crossings of 0.05, and retained discovery signs. The detailed check followed inspection of the first source rerun. It is separate from the fixed study comparisons.

## Diagnostics

The `.ok` files in `fit/` mark completed jobs. Version, marker and file checks are in the scripts. Read `logs/` and `work/panels/logs/` if a worker exits. Digest differences may reflect a different runtime, numeric library or rounding. Report them and compare results by quantity. A change in a sign, selected feature or binary event requires explicit investigation. Results from a different software version are not the recorded frozen experiment.

The old locked files preserve the original data curation, order and implementation. Some refer to the research workspace and its private records. The portable entry points are `run.py`, `scripts/raw52.py`, `scripts/panels.py`, `scripts/replay.py` and the audit commands listed here. The lock files are local provenance, not external certification. The package contains the frozen resolved labels. Repeating their original historical annotation lookup would also require the exact earlier annotation snapshot.

## Optional identifier audit

The offline reconstruction uses the resolved symbols in payload/labels.npz, including blank strings and repeated symbols. The original steps used a previously retained copy of [NCBI human gene information](https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz). It can change at the same web address. The checksums in annotation_versions.csv in Additional file 2 distinguish two files. A new download is not automatically identical to either of them.

To verify the mapping itself, run `python scripts/annotation_audit.py /path/to/Homo_sapiens.gene_info.gz --input-cache /path/to/retrieved-inputs` after obtaining raw and geo inputs as arranged in payload/sources.csv. File contents are checked, and the script never changes a mapped label or uses any target event. The script reads deposited row positions with a separate parser, uses the first Ensembl cross-reference per NCBI record, excludes one-to-many identifiers and keeps the supplied-name priority in GSE244679. For the historical transfer study GSE154200, it retains the deposited row symbols directly. As in the original V51 routine, use the complete supplied reference file. The two checked versions included 194,157 records under taxonomy ID 9606 and 73 other records. Filtering the file first would change the input. Values of changedNames, maskChanges, missingLinks or additionalLinks above zero indicate version drift and warrant inspection. Do not silently substitute a different mapping. The two files evaluated here had different raw hashes. They produced exactly the same row labels, exclusions and complete source-to-target matches.
