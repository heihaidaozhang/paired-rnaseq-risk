# Choosing replication forecasts at the intended validation size

This archive compares the same prediction problem at 6 and 12 validation pairs, with nested prefixes from 4 to 32 where available. The two historical psoriasis targets are GSE197056 and GSE268958. The two new applications have distinct uses. PSORT-R (145092, E-MTAB-14509) has fractional skin counts. GSE287022 has integer counts in cutaneous adipose tissue. No new study met both original skin and integer criteria. The primary contrasts are size-recalibrated Main minus size-recalibrated Gene. Negative differences favor Main.

## Verify without network access

Extract the complete ZIP in a short writable path. Use CPython 3.11.4, 64-bit, and the pinned packages (pip install -r requirements.txt). Do not disable assertions. With dependencies installed, run

    python reproduce.py check

This checks distributed bytes, reconstructs the primary contrasts from aggregate scores, tests low-rank certificates, checks finite linear programs and intercept decisions, and draws the figures in paper/figures. It does not refit patient data. Use the ZIP to avoid line ending conversion. A Git checkout must preserve all bytes.

## Refit from source

Use a fresh extraction. Provide Rscript 4.5.1 with edgeR 4.4.1, limma 3.62.1 and DESeq2 1.48.1 and their dependencies. We used Windows x64. Install packages in the R system library or place private copies in a local lib directory in this extraction. Both generations of R scripts prepend their own lib path. The historic step also copies a local lib into the extracted V57 directory if absent. Set WORKERS and EXT_WORKERS to 1 for limited memory. Multiple full matrices can be in memory at once. Network access to GitHub, GEO and BioStudies is needed. Source terms apply. From this folder run each command in order, or use python reproduce.py full once.

    python reproduce.py prepare
    python reproduce.py historic
    python reproduce.py analysis

Preparation retrieves the checksum-pinned V57 archive and its upstream dependencies, uses archived discovery predictions and coefficients, and rebuilds the required inputs. The historical step refits V57 panels. The analysis step trains on five studies, checks fitted parameters numerically, preserves refit copies under private and restores the locked parameter bytes for testing. Intermediate arrays are local. A hash mismatch terminates the run. Input changes, package differences or CPU differences affecting rounded forecast digests may require the original environment. Do not silently regenerate the locks. Run python reproduce.py compare to repeat table comparisons after analysis. See audit/README.md for the separate implementation, biology/README.md for paired tissue checks, theory/README.md for model comparison summaries and psoriasis/COHORTS.md for search and pairing.

## Interpretation

The historical plan (v58-plan) preceded new scoring but historical labels had been examined. The additional lock (v58-external, 79181c2e5ad7) was local before primary outcome fits due to an outage. Its public date does not demonstrate prospective registration. The first guide6 in each new dataset reuses a fit computed for the second disjoint block's auxiliary group before locking. No main test fit was reused that way. Compare guide rows omitting assignment 1 as a sensitivity analysis.

* expected/results and expected/additional separate historical and extension outputs. Keep the studies distinct. The two reciprocal HS transfers are dependent.
* scores.csv contains losses averaged over 14 pilots. The endpoints are directional QL, an additional QL effect threshold and voom. The benchmark table uses the average of the two half losses at 6. In the nested curves only the first half is used. Values above 12 use extrapolated size slopes. The first assignment is primary. Repeat includes the first 12 assignments. Disjoint uses 1 and any extra independent blocks (13 and 14 in the extensions). Repeated assignments reuse participants.
* contrasts.csv records Main relative to Gene and ablations, on the unit scale. A forward switch requires both loss contrasts positive at 6 and negative at 12. Reverse uses opposite signs. Both_halves also requires separate halves to agree. Absolute rate errors average the absolute discrepancies across pilots.
* Cal fits intercept and slope. Shift fixes slope at one. Size includes log size and its interaction. Fit retrains all terms. BlindFit excludes the indicator. Plus adds the same context features. Short is the common three-permutation training budget for the DESeq2 comparison. All models use the same historical inputs. Each contextual or statistic comparator has access to the same six auxiliary pairs. This matches patient cost, with differences in CPU time and processing.
* decisions.csv concerns retrospective transfer within a split and the development choice. The separate guide.csv uses extra patients. Excess loss is measured against the lower target loss among two fixed choices. It does not measure clinical utility.
* The post-scoring script tissue.py describes paired expression, counts calls across the full retained family at 32 pairs and repeats guide comparisons after omitting the first assignment. These are exploratory checks. The gene list in the four psoriasis applications differs from the 12-series historical intersection.
* information.csv compares 16 frozen models using compressed direction scores. A certificate concerns the finite realized panel. These summaries have no privacy guarantee. No model is selected for deployment from these outcomes.

Original code is MIT licensed. See RIGHTS.md for the exact aggregate data scope. No source expression matrices, fitted patient arrays or article files are distributed.
