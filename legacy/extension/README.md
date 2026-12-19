**Public offline snapshot.** The original instructions below also describe the full journal supplement. See ../../NOTICE.md for omissions in this copy. Use the top-level R package.

# Additional file 4. Replication risk in paired RNA sequencing

Use a clean extraction on a short Windows path. Keep the zip line endings and enable Python assertions. Use the Python 3.11.4 environment with the same requirements.txt as Additional file 3. R checks use Rscript on PATH. From this directory run

    python run50.py --r --sim
    Rscript example.R

Omitting --r skips the R cross-check. Omitting --sim skips the eight negative-binomial simulation cells. The default run is offline and verifies the archive, reads compact inputs in cache, recalculates comparisons and figures 1, 6 and 7, and tests derived CSV files against expected. The R script reads one partition per fixed discovery, including empty discoveries. The independent R formulation uses incident edge sums instead of matrices of overlap indicators. Use source("pairRisk/R/pair_risk.R") or install locally with R CMD INSTALL pairRisk_0.1.0.tar.gz. The R package takes already computed vectors for complete disjoint blocks. The caller must verify patient separation, fairness of the pilot and common target definition. No automatic decision, calibrated confidence bound or forecasting service is supplied. The loss2, gain2, split and curve outputs concern assessment for a mean fraction, regardless of which point estimate target is selected.

## Rebuild from deposited count matrices

First complete the --full run of Additional file 3, retaining its downloaded data, fitted panels, local lib folder and output. Use another fresh extraction of Additional file 4. Provide the absolute root path to the completed Additional file 3 run. Reserve several GB of extra disk space for fits. Reduce workers to limit memory use.

    python run50.py --raw "D:/study/original" --workers 4

This invokes the full extension, including R and simulation checks. Original validation fits are reused only after checking disjoint membership in the assignment design. Fixed new studies use public GEO counts and SOFT metadata plus the original frozen annotation. Extension masks are applied to outcome fits. Validation and redraw plans are validation.md and protocol.md. Original extension locks are external.lock and reference/outer.lock. The strict byte locks include metadata and software with Windows line endings. If upstream files change, inspect the differences before reanalysis. The online module step reads the Reactome 2022 library from Enrichr with an explicit checksum in dependence.py. Only selected intersections with the studied features are needed for offline replay.

The base archive and this extension are separate because the historical analysis and its primary criterion remain unchanged. The historical sample-accession overlap check is documented in Additional file 2. It cannot be regenerated from these two archives without the earlier project manifests. Neither internal lock is a public registration. The original forecast is supplied as a fixed function. This package does not retrain it or provide a clinical predictor.

## File map

* cache/blocks.csv is the complete roster, including empty lists. Consecutive p and y fields starting at zero hold a forecast and outcome per block. m counts complete blocks. Integer indices in ordering files refer only to randomization positions. Indicators contain row indices, discovery signs and packed hit indicators. Fixed arrays store the alternative threshold and packed first-partition calls. Modules files give matched feature positions.
* analysis50.py computes the locked scores, details.py the zero-control, tie and identity checks. crossed.py reads cache/crossed.csv to isolate discovery and validation cutoffs. dependence.py, influence.py and nb.py implement sensitivity analyses. compareR.R checks the R implementation. See dictionary.md for output definitions.
* outer.py, external.py, extract.py and supporting scripts reconstruct the inputs. Archived control indices are derived using the base inputs. No participant-level clinical records or expression matrices are packaged. See the repository LICENSE and NOTICE.md.

