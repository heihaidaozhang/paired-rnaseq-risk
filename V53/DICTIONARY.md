# Table guide

CSV files use UTF-8, comma delimiters and decimal points. Study numbers omit GSE. M, P, A denote mixed, psoriasis and atopic dermatitis views of the same study. GSE65832 is a reused-cohort sensitivity analysis. Binary events are same-direction discoveries at the panel testing threshold. All fractions are on 0–1 scales. Rate error signs use predicted minus observed. Draws overlap and are not independent studies.

| File | Rows and measures |
|---|---|
| development_cv | One omitted study and method per row. loss is split-weighted Brier score. rows counts historical gene records. |
| coefficients | Omitted study, fit, gradient norm and coefficients from intercept to linear term and then successive positive-part knots. Full uses all studies. Blank entries denote unused terms. |
| benchmark_draws | Target, method, pairs beyond 12 discovery pairs (sourceExtra), mapped gene count, panels per draw, draw number, mean Brier, mean absolute fraction error per pilot and panel (absError), signed bias, event rate, mean prediction and mean area under ROC curve (auc, half ties). |
| benchmark_first | First draw with differences from Frozen (negative favors named rule), counts of better draws out of 24 and 24-draw averages. OwnMean averages each pilot over genes. History averages the other 13 outcomes over genes. Frequency uses their gene frequencies, Jeffreys adds a half event and a half non-event. |
| benchmark_pool | One row per target and method with number of divisions or panels, number with lower Brier than Frozen, mean, minimum and maximum Brier difference. |
| margins | One first-assignment panel and loss per row. Mean-constant loss minus frozen loss, smallest and largest possible gains at observed count, fewest exchanges changing whether gain exceeds 1e-14 (−1 if impossible), first and last event counts permitting such a gain. Log uses natural units. |
| modules | Paired mean log2 differences for each recorded diagnosis (ps, ad), numbers nP, nA, included gene count, missing symbols, standardized contrast ps minus ad, bootstrap limits low and high, raw permutation p and Holm adjustment, alternative pseudocount contrast and extrema after single gene deletions. |
| alignment | Same design. aligned is mean direction-adjusted log2 change, fraction is proportion strictly aligned, absolute is mean magnitude, opposed and concordant are mean negative and positive part magnitudes. Suffix omit excludes the 33 scored group members. |
| batches | Within-batch contrasts for those measures. all pools GSE121212 without batch adjustment. |
| marker_partition | Per matched path, difference in replication proportions at psoriasis and dermatitis endpoints. marker and remainder both divide by all genes. bound is markers divided by genes. |
| path_geometry | Rate in each diagnosis, half absolute rate gap (worstMean), least worst Brier excess for shared prediction (regret), its rate component (level) and residual component (shape) per path. |
| reversal | As above for first panels, separately resampled means or matched-path means. deltaP and deltaA are Brier changes from Frozen in each group. difference subtracts the latter from the former. levelTerm and shapeTerm sum to that contrast. |

The figure is reproduced by code/plot.py. Development data, target membership and exact endpoint definitions are in the versioned V52 dependency.