# Study reweighting and the price of an additional panel

This retrospective application uses the V59 public aggregate tables scores.csv and policies.csv. All of these results were available before the sensitivity analysis. An omitted study in these calculations remains part of the known archive. Neither sensitivity table constitutes new external validation.

## Run from the directory containing the three scripts

Use CPython 3.11, NumPy 1.26.4, SciPy 1.11.4 and pandas 1.5.3. Set INPUT to the path to the extracted [V59 expected directory](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v59.0.0/V59/expected). Substitute this path in the first two commands.

    python -B transport.py --input INPUT --out transport.csv
    python -B portfolio.py --input INPUT --out portfolio.csv
    python -B verify60.py

The last command tests the mathematics on synthetic games with assertions enabled. LP optima can have several optimal policies, particularly in small held-out folds. Use the specified environment when comparing decision weights.

## Reading transport.csv

All comparisons use the full twelve-person target across the first twelve assignments, in units of Brier score and absolute rate error on the fraction scale. Multiply the latter by 100 for percentage points. Positive gain favours the policy. The skin scenario gives equal mass to PSORT (the mean of D and R), ARROW and ESPRIT. The all scenario adds ObePso-S as a separate tissue. The five_groups scenario weights PSORT-D and PSORT-R separately. The without scenarios delete a full study before averaging. The script repeats the calculation for the QL, Voom and Effect endpoints.

* old6 and old12 are archived MainCal versus GeneCal decisions. pair6 and pair12 compare VoomPlus with Main using each guide loss separately, choosing Main within 1e-10. These policies can give different choices for different losses.
* joint6 and joint12 return one common action for both losses from Main, MainCal, QLPlus and VoomPlus. On the guide, subtract the minimum across actions within each loss. Choose the action with the smallest maximum of the Brier excess and the rate excess multiplied by the weight after the underscore. Resolve ties within 1e-10 by the listed order. Weights 0.5, 1 and 2 illustrate sensitivity to relative scales. All scoring uses unweighted target losses. No forecast is refitted.
* For slash-separated controls each mean gain is the minimum across controls of the setting-averaged gain. wins counts settings with gains above 1e-10 over all controls on the indicated loss or both. The radius tv is the smallest total variation needed to erase strict improvement over the controls, computed at zero margin on the stored scores. inf means all mixtures on that finite support maintain an advantage. off_support is the conservative contamination threshold at the unmodified mixture. The tv10 columns give the lower signed margin, its active control and loss, and one attaining set of weights at radius 0.1. per_pair columns divide the mean gain by additional panel size.

## Reading portfolio.csv

The QL skin application compares libraries with the four free procedures above or those four plus joint6_1 and joint12_1. Each row describes a randomized allocation of entire procedures, determined independently of the setting. The controls are always the four free procedures, each on both losses. The last six columns are probabilities. extra is expected additional enrollment. Prices 0 and 0.001 are common illustrative charges per pair, with the latter equivalent to 0.1 percentage points of absolute rate error per pair. The study reweighting radii are 0, 0.1 and 0.25. The implementation of the primal problem requires the radius to be at most one over the number of training studies. This makes every transfer of that amount between two settings feasible. Their convex hull is the entire total variation ball since every feasible shift decomposes into such transfers and zero is in the hull.

train_margin is the fitted worst net advantage. price_threshold compares the expanded library to the optimum with free procedures and is repeated across rows of the same training set and radius. For held_out=none, evaluation uses those same three studies. Otherwise optimization uses two studies and evaluation uses the omitted study, keeping both PSORT groups together. eval_margin is the minimum net advantage on the evaluation domain at the same radius. Brier, mae and gain columns use unpriced averages at equal weights. Gains versus Main and VoomPlus are reported separately. There is no inference about a population of future studies.

## Relation to previous work

The directed search covered extremal expectations under total variation and its inverse, joint minimax decisions, pricing of additional actions, model transport and robust value of information. It was a targeted search, without exhaustive priority adjudication.

* [Charalambous et al.](https://doi.org/10.1109/TAC.2014.2321951) address both directions of the total variation problem. [Kuhn et al.](https://doi.org/10.1017/S0962492924000084) review the distributionally robust optimization framework. Our transport operation specializes these results.
* [Sion](https://doi.org/10.2140/pjm.1958.8.171) supplies the minimax interchange. [Desrosiers and Lübbecke](https://doi.org/10.1007/0-387-25486-2_1) describe column pricing. The critical common price is a consequence of this principle applied to the full free optimal face.
* [Jackson et al.](https://doi.org/10.1515/em-2021-0012) discuss sample information in research prioritization. [Huang et al.](https://doi.org/10.1093/biostatistics/kxu039) evaluate a decision against constant actions. Here the priced object is a finite library of implemented procedures. Its incremental robust guarantee differs from the Bayesian value of an unrestricted experiment.

The contribution is the specification and test of a joint patient-cost calculation for paired replication forecasts. No general priority claim is made for transport, minimax duality or reduced costs.
