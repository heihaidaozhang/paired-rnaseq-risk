# What the count restriction can guarantee

Independent derivation and synthetic implementation checks, 30 December 2026.
The proof and exact arithmetic oracle were developed separately from the operational
decision code. This is an internal computational review. It has no third-party sign-off.

## Claims and boundaries

The object being bounded is the realized change of two losses against a single
binary vector shared across all historical pilots. No E-value, significance test
or claim of an accurate count predictor follows from this result. Changing the
gene list or the testing universe can change the realized count.

* For fixed candidate and comparators, sorting the across-pilot score changes
  solves the simultaneous worst-label decision exactly at each count.
  The count at which the worst Brier increase occurs and the location of the
  largest absolute-rate increase can differ. Both must pass.
* For one supplied pilot a nearest feasible projection maximizes both individual
  worst gains. For multiple pilots the gain bounds still hold row by row.
  Mixing forecasts changes the information requirement. The pooled optimum
  for Brier and the pooled optimum for absolute rate agree precisely when
  clipping commutes with averaging the pilot means. The general trade-off
  follows by minimax duality. The manuscript's two-gene example gives a strict
  separation. The trade-off derivation is explanatory, with no fitting to outcomes.
* For any deterministic rank order, the calibration of the associated numerical
  probabilities is unidentified by rank alone. The discrete inversion bound
  applies to strict rankings. A mean AUROC across pilots, evaluated with ties,
  does not determine the actual number of hits in the top 100. Report measured
  precision, average precision and lift, with the specified tie convention.
* The historical maximum absolute residual used to set a radius is a design
  choice. With five independent exchangeable historical residuals and an
  exchangeable new residual under a fixed rule, coverage for a sixth residual
  below the previous maximum would be at least 5/6 by symmetry. Disease,
  assay and selection differences can defeat exchangeability. The result
  concerns marginal coverage, never conditional coverage among accepted
  adjustments. Historical leave-one-study-out widths should remain a
  retrospective exercise. A new study's count must remain hidden at prediction.
* A model that always abstains can satisfy a conditional statement. Report
  interval width, coverage, adoption and rejection counts, number of pilots moved,
  empirical paired gains and harms, and sensitivity to failed coverage.
  A strict gate for the full interval requires strict gain for every included count.
  Rowwise projection can give zero gain if all row means already lie inside.

## Prior work and priority assessment

Targeted online searches covered publisher records, primary papers, arXiv and
full-text literature search. Query families included probabilistic coherence
and accuracy dominance, Brier projection and worst guaranteed profit, bounded
adjustment with exact or uncertain class proportions, minimax absolute
quantification, safe learning, discrete forecast reconciliation, ROC point bounds
and precision at a fixed budget. We followed names and theorem terms across
disciplines. This is a scoped search with no claim of complete indexing.

| Closest precedent | Direct overlap and limit on attribution |
|---|---|
| [Predd et al., Probabilistic Coherence and Proper Scoring Rules, 2009](https://doi.org/10.1109/TIT.2009.2027573) | Coherence, convex hulls and dominance under proper scores are established. The binary admissible-count slab is a particular coherent set. |
| [Kroer et al., Arbitrage-Free Combinatorial Market Making via Integer Programming, 2016](https://arxiv.org/abs/1606.02825), Proposition 2.4 | A Bregman projection characterizes optimal guaranteed trading profit. This closely parallels the single-row maximin Brier calculation. |
| [Wang and Lu, Projection onto the capped simplex, 2015](https://arxiv.org/abs/1503.01002) | Adding a common shift with clipping to attain a sum is established projection geometry. |
| [Heiser, Allikivi and Kull, Shift Happens: Adjusting Classifiers, 2020](https://doi.org/10.1007/978-3-030-46147-8_4) and [expanded version](https://arxiv.org/abs/2111.02529) | The closest application-level prior work. A known class distribution yields a proper-loss guarantee via bounded adjustment. Approximate proportions are also considered. We additionally ask for simultaneous improvement under every count in an interval and quantify pilot averaging. |
| [Krogh and Vedelsby, Neural Network Ensembles, Cross Validation, and Active Learning, 1995](https://people.binf.ku.dk/krogh/publications/ps/KroghVedelsby95.pdf) | The squared-error reduction from pooling is the classical ensemble dispersion identity. It is not evidence that prevalence has been estimated better. |
| [Sion, On general minimax theorems, 1958](https://doi.org/10.2140/pjm.1958.8.171) | The interchange in the constrained frontier is a direct compact convex application. |
| [Krijthe and Loog, The Pessimistic Limits and Possibilities of Margin-based Losses in Semi-supervised Learning, 2018](https://proceedings.neurips.cc/paper_files/paper/2018/hash/b6a1085a27ab7bff7550f8a3bd017df8-Abstract.html) | Pessimistic risk comparisons and impossibility under unknown labels have a substantial history in safe learning. |
| [Discrete forecast reconciliation, 2024](https://doi.org/10.1016/j.ejor.2024.05.024) | Hierarchical count coherence provides a related framework for discrete distributions. The present validation vector is scored against several given pilot forecasts. |
| [Hosseini, Exact prevalence regions, 2026](https://doi.org/10.1007/s41060-026-01359-4) | Finite-sample regions and threshold decisions under prior probability shift address how to obtain a region. They require a particular sampling model and class-conditional calibration information. A shifted population prevalence and a realized count across dependent genes are distinct targets. These guarantees do not transfer automatically. |
| [Van Calster et al., Calibration: the Achilles heel of predictive analytics, 2019](https://doi.org/10.1186/s12916-019-1466-7) and [Saito and Rehmsmeier, 2015](https://doi.org/10.1371/journal.pone.0118432) | Calibration, discrimination and the importance of precision under imbalance are established. Tie-free integer counts are a concrete illustration. |

The narrowest plausible methodological contribution is the joint formulation
for many pilots sharing one panel, with absolute error scored before averaging.
It gives an explicit condition for agreement of two maximin objectives and a
constrained Brier frontier when they disagree. We found no exact match to that
combination in the sources above. Priority remains uncertain. No claim of
first discovery is warranted for projection, the use of sorting under a fixed
count, the ensemble identity, or the basic difference between discrimination
and calibration. The closest project precedent is Supplementary Notes 10 and
14 of the previous paper, which already contained the fixed-count exchange
argument and a sufficient condition for one mean shift.

## How to verify

Run from the V56 root with Python assertions enabled.

~~~sh
python -B theory/exact_checks.py
python -B theory/check_decision.py
python -B theory/check_ranks.py
~~~

The first program uses only the standard library and integer or rational
arithmetic. It enumerates every label vector, interval and pair of forecasts
on the listed small grids. It also tests every two-row, two-gene baseline on
the half-unit grid, all intervals and outcomes, a continuum argument sampled
at nine frontier points with exact primal and dual witnesses, and every
nondegenerate binary ranking of lengths 2 through 12. See [exact output](exact_report.json).

The second program checks the production routine against rational water filling
and direct enumeration on synthetic examples. It includes boundaries, ties and
invalid inputs. See [decision results](decision_report.json). The third tests
the ranking implementation against pairwise AUROC, a distribution of event
scores for average precision, and expected top-100 hits under uniform tie
breaking. See [rank results](rank_report.json). Dimensions have at least 100
genes in the last test. A score on a panel with no positives uses the explicit
code convention of zero average precision and undefined AUROC and lift.
The operational tests report SHA-256 digests of the files read. Line endings
may change these digests. Tests are illustrative finite checks alongside the
proofs. They do not assess clinical or biological transportability.
