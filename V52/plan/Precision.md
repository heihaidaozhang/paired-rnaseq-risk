# Checking Monte Carlo precision of the conditional risk comparison

This is the final exploratory calculation with additional assays. It is specified after the two earlier fixed-discovery partition sets, the mixed and follow-up results and the initiation of the skin-panel enumeration. The portable scoring inputs, assignments and the numerical estimators are unchanged. No new cohort, coefficient, threshold, event or target definition is introduced. The original five-study decision, the frozen transport comparison, the subsequent atopic result and the earlier eight- and 32-assignment summaries stay as recorded.

## Motivation

The first 32 fresh assignments gave positive split-minus-direct gaps on the conditional mean squared error scale in all three evaluable large studies. Some secondary gaps changed sign between the internal reference and conditional error. The raw comparison in GSE141221 changed sign in the opposite direction in the original eight assignments and the 32 fresh ones. Sampling variation is substantial. A sign reversal in one Monte Carlo calculation alone does not establish stable reversal.

## Fixed precision check

In each of GSE177040, GSE137143 and GSE141221 use 128 new draws of the sorted non-discovery participants with NumPy default_rng([52, accession, 128, 3]), taking the first 96 as usual. Reuse the same fixed discovery, test universe, paired QL, six added pilot pairs, 12 validation pairs, 0.05 cutoffs, formulas, 28 allocations, 15 roles and ten estimators. This requires 6,144 assays in total. Keep the two original empty-list studies unevaluable. Do not combine the new rows with the two other sets or change the number of assignments based on results. Compute all 128 before interpreting this check.

Report the three sets of Monte Carlo results separately. Use all ten comparators including direct as its own zero difference. Emphasize split, role-averaged split and raw minus direct as in Finite.md. Tabulate any change of sign between the disjoint-reference comparison and the conditional error comparison, and whether both signs in a reversal recur in the same order in the 32 and 128 sets. Use the same tolerance of 1e-14. Report jackknife Monte Carlo scatter with all signs. No tests across genes, repeated panels, or comparisons. The precision check is conditional on the same archives and does not add study evidence.

## Mechanism

For any comparator M, C the direct rule and H the disjoint reference, the difference between the observed and the target loss gaps is 2 E[(C-M)(H-R)], where R is the archive risk in Finite.md. Decompose this into 2 Cov(C-M,H) and 2 E(C-M) (E H-R). Estimate the joint moment from aligned allocations. Estimate E(C-M) E H on two distinct assignments and E(C-M) R on three distinct assignments using the earlier two-assignment risk kernel. Preserve signs. Report the two terms with delete-one-assignment jackknife Monte Carlo scatter for all three partition sets. Sum must equal the earlier difference in gaps. Cross-check in base R using aligned products and an unordered-edge decomposition independent of the ordered-sum implementation. This provides a numerical diagnostic of an algebraic identity, not an explanation in terms of tissue biology or population differences.
