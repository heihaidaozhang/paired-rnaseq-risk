# Reusing calibration scores

Additional file 1 of the accompanying article contains the proofs and intercept experiment. Related work is listed below and in prior.bib.

## Offline verification

Run from the V58 directory using the pinned Python environment with assertions enabled.

```sh
python -B theory/test_information.py
```

This command uses NumPy, SciPy and the CSV files under theory/benchmark. It does not read individual labels or contact any service. It compares three linear programs on 168 cases, checks dimensions by exact rational arithmetic in 42 examples and tests 1,524 binary panels. Then it solves local polynomial equations independently of the evaluation script and checks the aggregate decision tables. Use `--folder` to point at regenerated tables.

## Rebuild from a completed V57 run

```sh
python -B theory/intercepts.py --v57 upstream/V57 --out theory/rebuilt
python -B theory/test_information.py --folder theory/rebuilt
```

Omit `--v57` to look for the V57 environment variable, then upstream/V57, then the local sibling development directory. A completed upstream V57 workspace should contain its own upstream/V54, upstream/V55, upstream/V56, assignment manifests, prepared inputs, full fitted R binaries under private and private/new, and scores under results and additional or their expected copies. Older release directories can instead be specified with the respective environment variables. The V57 release without its intermediate data is sufficient for neither reconstruction nor refitting without downloading inputs. No new R fits are run here. The command uses V57/audit/check57.py and V57/audit/external57.py to read the paired inputs, regenerate first assignments and Gene, verify forecast digests, and reconstruct call vectors from saved P values. It checks original Brier and absolute rate errors against the archived scores. The primary analysis of size calibration in V58 is separate.

The default output is theory/benchmark. To preserve the reference tables use another directory. The intercept results use only the first full 12-person assignment per series and the native edgeR quasi-likelihood direction-matched endpoint. Each of 161 candidate shifts in [−2,2] is evaluated on the same panel. The exercise assesses how much information one needs to rescore existing data. It cannot estimate performance on a future panel or reduce the number of patients needed to fit an endpoint. The intercept diagnostic was designed with earlier outcomes known. Cubic interpolation was considered after examining linear results.

## Files and conventions

* statistics.csv contains the additional sums rounded to six decimals in units of 0.000001. Each sum uses the difference from the unshifted mean Gene vector multiplied by the minority-class indicator and divided by n. When k=n/2 the called genes are used. The four step sizes share nodes. A single release at spacing 0.5 uses eight signed values plus the count per series. The zero shift is known. No probability vector is encoded by the grid index.
* curves.csv includes exact comparisons for audit and approximate comparisons for the eight-value release. Offset is the known quadratic term, adjusted by minus twice the mean difference when noncalls are the minority. The Brier difference is this offset minus twice the interpolated value for k at most n/2 and plus twice that value otherwise. Absolute rate contrasts use the count and the known forecast means. The audit tables contain extra reference outputs and do not represent the proposed limited release.
* choices.csv compares linear interpolation at spacings 0.25, 0.5, 1 and 2 with the count-only midpoint denoted by step zero. Weight_B is the Brier weight with remaining weight on the absolute rate error. The latter is a decision criterion for illustration. Exclusive_genes counts genes with some stored baseline probability absent from the entire set of other genes. This verifies a sufficient algebraic rank condition for the stored inputs and says nothing about numerical conditioning.
* optimal indicates regret no greater than 1e-12. The certified flag requires the winning upper bound to fall below the smallest competing lower bound by more than 1e-12. The choice is the first minimum on the ascending candidate grid. Regret compares direct losses at the selected and best shifts for that panel, with regret_cap computed from score intervals. The file summary.csv reports unweighted averages and maxima across the 12 series. The file posthoc.csv repeats the Brier-only experiment with cubic interpolation, using exactly the same eight rounded inputs at spacing 0.5.
* The calculations assume a fixed gene family, pilot probabilities, thresholds and common outcomes. No released value substitutes for labels when recomputing a different endpoint. A reporting strategy using exact real sums can inadvertently reveal label information. These summaries are not a privacy mechanism.

## Related work and claim limits

A targeted search covered query release, linear observation models, approximate sufficient statistics, loss-based inference, calibration, and optimal recovery with bounded errors. Bibliographic metadata for both journal items was checked against Crossref and conference items against the PMLR records.

* [Li et al., The VLDB Journal (2015)](https://doi.org/10.1007/s00778-015-0398-x) studied linear query workloads and strategy matrices with noise for differential privacy. The span calculation used here is elementary and relies on no privacy theorem.
* [Kirschner, Lattimore and Krause, COLT (2020)](https://proceedings.mlr.press/v125/kirschner20a.html) relate observability of differences to sequential decision making. The present information budget concerns a single evaluation panel.
* [Ettehad and Foucart, SIAM/ASA Journal on Uncertainty Quantification (2021)](https://doi.org/10.1137/20M1328476) study computational optimal recovery with bounded observation error. The present sorted-sum formula is a finite-dimensional application with a fixed binary count.
* [Gopalan et al., COLT (2024)](https://proceedings.mlr.press/v247/gopalan24b.html) connect approximate rank to sufficient statistics for families of losses in regression. Here the labels are binary, and intercepts vary across an existing family of forecasts.
* [Aggarwal et al., AISTATS (2022)](https://proceedings.mlr.press/v151/aggarwal22a.html) show that aggregate loss values can be informative about hidden labels. This motivates an explicit decoding class and a separate bit-count statement.

The specific result here is the intercept dimension in terms of pilot odds frequencies coupled with a bounded approximation and evaluation of its decision cost. The proof combines classical rational-function independence, finite linear programming duality, interpolation and elementary score identities. The search did not establish priority. No claim of a new general theory of sufficient statistics or optimal recovery is warranted.
