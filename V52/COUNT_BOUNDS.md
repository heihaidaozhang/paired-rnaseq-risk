# What could a fixed gene forecast achieve?

This optional Python 3.11 utility implements the event-count argument in Figure 5 and Supplementary Table S12a. It requires no third-party packages, network or target expression matrix. It is an exploratory diagnostic written after seeing the study results. It was never used to set an eligibility rule, select a target, recalculate a probability, tune a threshold or replace an outcome. All tests of a held-out series must keep their original denominators.

## Reproduce the published example

```
python count_bounds.py --series 141571
python count_bounds.py --series 141571 --counts 36 248
python count_bounds.py --series 141571 --history --counts 36 248
```

The first command uses only the 14 historical forecasts and the fixed list of 4,504 mapped rows. It does not read the target outcomes or the precomputed scores. The gain over a constant at each pilot's mean can exceed the numerical tolerance only at counts from 256 through 4,211 inclusive. The second command asks what could happen at two user-supplied counts. At 36 even the best labeling gives a gain of about −0.028742. At 248 the upper bound is about −0.000853. Their mean is about −0.014798. The last command uses historical rates from the other 13 source panels as the constants. The answer changes because the comparison changes. For each map the script checks the two input file hashes in SHA256SUMS.txt. The reuse caution applies to GSE65832.

## Try a different set of fixed predictions

Use UTF-8 CSV with one header, one row per eligible feature and one column per forecast. Supply only probabilities between zero and one in decimal notation. Avoid identifiers or any row label. A limit of 100 decimal places and 100 significant digits applies to each entry. A tiny example can be saved as demo.csv.

```csv
pilot_1,pilot_2
0.90,0.70
0.40,0.60
0.20,0.20
0.10,0.05
```

```
python count_bounds.py --forecasts demo.csv --counts 0 1 2
python count_bounds.py --forecasts demo.csv --constants 0.40 0.35 --curve exact_bounds.csv
```

By default the benchmark consists of the column means on exactly those features. The first command considers three panels of four features with 0, 1 and 2 events. Use one count to study one panel. Multiple counts receive equal weight. Each panel must share the same feature set and the same forecasts. The optional fixed constants must be supplied in column order, one per forecast. The curve option creates a new file and refuses to overwrite a file. Read the exact numerator and denominator columns as integers, since spreadsheet software may silently round them.

## How to interpret a result

A positive gain means that the forecasts outperform the constants by more than 10⁻¹⁴ in mean Brier score. For a fixed event count, “no assignment clears the threshold” means that even the best placement of the events fails. “The assignment matters” means that some placements succeed and others fail. “Every assignment clears the threshold” means that even the least favorable placement succeeds. A null count interval means that no count permits success.

Every pilot shares the same binary labels within a panel. The score difference for a feature is affine in its label. Sort the differences between the values for label one and label zero after averaging over pilots. Adding the top k increments to the all-zero score gives the upper endpoint at k events. The bottom k increments give the lower endpoint. The upper endpoint has nonincreasing increments. Its strict positive superlevel set is therefore one interval or empty. For multiple panels the bounds on the average allow a different label vector in each. These are mathematical limits over unconstrained binary placements. A particular assay, correlation structure or panel design can restrict which placements are attainable.

A favorable interval does not guarantee good calibration or performance, estimate how many events will occur, determine a sample size or imply a biological effect. In particular, 256 is a number of features in one mapped list, never a number of study participants. The benchmark, denominator, event definition and forecasts must all be fixed independently of the test outcomes.

## Verification and precision

Decimal probabilities are converted to rational numbers. An integer common denominator makes every sign decision exact for the supplied decimals and a strict tolerance of 10⁻¹⁴. The JSON display of the bounds uses ordinary floating-point decimals. The optional curve preserves the exact integer values. The script never modifies the frozen model or the analysis tables.

```
python test_count_bounds.py
python test_count_bounds.py --archive
```

The first test enumerates all placements for examples with one to nine features, includes tied and degenerate cases, and checks invalid inputs. The second additionally compares the 16 reported boundaries and 624 panel comparisons against the archived calculations. Only this verification step reads the reported tables.
