# Sensitivity of the comparison to the diagnosis term

This analysis was added after seeing V57 results. The [locked primary analysis](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v57.0.0/V57) remains unchanged. The perturbation sets the centred diagnosis input to zero in Main, with all other coefficients and inputs fixed. This removes a common log-odds offset. It preserves within-pilot ranking in exact arithmetic. It cannot identify biological or treatment effects.

Run python reproduce.py full in the extracted V57 release. Copy both Python scripts here into the V57 working root, leaving the reference CSV in a separate folder. Using the same pinned environment, run

    python diagnosis57.py
    python verify_diagnosis57.py

Compare the resulting diagnosis57.csv with the reference numerically at 1e-9 tolerance. It includes 144 assignments (12 per study) with two rows each. The original and neutral rows compare the corresponding forecasts to Gene. gap gives their differences in overall mean probability. db and da are changes versus Gene in Brier score and absolute rate error in fraction units. The suffix 6 averages outcomes over halves and 12 denotes the pooled panel. forward indicates a strict joint reversal from Gene to its comparator. opposite indicates the reverse. higher_gains means the higher-rate forecast improved relatively in Brier score. The second script reconstructs the calculation from the audit functions and saved statistical fits.

The rights holders dedicate the additional team-generated aggregate table diagnosis57.csv to the public domain under [CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/legalcode.en). The cumulative manifest includes this table and the 115 previously dedicated tables under the same [scope of rights](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v57.0.0/V57/RIGHTS.md). Original code is licensed under MIT. The dedication excludes third-party files and source data.
