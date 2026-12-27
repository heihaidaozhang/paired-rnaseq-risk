# Replication forecasts in paired skin RNA sequencing

**V53** extends the [frozen V52 analyses](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v52.0.0/V52). This is a retrospective comparison after seeing previous results. Neither the new calibrators nor the historical biological comparison constitute new independent validation. The 36 paired participants in the primary first assignments belong to two psoriasis studies. The larger procedure experiment evaluated an allocation strategy. It failed its original five-study criterion.

## Reproduce

Download the [V53 zip](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v53.0.0/V53-downloads/Paired_RNAseq_V53.zip) and extract into an empty folder. Use 64-bit Python 3.11 (tested with 3.11.4 on Windows). Run in that folder.

```text
python -m pip install -r requirements.txt
python run.py verify
python run.py review
python run.py full
```

Each command can be used alone. Leave assertions enabled. Verify checks archive contents and runs exhaustive and constrained optimization tests offline. Review retrieves the 25.9 MB V52 workflow with a fixed digest and checks eight numerical tables including every validation draw and the two empirical panel pools. Full additionally downloads the four GEO files in code/sources.csv, verifies them and regenerates four biological tables and the vector figure. A few minutes on a desktop should suffice. Repeated runs replace generated results/ and restore base52/ from the fixed zip. Original outputs in expected/ remain intact. CSV comparison uses absolute and relative tolerances of 1e-8. PDF byte identity is not required.

For offline execution place [Paired_RNAseq_V52.zip](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v52.0.0/V52-downloads/Paired_RNAseq_V52.zip) at the package root and the GEO files under inputs/ with the indicated basenames. Never bypass a digest failure. GEO sample descriptions may change. Consult the corresponding study records and request the matching public snapshot if needed. The V52 workflow contains separate instructions for rebuilding the paired assays in R from counts. This extension operates on verified event matrices from those fits. Prior software and data sources are documented in base52/DATA_NOTICE.md and base52/DEVELOPMENT.md.

## Interpretation

* Read code/Protocol53.md and code/plan.utc for the scope of the local commitments. The earlier outcome analyses were known. No methods here were selected for deployment. Descriptive win counts treat discrepancies of 1e-7 or less as numerical ties to avoid counting optimization noise. This changes no original decision.
* code/analysis.py fits the calibration curves exclusively to earlier development records. The source forecast takes 12 discovery pairs and six more pairs for each individual pilot. The historical comparison also uses the 13 other outcomes from 156 pairs. The 14 evaluations share participants. Cost refers to inputs per forecast. It excludes the common development data and computing time.
* code/bounds.py examines common binary labels across pilots and the contrast of two observed panel distributions. Swap counts are unconstrained gene-label changes. No claim about manipulating biology or making patient-level substitutions follows.
* code/biology.py compares GSE306437 and GSE121212. The latter is an earlier study used only for context. The frozen 39,376-row annotation is reused after matching the ordered NCBI Gene ID digest. Counts and participant records stay local.
* code/audit.py uses direct errors and Mann-Whitney statistics for numerical checks. These are alternative calculations by the project team. No outside certification is implied.

See [the data dictionary](DICTIONARY.md) for units and [the rights statement](RIGHTS.md) for scope. Cite Smith et al. (GSE306437), Tsoi et al. (GSE121212, https://doi.org/10.1016/j.jid.2018.12.018), and the original cohorts identified by the V52 study register. This software is for research only.