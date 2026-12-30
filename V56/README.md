# V56 | Replication yield and gene ranking in paired skin transcriptomes

This directory contains the public analysis and aggregate rows. The [plan](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v56-plan/V56-protocol) and [pre-outcome predictions](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v56-predictions/V56-protocol) are separately tagged. The second tag contains the pre-fit common-map correction documented in plan/implementation.md. The historical V55 outcomes were known. This is a secondary analysis of publicly available studies.

## Quick start

Use a fresh extraction of [the tagged workflow](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v56.0.0/V56-downloads/Paired_RNAseq_V56.zip). A git checkout must preserve file bytes including LF endings. Use a separate environment with CPython 3.11 (reference 3.11.4). Do not disable assertions. In the extracted root run

    python -m pip install -r requirements.txt
    python reproduce.py check
    python figures.py
    python reproduce.py theory

The offline check verifies the manifest, recomputes 240 summaries from 2,880 rows and checks synthetic decisions, rankings and technical tables. The theory command runs the longer rational enumeration. The figures are drawn from expected/ unless reconstructed results are present. All original code is MIT licensed. See RIGHTS.md for data and other material.

## Use with your own probabilities

    python decision.py probabilities.csv 50 90 adjusted.csv

The file has no header and one or more rows of probabilities for the same ordered genes. The two integers are lower and upper possible event counts among the columns. Each row outside the range moves to the nearest permitted mean by a common clipped shift. The program reports worst-case changes across all permitted label vectors. Ties fail the strict test. A user must justify the count limits. The historical radius in this project has no universal coverage guarantee. For a fixed outside candidate call decision.gate(candidate, [baseline1, baseline2], lower, upper). Each array is pilots by genes. Both score changes must be strictly negative by more than 1e-10 against every supplied comparator. See theory/AUDIT.md.

## Reconstruct from upstream data

Install R 4.5.1 with Rscript on PATH, edgeR 4.4.1, limma 3.62.1, locfit and their dependencies. The reference platform was 64-bit Windows. Packages may be available system-wide or in lib/ under the extracted root. Use several GB of free storage. Run

    python reproduce.py full

Without V55 set this downloads the checksum-pinned v55.0.0 ZIP, runs its full workflow (including its upstream V52 release), then downloads the three psoriasis inputs. An alternative is to set V55 to the absolute path of a completed v55.0.0 full run. The V55 folder must contain the generated work, results, fit, original skin metadata, geo54/inputs and base52. Do not use the public source tree alone as V55. The reference reconstruction used an independently extracted, completed V55 directory and cached downloads. Cache exact pinned psoriasis sources under psoriasis/cache/. See psoriasis/COHORTS.md. A changed source hash requires investigation. Do not edit digests to bypass a failed check.

The run reconstructs the prediction manifest before fitting, requires agreement with record/predictions.sha256, fits 120 new primary and secondary panels and compares all 48 results tables. The same-specimen processing check and complementary-half sensitivity use 97 further fits. The five historical studies additionally use 188 technical fits. The audit rebuilds predictions and metrics from counts and fitted outputs. A shorter run, python reproduce.py replicate, skips the technical refits but retains the new panels, post hoc checks, reconstruction and historical scoring. Start over from a separate clean extraction for each run. No need to distribute patient-level files, local caches or generated intermediates.

## What was tested

The mutually transferred tasks use six auxiliary pairs from one psoriasis series and a 12-pair outcome panel from the other. The 27-pair study has a disjoint local 6+12 analysis with confounding between lesion status and subseries. Two smaller local 6+6 tasks stress a different endpoint. The five tasks and 24 allocations per task overlap. The frozen range left every Gene forecast unchanged. The interval is conditional and was not shown to deliver positive gains. The exploratory size comparison uses identical forecasts on a 12-person panel and its two complementary halves. It is separate from the frozen local six-person tests.

Read DICTIONARY.md, plan/protocol.md, technical/README.md, psoriasis/COHORTS.md and audit/README.md. The new score rows are in expected/summary.csv. Review expected/reversals.csv and audit/nested.json together for the two reversal definitions.
