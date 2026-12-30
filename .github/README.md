# Paired RNA-seq risk

## V61 · Does the result depend on patient allocation?

[Workflow ZIP](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v61.0.0/V61-downloads/Paired_RNAseq_V61.zip) · [Reproduction and search](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v61.0.0/V61) · [Prospective design](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v60-plan/V60-protocol)

Recombine the archived allocations, check simultaneous gains and bound the effect of dependence. The separate new-cohort evaluation remains open. Software tests use generated counts.

## V60 · Which gains survive a change of study?

[Workflow](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v60.0.0/V60-downloads/Paired_RNAseq_V60.zip) · [Analysis and limitations](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v60.0.0/V60) · [Frozen plan](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v60-plan/V60-protocol) · [Software](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v60.0.0/V60/toolkit)

In four previously examined skin studies, VoomPlus reduced Brier error versus Main in all four but reduced absolute rate error in one. The separate untreated external test remains open. Two replays use old cohorts with new allocations.

## V59 · Does an extra patient panel improve model choice?

[Complete study workflow](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v59.0.0/V59-downloads/Paired_RNAseq_V59.zip) · [PairGuide CLI](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v59.0.0/V59/toolkit) · [Results](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v59.0.0/V59/expected) · [CC0 tables](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v59.0.0/V59/CC0_TABLES.csv)

The study compares adding six or twelve patients for model selection with decisions using the same auxiliary data alone. The prespecified six-person strategy did not improve both errors in PSORT-D. Read the [design and limitations](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v59.0.0/V59). The general-purpose CLI takes paired counts and user-supplied forecasts and includes synthetic data and tests.

## V58 · Choosing replication forecasts for a planned validation size

[Download workflow](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v58.0.0/V58-downloads/Paired_RNAseq_V58.zip) · [Guide](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v58.0.0/V58) · [Results](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v58.0.0/V58/expected) · [CC0 tables](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v58.0.0/V58/CC0_TABLES.csv)

Compare size-matched calibration, alternative RNA-seq statistics and selection on disjoint guide panels. Two extensions cover PSORT-R skin and ObePso-S adipose tissue separately. The extension was locked locally before primary scoring during a network outage.

## V57 · Does validation sample size change the winner?

[Download workflow](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v57.0.0/V57-downloads/Paired_RNAseq_V57.zip) · [Run and interpret](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v57.0.0/V57) · [Results](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v57.0.0/V57/expected) · [CC0 table list](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v57.0.0/V57/CC0_TABLES.csv) · [Rights](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v57.0.0/V57/RIGHTS.md)

One of two psoriasis studies showed the planned reversal. Four additional study targets test transfer. The workflow compares the same probabilities across nested panels and computes exact bounds from counts and overlaps. CC0 1.0 now applies to the identified V54–V57 team-owned summaries. Original code remains MIT licensed.

[Post hoc diagnosis sensitivity and cumulative CC0 manifest](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v57-diagnosis/V57-diagnosis) · This analysis changes only the diagnosis offset and remains separate from the locked experiment.

## V56 · Gene ranking, replication yield and validation size

[Workflow ZIP](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v56.0.0/V56-downloads/Paired_RNAseq_V56.zip) · [Instructions](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v56.0.0/V56) · [Summary](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v56.0.0/V56/expected/summary.csv) · [Paired comparisons](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v56.0.0/V56/expected/reversals.csv) · [Data terms](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v56.0.0/V56/RIGHTS.md)

Three additional psoriasis datasets test forecast transfer under different designs. The frozen interval left the reference forecasts unchanged. A subsequent comparison of each full outcome panel with two complementary halves showed that validation size can reverse model comparisons. The workflow distinguishes these analyses and includes count-conditional decisions, input provenance and an independent scoring implementation.

## V55 · External test of a frozen projection

[Download the workflow](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v55.0.0/V55-downloads/Paired_RNAseq_V55.zip) · [Run instructions](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v55.0.0/V55) · [External scores](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v55.0.0/V55/expected/summary.csv) · [Field definitions](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v55.0.0/V55/DICTIONARY.md) · [Rights](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v55.0.0/V55/RIGHTS.md)

The frozen projection failed to improve both scores over all three controls in any of five first assignments. Two dermatitis studies and three transport studies contributed 110 eligible participants. See the [fixed plan](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v55-plan/V55-protocol) and [prediction hashes](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v55-predictions/V55-protocol/PREDICTIONS.sha256). After extraction and dependency installation, use python run.py check for offline tables, python run.py theory for mathematical checks or python run.py full for the paired-count workflow.

## V54 · Six-patient information and forecast error

[Download the workflow](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v54.0.0/V54-downloads/Paired_RNAseq_V54.zip) · [Run instructions](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v54.0.0/V54) · [External scores](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v54.0.0/V54/expected/aggregate.csv) · [Field definitions](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v54.0.0/V54/DICTIONARY.md) · [Rights](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v54.0.0/V54/RIGHTS.md)

Three external studies compared forecasts for 12 people after observing six other participants. The prespecified interaction model failed the two-control test in all three first assignments. A simpler gene-level rule improved both average scores over source-only prediction across overlapping assignments. A separate experiment evaluates how much a diagnosis count can reveal in a known finite archive. Run the offline checks with python run.py check or reconstruct the analysis with python run.py full after installing the listed dependencies.

## V53 · Calibration across skin diseases

[Download the analysis package](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v53.0.0/V53-downloads/Paired_RNAseq_V53.zip) · [Instructions](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v53.0.0/V53/README.md) · [12 result tables](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v53.0.0/V53/expected/) · [Field definitions](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v53.0.0/V53/DICTIONARY.md) · [Rights](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v53.0.0/V53/RIGHTS.md)

The extension compares calibration rules with equal access to development and pilot data. More flexible calibration helped in psoriasis and worsened errors in the two dermatitis trials. The archive separates this retrospective finding from the original primary tests. It includes a matched comparison, paired expression contrasts and decision bounds. After extraction run `python -m pip install -r requirements.txt` followed by `python run.py full`. The run retrieves the checked V52 archive and four public GEO inputs. The original V53 aggregate tables are dedicated under CC0 1.0 to the extent of the team's rights. Original code is MIT licensed.

## Earlier evaluation

**V52 · External validation of replication forecasts in paired transcriptome studies**

This repository provides analysis code, aggregate results and derived inputs for a retrospective evaluation of frozen replication forecasts. Two questions guide the analysis. How should a laboratory estimate forecast error with a fixed number of participants? How accurately do probabilities from a previous study describe replication in a new population?

## Download a verified package

| Package | Use | Requirements |
|---|---|---|
| [Quick check](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v52.0.0/V52-downloads/V52_quick_check.zip) | Recalculate the primary decisions, cohort counts and attainable Brier gains | Python 3.11 standard library |
| [Results and dictionary](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v52.0.0/V52-downloads/V52_result_tables.zip) | Inspect 71 tables with 921 field definitions | UTF-8 CSV reader |
| [Complete workflow](https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v52.0.0/V52-downloads/Paired_RNAseq_V52.zip) | Reproduce the analyses and figures or start from public counts | Python 3.11, R 4.5.1 and the listed dependencies |

[Archive checksums](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v52.0.0/V52-downloads/SHA256SUMS.txt) · [Source and instructions](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v52.0.0/V52) · [Table index](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v52.0.0/V52-tables/table_index.csv) · [Study records](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v52.0.0/V52/payload/study_selection.csv)

Unzip the quick check into an empty directory. From that directory run

```sh
python verify_v51.py
python audit_cohorts.py
python audit_primary.py
python count_bounds.py --series 141571 --counts 36 248
python test_count_bounds.py --archive
```

For a full run, extract the complete workflow separately or work inside a fresh copy of the V52 directory. Follow the [runbook](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v52.0.0/V52/RUNBOOK.md). The expected numerical outputs are provided under `V52/expected`. Recalculation creates `results`. Use a short path on Windows and preserve file bytes.

## Reading the results

Ten external studies provided 1,248 eligible pairs. First assignments used 660. The five large studies evaluated the risk procedure. Two psoriasis studies tested direct forecast transfer. The remaining three studies contributed exploratory or follow-up evidence.

- Direct correction had lower squared disagreement with the held-out reference in all three large studies with discoveries. Two lists were empty. The prespecified five-study criterion failed.
- Both first psoriasis transfers improved Brier scores relative to constants at their own forecast means. Both underestimated replication and lost to a constant using additional historical outcomes.
- An additional atopic dermatitis series shared a population with earlier work. It contributes sensitivity results only. The planned three-study follow-up remains incomplete.

[Decision table](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v52.0.0/V52/expected/decisions.csv) · [Local analysis plan](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v52.0.0/V52/plan/Protocol.md) · [Analysis changes and limitations](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v52.0.0/V52/plan/Deviations.md)

The time records document the order of work within the project. This public snapshot was prepared after analysis. Repeated assignments reuse participants. Public records cannot establish complete individual-level disjointness across studies.

## Reuse and version history

The [data notice](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v52.0.0/V52/DATA_NOTICE.md) describes the source studies, derived inputs and limits on reuse. The [MIT license](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v52.0.0/V52/LICENSE) applies only to original project code. Please cite the original data providers. Source expression matrices, participant keys, manuscript text and correspondence are excluded.

The V52 snapshot preserves the verified review archive, including its internal version string `52-review`. For the original software and its documentation, see the [V51 release](https://github.com/heihaidaozhang/paired-rnaseq-risk/releases/tag/v51.0.0) and [V51 instructions](https://github.com/heihaidaozhang/paired-rnaseq-risk/blob/v51.0.0/README.md). The original V51 files remain at repository root.
