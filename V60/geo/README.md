# Targeted GEO and SRA screen for paired psoriasis studies

Snapshot 31 December 2026, local date. We sought untreated human baseline lesion and nonlesion skin biopsies, matched by explicit participant identifier, with bulk gene-level integer counts from an independent study. We required 30 pairs for the full allocation and flagged series with at least 48 sample records to avoid missing a potential 24-pair comparison. Baseline before starting a new drug does not establish absence of prior treatment. We did not infer paired status from accession order, barcodes, age or sex. This targeted inventory is not an exhaustive systematic review.

## Findings

The primary GEO query returned 247 series, 49 with at least 48 records and 44 with at least 60. The expanded query returned 552 with at least 48 records including 49 already found. The 503 additional records include 144 without targeted disease or drug terms in their title or summary. We assigned these 144 to eight design groups and screened title, summary, sample titles and the GEO Overall design field for the string psoria, ignoring case. We retrieved all 144 design fields. None flagged psoriasis. For 39 super-series the summary refers to subseries. These were classified at series level. We did not establish donor linkage or treatment status for every component. See geo_series.csv and review144.csv. The historical crosswalk uses GSE identifiers from the V59 identifier audit and the treated extension. Earlier determinations are retained where noted. The screen did not establish a qualifying external matrix.

A separate SRA search returned 19,740 unique experiment records from 171 BioProjects. Of 35 projects with at least 48 matched records, 30 mapped to screened GEO series. The other five are documented in sra_projects.csv. Counts refer to matching experiments, not necessarily all project samples or unique individuals.

[PRJNA1291610](https://doi.org/10.3390/ijms26178118) is a useful follow-up lead. The publication describes paired baseline biopsies in 34 participants, including patients with prior treatments. SRA has 70 experiments and we inspected all 70 corresponding NCBI BioSample records. The study-specific barcode and file names vary but the seven other sample attributes and title are each constant. We could not map the 70 records to the 68 reported biopsies by participant and lesion status. A potential follow-up would request raw gene counts, the documented participant, tissue and treatment crosswalk, and reconciliation of the two additional libraries. No expression outcomes were inspected. [PAUSE](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003395) requires controlled access for the reads indexed in SRA.

## Replay

Use Python 3.11 with requests and network access. In an empty writable copy run these scripts in order.

    python screen.py
    python extra.py
    python sra.py
    python expand.py
    python audit_geo.py
    python design.py
    python group144.py
    python spain.py
    python ena.py PRJEB28598

The first four scripts contain the exact NCBI search terms. expand.py retrieves the second SRA page starting at 10,000. summarise.py groups matches and links studies using BioProject accessions. audit_geo.py checks snapshot totals and adds review decisions including earlier assessments. spain.py checks the NCBI BioSample accessions against the SRA records. The optional ENA lookup links PRJEB28598 to E-MTAB-6556 through sample aliases. The cache directory stores source metadata locally and should remain outside the public release. Live databases change. If the snapshot assertions fail, recheck paging, review new entries and preserve the original logs. Avoid mixing partial caches from different searches.

A separate targeted web search for psoriasis, lesion and nonlesion skin, bulk RNA sequencing, PRJNA1291610 and PRJNA1006804 in CNCB-NGDC resources found no qualifying public matrix or matched external crosswalk. cncb.csv lists 12 examined records, including GSA-Human, BioProject and OMIX. Several describe linked data. These are not additional independent cohorts. No assertion of absence from unindexed or controlled collections is intended.

Historical crosswalk and supporting source links are in [V59](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v59.0.0/V59/residual). Public logs contain only identifiers, source URLs, derived counts and screening decisions. No raw sequences, subject identifiers or sample-level records are included.

