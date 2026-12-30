# V61 supplementary metadata screen

Snapshot 31 December 2026 by the analysis host clock. Eligibility follows the [frozen V60 design](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v60-plan/V60-protocol). This is an extension of the previous targeted search. No expression outcomes enter this screen.

## Findings

* children.csv resolves all 39 umbrella series flagged for follow-up in review144.csv into 159 direct GEO members. None had a psoriasis signal in the GEO brief metadata. Of 29 with a human component, high-throughput expression profiling and at least 48 sample records, seven were absent from the earlier 750-series inventory. These seven were checked separately.
* broad.csv records a new 1,704-series screen that does not require the name of the disease. The query captures human high-throughput expression studies with 48 or more records and skin, related tissue, immune or therapy terms. Of these series, 203 occurred in the previous inventory and three more appeared in the newly resolved children. The remaining 1,498 yielded three matches by secondary disease, drug or inflammation flags in title, summary and sample titles. Two concerned coronavirus infection and one was the treated study GSE132195 already analysed. A lack of matching terms is not a clinical exclusion. Samples, libraries and participants are different units.
* papers.csv indexes 193 Europe PMC records from an additional title and abstract query. A simple numerical flag matched any integer from 24 through 9999 and can reflect time points or identifiers. The RNA flag denotes a literal RNA sequencing expression. Flags were used for prioritisation only. We examined selected articles and searched additional clinical and regional resources. This was not an exhaustive full-text review.
* leads.csv contains source links and follow-up notes. The Michigan cohort is a possible access request. Recruitment of 46 people does not imply 46 quality-controlled pairs. Pretreatment, washout status, enrolment overlap and unrounded counts require verification. We found no new eligible data accessible for the frozen test through this screen.

## Reproduction

From [the earlier public screen](https://github.com/heihaidaozhang/paired-rnaseq-risk/tree/v60.0.0/V60/geo), put geo_series.csv and review144.csv in a prior directory next to these scripts, or set PREVIOUS_GEO to that directory. Run in a writable working copy with Python 3.11 and requests. No login is needed.

    python geo61.py
    python literature.py
    python classify.py

The GEO and literature scripts contain exact queries. GEO sample title fields depend on indexing. The scripts store retrieved public metadata in a sibling cache directory, which must remain outside the release. Use a fresh cache for each new search. Results change as source repositories are updated. Compare accession lists to the snapshot and review new hits before revising leads.csv, which represents human-readable judgements rather than automated decisions. Do not add counts across repositories.
