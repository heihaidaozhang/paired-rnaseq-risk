# PRJNA1291610 evidentiary review

The [published study](https://doi.org/10.3390/ijms26178118), sections 4.1 and 4.2, describes two baseline skin biopsies from each of 34 participants before the index biologic. Samples were randomised across batches. The authors report aggregating technical replicates when additional sequencing was required. The publication does not identify which public accessions these affect. Gene quantification used STAR and RSEM with GENCODE v40. The report does not establish availability of an unrounded integer gene-count matrix for this analysis.

The [article supplement](https://www.mdpi.com/article/10.3390/ijms26178118/s1) was checked using matching [publisher](https://mdpi-res.com/d_attachment/ijms/ijms-26-08118/article_deploy/ijms-26-08118-s001.zip) and [PubMed Central](https://pmc-oa-opendata.s3.amazonaws.com/PMC12427958.1/ijms-26-08118-s001.zip) archives. Both contain one PDF of three pages, two figures and one table of classification results. No participant-to-site key or count matrix was provided there.

The [ENA study](https://www.ebi.ac.uk/ena/browser/view/PRJNA1291610) has 70 distinct runs, experiments and sample accessions. The sample title is constant. These metadata cannot explain the difference from 68 reported biopsies. Do not infer pairs, tissue or duplicate relationships from barcodes or sequence order.

Section 4.1 uses absence of prior systemic therapy as a criterion for some participants. Prior topical therapy remains possible. The three categories in Table 2 total 33 participants. A washout interval and the number confirmed off both topical and systemic treatment at biopsy could not be established. Even if the full cohort were paired, at most four people could be excluded while retaining 30 pairs.

The data availability paragraph identifies the public BioProject. It does not offer unrestricted redistribution of other records. Eligibility is unresolved pending explicit pairing and tissue labels, verification of treatment status at biopsy, integer counts with suitable provenance and permission for the requested use. No expression outcomes were evaluated.

Run python verify_metadata.py with Python 3.11, requests and network access for a fresh metadata summary and compare it with metadata_snapshot.json. The snapshot reflects the local analysis on 31 December 2026. The supplement content and treatment descriptions require document review.
