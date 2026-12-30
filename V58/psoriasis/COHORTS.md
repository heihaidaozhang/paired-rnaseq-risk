# V58 psoriasis search and baseline pairing

## Scope

We revisited the earlier 948-accession GEO screen, concentrating on studies whose title mentioned psoriasis or psoriatic disease. We also searched ArrayExpress/BioStudies, the European Genome-phenome Archive, clinical publications and their online supplements, and repository records outside GEO. The search used combinations of psoriasis, lesional, nonlesional, uninvolved, paired, biopsy, skin, transcriptome, gene counts, RNA-seq and repository names. The search was targeted and retrospective. The accompanying screening.csv distinguishes assessed candidates from unadjudicated hits.

A local skin dataset required six auxiliary pairs and at least 12 separate assessment pairs at baseline. A remote dataset required at least 12 target pairs and a separate source of auxiliary subjects. The main eligibility requirement was a deposited integer matrix, with at least 2,571 uniquely linked panel genes. The following extensions have distinct tissue or measurement limitations. Only study metadata and input integrity enter these decisions. No participant-level records are redistributed.

## PSORT, E-MTAB-14509

[ArrayExpress study and files](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14509) • [Primary report](https://doi.org/10.1038/s43856-025-01325-4)

The UK multicentre PSORT study collected pretreatment and follow-up blood and skin samples in two psoriasis groups receiving adalimumab or ustekinumab. The report describes 89 people enrolled in PSORT-D and 57 in PSORT-R. The public sample description file identifies 82 and 57 complete baseline skin pairs, respectively. They represent separate enrolment groups in one study. PSORT-D skin libraries used Illumina HiSeq 3000 and PSORT-R used NovaSeq 6000. These platforms coincide with cohort membership.

The data availability statement permits replication, validation and further analysis using the released gene counts. The restrictions discussed in the paper concern individual-level sequencing reads and detailed clinical data. We use the processed gene matrices and the deposited sample descriptors for pairing. Source files remain subject to the original repository terms.

The BioStudies protocol P-MTAB-147635 describes kallisto estimates aggregated by tximport against Ensembl 91, GRCh38.p10. Skin_raw_counts_d.txt and Skin_raw_counts_r.txt contain **fractional estimated counts**. They are kept as little-endian binary64 values. No rounding occurs in the importer. The two skin groups cannot satisfy a strict original-integer criterion.

We retain the raw-count file label, week zero, the explicit individual identifier, and lesional versus nonlesional skin. The source, extract and assay labels agree and their prefixes agree with the individual field. Each patient has one biopsy of each type. The two sets of individual IDs are disjoint. The suffix ordering is opposite the majority pattern for one person in each set, so explicit tissue labels determine orientation. We sort by integer individual ID, keep lesional samples first and append uninvolved samples in the identical order. The discovery and replication groups have local numeric labels 145091 and 145092, respectively, for deterministic seeding. These labels are local codes and do not refer to GEO series.

The PSORT-R count table has 280 distinct columns. All 276 annotated skin samples map uniquely. Four columns (3A, 3B, 4A, 4B) have no corresponding metadata row. None is used. The 114 baseline samples cover all 57 paired individuals. There are 39,297 feature rows, 4,345 uniquely mapped panel genes and 104 masked rows.

The first complete-file audit covers PSORT-R (145092) and ObePso-S (287022). The 400-column PSORT-D file header matches the sample descriptor, but a header alone does not establish an eligible matrix. Include this arm only if the complete raw-count file has a matching manifest and a separate pre-outcome prediction record.

## Cutaneous adipose tissue, GSE287022

[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287022) • [Primary report](https://doi.org/10.1172/jci.insight.194171) • [ObePso-S](https://clinicaltrials.gov/study/NCT03055494)

The separate ObePso-S trial examined cutaneous adipose tissue under lesional and nonlesional psoriatic skin. GSE287022 (PRJNA1210993) contains 241 sample records and 241 distinct count columns. The article and series describe a broader 82-patient psoriasis population. The deposited records include 126 pretreatment samples from 69 patients with psoriasis, 102 week-12 samples and 13 control samples. At baseline 57 have both sites and 12 have a lesion sample only. Include only complete baseline pairs in numeric subjectID order. Match the lesion label to the source field, and sample title to the explicit library name used in the count matrix. All 57 paired records come from the fat compartment.

The GRCh37 featureCounts table has 57,905 gene rows and nonnegative integer entries. The importer uses signed little-endian 32-bit integers. It preserves 4,372 unique panel matches and masks 102 feature rows. This validates transport across a tissue boundary, with no implication that fat is interchangeable with full-thickness skin.

## Independence checks and remaining uncertainty

The script audit.py compares GSE287022 series and sample records with 35 earlier GEO series and component series, using available GEO sample, BioSample, experiment, BioProject and clinical trial identifiers. The ObePso-S trial ID comes from the primary report. No shared public identifiers were detected with that study. Earlier records also contained no mention of PSORT, E-MTAB-14509 or ObePso. PSORT lacks a shared public identifier system for direct patient-level comparison with those studies. Its UK design differs from GSE244679 in India and the Danish PSORRO oral roflumilast trial GSE283313. Earlier ARROW and ESPRIT studies concerned different interventions and designs. These checks cannot exclude enrolment of the same person under unrelated study identifiers.

## Examples of excluded candidates

* [GSE186063](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186063) provides per-sample count labels. The 66 sample records include 13 each of lesion and uninvolved skin from the psoriasis group, 13 lesions and 15 uninvolved skin samples for psoriatic arthritis and 12 controls. The inspected participant descriptors do not provide a direct key. The [publication](https://doi.org/10.1002/ctm2.976) supplement CTM2-12-e976-s005.xlsx contains differential-expression tables, validation dataset listings and other summaries. We did not recover an explicit patient-to-sample map. Neighbouring accessions, similar demographic attributes or inferred expression similarity do not establish pairing.
* [GSE78023](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78023) has 14 explicit pairs but a selected, normalized DESeq table. An NCBI GRCh38.p13 count request returned HTTP 404. This documents the retrieval attempt, without ruling out a different public resource.
* [GSE178197](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178197) profiles the same ten patients across several protocols. Its biopsy arm contains only nine uninvolved biopsies. [GSE205748](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205748) has at most nine psoriatic arthritis pairs.
* [EGAD50000002224](https://www.ega-archive.org/datasets/EGAD50000002224) requires controlled access for sequence files. We did not request access or process reads.

## Rebuild

Python 3.11 with NumPy and pandas is required. Set V55 to the extracted V55 root including its base52 dependencies, or use the default nested V57 layout. The importer checks upstream digests for the Ensembl-to-symbol lookup, random marker list and marker code. It stores unassigned gene symbols as empty strings, retaining native gene order. The marker text files are one-based indices with fixed CRLF line endings. The .cfg metadata store the local code, 1, number of pairs, number of features twice, and 1. The .npy arrays contain gene symbols. Each .bin is sample-major, in the order described above. Run with assertions enabled.

Reproduce the first two complete inputs with `python -B psoriasis/prepare.py 145092 287022`. Raw source SHA-256 checksums appear in sources.csv and computed input checksums in inputs.sha256. Newly retrieved file contents can change upon repository updates. The importer verifies the pinned content and fails on a mismatch.

For public overlap checks run `python psoriasis/audit.py` after the import. Cached earlier GEO records may be provided via V57_METADATA. The identifier audit is limited to the public metadata accessible on the review date. The underlying series can be updated by their submitters.
