# Psoriasis RNA-seq import and provenance

Run these commands from the V56 directory in a clean checkout. Use the Python 3.11 and NumPy 1.26.4 environment described in the parent guide. Keep assertions enabled.

~~~sh
python psoriasis/prepare.py
python psoriasis/prepare67785.py
python psoriasis/prepare63980.py
python psoriasis/audit.py
~~~

The importers download the official GEO sample metadata and expression files into a local cache. URLs and SHA-256 pins are in each importer. A source version mismatch requires review of the revision or restoration of the pinned snapshot. The input manifests verify nine reconstructed files. Each .cfg records the study number, a constant 1, pair count, feature count twice and a final 1. Each .bin contains little-endian signed 32-bit integers in sample-major order, with lesional samples followed by the nonlesional samples in matching person order. The .npy file gives one symbol per feature. All counts in the selected libraries were nonnegative integers, all libraries had nonzero totals and each library had a distinct count vector within its cohort. No counts were reconstructed from normalized values. Duplicate symbols stay in the imported matrix and are excluded from unambiguous prediction matching. Keep cache/, inputs/ and alt/ local.

## [GSE66511](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66511) · [PRJNA277180](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA277180)

The [Tartu study](https://doi.org/10.1186/s12864-015-1508-2) describes unnormalized raw counts as input to edgeR. GEO describes LifeScope processing against hg19 and supplies one counts file (SOLiD platform GPL16288). Match table columns exactly to sample titles. Use the two disease labels LP and NLP for each of subjects 1 through 12, sorted numerically. Omit the 12 healthy controls. The matrix retains 24,364 feature rows, of which 22,778 have a symbol occurring once. The study lacks sufficient pairs for a within-study six-plus-twelve test.

## [GSE67785](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67785) · [PRJNA280902](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA280902)

The [Michigan study](https://doi.org/10.1186/s13073-015-0208-5) included 14 people with psoriasis sampled in 2008 to 2014. Choose PP and PN by the GEO group field and confirm their biopsy labels independently in the descriptions. Use patient numbers 1 through 14 in numeric order. Match supplementary filenames to each library by GSM accession. From each compressed file within the original tar archive take the HTSeq count field (hg19, GPL10999), ignoring FPKM. The same 25,272 distinct gene symbols occur in the same order across the 28 libraries. The study lacks sufficient pairs for a within-study six-plus-twelve test.

The optional processing sensitivity is separate from the primary import. Run `python psoriasis/optional/prepare_alt.py` to retrieve [NCBI-generated counts](https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html) for the same 28 GEO accessions in the identical sample order. The script uses the GRCh38.p13 annotation described below and writes to alt/. This paired comparison changes alignment, annotation and quantification as a group. Reassessment on common symbols limits differences in the prediction list. A comparison on differing testing universes can also reflect changes in filtering and multiplicity. These libraries contribute no new participants.

## [GSE63980](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63980) · [PRJNA269684](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA269684)

Recover one cohort by joining two subseries. [GSE54456](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54456) (PRJNA236547) contains 92 affected and 82 healthy biopsies in the [original study](https://doi.org/10.1038/jid.2014.28). [GSE63979](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63979) (PRJNA269685) adds 7 affected, 27 uninvolved and 8 healthy biopsies. The [combined study](https://doi.org/10.1186/s13059-014-0570-4) includes all 216 samples. A [subsequent paired analysis](https://doi.org/10.1172/jci.insight.120682) independently describes 27 pairs. In V55 only the seven affected samples inside GSE63979 were considered in screening that subseries.

Restrict to the explicit uninvolved labels from GSE63979. Remove the literal final suffix `_uninvolved` and match each resulting identifier to the exact title of a lesional sample in GSE54456. All 27 keys have exactly one counterpart. Order by the numeric part of the M identifier. Both subseries use GPL9052. NCBI's uniform RNA-seq pipeline supplies GRCh38.p13 raw count matrices for 171 of 174 and 42 of 42 accessions respectively, including all 54 required libraries. Match columns by GSM accession. Match 39,376 rows by unique GeneID across both files and the [NCBI annotation](https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/annot/Human.GRCh38.p13.annot.tsv.gz). Preserve the GSE54456 feature order. The deposited GSE54456 RPKM values and GSE63979 custom transcriptome counts are not combined.

Subseries and lesion status coincide for every retained pair. Uniform quantification cannot separate an upstream collection or sequencing batch effect from lesion status. Interpret this as a single stress test of the original sample budget. It cannot independently resolve the biological origin of differences.

## Study separation

The two smaller series exchange auxiliary and evaluation roles. Their reciprocal comparisons are dependent. In all designs, repeated draws can reuse people across draws. The [clinical supplement for GSE67785](https://static-content.springer.com/esm/art%3A10.1186%2Fs13073-015-0208-5/MediaObjects/13073_2015_208_MOESM1_ESM.pdf) lacks a common person key to link with the Michigan GSE63980 cohort or earlier Michigan studies. No attempt was made to infer identity from demographic attributes.

The public identifier audit compares four component series with one another and with 22 earlier GEO series covering the source, training, comparison and validation studies. It checks GEO sample, BioSample, SRA experiment and BioProject identifiers where publicly available. No cross-series matches involving a new component series were found. The identifier_audit.csv file gives counts and the SHA-256 digest of each sorted, newline-joined identifier set. Running audit.py downloads the GEO metadata to repeat these checks. Metadata revisions can change the digest. The audit supports study-level separation only. Separate accession numbers cannot exclude re-enrollment or previously unreported reuse. In particular, the two Michigan studies should not be pooled as independent evidence.

The current evaluation is new to this project. Some metadata were already in screening catalogues and the original studies published their own biological findings. A review of earlier project methods and manifests found no use of these expression matrices for fitting or replication scoring.

## Other screened designs

[GSE186063](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186063) has 26 lesion and 28 non-lesion libraries, with diagnosis, age and sex but no explicit pair key in the GEO sample fields inspected. [GSE203415](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203415) supplies a normalized matrix. [GSE287022](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287022) targets adipose tissue. [GSE41745](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41745) has only three pairs and [GSE186117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186117) only five deposited samples. These screen exclusions were based on design and metadata.
