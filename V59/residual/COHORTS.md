# Residual plaques during biologic therapy

[Mashiko et al.](https://doi.org/10.1016/j.jid.2019.09.027) studied 50 people across treated psoriasis, untreated psoriasis and healthy groups. [GSE132195](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132195) contains 93 biopsy libraries. This analysis uses a cross-sectional comparison of residual plaques with nonlesional skin under ongoing therapy. It addresses transfer to a different clinical setting.

## Eligibility and pairing

Using GEO sample characteristics, group records by the numeric subject ID. Keep a participant only if exactly two libraries are present, one described as NonLes and the other as ADA_Les, UST_Les or SEC_Les. This yields nine pairs under adalimumab, ten under ustekinumab and four under secukinumab. The remaining 47 libraries comprise 16 healthy samples, 27 samples in the untreated group and four treated samples without a complete pair. The analysis excludes the entire untreated group, including two subject IDs with duplicate specimens of each type. No pair is inferred from sample adjacency.

Drug cohort, recorded response category and technical batch agree within each selected pair. No response category was used for inclusion. Fifteen pairs were sequenced in batch 1 and eight in batch 2. All four secukinumab pairs come from batch 2. The small treatment groups and batch structure limit comparisons between drugs.

## Overlap review

The linked [BioProject PRJNA546294](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA546294) and sample records yield 280 distinct public identifiers. None matched the available identifiers from 36 historical GEO series, including [GSE197056](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197056) and [GSE287022](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287022). The earlier ARROW study was a randomized trial of switching treatments in patients with plaques refractory to ustekinumab ([NCT03553823](https://clinicaltrials.gov/study/NCT03553823), PRJNA808615, GPL24676). The present study used a distinct cross-sectional design and platform GPL21290. The studies have potential geographic and treatment overlap. No cross-study patient linkage key is available, so enrolment in both studies cannot be ruled out.

## Reproduction

The submitter provided TPM values. For count-based analysis we instead retrieved the NCBI-generated GRCh38.p13 gene counts and the matching NCBI annotation. All 93 GEO sample identifiers match the count columns exactly. We retained all 39,376 GeneID rows and the 46 eligible sample columns. A second implementation independently reconstructed all selected count values and gene labels.

Set V55 to the absolute path of the extracted V55 archive including base52. With Python 3.11, NumPy and pandas, run `python -B residual/prepare.py 132195` from the V59 root. The script checks sources.csv and inputs.sha256. Counts are signed little-endian 32-bit integers in sample-major order, lesions first in numeric subject order, followed by nonlesional biopsies in the same order. The .npy file contains the aligned symbols. The exclusion file gives 103 one-based annotation indices. The importer computes no expression outcomes or model scores.
