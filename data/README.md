# Data

Derived per-sample values used by the analysis. No methylation beta values are redistributed; all inputs are open access.
LP is the linear predictor of Horvath's clock before the inverse age transformation (years = 21 × LP + 20 above age 20).

## Files

**`tcga_brca_horvath.csv`**: TCGA-BRCA, Illumina HumanMethylation450. One row per sample.

| column | content |
|---|---|
| `sample_id`, `patient_id` | TCGA barcodes (sample type 01 = primary tumour, 11 = tumour-adjacent normal) |
| `region` | `TU` primary tumour, `N` tumour-adjacent normal tissue |
| `age` | age at diagnosis, years (missing for 3 samples, which are excluded) |
| `horvath_lp` | Horvath LP; 29 clock CpGs without measured values set to the published reference values |
| `CPE` | consensus purity estimate (Aran et al. 2015) |
| `ABSOLUTE` | ABSOLUTE purity (Carter et al. 2012) |
| `pam50` | PAM50 subtype (`LumA`, `LumB`, `Her2`, `Basal`, `Normal`; empty if not available) |
| `NL` | 1 = Basal or Her2, 0 = LumA or LumB; missing for Normal-like or unknown subtype |
| `aneuploidy` | aneuploidy score, number of chromosome arms with an arm-level copy-number change (Taylor et al. 2018); tumours only |
| `tmb` | nonsynonymous tumour mutation burden, mutations per Mb (TCGA PanCanAtlas, MC3 calls; Ellrott et al. 2018); tumours only |
| `TP53` | 1 = any nonsynonymous TP53 mutation, 0 = none recorded in a sequenced tumour, missing if not sequenced |
| `epiTOC2` | epiTOC2 estimate of the cumulative number of stem-cell divisions (Teschendorff 2020), computed from the same 450K data; tumours only |

**`gse287331_horvath.csv`**: GSE287331 (Dennis et al. 2025), Illumina EPIC. Beta values as processed by the source study with SeSAMe.

| column | content |
|---|---|
| `sample_id` | IDAT basename (Sentrix ID and position) |
| `patient_id` | woman identifier of the source study |
| `region` | `TU` tumour, `AN` tumour-adjacent, `OQ` opposite quadrant, `CUB` contralateral unaffected breast, `HDB` healthy donor breast |
| `age` | age, years |
| `horvath_lp` | Horvath LP; 27 clock CpGs without measured values set to the reference values |

**`gse287331_preprocessing.csv`**: Horvath LP of the 68 women with a tumour and a CUB sample under three pipelines.
`pipeline`: `GEO_SeSAMe` (source-study beta values), `Noob` (single-sample Noob in minfi), `Noob_BMIQ` (Noob followed by BMIQ).
Other columns as above.

**`multiclock_scores.csv`**: six clocks for the women in the descriptive paired analysis (TCGA-BRCA 91, GSE287331 68).
`region`: `TU` tumour, `N` benign reference (tumour-adjacent normal in TCGA-BRCA, CUB in GSE287331).
`clock`: Horvath, Hannum, PhenoAge, Skin and blood, PC-Horvath, epiTOC2. `score` is in years except epiTOC2 (`unit = model-score`).
GSE287331 scores use Noob + BMIQ data for every clock.

**`multiclock_coverage.csv`**: per clock and cohort, the number of clock CpGs (`n_required`) and the median number per sample
set to reference values (`imputed_median`, `fraction_median`); same data as `multiclock_scores.csv`.

**`tcga_brca_sensitivity.csv`**, **`gse287331_sensitivity.csv`** (sensitivity analyses; built by `workflow/scripts/sensitivity_inputs.R`):

| column | content |
|---|---|
| `n_filled_sporadic` | clock CpGs with a missing value in this sample that are measured in other samples |
| `lp_alt_fill` | Horvath LP with those gaps filled by the median of the CpG in the same tissue type of the same cohort |
| `lp_harmonised` | Horvath LP with the 54 CpGs missing in either cohort (`clock_cpgs_missing.csv`) set to the reference values |
| `lp_cn_linear`, `lp_cn_quadratic` | TCGA-BRCA tumours: Horvath LP after removing, per clock CpG, the component explained by the local copy-number log2 ratio (linear, or linear + quadratic; CPE purity and subtype as covariates) |
| `er` | ER status of the tumour (immunohistochemistry; TCGA clinical data, GEO metadata) |
| `epiTOC2_no_overlap` | epiTOC2 without cg10281002, the one epiTOC2 CpG that is also a Horvath CpG |
| `rna_prolif` | PAM50 proliferation index: mean over BIRC5, CCNB1, CDC20, NUF2, CEP55, NDC80, MKI67, PTTG1, RRM2, TYMS, UBE2C of log2(RSEM + 1) standardised across TCGA-BRCA tumours |
| `mki67_log2` | log2(RSEM + 1) of MKI67 |
| `subtype`, `grade` | GSE287331 tumours: subtype and grade from the GEO metadata |

**`tcga_null_lp.csv.gz`**: 600 null linear predictors (columns `RANDOM_001` … `AGEMATCHED_200`) built from non-clock CpGs
of the TCGA-BRCA 450K matrix with the Horvath weights (`workflow/scripts/null_lp.py`).

**`clock_cpgs_missing.csv`**: the Horvath CpGs without any measured value in TCGA-BRCA or GSE287331, their coefficients and
the reference (gold-standard) values used for them.

## Sources

- TCGA-BRCA: Cancer Genome Atlas Network. Nature 2012;490:61-70. doi:10.1038/nature11412. Obtained through UCSC Xena
  (Goldman et al. Nat Biotechnol 2020;38:675-8, doi:10.1038/s41587-020-0546-8) and cBioPortal
  (Cerami et al. Cancer Discov 2012;2:401-4, doi:10.1158/2159-8290.CD-12-0095).
- CPE: Aran D, Sirota M, Butte AJ. Nat Commun 2015;6:8971. doi:10.1038/ncomms9971
- ABSOLUTE: Carter SL et al. Nat Biotechnol 2012;30:413-21. doi:10.1038/nbt.2203
- Aneuploidy score and TMB: cBioPortal study `brca_tcga_pan_can_atlas_2018` (columns ANEUPLOIDY_SCORE, TMB_NONSYNONYMOUS);
  Taylor AM et al. Cancer Cell 2018;33:676-89. doi:10.1016/j.ccell.2018.03.007;
  Ellrott K et al. Cell Syst 2018;6:271-81. doi:10.1016/j.cels.2018.03.002. TP53 status from the same study's mutation data.
- GSE287331: Dennis SR et al. Breast Cancer Res 2025;27:103. doi:10.1186/s13058-025-02057-y
- Horvath clock: Horvath S. Genome Biol 2013;14:R115. doi:10.1186/gb-2013-14-10-r115
- SeSAMe: Zhou W et al. Nucleic Acids Res 2018;46:e123. doi:10.1093/nar/gky691
- Noob: Triche TJ Jr et al. Nucleic Acids Res 2013;41:e90. doi:10.1093/nar/gkt090; minfi: Aryee MJ et al. Bioinformatics 2014;30:1363-9. doi:10.1093/bioinformatics/btu049;
  BMIQ: Teschendorff AE et al. Bioinformatics 2013;29:189-96. doi:10.1093/bioinformatics/bts680
- Copy-number segments (SNP6, log2 ratio) and RNA-seq (RSEM): cBioPortal study `brca_tcga_pan_can_atlas_2018`; Hoadley KA et al. Cell 2018;173:291-304. doi:10.1016/j.cell.2018.03.022
- HM450 probe positions (hg19): Zhou W, Laird PW, Shen H. Nucleic Acids Res 2017;45:e22. doi:10.1093/nar/gkw967 (https://github.com/zhou-lab/InfiniumAnnotationV1)
- PAM50 proliferation genes: Nielsen TO et al. Clin Cancer Res 2010;16:5222-32. doi:10.1158/1078-0432.CCR-10-1282
- Hannum G et al. Mol Cell 2013;49:359-67. doi:10.1016/j.molcel.2012.10.016; PhenoAge: Levine ME et al. Aging 2018;10:573-91. doi:10.18632/aging.101414;
  Skin and blood: Horvath S et al. Aging 2018;10:1758-75. doi:10.18632/aging.101508; PC-Horvath: Higgins-Chen AT et al. Nat Aging 2022;2:644-61. doi:10.1038/s43587-022-00248-2;
  epiTOC2: Teschendorff AE. Genome Med 2020;12:56. doi:10.1186/s13073-020-00752-3

## Checksums (MD5)

| file | rows | MD5 |
|---|---|---|
| `gse287331_horvath.csv` | 446 | `4b46b1cb53f0ff0173fa5d29877a4624` |
| `gse287331_preprocessing.csv` | 408 | `715b03ed049dc68a7f928a30ea5bf9b5` |
| `multiclock_coverage.csv` | 12 | `db69e516e29f1764e141fb622de77cd5` |
| `multiclock_scores.csv` | 1908 | `f1fd999315f67acad961da423a23472d` |
| `tcga_brca_horvath.csv` | 883 | `a56153629ad7a02106d6cecd2bf4e50c` |
