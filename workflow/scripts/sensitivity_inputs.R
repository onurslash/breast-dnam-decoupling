## Per-sample inputs of the sensitivity analyses (analysis/07_sensitivity.R), built from the clock-CpG beta tables and public
## TCGA files. Not runnable from this repository alone; workflow/README.md lists the sources.
## Usage: Rscript workflow/scripts/sensitivity_inputs.R <inputs dir> <data dir>
##   inputs: tcga_clock_beta.csv, gse_clock_beta.csv (353 Horvath CpGs x samples), gse287331_meta.csv,
##           horvath_coefficients.csv, horvath_gold_standard.csv, clock_probe_registry.csv, dataETOC2.Rd,
##           healthy_breast_reference.csv, tcga_epitoc2_beta.csv.gz, tcga_cna_hg19.seg, tcga_mrna_rsem.txt,
##           tcga_xena_clinical.tsv, HM450.hg19.manifest.tsv.gz, tcga_null_lp.csv.gz, tcga_null_sets.csv.gz
suppressMessages(library(data.table))
a <- commandArgs(TRUE); I <- function(f) file.path(a[1], f); O <- a[2]
H_INT <- 0.695507258                                                   # Horvath (2013) intercept
cf <- fread(I("horvath_coefficients.csv")); gd <- fread(I("horvath_gold_standard.csv"))
g <- setNames(gd$gold, gd$CpG)[cf$cpg]; w <- setNames(cf$coefficient, cf$cpg)
tc <- fread(file.path(O, "tcga_brca_horvath.csv")); gs <- fread(file.path(O, "gse287331_horvath.csv"), colClasses = list(character = "patient_id"))

beta353 <- function(f) {
  b <- fread(I(f)); setnames(b, 1, "cpg"); k <- match(cf$cpg, b$cpg)
  M <- matrix(NA_real_, nrow(cf), ncol(b) - 1, dimnames = list(cf$cpg, names(b)[-1])); M[!is.na(k), ] <- as.matrix(b[k[!is.na(k)], -1]); M
}
## LP: missing cells take `fill` (default: gold standard); CpGs in `fix` are set to the gold standard in every sample
lp <- function(M, fill = NULL, fix = character()) {
  if (is.null(fill)) fill <- matrix(g, nrow(M), ncol(M))
  na <- !is.finite(M); M[na] <- fill[na]; M[fix, ] <- g[fix]; H_INT + drop(crossprod(w, M))
}
## alternative fill of sporadic gaps: median of the same CpG in the same tissue group of the same cohort
alt_fill <- function(M, grp) {
  glob <- rowSums(is.finite(M)) == 0; F <- matrix(g, nrow(M), ncol(M))
  for (k in unique(grp)) { j <- grp == k; F[!glob, j] <- apply(M[!glob, j, drop = FALSE], 1, median, na.rm = TRUE) }
  F
}
TB <- beta353("tcga_clock_beta.csv"); GB <- beta353("gse_clock_beta.csv")
meta <- fread(I("gse287331_meta.csv")); greg <- meta$`Sample Region`[match(colnames(GB), meta$IDAT)]
tgrp <- ifelse(endsWith(colnames(TB), "-11"), "N", "TU"); ggrp <- ifelse(greg == "TU", "TU", "N")
lt <- lp(TB); lg <- lp(GB)
stopifnot(max(abs(lt[tc$sample_id] - tc$horvath_lp)) < 1e-10, max(abs(lg[gs$sample_id] - gs$horvath_lp)) < 1e-10)
miss_t <- cf$cpg[rowSums(is.finite(TB)) == 0]; miss_g <- cf$cpg[rowSums(is.finite(GB)) == 0]; U <- union(miss_t, miss_g)
spor <- function(M) colSums(!is.finite(M[rowSums(is.finite(M)) > 0, , drop = FALSE]))

## Copy number at the clock CpGs (hg19 positions; TCGA PanCanAtlas SNP6 segment means, log2 ratio) and its removal:
## per CpG, beta ~ local CN (+ CN^2) + CPE purity + non-luminal indicator across tumours; the CN terms are subtracted.
obs <- setdiff(cf$cpg, miss_t)
man <- fread(cmd = paste("zcat", shQuote(I("HM450.hg19.manifest.tsv.gz"))), select = c("Probe_ID", "CpG_chrm", "CpG_beg"))
pos <- man[match(obs, Probe_ID), .(cpg = obs, chrom = sub("^chr", "", CpG_chrm), start = CpG_beg + 1L)][, end := start]
stopifnot(!anyNA(pos$start)); setkey(pos, chrom, start, end)
seg <- fread(I("tcga_cna_hg19.seg")); setnames(seg, c("sample_id", "chrom", "start", "end", "nmark", "segmean"))
seg[, chrom := as.character(chrom)]
tum <- intersect(colnames(TB)[tgrp == "TU"], seg$sample_id)
sg <- seg[sample_id %in% tum, .(sample_id, chrom, start, end, segmean)]; setkey(sg, chrom, start, end)
ov <- foverlaps(pos, sg, nomatch = NULL)
C <- matrix(0, length(obs), length(tum), dimnames = list(obs, tum)); C[cbind(match(ov$cpg, obs), match(ov$sample_id, tum))] <- ov$segmean
B <- TB[obs, tum]; na <- !is.finite(B); B[na] <- g[obs][row(B)[na]]
z <- tc[match(tum, sample_id)]; Z <- cbind(1, fifelse(is.finite(z$CPE), z$CPE, mean(z$CPE, na.rm = TRUE)), fifelse(is.finite(z$NL), z$NL, 0))
cn_fit <- function(j, quad) { X <- if (quad) cbind(C[j, ], C[j, ]^2, Z) else cbind(C[j, ], Z); co <- lm.fit(X, B[j, ])$coefficients
  co[!is.finite(co)] <- 0; drop(X[, 1:(1 + quad), drop = FALSE] %*% co[1:(1 + quad)]) }
cn_lin <- t(vapply(seq_along(obs), cn_fit, numeric(length(tum)), quad = FALSE))
cn_quad <- t(vapply(seq_along(obs), cn_fit, numeric(length(tum)), quad = TRUE))
dl <- function(D) setNames(drop(crossprod(w[obs], D)), tum)

## epiTOC2 without the CpGs it shares with the Horvath clock (healthy-breast reference means fill missing values, as before)
load(I("dataETOC2.Rd")); par <- dataETOC2.l[[1]]
reg <- fread(I("clock_probe_registry.csv")); shared <- intersect(rownames(par), reg[clock == "Horvath", cpg])
eb <- fread(I("tcga_epitoc2_beta.csv.gz")); E <- as.matrix(eb[, -1]); rownames(E) <- eb$cpg; E <- E[rownames(par), ]
ref <- fread(I("healthy_breast_reference.csv")); mu <- setNames(ref$mean_beta, ref$cpg); na <- !is.finite(E); E[na] <- mu[rownames(E)][row(E)[na]]
etoc <- function(k) 2 * colMeans((E[k, , drop = FALSE] - par[k, 2]) / (par[k, 1] * (1 - par[k, 2])))
e_all <- etoc(rownames(par)); e_no <- etoc(setdiff(rownames(par), shared))
ck <- tc[region == "TU" & is.finite(epiTOC2)]; stopifnot(max(abs(e_all[ck$sample_id] / ck$epiTOC2 - 1)) < 1e-3)

## Transcriptional proliferation: PAM50 proliferation genes (CDCA1 = NUF2, KNTC2 = NDC80), log2(RSEM + 1), z-scored per gene
## across all TCGA-BRCA primary tumours with RNA, averaged
genes <- c("BIRC5", "CCNB1", "CDC20", "NUF2", "CEP55", "NDC80", "MKI67", "PTTG1", "RRM2", "TYMS", "UBE2C")
r <- fread(I("tcga_mrna_rsem.txt"))[Hugo_Symbol %in% genes]; stopifnot(nrow(r) == length(genes), !anyDuplicated(r$Hugo_Symbol))
X <- log2(as.matrix(r[, -(1:2)]) + 1); rownames(X) <- r$Hugo_Symbol; X <- X[, endsWith(colnames(X), "-01")]
prolif <- colMeans(t(scale(t(X))))

## ER status (immunohistochemistry) from the TCGA clinical matrix and the GEO metadata
x <- fread(I("tcga_xena_clinical.tsv"))
er_t <- setNames(x$breast_carcinoma_estrogen_receptor_status, x$sampleID)
er <- function(v) fifelse(v %in% c("Positive", "+"), "positive", fifelse(v %in% c("Negative", "-"), "negative", NA_character_))

tcga <- data.table(sample_id = colnames(TB), n_filled_sporadic = spor(TB), lp_alt_fill = lp(TB, alt_fill(TB, tgrp)), lp_harmonised = lp(TB, fix = U))
tcga[match(tum, sample_id), `:=`(lp_cn_linear = lt[tum] - dl(cn_lin), lp_cn_quadratic = lt[tum] - dl(cn_quad))]
tcga[, `:=`(er = er(er_t[sample_id]), epiTOC2_no_overlap = e_no[sample_id], rna_prolif = prolif[sample_id],
            mki67_log2 = X["MKI67", ][sample_id])]
tcga[tgrp == "N", c("er", "epiTOC2_no_overlap", "rna_prolif", "mki67_log2") := NA]
tcga <- tcga[sample_id %in% tc$sample_id]
gse <- data.table(sample_id = colnames(GB), n_filled_sporadic = spor(GB), lp_alt_fill = lp(GB, alt_fill(GB, ggrp)), lp_harmonised = lp(GB, fix = U))
m <- meta[match(gse$sample_id, IDAT)]
gse[, `:=`(er = fifelse(ggrp == "TU", er(m$ER), NA_character_), subtype = fifelse(ggrp == "TU", m$Subtype, NA_character_),
           grade = fifelse(ggrp == "TU", m$Grade, NA_character_))]
gse <- gse[sample_id %in% gs$sample_id]
nl <- fread(I("tcga_null_lp.csv.gz")); stopifnot(max(abs(nl$horvath_lp_full[match(tc$sample_id, nl$sample_id)] - tc$horvath_lp)) < 1e-3)
miss <- data.table(cpg = U, coefficient = w[U], gold = g[U], missing_tcga = U %in% miss_t, missing_gse = U %in% miss_g)

fwrite(tcga, file.path(O, "tcga_brca_sensitivity.csv")); fwrite(gse, file.path(O, "gse287331_sensitivity.csv"))
fwrite(nl[sample_id %in% tc$sample_id, !"horvath_lp_full"], file.path(O, "tcga_null_lp.csv.gz"))
fwrite(miss[order(-missing_tcga, cpg)], file.path(O, "clock_cpgs_missing.csv"))
cat("TCGA:", length(miss_t), "CpGs missing,", sum(tcga$n_filled_sporadic), "sporadic cells;",
    "GSE287331:", length(miss_g), "missing,", sum(gse$n_filled_sporadic), "sporadic; union", length(U), "\n",
    "CN: segments for", length(tum), "tumours;", round(mean(C != 0), 3), "of CpG x tumour cells covered\n",
    "epiTOC2 CpGs shared with the Horvath clock:", length(shared), "\n")
