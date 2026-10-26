## Base-R figures (English and Turkish labels). Turkish versions use decimal commas.
TEAL <- "#177E79"; ORNG <- "#BC6438"; GREY <- "grey45"
LAB <- list(
  en = list(f1x = "Chronological age (years)", f1y = "Horvath DNAm age (years)", benign = "Benign", tumour = "Tumour",
            f2a = "A  Benign residuals in the same women", f2b = "B  Sign changes, CUB vs OQ reference",
            xcub = "CUB residual (years)", yoq = "OQ residual (years)", hx = "Proportion of women with a sign change",
            hy = "Simulated data sets", obs = "observed", pred = "model",
            f3x = "Malignant slope ratio, λ", f3t = "Malignant age slope relative to the benign slope",
            f4x = "Tumour purity (quintile median)", f4y = "SD of tumour DNAm age residual (years)", f4m = "model", f4b = "benign SD",
            f5x = "Share of the fall in r²",
            comp = c(shapley_slope = "Bulk age slope", shapley_woman = "Woman-level deviation",
                     shapley_structured = "Purity × subtype structure", shapley_unexplained = "Unexplained tumour-specific"),
            spec = function(pur, sub, ds) paste0(pur, if (sub) " + subtype" else "", if (ds == "pow") ", purity-scaled dispersion" else ", age-only dispersion"),
            twostage = "CPE, two-stage estimate (earlier analysis)",
            qx = "Normal quantile", qy = "Standardised residual", px = "Tumour purity (CPE)"),
  tr = list(f1x = "Kronolojik yaş (yıl)", f1y = "Horvath DNAm yaşı (yıl)", benign = "Benign", tumour = "Tümör",
            f2a = "A  Aynı kadınlarda benign artıklar", f2b = "B  İşaret değişimi, CUB ve OQ referansı",
            xcub = "CUB artığı (yıl)", yoq = "OQ artığı (yıl)", hx = "İşareti değişen kadınların oranı",
            hy = "Benzetim veri seti sayısı", obs = "gözlenen", pred = "model",
            f3x = "Malign eğim oranı, λ", f3t = "Malign yaş eğiminin benign eğime oranı",
            f4x = "Tümör saflığı (beşte birlik dilim ortancası)", f4y = "Tümör DNAm yaşı artığının SD'si (yıl)", f4m = "model", f4b = "benign SD",
            f5x = "r² düşüşündeki pay",
            comp = c(shapley_slope = "Bulk yaş eğimi", shapley_woman = "Kadın düzeyindeki sapma",
                     shapley_structured = "Saflık × alt tip yapısı", shapley_unexplained = "Açıklanamayan tümöre özgü"),
            spec = function(pur, sub, ds) paste0(pur, if (sub) " + alt tip" else "", if (ds == "pow") ", saflıkla ölçeklenen saçılım" else ", yalnız yaşla saçılım"),
            twostage = "CPE, iki aşamalı tahmin (önceki analiz)",
            qx = "Normal dağılım niceliği", qy = "Standartlaştırılmış artık", px = "Tümör saflığı (CPE)"))
fmt <- function(z, k, lang) formatC(z, format = "f", digits = k, decimal.mark = if (lang == "tr") "," else ".")
png_open <- function(f) png(f, width = 3000, height = 2000, res = 300, type = "cairo", family = "DejaVu Sans")

## Fig 1: paired scatter with fitted lines and 95% confidence bands.
fig1 <- function(panels, lang, file) {
  L <- LAB[[lang]]; png_open(file); op <- options(OutDec = if (lang == "tr") "," else "."); on.exit(options(op))
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  ylim <- c(0, 10 * ceiling(max(sapply(panels, function(w) max(horvath_years(c(w$N, w$TU))))) / 10))   # all points shown
  for (k in names(panels)) {
    w <- panels[[k]]; yN <- horvath_years(w$N); yT <- horvath_years(w$TU); xs <- seq(min(w$age), max(w$age), length.out = 100)
    plot(NA, xlim = c(20, 95), ylim = ylim, xlab = L$f1x, ylab = L$f1y, las = 1)
    abline(0, 1, lty = 3, col = GREY)
    for (z in list(list(y = yN, col = TEAL, pch = 19), list(y = yT, col = ORNG, pch = 17))) {
      pr <- predict(lm(y ~ age, data.frame(y = z$y, age = w$age)), data.frame(age = xs), interval = "confidence")
      polygon(c(xs, rev(xs)), c(pr[, 2], rev(pr[, 3])), col = adjustcolor(z$col, .2), border = NA)
      points(w$age, z$y, pch = z$pch, col = adjustcolor(z$col, .75), cex = .8); lines(xs, pr[, 1], col = z$col, lwd = 2)
    }
    mtext(paste0(if (k == names(panels)[1]) "A  " else "B  ", k, "  |  n = ", nrow(w)), side = 3, adj = 0, line = 1, font = 2)
    if (k == names(panels)[1]) legend("topleft", bty = "n", pch = c(19, 17), col = c(TEAL, ORNG), legend = c(L$benign, L$tumour))
  }
  dev.off()
}

fig2 <- function(res, flips, obs, lang, file) {
  L <- LAB[[lang]]; png_open(file); op <- options(OutDec = if (lang == "tr") "," else "."); on.exit(options(op))
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1)); lim <- range(c(res$cub, res$oq)) * 1.05
  plot(res$cub, res$oq, pch = 19, col = adjustcolor(TEAL, .7), xlim = lim, ylim = lim, xlab = L$xcub, ylab = L$yoq, las = 1)
  abline(0, 1, lty = 3, col = GREY); abline(h = 0, v = 0, col = "grey85")
  legend("topleft", bty = "n", legend = sprintf("r = %s (n = %d)", fmt(cor(res$cub, res$oq), 2, lang), nrow(res)))
  mtext(L$f2a, side = 3, adj = 0, line = 1, font = 2)
  n <- round(1 / min(diff(sort(unique(flips)))))
  h <- hist(flips, breaks = seq(0, max(flips) + 2 / n, by = 1 / n), plot = FALSE)
  plot(h, col = adjustcolor(TEAL, .35), border = "white", main = "", xlab = L$hx, ylab = L$hy, las = 1)
  abline(v = obs, col = ORNG, lwd = 2.5); abline(v = mean(flips), col = TEAL, lwd = 2, lty = 2)
  legend("topright", bty = "n", lwd = c(2.5, 2), lty = c(1, 2), col = c(ORNG, TEAL),
         legend = c(paste0(L$obs, " ", fmt(100 * obs, 1, lang), "%"), paste0(L$pred, " ", fmt(100 * mean(flips), 1, lang), "%")))
  mtext(L$f2b, side = 3, adj = 0, line = 1, font = 2); dev.off()
}

fig3 <- function(lam, lang, file) {
  L <- LAB[[lang]]; png_open(file); op <- options(OutDec = if (lang == "tr") "," else "."); on.exit(options(op))
  par(mar = c(4.5, 21, 2.5, 1.5)); k <- nrow(lam); yy <- rev(seq_len(k))
  col <- ifelse(lam$purity == "CPE", TEAL, ifelse(lam$purity == "ABSOLUTE", ORNG, GREY))
  plot(lam$est, yy, xlim = range(c(0, 1.2, lam$lo, lam$hi)) + c(0, .15), ylim = c(.5, k + .5), yaxt = "n", ylab = "", xlab = L$f3x, pch = 19, col = col, cex = 1.2)
  segments(lam$lo, yy, lam$hi, yy, col = col, lwd = 2); abline(v = 1, lty = 2, col = GREY)
  axis(2, at = yy, labels = lam[[paste0("lab_", lang)]], las = 1, cex.axis = .85, tick = FALSE)
  text(lam$hi, yy, fmt(lam$est, 2, lang), pos = 4, cex = .75, col = GREY, xpd = TRUE)
  mtext(L$f3t, side = 3, adj = 0, line = .8, font = 2); dev.off()
}

fig4 <- function(bins, curves, benign_sd, lang, file) {
  L <- LAB[[lang]]; png_open(file); op <- options(OutDec = if (lang == "tr") "," else "."); on.exit(options(op))
  par(mfrow = c(1, 2), mar = c(4.5, 4.8, 3, 1)); ymax <- max(c(bins$hi, curves$sd_years)) * 1.05
  for (pur in c("CPE", "ABSOLUTE")) {
    b <- bins[purity == pur]; cu <- curves[purity == pur]; cl <- if (pur == "CPE") TEAL else ORNG
    plot(b$median_purity, b$sd, ylim = c(0, ymax), xlim = c(min(cu$p), 1), pch = 19, col = cl, cex = 1.3, las = 1, xlab = L$f4x, ylab = L$f4y)
    segments(b$median_purity, b$lo, b$median_purity, b$hi, col = cl, lwd = 2)
    lines(cu$p, cu$sd_years, col = cl, lwd = 2, lty = 2); abline(h = benign_sd, col = GREY, lty = 3)
    legend("topleft", bty = "n", cex = .9, legend = c(paste0("κ = ", fmt(cu$kappa[1], 2, lang)), L$f4m, L$f4b),
           lty = c(NA, 2, 3), col = c(NA, cl, GREY))
    mtext(paste0(if (pur == "CPE") "A  " else "B  ", pur, " (n = ", sum(b$n), ")"), side = 3, adj = 0, line = 1, font = 2)
  }
  dev.off()
}

fig5 <- function(dec, lang, file) {
  L <- LAB[[lang]]; png_open(file); op <- options(OutDec = if (lang == "tr") "," else "."); on.exit(options(op))
  par(mar = c(4.5, 15, 2.5, 1.5)); comps <- names(L$comp); yb <- rev(seq_along(comps))
  plot(NA, xlim = range(c(-0.6, 1.2, dec$lo, dec$hi), na.rm = TRUE), ylim = c(.5, length(comps) + .5), yaxt = "n", ylab = "", xlab = L$f5x)
  abline(v = 0, col = "grey80"); abline(v = 1, col = "grey80", lty = 3)
  for (j in seq_along(comps)) for (c2 in c("TCGA-BRCA", "GSE287331")) {
    z <- dec[cohort == c2 & quantity == comps[j]]; if (!nrow(z)) next
    off <- if (c2 == "TCGA-BRCA") .12 else -.12; cl <- if (c2 == "TCGA-BRCA") TEAL else ORNG
    segments(z$lo, yb[j] + off, z$hi, yb[j] + off, col = cl, lwd = 2); points(z$est, yb[j] + off, pch = 19, col = cl, cex = 1.2)
  }
  axis(2, at = yb, labels = L$comp, las = 1, tick = FALSE, cex.axis = .9)
  legend("bottomright", bty = "n", pch = 19, lwd = 2, col = c(TEAL, ORNG), legend = c("TCGA-BRCA", "GSE287331"))
  dev.off()
}

## Supplementary Figure S1: standardised conditional residuals of the main TCGA-BRCA fit.
figS1 <- function(z, lang, file) {
  L <- LAB[[lang]]; png(file, width = 3600, height = 1300, res = 300, type = "cairo", family = "DejaVu Sans")
  op <- options(OutDec = if (lang == "tr") "," else "."); on.exit(options(op))
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, 2.5, 1)); col <- adjustcolor(TEAL, .6)
  qq <- qqnorm(z$z, plot.it = FALSE); plot(qq, pch = 19, cex = .6, col = col, xlab = L$qx, ylab = L$qy, las = 1, main = "")
  abline(0, 1, lty = 2, col = GREY); mtext("A", side = 3, adj = 0, line = .8, font = 2)
  for (k in 1:2) {
    x <- if (k == 1) z$purity else z$age
    plot(x, z$z, pch = 19, cex = .6, col = col, xlab = if (k == 1) L$px else L$f1x, ylab = L$qy, las = 1)
    abline(h = c(-2, 0, 2), lty = c(3, 1, 3), col = GREY); lines(lowess(x, z$z), col = ORNG, lwd = 2)
    mtext(LETTERS[k + 1], side = 3, adj = 0, line = .8, font = 2)
  }
  dev.off()
}
