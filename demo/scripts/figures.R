## Two base-R figures for the report.  Usage: Rscript demo/scripts/figures.R <data.csv> <estimates.csv> <recovery.csv> <out dir>
source("demo/scripts/demo_lib.R"); source("R/descriptive.R")
a <- commandArgs(TRUE); d <- fread(a[1]); e <- fread(a[2]); r <- fread(a[3]); dir.create(a[4], FALSE, TRUE)
TEAL <- "#177E79"; ORNG <- "#BC6438"
png(file.path(a[4], "data.png"), 2400, 1100, res = 220)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1))
d[, years := horvath_years(lp)]
plot(years ~ age, d[region != "TU"], pch = 19, cex = .6, col = TEAL, ylim = range(d$years), xlab = "Chronological age (years)",
     ylab = "DNAm age (years)", las = 1)
points(years ~ age, d[region == "TU"], pch = 17, cex = .6, col = ORNG); abline(0, 1, lty = 3)
legend("topleft", c("Benign", "Tumour"), pch = c(19, 17), col = c(TEAL, ORNG), bty = "n")
mtext("A  Simulated paired data", 3, .8, adj = 0, font = 2)
b <- d[region != "TU", coef(lm(years ~ age))]; tu <- d[region == "TU"][, res := years - (b[1] + b[2] * age)]
plot(res ~ purity, tu, pch = 17, cex = .7, col = ORNG, las = 1, xlab = "Tumour purity", ylab = "Tumour minus benign line (years)")
abline(h = 0, lty = 3); mtext("B  Scatter grows with purity", 3, .8, adj = 0, font = 2)
dev.off()
k <- e[match(names(KEY), quantity)]; k[, rel := (est - truth) / abs(truth)]
png(file.path(a[4], "estimates.png"), 2400, 1000, res = 220)
par(mar = c(4.5, 21, 2.5, 1)); y <- rev(seq_len(nrow(k)))
sc <- function(v) (v - k$truth) / abs(k$truth)                       # every quantity relative to its true value
plot(sc(k$est), y, xlim = range(c(-1, 1, sc(k$lo), sc(k$hi)), na.rm = TRUE), yaxt = "n", ylab = "", pch = 19, col = TEAL, las = 1,
     xlab = "(estimate - truth) / |truth|, with 95% interval")
segments(sc(k$lo), y, sc(k$hi), y, col = TEAL, lwd = 2); abline(v = 0, lty = 2)
axis(2, y, KEY[k$quantity], las = 1, tick = FALSE, cex.axis = .85)
mtext(sprintf("Estimates against the truth (one data set); recovery over %d replicates in the table", r$replicates[1]), 3, .8, adj = 0, font = 2, cex = .9)
dev.off()
