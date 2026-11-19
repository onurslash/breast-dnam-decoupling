## Base-R figures (English): model schematic, null CpG sets, non-malignant compartment sensitivity.

## Figure 1 (new): schematic of the paired mixture location-scale model. Panel B illustrates the model with values close to
## the TCGA-BRCA estimates (benign slope 6.3 years per decade, lambda 0.55, unexplained SD 28.6 years at full purity, kappa 1.83).
figR_schematic <- function(file) {
  png(file, width = 3600, height = 1800, res = 300, type = "cairo", family = "DejaVu Sans")
  layout(matrix(1:2, 1), widths = c(1.4, 1)); par(mar = c(.3, .3, 2.2, .3))
  plot.new(); plot.window(c(0, 10), c(0.4, 10))
  box_ <- function(x0, y0, x1, y1, col, a = .12) rect(x0, y0, x1, y1, col = adjustcolor(col, a), border = col, lwd = 1.6)
  ## latent woman-level deviation
  symbols(5, 8.75, circles = .6, inches = FALSE, add = TRUE, bg = adjustcolor(GREY, .15), fg = GREY, lwd = 1.6)
  text(5, 8.95, expression(u[i]), cex = 1.05); text(5, 8.5, expression(N(0, sigma[u]^2)), cex = .62)
  text(5, 9.75, "woman-level deviation", cex = .72, col = GREY)
  ## benign samples
  xb <- c(.15, 1.75, 3.35)
  for (k in 1:3) { box_(xb[k], 5.1, xb[k] + 1.45, 6.5, TEAL); arrows(4.55, 8.35, xb[k] + .72, 6.55, length = .07, col = GREY, lwd = 1.3)
    text(xb[k] + .72, 5.8, c(expression(N[i1] ~ "(CUB)"), expression(N[i2] ~ "(OQ)"), expression(N[i3] ~ "(AN)"))[k], cex = .78) }
  text(2.05, 7.35, "loading 1", cex = .62, col = GREY, srt = 22)
  text(2.4, 4.65, "Benign samples (1 to 3 per woman)", font = 2, cex = .78, col = TEAL)
  text(2.4, 3.9, expression(N[ij] == alpha + beta * A[i] + delta[r] + u[i] + e[ij]), cex = .76)
  text(2.4, 3.2, expression(e[ij] ~ "~" ~ N(0, sigma[e]^2)), cex = .74)
  text(2.4, 2.5, expression(R == sigma[u]^2 / (sigma[u]^2 + sigma[e]^2)), cex = .74)
  ## tumour sample: two compartments
  box_(5.55, 4.95, 9.95, 6.65, ORNG, .05)
  box_(5.7, 5.1, 7.65, 6.5, GREY); box_(7.85, 5.1, 9.8, 6.5, ORNG)
  text(6.67, 6.05, "non-malignant", cex = .72); text(6.67, 5.55, expression(1 - pi[i]), cex = .78)
  text(8.82, 6.05, "malignant", cex = .72); text(8.82, 5.55, expression(pi[i]), cex = .78)
  arrows(5.45, 8.35, 7.75, 6.7, length = .07, col = GREY, lwd = 1.3); text(6.85, 7.75, expression("loading" ~ rho), cex = .7, col = GREY, srt = -27)
  text(7.75, 4.65, expression(bold("Tumour sample") ~ bold(T[i])), cex = .78, col = ORNG)
  text(6.67, 4.05, expression(alpha + beta * A[i]), cex = .68)
  text(8.82, 4.05, expression(alpha + gamma[0] + gamma[2] * Z[i] + (beta + gamma[1]) * A[i]), cex = .62)
  text(7.75, 3.2, expression(T[i] == alpha + beta * A[i] + pi[i] * (gamma[0] + gamma[1] * A[i] + gamma[2] * Z[i]) + rho * u[i] + epsilon[i]), cex = .7)
  text(7.75, 2.5, expression(epsilon[i] ~ "~" ~ N(0, sigma[T]^2 * pi[i]^{2 * kappa} * e^{2 * theta * A[i]})), cex = .72)
  segments(.3, 1.75, 9.7, 1.75, col = "grey85")
  text(5, 1.15, expression(lambda == 1 + gamma[1] / beta ~ "      " ~ A[i] == (age[i] - 55) / 10 ~ "      " ~ "DNAm age" == 21 %*% LP + 20 ~ "(age > 20)"), cex = .72)
  mtext("A  Model", side = 3, adj = 0, line = .6, font = 2)
  ## B: illustration of the mean lines and the purity-scaled dispersion
  par(mar = c(4.3, 4.5, 2.2, 1)); a <- seq(30, 90, 1); A <- (a - 55) / 10; b <- 6.3; lam <- .55; sT <- 28.6; kap <- 1.83
  mB <- 55 + b * A; mM <- function(p) 55 + b * A + p * (b * (lam - 1) * A); sd_ <- function(p) sT * p^kap
  plot(NA, xlim = c(30, 90), ylim = c(10, 110), xlab = "Chronological age (years)", ylab = "DNAm age (years)", las = 1)
  for (p in c(.9, .5)) { cl <- if (p == .5) adjustcolor(ORNG, .55) else ORNG
    polygon(c(a, rev(a)), c(mM(p) - sd_(p), rev(mM(p) + sd_(p))), col = adjustcolor(ORNG, if (p == .5) .16 else .1), border = NA)
    lines(a, mM(p), col = cl, lwd = 2, lty = if (p == .5) 2 else 1) }
  polygon(c(a, rev(a)), c(mB - 4.7, rev(mB + 4.7)), col = adjustcolor(TEAL, .22), border = NA); lines(a, mB, col = TEAL, lwd = 2)
  abline(0, 1, lty = 3, col = GREY)
  legend("topleft", bty = "n", cex = .72, lwd = 2, lty = c(1, 1, 2), col = c(TEAL, ORNG, adjustcolor(ORNG, .55)),
         legend = c("benign: slope 6.3 y per decade, SD 4.7 y",
                    bquote("tumour," ~ pi == 0.9 * ":" ~ "SD" ~ .(round(sd_(.9))) ~ "y"),
                    bquote("tumour," ~ pi == 0.5 * ":" ~ "SD" ~ .(round(sd_(.5))) ~ "y")))
  text(89, 14, expression(lambda == 0.55 * "," ~ kappa == 1.83), adj = 1, cex = .72, col = GREY)
  mtext("B  Mean and dispersion (illustration)", side = 3, adj = 0, line = .6, font = 2)
  dev.off()
}

## Supplementary figure: the Horvath LP against 600 null LPs built from non-clock CpGs with the Horvath weights.
figR_null <- function(ns, file) {
  png(file, width = 3600, height = 1300, res = 300, type = "cairo", family = "DejaVu Sans")
  par(mfrow = c(1, 4), mar = c(4.2, 4.5, 2.5, .8)); fam <- c("RANDOM", "MATCHED", "AGEMATCHED"); lab <- c("random", "mean/SD\nmatched", "age-assoc.\nmatched")
  pan <- list(c("sd_benign_resid", "Benign residual SD (LP)"), c("sd_tumour_resid", "Tumour residual SD (LP)"),
              c("kappa_CPE", expression("Purity exponent" ~ kappa ~ "(CPE)")), c("kappa_ABSOLUTE", expression("Purity exponent" ~ kappa ~ "(ABSOLUTE)")))
  h <- ns[family == "Horvath"]
  for (k in seq_along(pan)) { v <- pan[[k]][[1]]; y <- lapply(fam, function(f) ns[family == f][[v]])
    boxplot(y, names = lab, outline = FALSE, col = adjustcolor(TEAL, .15), border = TEAL, las = 1, ylab = pan[[k]][[2]],
            ylim = range(c(unlist(y), h[[v]])), cex.axis = .8, mgp = c(3.2, .8, 0))
    for (j in seq_along(fam)) points(jitter(rep(j, length(y[[j]])), .6), y[[j]], pch = 16, cex = .35, col = adjustcolor(TEAL, .35))
    abline(h = h[[v]], col = ORNG, lwd = 2.2); mtext(LETTERS[k], side = 3, adj = 0, line = .8, font = 2)
    if (k == 1) text(3.45, h[[v]], "Horvath clock", col = ORNG, adj = c(1, -.4), cex = .85) }
  dev.off()
}

## Supplementary figure: malignant slope ratio when the non-malignant cells of the tumour have age-slope ratio lambda_TME.
figR_tme <- function(g, free, file) {
  png(file, width = 3000, height = 1400, res = 300, type = "cairo", family = "DejaVu Sans")
  par(mfrow = c(1, 2), mar = c(4.5, 4.8, 2.5, 1))
  for (q in c("lambda", "kappa")) {
    plot(NA, xlim = c(-.05, 1.35), ylim = range(g[quantity == q, c(lo, hi)], free[quantity == q, c(lo, hi)]), las = 1,
         xlab = expression("Age-slope ratio of the non-malignant cells," ~ lambda[TME]),
         ylab = if (q == "lambda") expression("Malignant slope ratio" ~ lambda) else expression("Purity exponent" ~ kappa))
    if (q == "lambda") abline(h = c(0, 1), col = "grey80", lty = c(1, 3))
    for (pur in c("CPE", "ABSOLUTE")) { z <- g[purity == pur & quantity == q]; cl <- if (pur == "CPE") TEAL else ORNG; off <- if (pur == "CPE") -.012 else .012
      polygon(c(z$lambda_tme, rev(z$lambda_tme)), c(z$lo, rev(z$hi)), col = adjustcolor(cl, .12), border = NA)
      lines(z$lambda_tme, z$est, col = cl, lwd = 2); points(z$lambda_tme, z$est, pch = 19, col = cl, cex = .8)
      f <- free[purity == pur]; fx <- f[quantity == "lambda_tme"]; fy <- f[quantity == q]
      segments(fx$est + off, fy$lo, fx$est + off, fy$hi, col = cl, lwd = 1.5); segments(fx$lo, fy$est, fx$hi, fy$est, col = cl, lwd = 1.5, lty = 3)
      points(fx$est + off, fy$est, pch = 23, bg = "white", col = cl, cex = 1.3, lwd = 2) }
    abline(v = 1, col = GREY, lty = 2)
    if (q == "lambda") legend("topright", bty = "n", cex = .8, col = c(TEAL, ORNG, GREY), pch = c(19, 19, 23), pt.bg = "white", lwd = c(2, 2, NA),
                              legend = c("CPE, fixed", "ABSOLUTE, fixed", expression(lambda[TME] ~ "estimated")))
    mtext(if (q == "lambda") "A" else "B", side = 3, adj = 0, line = .8, font = 2) }
  dev.off()
}
