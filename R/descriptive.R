## Descriptive paired analysis on the Horvath linear predictor (LP).
## Years = 21 x LP above age 20, so slopes and SDs on the LP scale are multiplied by k = 21.
suppressMessages(library(data.table))

## One row per woman with a tumour (TU) and a benign value (column N) from region `ref`.
paired_wide <- function(d, ref, value = "horvath_lp", id = "patient_id") {
  w <- dcast(d[region %in% c("TU", ref)], as.formula(paste(id, "+ age ~ region")), value.var = value,
             fun.aggregate = function(z) z[1])
  setnames(w, ref, "N")
  w[is.finite(TU) & is.finite(N) & is.finite(age)]
}

## OLS with HC3 standard errors (MacKinnon & White 1985).
hc3 <- function(X, y) {
  f <- lm.fit(X, y); Q <- qr.Q(f$qr); h <- rowSums(Q^2)
  B <- chol2inv(qr.R(f$qr)); u <- f$residuals / (1 - h)
  list(coef = unname(f$coefficients), se = sqrt(diag(B %*% crossprod(X * u) %*% B)))
}

## Point statistics for one paired table; k converts the score to years.
paired_stats <- function(w, k = YR) {
  a <- w$age - 55; X <- cbind(1, a); n <- nrow(w)
  fN <- lm.fit(X, w$N); fT <- lm.fit(X, w$TU); fD <- lm.fit(X, w$TU - w$N)
  sN <- sqrt(sum(fN$residuals^2) / (n - 2)); sT <- sqrt(sum(fT$residuals^2) / (n - 2))
  c(n = n, r_benign = cor(w$N, w$age), r_tumour = cor(w$TU, w$age),
    slope_benign = 10 * k * fN$coefficients[[2]], slope_tumour = 10 * k * fT$coefficients[[2]],
    sd_benign = k * sN, sd_tumour = k * sT, sd_ratio = sT / sN,
    mad_ratio = mad(fT$residuals) / mad(fN$residuals),
    slope_difference = 10 * k * fD$coefficients[[2]], level55 = k * fD$coefficients[[1]])
}

## Table: estimates, HC3 intervals for the slope difference and level, woman-level bootstrap otherwise.
paired_table <- function(w, B, seed, k = YR) {
  est <- paired_stats(w, k)
  h <- hc3(cbind(1, w$age - 55), w$TU - w$N)
  set.seed(seed)
  bt <- t(replicate(B, paired_stats(w[sample.int(nrow(w), replace = TRUE)], k)))
  ci <- apply(bt, 2, quantile, c(.025, .975))
  out <- data.table(quantity = names(est), est = unname(est), boot_lo = ci[1, ], boot_hi = ci[2, ],
                    hc3_lo = NA_real_, hc3_hi = NA_real_)
  q <- qt(0.975, nrow(w) - 2)                                  # t quantile with n - 2 df
  out[quantity == "slope_difference", `:=`(hc3_lo = 10 * k * (h$coef[2] - q * h$se[2]), hc3_hi = 10 * k * (h$coef[2] + q * h$se[2]))]
  out[quantity == "level55", `:=`(hc3_lo = k * (h$coef[1] - q * h$se[1]), hc3_hi = k * (h$coef[1] + q * h$se[1]))]
  out[]
}

## Horvath inverse age transformation (LP -> years) and its forward form (years -> LP).
horvath_years <- function(lp) ifelse(lp > 0, 21 * lp + 20, 21 * exp(lp) - 1)
horvath_lp <- function(age) ifelse(age <= 20, log(age + 1) - log(21), (age - 20) / 21)
