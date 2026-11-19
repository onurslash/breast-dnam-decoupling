## Repeat the paper's analyses in another cohort.
##   Rscript fit_cohort.R cohort.csv [out.csv] [R]
## cohort.csv, one row per sample:
##   patient   woman identifier
##   region    TU for the tumour (at most one per woman); any other code is a benign sample (e.g. AN, CUB, OQ)
##   age       chronological age, years
##   lp        Horvath linear predictor; if absent, dnam_age (years) is converted
##   purity    optional; tumour purity in (0, 1], preferably not derived from methylation (e.g. ABSOLUTE, ASCAT)
##   NL        optional; 1 = non-luminal tumour, 0 = luminal
## What is fitted depends on what the cohort holds:
##   paired descriptive statistics          women with a tumour and a benign sample (most frequent benign region)
##   joint model: lambda, kappa, rho, R,    tumours with purity, and benign samples; R is estimated when some women
##   variance shares                        have two or more benign samples, otherwise fixed (argument R, default 0.49)
##   tumour-only purity exponent kappa      tumours with purity; benign samples are not needed
## Intervals: woman-level bootstrap, 1000 replicates (50 with QUICK=1). Example: Rscript fit_cohort.R example/example_data.csv
suppressMessages(library(data.table))
source("R/config.R"); source("R/jm_model.R"); source("R/descriptive.R")
arg <- commandArgs(TRUE)
if (!length(arg)) stop("usage: Rscript fit_cohort.R cohort.csv [out.csv] [R]", call. = FALSE)
out   <- if (length(arg) > 1) arg[2] else sub("([.]csv)?$", "_fit.csv", arg[1])
R_fix <- if (length(arg) > 2) as.numeric(arg[3]) else 0.49            # GSE287331 estimate
d <- fread(arg[1])
if (!"lp" %in% names(d)) d[, lp := horvath_lp(dnam_age)]
d <- d[is.finite(age) & is.finite(lp)]
ci <- function(x) if (length(x)) quantile(x, c(0.025, 0.975), na.rm = TRUE, names = FALSE) else c(NA_real_, NA_real_)
tabs <- list()

## Paired descriptive statistics on the most frequent benign region.
ref <- d[region != "TU", names(which.max(table(region)))]
w <- if (length(ref) && any(d$region == "TU")) paired_wide(d, ref, value = "lp", id = "patient") else data.table()
if (nrow(w) >= 10) tabs$descriptive <- paired_table(w, B_DESC, SEED)[, .(model = paste("descriptive,", ref), quantity, est, lo = boot_lo, hi = boot_hi)]

if ("purity" %in% names(d)) {
  zt <- if ("NL" %in% names(d) && d[region == "TU", uniqueN(na.omit(NL))] > 1) "NL" else NULL
  tu <- d[region == "TU" & is.finite(purity) & purity > 0 & purity <= 1]
  if (!is.null(zt)) tu <- tu[is.finite(NL)]
  ## Joint model (Equations 1-3).
  benign <- setdiff(unique(d$region), "TU")
  if (length(benign) && nrow(tu) >= 30) {
    X <- jm_prep(d, regions = benign, purity = "purity", zt = zt)
    spec <- list(purity = TRUE, rho = "const", disp = "pow", R = if (any(tabulate(X$B$id, X$n) > 1)) NA else R_fix)
    fit <- jm_fit(X, spec); est <- jm_derived(fit$par, X, spec)
    bt <- jm_boot(X, spec, fit, B = B_BOOT, seed = SEED)
    q <- vapply(names(est), function(k) ci(bt[[k]]), numeric(2))
    tabs$joint <- data.table(model = if (is.na(spec$R)) "joint, R estimated" else paste0("joint, R = ", R_fix),
                             quantity = names(est), est = unname(est), lo = q[1, ], hi = q[2, ])
  }
  ## Tumour-only purity exponent.
  if (nrow(tu) >= 30) {
    A <- (tu$age - 55) / 10; NL <- if (!is.null(zt)) tu$NL
    set.seed(SEED); kb <- replicate(B_BOOT, { i <- sample.int(nrow(tu), replace = TRUE); tumour_kappa(tu$lp[i], A[i], tu$purity[i], NL[i]) })
    q <- ci(kb)
    tabs$tumour <- data.table(model = "tumour only", quantity = c("tumours", "kappa"),
                              est = c(nrow(tu), tumour_kappa(tu$lp, A, tu$purity, NL)), lo = c(NA, q[1]), hi = c(NA, q[2]))
  }
}
if (!length(tabs)) stop("nothing to fit: need >= 10 women with a tumour and a benign sample, or >= 30 tumours with purity", call. = FALSE)
res_tab <- rbindlist(tabs)
fwrite(res_tab, out)
key <- c("n", "r_benign", "r_tumour", "sd_ratio", "level55", "lambda", "kappa", "R", "rho", "tumour_specific_sd_years",
         "shapley_woman", "shapley_structured", "shapley_unexplained", "tumours")
print(res_tab[quantity %in% key, .(model, quantity, est = signif(est, 3), lo = signif(lo, 3), hi = signif(hi, 3))], row.names = FALSE)
cat("written:", out, if (QUICK) "(QUICK: few bootstrap replicates)", "\n")
