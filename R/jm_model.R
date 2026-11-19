## Paired mixture location-scale model for tumour and benign DNAm clocks (base R + data.table).
##
##   Benign  N_ij = a + b*A_i + d_r + u_i + e_ij            u_i ~ N(0, su^2),  e_ij ~ N(0, se^2)
##   Tumour  T_i  = a + b*A_i + M(A_i, p_i) + rho_i*u_i + eps_i,   eps_i ~ N(0, s_i^2)
##     purity model: M = p*(g0 + g1*A)   lambda = 1 + g1/b   (malignant slope / benign slope)
##     bulk model  : M = t0 + t1*A       lambda_bulk = 1 + t1/b
##     rho_i       : constant rho, or 1 - p_i*(1 - h)  (stroma carries u fully, malignant cells carry h*u)
##     s_i^2       : "mix"  s0^2 + p^2 * sM^2 * exp(2*th*A)   (malignant dispersion diluted by purity)
##                   "pow"  sT^2 * p^(2*kap) * exp(2*th*A)    (kap = dilution exponent: 1 = SD proportional to purity)
##                   "age"  sT^2 * exp(2*th*A);  "const" sT^2
##                   spec$zvar = TRUE multiplies s_i^2 by exp(2*Z_i*v): tumour covariates (subtype) in the variance
##     spec$tme = TRUE adds (1 - p)*(c0 + c1*A): the non-malignant fraction of the tumour may deviate from the benign
##                   line (lambda_tme = 1 + c1/b); spec$lambda_tme fixes lambda_tme (sensitivity analysis), c0 stays free
## A = (age - 55)/10; LP scale (Horvath: 1 LP = 21 years above age 20).
## Likelihood, closed form, as p(N_i) p(T_i | N_i):
##   N_i (m samples, compound symmetric): within-woman SS/se^2 + m*rbar^2/(se^2 + m*su^2)
##   u_i | N_i ~ N(m*su^2*rbar/(se^2 + m*su^2), su^2*se^2/(se^2 + m*su^2))
##   T_i | N_i ~ N(mu_T + rho_i*E[u|N], rho_i^2*Var[u|N] + s_i^2)
## se^2 is identified only when some women have >= 2 benign samples; otherwise it is fixed through the
## reliability of one benign sample, R = su^2/(su^2 + se^2).
suppressMessages(library(data.table))
if (!exists("YR")) YR <- 21                      # Horvath: 1 LP unit = 21 years above age 20

gsum <- function(x, id, n) { s <- numeric(n); v <- rowsum(x, id); s[as.integer(rownames(v))] <- v; s }

## zt: names of tumour-level covariates entering the malignant mean (multiplied by purity in the purity model)
jm_prep <- function(d, regions = "AN", purity = NULL, zt = NULL) {
  d <- d[region %in% c(regions, "TU")]
  if (!is.null(purity)) { pv <- d[[purity]]; d <- d[region != "TU" | (is.finite(pv) & pv > 0 & pv <= 1)] }
  if (!is.null(zt)) d <- d[region != "TU" | complete.cases(d[, ..zt])]
  ids <- unique(d$patient); B <- d[region != "TU"]; Tm <- d[region == "TU"]
  stopifnot(!anyDuplicated(Tm$patient))
  Z <- if (length(regions) > 1) model.matrix(~ factor(region, levels = regions), B)[, -1, drop = FALSE] else matrix(0, nrow(B), 0)
  list(n = length(ids), regions = regions,
       B = list(id = match(B$patient, ids), A = (B$age - 55) / 10, y = B$lp, Z = unname(Z)),
       T = list(id = match(Tm$patient, ids), A = (Tm$age - 55) / 10, y = Tm$lp,
                p = if (is.null(purity)) rep(1, nrow(Tm)) else Tm[[purity]],
                Z = if (is.null(zt)) matrix(0, nrow(Tm), 0) else as.matrix(Tm[, ..zt])))
}

jm_mean_B <- function(P, X) {
  mu <- P$a + P$b * X$B$A
  if (ncol(X$B$Z)) mu <- mu + drop(X$B$Z %*% unlist(P[paste0("d", seq_len(ncol(X$B$Z)))]))
  mu
}
jm_mean_T <- function(P, X, spec) {
  A <- X$T$A; p <- X$T$p; Z <- X$T$Z
  zt <- if (!is.null(Z) && ncol(Z)) drop(Z %*% unlist(P[paste0("z", seq_len(ncol(Z)))])) else 0
  mu <- P$a + P$b * A + if (spec$purity) p * (P$g0 + P$g1 * A + zt) else P$t0 + P$t1 * A + zt
  if (isTRUE(spec$tme)) mu <- mu + (1 - p) * (P$c0 + jm_c1(P, spec) * A)
  mu
}
jm_c1 <- function(P, spec) if (is.null(spec$lambda_tme)) P$c1 else P$b * (spec$lambda_tme - 1)
jm_rho <- function(P, X, spec) if (spec$rho == "mix") 1 - X$T$p * (1 - P$h) else rep(P$rho, length(X$T$A))
jm_s2 <- function(P, X, spec) {
  A <- X$T$A; p <- X$T$p
  s2 <- switch(spec$disp,
               mix   = exp(2 * P$ls0) + p^2 * exp(2 * P$lsM + 2 * P$th * A),
               pow   = exp(2 * P$lsT + 2 * P$th * A + 2 * P$kap * log(p)),
               age   = exp(2 * P$lsT + 2 * P$th * A),
               const = rep(exp(2 * P$lsT), length(A)))
  if (isTRUE(spec$zvar)) s2 <- s2 * exp(2 * drop(X$T$Z %*% unlist(P[paste0("v", seq_len(ncol(X$T$Z)))])))
  s2
}
jm_var_u <- function(P, spec) {
  su2 <- exp(2 * P$lsu)
  c(su2 = su2, se2 = if (is.na(spec$R)) exp(2 * P$lse) else su2 * (1 - spec$R) / spec$R)
}

jm_nll <- function(p, X, spec) {
  P <- as.list(p); n <- X$n; v <- jm_var_u(P, spec); su2 <- v[[1]]; se2 <- v[[2]]
  r <- X$B$y - jm_mean_B(P, X); m <- tabulate(X$B$id, n)
  rbar <- ifelse(m > 0, gsum(r, X$B$id, n) / pmax(m, 1), 0)
  ssw <- pmax(gsum(r^2, X$B$id, n) - m * rbar^2, 0)
  k <- se2 + m * su2
  llN <- ifelse(m > 0, -0.5 * (m * log(2 * base::pi) + (m - 1) * log(se2) + log(k) + ssw / se2 + m * rbar^2 / k), 0)
  i <- X$T$id; Eu <- (m * su2 * rbar / k)[i]; Vu <- (su2 * se2 / k)[i]
  rho <- jm_rho(P, X, spec); vT <- rho^2 * Vu + jm_s2(P, X, spec)
  e <- X$T$y - jm_mean_T(P, X, spec) - rho * Eu
  -(sum(llN) - 0.5 * sum(log(2 * base::pi) + log(vT) + e^2 / vT))
}

jm_start <- function(X, spec) {
  B <- X$B; Tm <- X$T
  fb <- lm.fit(cbind(1, B$A, B$Z), B$y); cb <- unname(fb$coefficients); vN <- var(fb$residuals)
  off <- Tm$y - cb[1] - cb[2] * Tm$A; Zt <- if (is.null(Tm$Z)) matrix(0, length(off), 0) else Tm$Z
  ft <- if (spec$purity) lm.fit(cbind(Tm$p, Tm$p * Tm$A, Tm$p * Zt), off) else lm.fit(cbind(1, Tm$A, Zt), off)
  g <- unname(ft$coefficients); vT <- var(ft$residuals)
  p <- c(a = cb[1], b = cb[2])
  if (ncol(B$Z)) p <- c(p, setNames(cb[-(1:2)], paste0("d", seq_len(ncol(B$Z)))))
  p <- c(p, if (spec$purity) c(g0 = g[1], g1 = g[2]) else c(t0 = g[1], t1 = g[2]))
  if (ncol(Zt)) p <- c(p, setNames(g[-(1:2)], paste0("z", seq_len(ncol(Zt)))))
  if (isTRUE(spec$tme)) p <- c(p, c0 = 0, if (is.null(spec$lambda_tme)) c(c1 = 0))
  p <- c(p, lsu = 0.5 * log(0.6 * vN))
  if (is.na(spec$R)) p <- c(p, lse = 0.5 * log(0.4 * vN))
  p <- c(p, if (spec$rho == "mix") c(h = 0.5) else c(rho = 0.3))
  p <- c(p, switch(spec$disp,
                   mix   = c(ls0 = 0.5 * log(0.3 * vT), lsM = 0.5 * log(0.7 * vT / mean(Tm$p^2)), th = 0),
                   pow   = c(lsT = 0.5 * log(vT), th = 0, kap = 0.5),
                   age   = c(lsT = 0.5 * log(vT), th = 0),
                   const = c(lsT = 0.5 * log(vT))))
  if (isTRUE(spec$zvar)) p <- c(p, setNames(rep(0, ncol(Zt)), paste0("v", seq_len(ncol(Zt)))))
  p
}

jm_fit <- function(X, spec, start = jm_start(X, spec), polish = TRUE, hessian = TRUE) {
  f <- function(p) jm_nll(setNames(p, names(start)), X, spec)
  o <- optim(start, f, method = "BFGS", control = list(maxit = 5000, reltol = 1e-12))
  if (polish) {
    o <- optim(o$par, f, method = "Nelder-Mead", control = list(maxit = 20000, reltol = 1e-12))
    o <- optim(o$par, f, method = "BFGS", control = list(maxit = 5000, reltol = 1e-14))
  }
  V <- if (hessian) tryCatch(solve(optimHess(o$par, f)), error = function(e) NULL)
  list(par = setNames(o$par, names(start)), V = V, nll = o$value, conv = o$convergence, spec = spec)
}

## Two-or-more-factor Shapley split of v(all on) - v(all off); v takes a logical vector over factors.
shapley <- function(v, k) {
  G <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), k))); val <- apply(G, 1, v)
  key <- apply(G, 1, paste, collapse = "")
  vapply(seq_len(k), function(j) {
    off <- which(!G[, j]); s <- 0
    for (g in off) {
      on <- G[g, ]; on[j] <- TRUE; nS <- sum(G[g, -j])
      s <- s + factorial(nS) * factorial(k - nS - 1) / factorial(k) * (val[key == paste(on, collapse = "")] - val[g])
    }
    s
  }, 0)
}

## Derived quantities (year scale). Va = variance of A among the cohort's tumours.
jm_derived <- function(p, X, spec, Va = var(X$T$A)) {
  P <- as.list(p); v <- jm_var_u(P, spec); su2 <- v[[1]]; se2 <- v[[2]]
  A <- X$T$A; pr <- X$T$p; rho <- jm_rho(P, X, spec); s2 <- jm_s2(P, X, spec)
  M <- jm_mean_T(P, X, spec); lf <- lm.fit(cbind(1, A), M)
  bT <- unname(lf$coefficients[2]); VP <- mean(lf$residuals^2)           # mean structure (purity, subtype) beyond age
  VI <- mean(s2); VH <- mean(rho^2) * su2; VS <- VP + VI                    # unexplained; woman-level; sample-level
  VN <- su2 + se2; VT <- VH + VS
  r2 <- function(b, V) b^2 * Va / (b^2 * Va + V)
  ## four factors: slope (b -> bT), woman-level (su2 -> E[rho^2] su2),
  ## structured mean (0 -> VP), unexplained sample-level (se2 -> E[s_i^2])
  val <- function(on) r2(if (on[1]) bT else P$b, (if (on[2]) VH else su2) + (if (on[3]) VP else 0) + (if (on[4]) VI else se2))
  dr2 <- r2(bT, VT) - r2(P$b, VN); sh <- shapley(val, 4) / dr2
  out <- c(b_years_per_decade = YR * P$b, bulk_slope_ratio = bT / P$b,
           su_years = YR * sqrt(su2), se_years = YR * sqrt(se2), R = su2 / VN,
           rho_mean = mean(rho), tumour_specific_sd_years = YR * sqrt(VS),
           sd_full_purity_years = YR * sqrt(jm_s2(P, list(T = list(A = 0, p = 1, Z = matrix(0, 1, ncol(X$T$Z)))), spec)),
           structured_sd_years = YR * sqrt(VP), unexplained_sd_years = YR * sqrt(VI),
           sd_ratio = sqrt(VT / VN), share_woman_level = VH / VT, share_structured = VP / VT,
           r2_benign = r2(P$b, VN), r2_tumour = r2(bT, VT), delta_r2 = dr2,
           shapley_slope = sh[1], shapley_woman = sh[2], shapley_structured = sh[3], shapley_unexplained = sh[4])
  out <- c(out, if (spec$purity) c(lambda = 1 + P$g1 / P$b) else c(lambda_bulk = 1 + P$t1 / P$b))
  if (spec$purity) {                       # exact split of bulk_slope_ratio - 1 (sample moments of A, purity, Z)
    Zt <- if (ncol(X$T$Z)) drop(X$T$Z %*% unlist(P[paste0("z", seq_len(ncol(X$T$Z)))])) else 0 * A
    k <- P$b * mean((A - mean(A))^2)
    cv <- function(x) mean((A - mean(A)) * (x - mean(x)))
    out <- c(out, bulk_from_slope = P$g1 * cv(pr * A) / k, bulk_from_purity_age = P$g0 * cv(pr) / k,
             bulk_from_covariate_age = cv(pr * Zt) / k)
    if (isTRUE(spec$tme)) { c1 <- jm_c1(P, spec)
      out <- c(out, lambda_tme = 1 + c1 / P$b, tme_offset55_years = YR * P$c0,
               bulk_from_tme = (P$c0 * cv(1 - pr) + c1 * cv((1 - pr) * A)) / k) }
  }
  if (spec$rho == "mix") out <- c(out, h = P$h) else out <- c(out, rho = P$rho)
  if (spec$disp == "mix") out <- c(out, sM_years = YR * exp(P$lsM), s0_years = YR * exp(P$ls0),
                                   malignant_share_of_tumour_specific = mean(pr^2 * exp(2 * P$lsM + 2 * P$th * A)) / VS)
  if (spec$disp == "pow") out <- c(out, kappa = P$kap)
  if (spec$disp %in% c("mix", "age", "pow")) out <- c(out, sd_ratio_per_decade = exp(P$th))
  if (isTRUE(spec$zvar)) out <- c(out, setNames(exp(unlist(P[paste0("v", seq_len(ncol(X$T$Z)))])), paste0("sd_ratio_z", seq_len(ncol(X$T$Z)))))
  out
}

## Delta-method table for derived quantities (numerical Jacobian, central differences).
jm_table <- function(fit, X, spec, h = 1e-5) {
  g <- function(p) jm_derived(setNames(p, names(fit$par)), X, spec)
  est <- g(fit$par)
  J <- vapply(seq_along(fit$par), function(k) { e <- replace(numeric(length(fit$par)), k, h); (g(fit$par + e) - g(fit$par - e)) / (2 * h) },
              numeric(length(est)))
  se <- if (is.null(fit$V)) rep(NA_real_, length(est)) else sqrt(pmax(rowSums((J %*% fit$V) * J), 0))
  data.table(quantity = names(est), est = unname(est), se = se, lo = est - 1.96 * se, hi = est + 1.96 * se)
}

## Standardised residuals: tumours conditional on the woman's benign samples, (T - E[T|N]) / sd(T|N);
## benign samples marginal, (N - mu) / sqrt(su^2 + se^2).
jm_resid <- function(fit, X, spec) {
  P <- as.list(fit$par); v <- jm_var_u(P, spec); n <- X$n
  r <- X$B$y - jm_mean_B(P, X); m <- tabulate(X$B$id, n)
  rbar <- ifelse(m > 0, gsum(r, X$B$id, n) / pmax(m, 1), 0); k <- v[["se2"]] + m * v[["su2"]]
  i <- X$T$id; Eu <- (m * v[["su2"]] * rbar / k)[i]; Vu <- (v[["su2"]] * v[["se2"]] / k)[i]; rho <- jm_rho(P, X, spec)
  list(tumour = (X$T$y - jm_mean_T(P, X, spec) - rho * Eu) / sqrt(rho^2 * Vu + jm_s2(P, X, spec)),
       benign = r / sqrt(v[["su2"]] + v[["se2"]]))
}

## Simulate a data set with the design of X (ages, purities, which samples exist) from parameters p.
jm_simulate <- function(p, X, spec) {
  P <- as.list(p); v <- jm_var_u(P, spec); u <- rnorm(X$n, 0, sqrt(v[[1]]))
  X$B$y <- jm_mean_B(P, X) + u[X$B$id] + rnorm(length(X$B$A), 0, sqrt(v[[2]]))
  X$T$y <- jm_mean_T(P, X, spec) + jm_rho(P, X, spec) * u[X$T$id] + rnorm(length(X$T$A), 0, sqrt(jm_s2(P, X, spec)))
  X
}

## Simulation study: bias, empirical SD, mean model SE and Wald coverage of the derived quantities.
jm_sim_study <- function(X, spec, ptrue, nsim = 500, seed = 1923L, keep = NULL) {
  truth <- jm_derived(ptrue, X, spec); set.seed(seed)
  res <- rbindlist(lapply(seq_len(nsim), function(s) {
    Xs <- jm_simulate(ptrue, X, spec)
    f <- tryCatch(jm_fit(Xs, spec, start = ptrue, polish = FALSE), error = function(e) NULL)
    if (is.null(f) || f$conv != 0 || is.null(f$V)) return(NULL)
    cbind(sim = s, jm_table(f, Xs, spec))
  }))
  res[, truth := truth[quantity]]
  out <- res[, .(truth = truth[1], mean_est = mean(est), bias = mean(est - truth), emp_sd = sd(est),
                 mean_se = mean(se, na.rm = TRUE), coverage = mean(lo <= truth & truth <= hi, na.rm = TRUE), n_ok = .N),
             by = quantity]
  if (!is.null(keep)) out <- out[quantity %in% keep]
  out[]
}

## Woman-level (cluster) bootstrap of the derived quantities; returns one row per successful replicate.
## R: optional vector of B reliabilities (e.g. bootstrap draws from another cohort); replicate b then fixes R = R[b].
jm_boot <- function(X, spec, fit, B = 1000, seed = 1923L, R = NULL) {
  set.seed(seed); n <- X$n
  bl <- split(seq_along(X$B$id), factor(X$B$id, levels = seq_len(n)))
  tl <- split(seq_along(X$T$id), factor(X$T$id, levels = seq_len(n)))
  one <- function(b) {
    s <- if (is.null(R)) spec else modifyList(spec, list(R = R[[b]]))
    w <- sample.int(n, n, replace = TRUE)
    bi <- unlist(bl[w], use.names = FALSE); ti <- unlist(tl[w], use.names = FALSE)
    Xb <- list(n = n, regions = X$regions,
               B = list(id = rep(seq_len(n), lengths(bl[w])), A = X$B$A[bi], y = X$B$y[bi], Z = X$B$Z[bi, , drop = FALSE]),
               T = list(id = rep(seq_len(n), lengths(tl[w])), A = X$T$A[ti], y = X$T$y[ti], p = X$T$p[ti],
                        Z = X$T$Z[ti, , drop = FALSE]))
    f <- tryCatch(jm_fit(Xb, s, start = fit$par, polish = FALSE, hessian = FALSE), error = function(e) NULL)
    if (is.null(f) || f$conv != 0) return(NULL)
    c(list(rep = b), as.list(jm_derived(f$par, Xb, s)))
  }
  rbindlist(lapply(seq_len(B), one))
}

## Tumour-only location-scale model, for cohorts without benign samples: mean (1, A, p, pA[, p NL]) as in the tumour
## equation, log variance 2 kappa log p + 2 theta A. Profile likelihood over (kappa, theta); returns kappa.
tumour_kappa <- function(y, A, p, NL = NULL) {
  X <- cbind(1, A, p, p * A, if (length(unique(NL)) > 1) p * NL); lp <- log(p); n <- length(y)
  nll <- function(th) { lv <- 2 * th[1] * lp + 2 * th[2] * A; r <- lm.wfit(X, y, exp(-(lv - mean(lv))))$residuals
    0.5 * (sum(lv) + n * log(mean(r^2 * exp(-lv)))) }
  optim(c(0.5, 0), nll, method = "L-BFGS-B", lower = c(-6, -3), upper = c(10, 3))$par[1]
}
