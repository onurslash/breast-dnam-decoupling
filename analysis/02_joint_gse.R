## GSE287331: joint model with three benign regions (reliability of one benign sample) and same-batch sensitivity.
spec_gse <- list(purity = FALSE, rho = "const", disp = "age", R = NA)
X_gse <- jm_prep(gse_joint, regions = c("CUB", "OQ", "AN"))
fit_gse <- jm_fit(X_gse, spec_gse)
bt <- jm_boot(X_gse, spec_gse, fit_gse, B = B_BOOT, seed = SEED)
boot_ci <- function(bt) melt(bt[, lapply(.SD, as.numeric), .SDcols = !"rep"], measure.vars = setdiff(names(bt), "rep"))[,
  .(boot_lo = quantile(value, .025, na.rm = TRUE), boot_hi = quantile(value, .975, na.rm = TRUE), valid = sum(is.finite(value))),
  by = .(quantity = as.character(variable))]
gse_main <- merge(jm_table(fit_gse, X_gse, spec_gse), boot_ci(bt), by = "quantity", sort = FALSE)
fwrite(cbind(women = X_gse$n, benign = length(X_gse$B$y), tumours = length(X_gse$T$y), gse_main), res("gse_joint_main.csv"))
saveRDS(list(fit = fit_gse, X = X_gse, spec = spec_gse), res("gse_main_fit.rds"))
R_GSE  <- round(gse_main[quantity == "R", est], 3)
R_boot <- bt$R                                              # bootstrap draws of R, carried to TCGA-BRCA in 03
R_LO   <- round(unname(quantile(R_boot, .025)), 2)          # lower bootstrap limit, added to the TCGA-BRCA R grid

X_sb <- jm_prep(gse_joint, regions = c("CUB", "OQ"))
fwrite(jm_table(jm_fit(X_sb, spec_gse), X_sb, spec_gse), res("gse_joint_samebatch.csv"))

