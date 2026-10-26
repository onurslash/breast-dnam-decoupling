## Figures 1-5 in English and Turkish (results/figures/).
two <- fread(res("tcga_two_stage_lambda.csv"))[purity == "CPE"]
lam <- grid[quantity == "lambda" & R == R_GSE, .(purity, subtype_term, disp, est, lo, hi)][order(purity != "CPE", -subtype_term, disp != "pow")]
lam[, `:=`(lab_en = mapply(LAB$en$spec, purity, subtype_term, disp), lab_tr = mapply(LAB$tr$spec, purity, subtype_term, disp))]
lam <- rbind(lam, data.table(purity = "two-stage", subtype_term = NA, disp = NA, est = two$lambda, lo = two$lo, hi = two$hi,
                             lab_en = LAB$en$twostage, lab_tr = LAB$tr$twostage))
dec <- rbind(tcga_cpe$tab[grepl("^shapley_", quantity), .(cohort = "TCGA-BRCA", quantity, est, lo = bootR_lo, hi = bootR_hi)],
             gse_main[grepl("^shapley_", quantity) & quantity != "shapley_structured", .(cohort = "GSE287331", quantity, est, lo = boot_lo, hi = boot_hi)])
for (lang in c("en", "tr")) {
  fig1(list(`TCGA-BRCA` = w_tcga, GSE287331 = w_gse), lang, res(sprintf("figures/%s_fig1.png", lang)))
  fig2(benign_res, flips, flip_obs$proportion, lang, res(sprintf("figures/%s_fig2.png", lang)))
  fig3(lam, lang, res(sprintf("figures/%s_fig3.png", lang)))
  fig4(disp, curves, bulk[region == "AN", resid_sd_years], lang, res(sprintf("figures/%s_fig4.png", lang)))
  fig5(dec, lang, res(sprintf("figures/%s_fig5.png", lang)))
  figS1(zres, lang, res(sprintf("figures/%s_figS1.png", lang)))
}
