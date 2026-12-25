args <- commandArgs(trailingOnly = TRUE)
in_dir <- if (length(args) >= 1) args[1] else "outputs"
out_dir <- if (length(args) >= 2) args[2] else "reproduced_tables"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
m <- function(s) gsub("-", "−", as.character(s), fixed = TRUE)
f1 <- function(x) m(sprintf("%.1f", x))
f2 <- function(x) m(sprintf("%.2f", x))
f3 <- function(x) m(sprintf("%.3f", x))
p_cell <- function(p) {
  if (p < 0.001) return("<0.001")
  if (p > 0.99) return(">0.99")
  if (p < 0.01) return(sprintf("%.3f", p))
  sprintf("%.2f", p)
}
diag <- read.csv(file.path(in_dir, "clean_model_diagnostics.csv"))$value
names(diag) <- read.csv(file.path(in_dir, "clean_model_diagnostics.csv"))$metric
pv <- read.csv(file.path(in_dir, "clean_prior_variants.csv"))
rownames(pv) <- pv$scenario
b15 <- pv["baseline_15", ]
qtab <- read.csv(file.path(in_dir, "stage2_baseline_quantiles.csv"))
scal <- read.csv(file.path(in_dir, "stage2_baseline_scalars.csv"))
bfit <- read.csv(file.path(in_dir, "clean_stage1_bucket_fit.csv"))

qrow <- function(col, yr) {
  r <- qtab[qtab$year == yr, ]
  c(f2(r[[paste0(col, "_lo")]]), f2(r[[paste0(col, "_med")]]), f2(r[[paste0(col, "_hi")]]))
}
sr12 <- f1(qtab$sr_lo[qtab$year == 2012] * 100)
sr12m <- f1(qtab$sr_med[qtab$year == 2012] * 100)
sr12h <- f1(qtab$sr_hi[qtab$year == 2012] * 100)
stopifnot(sr12m == "38.3", sr12 == "33.1", sr12h == "48.6")
stopifnot(f2(scal$cf_cagr_12_19_med) == "−1.35", f2(scal$cf_cagr_12_19_lo) == "−2.73", f2(scal$cf_cagr_12_19_hi) == "−0.09", abs(scal$cf_cagr_12_19_med - (-1.347759)) < 1e-5)
stopifnot(f1(b15$sr_diff_med * 100) == "29.1", f1(b15$sr_diff_lo * 100) == "20.1", f1(b15$sr_diff_hi * 100) == "42.5")
stopifnot(f1(b15$ffp19_med * 100) == "17.3", f3(b15$f0_med) == "−1.841", f3(b15$scx_med) == "0.619")
stopifnot(sprintf("%.2f", diag["nat_ppp_chisq_CU"]) == "0.50", round(diag["ess_min_main"]) == 5425)

pv_tab <- data.frame(
  scenario = pv$scenario,
  CF_CAGR_2012_2019 = sapply(pv$cf12_19_med, f2),
  CrI = paste0(sapply(pv$cf12_19_lo, f2), " to ", sapply(pv$cf12_19_hi, f2)),
  sr_change_pp = paste0(sapply(pv$sr_diff_med * 100, f1), " (", sapply(pv$sr_diff_lo * 100, f1), " to ", sapply(pv$sr_diff_hi * 100, f1), ")"),
  P_sr_inc = sapply(pv$p_sr_inc, f3), P_CF_lt0 = sapply(pv$p_cf_lt0, f3), stringsAsFactors = FALSE
)
stopifnot(pv_tab$CF_CAGR_2012_2019[2] == "−1.65", pv_tab$CF_CAGR_2012_2019[3] == "−0.88", pv_tab$CF_CAGR_2012_2019[4] == "−0.96")

lhs <- read.csv(file.path(in_dir, "joint_sensitivity_lhs.csv"))
stopifnot(nrow(lhs) == 32)
lhs_range_cf <- paste0(f2(min(lhs$cf12_19_med)), " to ", f2(max(lhs$cf12_19_med)))
stopifnot(lhs_range_cf == "−2.99 to 1.04")

stress <- read.csv(file.path(in_dir, "joint_stress_scenarios.csv"))
stopifnot(f2(min(stress$cf12_19_med)) == "−2.44", f2(max(stress$cf12_19_med)) == "0.21")

vtime <- read.csv(file.path(in_dir, "validation_time_summary.csv"), check.names = FALSE)
vloso <- read.csv(file.path(in_dir, "validation_loso_summary.csv"))
rownames(vloso) <- vloso$pathogen
t4_rows <- list()
for (ph in c("Campylobacter", "Salmonella", "STEC", "Shigella")) {
  r <- vtime[vtime$layer == "forward_2018_2023" & vtime$pathogen == ph, ]
  t4_rows[[length(t4_rows) + 1]] <- data.frame(layer = "Forward 2018-2023 C", pathogen = ph, N = r$n_state_cells_C,
    CRPS_4PFLOW = f1(r$C_a_crps), CRPS_bench = f1(r$C_h_crps),
    diff_CI = paste0(f1(r$C_dCRPS_HealyMinusA), " (", m(sprintf("%.1f", r$C_dCRPS_HealyMinusA_lo)), " to ", m(sprintf("%.1f", r$C_dCRPS_HealyMinusA_hi)), ")"),
    p = p_cell(r$C_dCRPS_HealyMinusA_p), stringsAsFactors = FALSE)
}
for (ph in c("Campylobacter", "Salmonella", "STEC", "Shigella")) {
  r <- vloso[ph, ]
  t4_rows[[length(t4_rows) + 1]] <- data.frame(layer = "Spatial LOSO C", pathogen = ph, N = r$N_C,
    CRPS_4PFLOW = f1(r$A_C_crps), CRPS_bench = f1(r$H_C_crps),
    diff_CI = paste0(f1(r$dCRPS_C_HminusA), " (", f1(r$dCRPS_C_lo), " to ", f1(r$dCRPS_C_hi), ")"),
    p = p_cell(r$p_C), stringsAsFactors = FALSE)
}
for (ph in c("Campylobacter", "Salmonella", "STEC", "Shigella")) {
  r2 <- vloso[ph, ]
  t4_rows[[length(t4_rows) + 1]] <- data.frame(layer = "Spatial LOSO U", pathogen = ph, N = r2$N_U,
    CRPS_4PFLOW = f1(r2$A_U_crps), CRPS_bench = f1(r2$H_U_crps),
    diff_CI = paste0(f1(r2$dCRPS_U_HminusA), " (", f1(r2$dCRPS_U_lo), " to ", f1(r2$dCRPS_U_hi), ")"),
    p = p_cell(r2$p_U), stringsAsFactors = FALSE)
}
for (ph in c("Campylobacter", "Salmonella", "STEC", "Shigella")) {
  r <- vtime[vtime$layer == "policy_2024" & vtime$pathogen == ph, ]
  t4_rows[[length(t4_rows) + 1]] <- data.frame(layer = "2024 holdout C", pathogen = ph, N = r$n_state_cells_C,
    CRPS_4PFLOW = f1(r$C_a_crps), CRPS_bench = f1(r$C_h_crps),
    diff_CI = paste0(f1(r$C_dCRPS_HealyMinusA), " (", m(sprintf("%.1f", r$C_dCRPS_HealyMinusA_lo)), " to ", m(sprintf("%.1f", r$C_dCRPS_HealyMinusA_hi)), ")"),
    p = p_cell(r$C_dCRPS_HealyMinusA_p), stringsAsFactors = FALSE)
}
t4_tab <- do.call(rbind, t4_rows)
stopifnot(t4_tab$diff_CI[1] == "−10.8 (−41.7 to 19.0)")
stopifnot(t4_tab$diff_CI[5] == "59.4 (46.9 to 73.2)")
stopifnot(vloso["Campylobacter", "A_C_crps"] > 178.8 && vloso["Campylobacter", "A_C_crps"] < 179.0)
stopifnot(round(vtime$NatN_obs_last[vtime$layer == "policy_2024" & vtime$pathogen == "Campylobacter"]) == 4312)
stopifnot(round(vtime$NatN_predA_med_last[vtime$layer == "policy_2024" & vtime$pathogen == "Campylobacter"]) == 14824)

nat4 <- read.csv("data/tidy_national_4mod.csv")
c12 <- nat4[nat4$pathogen == "Campylobacter" & nat4$year == 2012, ]
c23 <- nat4[nat4$pathogen == "Campylobacter" & nat4$year == 2023, ]
c24 <- nat4[nat4$pathogen == "Campylobacter" & nat4$year == 2024, ]
stopifnot(c12$n_total == 7691, c23$n_total == 11999, c24$n_total == 4312, c23$n_unconf == 6922)
drop_share_u <- f2(6922 / (11999 - 4312) * 100)
stopifnot(drop_share_u == "90.05")

write.csv(pv_tab, file.path(out_dir, "Table3_prior_variants_verified.csv"), row.names = FALSE)
write.csv(t4_tab, file.path(out_dir, "Table4_blind_validation_verified.csv"), row.names = FALSE)
t2_key <- data.frame(
  quantity = c("CF CAGR 2012-2019", "s_R change 2019 minus 2012", "f_fp 2012", "s_cx_up", "maximum R-hat", "minimum ESS"),
  estimate = c(f2(scal$cf_cagr_12_19_med), f1(b15$sr_diff_med * 100), f1(qtab$ffp_med[qtab$year == 2012] * 100), f3(b15$scx_med), sprintf("%.4f", diag["rhat_max_main"]), as.character(round(diag["ess_min_main"]))),
  interval = c(paste0(f2(scal$cf_cagr_12_19_lo), " to ", f2(scal$cf_cagr_12_19_hi)), paste0(f1(b15$sr_diff_lo * 100), " to ", f1(b15$sr_diff_hi * 100)), paste0(f1(qtab$ffp_lo[qtab$year == 2012] * 100), " to ", f1(qtab$ffp_hi[qtab$year == 2012] * 100)), paste0(f3(b15$scx_lo), " to ", f3(b15$scx_hi)), "NA", "NA"),
  stringsAsFactors = FALSE
)
stopifnot(t2_key$estimate[3] == "12.7")
write.csv(t2_key, file.path(out_dir, "Table2_key_values_verified.csv"), row.names = FALSE)
cat("ALL MAIN TABLE NUMBERS VERIFIED FROM MACHINE-READABLE CSVs\n")
