source("scripts/model_lib.R")
suppressPackageStartupMessages(library(parallel))

root <- "."
out_dir <- "refit_outputs"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
p_in <- load_p_data(root, "Campylobacter")
post <- readRDS(file.path(out_dir, "mod1_Campylobacter.rds"))
cat("Loaded formal main mod1 posterior: draws =", post$draws, "maxRhat_all =", post$rhat_max_all, "minESS =", post$ess_min_all, "\n")

ql <- function(p) log(p / (1 - p))

dims <- data.frame(
  name = c("f0_prior_median", "f1_prior_mean", "s_cx_up_logit_shift", "s_cidt_sens", "s_r_max_bound", "lab_bridge_offset_mu", "lab_bridge_sd_resid"),
  lo = c(ql(0.06), -0.5, -0.6, 0.85, 0.80, -0.5, 0.3),
  hi = c(ql(0.28), 1.5, 0.6, 0.995, 0.95, 1.5, 2.0),
  baseline = c(ql(0.15), 0.5, 0.0, NA, 0.92, 0.6, 0.8)
)

make_lhs <- function(n, p, seed = 20261225) {
  set.seed(seed)
  U <- matrix(NA_real_, n, p)
  for (j in 1:p) U[, j] <- (sample.int(n) - runif(n)) / n
  U
}

N_LHS <- 32
U <- make_lhs(N_LHS, 7, seed = 20261225)
Xmat <- sweep(sweep(U, 2, dims$hi - dims$lo, "*"), 2, dims$lo, "+")
colnames(Xmat) <- dims$name

run_one <- function(vec, tag) {
  f0m <- vec[1]; f1m <- vec[2]; scx_sh <- vec[3]; scidt_v <- vec[4]; srmax <- vec[5]; mqo <- vec[6]; sqr <- vec[7]
  r <- fit_mod2(post, p_in, train_last_t = 12, f0_prior_logit = f0m, f1_prior = f1m,
                scx_shift_logit = scx_sh, scidt_override = scidt_v, s_r_max = srmax,
                mu_qoff = mqo, sd_qresid = sqr, n_sub = 2000, n_post_draws = 8000, seed = 20261225 + round(abs(f0m) * 1000),
                use_lab = TRUE, use_sr_prior = FALSE)
  data.frame(
    f0_prior_median = plogis(f0m), f1_prior_mean = f1m, s_cx_up_logit_shift = scx_sh, s_cidt_sens = scidt_v,
    s_r_max_bound = srmax, lab_bridge_offset_mu = mqo, lab_bridge_sd_resid = sqr,
    cf12_19_med = r$cagr_cf_2012_2019[2], cf12_19_lo = r$cagr_cf_2012_2019[1], cf12_19_hi = r$cagr_cf_2012_2019[3],
    cf12_23_med = r$cagr_cf_2012_2023[2], cf12_23_lo = r$cagr_cf_2012_2023[1], cf12_23_hi = r$cagr_cf_2012_2023[3],
    p_cf_lt0 = r$p_cf_lt_0, sr12_med = r$sr[["2012"]][2], sr19_med = r$sr[["2019"]][2],
    sr_diff_med = r$sr_diff_19_12[2], p_sr_inc = r$p_sr_inc,
    ffp19_med = r$ffp[["2019"]][2], qcx19_med = r$qcx[["2019"]][2],
    cons_err = r$max_conservation_error
  )
}

lhs_res <- mclapply(seq_len(N_LHS), function(i) { r <- run_one(Xmat[i, ], i); cat("LHS", i, "/", N_LHS, "CF12-19=", round(r$cf12_19_med, 2), "\n"); r }, mc.cores = 4)
lhs_df <- do.call(rbind, lhs_res)
write.csv(lhs_df, file.path(out_dir, "joint_sensitivity_lhs.csv"), row.names = FALSE)

mod2s <- readRDS(file.path(out_dir, "mod2_Campylobacter.rds"))
base15 <- mod2s$baseline_15

joint_scen <- list(
  joint_conservative_lowFP_highSe = list(f0_prior_logit = ql(0.07), f1_prior = -0.3, scx_shift_logit = 0.5, scidt_override = 0.99, s_r_max = 0.90, sd_qresid = 2.0),
  joint_highFP_lowSe_stress = list(f0_prior_logit = ql(0.26), f1_prior = 1.2, scx_shift_logit = -0.5, scidt_override = 0.87, s_r_max = 0.86, sd_qresid = 0.4),
  joint_prior_free_bridge_only = list(use_lab = FALSE, use_sr_prior = FALSE),
  joint_verywide_prior = list(sd_f0 = 1.8, sd_f1 = 1.8, sd_qresid = 2.0)
)
joint_df_list <- list()
for (nm in names(joint_scen)) {
  r <- do.call(fit_mod2, c(list(post = post, p_in = p_in, train_last_t = 12, n_sub = 2500, n_post_draws = 12000, seed = 20261225), joint_scen[[nm]]))
  joint_df_list[[nm]] <- data.frame(
    scenario = nm, cf12_19_med = r$cagr_cf_2012_2019[2], cf12_19_lo = r$cagr_cf_2012_2019[1], cf12_19_hi = r$cagr_cf_2012_2019[3],
    cf12_23_med = r$cagr_cf_2012_2023[2], cf12_23_lo = r$cagr_cf_2012_2023[1], cf12_23_hi = r$cagr_cf_2012_2023[3],
    p_cf_lt0 = r$p_cf_lt_0, sr_diff_med = r$sr_diff_19_12[2], sr_diff_lo = r$sr_diff_19_12[1], sr_diff_hi = r$sr_diff_19_12[3], p_sr_inc = r$p_sr_inc,
    ffp19_med = r$ffp[["2019"]][2], ffp19_lo = r$ffp[["2019"]][1], ffp19_hi = r$ffp[["2019"]][3]
  )
}
joint_df <- do.call(rbind, joint_df_list)
write.csv(joint_df, file.path(out_dir, "joint_stress_scenarios.csv"), row.names = FALSE)

cat("JOINT SENSITIVITY COMPLETED\n")
