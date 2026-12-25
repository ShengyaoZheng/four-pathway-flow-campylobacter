source("scripts/model_lib.R")
source("scripts/healy_lib.R")
suppressPackageStartupMessages(library(parallel))

root <- "."
out_dir <- "refit_outputs"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pathogens <- c("Campylobacter", "Salmonella", "Shigella", "STEC")
p_list <- lapply(pathogens, function(ph) load_p_data(root, ph))
names(p_list) <- pathogens

N_DRAWS <- 6000
N_BOOT <- 10000

persist_predict <- function(train_counts_vec, n_ahead, B = N_DRAWS, seed = 1) {
  set.seed(seed)
  mu0 <- mean(tail(train_counts_vec, 3))
  ltrain <- log(pmax(train_counts_vec, 1))
  res_sd <- max(sd(diff(tail(ltrain, min(6, length(ltrain))))), 0.06)
  M <- matrix(0, n_ahead, B)
  for (h in 1:n_ahead) {
    mu_h <- mu0 * exp(rnorm(B, 0, res_sd * sqrt(h)))
    M[h, ] <- rpois(B, mu_h)
  }
  M
}

summ_metrics <- function(obs, P) {
  s <- summarize_pred(obs, P)
  rmse <- sqrt(mean((rowMeans(P) - obs)^2))
  c(crps = s$crps, mae = s$mae, rmse = rmse, cov95 = s$cover95, mean_bias = mean(rowMeans(P) - obs))
}

cat("=== LAYER 1 & 3: FORWARD (train<=2017 -> 2018-2023) and 2024 POLICY BLIND (train<=2023 -> 2024) ===\n")
fwd_tasks <- list()
for (ph in pathogens) {
  fwd_tasks[[length(fwd_tasks) + 1]] <- list(ph = ph, kind = "fwd", last_col = 6, test_cols = 7:12, yrs = 2018:2023)
  fwd_tasks[[length(fwd_tasks) + 1]] <- list(ph = ph, kind = "y2024", last_col = 12, test_cols = 13, yrs = 2024)
}

run_time_fold <- function(task) {
  ph <- task$ph; p_in <- p_list[[ph]]
  lcols <- 1:min(11, task$last_col)
  bm <- matrix(FALSE, 10, 13); bm[, 1:task$last_col] <- TRUE
  post <- fit_mod1(root, ph, bm_c = bm, bm_u = bm, comp_years = 1:task$last_col, lab_years = lcols,
                   use_nat_total = TRUE, warmup = 2500, samples = 3000, thin = 2, chains = 4, verbose = FALSE)
  r_target <- sapply(c("mC", "mU", "sum_mC", "sum_mU"), function(v) post$rhat_by_var[[v]])
  max_rhat_t <- max(r_target, na.rm = TRUE)

  nyrs <- length(task$test_cols)
  cells_C <- list(); cells_U <- list()
  predC_a <- c(); obsC <- c(); predU_a <- list(); obsU <- c()
  Pa_C_st <- list(); Pa_U_st <- list()
  Ph_C_st <- matrix(nrow = 0, ncol = N_DRAWS); Ph_U_st <- matrix(nrow = 0, ncol = N_DRAWS)
  Pp_C_st <- matrix(nrow = 0, ncol = N_DRAWS); Pp_U_st <- matrix(nrow = 0, ncol = N_DRAWS)
  obs_C_st <- numeric(0); obs_U_st <- numeric(0)
  Pa_C_st <- matrix(0, 0, N_DRAWS); Pa_U_st <- matrix(0, 0, N_DRAWS)
  Ph_C_st <- matrix(0, 0, N_DRAWS); Ph_U_st <- matrix(0, 0, N_DRAWS)

  hC <- fit_healy_benchmark(root, ph, train_end_year = task$yrs[1] - 1, test_years = task$yrs, target = "c", cov_source = "case", n_draws = N_DRAWS)
  hU <- fit_healy_benchmark(root, ph, train_end_year = task$yrs[1] - 1, test_years = task$yrs, target = "u", cov_source = "case", n_draws = N_DRAWS)

  idx_r <- 0
  for (k in seq_along(task$test_cols)) {
    tcol <- task$test_cols[k]; yy <- 2011 + tcol
    mC_draw <- rpois(post$draws, post$sum_mC[, tcol])
    mU_draw <- rpois(post$draws, post$sum_mU[, tcol])
    for (s in 1:10) {

      if (ph == "Campylobacter" && yy == 2024 && is.na(p_in$n_u[s, tcol])) {

      }
      c_true <- p_in$n_cx[s, tcol]
      u_true <- p_in$n_u[s, tcol]
      Pa_C <- rpois(N_DRAWS, pmax(post$mC[, s, tcol], 1e-6))
      Ph_C <- hC$pred_mat[which(hC$tc_mat[, 1] == s & hC$tc_mat[, 3] == yy), ]
      Pp_C <- persist_predict(p_in$n_cx[s, 1:task$last_col], 1, N_DRAWS, seed = 100 + s * 7 + tcol)[1, ]
      if (length(Ph_C) != N_DRAWS) Ph_C <- rep(mean(Ph_C), N_DRAWS)
      Pa_C_st <- rbind(Pa_C_st, Pa_C)
      Ph_C_st <- rbind(Ph_C_st, Ph_C)
      Pp_C_st <- rbind(Pp_C_st, Pp_C)
      obs_C_st <- c(obs_C_st, c_true)
    }
  }

  valid_c <- is.finite(obs_C_st)
  m_aC <- summ_metrics(obs_C_st[valid_c], Pa_C_st[valid_c, , drop = FALSE])
  m_hC <- summ_metrics(obs_C_st[valid_c], Ph_C_st[valid_c, , drop = FALSE])
  m_pC <- summ_metrics(obs_C_st[valid_c], Pp_C_st[valid_c, , drop = FALSE])
  bdC_ah <- boot_delta_crps(summarize_pred(obs_C_st[valid_c], Pa_C_st[valid_c, , drop = FALSE])$crps_vec,
                            summarize_pred(obs_C_st[valid_c], Ph_C_st[valid_c, , drop = FALSE])$crps_vec, N_BOOT, seed = 31)
  bdC_ap <- boot_delta_crps(summarize_pred(obs_C_st[valid_c], Pa_C_st[valid_c, , drop = FALSE])$crps_vec,
                            summarize_pred(obs_C_st[valid_c], Pp_C_st[valid_c, , drop = FALSE])$crps_vec, N_BOOT, seed = 32)

  obsC_nat <- colSums(p_in$n_cx[, task$test_cols, drop = FALSE], na.rm = TRUE)
  PaC_nat <- t(sapply(task$test_cols, function(tc) rpois(N_DRAWS, pmax(post$sum_mC[, tc], 1e-6))))
  PhC_nat <- t(sapply(seq_along(task$yrs), function(k) colSums(hC$pred_mat[which(hC$tc_mat[, 3] == task$yrs[k]), , drop = FALSE])))
  PpC_nat <- persist_predict(colSums(p_in$n_cx[, 1:task$last_col, drop = FALSE], na.rm = TRUE), nyrs, N_DRAWS, seed = 77)

  u_sub <- p_in$n_u[, task$test_cols, drop = FALSE]; u_sub[!is.finite(u_sub)] <- 0
  obsN_nat <- colSums(p_in$n_cx[, task$test_cols, drop = FALSE], na.rm = TRUE) + colSums(u_sub)
  PaN_nat <- PaC_nat + t(sapply(task$test_cols, function(tc) rpois(N_DRAWS, pmax(post$sum_mU[, tc], 1e-6))))
  PhN_nat <- PhC_nat + t(sapply(seq_along(task$yrs), function(k) colSums(hU$pred_mat[which(hU$tc_mat[, 3] == task$yrs[k]), , drop = FALSE])))
  PpN_nat <- persist_predict(colSums(p_in$n_all[, 1:task$last_col, drop = FALSE], na.rm = TRUE), nyrs, N_DRAWS, seed = 78)

  mNa <- summ_metrics(obsN_nat, PaN_nat); mNh <- summ_metrics(obsN_nat, PhN_nat); mNp <- summ_metrics(obsN_nat, PpN_nat)
  z_surprise_N_a <- (obsN_nat - rowMeans(PaN_nat)) / apply(PaN_nat, 1, sd)
  z_surprise_N_h <- (obsN_nat - rowMeans(PhN_nat)) / apply(PhN_nat, 1, sd)

  if (task$kind == "fwd") {
    obsU_nat <- colSums(p_in$n_u[, task$test_cols, drop = FALSE], na.rm = TRUE)
    PaU_nat <- t(sapply(task$test_cols, function(tc) rpois(N_DRAWS, pmax(post$sum_mU[, tc], 1e-6))))
    PhU_nat <- t(sapply(seq_along(task$yrs), function(k) colSums(hU$pred_mat[which(hU$tc_mat[, 3] == task$yrs[k]), , drop = FALSE])))
    PpU_nat <- persist_predict(colSums(p_in$n_u[, 1:task$last_col, drop = FALSE], na.rm = TRUE), nyrs, N_DRAWS, seed = 79)
    mUa <- summ_metrics(obsU_nat, PaU_nat); mUh <- summ_metrics(obsU_nat, PhU_nat); mUp <- summ_metrics(obsU_nat, PpU_nat)
  } else {
    mUa <- c(crps = NA, mae = NA, rmse = NA, cov95 = NA, mean_bias = NA)
    mUh <- mUa; mUp <- mUa
  }

  data.frame(
    pathogen = ph, layer = ifelse(task$kind == "fwd", "forward_2018_2023", "policy_2024"), max_rhat_target = max_rhat_t,
    n_state_cells_C = sum(valid_c),
    C_a_crps = m_aC["crps"], C_a_mae = m_aC["mae"], C_a_cov95 = m_aC["cov95"],
    C_h_crps = m_hC["crps"], C_h_mae = m_hC["mae"], C_h_cov95 = m_hC["cov95"],
    C_p_crps = m_pC["crps"], C_p_mae = m_pC["mae"], C_p_cov95 = m_pC["cov95"],
    C_dCRPS_HealyMinusA = bdC_ah[1], C_dCRPS_HealyMinusA_lo = bdC_ah[2], C_dCRPS_HealyMinusA_hi = bdC_ah[3], C_dCRPS_HealyMinusA_p = bdC_ah[4],
    C_dCRPS_PersMinusA = bdC_ap[1], C_dCRPS_PersMinusA_lo = bdC_ap[2], C_dCRPS_PersMinusA_hi = bdC_ap[3], C_dCRPS_PersMinusA_p = bdC_ap[4],
    NatN_obs_last = ifelse(length(obsN_nat) == 1, obsN_nat[1], tail(obsN_nat, 1)),
    NatN_predA_med_last = quantile(if (ncol(PaN_nat) == N_DRAWS) PaN_nat[nrow(PaN_nat), ] else PaN_nat[1, ], 0.5),
    NatN_cov95_last = if (length(obsN_nat) == 1) as.numeric(obsN_nat[1] >= quantile(PaN_nat[1, ], 0.025) & obsN_nat[1] <= quantile(PaN_nat[1, ], 0.975)) else mean(mNa["cov95"]),
    NatN_predA_lo_last = ifelse(length(obsN_nat) == 1, quantile(PaN_nat[1, ], 0.025), NA),
    NatN_predA_hi_last = ifelse(length(obsN_nat) == 1, quantile(PaN_nat[1, ], 0.975), NA),
    NatN_predH_med_last = ifelse(length(obsN_nat) == 1, quantile(PhN_nat[1, ], 0.5), NA),
    NatN_predH_lo_last = ifelse(length(obsN_nat) == 1, quantile(PhN_nat[1, ], 0.025), NA),
    NatN_predH_hi_last = ifelse(length(obsN_nat) == 1, quantile(PhN_nat[1, ], 0.975), NA),
    NatN_z_A_last = ifelse(length(obsN_nat) == 1, z_surprise_N_a[1], mean(z_surprise_N_a)),
    NatN_z_H_last = ifelse(length(obsN_nat) == 1, z_surprise_N_h[1], mean(z_surprise_N_h)),
    NatU_a_crps = mUa["crps"], NatU_h_crps = mUh["crps"], NatU_p_crps = mUp["crps"],
    stringsAsFactors = FALSE
  )
}

res_time <- lapply(fwd_tasks, run_time_fold)
for (i in seq_along(res_time)) if (!is.data.frame(res_time[[i]])) { cat("Task", i, "error:\n"); print(res_time[[i]]) }
res_time_df <- do.call(rbind, lapply(res_time, function(x) if (is.data.frame(x)) x else NULL))
if (is.null(res_time_df) || nrow(res_time_df) == 0) stop("run_time_fold failed on all tasks")
saveRDS(res_time, file.path(out_dir, "validation_time_raw.rds"))
write.csv(res_time_df, file.path(out_dir, "validation_time_summary.csv"), row.names = FALSE)
cat("\n--- TIME VALIDATION SUMMARY ---\n")
print(res_time_df[, c("pathogen", "layer", "max_rhat_target", "C_a_mae", "C_h_mae", "C_p_mae", "C_a_crps", "C_h_crps", "C_dCRPS_HealyMinusA", "NatN_obs_last", "NatN_predA_med_last", "NatN_predA_lo_last", "NatN_predA_hi_last")], row.names = FALSE)

cat("\nTIME VALIDATION COMPLETED at", format(Sys.time()), "\n")
