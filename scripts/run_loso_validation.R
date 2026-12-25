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
loso_tasks <- list()
for (ph in pathogens) for (s in 1:10) loso_tasks[[length(loso_tasks) + 1]] <- list(ph = ph, s = s)

run_one_fold <- function(task) {
  tryCatch({
    ph <- task$ph
    s_out <- task$s
    p_in <- p_list[[ph]]
    bm <- matrix(TRUE, 10, 13)
    bm[s_out, ] <- FALSE
    post <- fit_mod1(root, ph, bm_c = bm, bm_u = bm, comp_years = integer(0), lab_years = 1:11,
                     use_nat_total = FALSE, warmup = 1200, samples = 1500, thin = 2, chains = 2,
                     inner_cores = 1, verbose = FALSE, seed = 20261225 + s_out * 1009)
    hCc <- fit_healy_benchmark(root, ph, train_end_year = 2023, test_years = 2012:2023, target = "c", mask_state = s_out, cov_source = "lab", n_draws = N_DRAWS)
    hUu <- fit_healy_benchmark(root, ph, train_end_year = 2023, test_years = 2012:2023, target = "u", mask_state = s_out, cov_source = "lab", n_draws = N_DRAWS)
    paC <- c(); paU <- c(); obC <- c(); obU <- c(); tC <- c(); tU <- c()
    for (tc in 1:12) {
      b_idx <- sample.int(post$draws, N_DRAWS, replace = TRUE)
      mc_draws <- rpois(N_DRAWS, pmax(post$mC[b_idx, s_out, tc], 1e-6))
      mu_draws <- rpois(N_DRAWS, pmax(post$mU[b_idx, s_out, tc], 1e-6))
      if (is.finite(p_in$n_cx[s_out, tc]) && p_in$n_cx[s_out, tc] >= 0) {
        paC <- cbind(paC, mc_draws)
        obC <- c(obC, p_in$n_cx[s_out, tc]); tC <- c(tC, tc)
      }
      if (is.finite(p_in$n_u[s_out, tc]) && p_in$n_u[s_out, tc] >= 0) {
        paU <- cbind(paU, mu_draws)
        obU <- c(obU, p_in$n_u[s_out, tc]); tU <- c(tU, tc)
      }
    }
    paC <- t(paC); paU <- t(paU)
    saC <- summarize_pred(obC, paC); saU <- summarize_pred(obU, paU)
    hc_mat <- sapply(tC, function(tc) hCc$pred_mat[which(hCc$tc_mat[, 1] == s_out & hCc$tc_mat[, 3] == (2011 + tc)), ])
    hu_mat <- sapply(tU, function(tc) hUu$pred_mat[which(hUu$tc_mat[, 1] == s_out & hUu$tc_mat[, 3] == (2011 + tc)), ])
    if (length(tC) == 1) hc_mat <- matrix(hc_mat, nrow = 1)
    if (length(tU) == 1) hu_mat <- matrix(hu_mat, nrow = 1)
    shC <- summarize_pred(obC, hc_mat); shU <- summarize_pred(obU, hu_mat)
    cov_aC_n <- sum(obC >= apply(paC, 1, quantile, 0.025) & obC <= apply(paC, 1, quantile, 0.975))
    cov_hC_n <- sum(obC >= apply(hc_mat, 1, quantile, 0.025) & obC <= apply(hc_mat, 1, quantile, 0.975))
    cov_aU_n <- sum(obU >= apply(paU, 1, quantile, 0.025) & obU <= apply(paU, 1, quantile, 0.975))
    cov_hU_n <- sum(obU >= apply(hu_mat, 1, quantile, 0.025) & obU <= apply(hu_mat, 1, quantile, 0.975))
    list(pathogen = ph, state_idx = s_out,
         obC = obC, obU = obU, nC = length(obC), nU = length(obU),
         crps_a_C = saC$crps_vec, crps_h_C = shC$crps_vec, mae_a_C = abs(rowMeans(paC) - obC), mae_h_C = abs(rowMeans(hc_mat) - obC),
         cov_aC_n = cov_aC_n, cov_hC_n = cov_hC_n, crps_a_U = saU$crps_vec, crps_h_U = shU$crps_vec,
         mae_a_U = abs(rowMeans(paU) - obU), mae_h_U = abs(rowMeans(hu_mat) - obU),
         cov_aU_n = cov_aU_n, cov_hU_n = cov_hU_n,
         max_rhat_C = post$rhat_by_var[["mC"]], max_rhat_U = post$rhat_by_var[["mU"]])
  }, error = function(e) list(error_msg = conditionMessage(e)))
}
st_order <- c("CA", "CO", "CT", "GA", "MD", "MN", "NM", "NY", "OR", "TN")
raw_res <- mclapply(loso_tasks, run_one_fold, mc.cores = 4, mc.preschedule = FALSE)
for (i in seq_along(raw_res)) {
  if (!is.null(raw_res[[i]]$error_msg)) stop("LOSO fold ", i, " failed: ", raw_res[[i]]$error_msg)
}
merged <- raw_res
for (i in seq_along(merged)) merged[[i]]$state_abb <- st_order[merged[[i]]$state_idx]
saveRDS(merged, file.path(out_dir, "validation_loso_final.rds"))
loso_sum <- list()
by_state_rows <- list()
for (ph in pathogens) {
  parts <- Filter(function(x) x$pathogen == ph, merged)
  stopifnot(length(parts) == 10)
  obC <- unlist(lapply(parts, `[[`, "obC")); craC <- unlist(lapply(parts, `[[`, "crps_a_C")); crhC <- unlist(lapply(parts, `[[`, "crps_h_C"))
  maaC <- unlist(lapply(parts, `[[`, "mae_a_C")); mahC <- unlist(lapply(parts, `[[`, "mae_h_C"))
  covC_a <- sum(unlist(lapply(parts, `[[`, "cov_aC_n"))) / sum(unlist(lapply(parts, `[[`, "nC")))
  covC_h <- sum(unlist(lapply(parts, `[[`, "cov_hC_n"))) / sum(unlist(lapply(parts, `[[`, "nC")))
  obU <- unlist(lapply(parts, `[[`, "obU")); craU <- unlist(lapply(parts, `[[`, "crps_a_U")); crhU <- unlist(lapply(parts, `[[`, "crps_h_U"))
  maaU <- unlist(lapply(parts, `[[`, "mae_a_U")); mahU <- unlist(lapply(parts, `[[`, "mae_h_U"))
  covU_a <- sum(unlist(lapply(parts, `[[`, "cov_aU_n"))) / sum(unlist(lapply(parts, `[[`, "nU")))
  covU_h <- sum(unlist(lapply(parts, `[[`, "cov_hU_n"))) / sum(unlist(lapply(parts, `[[`, "nU")))
  bdC <- boot_delta_crps(craC, crhC, N_BOOT, seed = 91)
  bdU <- boot_delta_crps(craU, crhU, N_BOOT, seed = 92)
  max_rh <- max(sapply(parts, function(p) max(p$max_rhat_C, p$max_rhat_U)), na.rm = TRUE)
  loso_sum[[ph]] <- data.frame(
    pathogen = ph, N_C = length(obC), A_C_crps = mean(craC), H_C_crps = mean(crhC), A_C_mae = mean(maaC), H_C_mae = mean(mahC),
    A_C_cov95 = covC_a, H_C_cov95 = covC_h, dCRPS_C_HminusA = bdC[1], dCRPS_C_lo = bdC[2], dCRPS_C_hi = bdC[3], p_C = bdC[4],
    N_U = length(obU), A_U_crps = mean(craU), H_U_crps = mean(crhU), A_U_mae = mean(maaU), H_U_mae = mean(mahU),
    A_U_cov95 = covU_a, H_U_cov95 = covU_h, dCRPS_U_HminusA = bdU[1], dCRPS_U_lo = bdU[2], dCRPS_U_hi = bdU[3], p_U = bdU[4], max_rhat_fold = max_rh
  )
  for (p in parts) {
    by_state_rows[[length(by_state_rows) + 1]] <- data.frame(
      pathogen = ph, state_idx = p$state_idx, state_abb = p$state_abb, nC = p$nC,
      A_C_crps = mean(p$crps_a_C), H_C_crps = mean(p$crps_h_C), A_C_mae = mean(p$mae_a_C), H_C_mae = mean(p$mae_h_C),
      A_C_cov = p$cov_aC_n / p$nC, H_C_cov = p$cov_hC_n / p$nC,
      A_U_crps = mean(p$crps_a_U), H_U_crps = mean(p$crps_h_U), A_U_mae = mean(p$mae_a_U), H_U_mae = mean(p$mae_h_U),
      A_U_cov = p$cov_aU_n / p$nU, H_U_cov = p$cov_hU_n / p$nU, stringsAsFactors = FALSE
    )
  }
}
write.csv(do.call(rbind, loso_sum), file.path(out_dir, "validation_loso_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, by_state_rows), file.path(out_dir, "clean_loso_by_state.csv"), row.names = FALSE)
cat("LOSO VALIDATION COMPLETED\n")
