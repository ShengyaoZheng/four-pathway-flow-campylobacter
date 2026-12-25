source("scripts/model_lib.R")
out_dir <- "refit_outputs"
post <- readRDS(file.path(out_dir, "mod1_Campylobacter.rds"))
nat <- read.csv("data/tidy_national_4mod.csv", stringsAsFactors = FALSE)
nat <- nat[nat$pathogen == "Campylobacter" & nat$year >= 2012 & nat$year <= 2023, ]
nat <- nat[order(nat$year), ]
stopifnot(nrow(nat) == 12)

cat("m1_nat dim:", dim(post$m1_nat), "median m1_nat col1:", median(post$m1_nat[, 1]), "obs y1 col1:", nat$n_cx_only[1], "\n")

y1 <- nat$n_cx_only; y2 <- nat$n_cidt_cx_pos; y3 <- nat$n_cidt_cx_neg; y4 <- nat$n_cidt_no_culture
obsC <- y1 + y2; obsU <- y3 + y4
pop100k <- nat$pop_total / 1e5

B <- 4000
set.seed(20261225)
bidx <- sample.int(post$draws, B, replace = FALSE)
mC <- post$mC[bidx, , 1:12, drop = FALSE]
mU <- post$mU[bidx, , 1:12, drop = FALSE]

yrepC <- array(0, c(B, 10, 12))
yrepU <- array(0, c(B, 10, 12))
for (b in 1:B) {
  yrepC[b, , ] <- matrix(rpois(120, as.numeric(mC[b, , ])), 10, 12)
  yrepU[b, , ] <- matrix(rpois(120, as.numeric(mU[b, , ])), 10, 12)
}

qloC <- apply(yrepC, c(2, 3), quantile, 0.025); qhiC <- apply(yrepC, c(2, 3), quantile, 0.975)
qloU <- apply(yrepU, c(2, 3), quantile, 0.025); qhiU <- apply(yrepU, c(2, 3), quantile, 0.975)

st <- read.csv("data/tidy_state_year.csv", stringsAsFactors = FALSE)
if (!"n_cx" %in% names(st)) {
  cat("st cols:", paste(names(st), collapse=","), "states:", paste(sort(unique(st[[2]])), collapse=","), "\n")
}
obs_st_C <- matrix(0, 10, 12); obs_st_U <- matrix(0, 10, 12)

st_order <- c("California","Colorado","Connecticut","Georgia","Maryland","Minnesota","New Mexico","New York","Oregon","Tennessee")
if (!is.null(dimnames(post$mC)[[2]])) st_order <- dimnames(post$mC)[[2]]
st_abb <- state.abb[match(st_order, state.name)]; stopifnot(!any(is.na(st_abb)), nrow(st) > 0)
cat("st_abb:", paste(st_abb, collapse=","), "\n")
for (si in 1:10) for (t in 1:12) {
  ix <- which(st$pathogen == "Campylobacter" & st$state == st_abb[si] & st$year == (2011 + t))
  if (length(ix) == 1) { obs_st_C[si, t] <- st$n_cx[ix]; obs_st_U[si, t] <- st$n_unconf[ix] } else stop("no match si=", si, " t=", t, " state=", st_order[si])
}
stopifnot(max(abs(colSums(obs_st_C) - obsC)) < 1e-6, max(abs(colSums(obs_st_U) - obsU)) < 1e-6)
state_cov_C <- mean(obs_st_C >= qloC & obs_st_C <= qhiC)
state_cov_U <- mean(obs_st_U >= qloU & obs_st_U <= qhiU)

mCmed_lo <- apply(mC, c(2, 3), quantile, 0.025); mCmed_hi <- apply(mC, c(2, 3), quantile, 0.975)
mUmed_lo <- apply(mU, c(2, 3), quantile, 0.025); mUmed_hi <- apply(mU, c(2, 3), quantile, 0.975)
mean_cri_cov_C <- mean(obs_st_C >= mCmed_lo & obs_st_C <= mCmed_hi)
mean_cri_cov_U <- mean(obs_st_U >= mUmed_lo & obs_st_U <= mUmed_hi)

nat_yrepC <- apply(yrepC, c(1, 3), sum); nat_yrepU <- apply(yrepU, c(1, 3), sum)
nat_qloC <- apply(nat_yrepC, 2, quantile, 0.025); nat_qhiC <- apply(nat_yrepC, 2, quantile, 0.975)
nat_qloU <- apply(nat_yrepU, 2, quantile, 0.025); nat_qhiU <- apply(nat_yrepU, 2, quantile, 0.975)
nat_cov_C <- mean(obsC >= nat_qloC & obsC <= nat_qhiC)
nat_cov_U <- mean(obsU >= nat_qloU & obsU <= nat_qhiU)

t_obs_nat <- rowSums((sweep(nat_yrepC*0 + matrix(rep(obsC, B), B, 12) - apply(mC, c(1, 3), sum), 1, 0))^0)
mu_nat_C <- apply(mC, c(1, 3), sum); mu_nat_U <- apply(mU, c(1, 3), sum)
obs_mat_C <- matrix(rep(obsC, each = B), B, 12); obs_mat_U <- matrix(rep(obsU, each = B), B, 12)
t_obs_nat_v <- rowSums((obs_mat_C - mu_nat_C)^2 / pmax(mu_nat_C, 1e-6)) + rowSums((obs_mat_U - mu_nat_U)^2 / pmax(mu_nat_U, 1e-6))
t_rep_nat_v <- rowSums((nat_yrepC - mu_nat_C)^2 / pmax(mu_nat_C, 1e-6)) + rowSums((nat_yrepU - mu_nat_U)^2 / pmax(mu_nat_U, 1e-6))
ppp_nat_chisq <- mean(t_rep_nat_v >= t_obs_nat_v)

mu_st_C <- mC; mu_st_U <- mU
obs_st_C_arr <- array(rep(as.numeric(obs_st_C), B), c(B, 10, 12))

idx_mat <- matrix(1:120, 10, 12)
obs_st_C_arr <- array(NA_real_, c(B, 10, 12)); obs_st_U_arr <- array(NA_real_, c(B, 10, 12))
for (b in 1:B) { obs_st_C_arr[b, , ] <- obs_st_C; obs_st_U_arr[b, , ] <- obs_st_U }
t_obs_st_v <- apply(((obs_st_C_arr - mu_st_C)^2 / pmax(mu_st_C, 1e-6)) + ((obs_st_U_arr - mu_st_U)^2 / pmax(mu_st_U, 1e-6)), 1, sum)
t_rep_st_v <- apply(((yrepC - mu_st_C)^2 / pmax(mu_st_C, 1e-6)) + ((yrepU - mu_st_U)^2 / pmax(mu_st_U, 1e-6)), 1, sum)
ppp_st_chisq <- mean(t_rep_st_v >= t_obs_st_v)

pi1_b <- post$pi1[bidx, 1:12, drop = FALSE]; pi3_b <- post$pi3[bidx, 1:12, drop = FALSE]
m1n <- mu_nat_C * pi1_b; m2n <- mu_nat_C * (1 - pi1_b); m3n <- mu_nat_U * pi3_b; m4n <- mu_nat_U * (1 - pi3_b)
bucket_nat_cov <- numeric(4); bucket_nat_ppp <- numeric(4)
obs4 <- list(y1, y2, y3, y4); md4 <- list(m1n, m2n, m3n, m4n)
for (k in 1:4) {
  yr <- sapply(1:B, function(b) rpois(12, md4[[k]][b, ]))
  yr <- t(yr)
  lo <- apply(yr, 2, quantile, 0.025); hi <- apply(yr, 2, quantile, 0.975)
  bucket_nat_cov[k] <- mean(obs4[[k]] >= lo & obs4[[k]] <= hi)

  t_o <- rowSums((matrix(rep(obs4[[k]], each = B), B, 12) - md4[[k]])^2 / pmax(md4[[k]], 1e-6))
  t_r <- rowSums((yr - md4[[k]])^2 / pmax(md4[[k]], 1e-6))
  bucket_nat_ppp[k] <- mean(t_r >= t_o)
}

fitC_med <- apply(mu_nat_C, 2, median); fitU_med <- apply(mu_nat_U, 2, median)
max_rel_nat_C <- max(abs(fitC_med - obsC) / obsC)
max_rel_nat_U <- max(abs(fitU_med - obsU) / obsU)

med_rel_st_C <- median(abs(apply(mC, c(2,3), median) - obs_st_C) / pmax(obs_st_C, 1))
med_rel_st_U <- median(abs(apply(mU, c(2,3), median) - obs_st_U) / pmax(obs_st_U, 1))

lf <- readRDS(file.path(out_dir, "validation_loso_final.rds"))
rh_all <- unlist(lapply(lf, function(x) if (!is.null(x$max_rhat_C)) c(x$max_rhat_C, x$max_rhat_U) else NA_real_))
rh_fold_max <- unlist(lapply(lf, function(x) if (!is.null(x$max_rhat_C)) max(x$max_rhat_C, x$max_rhat_U, na.rm=TRUE) else NA_real_))

b15 <- readRDS(file.path(out_dir, "mod2_Campylobacter.rds"))$baseline_15
rows <- list(
  data.frame(metric="rhat_max_main", value=post$rhat_max_all, n_units=post$draws, definition="Maximum R-hat across monitored stage 1 parameters (14,000 posterior draws)"),
  data.frame(metric="ess_min_main", value=post$ess_min_all, n_units=post$draws, definition="Minimum effective sample size across monitored stage 1 parameters"),
  data.frame(metric="max_rel_err_nat_C", value=max_rel_nat_C, n_units=12, definition="Maximum relative difference between fitted and observed national C totals over 2012-2023"),
  data.frame(metric="max_rel_err_nat_U", value=max_rel_nat_U, n_units=12, definition="Maximum relative difference between fitted and observed national U totals over 2012-2023"),
  data.frame(metric="med_rel_err_st_C", value=med_rel_st_C, n_units=120, definition="Median absolute relative error of posterior median fitted C vs observed over 120 state-years"),
  data.frame(metric="med_rel_err_st_U", value=med_rel_st_U, n_units=120, definition="Median absolute relative error of posterior median fitted U vs observed over 120 state-years"),
  data.frame(metric="state_pred_cov95_C", value=state_cov_C, n_units=120, definition="Empirical 95% posterior predictive interval coverage of state C counts (simulated Poisson draws)"),
  data.frame(metric="state_pred_cov95_U", value=state_cov_U, n_units=120, definition="Empirical 95% posterior predictive interval coverage of state U counts"),
  data.frame(metric="state_mean_cri_cov95_C", value=mean_cri_cov_C, n_units=120, definition="Coverage of latent mean 95% posterior credible intervals (not predictive intervals) for state C"),
  data.frame(metric="state_mean_cri_cov95_U", value=mean_cri_cov_U, n_units=120, definition="Coverage of latent mean 95% posterior credible intervals for state U"),
  data.frame(metric="nat_pred_cov95_C", value=nat_cov_C, n_units=12, definition="Empirical 95% posterior predictive interval coverage of national C totals"),
  data.frame(metric="nat_pred_cov95_U", value=nat_cov_U, n_units=12, definition="Empirical 95% posterior predictive interval coverage of national U totals"),
  data.frame(metric="nat_cov95_y1", value=bucket_nat_cov[1], n_units=12, definition="Empirical 95% posterior predictive coverage of national y1 totals"),
  data.frame(metric="nat_cov95_y2", value=bucket_nat_cov[2], n_units=12, definition="Empirical 95% posterior predictive coverage of national y2 totals"),
  data.frame(metric="nat_cov95_y3", value=bucket_nat_cov[3], n_units=12, definition="Empirical 95% posterior predictive coverage of national y3 totals"),
  data.frame(metric="nat_cov95_y4", value=bucket_nat_cov[4], n_units=12, definition="Empirical 95% posterior predictive coverage of national y4 totals"),
  data.frame(metric="nat_ppp_chisq_CU", value=ppp_nat_chisq, n_units=12, definition="Bayesian posterior predictive p-value for chi-square discrepancy of national C and U totals (draw-specific means)"),
  data.frame(metric="state_ppp_chisq_CU", value=ppp_st_chisq, n_units=120, definition="Bayesian posterior predictive p-value for chi-square discrepancy of state-year C and U counts (draw-specific means)"),
  data.frame(metric="nat_ppp_y1", value=bucket_nat_ppp[1], n_units=12, definition="Posterior predictive p-value of national y1 totals"),
  data.frame(metric="nat_ppp_y2", value=bucket_nat_ppp[2], n_units=12, definition="Posterior predictive p-value of national y2 totals"),
  data.frame(metric="nat_ppp_y3", value=bucket_nat_ppp[3], n_units=12, definition="Posterior predictive p-value of national y3 totals"),
  data.frame(metric="nat_ppp_y4", value=bucket_nat_ppp[4], n_units=12, definition="Posterior predictive p-value of national y4 totals"),
  data.frame(metric="conservation_err_max", value=b15$max_conservation_error, n_units=b15$grid_pts_used, definition="Maximum absolute four-bucket mass-balance error across posterior draws"),
  data.frame(metric="grid_cells_used", value=b15$grid_pts_used, n_units=1600, definition="Number of 40x40 (f0,f1) grid cells with nonzero posterior weight"),
  data.frame(metric="loso_fold_max_rhat_median", value=median(rh_fold_max, na.rm=TRUE), n_units=40, definition="Median across 40 LOSO folds of fold-maximum R-hat (short 2-chain runs)"),
  data.frame(metric="loso_fold_max_rhat_min", value=min(rh_fold_max, na.rm=TRUE), n_units=40, definition="Minimum fold-maximum R-hat across 40 LOSO folds"),
  data.frame(metric="loso_fold_max_rhat_max", value=max(rh_fold_max, na.rm=TRUE), n_units=40, definition="Maximum fold-maximum R-hat across 40 LOSO folds")
)
diag_df <- do.call(rbind, rows)
write.csv(diag_df, file.path(out_dir, "clean_model_diagnostics.csv"), row.names = FALSE)
print(diag_df, row.names = FALSE)
