args <- commandArgs(trailingOnly = TRUE)
in_dir <- if (length(args) >= 1) args[1] else "outputs"
out_dir <- if (length(args) >= 2) args[2] else "reproduced_tables"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
lhs <- read.csv(file.path(in_dir, "joint_sensitivity_lhs.csv"))
xcols <- c("f0_prior_median", "f1_prior_mean", "s_cx_up_logit_shift", "s_cidt_sens", "s_r_max_bound", "lab_bridge_offset_mu", "lab_bridge_sd_resid")
Xs <- scale(lhs[, xcols])
colnames(Xs) <- xcols

exact_importance <- function(y, Xs) {
  p <- ncol(Xs)
  r2_sub <- function(cols) {
    if (length(cols) == 0) return(0)
    M <- lm.fit(cbind(1, Xs[, cols, drop = FALSE]), y)
    max(0, 1 - sum(M$residuals^2) / sum((y - mean(y))^2))
  }
  lfact <- lfactorial(0:p)
  w_k <- exp(lfactorial(seq(0, p - 1)) + lfactorial(seq(p - 1, 0, by = -1)) - lfact[p + 1])
  names(w_k) <- as.character(0:(p - 1))
  key_of <- function(s) if (length(s) == 0) "none" else paste(sort(s), collapse = ",")
  r2_vec <- c()
  for (k in 0:p) {
    subs <- if (k == 0) list(integer(0)) else combn(p, k, simplify = FALSE)
    for (s in subs) r2_vec[key_of(s)] <- r2_sub(s)
  }
  getr2 <- function(s) unname(r2_vec[key_of(s)])
  phi <- numeric(p)
  for (j in 1:p) {
    others <- setdiff(1:p, j)
    for (k in 0:length(others)) {
      subs <- if (k == 0) list(integer(0)) else combn(others, k, simplify = FALSE)
      for (s in subs) phi[j] <- phi[j] + w_k[as.character(k)] * (getr2(c(s, j)) - getr2(s))
    }
  }
  full <- r2_sub(1:p)
  adj <- 1 - (1 - full) * (length(y) - 1) / (length(y) - p - 1)
  Xd <- cbind(1, Xs)
  H <- Xd %*% solve(t(Xd) %*% Xd) %*% t(Xd)
  e <- as.numeric(y) - as.numeric(H %*% y)
  loo_e <- e / (1 - diag(H))
  loo_r2 <- 1 - sum(loo_e^2) / sum((y - mean(y))^2)
  Fval <- (full / p) / ((1 - full) / (length(y) - p - 1))
  pf_val <- pf(Fval, p, length(y) - p - 1, lower.tail = FALSE)
  list(r2 = full, adj_r2 = adj, loo_cv_r2 = loo_r2, F = Fval, p_val = pf_val, shapley = phi, shapley_share = phi / max(sum(phi), 1e-12), drop_R2 = sapply(1:p, function(j) getr2(1:p) - getr2(setdiff(1:p, j))))
}

res_list <- list()
model_stats <- list()
for (nm in c("cf12_19_med", "cf12_23_med", "sr_diff_med", "ffp19_med")) {
  r <- exact_importance(lhs[[nm]], Xs)
  model_stats[[nm]] <- data.frame(output = nm, R2 = r$r2, adj_R2 = r$adj_r2, exact_LOO_CV_R2 = r$loo_cv_r2, F_stat = r$F, p_value = r$p_val)
  for (j in seq_along(xcols)) {
    res_list[[length(res_list) + 1]] <- data.frame(output = nm, input = xcols[j], shapley_R2 = r$shapley[j], shapley_share_pct = 100 * r$shapley_share[j], drop_one_R2_loss = r$drop_R2[j])
  }
}
imp_df <- do.call(rbind, res_list)
stats_df <- do.call(rbind, model_stats)
write.csv(imp_df, file.path(out_dir, "joint_sensitivity_shapley.csv"), row.names = FALSE)
write.csv(stats_df, file.path(out_dir, "joint_sensitivity_model_fit.csv"), row.names = FALSE)

cat("=== LINEAR SURROGATE FIT & LOO-CV ===\n")
print(stats_df, row.names = FALSE)
cat("\n=== SHAPLEY R2 RELATIVE IMPORTANCE (%) ===\n")
print(imp_df, row.names = FALSE)
