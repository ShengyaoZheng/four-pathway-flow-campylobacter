source("scripts/model_lib.R")
dir.create("reproduced_tables", showWarnings = FALSE, recursive = TRUE)
bm_main <- matrix(TRUE, 10, 13)
bm_main[, 13] <- FALSE
t0 <- proc.time()[3]
post <- fit_mod1(".", "Campylobacter", bm_c = bm_main, bm_u = bm_main, comp_years = 1:12, lab_years = 1:11,
                 warmup = 600, samples = 1000, thin = 2, chains = 2, seed = 20261225, inner_cores = 1, verbose = FALSE)
t1 <- proc.time()[3]
p_in <- load_p_data(".", "Campylobacter")
m2 <- fit_mod2(post, p_in, train_last_t = 12, lab_years = 1:11, n_sub = 1500, n_post_draws = 8000, seed = 20261225)
t2 <- proc.time()[3]
cf_med <- m2$cagr_cf_2012_2019[2]
cat("Live fresh JAGS stage 1 draws:", post$draws, "in", round(t1 - t0, 1), "s; stage 2 full grid in", round(t2 - t1, 1), "s\n")
cat("Live refit CF 2012-2019 CAGR median:", cf_med, "(formal 14,000-draw median -1.348)\n")
cat("Live refit s_R 2012 -> 2019:", m2$sr[["2012"]][2], "->", m2$sr[["2019"]][2], "\n")
stopifnot(post$draws == 2000, is.finite(cf_med), abs(cf_med - (-1.347759)) < 0.45)
stopifnot(m2$p_sr_inc > 0.9, m2$max_conservation_error < 1e-6)
out <- data.frame(check = c("stage1_posterior_draws", "cf_cagr_12_19_lo", "cf_cagr_12_19_med", "cf_cagr_12_19_hi",
                           "sr_2012_med", "sr_2019_med", "p_sr_inc", "max_conservation_error"),
                  value = c(post$draws, m2$cagr_cf_2012_2019, m2$sr[["2012"]][2], m2$sr[["2019"]][2], m2$p_sr_inc, m2$max_conservation_error))
write.csv(out, "reproduced_tables/live_refit_check.csv", row.names = FALSE)
cat("LIVE MODEL REFIT CHECK PASSED\n")
