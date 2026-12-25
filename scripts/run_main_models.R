source("scripts/model_lib.R")
root <- "."
out_dir <- "refit_outputs"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
pathogens <- c("Campylobacter", "Salmonella", "Shigella", "STEC")
bm_main <- matrix(TRUE, 10, 13)
bm_main[, 13] <- FALSE
qlogis_l <- function(p) log(p / (1 - p))
prior_variants <- list(
  baseline_15 = list(),
  high_fp_25 = list(f0_prior_logit = qlogis_l(0.25), sd_f0 = 0.7),
  low_fp_8 = list(f0_prior_logit = qlogis_l(0.08), sd_f0 = 0.5),
  wide_fp = list(sd_f0 = 1.5, sd_f1 = 1.5)
)
pv_rows <- list()
for (ph in pathogens) {
  cat("MAIN MODEL START:", ph, format(Sys.time()), "\n")
  post <- fit_mod1(root, ph, bm_c = bm_main, bm_u = bm_main, comp_years = 1:12, lab_years = 1:11,
                   warmup = 3000, samples = 3500, thin = 3, chains = 4, seed = 20261225, inner_cores = 4)
  p_in <- load_p_data(root, ph)
  saveRDS(post, file.path(out_dir, paste0("mod1_", ph, ".rds")))
  mod2_list <- list()
  for (vn in names(prior_variants)) {
    cfg <- prior_variants[[vn]]
    m2 <- do.call(fit_mod2, c(list(post = post, p_in = p_in, train_last_t = 12, lab_years = 1:11,
                                  n_sub = 3000, n_post_draws = 20000, seed = 20261225), cfg))
    mod2_list[[vn]] <- m2
    if (ph == "Campylobacter") {
      pv_rows[[length(pv_rows) + 1]] <- data.frame(
        scenario = vn, cf12_19_med = m2$cagr_cf_2012_2019[2], cf12_19_lo = m2$cagr_cf_2012_2019[1], cf12_19_hi = m2$cagr_cf_2012_2019[3],
        p_cf_lt0 = m2$p_cf_lt_0, cf12_23_med = m2$cagr_cf_2012_2023[2], cf12_23_lo = m2$cagr_cf_2012_2023[1], cf12_23_hi = m2$cagr_cf_2012_2023[3],
        sr_diff_med = m2$sr_diff_19_12[2], sr_diff_lo = m2$sr_diff_19_12[1], sr_diff_hi = m2$sr_diff_19_12[3], p_sr_inc = m2$p_sr_inc,
        ffp19_med = m2$ffp[["2019"]][2], ffp19_lo = m2$ffp[["2019"]][1], ffp19_hi = m2$ffp[["2019"]][3],
        sr12 = m2$sr[["2012"]][2], sr19 = m2$sr[["2019"]][2], qcx12 = m2$qcx[["2012"]][2], qcx19 = m2$qcx[["2019"]][2],
        f0_lo = m2$f0[1], f0_med = m2$f0[2], f0_hi = m2$f0[3],
        f1_lo = m2$f1[1], f1_med = m2$f1[2], f1_hi = m2$f1[3],
        scx_med = m2$scx_up[2], scx_lo = m2$scx_up[1], scx_hi = m2$scx_up[3],
        stringsAsFactors = FALSE
      )
    }
  }
  saveRDS(mod2_list, file.path(out_dir, paste0("mod2_", ph, ".rds")))
  if (ph == "Campylobacter") {
    b15 <- mod2_list$baseline_15
    write.csv(do.call(rbind, pv_rows), file.path(out_dir, "clean_prior_variants.csv"), row.names = FALSE)
    nat4 <- read.csv("data/tidy_national_4mod.csv")
    cn <- nat4[nat4$pathogen == "Campylobacter" & nat4$year %in% 2012:2023, ]
    cn <- cn[order(cn$year), ]
    pop_100k <- colSums(p_in$pop_st[, 1:12], na.rm = TRUE) / 1e5
    ann_s <- data.frame(
      year = 2012:2023, y1 = cn$n_cx_only, y2 = cn$n_cidt_cx_pos, y3 = cn$n_cidt_cx_neg, y4 = cn$n_cidt_no_culture,
      obsC = cn$n_cx_only + cn$n_cidt_cx_pos, obsU = cn$n_cidt_cx_neg + cn$n_cidt_no_culture,
      fitC = sapply(1:12, function(t) median(post$sum_mC[, t])), fitU = sapply(1:12, function(t) median(post$sum_mU[, t])),
      cf_med = sapply(b15$cf_rates[1:12], `[`, 2), cf_lo = sapply(b15$cf_rates[1:12], `[`, 1), cf_hi = sapply(b15$cf_rates[1:12], `[`, 3),
      sr_med = sapply(b15$sr[1:12], `[`, 2) * 100, sr_lo = sapply(b15$sr[1:12], `[`, 1) * 100, sr_hi = sapply(b15$sr[1:12], `[`, 3) * 100,
      ffp_med = sapply(b15$ffp[1:12], `[`, 2) * 100, ffp_lo = sapply(b15$ffp[1:12], `[`, 1) * 100, ffp_hi = sapply(b15$ffp[1:12], `[`, 3) * 100,
      qcx_med = sapply(b15$qcx[1:12], `[`, 2) * 100, qcx_lo = sapply(b15$qcx[1:12], `[`, 1) * 100, qcx_hi = sapply(b15$qcx[1:12], `[`, 3) * 100,
      stringsAsFactors = FALSE
    )
    write.csv(ann_s, file.path(out_dir, "clean_mod2_annual_series.csv"), row.names = FALSE)
  }
}
cat("ALL MAIN MODELS COMPLETED\n")
