source("scripts/healy_lib.R")
out_dir <- if (length(commandArgs(trailingOnly = TRUE)) >= 1) commandArgs(trailingOnly = TRUE)[1] else "reproduced_tables"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
nat <- read.csv("data/tidy_national_4mod.csv", stringsAsFactors = FALSE)

b_rows <- list()
for (ph in c("Campylobacter", "Salmonella", "STEC", "Shigella")) {
  for (yy in c(2019, 2023)) {
    r <- nat[nat$pathogen == ph & nat$year == yy, ]
    y2 <- r$n_cidt_cx_pos; y3 <- r$n_cidt_cx_neg; y4 <- r$n_cidt_no_culture
    Tp <- y2 + y3 + y4
    rc <- (y2 + y3) / Tp
    for (smax in c(0.85, 0.92)) {
      f3_ub <- max(0, y3 - y2 * (1 - smax) / smax)
      ftot_ub <- min(f3_ub / rc, y4 / (1 - rc), Tp)
      b_rows[[length(b_rows) + 1]] <- data.frame(
        pathogen = ph, year = yy, s_max = smax, y2 = y2, y3 = y3, y4 = y4, rc = rc,
        f3_frac_of_y3_bound = f3_ub / y3,
        ftot_frac_pathway_reports_bound = ftot_ub / Tp
      )
    }
  }
}
bdf <- do.call(rbind, b_rows)
write.csv(bdf, file.path(out_dir, "clean_model_free_bounds.csv"), row.names = FALSE)

h <- fit_healy_benchmark(".", "Campylobacter", train_end_year = 2019, test_years = 2012:2019, target = "n", cov_source = "case", n_draws = 4000)
bvec <- h$beta_fixed
sev <- h$se_fixed
cnames <- names(bvec)
cnames <- c("Intercept", "X", "X_yr", "Y1", "Y2", "Y3", "Y1_yr", "Y2_yr", "Y3_yr"); stopifnot(length(bvec) == 9)
tdf <- data.frame(term = cnames, estimate = as.numeric(bvec), se = as.numeric(sev),
                  lo95 = as.numeric(bvec - 1.96 * sev), hi95 = as.numeric(bvec + 1.96 * sev), r_disp = h$r_disp, converged = h$converged)
write.csv(tdf, file.path(out_dir, "clean_healy_coeffs.csv"), row.names = FALSE)
print(tdf)

write.csv(data.frame(param = c("lo", "med", "hi"), value = as.numeric(h$cf_cagr_12_19_q)), file.path(out_dir, "clean_healy_selfcf.csv"), row.names = FALSE)
cat("self CF CAGR 12-19:", h$cf_cagr_12_19_q, "\n")
