args <- commandArgs(trailingOnly = TRUE)
data_out_dir <- if (length(args) >= 1) args[1] else "outputs"
fig_dir <- if (length(args) >= 2) args[2] else "reproduced_figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
prev_dir <- file.path(fig_dir, "preview")
dir.create(prev_dir, showWarnings = FALSE, recursive = TRUE)
fam <- "Liberation Sans"
C_GRN <- "#1F5A4C"
C_AMB <- "#D97706"
C_GRY <- "#5B6168"
C_LGY <- "#E5E7EB"
C_TXT <- "#141414"
col_a <- function(hex, a) { m <- col2rgb(hex) / 255; rgb(m[1], m[2], m[3], alpha = a) }

render_fig <- function(stem, w, h, code_expr) {
  expr <- substitute(code_expr)
  envir <- parent.frame()
  cairo_pdf(file.path(fig_dir, paste0(stem, ".pdf")), width = w, height = h, pointsize = 10, family = fam, bg = "white")
  par(family = fam)
  eval(expr, envir = envir)
  dev.off()

  tiff(file.path(fig_dir, paste0(stem, ".tif")), width = w, height = h, units = "in", res = 600, compression = "lzw", type = "cairo", pointsize = 10, family = fam, bg = "white")
  par(family = fam)
  eval(expr, envir = envir)
  dev.off()

  png(file.path(prev_dir, paste0(stem, ".png")), width = w, height = h, units = "in", res = 180, type = "cairo", pointsize = 10, family = fam, bg = "white")
  par(family = fam)
  eval(expr, envir = envir)
  dev.off()
  cat("Rendered", stem, "\n")
}

clean_axes <- function(xlim, ylim, xat, yat, xlab, ylab, x_is_year = TRUE) {
  par(bty = "l", mar = c(4.2, 4.4, 1.2, 1.2), mgp = c(2.5, 0.6, 0), tcl = -0.28, las = 1, family = fam, xaxs = "i", yaxs = "i")
  plot(NA, xlim = xlim, ylim = ylim, axes = FALSE, xlab = "", ylab = "")
  axis(1, at = xat, labels = if (x_is_year) as.character(xat) else format(xat, big.mark = ",", scientific = FALSE, trim = TRUE), cex.axis = 0.95, font = 1, col = C_TXT, lwd = 0.8)
  axis(2, at = yat, labels = format(yat, big.mark = ",", scientific = FALSE, trim = TRUE), cex.axis = 0.95, font = 1, col = C_TXT, lwd = 0.8)
  mtext(xlab, side = 1, line = 2.4, las = 0, cex = 0.98, font = 1, col = C_TXT)
  mtext(ylab, side = 2, line = 2.6, las = 0, cex = 0.98, font = 1, col = C_TXT)
}

band <- function(x, lo, hi, col_hex, alpha = 0.16) {
  polygon(c(x, rev(x)), c(lo, rev(hi)), col = col_a(col_hex, alpha), border = NA)
}

t4 <- read.csv("data/tidy_national_4mod.csv", stringsAsFactors = FALSE)
nat_sum <- read.csv("data/formal/national_summary_all_pathogens.csv", stringsAsFactors = FALSE)
qtab <- read.csv(file.path(data_out_dir, "stage2_baseline_quantiles.csv"))
scal <- read.csv(file.path(data_out_dir, "stage2_baseline_scalars.csv"))

cy <- 1996:2024
csub <- t4[t4$pathogen == "Campylobacter", ]; csub <- csub[match(cy, csub$year), ]
ns_c <- nat_sum[nat_sum$pathogen_raw == "Campylobacter", ]; ns_c <- ns_c[match(cy, ns_c$year), ]
pop_nat <- ns_c$pop
obs_all <- csub$n_total / pop_nat * 1e5
obs_cx <- (csub$n_cx_only + csub$n_cidt_cx_pos) / pop_nat * 1e5
stopifnot(abs(obs_all[cy == 2012] - 16.06) < 0.01, abs(obs_all[cy == 2019] - 19.51) < 0.01, abs(obs_all[cy == 2023] - 23.33) < 0.01, abs(obs_all[cy == 2024] - 8.32) < 0.01)

cf_lo <- qtab$cf_lo; cf_md <- qtab$cf_med; cf_hi <- qtab$cf_hi
years_b <- 2012:2024
sel_cf <- years_b <= 2023
cagr_obs_all <- scal$cagr_obs_all_2012_2019
cagr_obs_cx <- ((obs_cx[cy == 2019] / obs_cx[cy == 2012])^(1 / 7) - 1) * 100
cagr_cf <- c(scal$cf_cagr_12_19_lo, scal$cf_cagr_12_19_med, scal$cf_cagr_12_19_hi)

render_fig("Figure 1", 6.5, 4.8, {
  clean_axes(c(1995.5, 2034.5), c(0, 28.5), c(1996, 2000, 2005, 2010, 2015, 2020, 2024), seq(0, 25, 5),
             "Year", "Cases per 100,000 population")
  rect(2023.85, 0, 2024.15, 28.5, col = "#F1F2F4", border = NA)
  i_pre <- cy >= 1996 & cy <= 2011
  lines(cy[i_pre], obs_all[i_pre], col = "#8B9096", lwd = 1.5)
  points(cy[i_pre], obs_all[i_pre], col = "#8B9096", pch = 16, cex = 0.5)
  yf <- years_b[sel_cf]
  band(yf, cf_lo[sel_cf], cf_hi[sel_cf], C_GRN, 0.16)
  lines(yf, cf_md[sel_cf], col = C_GRN, lwd = 2.5)
  hx <- 2012:2019
  hy <- cf_md[1] * ((1 - 2.8 / 100)^(hx - 2012))
  lines(hx, hy, col = C_AMB, lwd = 1.6, lty = 3)
  i_post <- cy >= 2012
  lines(cy[i_post], obs_all[i_post], col = C_GRY, lwd = 1.8)
  points(cy[i_post], obs_all[i_post], col = C_GRY, pch = 16, cex = 0.55)
  lines(cy[i_post], obs_cx[i_post], col = C_GRY, lwd = 1.4, lty = 2)

  lx <- 2024.65

  text(lx, 23.0, "All-method observed", adj = c(0, 0.5), cex = 0.88, col = C_GRY, font = 1)
  segments(2023, obs_all[cy == 2023] - 0.2, lx - 0.2, 22.6, col = C_GRY, lty = 3, lwd = 0.8)

  text(lx, cf_md[12], "Flow counterfactual", adj = c(0, 0.5), cex = 0.88, col = C_GRN, font = 1)
  segments(2023, cf_md[12], lx - 0.2, cf_md[12], col = C_GRN, lty = 3, lwd = 0.9)

  text(lx, 9.0, "Culture-confirmed", adj = c(0, 0.5), cex = 0.88, col = C_GRY, font = 1)
  segments(2023, obs_cx[cy == 2023], lx - 0.2, 9.3, col = C_GRY, lty = 2, lwd = 0.8)

  text(2023.75, 26.8, "2024 collection\nrule change", adj = c(1, 0.5), cex = 0.80, col = C_TXT, font = 1)
  text(1996.3, 26.2, "Pure culture era (1996–2011)", adj = c(0, 0.5), cex = 0.84, col = C_GRY, font = 1)

  ky1 <- 7.8; ky2 <- 4.9; ky3 <- 2.0
  segments(1996.3, ky1, 1998.3, ky1, col = C_GRY, lwd = 1.8)
  text(1998.7, ky1, sprintf("All-method (+%.2f%%/yr)", cagr_obs_all), adj = c(0, 0.5), cex = 0.80, col = C_GRY, font = 1)
  segments(2009.5, ky1, 2011.5, ky1, col = C_GRY, lwd = 1.4, lty = 2)
  text(2011.9, ky1, sprintf("Culture-confirmed (%.2f%%/yr)", cagr_obs_cx), adj = c(0, 0.5), cex = 0.80, col = C_GRY, font = 1)

  rect(1996.3, ky2 - 0.45, 1998.3, ky2 + 0.45, col = col_a(C_GRN, 0.22), border = NA)
  segments(1996.3, ky2, 1998.3, ky2, col = C_GRN, lwd = 2.3)
  text(1998.7, ky2, sprintf("Flow counterfactual (%.2f%%/yr)", cagr_cf[2]), adj = c(0, 0.5), cex = 0.80, col = C_GRN, font = 1)

  segments(1996.3, ky3, 1998.3, ky3, col = C_AMB, lwd = 1.7, lty = 3)
  text(1998.7, ky3, "Healy published slope (−2.8%/yr)", adj = c(0, 0.5), cex = 0.80, col = C_AMB, font = 1)
})

sr_lo <- qtab$sr_lo * 100; sr_md <- qtab$sr_med * 100; sr_hi <- qtab$sr_hi * 100
ffp_lo <- qtab$ffp_lo * 100; ffp_md <- qtab$ffp_med * 100; ffp_hi <- qtab$ffp_hi * 100
sr_d <- scal$sr_diff_med * 100; sr_d_lo <- scal$sr_diff_lo * 100; sr_d_hi <- scal$sr_diff_hi * 100

wilson_ci <- function(x, n, z = 1.95996398454) {
  p <- x / n; den <- 1 + z^2 / n
  cen <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(cen - half, cen + half)
}
s_est <- 0.38 * 22 / 36 * 100
s_ci <- 0.38 * wilson_ci(22, 36) * 100

ymax2 <- max(max(sr_hi[1:12]), 86) + 9
render_fig("Figure 2", 6.5, 4.8, {
  clean_axes(c(2011.5, 2034.5), c(0, ymax2), c(2012, 2015, 2019, 2023), seq(0, 80, 20),
             "Year", "Percentage (%)")
  yb <- 2012:2023
  band(yb, sr_lo[1:12], sr_hi[1:12], C_GRN, 0.16)
  lines(yb, sr_md[1:12], col = C_GRN, lwd = 2.5)
  band(yb, ffp_lo[1:12], ffp_hi[1:12], C_AMB, 0.18)
  lines(yb, ffp_md[1:12], col = C_AMB, lwd = 2.3)

  xs <- 2021
  segments(xs, s_ci[1], xs, s_ci[2], col = C_TXT, lwd = 1.4)
  segments(xs - 0.25, s_ci[1], xs + 0.25, s_ci[1], col = C_TXT, lwd = 1.2)
  segments(xs - 0.25, s_ci[2], xs + 0.25, s_ci[2], col = C_TXT, lwd = 1.2)
  points(xs, s_est, pch = 21, bg = "white", col = C_TXT, cex = 1.35, lwd = 1.5)
  lx <- 2023.55
  segments(lx - 0.15, 9.0, xs + 0.2, s_ci[1] - 0.7, col = C_TXT, lwd = 0.75, lty = 3)
  text(lx, 5.0, sprintf("Sanchez 2025 anchor\n(%.1f%%, 95%% CI %.1f–%.1f%%)", s_est, s_ci[1], s_ci[2]), adj = c(0, 0), cex = 0.80, col = C_TXT, font = 1)

  text(lx, sr_md[12], sprintf("Implied reflex culture recovery\n(%.1f%% in 2012 to %.1f%% in 2019)", sr_md[1], sr_md[8]), adj = c(0, 0.5), cex = 0.86, col = C_GRN, font = 1)
  text(lx, ffp_md[12], "False-positive share of\nCIDT-positive reports", adj = c(0, 0.5), cex = 0.86, col = C_AMB, font = 1)

  top_y <- ymax2 - 4.0
  text(2012.2, top_y, sprintf("Change in culture recovery, 2019 minus 2012: +%.1f percentage points (95%% CrI +%.1f to +%.1f)", sr_d, sr_d_lo, sr_d_hi),
       adj = c(0, 0.5), cex = 0.84, col = C_GRN, font = 1)
})

vtime <- read.csv(file.path(data_out_dir, "validation_time_summary.csv"), stringsAsFactors = FALSE, check.names = FALSE)
p24 <- vtime[vtime$layer == "policy_2024", ]
p_ord <- c("Campylobacter", "Salmonella", "STEC", "Shigella")
p24 <- p24[match(p_ord, p24$pathogen), ]
stopifnot(all(is.finite(p24$NatN_predA_lo_last)), all(is.finite(p24$NatN_predA_hi_last)), all(is.finite(p24$NatN_predH_med_last)))

render_fig("Figure 4", 6.5, 4.8, {
  par(bty = "l", mar = c(4.2, 7.4, 1.2, 1.2), mgp = c(2.5, 0.6, 0), tcl = -0.28, las = 1, family = fam, xaxs = "i", yaxs = "i")
  plot(NA, xlim = c(2200, 125000), ylim = c(0.2, 4.9), axes = FALSE, xlab = "", ylab = "", log = "x")
  xt <- c(2500, 5000, 10000, 20000, 40000)
  axis(1, at = xt, labels = format(xt, big.mark = ",", scientific = FALSE), cex.axis = 0.95, font = 1, col = C_TXT)
  axis(2, at = 4:1, labels = c(expression(italic("Campylobacter")), expression(italic("Salmonella")), "STEC", expression(italic("Shigella"))), cex.axis = 0.95, font = 1, col = C_TXT, tick = FALSE, line = 0)
  mtext("2024 reported infections (log scale)", side = 1, line = 2.4, las = 0, cex = 0.98, font = 1, col = C_TXT)

  yk <- 4.65
  segments(2700, yk, 3600, yk, col = C_GRN, lwd = 4)
  points(3150, yk, pch = 18, col = C_GRN, cex = 1.3)
  text(3900, yk, "Model 95% PI and median", adj = c(0, 0.5), cex = 0.86, col = C_TXT, font = 1)
  points(13500, yk, pch = 16, col = C_GRY, cex = 1.1)
  text(15000, yk, "Observed 2024", adj = c(0, 0.5), cex = 0.86, col = C_TXT, font = 1)

  for (i in 1:4) {
    y <- 5 - i
    lo <- p24$NatN_predA_lo_last[i]; md <- p24$NatN_predA_med_last[i]; hi <- p24$NatN_predA_hi_last[i]; ob <- p24$NatN_obs_last[i]
    inside <- ob >= lo && ob <= hi
    segments(lo, y, hi, y, col = C_GRN, lwd = 4, lend = 1)
    segments(hi, y - 0.14, hi, y + 0.14, col = C_GRN, lwd = 1.2)
    segments(lo, y - 0.14, lo, y + 0.14, col = C_GRN, lwd = 1.2)
    points(md, y, pch = 18, col = C_GRN, cex = 1.6)

    hm <- p24$NatN_predH_med_last[i]
    segments(hm, y - 0.22, hm, y + 0.22, col = C_GRY, lwd = 1.6, lty = 1)

    points(ob, y, pch = 16, col = if (inside) C_GRY else C_AMB, cex = if (inside) 1.4 else 1.75)

    xr <- max(hi, ob, hm) * 1.22
    lab <- if (inside) sprintf("Observed %s (inside 95%% PI)", format(ob, big.mark = ",")) else sprintf("Observed %s (rule-truncated)", format(ob, big.mark = ","))
    text(xr, y, lab, adj = c(0, 0.5), cex = 0.84, col = if (inside) C_GRY else C_AMB, font = 1)
  }
})

shp <- read.csv(file.path(data_out_dir, "joint_sensitivity_shapley.csv"), stringsAsFactors = FALSE)
in_names <- c("s_cx_up_logit_shift", "f0_prior_median", "f1_prior_mean", "s_cidt_sens", "lab_bridge_offset_mu", "s_r_max_bound", "lab_bridge_sd_resid")
in_labs <- c("Upfront culture sensitivity", "False-positive prior median", "False-positive trend prior", "CIDT sensitivity", "Lab bridge mean offset", "Recovery upper bound", "Lab bridge SD")
Wm <- t(sapply(c("cf12_19_med", "sr_diff_med", "ffp19_med"), function(o) shp$shapley_share_pct[match(in_names, shp$input[shp$output == o])]))

render_fig("Figure S2", 6.5, 4.5, {
  par(bty = "l", mar = c(4.0, 11.5, 1.4, 0.8), mgp = c(2.4, 0.6, 0), tcl = -0.28, las = 1, family = fam, xaxs = "i", yaxs = "i")
  centers <- rev(seq(1, 7)) * 1.0
  plot(NA, xlim = c(0, 112), ylim = c(0.2, 8.4), axes = FALSE, xlab = "", ylab = "")
  axis(1, at = seq(0, 80, 20), labels = seq(0, 80, 20), cex.axis = 0.95, col = C_TXT, font = 1)
  axis(2, at = 7:1, labels = in_labs, cex.axis = 0.92, col = C_TXT, tick = FALSE, line = 0)
  mtext("Share of explained R² in joint model (%)", side = 1, line = 2.4, las = 0, cex = 0.95, col = C_TXT)

  cols3 <- c(C_GRN, C_AMB, C_GRY)
  pchs <- c(16, 17, 15)
  for (i in 1:7) {
    yb <- 8 - i
    for (k in 1:3) {
      y <- yb + (2 - k) * 0.21
      val <- Wm[k, i]
      segments(0, y, val, y, col = col_a(cols3[k], 0.40), lwd = 1.1)
      points(val, y, pch = pchs[k], col = cols3[k], cex = 0.95)
      if (k == 1) text(val + 1.8, y, sprintf("%.1f%%", val), adj = c(0, 0.5), cex = 0.86, col = C_GRN, font = 1)
    }
  }
  yk <- 8.05
  segments(c(1, 36, 73), rep(yk, 3), c(5, 40, 77), rep(yk, 3), col = cols3, lwd = 2)
  points(c(3, 38, 75), rep(yk, 3), pch = pchs, col = cols3, cex = 1.0)
  text(c(6, 41, 78), rep(yk, 3), c("CF CAGR 12–19", "Recovery change", "FP share 2019"), adj = c(0, 0.5), cex = 0.80, col = C_TXT, font = 1)
})

js <- read.csv(file.path(data_out_dir, "joint_stress_scenarios.csv"), stringsAsFactors = FALSE)
rows_s3 <- list(
  list(lab = "Baseline prior", v = cagr_cf, type = "main"),
  list(lab = "Joint low FP, high sens.", v = c(js$cf12_19_lo[js$scenario == "joint_conservative_lowFP_highSe"], js$cf12_19_med[js$scenario == "joint_conservative_lowFP_highSe"], js$cf12_19_hi[js$scenario == "joint_conservative_lowFP_highSe"]), type = "main"),
  list(lab = "Joint high FP, low sens.", v = c(js$cf12_19_lo[js$scenario == "joint_highFP_lowSe_stress"], js$cf12_19_med[js$scenario == "joint_highFP_lowSe_stress"], js$cf12_19_hi[js$scenario == "joint_highFP_lowSe_stress"]), type = "main"),
  list(lab = "Wide prior, weak bridge", v = c(js$cf12_19_lo[js$scenario == "joint_verywide_prior"], js$cf12_19_med[js$scenario == "joint_verywide_prior"], js$cf12_19_hi[js$scenario == "joint_verywide_prior"]), type = "main"),
  list(lab = "Lab bridge disabled", v = c(js$cf12_19_lo[js$scenario == "joint_prior_free_bridge_only"], js$cf12_19_med[js$scenario == "joint_prior_free_bridge_only"], js$cf12_19_hi[js$scenario == "joint_prior_free_bridge_only"]), type = "main"),
  list(lab = "Healy 2024 published", v = c(-4.0, -2.8, -1.4), type = "ref")
)

rows_s3[[2]]$lab <- "Low FP high sensitivity"
rows_s3[[3]]$lab <- "High FP low sensitivity"

render_fig("Figure S3", 6.5, 4.3, {
  par(bty = "l", mar = c(4.2, 8.8, 1.4, 0.8), mgp = c(2.5, 0.6, 0), tcl = -0.28, las = 1, family = fam, xaxs = "i", yaxs = "i")
  plot(NA, xlim = c(-4.6, 1.8), ylim = c(0.3, 6.8), axes = FALSE, xlab = "", ylab = "")
  axis(1, at = seq(-4, 1, 1), labels = seq(-4, 1, 1), cex.axis = 0.95, col = C_TXT, font = 1)
  axis(2, at = 6:1, labels = sapply(rows_s3, `[[`, "lab"), cex.axis = 0.92, col = C_TXT, tick = FALSE, line = 0)
  mtext("Counterfactual annual change, 2012–2019 (%)", side = 1, line = 2.4, las = 0, cex = 0.95, col = C_TXT)
  abline(v = 0, col = C_GRY, lty = 2, lwd = 1)
  abline(v = -2.8, col = C_AMB, lty = 3, lwd = 1)
  text(-2.72, 6.55, "Published −2.8%/yr", adj = c(0, 0.5), cex = 0.82, col = C_AMB, font = 1)
  for (i in 1:6) {
    y <- 7 - i
    v <- rows_s3[[i]]$v
    isref <- rows_s3[[i]]$type == "ref"
    cc <- if (isref) C_GRY else C_GRN
    segments(v[1], y, v[3], y, col = cc, lwd = 2.4)
    points(v[2], y, pch = if (isref) 23 else 16, bg = "white", col = cc, cex = 1.3)
  }
})

bq <- read.csv(file.path(data_out_dir, "stage1_bucket_quantiles.csv"))
bq <- bq[order(bq$bucket, bq$year), ]
p_raw <- read.csv("data/tidy_national_4mod.csv")
p12 <- p_raw[p_raw$pathogen == "Campylobacter" & p_raw$year %in% 2012:2023, ]
p12 <- p12[order(p12$year), ]
obs_vec_list <- list(p12$n_cx_only, p12$n_cidt_cx_pos, p12$n_cidt_cx_neg, p12$n_cidt_no_culture)
panel_labs <- c("Culture only (y1)", "CIDT+ culture confirmed (y2)", "CIDT+ culture negative (y3)", "CIDT+ no culture (y4)")

render_fig("Figure S4", 6.5, 5.2, {
  par(mfrow = c(2, 2), mar = c(3.0, 3.8, 1.8, 0.8), mgp = c(1.9, 0.5, 0), tcl = -0.25, las = 1, bty = "l", family = fam, xaxs = "i", yaxs = "i")
  for (k in 1:4) {
    sub_q <- bq[bq$bucket == k, ]
    md <- sub_q$fit_med; lo <- sub_q$fit_lo; hi <- sub_q$fit_hi
    ymax <- max(c(hi, obs_vec_list[[k]])) * 1.14
    xlim <- c(2011.6, 2023.4)
    plot(NA, xlim = xlim, ylim = c(0, ymax), axes = FALSE, xlab = "", ylab = "")
    axis(1, at = c(2012, 2016, 2020, 2023), cex.axis = 0.85, font = 1, col = C_TXT)
    axis(2, at = pretty(c(0, ymax), n = 4), cex.axis = 0.85, font = 1, col = C_TXT)
    mtext("Year", side = 1, line = 1.7, cex = 0.88, col = C_TXT)
    mtext("Reported cases", side = 2, line = 2.3, las = 0, cex = 0.88, col = C_TXT)
    band(2012:2023, lo, hi, C_GRN, 0.16)
    lines(2012:2023, md, col = C_GRN, lwd = 1.8)
    points(2012:2023, obs_vec_list[[k]], pch = 16, col = C_GRY, cex = 0.85)
    mtext(panel_labs[k], side = 3, line = 0.4, adj = 0, cex = 0.90, font = 1, col = C_TXT)
  }
})

flow_band <- function(x0, x1, ya0, ya1, yb0, yb1, col_hex, alpha = 0.85, n = 60) {
  t <- seq(0, 1, length.out = n)
  w <- (1 - cos(pi * t)) / 2
  xl <- x0 + (x1 - x0) * t
  yu <- ya0 + (ya1 - ya0) * w
  yl <- yb0 + (yb1 - yb0) * w
  polygon(c(xl, rev(xl)), c(yu, rev(yl)), col = col_a(col_hex, alpha), border = NA)
}
pill <- function(x0, x1, y0, y1, fill, border_col, r = 0.35) {

  th <- seq(0, pi/2, length.out = 12)
  cx <- c(x1 - r, x1 - r, x0 + r, x0 + r)
  cy <- c(y1 - r, y0 + r, y0 + r, y1 - r)
  ang <- c(th, th + pi/2, th + pi, th + 1.5*pi)
  xs <- numeric(0); ys <- numeric(0)
  for (k in 1:4) {
    xs <- c(xs, cx[k] + r * cos(ang[(k-1)*12 + 1:12]))
    ys <- c(ys, cy[k] + r * sin(ang[(k-1)*12 + 1:12]))
  }
  polygon(xs, ys, col = fill, border = border_col, lwd = 1.1)
}

icon_flask <- function(cx, cy, sc, col) {
  segments(cx - 0.18*sc, cy + 0.42*sc, cx - 0.18*sc, cy + 0.10*sc, col = col, lwd = 1.2)
  segments(cx + 0.18*sc, cy + 0.42*sc, cx + 0.18*sc, cy + 0.10*sc, col = col, lwd = 1.2)
  segments(cx - 0.28*sc, cy + 0.42*sc, cx + 0.28*sc, cy + 0.42*sc, col = col, lwd = 1.3)
  polygon(c(cx - 0.18*sc, cx - 0.48*sc, cx + 0.48*sc, cx + 0.18*sc), c(cy + 0.10*sc, cy - 0.42*sc, cy - 0.42*sc, cy + 0.10*sc), border = col, lwd = 1.2)
  segments(cx - 0.32*sc, cy - 0.20*sc, cx + 0.32*sc, cy - 0.20*sc, col = col, lwd = 1.0)
}
icon_panel <- function(cx, cy, sc, col) {
  rect(cx - 0.48*sc, cy - 0.36*sc, cx + 0.48*sc, cy + 0.36*sc, border = col, lwd = 1.3)
  segments(cx - 0.48*sc, cy + 0.16*sc, cx + 0.48*sc, cy + 0.16*sc, col = col, lwd = 1.0)
  segments(cx - 0.15*sc, cy - 0.36*sc, cx - 0.15*sc, cy + 0.16*sc, col = col, lwd = 0.9)
  segments(cx + 0.18*sc, cy - 0.36*sc, cx + 0.18*sc, cy + 0.16*sc, col = col, lwd = 0.9)
}

render_fig("Figure S1", 6.5, 4.9, {
  par(mar = c(0.4, 0.4, 0.4, 0.4), xaxs = "i", yaxs = "i", family = fam)
  plot(NA, xlim = c(0, 100), ylim = c(0, 70), axes = FALSE, xlab = "", ylab = "")

  pill(2, 22, 35, 64, "#F3F5F4", C_GRY)
  text(12, 54.5, "True infections", adj = c(0.5, 0.5), cex = 0.92, col = C_TXT, font = 1)
  text(12, 45.5, "entering clinical\ncare pathways", adj = c(0.5, 0.5), cex = 0.84, col = C_GRY, font = 1)

  pill(2, 22, 5, 20, "#FDF3E7", C_AMB)
  text(12, 15.2, "False-positive CIDT", adj = c(0.5, 0.5), cex = 0.88, col = C_AMB, font = 1)
  text(12, 9.0, "signals in reports", adj = c(0.5, 0.5), cex = 0.82, col = C_AMB, font = 1)

  pill(34, 58, 55, 66, "#EAF2EF", C_GRN)
  icon_flask(38.8, 60.5, 3.8, C_GRN)
  text(50.2, 62.5, "Upfront culture", adj = c(0.5, 0.5), cex = 0.88, col = C_GRN, font = 1)
  text(50.2, 58.2, "Fresh culture", adj = c(0.5, 0.5), cex = 0.80, col = C_TXT, font = 1)

  pill(34, 58, 32, 50, "#EAF2EF", C_GRN)
  icon_panel(38.8, 41.0, 3.8, C_GRN)
  text(50.2, 44.0, "CIDT+ positive", adj = c(0.5, 0.5), cex = 0.88, col = C_GRN, font = 1)
  text(50.2, 38.5, "Reflex culture", adj = c(0.5, 0.5), cex = 0.80, col = C_TXT, font = 1)

  flow_band(22, 34, 58, 61.5, 47, 51.5, C_GRN, alpha = 0.35)
  flow_band(22, 34, 40, 38.5, 32, 34.5, C_GRN, alpha = 0.35)

  flow_band(58, 70, 62.0, 63.0, 58.0, 59.0, C_GRN, alpha = 0.60)

  flow_band(58, 70, 47.5, 48.0, 41.0, 42.0, C_GRN, alpha = 0.60)

  flow_band(58, 70, 37.0, 31.5, 33.0, 28.0, C_GRN, alpha = 0.50)

  pill(70, 98, 55, 66, "#EAF2EF", C_GRN)
  text(84, 61.8, "y1: Culture only", adj = c(0.5, 0.5), cex = 0.90, col = C_TXT, font = 1)
  text(84, 57.8, "Culture without prior CIDT", adj = c(0.5, 0.5), cex = 0.76, col = C_GRY, font = 1)

  pill(70, 98, 40, 51, "#EAF2EF", C_GRN)
  text(84, 47.2, "y2: CIDT+ culture confirmed", adj = c(0.5, 0.5), cex = 0.86, col = C_TXT, font = 1)
  text(84, 43.0, "Isolate obtained after CIDT", adj = c(0.5, 0.5), cex = 0.76, col = C_GRY, font = 1)

  pill(70, 98, 24, 35, "white", C_GRY)
  rect(70.3, 29.5, 97.7, 34.7, col = col_a(C_GRN, 0.22), border = NA)
  rect(70.3, 24.3, 97.7, 29.5, col = col_a(C_AMB, 0.25), border = NA)
  segments(70.3, 29.5, 97.7, 29.5, col = "white", lwd = 1.2)
  pill(70, 98, 24, 35, col_a("white", 0), C_GRY)
  text(84, 32.0, "y3 true part (m3t)", adj = c(0.5, 0.5), cex = 0.80, col = C_GRN, font = 1)
  text(84, 26.8, "y3 false part (F3)", adj = c(0.5, 0.5), cex = 0.80, col = C_AMB, font = 1)

  pill(70, 98, 6, 18, "#FDF8F2", C_AMB)
  text(84, 13.8, "y4: CIDT+ no culture", adj = c(0.5, 0.5), cex = 0.88, col = C_TXT, font = 1)
  text(84, 9.2, "Reflex culture not done", adj = c(0.5, 0.5), cex = 0.76, col = C_GRY, font = 1)

  flow_band(22, 58, 15.5, 18.2, 10.5, 13.2, C_AMB, alpha = 0.45)
  flow_band(58, 70, 18.2, 25.0, 13.2, 24.3, C_AMB, alpha = 0.50)

  flow_band(22, 58, 8.5, 7.8, 5.2, 6.8, C_AMB, alpha = 0.30)
  flow_band(58, 70, 7.8, 9.2, 6.8, 7.8, C_AMB, alpha = 0.45)

  text(50, 2.2, "Green streams and shading: true infections;  amber streams and shading: false-positive CIDT reports", adj = c(0.5, 0.5), cex = 0.80, col = C_TXT, font = 1)
})

cat("Core figures 1, 2, 4 and S1, S2, S3, S4 saved.\n")

render_fig_f3 <- function(stem, w, h, code_expr) {
  expr <- substitute(code_expr); envir <- parent.frame()
  cairo_pdf(file.path(fig_dir, paste0(stem, ".pdf")), width = w, height = h, pointsize = 10.5, family = fam, bg = "white")
  par(family = fam); eval(expr, envir = envir); dev.off()
  tiff(file.path(fig_dir, paste0(stem, ".tif")), width = w, height = h, units = "in", res = 600, compression = "lzw", type = "cairo", pointsize = 10.5, family = fam, bg = "white")
  par(family = fam); eval(expr, envir = envir); dev.off()
  png(file.path(prev_dir, paste0(stem, ".png")), width = w, height = h, units = "in", res = 180, type = "cairo", pointsize = 10.5, family = fam, bg = "white")
  par(family = fam); eval(expr, envir = envir); dev.off()
  cat("Rendered", stem, "\n")
}

vtime <- read.csv(file.path(data_out_dir, "validation_time_summary.csv"), stringsAsFactors = FALSE, check.names = FALSE)
vloso <- read.csv(file.path(data_out_dir, "validation_loso_summary.csv"), stringsAsFactors = FALSE)

p_ord <- c("Campylobacter", "Salmonella", "STEC", "Shigella")

rows_fig <- list()
for (block in 1:3) {
  for (ph in p_ord) {
    if (block == 1) {
      r <- vtime[vtime$layer == "forward_2018_2023" & vtime$pathogen == ph, ]
      est <- r$C_dCRPS_HealyMinusA; lo <- r$C_dCRPS_HealyMinusA_lo; hi <- r$C_dCRPS_HealyMinusA_hi; nn <- r$n_state_cells_C
    } else if (block == 2) {
      r <- vtime[vtime$layer == "policy_2024" & vtime$pathogen == ph, ]
      est <- r$C_dCRPS_HealyMinusA; lo <- r$C_dCRPS_HealyMinusA_lo; hi <- r$C_dCRPS_HealyMinusA_hi; nn <- r$n_state_cells_C
    } else {
      r <- vloso[vloso$pathogen == ph, ]
      est <- r$dCRPS_C_HminusA; lo <- r$dCRPS_C_lo; hi <- r$dCRPS_C_hi; nn <- r$N_C
    }
    rows_fig[[length(rows_fig) + 1]] <- data.frame(pathogen = ph, lab = ph, est = as.numeric(est), lo = as.numeric(lo), hi = as.numeric(hi), n = as.numeric(nn), stringsAsFactors = FALSE)
  }
}
df <- do.call(rbind, rows_fig)
stopifnot(all(is.finite(df$est)), all(is.finite(df$lo)), all(is.finite(df$hi)), nrow(df) == 12)

for (i in seq_len(nrow(df))) {
  blk <- (i - 1) %/% 4 + 1
  ph <- df$pathogen[i]
  if (blk == 1) target <- vtime$C_dCRPS_HealyMinusA[vtime$layer == "forward_2018_2023" & vtime$pathogen == ph]
  if (blk == 2) target <- vtime$C_dCRPS_HealyMinusA[vtime$layer == "policy_2024" & vtime$pathogen == ph]
  if (blk == 3) target <- vloso$dCRPS_C_HminusA[vloso$pathogen == ph]
  stopifnot(length(target) == 1, abs(df$est[i] - target) < 1e-8)
}

ypos <- c(13.9, 12.9, 11.9, 10.9, 8.6, 7.6, 6.6, 5.6, 3.3, 2.3, 1.3, 0.3)
xmin <- min(c(df$lo, -15)) - 8
xmax_data <- max(c(df$hi, 30)) + 10
xnum <- xmax_data + 10
xlim_hi <- xnum + 122

render_fig_f3("Figure 3", 6.5, 6.5, {
  par(bty = "l", mar = c(4.6, 6.8, 1.0, 0.8), mgp = c(2.5, 0.6, 0), tcl = -0.28, las = 1, family = fam, xaxs = "i", yaxs = "i")
  plot(NA, xlim = c(xmin, xlim_hi), ylim = c(-0.5, 15.8), axes = FALSE, xlab = "", ylab = "")
  xt <- c(-40, -20, 0, 20, 40, 60, 80, 100, 120, 140)
  xt <- xt[xt >= xmin & xt <= xmax_data]
  axis(1, at = xt, labels = xt, cex.axis = 0.90, font = 1, col = C_TXT)
  fnts <- rep(c(3, 1, 1, 1), 3)
  axis(2, at = ypos, labels = df$lab, cex.axis = 0.90, col = C_TXT, tick = FALSE, line = 0, font = fnts)
  mtext("CRPS difference (baseline minus 4P-FLOW), cases; positive favors 4P-FLOW", side = 1, line = 2.6, las = 0, cex = 0.90, col = C_TXT)

  segments(0, 10.6, 0, 14.3, col = C_GRY, lty = 2, lwd = 0.9)
  segments(0, 5.3, 0, 9.0, col = C_GRY, lty = 2, lwd = 0.9)
  segments(0, -0.2, 0, 3.7, col = C_GRY, lty = 2, lwd = 0.9)

  segments(xmin, 9.9, xmax_data, 9.9, col = "#D5D8DC", lwd = 0.8)
  segments(xmin, 4.6, xmax_data, 4.6, col = "#D5D8DC", lwd = 0.8)

  text(xmin + 2, 15.0, "Forward 2018–2023 holdout", adj = c(0, 0.5), cex = 0.88, col = C_GRY, font = 1)
  text(xmin + 2, 9.45, "2024 holdout (culture-confirmed)", adj = c(0, 0.5), cex = 0.88, col = C_GRY, font = 1)
  text(xmin + 2, 4.15, "Spatial leave-one-state-out", adj = c(0, 0.5), cex = 0.88, col = C_GRY, font = 1)

  text(xnum, 15.0, "CRPS diff (95% CI) [N]", adj = c(0, 0.5), cex = 0.85, col = C_TXT, font = 1)

  for (i in 1:12) {
    y <- ypos[i]
    sig <- df$lo[i] > 0 || df$hi[i] < 0
    cc <- if (sig && df$est[i] > 0) C_GRN else (if (sig && df$est[i] < 0) C_AMB else C_GRY)
    segments(df$lo[i], y, df$hi[i], y, col = cc, lwd = 1.8)
    points(df$est[i], y, pch = 16, col = cc, cex = 1.15)
    txt <- sprintf("%.1f (%.1f to %.1f) [%d]", df$est[i], df$lo[i], df$hi[i], round(df$n[i]))
    text(xnum, y, txt, adj = c(0, 0.5), cex = 0.80, col = C_TXT, font = 1)
  }
})

cat("Figure 3 saved. All 8 figures reproduced.\n")
