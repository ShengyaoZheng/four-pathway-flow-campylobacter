hc_logit <- function(p) log(p / (1 - p))
hc_plogis <- function(x) 1 / (1 + exp(-x))

hc_eb <- function(k, n, prior_mean, strength) {
  (k + strength * prior_mean) / (n + strength)
}

build_healy_base <- function(root, pathogen, max_year = 2024) {
  data_dir <- file.path(root, "data")
  st <- read.csv(file.path(data_dir, "tidy_state_year.csv"), stringsAsFactors = FALSE)
  lab <- read.csv(file.path(data_dir, "tidy_labsurvey.csv"), stringsAsFactors = FALSE)
  hs <- read.csv(file.path(data_dir, "formal", "national_summary_all_pathogens.csv"), stringsAsFactors = FALSE)
  st_order <- c("CA", "CO", "CT", "GA", "MD", "MN", "NM", "NY", "OR", "TN")
  yrs <- 1996:max_year
  Tn <- length(yrs)
  pop <- matrix(0, 10, Tn)
  n_c <- matrix(NA_real_, 10, Tn)
  n_u <- matrix(NA_real_, 10, Tn)
  n_all <- matrix(NA_real_, 10, Tn)
  active <- matrix(FALSE, 10, Tn)
  hosp_r <- matrix(NA_real_, 10, Tn)

  hs_p <- hs[hs$pathogen_raw == pathogen, ]
  for (j in 1:Tn) {
    hr <- hs_p$hosp_rate[hs_p$year == yrs[j]]
    hosp_r[, j] <- hr[1]
  }

  hosp_file <- file.path(data_dir, "campylo_state_hosp.csv")
  have_st_hosp <- (pathogen == "Campylobacter") && file.exists(hosp_file)
  if (have_st_hosp) hst <- read.csv(hosp_file, stringsAsFactors = FALSE)

  for (si in 1:10) {
    for (j in 1:Tn) {
      y <- yrs[j]
      idx <- which(st$pathogen == pathogen & st$state == st_order[si] & st$year == y)
      if (length(idx) == 1 && st$active[idx] == 1) {
        active[si, j] <- TRUE
        pop[si, j] <- st$pop_state[idx]
        n_c[si, j] <- st$n_cx[idx]
        n_u[si, j] <- st$n_unconf[idx]
        n_all[si, j] <- st$n_all[idx]
        if (have_st_hosp) {
          hi <- which(hst$state == st_order[si] & hst$year == y)
          if (length(hi) == 1 && is.finite(hst$n_hosp_st[hi]) && pop[si, j] > 0) hosp_r[si, j] <- hst$n_hosp_st[hi] / pop[si, j] * 1e5
        }
      }
    }
  }

  lnat <- lab[lab$pathogen == pathogen & lab$area == "ALL", ]; lnat <- lnat[order(lnat$year), ]
  psi_n <- (lnat$q2_cidt + lnat$q2_both) / (lnat$q2_cx + lnat$q2_cidt + lnat$q2_both)
  w_den <- lnat$q3_immuno + lnat$q3_pcrcomm
  w_n <- ifelse(w_den > 0, lnat$q3_pcrcomm / pmax(w_den, 1), NA_real_)
  if (all(!is.finite(w_n))) w_n[] <- 0.3 else {
    idx_ok <- which(is.finite(w_n))
    if (length(idx_ok) < length(w_n)) w_n <- approx(idx_ok, w_n[idx_ok], xout = seq_along(w_n), rule = 2)$y
  }
  q4_n <- lnat$q4_yes / (lnat$q4_yes + lnat$q4_no)

  Y1_raw <- matrix(NA_real_, 10, 11); Y2_raw <- matrix(NA_real_, 10, 11); Y3_raw <- matrix(NA_real_, 10, 11)
  for (si in 1:10) {
    sub <- lab[lab$pathogen == pathogen & lab$area == st_order[si], ]; sub <- sub[order(sub$year), ]
    for (u in 1:11) {
      y2n <- sub$q2_cx[u] + sub$q2_cidt[u] + sub$q2_both[u]
      Y1_raw[si, u] <- hc_eb(sub$q2_cidt[u] + sub$q2_both[u], y2n, psi_n[u], 10)
      q3n <- sub$q3_immuno[u] + sub$q3_pcrcomm[u]
      Y2_raw[si, u] <- hc_eb(sub$q3_pcrcomm[u], q3n, w_n[u], 5)
      q4n <- sub$q4_yes[u] + sub$q4_no[u]
      pq <- if (is.finite(q4_n[u])) q4_n[u] else mean(q4_n, na.rm = TRUE)
      Y3_raw[si, u] <- NA_real_
    }
  }
  Y1_lab <- Y1_raw; Y2_lab <- Y2_raw; Y3_lab <- matrix(NA_real_, 10, 11)
  for (si in 1:10) {
    sub <- lab[lab$pathogen == pathogen & lab$area == st_order[si], ]; sub <- sub[order(sub$year), ]
    for (u in 1:11) {
      q4n <- sub$q4_yes[u] + sub$q4_no[u]
      if (is.finite(q4n) && q4n > 0 && is.finite(q4_n[u])) {
        Y3_lab[si, u] <- hc_eb(sub$q4_yes[u], q4n, q4_n[u], 5)
      } else {
        y2n <- sub$q2_cx[u] + sub$q2_cidt[u] + sub$q2_both[u]
        Y3_lab[si, u] <- hc_eb(sub$q2_cx[u], y2n, 1 - psi_n[u], 10)
      }
    }
  }
  for (u in 1:11) Y2_lab[!is.finite(Y2_lab[, u]), u] <- w_n[u]
  nat4 <- read.csv(file.path(data_dir, "tidy_national_4mod.csv"), stringsAsFactors = FALSE)
  nat4 <- nat4[nat4$pathogen == pathogen, ]; nat4 <- nat4[order(nat4$year), ]
  for (u in 1:11) {
    yy <- 2011 + u
    nr <- nat4[which(nat4$year == yy), ]
    y1n <- (nr$n_cidt_cx_pos + nr$n_cidt_cx_neg + nr$n_cidt_no_culture) / nr$n_total
    y3n <- nr$n_cidt_cx_pos / nr$n_total
    Y1_raw[, u] <- y1n
    Y3_raw[, u] <- y3n
  }
  for (u in 1:11) {
    Y2_raw[!is.finite(Y2_raw[, u]), u] <- w_n[u]
    Y3_raw[!is.finite(Y3_raw[, u]), u] <- ifelse(is.finite(q4_n[u]), q4_n[u], mean(q4_n, na.rm = TRUE))
  }

  list(st_order = st_order, yrs = yrs, pop = pop, active = active, n_c = n_c, n_u = n_u, n_all = n_all,
       hosp_r = hosp_r, Y1_raw = Y1_raw, Y2_raw = Y2_raw, Y3_raw = Y3_raw, Y1_lab = Y1_lab, Y2_lab = Y2_lab, Y3_lab = Y3_lab)
}

project_series <- function(mat, years_vec, cutoff_year, max_year, damp = 0.5, is_logit = TRUE) {
  out <- mat
  train_cols <- which(years_vec <= cutoff_year & apply(mat, 2, function(col) sum(is.finite(col))) >= 3)
  last_yr <- max(years_vec[train_cols])
  tr_yrs <- max(min(years_vec), last_yr - 4):last_yr
  for (s in 1:nrow(mat)) {
    idx <- which(years_vec %in% tr_yrs & is.finite(mat[s, ]) & years_vec <= cutoff_year)
    if (length(idx) < 3) idx <- which(is.finite(mat[s, ]) & years_vec <= cutoff_year)
    xm <- mean(years_vec[idx])
    xv <- years_vec[idx] - xm
    val <- mat[s, idx]
    if (is_logit) val <- hc_logit(pmin(pmax(val, 1e-4), 1 - 1e-4)) else val <- log(pmax(val, 1e-3))
    sl <- if (length(xv) >= 2) sum(xv * (val - mean(val))) / max(sum(xv * xv), 1e-6) else 0
    sl <- sl * damp
    tr_raw <- mat[s, idx]
    for (j in which(years_vec > cutoff_year & years_vec <= max_year)) {
      pred <- mean(val) + sl * (years_vec[j] - xm)
      if (is_logit) {
        pv <- hc_plogis(pred)
        lo_b <- max(0.002, min(tr_raw) * 0.5)
        hi_b <- min(0.998, max(max(tr_raw) * 1.2, max(tr_raw) + 0.03))
        out[s, j] <- min(max(pv, lo_b), hi_b)
      } else {
        pv <- exp(pred)
        out[s, j] <- min(max(pv, 0.5 * min(tr_raw)), 1.3 * max(tr_raw))
      }
    }
  }
  out
}

fit_nb_laplace <- function(y, Xm, offset_log, site_idx = NULL, r_disp = 20, site_prior_sd = 1.0, prior_sd_fixed = 2.0, max_iter = 100, tol = 1e-8) {
  n_par <- ncol(Xm)
  if (!is.null(site_idx)) {
    n_site <- 10
    Ds <- matrix(0, length(y), n_site)
    for (i in seq_along(y)) Ds[i, site_idx[i]] <- 1
    Xfull <- cbind(Xm, Ds)
    prior_prec_diag <- c(rep(1 / (prior_sd_fixed^2), n_par), rep(1 / (site_prior_sd^2), n_site))
    if (n_par == 9) prior_prec_diag[c(3, 7, 8, 9)] <- 1 / (0.3^2)
    prior_prec_diag[1] <- 1 / (5^2)
  } else {
    Xfull <- Xm
    prior_prec_diag <- rep(1 / (prior_sd_fixed^2), n_par)
    prior_prec_diag[1] <- 1 / (5^2)
  }
  Pmat <- diag(prior_prec_diag, nrow = length(prior_prec_diag))
  b <- rep(0, ncol(Xfull))
  b[1] <- log(max(mean(y / exp(offset_log)), 1e-3))
  plog <- function(beta) {
    eta <- as.numeric(offset_log + Xfull %*% beta)
    mu <- exp(pmin(eta, 20))
    sum(lgamma(y + r_disp) - lgamma(r_disp) - lgamma(y + 1) + r_disp * log(r_disp / (r_disp + mu)) + y * log(mu / (r_disp + mu))) -
      0.5 * sum(beta * as.numeric(Pmat %*% beta))
  }
  ll_old <- tryCatch(plog(b), error = function(e) -Inf)
  if (!is.finite(ll_old)) { b[] <- 0; b[1] <- 0; ll_old <- plog(b) }
  conv <- FALSE
  for (it in 1:max_iter) {
    eta <- as.numeric(offset_log + Xfull %*% b)
    mu <- exp(pmin(pmax(eta, -30), 20))
    grad_lik <- as.numeric(crossprod(Xfull, (y - mu) / (1 + mu / r_disp)))
    grad <- grad_lik - as.numeric(Pmat %*% b)
    w <- pmax(mu / (1 + mu / r_disp), 1e-8)
    H0 <- crossprod(Xfull, Xfull * w) + Pmat
    b_cur <- b; ll_cur <- ll_old; accepted <- FALSE
    for (lm_k in 0:8) {
      H_d <- H0 + diag(10^(-6 + lm_k), nrow = nrow(H0))
      step <- tryCatch(as.numeric(solve(H_d, grad)), error = function(e) rep(NA_real_, length(b)))
      if (!all(is.finite(step))) next
      step_max <- max(abs(step))
      if (step_max > 1.5) step <- step * (1.5 / step_max)
      alpha <- 1
      for (ls in 1:20) {
        b_try <- b_cur + alpha * step
        if (!all(is.finite(b_try))) { alpha <- alpha * 0.5; next }
        ll_try <- tryCatch(plog(b_try), error = function(e) -Inf)
        if (is.finite(ll_try) && ll_try >= ll_cur - 1e-8) { accepted <- TRUE; break }
        alpha <- alpha * 0.5
      }
      if (accepted) break
    }
    if (!accepted) { conv <- TRUE; break }
    if (max(abs(b_try - b_cur)) < 1e-5 && abs(ll_try - ll_cur) < 1e-6 * (abs(ll_cur) + 1)) { b <- b_try; ll_old <- ll_try; conv <- TRUE; break }
    b <- b_try; ll_old <- ll_try
  }
  eta <- as.numeric(offset_log + Xfull %*% b)
  mu <- exp(pmin(pmax(eta, -30), 20))
  w <- pmax(mu / (1 + mu / r_disp), 1e-8)
  H <- crossprod(Xfull, Xfull * w) + Pmat
  V <- tryCatch(solve(H), error = function(e) diag(1, ncol(H)))
  if (!all(is.finite(V))) V <- diag(1, ncol(H))
  list(beta = b, V = V, converged = conv, ll = ll_old, n_par = ncol(Xfull), r_disp = r_disp,
       beta_fixed = b[1:n_par], se_fixed = sqrt(diag(V)[1:n_par]))
}

build_design_mat <- function(Xp, Y1p, Y2p, Y3p, yrc, x_mean = 0, x_sd = 1) {
  xs <- (Xp - x_mean) / x_sd
  cbind(Intercept = 1, X = xs, X_yr = xs * yrc, Y1 = Y1p, Y2 = Y2p, Y3 = Y3p, Y1_yr = Y1p * yrc, Y2_yr = Y2p * yrc, Y3_yr = Y3p * yrc)
}

fit_healy_benchmark <- function(root, pathogen, train_end_year = 2019, test_years = c(2018:2024),
                                target = c("c", "u", "n"), mask_state = NULL, cov_source = c("case", "lab"), seed = 20261225, damp = 0.5, n_draws = 8000) {
  target <- match.arg(target)
  cov_source <- match.arg(cov_source)
  set.seed(seed)
  b <- build_healy_base(root, pathogen, max_year = max(2024, max(test_years)))
  yrs <- b$yrs; Tn <- length(yrs)

  strict_cut <- min(train_end_year, 2022)
  Y1_s <- if (cov_source == "lab") b$Y1_lab else b$Y1_raw
  Y2_s <- b$Y2_lab
  Y3_s <- if (cov_source == "lab") b$Y3_lab else b$Y3_raw
  Y1_p <- matrix(0, 10, Tn); Y2_p <- matrix(0, 10, Tn); Y3_p <- matrix(0, 10, Tn)
  for (j in seq_along(yrs)) {
    if (yrs[j] >= 2012 && yrs[j] <= strict_cut) {
      Y1_p[, j] <- Y1_s[, yrs[j] - 2011]; Y2_p[, j] <- Y2_s[, yrs[j] - 2011]; Y3_p[, j] <- Y3_s[, yrs[j] - 2011]
    }
  }

  for (j in seq_along(yrs)) {
    if (yrs[j] > strict_cut) { Y1_p[, j] <- NA_real_; Y2_p[, j] <- NA_real_; Y3_p[, j] <- NA_real_ }
  }
  Y1_p <- project_series(Y1_p, yrs, strict_cut, max_year = max(yrs), damp = damp, is_logit = TRUE)
  Y2_p <- project_series(Y2_p, yrs, strict_cut, max_year = max(yrs), damp = damp, is_logit = TRUE)
  Y3_p <- project_series(Y3_p, yrs, strict_cut, max_year = max(yrs), damp = damp, is_logit = TRUE)
  X_p <- project_series(b$hosp_r, yrs, train_end_year, max_year = max(yrs), damp = damp, is_logit = FALSE)
  yrc_all <- (yrs - 2012) / 7

  ymat <- switch(target, c = b$n_c, u = b$n_u, n = b$n_all)
  keep <- c()
  for (s in 1:10) {
    if (!is.null(mask_state) && s == mask_state) next
    for (j in seq_along(yrs)) {
      if (yrs[j] <= train_end_year && b$active[s, j] && is.finite(ymat[s, j]) && is.finite(X_p[s, j]) && !(target == "u" && yrs[j] < 2012)) {
        keep <- c(keep, s + 10 * (j - 1))
      }
    }
  }
  si_obs <- ((keep - 1) %% 10) + 1
  ti_obs <- floor((keep - 1) / 10) + 1

  x_tr_raw <- X_p[cbind(si_obs, ti_obs)]
  x_mean <- mean(x_tr_raw); x_sd <- max(sd(x_tr_raw), 1e-3)
  Xm0 <- build_design_mat(x_tr_raw, Y1_p[cbind(si_obs, ti_obs)], Y2_p[cbind(si_obs, ti_obs)], Y3_p[cbind(si_obs, ti_obs)], yrc_all[ti_obs], x_mean, x_sd)
  y_obs <- as.numeric(ymat[cbind(si_obs, ti_obs)])
  off_obs <- log(pmax(b$pop[cbind(si_obs, ti_obs)] / 1e5, 1e-6))
  if (!all(is.finite(Xm0)) || !all(is.finite(y_obs)) || !all(is.finite(off_obs))) {
    stop("Non-finite design/y/off in fit_healy_benchmark: ph=", pathogen, " target=", target, " cols_bad=", paste(colnames(Xm0)[colSums(!is.finite(Xm0)) > 0], collapse=","))
  }

  r_grid <- c(3, 5, 8, 12, 20, 35, 60, 120, 500)
  r_lls <- sapply(r_grid, function(r) {
    f <- fit_nb_laplace(y_obs, Xm0, off_obs, site_idx = si_obs, r_disp = r, site_prior_sd = 1.0, prior_sd_fixed = 0.5, max_iter = 60)
    if (is.finite(f$ll)) f$ll else -1e30
  })
  r_best <- r_grid[which.max(r_lls)]

  fit <- fit_nb_laplace(y_obs, Xm0, off_obs, site_idx = si_obs, r_disp = r_best, site_prior_sd = 1.0, prior_sd_fixed = 0.5, max_iter = 120)

  L <- chol(fit$V)
  Z <- matrix(rnorm(n_draws * fit$n_par), nrow = fit$n_par, ncol = n_draws)
  B_all <- matrix(fit$beta, nrow = fit$n_par, ncol = n_draws) + t(L) %*% Z

  test_cells <- list()
  for (yy in test_years) {
    j <- match(yy, yrs)
    for (s in 1:10) {
      if (b$active[s, j] && is.finite(ymat[s, j])) test_cells[[length(test_cells) + 1]] <- c(s, j, yy)
    }
  }
  tc_mat <- if (length(test_cells) > 0) do.call(rbind, test_cells) else matrix(NA_integer_, 0, 3)
  nt <- nrow(tc_mat)
  pred_mat <- matrix(NA_real_, nt, n_draws)
  if (nt > 0) {
    ts <- tc_mat[, 1]; tt <- tc_mat[, 2]
    Xm_t <- build_design_mat(X_p[cbind(ts, tt)], Y1_p[cbind(ts, tt)], Y2_p[cbind(ts, tt)], Y3_p[cbind(ts, tt)], yrc_all[tt], x_mean, x_sd)
    fixed_lin <- Xm_t %*% B_all[1:ncol(Xm_t), , drop = FALSE]
    site_lmat <- matrix(0, nt, n_draws)
    for (ii in 1:nt) {
      s <- ts[ii]
      if (s %in% si_obs) {
        col_s <- ncol(Xm_t) + s
        site_lmat[ii, ] <- B_all[col_s, ]
      } else {

        site_lmat[ii, ] <- rnorm(n_draws, 0, 1.0)
      }
    }
    mu_mat <- exp(pmin(fixed_lin + site_lmat + log(pmax(b$pop[cbind(ts, tt)]) / 1e5), 20))
    for (k in 1:nt) pred_mat[k, ] <- rnbinom(n_draws, size = fit$r_disp, mu = mu_mat[k, ])
  }

  cf_yrs <- intersect(2012:2019, yrs)
  cf_rates <- matrix(NA_real_, length(cf_yrs), n_draws)
  for (j in seq_along(cf_yrs)) {
    tj <- match(cf_yrs[j], yrs)
    active_s <- which(b$active[, tj])
    acc <- matrix(0, length(active_s), n_draws)
    for (s_idx in seq_along(active_s)) {
      s <- active_s[s_idx]
      xc_s <- (X_p[s, tj] - x_mean) / x_sd
      row_x <- c(1, xc_s, xc_s * yrc_all[tj], 0, 0, 0, 0, 0, 0)
      lin <- as.numeric(crossprod(B_all[1:9, , drop = FALSE], row_x))
      col_s <- 9 + s
      lin <- lin + B_all[col_s, ]
      lin <- lin + log(b$pop[s, tj] / 1e5)
      acc[s_idx, ] <- exp(pmin(lin, 20))
    }
    cf_rates[j, ] <- colSums(acc) / (sum(b$pop[active_s, tj]) / 1e5)
  }

  obs_test <- if (nt > 0) as.numeric(ymat[cbind(ts, tt)]) else numeric(0)
  cag <- if (length(cf_yrs) == 8) ((cf_rates[8, ] / cf_rates[1, ])^(1 / 7) - 1) * 100 else NA_real_

  list(pathogen = pathogen, target = target, train_end_year = train_end_year, converged = fit$converged, r_disp = fit$r_disp,
       tc_mat = tc_mat, obs_test = obs_test, pred_mat = pred_mat,
       cf_years = cf_yrs, cf_rate_mat = cf_rates,
       cf_cagr_12_19_q = if (!is.na(cag[1])) as.numeric(quantile(cag, c(0.025, 0.5, 0.975))) else NA_real_,
       params_q = apply(matrix(fit$beta_fixed, nrow = 1), 2, identity),
       beta_fixed = fit$beta_fixed, se_fixed = fit$se_fixed)
}
