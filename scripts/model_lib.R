suppressPackageStartupMessages(library(rjags))
suppressPackageStartupMessages(library(coda))
suppressPackageStartupMessages(library(parallel))

qlogis_l <- function(p) log(p / (1 - p))
plogis_l <- function(x) 1 / (1 + exp(-x))

pert_from_L <- function(L, m_mult = 1.25, h_mult = 1.5) {
  L <- min(max(L, 0.05), 0.90)
  lo <- L / (1 - L)
  om <- m_mult * lo
  M <- om / (1 + om)
  oh <- h_mult * om
  H <- min(oh / (1 + oh), 0.97)
  c(L = L, M = M, H = H, a = 1 + 4 * (M - L) / (H - L), b = 1 + 4 * (H - M) / (H - L))
}

load_p_data <- function(root, pathogen) {
  data_dir <- file.path(root, "data")
  cache_dir <- file.path(root, "raw_cache")
  n <- read.csv(file.path(data_dir, "tidy_national_4mod.csv"), stringsAsFactors = FALSE)
  st <- read.csv(file.path(data_dir, "tidy_state_year.csv"), stringsAsFactors = FALSE)
  lab <- read.csv(file.path(data_dir, "tidy_labsurvey.csv"), stringsAsFactors = FALSE)
  st_order <- c("CA", "CO", "CT", "GA", "MD", "MN", "NM", "NY", "OR", "TN")

  pop_mon <- numeric(29)
  for (j in 1:29) {
    y <- 1995 + j
    sub <- st[st$pathogen == pathogen & st$year == y & st$active == 1, ]
    pop_mon[j] <- sum(sub$pop_state, na.rm = TRUE)
  }

  pre <- n[n$pathogen == pathogen & n$year < 2012, ]; pre <- pre[order(pre$year), ]
  post <- n[n$pathogen == pathogen & n$year >= 2012, ]; post <- post[order(post$year), ]

  pop_st <- matrix(0, 10, 13)
  n_cx <- matrix(NA_real_, 10, 13); n_u <- matrix(NA_real_, 10, 13); n_all <- matrix(NA_real_, 10, 13)
  for (si in 1:10) {
    for (t in 1:13) {
      y <- 2011 + t
      idx <- which(st$pathogen == pathogen & st$state == st_order[si] & st$year == y)
      if (length(idx) == 1) {
        pop_st[si, t] <- st$pop_state[idx]; n_cx[si, t] <- st$n_cx[idx]
        n_u[si, t] <- st$n_unconf[idx]; n_all[si, t] <- st$n_all[idx]
      }
    }
  }

  hs <- read.csv(file.path(data_dir, "formal", "national_summary_all_pathogens.csv"), stringsAsFactors = FALSE)
  hs <- hs[hs$pathogen_raw == pathogen, ]
  hs <- hs[order(hs$year), ]
  hosp_rate_nat <- hs$hosp_rate

  lnat <- lab[lab$pathogen == pathogen & lab$area == "ALL", ]; lnat <- lnat[order(lnat$year), ]
  s1719 <- n[n$pathogen == pathogen & n$year %in% 2017:2019, ]
  L_reflex <- sum(s1719$n_cidt_cx_pos) / (sum(s1719$n_cidt_cx_pos) + sum(s1719$n_cidt_cx_neg))
  pert <- pert_from_L(L_reflex)
  w_ref <- lnat$q3_pcrcomm[4] / (lnat$q3_immuno[4] + lnat$q3_pcrcomm[4])

  list(pathogen = pathogen, st_order = st_order, pop_mon = pop_mon, pop_st = pop_st,
       c_pre_nat = pre$n_cx_only, y1 = post$n_cx_only, y2 = post$n_cidt_cx_pos,
       y3 = post$n_cidt_cx_neg, y4 = post$n_cidt_no_culture, n_total = post$n_total,
       n_cx = n_cx, n_u = n_u, n_all = n_all, lnat = lnat, pert = pert, w_ref = w_ref, hosp_rate_nat = hosp_rate_nat)
}

fit_mod1 <- function(root, pathogen, bm_c = NULL, bm_u = NULL, comp_years = 1:12,
                     lab_years = 1:11, use_nat_total = TRUE,
                     warmup = 2000, samples = 2500, thin = 2, chains = 4, seed = 20261225, verbose = TRUE, inner_cores = NULL) {
  p <- load_p_data(root, pathogen)
  bm_c_full <- matrix(FALSE, 10, 13)
  bm_u_full <- matrix(FALSE, 10, 13)
  if (!is.null(bm_c)) bm_c_full <- bm_c
  if (!is.null(bm_u)) bm_u_full <- bm_u
  bm_c <- bm_c_full; bm_u <- bm_u_full
  comp_years <- intersect(comp_years, 1:13)
  lab_years <- intersect(lab_years, 1:11)

  lines <- c(
    "    phi_c ~ dgamma(15, 0.2)", "    phi_u ~ dgamma(15, 0.2)",
    "    phi_pre ~ dgamma(15, 0.15)"
  )
  for (t in 1:13) {
    obs_s <- which(bm_c[, t])
    if (length(obs_s) == 10 && use_nat_total) {
      expr_p <- paste0("mC[", 1:10, ",", t, "]", collapse = "+")
      for (s in 1:10) lines <- c(lines, sprintf("    pc_vec_%d[%d] <- mC[%d, %d] / sum_mC[%d]", t, s, s, t, t))
      cn <- paste0("cn_obs_", t)
      lines <- c(lines, sprintf("    %s ~ dmulti(pc_vec_%d[1:10], cn_tot_obs_%d)", cn, t, t))
      lines <- c(lines, sprintf("    cn_tot_obs_%d ~ dpois(sum_mC[%d])", t, t))
    } else if (length(obs_s) >= 1) {
      for (s in obs_s) {
        vn <- sprintf("nc_obs_%d_%d", s, t)
        lines <- c(lines, sprintf("    %s ~ dnegbin(phi_c / (phi_c + mC[%d, %d]), phi_c)", vn, s, t))
      }
    }
    obs_u <- which(bm_u[, t])
    if (length(obs_u) == 10 && use_nat_total) {
      for (s in 1:10) lines <- c(lines, sprintf("    pu_vec_%d[%d] <- mU[%d, %d] / sum_mU[%d]", t, s, s, t, t))
      un <- paste0("un_obs_", t)
      lines <- c(lines, sprintf("    %s ~ dmulti(pu_vec_%d[1:10], un_tot_obs_%d)", un, t, t))
      lines <- c(lines, sprintf("    un_tot_obs_%d ~ dpois(sum_mU[%d])", t, t))
    } else if (length(obs_u) >= 1) {
      for (s in obs_u) {
        vn <- sprintf("nu_obs_%d_%d", s, t)
        lines <- c(lines, sprintf("    %s ~ dnegbin(phi_u / (phi_u + mU[%d, %d]), phi_u)", vn, s, t))
      }
    }
  }

  jdata <- list(
    POP100K_ST = p$pop_st / 1e5, POP100K_PRE = p$pop_mon[1:16] / 1e5
  )
  for (t in 1:13) {
    obs_s <- which(bm_c[, t])
    if (length(obs_s) == 10 && use_nat_total) {
      cnt <- as.integer(round(sum(p$n_cx[1:10, t], na.rm = TRUE)))
      jdata[[paste0("cn_obs_", t)]] <- as.integer(round(p$n_cx[1:10, t]))
      jdata[[paste0("cn_tot_obs_", t)]] <- cnt
      jdata[[paste0("cn_n_", t)]] <- cnt
    } else if (length(obs_s) >= 1) {
      for (s in obs_s) jdata[[sprintf("nc_obs_%d_%d", s, t)]] <- as.integer(p$n_cx[s, t])
    }
    obs_u <- which(bm_u[, t])
    if (length(obs_u) == 10 && use_nat_total) {
      cnt <- as.integer(round(sum(p$n_u[1:10, t], na.rm = TRUE)))
      jdata[[paste0("un_obs_", t)]] <- as.integer(round(p$n_u[1:10, t]))
      jdata[[paste0("un_tot_obs_", t)]] <- cnt
      jdata[[paste0("un_n_", t)]] <- cnt
    } else if (length(obs_u) >= 1) {
      for (s in obs_u) jdata[[sprintf("nu_obs_%d_%d", s, t)]] <- as.integer(p$n_u[s, t])
    }
  }

  for (j in 1:16) {
    lines <- c(lines, sprintf("    cp_obs_%d ~ dnegbin(phi_pre / (phi_pre + mu_pre[%d]), phi_pre)", j, j))
    jdata[[paste0("cp_obs_", j)]] <- as.integer(round(p$c_pre_nat[j]))
  }
  for (t in comp_years) {
    c1 <- as.integer(round(p$y1[t] + p$y2[t]))
    u1 <- as.integer(round(p$y3[t] + p$y4[t]))
    lines <- c(lines, sprintf("    y1_o_%d ~ dbin(pi1[%d], %d)", t, t, c1))
    lines <- c(lines, sprintf("    y3_o_%d ~ dbin(pi3[%d], %d)", t, t, u1))
    jdata[[paste0("y1_o_", t)]] <- as.integer(round(p$y1[t]))
    jdata[[paste0("y3_o_", t)]] <- as.integer(round(p$y3[t]))
  }
  for (u in lab_years) {
    q2k <- as.integer(round(p$lnat$q2_cidt[u] + p$lnat$q2_both[u]))
    q2n <- as.integer(round(p$lnat$q2_cx[u] + p$lnat$q2_cidt[u] + p$lnat$q2_both[u]))
    q3k <- as.integer(round(p$lnat$q3_pcrcomm[u]))
    q3n <- as.integer(round(p$lnat$q3_immuno[u] + p$lnat$q3_pcrcomm[u]))
    lines <- c(lines, sprintf("    q2k_%d ~ dbin(psi_nat[%d], %d)", u, u, q2n))
    lines <- c(lines, sprintf("    q3k_%d ~ dbin(w_nat[%d], %d)", u, u, q3n))
    jdata[[paste0("q2k_", u)]] <- q2k
    jdata[[paste0("q3k_", u)]] <- q3k
  }

  for (nm in names(jdata)) if (is.matrix(jdata[[nm]])) dimnames(jdata[[nm]]) <- NULL

  obs_c_cols <- which(colSums(bm_c) >= 2)
  t_last_c <- if (length(obs_c_cols) >= 4) max(obs_c_cols) else 12
  obs_u_cols <- which(colSums(bm_u) >= 2)
  t_last_u <- if (length(obs_u_cols) >= 4) max(obs_u_cols) else 12
  lab_last_t <- max(lab_years)
  k_back <- 3
  w_damp <- function(h, rho = 0.6) (1 - rho^h) / (1 - rho)

  chain_lines <- function(nm, t_last_nm, pr_init, drift_term, prec_rw, sd_extrap, use_drift_in_tail = FALSE) {
    out <- character(13)
    out[1] <- sprintf("    %s[1] ~ %s", nm, pr_init)
    for (t in 2:13) {
      if (t <= t_last_nm) {
        out[t] <- sprintf("    %s[%d] ~ dnorm(%s[%d] + %s, %s)", nm, t, nm, t - 1, drift_term, prec_rw)
      } else {
        h <- t - t_last_nm
        wv <- w_damp(h, 0.6)
        prec_t <- round(1 / (sd_extrap^2 * h), 4)
        tail_d <- if (use_drift_in_tail) sprintf(" + %s", drift_term) else ""
        out[t] <- sprintf("    %s[%d] ~ dnorm(%s[%d] + %.4f * (%s[%d] - %s[%d]) / %d%s, %s)",
                          nm, t, nm, t_last_nm, wv, nm, t_last_nm, nm, t_last_nm - k_back, k_back, tail_d, as.character(prec_t))
      }
    }
    paste(out, collapse = "\n")
  }

  c_hc <- chain_lines("hc", t_last_c, "dnorm(hc0, 1/0.64)", "drift_hc", "1/0.1024", 0.10)
  c_hu <- chain_lines("hu", t_last_u, "dnorm(hu0, 1/0.64)", "drift_hu", "1/0.2025", 0.14)
  c_p1 <- chain_lines("lp_p1", t_last_c, "dnorm(lp_p1_0, 1/0.25)", "drift_p1", "1/0.04", 0.12)
  c_p3 <- chain_lines("lp_p3", t_last_u, "dnorm(lp_p3_0, 1/0.25)", "drift_p3", "1/0.0225", 0.12)
  c_psi <- chain_lines("lp_psi", lab_last_t, "dnorm(lp_psi_0, 1/0.36)", "drift_psi", "1/0.09", 0.10)
  c_w <- chain_lines("lp_w", lab_last_t, "dnorm(lp_w_0, 1/0.36)", "drift_w", "1/0.0625", 0.10)

  jtxt <- paste0('model {
    hc0 ~ dnorm(2.6, 1)
    hu0 ~ dnorm(0.5, 1)
    drift_hc ~ dnorm(0, 1/0.0225)
    drift_hu ~ dnorm(0, 1/0.04)
', c_hc, '\n', c_hu, '\n', '    for (s in 1:10) {
      z_ac[s] ~ dnorm(0, 1)
      z_bc[s] ~ dnorm(0, 1)
      z_au[s] ~ dnorm(0, 1)
      z_bu[s] ~ dnorm(0, 1)
    }
    for (s in 1:10) {
      a_c_st[s] <- 0.4 * (z_ac[s] - mean(z_ac[1:10]))
      b_c_st[s] <- 0.3 * (z_bc[s] - mean(z_bc[1:10]))
      a_u_st[s] <- 0.4 * (z_au[s] - mean(z_au[1:10]))
      b_u_st[s] <- 0.3 * (z_bu[s] - mean(z_bu[1:10]))
      for (t in 1:13) {
        mC[s, t] <- POP100K_ST[s, t] * exp(hc[t] + a_c_st[s] + b_c_st[s] * ((t - 7) / 6))
        mU[s, t] <- POP100K_ST[s, t] * exp(hu[t] + a_u_st[s] + b_u_st[s] * ((t - 7) / 6))
      }
    }
    g_pre0 ~ dnorm(3.4, 1)
    gslope ~ dnorm(0, 1)
    g_pre[1] ~ dnorm(g_pre0, 1/0.16)
    for (j in 2:16) { g_pre[j] ~ dnorm(g_pre[j - 1] + gslope / 15, 1/0.0324) }
    for (j in 1:16) { mu_pre[j] <- POP100K_PRE[j] * exp(g_pre[j]) }
    lp_p1_0 ~ dnorm(1.5, 1)
    lp_p3_0 ~ dnorm(0.2, 1)
    drift_p1 ~ dnorm(0, 1/0.04)
    drift_p3 ~ dnorm(0, 1/0.0225)
', c_p1, '\n', c_p3, '\n', '    for (t in 1:13) { pi1[t] <- ilogit(lp_p1[t]); pi3[t] <- ilogit(lp_p3[t]) }
    lp_psi_0 ~ dnorm(-2.0, 1)
    lp_w_0 ~ dnorm(-3.0, 1)
    drift_psi ~ dnorm(0.15, 1/0.04)
    drift_w ~ dnorm(0.2, 1/0.04)
', c_psi, '\n', c_w, '\n', '    for (t in 1:13) {
      psi_nat[t] <- ilogit(lp_psi[t])
      w_nat[t] <- ilogit(lp_w[t])
      sum_mC[t] <- sum(mC[1:10, t])
      sum_mU[t] <- sum(mU[1:10, t])
      sum_mN[t] <- sum_mC[t] + sum_mU[t]
      m1_nat[t] <- sum_mC[t] * pi1[t]
      m2_nat[t] <- sum_mC[t] * (1 - pi1[t])
      m3_nat[t] <- sum_mU[t] * pi3[t]
      m4_nat[t] <- sum_mU[t] * (1 - pi3[t])
    }
', paste(lines, collapse = '\n'), '\n  }\n')

  mon <- c("mC", "mU", "sum_mC", "sum_mU", "m1_nat", "m2_nat", "m3_nat", "m4_nat",
           "pi1", "pi3", "psi_nat", "w_nat", "hc", "hu", "phi_c", "phi_u")

  t0 <- proc.time()[["elapsed"]]
  run_one_chain <- function(ch) {
    suppressPackageStartupMessages(library(rjags))
    inits <- list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = as.integer(seed + ch * 1009))
    m <- jags.model(textConnection(jtxt), data = jdata, inits = inits, n.chains = 1, n.adapt = warmup, quiet = TRUE)
    cs <- coda.samples(m, variable.names = mon, n.iter = samples * thin, thin = thin, progress.bar = "none")
    as.matrix(cs[[1]])
  }
  chains_obj <- mclapply(1:chains, run_one_chain, mc.cores = if (is.null(inner_cores)) min(chains, 4) else inner_cores)
  elapsed <- proc.time()[["elapsed"]] - t0
  for (z in seq_along(chains_obj)) if (!is.matrix(chains_obj[[z]])) stop(paste("chain failed:", as.character(chains_obj[[z]])))

  rhats <- c(); esses <- c()
  for (cn in colnames(chains_obj[[1]])) {
    ml <- mcmc.list(lapply(chains_obj, function(m) as.mcmc(m[, cn])))
    rhats[cn] <- gelman.diag(ml, multivariate = FALSE)$psrf[1, 1]
    esses[cn] <- effectiveSize(ml)
  }
  comb <- do.call(rbind, chains_obj)
  unpack_mat <- function(prefix, nr, nc) {
    arr <- array(NA_real_, dim = c(nrow(comb), nr, nc))
    for (i in 1:nr) for (j in 1:nc) arr[, i, j] <- comb[, paste0(prefix, "[", i, ",", j, "]")]
    arr
  }
  unpack_vec <- function(prefix, n) sapply(1:n, function(j) comb[, paste0(prefix, "[", j, "]")])

  out <- list(
    pathogen = pathogen, elapsed = elapsed, draws = nrow(comb), warmup = warmup, samples = samples, thin = thin, chains = chains,
    rhat_max_all = max(rhats, na.rm = TRUE), ess_min_all = min(esses, na.rm = TRUE),
    rhat_by_var = tapply(rhats, sub("\\[.*", "", names(rhats)), max),
    ess_by_var = tapply(esses, sub("\\[.*", "", names(esses)), min),
    mC = unpack_mat("mC", 10, 13), mU = unpack_mat("mU", 10, 13),
    sum_mC = unpack_vec("sum_mC", 13), sum_mU = unpack_vec("sum_mU", 13),
    m1_nat = unpack_vec("m1_nat", 13), m2_nat = unpack_vec("m2_nat", 13), m3_nat = unpack_vec("m3_nat", 13), m4_nat = unpack_vec("m4_nat", 13),
    pi1 = unpack_vec("pi1", 13), pi3 = unpack_vec("pi3", 13), psi_nat = unpack_vec("psi_nat", 13), w_nat = unpack_vec("w_nat", 13),
    phi_c = comb[, "phi_c"], phi_u = comb[, "phi_u"], bm_c = bm_c, bm_u = bm_u, comp_years = comp_years, lab_years = lab_years
  )
  if (verbose) cat(sprintf("[MOD1 %s] %.1fs draws=%d maxRhat=%.4f minESS=%.0f\n", pathogen, elapsed, out$draws, out$rhat_max_all, out$ess_min_all))
  out
}

fit_mod2 <- function(post, p_in, train_last_t = 12, lab_years = 1:11,
                     f0_prior_logit = log(0.15 / 0.85), sd_f0 = 0.6, f1_prior = 0.5, sd_f1 = 0.8,
                     s_r_max = 0.92, s_r_min = 0.25, sd_qresid = 0.8, mu_qoff = 0.6, sd_qoff = 0.8,
                     scx_shift_logit = 0, scidt_override = NULL,
                     f0_grid = seq(-4.2, -0.2, length.out = 40), f1_grid = seq(-3.0, 3.0, length.out = 40),
                     n_sub = 3000, n_post_draws = 20000, seed = 20261225, use_lab = TRUE, use_sr_prior = FALSE) {
  set.seed(seed)
  idx <- sample.int(post$draws, size = min(post$draws, n_sub), replace = FALSE)
  B <- length(idx)
  mC <- post$mC[idx, , , drop = FALSE]
  mU <- post$mU[idx, , , drop = FALSE]
  pi1 <- post$pi1[idx, , drop = FALSE]
  pi3 <- post$pi3[idx, , drop = FALSE]
  psi <- post$psi_nat[idx, 1:13, drop = FALSE]
  w <- post$w_nat[idx, 1:13, drop = FALSE]

  MC <- matrix(0, B, 13)
  MU <- matrix(0, B, 13)
  for (t in 1:13) {
    MC[, t] <- rowSums(mC[, , t])
    MU[, t] <- rowSums(mU[, , t])
  }
  M1 <- MC * pi1
  M2 <- MC * (1 - pi1)
  M3 <- MU * pi3
  M4 <- MU * (1 - pi3)
  Tot <- M2 + M3 + M4
  rc <- (M2 + M3) / Tot

  pop_s <- colSums(p_in$pop_st[, 1:13], na.rm = TRUE) / 1e5
  pr <- p_in$pert
  scx_raw <- unname(pr["L"]) + (unname(pr["H"]) - unname(pr["L"])) * rbeta(B, unname(pr["a"]), unname(pr["b"]))
  scx_all <- plogis_l(qlogis_l(scx_raw) + scx_shift_logit)
  scidt_all <- if (!is.null(scidt_override)) rep(scidt_override, B) else rbeta(B, 57, 3)

  w_ref <- p_in$w_ref
  gr <- expand.grid(f0 = f0_grid, f1 = f1_grid)
  G <- nrow(gr)
  lpj <- numeric(G)
  tr <- if (train_last_t >= 1) intersect(1:12, 1:train_last_t) else integer(0)
  psi_cols <- intersect(lab_years, tr)

  compute_cell <- function(g, do_sample = FALSE, ng = 0) {
    f0 <- gr$f0[g]; f1 <- gr$f1[g]
    ffp_mat <- matrix(0, B, 13)
    for (t in 1:13) ffp_mat[, t] <- plogis_l(f0 + f1 * (w[, t] - w_ref))
    Ftot <- ffp_mat * Tot
    V <- Tot - Ftot
    m3t <- M3 - rc * Ftot
    m4t <- M4 - (1 - rc) * Ftot
    sr_imp <- M2 / (rc * V)

    feas <- rep(TRUE, B)
    if (length(tr) > 0) {
      feas <- (rowSums(m3t[, tr, drop = FALSE] < -1e-6) == 0) &
              (rowSums(m4t[, tr, drop = FALSE] < -1e-6) == 0) &
              (rowSums(sr_imp[, tr, drop = FALSE] > s_r_max) == 0) &
              (rowSums(sr_imp[, tr, drop = FALSE] < s_r_min) == 0)
    }
    lp <- rep(-Inf, B)
    fi <- which(feas)
    if (length(fi) > 0) {
      I_cx <- M1[fi, , drop = FALSE] / scx_all[fi]
      I_cidt <- V[fi, , drop = FALSE] / scidt_all[fi]
      qcx <- I_cx / (I_cx + I_cidt)
      if (use_lab && length(psi_cols) >= 2) {
        yd <- qlogis_l(qcx[, psi_cols, drop = FALSE]) - qlogis_l(1 - psi[fi, psi_cols, drop = FALSE]) - mu_qoff
        S <- rowSums(yd); Q <- rowSums(yd * yd); nq <- length(psi_cols); s2 <- sd_qresid^2; tau2 <- sd_qoff^2
        cterm <- -0.5 * nq * log(2 * pi) - 0.5 * (nq - 1) * log(s2) - 0.5 * log(s2 + nq * tau2)
        lp_q <- cterm - 0.5 * (Q - S * S / nq) / s2 - 0.5 * (S * S / nq) / (s2 + nq * tau2)
      } else lp_q <- rep(0, length(fi))
      mlsr <- rowMeans(qlogis_l(sr_imp[fi, , drop = FALSE]))
      lp_s <- if (use_sr_prior) dnorm(mlsr, mean = qlogis_l(0.65), sd = 0.8, log = TRUE) else rep(0, length(fi))
      lp[fi] <- lp_q + lp_s
    }
    lpr <- dnorm(f0, f0_prior_logit, sd_f0, log = TRUE) + dnorm(f1, f1_prior, sd_f1, log = TRUE)
    mx <- max(lp)
    val <- if (is.finite(mx)) log(mean(exp(lp - mx))) + mx + lpr else -Inf
    if (!do_sample) return(val)

    w_b <- exp(lp - ifelse(is.finite(mx), mx, 0))
    w_b[!is.finite(w_b)] <- 0
    if (sum(w_b) <= 0) return(NULL)
    w_b <- w_b / sum(w_b)
    b_sel <- sample.int(B, size = ng, replace = TRUE, prob = w_b)

    mats <- list(cf = matrix(0, ng, 13), true = matrix(0, ng, 13), ffp = ffp_mat[b_sel, , drop = FALSE],
                 sr = sr_imp[b_sel, , drop = FALSE], qcx = matrix(0, ng, 13), rc = rc[b_sel, , drop = FALSE],
                 f0 = rep(f0, ng), f1 = rep(f1, ng), scx = scx_all[b_sel])
    Vb <- V[b_sel, , drop = FALSE]
    Ft <- Ftot[b_sel, , drop = FALSE]
    icx_m <- M1[b_sel, , drop = FALSE] / scx_all[b_sel]
    icidt_m <- Vb / scidt_all[b_sel]
    m1_model <- M1[b_sel, , drop = FALSE]
    m2_model <- M2[b_sel, , drop = FALSE]
    m3_model <- (Vb * rc[b_sel, , drop = FALSE] * (1 - sr_imp[b_sel, , drop = FALSE])) + (Ft * rc[b_sel, , drop = FALSE])
    m4_model <- (Vb * (1 - rc[b_sel, , drop = FALSE])) + (Ft * (1 - rc[b_sel, , drop = FALSE]))
    max_err <- max(max(abs(m1_model - M1[b_sel, , drop = FALSE])),
                   max(abs(m2_model - M2[b_sel, , drop = FALSE])),
                   max(abs(m3_model - M3[b_sel, , drop = FALSE])),
                   max(abs(m4_model - M4[b_sel, , drop = FALSE])))
    if (max_err > 1e-6) stop(sprintf("Mass-balance conservation violated: %.6e", max_err))
    mats$max_err <- max_err
    for (t in 1:13) {
      mats$cf[, t] <- (M1[b_sel, t] + scx_all[b_sel] * icidt_m[, t]) / pop_s[t]
      mats$true[, t] <- (icx_m[, t] + icidt_m[, t]) / pop_s[t]
      mats$qcx[, t] <- icx_m[, t] / (icx_m[, t] + icidt_m[, t])
    }
    mats
  }

  for (g in 1:G) lpj[g] <- compute_cell(g, FALSE)
  mxg <- max(lpj, na.rm = TRUE)
  wg <- exp(lpj - mxg)
  wg[!is.finite(wg)] <- 0
  wg <- wg / sum(wg)
  counts <- rmultinom(1, n_post_draws, wg)[, 1]

  cf_m <- matrix(NA_real_, 0, 13); true_m <- matrix(NA_real_, 0, 13); ffp_m <- matrix(NA_real_, 0, 13)
  sr_m <- matrix(NA_real_, 0, 13); qcx_m <- matrix(NA_real_, 0, 13); rc_m <- matrix(NA_real_, 0, 13)
  f0_v <- numeric(0); f1_v <- numeric(0); scx_v <- numeric(0); max_err <- 0
  for (g in which(counts > 0)) {
    r <- compute_cell(g, TRUE, counts[g])
    if (is.null(r)) next
    max_err <- max(max_err, r$max_err)
    cf_m <- rbind(cf_m, r$cf); true_m <- rbind(true_m, r$true); ffp_m <- rbind(ffp_m, r$ffp)
    sr_m <- rbind(sr_m, r$sr); qcx_m <- rbind(qcx_m, r$qcx); rc_m <- rbind(rc_m, r$rc)
    f0_v <- c(f0_v, r$f0); f1_v <- c(f1_v, r$f1); scx_v <- c(scx_v, r$scx)
  }

  cagr_draws <- function(mat, y0, y1) ((mat[, y1 - 2011] / mat[, y0 - 2011])^(1 / (y1 - y0)) - 1) * 100
  qst <- function(x) as.numeric(quantile(x, c(0.025, 0.5, 0.975), na.rm = TRUE))

  c12_19 <- cagr_draws(cf_m, 2012, 2019)
  c12_23 <- cagr_draws(cf_m, 2012, 2023)
  obs_rate_vec <- (colSums(p_in$n_cx[, 1:12], na.rm = TRUE) + colSums(p_in$n_u[, 1:12], na.rm = TRUE)) / colSums(p_in$pop_st[, 1:12], na.rm = TRUE) * 1e5
  obs_c_rate_vec <- colSums(p_in$n_cx[, 1:12], na.rm = TRUE) / colSums(p_in$pop_st[, 1:12], na.rm = TRUE) * 1e5
  obs_cagr_12_19 <- ((obs_rate_vec[8] / obs_rate_vec[1])^(1 / 7) - 1) * 100
  obs_c_cagr_12_19 <- ((obs_c_rate_vec[8] / obs_c_rate_vec[1])^(1 / 7) - 1) * 100

  out <- list(
    n_draws = nrow(cf_m), grid_pts_used = sum(wg > 1e-6), max_conservation_error = max_err,
    f0 = qst(f0_v), f1 = qst(f1_v), scx_up = qst(scx_v),
    cagr_cf_2012_2019 = qst(c12_19), cagr_cf_2012_2023 = qst(c12_23),
    cagr_obs_all_2012_2019 = obs_cagr_12_19, cagr_obs_cx_2012_2019 = obs_c_cagr_12_19,
    p_cf_lt_0 = mean(c12_19 < 0), p_cf_le_m2p8 = mean(c12_19 <= -2.8),
    sr_diff_19_12 = qst(sr_m[, 8] - sr_m[, 1]), p_sr_inc = mean(sr_m[, 8] > sr_m[, 1]),
    ffp_diff_19_12 = qst(ffp_m[, 8] - ffp_m[, 1]), p_ffp_inc = mean(ffp_m[, 8] > ffp_m[, 1]),
    cf_rates = lapply(1:13, function(t) qst(cf_m[, t])),
    true_rates = lapply(1:13, function(t) qst(true_m[, t])),
    ffp = lapply(1:13, function(t) qst(ffp_m[, t])),
    sr = lapply(1:13, function(t) qst(sr_m[, t])),
    qcx = lapply(1:13, function(t) qst(qcx_m[, t])),
    rc = lapply(1:13, function(t) qst(rc_m[, t])),
    obs_all_rates = obs_rate_vec,
    cf_mat = cf_m, true_mat = true_m, ffp_mat = ffp_m, sr_mat = sr_m, qcx_mat = qcx_m, cagr_vec = c12_19, cagr_23_vec = c12_23
  )
  for (nm in c("cf_rates", "true_rates", "ffp", "sr", "qcx", "rc")) names(out[[nm]]) <- as.character(2012:2024)
  out
}

crps_ensemble <- function(y, draws) {

  m <- mean(abs(draws - y))
  s <- sort(draws)
  n <- length(s)
  w <- 2 * (1:n) - n - 1
  m - (sum(w * s) / (n * n))
}

summarize_pred <- function(obs, pred_draws) {

  crps <- numeric(length(obs)); cover <- logical(length(obs)); ae <- numeric(length(obs)); se <- numeric(length(obs)); z <- numeric(length(obs))
  for (i in seq_along(obs)) {
    d <- pred_draws[i, ]
    crps[i] <- crps_ensemble(obs[i], d)
    cover[i] <- (obs[i] >= quantile(d, 0.025)) && (obs[i] <= quantile(d, 0.975))
    ae[i] <- abs(mean(d) - obs[i])
    se[i] <- (mean(d) - obs[i])^2
    z[i] <- (obs[i] - mean(d)) / sd(d)
  }
  list(crps = mean(crps), mae = mean(ae), rmse = sqrt(mean(se)), cover95 = mean(cover), mean_z = mean(z), crps_vec = crps)
}

boot_delta_crps <- function(crps_a, crps_b, n_boot = 10000, seed = 20261225) {

  set.seed(seed)
  d <- crps_b - crps_a
  n <- length(d)
  idx <- matrix(sample.int(n, n * n_boot, replace = TRUE), nrow = n_boot)
  bm <- rowMeans(matrix(d[as.vector(idx)], nrow = n_boot, ncol = n))
  c(mean_delta = mean(d), lo95 = unname(quantile(bm, 0.025)), hi95 = unname(quantile(bm, 0.975)), p_value = 2 * min(mean(bm <= 0), mean(bm >= 0)))
}
