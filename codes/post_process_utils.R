################################################################################
# Memory-light post-processing for the conditional-copula BART fits
#
# summarise_fit() turns ONE fitted replicate (a list with $trees, $df_res, ...,
# as returned by multichain_MCMC_copula, two_step_MCMC_copula or
# multichain_MCMC_copula_joint) into a small summary (~1-3 MB instead of the
# hundreds of MB taken by the stored trees). Everything needed for the tables,
# the tau(x) plots, the trace plots and the MCMC diagnostics is kept:
#
#   $metrics   RMSE, CI length, CI coverage (per chain as in the paper, and pooled), time
#   $curve     per observation: x, true tau, posterior mean and 95% interval of tau(x)
#   $chain_curve  per chain posterior mean / 2.5% / 97.5% of tau(x)  (n x n.chain arrays)
#   $traces    copula log-likelihood, number of leaves, depth, acceptance (all iterations)
#   $probe     tau(x) draws at three representative x values (all iterations)
#   $diag      ESS and split-Rhat for the probe tau values and the log-likelihood
#   $tau_draws thinned post-burn-in draws of tau(x_i)   (for any later plot)
#   $extra     two-step: estimated margins and U;  joint: sigma traces, margin log-lik, mu
#
# Requires MCMC_BART_copula.R, import_functions.R and MCMC_BART_copula_margins.R.
################################################################################

library(coda)

# split-Rhat (Gelman et al., BDA3; Vehtari et al., 2021 without rank-normalisation)
# draws: iterations x chains matrix
split_rhat <- function(draws){
  draws <- as.matrix(draws)
  n <- nrow(draws) %/% 2
  if(n < 2) return(NA_real_)
  sp <- cbind(draws[1:n, , drop = FALSE], draws[(n + 1):(2 * n), , drop = FALSE])
  m <- ncol(sp)
  chain_mean <- colMeans(sp)
  B <- n * var(chain_mean)
  W <- mean(apply(sp, 2, var))
  if(!is.finite(W) || W == 0) return(NA_real_)
  sqrt(((n - 1) / n * W + B / n) / W)
}

ess_mc <- function(draws){
  draws <- as.matrix(draws)
  if(all(apply(draws, 2, function(z) var(z) == 0))) return(NA_real_)
  sum(coda::effectiveSize(coda::mcmc.list(lapply(seq_len(ncol(draws)), function(j) coda::mcmc(draws[, j])))))
}

# copula log-likelihood of one sum-of-trees value vector
cop_loglik_vec <- function(eta, U1, U2, cop_ll) cop_ll(eta, U1, U2)

# pointwise copula log-density log c(u_i, v_i | theta(x_i)), theta = link(eta)
cop_logpdf_pw <- function(eta, u, v, cop_type){
  out <- tryCatch(switch(cop_type,
                         gauss   = log(BiCopPDF(u, v, 1, link_gauss(eta))),
                         t       = log(BiCopPDF(u, v, 2, link_t(eta), par2 = 3)),
                         clayton = log(BiCopPDF(u, v, 3, link_clayton(eta))),
                         gumbel  = log(BiCopPDF(u, v, 4, link_gumbel(eta))),
                         frank   = log(BiCopPDF(u, v, 5, link_frank(eta)))),
                  error = function(e) rep(-Inf, length(u)))
  out
}

# WAIC from a draws x observations matrix of pointwise log-likelihoods
waic_from_ll <- function(ll){
  ll <- ll[apply(ll, 1, function(r) all(is.finite(r))), , drop = FALSE]
  if(nrow(ll) < 2) return(c(waic = NA, elpd_waic = NA, lppd = NA, p_waic = NA))
  mx <- apply(ll, 2, max)
  lppd <- sum(mx + log(colMeans(exp(sweep(ll, 2, mx)))))
  p_waic <- sum(apply(ll, 2, var))
  c(waic = -2 * (lppd - p_waic), elpd_waic = lppd - p_waic, lppd = lppd, p_waic = p_waic)
}

#   fit       : one replicate
#   X         : normalised covariate matrix used for the copula (n x p)
#   tau_true  : true conditional Kendall's tau at the observations (length n)
#   cop_type  : "gauss", "t", "clayton", "gumbel", "frank"
#   n.iter, n.chain, n.discard : as used in the run (fit$trees has n.chain * n.iter entries)
#   U1, U2    : pseudo-observations the copula was fitted to (naive: pobs(Y)).
#               Taken from the fit for two-step (fit$U1) and joint (fit$loglik).
#   thin_store: keep every thin_store-th post-burn-in draw of tau(x_i)
#   Y1, Y2    : responses; needed only for the WAIC of the joint model
#
# WAIC ($waic) uses the thinned post-burn-in draws. For naive / two-step it is
# based on the copula log-density at the fixed pseudo-observations, so it compares
# copula families fitted to the same U. For the joint model it uses the full
# pointwise log-likelihood (copula + both Gaussian margins).
summarise_fit <- function(fit, X, tau_true, cop_type, n.iter, n.chain, n.discard,
                          U1 = NULL, U2 = NULL, thin_store = 5,
                          probe_q = c(0.25, 0.5, 0.75), Y1 = NULL, Y2 = NULL){
  X <- prep_X(X)
  n <- nrow(X)
  tau_true <- as.numeric(tau_true)
  cop_ll <- get_cop_loglik_fun(cop_type)
  if(is.null(U1) && !is.null(fit$U1)){ U1 <- fit$U1; U2 <- fit$U2 }
  joint <- !is.null(fit$loglik)
  
  n.tree <- length(fit$trees[[1]])
  keep_idx <- (n.discard + 1):n.iter
  store_idx <- keep_idx[seq(1, length(keep_idx), by = thin_store)]
  probe_obs <- vapply(probe_q, function(q) which.min(abs(X[, 1] - quantile(X[, 1], q))), 1L)
  
  # outputs
  loglik <- matrix(NA_real_, n.iter, n.chain)
  probe <- array(NA_real_, c(n.iter, n.chain, length(probe_obs)))
  nterm <- depth <- acc <- array(NA_integer_, c(n.iter, n.chain, n.tree))
  ch_mean <- ch_lo <- ch_hi <- matrix(NA_real_, n, n.chain)
  tau_draws <- array(NA_real_, c(length(store_idx), n.chain, n))
  do_waic <- (!joint && !is.null(U1)) || (joint && !is.null(Y1) && !is.null(fit$mu1))
  ll_pw <- if(do_waic) matrix(NA_real_, length(store_idx) * n.chain, n) else NULL
  row_pw <- 0
  pooled_sum <- numeric(n); pooled_list <- vector("list", n.chain)
  
  for(ch in seq_len(n.chain)){
    off <- (ch - 1) * n.iter
    # one chain at a time: n.iter x n matrix of tau draws (a few MB)
    tau_ch <- matrix(NA_real_, n.iter, n)
    for(it in seq_len(n.iter)){
      tl <- fit$trees[[off + it]]
      eta <- BART_calculate_pred(tl, X)
      tau_ch[it, ] <- eta_to_tau(eta, cop_type)
      if(!joint && !is.null(U1)) loglik[it, ch] <- cop_ll(eta, U1, U2)
      if(do_waic && it %in% store_idx){
        row_pw <- row_pw + 1
        if(!joint){
          ll_pw[row_pw, ] <- cop_logpdf_pw(eta, U1, U2, cop_type)
        } else {
          r <- off + it
          s1 <- fit$sigma[r, 1]; s2 <- fit$sigma[r, 2]
          u1 <- clamp_u(pnorm((Y1 - fit$mu1[r, ]) / s1))
          u2 <- clamp_u(pnorm((Y2 - fit$mu2[r, ]) / s2))
          ll_pw[row_pw, ] <- cop_logpdf_pw(eta, u1, u2, cop_type) +
            dnorm(Y1, fit$mu1[r, ], s1, log = TRUE) + dnorm(Y2, fit$mu2[r, ], s2, log = TRUE)
        }
      }
      nterm[it, ch, ] <- vapply(tl, get_num_terminal_nodes, 0)
      depth[it, ch, ] <- vapply(tl, get_depth, 0)
      dr <- fit$df_res[[off + it]]
      if(!is.null(dr)) acc[it, ch, ] <- vapply(dr, function(d) as.integer(as.logical(d$acceptance)), 0L)
    }
    if(joint) loglik[, ch] <- fit$loglik[off + seq_len(n.iter), "copula"]
    probe[, ch, ] <- tau_ch[, probe_obs, drop = FALSE]
    post <- tau_ch[keep_idx, , drop = FALSE]
    ch_mean[, ch] <- colMeans(post)
    ch_lo[, ch] <- apply(post, 2, quantile, 0.025)
    ch_hi[, ch] <- apply(post, 2, quantile, 0.975)
    tau_draws[, ch, ] <- tau_ch[store_idx, , drop = FALSE]
    pooled_list[[ch]] <- post
    rm(tau_ch, post)
  }
  pooled <- do.call(rbind, pooled_list); rm(pooled_list)
  curve <- data.frame(x = X[, 1], tau_true = tau_true,
                      tau_mean = colMeans(pooled),
                      tau_q025 = apply(pooled, 2, quantile, 0.025),
                      tau_q975 = apply(pooled, 2, quantile, 0.975))
  rm(pooled)
  
  # metrics: per chain then averaged over chains (paper, Section 5) and pooled
  rmse_ch <- sqrt(colMeans((ch_mean - tau_true)^2))
  len_ch  <- colMeans(ch_hi - ch_lo)
  cov_ch  <- colMeans((tau_true >= ch_lo) & (tau_true <= ch_hi))
  tm <- fit$time
  metrics <- c(RMSE = mean(rmse_ch), CI_length = mean(len_ch), CI_cov = mean(cov_ch),
               RMSE_pooled = sqrt(mean((curve$tau_mean - tau_true)^2)),
               CI_length_pooled = mean(curve$tau_q975 - curve$tau_q025),
               CI_cov_pooled = mean(tau_true >= curve$tau_q025 & tau_true <= curve$tau_q975),
               mean_nterm = mean(nterm[keep_idx, , ], na.rm = TRUE),
               mean_depth = mean(depth[keep_idx, , ], na.rm = TRUE),
               acc_rate = mean(acc[keep_idx, , ], na.rm = TRUE),
               time_sec = if(is.null(tm)) NA_real_ else unname(tm[length(tm)]))
  
  # diagnostics on post-burn-in draws
  diag <- data.frame(
    quantity = c(paste0("tau(x=", round(X[probe_obs, 1], 2), ")"), "copula loglik"),
    ess = c(apply(probe[keep_idx, , , drop = FALSE], 3, ess_mc), ess_mc(loglik[keep_idx, , drop = FALSE])),
    rhat = c(apply(probe[keep_idx, , , drop = FALSE], 3, split_rhat), split_rhat(loglik[keep_idx, , drop = FALSE])))
  
  # method-specific extras (small)
  extra <- NULL
  if(!is.null(fit$margins)) extra <- list(margins = fit$margins)
  if(joint){
    extra <- list(sigma = fit$sigma,
                  loglik_margins = fit$loglik[, c("margin1", "margin2")],
                  mu1_mean = colMeans(fit$mu1[unlist(lapply(seq_len(n.chain), function(c) (c - 1) * n.iter + keep_idx)), , drop = FALSE]),
                  mu2_mean = colMeans(fit$mu2[unlist(lapply(seq_len(n.chain), function(c) (c - 1) * n.iter + keep_idx)), , drop = FALSE]))
  }
  
  waic <- if(do_waic) waic_from_ll(ll_pw) else c(waic = NA, elpd_waic = NA, lppd = NA, p_waic = NA)
  rm(ll_pw)
  
  list(metrics = metrics, waic = waic, curve = curve,
       chain_curve = list(mean = ch_mean, q025 = ch_lo, q975 = ch_hi),
       traces = list(loglik = loglik, nterm = nterm, depth = depth, acc = acc),
       probe = list(obs = probe_obs, x = X[probe_obs, 1], tau_true = tau_true[probe_obs], draws = probe),
       diag = diag,
       tau_draws = list(iter = store_idx, draws = tau_draws),
       extra = extra,
       settings = list(cop_type = cop_type, n.iter = n.iter, n.chain = n.chain,
                       n.discard = n.discard, n.tree = n.tree, thin_store = thin_store))
}

################################################################################
# MCMC diagnostics recomputed from a stored summary (no refitting needed)
#
# Single-quantity diagnostics (diag_one), on the post-burn-in draws:
#   rhat_rank    rank-normalised split-Rhat, max of bulk and folded
#                (Vehtari et al., 2021, Bayesian Analysis); threshold 1.01
#   rhat_split   basic split-Rhat (no rank-normalisation)
#   psrf         classic Gelman-Rubin PSRF (coda::gelman.diag), threshold 1.1
#   ess_bulk     bulk ESS on rank-normalised split chains (Vehtari et al., 2021)
#   ess_tail     tail ESS: min ESS of I(x <= q05) and I(x <= q95)
#   ess          ESS of the raw draws (same multi-chain estimator, no ranks)
#   ess_pct      ess as % of the post-burn-in draws
#   ess_per_sec  ess / run time
#   ess_rhat     ESS implied by Rhat, m / (rhat_rank^2 - 1)  (Vats & Knudson, 2021);
#                a between-chain view of the same information
#   mcse         sd / sqrt(ess)
#   geweke_z, geweke_fail, acf1, acf10   computed on draws thinned by `thin`
#                (thinning only for these; ESS and Rhat always use all draws)
#
# NOTE: ESS / MCSE / Geweke / acf assume a time-homogeneous Markov chain. Under
# continuing adaptation (A-C-BART) they are approximate; Griffin, Latuszynski &
# Steel (2021, Biometrika) therefore use variances across independent runs
# instead, see griffin_* below.
#
# Uses the 'posterior' package if installed (posterior::rhat, ess_bulk, ess_tail,
# ess_basic), otherwise an implementation of the same formulas.
################################################################################

.has_posterior <- function() requireNamespace("posterior", quietly = TRUE)

.autocov <- function(x){
  N <- length(x); Mt2 <- 2 * stats::nextn(N)
  yc <- c(x - mean(x), rep(0, Mt2 - N))
  f <- stats::fft(yc)
  Re(stats::fft(Conj(f) * f, inverse = TRUE))[1:N] / (N * Mt2)
}

# multi-chain ESS with Geyer's initial monotone sequence (Vehtari et al., 2021)
.ess_chains <- function(sims){
  sims <- as.matrix(sims); n <- nrow(sims); m <- ncol(sims)
  if(n < 4 || any(!is.finite(sims))) return(NA_real_)
  if(all(apply(sims, 2, function(z) var(z) == 0))) return(NA_real_)
  acov <- sapply(seq_len(m), function(j) .autocov(sims[, j]))
  mean_var <- mean(acov[1, ]) * n / (n - 1)
  var_plus <- mean_var * (n - 1) / n + if(m > 1) var(colMeans(sims)) else 0
  rho <- numeric(n)
  t <- 0; rho_even <- 1; rho[1] <- 1
  rho_odd <- 1 - (mean_var - mean(acov[2, ])) / var_plus; rho[2] <- rho_odd
  while(t < n - 5 && !is.nan(rho_even + rho_odd) && (rho_even + rho_odd > 0)){
    t <- t + 2
    rho_even <- 1 - (mean_var - mean(acov[t + 1, ])) / var_plus
    rho_odd  <- 1 - (mean_var - mean(acov[t + 2, ])) / var_plus
    if((rho_even + rho_odd) >= 0){ rho[t + 1] <- rho_even; rho[t + 2] <- rho_odd }
  }
  max_t <- t
  if(rho_even > 0) rho[max_t + 1] <- rho_even
  t <- 0
  while(t <= max_t - 4){
    t <- t + 2
    if(rho[t + 1] + rho[t + 2] > rho[t - 1] + rho[t]){
      rho[t + 1] <- (rho[t - 1] + rho[t]) / 2; rho[t + 2] <- rho[t + 1]
    }
  }
  S <- n * m
  tau <- -rho[1] + 2 * sum(rho[1:max_t]) + rho[max_t + 1]
  S / max(tau, 1 / log10(S))
}

.split <- function(d){
  d <- as.matrix(d); n <- nrow(d) %/% 2
  cbind(d[1:n, , drop = FALSE], d[(nrow(d) - n + 1):nrow(d), , drop = FALSE])
}
.rank_norm <- function(d){
  r <- rank(d, ties.method = "average")
  matrix(qnorm((r - 3/8) / (length(d) - 2 * 3/8 + 1)), nrow = nrow(d))
}
.rhat_basic <- function(sp){
  n <- nrow(sp); W <- mean(apply(sp, 2, var)); B <- n * var(colMeans(sp))
  if(!is.finite(W) || W == 0) return(NA_real_)
  sqrt(((n - 1) / n * W + B / n) / W)
}

rhat_rank <- function(d){
  if(.has_posterior()) return(as.numeric(posterior::rhat(d)))
  d <- as.matrix(d)
  max(.rhat_basic(.split(.rank_norm(d))),
      .rhat_basic(.split(.rank_norm(abs(d - median(d))))))
}
ess_bulk_fn <- function(d){
  if(.has_posterior()) return(as.numeric(posterior::ess_bulk(d)))
  .ess_chains(.split(.rank_norm(as.matrix(d))))
}
ess_tail_fn <- function(d){
  if(.has_posterior()) return(as.numeric(posterior::ess_tail(d)))
  d <- as.matrix(d); q <- quantile(d, c(0.05, 0.95))
  min(.ess_chains(.split((d <= q[1]) * 1)), .ess_chains(.split((d <= q[2]) * 1)))
}
ess_raw_fn <- function(d){
  if(.has_posterior()) return(as.numeric(posterior::ess_basic(d)))
  .ess_chains(.split(as.matrix(d)))
}

diag_one <- function(draws, time_sec = NA_real_, thin = 1){
  draws <- as.matrix(draws)
  draws <- draws[, colSums(is.finite(draws)) == nrow(draws), drop = FALSE]
  na_out <- c(rhat_rank = NA, rhat_split = NA, psrf = NA, ess_bulk = NA, ess_tail = NA,
              ess = NA, ess_pct = NA, ess_per_sec = NA, ess_rhat = NA, mcse = NA,
              geweke_z = NA, geweke_fail = NA, acf1 = NA, acf10 = NA)
  if(ncol(draws) < 2 || nrow(draws) < 20) return(na_out)
  if(all(apply(draws, 2, function(z) var(z) == 0))) return(na_out)   # constant trace
  m <- ncol(draws)
  
  rr <- suppressWarnings(tryCatch(rhat_rank(draws), error = function(e) NA_real_))
  ess <- suppressWarnings(tryCatch(ess_raw_fn(draws), error = function(e) NA_real_))
  ml <- coda::mcmc.list(lapply(seq_len(m), function(j) coda::mcmc(draws[, j])))
  psrf <- tryCatch(unname(coda::gelman.diag(ml, autoburnin = FALSE)$psrf[1, 1]), error = function(e) NA_real_)
  
  th <- draws[seq(1, nrow(draws), by = thin), , drop = FALSE]      # thinned, for Geweke / acf
  gz <- suppressWarnings(sapply(seq_len(m), function(j)
    tryCatch(unname(coda::geweke.diag(coda::mcmc(th[, j]))$z), error = function(e) NA_real_)))
  acfs <- sapply(seq_len(m), function(j){
    a <- tryCatch(acf(th[, j], lag.max = 10, plot = FALSE)$acf, error = function(e) rep(NA, 11))
    c(a[2], a[11])
  })
  c(rhat_rank = rr,
    rhat_split = .rhat_basic(.split(draws)),
    psrf = psrf,
    ess_bulk = suppressWarnings(tryCatch(ess_bulk_fn(draws), error = function(e) NA_real_)),
    ess_tail = suppressWarnings(tryCatch(ess_tail_fn(draws), error = function(e) NA_real_)),
    ess = ess,
    ess_pct = 100 * ess / length(draws),
    ess_per_sec = if(is.finite(time_sec) && time_sec > 0) ess / time_sec else NA_real_,
    ess_rhat = if(is.finite(rr) && rr > 1) m / (rr^2 - 1) else NA_real_,
    mcse = sd(as.vector(draws)) / sqrt(ess),
    geweke_z = mean(abs(gz), na.rm = TRUE),
    geweke_fail = mean(abs(gz) > 1.96, na.rm = TRUE),
    acf1 = mean(acfs[1, ], na.rm = TRUE),
    acf10 = mean(acfs[2, ], na.rm = TRUE))
}

# monitored quantities of one summary, as iterations x chains matrices (post burn-in)
monitored_draws <- function(s, n.discard = s$settings$n.discard){
  n.iter <- s$settings$n.iter; n.chain <- s$settings$n.chain
  keep <- (n.discard + 1):n.iter
  q <- list()
  q[["copula loglik"]] <- s$traces$loglik[keep, , drop = FALSE]
  for(j in seq_along(s$probe$x)) q[[c("tau(x_q25)", "tau(x_q50)", "tau(x_q75)")[j]]] <- s$probe$draws[keep, , j]
  q[["total leaves"]] <- apply(s$traces$nterm[keep, , , drop = FALSE], c(1, 2), sum)
  q[["total depth"]]  <- apply(s$traces$depth[keep, , , drop = FALSE], c(1, 2), sum)
  if(!is.null(s$extra$sigma)){
    to_mat <- function(v) sapply(seq_len(n.chain), function(c) v[(c - 1) * n.iter + keep])
    q[["sigma1"]] <- to_mat(s$extra$sigma[, 1]); q[["sigma2"]] <- to_mat(s$extra$sigma[, 2])
    q[["margin1 loglik"]] <- to_mat(s$extra$loglik_margins[, 1])
    q[["margin2 loglik"]] <- to_mat(s$extra$loglik_margins[, 2])
  }
  q
}

diag_from_summary <- function(s, n.discard = s$settings$n.discard, thin = 1){
  q <- monitored_draws(s, n.discard)
  tm <- unname(s$metrics["time_sec"])
  out <- t(sapply(q, diag_one, time_sec = tm, thin = thin))
  data.frame(quantity = names(q), out, row.names = NULL)
}

################################################################################
# Griffin, Latuszynski & Steel (2021, Biometrika 108(1):53-69) style efficiency:
# variance across INDEPENDENT runs instead of autocorrelation (valid for adaptive
# chains). Here the independent runs are the n.chain chains of one dataset.
#
# griffin_from_summary(): per quantity f
#   s2      variance of the n.chain chain means of f            (across-run variance)
#   sigma2  posterior variance of f (pooled within-chain)
#   ess_bc  n.chain * sigma2 / s2                               (between-chain ESS)
# for tau(x_i) at every observation (chain means from all post-burn-in draws,
# sigma2 from the stored thinned draws), and for the monitored scalar quantities.
#
# Relative efficiency of A vs B on the SAME dataset (Griffin et al.'s r_{A,B}):
#   r = (s2_B * t_B) / (s2_A * t_A)        r > 1  =>  A more efficient per second
# computed per observation and summarised by the median over observations.
################################################################################
griffin_from_summary <- function(s, n.discard = s$settings$n.discard){
  m <- s$settings$n.chain
  # tau(x_i): chain means (all post-burn-in draws) and pooled within-chain variance
  cm <- s$chain_curve$mean                                   # n x m
  s2_tau <- apply(cm, 1, var)
  td <- s$tau_draws$draws                                    # draws x m x n
  sig2_tau <- apply(td, 3, function(z) mean(apply(z, 2, var)))
  # scalar quantities from the full traces
  q <- monitored_draws(s, n.discard)
  s2_q <- sapply(q, function(d) var(colMeans(d)))
  sig2_q <- sapply(q, function(d) mean(apply(d, 2, var)))
  list(m = m, time = unname(s$metrics["time_sec"]),
       s2_tau = s2_tau, sig2_tau = sig2_tau,
       ess_bc_tau = m * sig2_tau / s2_tau,
       s2_q = s2_q, sig2_q = sig2_q, ess_bc_q = m * sig2_q / s2_q)
}

griffin_ratio <- function(gA, gB){
  rt <- (gB$s2_tau * gB$time) / (gA$s2_tau * gA$time)
  rq <- (gB$s2_q * gB$time) / (gA$s2_q * gA$time)
  rt <- rt[is.finite(rt) & rt > 0]
  c(r_tau_median = if(length(rt)) median(rt) else NA_real_,
    log_r_tau_median = if(length(rt)) median(log(rt)) else NA_real_,
    r_loglik = unname(rq["copula loglik"]),
    r_leaves = unname(rq["total leaves"]))
}

# expected squared jumping distance of tau(x): lag 1 at the probe points
# (all iterations stored) and lag thin_store over the whole curve (thinned draws)
esjd_from_summary <- function(s, n.discard = s$settings$n.discard){
  keep <- (n.discard + 1):s$settings$n.iter
  pr <- s$probe$draws[keep, , , drop = FALSE]
  esjd1 <- mean(apply(pr, c(2, 3), function(z) mean(diff(z)^2)))
  td <- s$tau_draws$draws
  esjd_curve <- mean(apply(td, 2, function(z) mean(rowMeans(diff(z)^2))))
  c(esjd_probe_lag1 = esjd1, esjd_curve_lagthin = esjd_curve)
}

################################################################################
# CLT-based Monte Carlo error and empirical checks of the CLT
#
# Lag-window (kernel) estimator of the asymptotic variance, the class analysed for
# adaptive chains by Atchade (2011, Ann. Statist. 39, 990-1011):
#   sigma2_hat = sum_{|k| < b} w(k/b) gamma_hat(k)
# default: Tukey-Hanning window w(u) = (1 + cos(pi u))/2, bandwidth b = 2 floor(n^(1/2)).
# (In AR(1) checks with n = 1500 this underestimates sigma^2 by about 5-10%, less than
# Bartlett with b = n^(1/2); so var(z) slightly above 1 is expected even for a valid
# CLT -- compare adaptive with non-adaptive chains, which share this bias.)
# kernel MCSE of the chain mean = sqrt(sigma2_hat / n).
#
# clt_from_summary(): per monitored quantity (post burn-in, per chain)
#   ess_kern    m * n * var_post / mean_c(sigma2_c)        (kernel ESS, all chains)
#   rel_mcse    MCSE of the pooled mean / posterior sd      (fixed-width criterion,
#               Jones et al. 2006: rel_mcse <= 0.05 <=> ess_kern >= 400)
#   z12, z34    (mean_1 - mean_2) / sqrt(MCSE_1^2 + MCSE_2^2), same for chains 3, 4:
#               approximately N(0,1) if the CLT holds AND the variance estimate is right
#   sqrt2       mean over chains of MCSE(first half) / MCSE(full chain); approx sqrt(2)
#   plateau     b * var(batch means) for batch sizes `bsizes`, divided by the value
#               at the largest batch size; flat (approx 1) if the asymptotic variance exists
# and the multivariate ESS (Vats, Flegal & Jones 2019, Biometrika) of the three
# tau(x) probe values jointly, with its minimum-ESS target.
################################################################################

lagwin_var <- function(x, b = 2 * floor(sqrt(length(x))), window = c("tukey", "bartlett")){
  window <- match.arg(window)
  n <- length(x); b <- max(2, min(b, n - 1))
  g <- .autocov(x)[1:b]                               # gamma_hat(0..b-1), divisor n
  u <- (1:(b - 1)) / b
  w <- if(window == "tukey") 0.5 * (1 + cos(pi * u)) else 1 - u
  g[1] + 2 * sum(w * g[-1])
}
bartlett_var <- function(x, b = floor(sqrt(length(x)))) lagwin_var(x, b, "bartlett")

batch_plateau <- function(x, bsizes){
  v <- sapply(bsizes, function(b){
    nb <- floor(length(x) / b); if(nb < 5) return(NA_real_)
    bm <- colMeans(matrix(x[1:(nb * b)], nrow = b))
    b * var(bm)
  })
  ok <- which(is.finite(v))
  if(length(ok) == 0) return(v)
  v / v[max(ok)]                         # normalised to the largest usable batch size
}

# multivariate lag-window (Bartlett) asymptotic covariance and multivariate ESS
mess_bartlett <- function(arr){            # arr: iterations x chains x p  (Tukey-Hanning window)
  n <- dim(arr)[1]; m <- dim(arr)[2]; p <- dim(arr)[3]; b <- 2 * floor(sqrt(n))
  Sig <- matrix(0, p, p)
  for(c in seq_len(m)){
    y <- scale(arr[, c, , drop = TRUE], scale = FALSE)
    S <- crossprod(y) / n
    for(k in 1:(b - 1)){
      Gk <- crossprod(y[(k + 1):n, , drop = FALSE], y[1:(n - k), , drop = FALSE]) / n
      S <- S + 0.5 * (1 + cos(pi * k / b)) * (Gk + t(Gk))
    }
    Sig <- Sig + S / m
  }
  Lam <- cov(apply(arr, 3, c))
  dl <- determinant(Lam)$modulus; ds <- determinant(Sig)$modulus
  if(!is.finite(dl) || !is.finite(ds)) return(NA_real_)
  as.numeric(n * m * exp((dl - ds) / p))
}
min_ess <- function(p, alpha = 0.05, eps = 0.05)      # Vats, Flegal & Jones (2019), eq. (11)
  2^(2 / p) * pi / (p * gamma(p / 2))^(2 / p) * qchisq(1 - alpha, p) / eps^2

clt_one <- function(d, bsizes = c(5, 10, 25, 50, 100, 150)){
  d <- as.matrix(d); n <- nrow(d); m <- ncol(d)
  na <- c(acf1_full = NA, ess_kern = NA, rel_mcse = NA, z12 = NA, z34 = NA, sqrt2 = NA,
          setNames(rep(NA, length(bsizes)), paste0("plateau_b", bsizes)))
  if(m < 2 || any(!is.finite(d)) || all(apply(d, 2, var) == 0)) return(na)
  s2 <- apply(d, 2, lagwin_var)
  mc <- sqrt(pmax(s2, 0) / n)
  mu <- colMeans(d)
  vpost <- var(as.vector(d))
  z <- function(i, j) if(m >= j) (mu[i] - mu[j]) / sqrt(mc[i]^2 + mc[j]^2) else NA_real_
  h <- floor(n / 2)
  half <- sapply(seq_len(m), function(c) sqrt(max(lagwin_var(d[1:h, c]), 0) / h))
  pl <- rowMeans(sapply(seq_len(m), function(c) batch_plateau(d[, c], bsizes)), na.rm = TRUE)
  c(acf1_full = suppressWarnings(mean(apply(d, 2, function(z) cor(z[-1], z[-n])), na.rm = TRUE)),
    ess_kern = m * n * vpost / mean(s2),
    rel_mcse = sqrt(mean(s2) / (m * n)) / sqrt(vpost),
    z12 = unname(z(1, 2)), z34 = unname(z(3, 4)),
    sqrt2 = mean(half / mc),
    setNames(pl, paste0("plateau_b", bsizes)))
}

clt_from_summary <- function(s, n.discard = s$settings$n.discard){
  q <- monitored_draws(s, n.discard)
  out <- t(sapply(q, clt_one))
  keep <- (n.discard + 1):s$settings$n.iter
  me <- tryCatch(mess_bartlett(s$probe$draws[keep, , , drop = FALSE]), error = function(e) NA_real_)
  list(table = data.frame(quantity = names(q), out, row.names = NULL),
       mess_tau = me, min_ess_tau = min_ess(dim(s$probe$draws)[3]))
}

# reference distribution for the z-check: the same statistic for independent AR(1)
# chains (a geometrically ergodic Markov chain, CLT holds) with the same lag-1
# autocorrelation and length. Gives the var(z) and |z| > 1.96 rate to expect from
# the finite-sample bias of the variance estimator alone.
z_reference <- function(phi, n, m = 4, nsim = 200){
  phi <- min(max(phi, 0), 0.99)
  ar <- function(){ x <- numeric(n); x[1] <- rnorm(1) / sqrt(1 - phi^2)
  for(t in 2:n) x[t] <- phi * x[t - 1] + rnorm(1); x }
  z <- c(replicate(nsim, { o <- clt_one(sapply(seq_len(m), function(j) ar())); o[c("z12", "z34")] }))
  c(var_z_ref = var(z, na.rm = TRUE), share_z_gt_1.96_ref = mean(abs(z) > 1.96, na.rm = TRUE))
}