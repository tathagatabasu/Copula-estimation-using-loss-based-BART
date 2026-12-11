################################################################################
# Post-processing for ex_2_sim_cond_margins.R  (memory-light)
#
# Never holds more than ONE fitted replicate in memory at a time (or one
# combined .Rdata file, if your results were saved in the old combined format):
#
#   1. each replicate is reduced to a small summary (post_process_utils.R) and
#      saved in out_dir/summaries/<configuration>/rep_<k>.rds   (skipped if present)
#   2. the results table is built from the summaries only
#   3. figures are drawn from the summaries only
#
# The settings below must match the ones used in ex_2_sim_cond_margins.R.
################################################################################

library(VineCopula)

source('MCMC_BART_copula.R')
source('import_functions.R')
source('MCMC_BART_copula_margins.R')
source('post_process_utils.R')

################################################################################
# settings (same as the simulation script)
################################################################################
R <- 100
n.chain_par <- 4
n.iter_par <- 3000
n.discard <- 500          # draws discarded for posterior summaries
n.tree_case <- c(1, 5)
init_par    <- "root"          # as in the simulation script
freeze_par  <- NULL            # as in the simulation script

cop_list    <- c("gauss", "t", "clayton", "gumbel")#, "frank")
case_list   <- 2
marg_list   <- 1#:3
adapt_list  <- c(TRUE, FALSE)
method_list <- c("bart2s", "gam2s")#c("naive", "bart2s", "gam2s", "joint")

# misspecified copula family runs (same as in the simulation script)
run_misspec  <- TRUE
misspec_list <- list(c(true = "t",       fit = "gauss"),
                     c(true = "clayton", fit = "gumbel"))

out_dir <- "sim_cond_margins_out"

thin_store <- 5            # keep every 5th post-burn-in draw of tau(x_i) in the summaries
delete_fits_after_summary <- FALSE   # TRUE: delete the heavy fit files once summarised
# where to look for combined .Rdata files (one file with all R replicates).
# They are used first if present; per-replicate files fill any gaps.
rdata_dirs <- c(out_dir, ".")
make_figures <- TRUE                 # quick-look base-R figures (all methods side by side)
make_paper_figures <- TRUE           # paper-style ggplot figures for one replicate (as in Section 5)
fig_rep <- 1                         # replicate used for the paper-style figures
diag_thin <- 5                       # thinning used for Geweke and autocorrelation diagnostics
# (ESS and Rhat always use all post-burn-in draws)
n_boot <- 2000                       # bootstrap resamples (over datasets) for efficiency ratios

################################################################################
# simulated data (tau_true, X, Y) -- loaded, or regenerated exactly
################################################################################
out_dir <- normalizePath(out_dir)
data_file <- file.path(out_dir, "sim_data.Rdata")

if(file.exists(data_file)){
  load(data_file)
} else {
  # re-run the data-generation block of the simulation script (same seed -> same data)
  src <- readLines("ex_2_sim_cond_margins.R")
  from <- grep("^# data generation", src)[1]
  to   <- grep("^# mcmc params", src)[1] - 1
  pdf(NULL); eval(parse(text = src[from:to])); dev.off()
  save(list = c("X_obs", "X_obs.norm", "tau_true_1", "tau_true_2",
                ls(pattern = "^y_(gauss|t|clayton|gumbel|frank)_")), file = data_file)
}

################################################################################
# helpers
################################################################################
# cop = family the data were generated from; fit_cop = family fitted
sim_obj_name <- function(cop, i, m, method, adapt, fit_cop = cop){
  paste0(cop, if(fit_cop != cop) paste0("_fit", fit_cop) else "", "_",
         method, "_mcmc_", i, "_marg_", m, "_tree_", n.tree_case[i], if(adapt) "_adapt" else "",
         if(init_par != "root") paste0("_init", init_par) else "",
         if(!is.null(freeze_par) && adapt) paste0("_freeze", freeze_par) else "")
}
summ_file <- function(obj_name, k) file.path(out_dir, "summaries", obj_name, paste0("rep_", k, ".rds"))
fit_file  <- function(obj_name, k) file.path(out_dir, obj_name, paste0("rep_", k, ".rds"))

summarise_one <- function(fit, cop, i, m, method, k, fit_cop = cop){
  Y <- get(paste0("y_", cop, "_", i, "_m", m))[[k]]
  U1 <- U2 <- NULL
  if(method == "naive"){ U1 <- pobs(Y[, 1]); U2 <- pobs(Y[, 2]) }
  summarise_fit(fit, X = X_obs.norm[[k]], tau_true = get(paste0("tau_true_", i))[[k]][, 1],
                cop_type = fit_cop, n.iter = n.iter_par, n.chain = n.chain_par, n.discard = n.discard,
                U1 = U1, U2 = U2, thin_store = thin_store, Y1 = Y[, 1], Y2 = Y[, 2])
}

# step 1: summaries for one configuration
find_combined <- function(obj){
  f <- file.path(unique(c(out_dir, normalizePath(rdata_dirs, mustWork = FALSE))), paste0(obj, ".Rdata"))
  f <- f[file.exists(f)]
  if(length(f) == 0) NULL else f[1]
}

summarise_config <- function(cop, i, m, method, adapt, fit_cop = cop){
  obj <- sim_obj_name(cop, i, m, method, adapt, fit_cop)
  dir.create(file.path(out_dir, "summaries", obj), recursive = TRUE, showWarnings = FALSE)
  todo <- which(!file.exists(summ_file(obj, 1:R)))
  if(length(todo) == 0){ cat("summaries complete:", obj, "\n"); return(invisible(TRUE)) }
  
  src <- c(rdata = 0, rep_files = 0)
  
  # 1. combined .Rdata (all replicates in one file), if available
  combined <- find_combined(obj)
  if(!is.null(combined)){
    e <- new.env()
    nm <- load(combined, envir = e)
    fits <- e[[nm]]; rm(list = nm, envir = e)            # keep a single reference
    for(k in todo[todo <= length(fits)]){
      if(is.null(fits[[k]])) next
      saveRDS(summarise_one(fits[[k]], cop, i, m, method, k, fit_cop), summ_file(obj, k))
      fits[k] <- list(NULL)                                  # release this replicate
      if(k %% 10 == 0) gc(verbose = FALSE)
      src["rdata"] <- src["rdata"] + 1
    }
    rm(e, fits); gc(verbose = FALSE)
  }
  
  # 2. per-replicate fit files for whatever is still missing
  todo <- which(!file.exists(summ_file(obj, 1:R)))
  for(k in todo[file.exists(fit_file(obj, todo))]){
    fit <- readRDS(fit_file(obj, k))
    saveRDS(summarise_one(fit, cop, i, m, method, k, fit_cop), summ_file(obj, k))
    rm(fit); gc(verbose = FALSE)
    if(delete_fits_after_summary) unlink(fit_file(obj, k))
    src["rep_files"] <- src["rep_files"] + 1
  }
  
  missing <- which(!file.exists(summ_file(obj, 1:R)))
  if(delete_fits_after_summary && !is.null(combined) && length(missing) == 0) unlink(combined)
  
  if(sum(src) == 0 && length(missing) == R){
    cat("no fits found for", obj, "(neither", paste0(obj, ".Rdata"), "nor replicate files;",
        "not run yet? check out_dir / rdata_dirs and the simulation's check_only table)\n")
  } else {
    cat("summarised:", obj, "-", src["rdata"], "from .Rdata,", src["rep_files"], "from replicate files",
        if(length(missing) > 0) paste0("; ", length(missing), " of ", R, " replicates still have no fit") else "",
        "\n")
  }
  invisible(length(missing) == 0)
}

pairs <- data.frame(copula = cop_list, fit = cop_list, stringsAsFactors = FALSE)
if(run_misspec) pairs <- rbind(pairs, data.frame(copula = sapply(misspec_list, `[[`, "true"),
                                                 fit = sapply(misspec_list, `[[`, "fit"),
                                                 stringsAsFactors = FALSE))
grid <- merge(pairs, expand.grid(method = method_list, adapt = adapt_list, marg = marg_list,
                                 case = case_list, stringsAsFactors = FALSE))
grid <- grid[order(grid$copula != grid$fit, match(grid$copula, cop_list), grid$case, grid$marg,
                   !grid$adapt, match(grid$method, method_list)), ]

for(r in seq_len(nrow(grid))){
  with(grid[r, ], summarise_config(copula, case, marg, method, adapt, fit))
}

################################################################################
# step 2: results table (from the summaries only)
################################################################################
# per-replicate metrics and WAIC of one configuration
rep_metrics <- function(cop, i, m, method, adapt, fit_cop = cop){
  obj <- sim_obj_name(cop, i, m, method, adapt, fit_cop)
  ks <- which(file.exists(summ_file(obj, 1:R)))
  if(length(ks) == 0) return(NULL)
  do.call(rbind, lapply(ks, function(k){
    s <- readRDS(summ_file(obj, k))
    w <- if(is.null(s$waic)) c(waic = NA, elpd_waic = NA, lppd = NA, p_waic = NA) else s$waic
    data.frame(rep = k, t(s$metrics), t(w))
  }))
}

read_metrics <- function(cop, i, m, method, adapt, fit_cop = cop){
  met <- rep_metrics(cop, i, m, method, adapt, fit_cop)
  if(is.null(met)) return(NULL)
  data.frame(copula = cop, fit = fit_cop, case = i, marg = m, method = method, adapt = adapt,
             n_rep = nrow(met), t(colMeans(met[, -1], na.rm = TRUE)),
             RMSE_sd = sd(met$RMSE), CI_cov_sd = sd(met$CI_cov),
             row.names = NULL)
}

summary_tab <- do.call(rbind, lapply(seq_len(nrow(grid)), function(r)
  with(grid[r, ], read_metrics(copula, case, marg, method, adapt, fit))))

print(summary_tab[, c("copula", "fit", "case", "marg", "method", "adapt", "n_rep",
                      "RMSE", "CI_length", "CI_cov", "acc_rate", "time_sec")], digits = 3)
write.csv(summary_tab, file.path(out_dir, "cond_margins_summary.csv"), row.names = FALSE)
save(summary_tab, file = file.path(out_dir, "cond_margins_summary.Rdata"))

# MCMC diagnostics, recomputed from the stored traces (post_process_utils.R):
#   rank-normalised split-Rhat (Vehtari et al., 2021), basic split-Rhat, Gelman-Rubin
#   PSRF, bulk / tail / raw ESS, ESS per second, Rhat-implied ESS (Vats & Knudson, 2021),
#   MCSE, Geweke and autocorrelation (on draws thinned by diag_thin).
#   cond_margins_diagnostics_by_rep.csv : one row per replicate and quantity
#   cond_margins_diagnostics.csv        : summary over replicates
#       *_mean / *_median   averages over replicates
#       share_rhat_lt_1.01 / 1.05 / 1.1 share of replicates below each Rhat threshold
#       share_bulk_ge_400  share of replicates with bulk ESS >= 400
grp_cols <- c("copula", "fit", "case", "marg", "method", "adapt", "quantity")

read_diag <- function(cop, i, m, method, adapt, fit_cop = cop){
  obj <- sim_obj_name(cop, i, m, method, adapt, fit_cop)
  ks <- which(file.exists(summ_file(obj, 1:R)))
  if(length(ks) == 0) return(NULL)
  d <- do.call(rbind, lapply(ks, function(k)
    cbind(rep = k, diag_from_summary(readRDS(summ_file(obj, k)), n.discard, thin = diag_thin))))
  cbind(copula = cop, fit = fit_cop, case = i, marg = m, method = method, adapt = adapt, d)
}
diag_rep <- do.call(rbind, lapply(seq_len(nrow(grid)), function(r)
  with(grid[r, ], read_diag(copula, case, marg, method, adapt, fit))))
write.csv(diag_rep, file.path(out_dir, "cond_margins_diagnostics_by_rep.csv"), row.names = FALSE)

agg <- function(x, f) aggregate(x, by = diag_rep[, grp_cols], FUN = f)
diag_tab <- agg(diag_rep[, c("rhat_rank", "rhat_split", "psrf", "ess_bulk", "ess_tail", "ess",
                             "ess_pct", "ess_per_sec", "ess_rhat", "mcse",
                             "geweke_z", "geweke_fail", "acf1", "acf10")],
                function(z) mean(z, na.rm = TRUE))
diag_tab$rhat_rank_median <- agg(diag_rep$rhat_rank, function(z) median(z, na.rm = TRUE))$x
diag_tab$ess_bulk_median  <- agg(diag_rep$ess_bulk,  function(z) median(z, na.rm = TRUE))$x
diag_tab$share_rhat_lt_1.01 <- agg(diag_rep$rhat_rank < 1.01, function(z) mean(z, na.rm = TRUE))$x
diag_tab$share_rhat_lt_1.05 <- agg(diag_rep$rhat_rank < 1.05, function(z) mean(z, na.rm = TRUE))$x
diag_tab$share_rhat_lt_1.1  <- agg(diag_rep$rhat_rank < 1.1,  function(z) mean(z, na.rm = TRUE))$x
diag_tab$share_bulk_ge_400  <- agg(diag_rep$ess_bulk >= 400,  function(z) mean(z, na.rm = TRUE))$x
diag_tab <- diag_tab[order(diag_tab$copula != diag_tab$fit, diag_tab$copula, diag_tab$case,
                           diag_tab$marg, diag_tab$method, !diag_tab$adapt, diag_tab$quantity), ]
cat("\nMCMC diagnostics (over replicates):\n")
print(diag_tab[, c("copula", "fit", "method", "adapt", "quantity", "rhat_rank_median",
                   "share_rhat_lt_1.01", "share_rhat_lt_1.1", "ess_bulk_median", "ess_tail",
                   "ess_rhat", "geweke_fail")], digits = 3, row.names = FALSE)
write.csv(diag_tab, file.path(out_dir, "cond_margins_diagnostics.csv"), row.names = FALSE)
save(diag_tab, diag_rep, file = file.path(out_dir, "cond_margins_diagnostics.Rdata"))

################################################################################
# efficiency without autocorrelation (Griffin, Latuszynski & Steel, 2021)
#   cond_margins_efficiency.csv   per configuration (median over replicates):
#       ess_bc_tau        between-chain ESS of tau(x_i), median over observations
#       ess_bc_loglik     between-chain ESS of the copula log-likelihood
#       ess_bc_tau_per_sec, esjd_probe_lag1, esjd_curve_lagthin
#   cond_margins_adapt_ratio.csv  adaptive vs non-adaptive on the SAME datasets:
#       r = (s2_nonadapt * t_nonadapt) / (s2_adapt * t_adapt)  per observation,
#       median over observations, then geometric mean over datasets with a
#       bootstrap 95% interval (resampling datasets). r > 1: adaptive more efficient.
################################################################################
griffin_cache <- new.env()
get_griffin <- function(obj, k){
  key <- paste(obj, k)
  if(is.null(griffin_cache[[key]])){
    s <- readRDS(summ_file(obj, k))
    griffin_cache[[key]] <- c(griffin_from_summary(s, n.discard), list(esjd = esjd_from_summary(s, n.discard)))
  }
  griffin_cache[[key]]
}

eff_rows <- lapply(seq_len(nrow(grid)), function(r) with(grid[r, ], {
  obj <- sim_obj_name(copula, case, marg, method, adapt, fit)
  ks <- which(file.exists(summ_file(obj, 1:R)))
  if(length(ks) == 0) return(NULL)
  e <- t(sapply(ks, function(k){
    g <- get_griffin(obj, k)
    c(ess_bc_tau = median(g$ess_bc_tau[is.finite(g$ess_bc_tau)]),
      ess_bc_loglik = unname(g$ess_bc_q["copula loglik"]),
      ess_bc_tau_per_sec = median(g$ess_bc_tau[is.finite(g$ess_bc_tau)]) / g$time,
      g$esjd)
  }))
  data.frame(copula = copula, fit = fit, case = case, marg = marg, method = method, adapt = adapt,
             n_rep = length(ks), t(apply(e, 2, median, na.rm = TRUE)), row.names = NULL)
}))
eff_tab <- do.call(rbind, eff_rows)
if(!is.null(eff_tab)){
  cat("\nBetween-chain efficiency (median over replicates):\n")
  print(eff_tab, digits = 3, row.names = FALSE)
  write.csv(eff_tab, file.path(out_dir, "cond_margins_efficiency.csv"), row.names = FALSE)
}

if(all(c(TRUE, FALSE) %in% adapt_list)){
  g2 <- unique(grid[, c("copula", "fit", "case", "marg", "method")])
  ratio_tab <- do.call(rbind, lapply(seq_len(nrow(g2)), function(r) with(g2[r, ], {
    oA <- sim_obj_name(copula, case, marg, method, TRUE, fit)
    oB <- sim_obj_name(copula, case, marg, method, FALSE, fit)
    ks <- which(file.exists(summ_file(oA, 1:R)) & file.exists(summ_file(oB, 1:R)))
    if(length(ks) == 0) return(NULL)
    rr <- t(sapply(ks, function(k) griffin_ratio(get_griffin(oA, k), get_griffin(oB, k))))
    lr <- rr[, "log_r_tau_median"]; lr <- lr[is.finite(lr)]
    boot <- replicate(n_boot, mean(sample(lr, replace = TRUE)))
    data.frame(copula = copula, fit = fit, case = case, marg = marg, method = method,
               n_rep = length(ks),
               r_tau = exp(mean(lr)),
               r_tau_lo = exp(unname(quantile(boot, 0.025))),
               r_tau_hi = exp(unname(quantile(boot, 0.975))),
               share_adapt_better = mean(lr > 0),
               r_loglik = exp(mean(log(rr[, "r_loglik"]), na.rm = TRUE)),
               r_leaves = exp(mean(log(rr[, "r_leaves"][is.finite(log(rr[, "r_leaves"]))]))),
               row.names = NULL)
  })))
  if(!is.null(ratio_tab)){
    cat("\nAdaptive vs non-adaptive, relative time-standardised efficiency (r > 1: adaptive better):\n")
    print(ratio_tab, digits = 3, row.names = FALSE)
    write.csv(ratio_tab, file.path(out_dir, "cond_margins_adapt_ratio.csv"), row.names = FALSE)
  }
}

################################################################################
# CLT-based Monte Carlo error and empirical checks of the CLT
# (post_process_utils.R: clt_from_summary, z_reference)
#   cond_margins_clt_checks.csv, one row per configuration and quantity:
#     ess_kern_median     lag-window (Tukey-Hanning) ESS, Atchade (2011) type estimator
#     rel_mcse_median     MCSE / posterior sd;  share_rel_mcse_le_0.05: fixed-width
#                         criterion of Jones et al. (2006) met (<=> ess_kern >= 400)
#     var_z, share_z_gt_1.96, ks_p   standardised differences of independent chains;
#                         under a CLT with a consistent variance estimate z ~ N(0,1)
#     var_z_ref, share_z_gt_1.96_ref the same statistic for AR(1) chains with the same
#                         lag-1 autocorrelation (what a valid CLT gives at this length)
#     sqrt2_mean          MCSE(first half) / MCSE(full); approx 1.41 under sqrt(n) scaling
#     plateau_b*          batch-means variance curve, normalised to the largest batch
#   cond_margins_mess.csv: multivariate ESS of the three tau(x) values (Vats et al. 2019)
################################################################################
clt_cache <- new.env()
get_clt <- function(obj, k){
  key <- paste(obj, k)
  if(is.null(clt_cache[[key]])) clt_cache[[key]] <- clt_from_summary(readRDS(summ_file(obj, k)), n.discard)
  clt_cache[[key]]
}
clt_rep <- do.call(rbind, lapply(seq_len(nrow(grid)), function(r) with(grid[r, ], {
  obj <- sim_obj_name(copula, case, marg, method, adapt, fit)
  ks <- which(file.exists(summ_file(obj, 1:R)))
  if(length(ks) == 0) return(NULL)
  do.call(rbind, lapply(ks, function(k){
    g <- get_clt(obj, k)
    cbind(copula = copula, fit = fit, case = case, marg = marg, method = method, adapt = adapt,
          rep = k, g$table, mess_tau = g$mess_tau, min_ess_tau = g$min_ess_tau)
  }))
})))

if(!is.null(clt_rep)){
  write.csv(clt_rep, file.path(out_dir, "cond_margins_clt_by_rep.csv"), row.names = FALSE)
  keys <- unique(clt_rep[, grp_cols])
  set.seed(123)
  clt_tab <- do.call(rbind, lapply(seq_len(nrow(keys)), function(r){
    sel <- Reduce(`&`, lapply(grp_cols, function(cc) clt_rep[[cc]] == keys[[cc]][r]))
    d <- clt_rep[sel, ]
    z <- c(d$z12, d$z34); z <- z[is.finite(z)]
    pl <- colMeans(d[, grep("^plateau_b", names(d)), drop = FALSE], na.rm = TRUE)
    ref <- z_reference(mean(d$acf1_full, na.rm = TRUE), n.iter_par - n.discard, n.chain_par, nsim = 100)
    data.frame(keys[r, , drop = FALSE], n_rep = nrow(d),
               acf1 = mean(d$acf1_full, na.rm = TRUE),
               ess_kern_median = median(d$ess_kern, na.rm = TRUE),
               rel_mcse_median = median(d$rel_mcse, na.rm = TRUE),
               share_rel_mcse_le_0.05 = mean(d$rel_mcse <= 0.05, na.rm = TRUE),
               var_z = var(z), share_z_gt_1.96 = mean(abs(z) > 1.96),
               ks_p = if(length(z) > 5) suppressWarnings(ks.test(z, "pnorm")$p.value) else NA,
               t(ref),
               sqrt2_mean = mean(d$sqrt2, na.rm = TRUE),
               t(pl), row.names = NULL)
  }))
  clt_tab <- clt_tab[order(clt_tab$copula != clt_tab$fit, clt_tab$copula, clt_tab$case,
                           clt_tab$marg, clt_tab$method, !clt_tab$adapt, clt_tab$quantity), ]
  cat("\nCLT checks (z ~ N(0,1) under a CLT; compare var_z with var_z_ref):\n")
  print(clt_tab[, c("copula", "fit", "method", "adapt", "quantity", "ess_kern_median",
                    "share_rel_mcse_le_0.05", "var_z", "var_z_ref", "share_z_gt_1.96",
                    "share_z_gt_1.96_ref", "sqrt2_mean")], digits = 3, row.names = FALSE)
  write.csv(clt_tab, file.path(out_dir, "cond_margins_clt_checks.csv"), row.names = FALSE)
  
  mess_tab <- aggregate(cbind(mess_tau, min_ess_tau) ~ copula + fit + case + marg + method + adapt,
                        data = unique(clt_rep[, c("copula", "fit", "case", "marg", "method", "adapt",
                                                  "rep", "mess_tau", "min_ess_tau")]),
                        FUN = function(z) median(z, na.rm = TRUE))
  write.csv(mess_tab, file.path(out_dir, "cond_margins_mess.csv"), row.names = FALSE)
  
  if(make_figures){
    dir.create(file.path(out_dir, "figures"), showWarnings = FALSE)
    for(qq in c("copula loglik", "tau(x_q50)")){
      d <- clt_rep[clt_rep$quantity == qq, ]
      if(nrow(d) == 0) next
      cfgs <- unique(d[, c("copula", "fit", "method")])
      pdf(file.path(out_dir, "figures", paste0("clt_qq_", gsub("[^a-z0-9]", "", qq), ".pdf")),
          width = 3 * nrow(cfgs), height = 3.2)
      par(mfrow = c(1, nrow(cfgs)), mar = c(4, 4, 2, 1))
      for(r in seq_len(nrow(cfgs))){
        dd <- d[d$copula == cfgs$copula[r] & d$fit == cfgs$fit[r] & d$method == cfgs$method[r], ]
        za <- c(dd$z12[dd$adapt], dd$z34[dd$adapt]); zn <- c(dd$z12[!dd$adapt], dd$z34[!dd$adapt])
        lim <- range(c(za, zn, -4, 4), na.rm = TRUE)
        qa <- qqnorm(za, plot.it = FALSE)
        plot(qa, xlim = c(-4, 4), ylim = lim, pch = 16, cex = 0.5, col = "#1b9e77",
             xlab = "N(0,1) quantiles", ylab = "z", main = paste(cfgs$copula[r], cfgs$fit[r], cfgs$method[r]))
        if(length(zn)) points(qqnorm(zn, plot.it = FALSE), pch = 1, cex = 0.5, col = "#d95f02")
        abline(0, 1, lty = 2)
        legend("topleft", c("adaptive", "non-adaptive"), col = c("#1b9e77", "#d95f02"), pch = c(16, 1), bty = "n", cex = 0.7)
      }
      dev.off()
    }
  }
}

# figure: Rhat (rank-normalised) across replicates, adaptive vs non-adaptive
if(make_figures){
  dir.create(file.path(out_dir, "figures"), showWarnings = FALSE)
  for(qq in c("copula loglik", "tau(x_q50)")){
    d <- diag_rep[diag_rep$quantity == qq, ]
    if(nrow(d) == 0) next
    d$lab <- paste(d$copula, if(any(d$fit != d$copula)) paste0("/", d$fit) else "", d$method,
                   ifelse(d$adapt, "A", "N"), sep = " ")
    pdf(file.path(out_dir, "figures", paste0("rhat_by_config_", gsub("[^a-z0-9]", "", qq), ".pdf")),
        width = max(6, 0.45 * length(unique(d$lab))), height = 4.5)
    par(mar = c(9, 4, 2, 1))
    boxplot(rhat_rank ~ lab, data = d, las = 2, xlab = "", ylab = "rank-normalised split-Rhat",
            main = paste("Rhat across replicates:", qq), log = "y")
    abline(h = c(1.01, 1.1), lty = 2, col = c("red", "grey40"))
    dev.off()
  }
}

# misspecification: correctly specified fit vs misspecified fit of the same data
#   dWAIC        = WAIC(misspecified) - WAIC(correct), averaged over replicates
#                  (positive = the correct family is preferred)
#   WAIC_correct = share of replicates in which WAIC picks the correct family
if(run_misspec){
  misspec_tab <- do.call(rbind, lapply(misspec_list, function(ms){
    g <- expand.grid(method = method_list, adapt = adapt_list, marg = marg_list,
                     case = case_list, stringsAsFactors = FALSE)
    do.call(rbind, lapply(seq_len(nrow(g)), function(r) with(g[r, ], {
      a <- rep_metrics(ms[["true"]], case, marg, method, adapt)                    # correct
      b <- rep_metrics(ms[["true"]], case, marg, method, adapt, ms[["fit"]])       # misspecified
      if(is.null(a) || is.null(b)) return(NULL)
      ab <- merge(a, b, by = "rep", suffixes = c("_correct", "_misspec"))
      dw <- ab$waic_misspec - ab$waic_correct
      data.frame(true = ms[["true"]], fit = ms[["fit"]], case = case, marg = marg,
                 method = method, adapt = adapt, n_rep = nrow(ab),
                 RMSE_correct = mean(ab$RMSE_correct), RMSE_misspec = mean(ab$RMSE_misspec),
                 CI_length_correct = mean(ab$CI_length_correct), CI_length_misspec = mean(ab$CI_length_misspec),
                 CI_cov_correct = mean(ab$CI_cov_correct), CI_cov_misspec = mean(ab$CI_cov_misspec),
                 dWAIC = mean(dw, na.rm = TRUE), WAIC_correct = mean(dw > 0, na.rm = TRUE))
    })))
  }))
  if(!is.null(misspec_tab)){
    cat("\nCopula-family misspecification (correct vs misspecified fit):\n")
    print(misspec_tab, digits = 3, row.names = FALSE)
    write.csv(misspec_tab, file.path(out_dir, "cond_margins_misspec.csv"), row.names = FALSE)
    save(misspec_tab, file = file.path(out_dir, "cond_margins_misspec.Rdata"))
  }
}

################################################################################
# step 3: figures (from the summaries only)
################################################################################
if(make_figures){
  fig_dir <- file.path(out_dir, "figures")
  dir.create(fig_dir, showWarnings = FALSE)
  col_ch <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a")
  adapt_fig <- adapt_list[1]
  
  for(cop in cop_list) for(i in case_list) for(m in marg_list){
    objs <- vapply(method_list, function(me) sim_obj_name(cop, i, m, me, adapt_fig), "")
    s1 <- lapply(objs, function(o) if(file.exists(summ_file(o, 1))) readRDS(summ_file(o, 1)) else NULL)
    names(s1) <- method_list
    s1 <- s1[!vapply(s1, is.null, TRUE)]
    if(length(s1) == 0) next
    tag <- paste0(cop, "_case", i, "_marg", m, if(adapt_fig) "_adapt" else "")
    
    # (a) tau(x): posterior mean and 95% band, replicate 1, one panel per method
    pdf(file.path(fig_dir, paste0("tau_curves_", tag, ".pdf")), width = 3 * length(s1), height = 3.2)
    par(mfrow = c(1, length(s1)), mar = c(4, 4, 2, 1))
    for(me in names(s1)){
      cv <- s1[[me]]$curve[order(s1[[me]]$curve$x), ]
      plot(cv$x, cv$tau_true, type = "n", ylim = c(0, 1), xlab = "x", ylab = expression(tau(x)), main = me)
      polygon(c(cv$x, rev(cv$x)), c(cv$tau_q025, rev(cv$tau_q975)), col = "grey85", border = NA)
      lines(cv$x, cv$tau_mean, lwd = 2)
      lines(cv$x, cv$tau_true, lty = 2, col = "red", lwd = 2)
    }
    dev.off()
    
    # (b) copula log-likelihood traces, replicate 1, chains in colour
    pdf(file.path(fig_dir, paste0("loglik_traces_", tag, ".pdf")), width = 3 * length(s1), height = 3.2)
    par(mfrow = c(1, length(s1)), mar = c(4, 4, 2, 1))
    for(me in names(s1)){
      ll <- s1[[me]]$traces$loglik
      matplot(ll, type = "l", lty = 1, col = col_ch[seq_len(ncol(ll))], xlab = "iteration",
              ylab = "copula log-likelihood", main = me)
    }
    dev.off()
    
    # (c) trace of tau at the median x, replicate 1
    pdf(file.path(fig_dir, paste0("tau_probe_traces_", tag, ".pdf")), width = 3 * length(s1), height = 3.2)
    par(mfrow = c(1, length(s1)), mar = c(4, 4, 2, 1))
    for(me in names(s1)){
      pr <- s1[[me]]$probe
      matplot(pr$draws[, , 2], type = "l", lty = 1, col = col_ch[seq_len(dim(pr$draws)[2])],
              xlab = "iteration", ylab = bquote(tau(x == .(round(pr$x[2], 2)))), main = me)
      abline(h = pr$tau_true[2], lty = 2, col = "red")
    }
    dev.off()
    
    # (d) RMSE and coverage across replicates, by method
    met <- do.call(rbind, lapply(method_list, function(me){
      o <- sim_obj_name(cop, i, m, me, adapt_fig)
      f <- summ_file(o, 1:R); f <- f[file.exists(f)]
      if(length(f) == 0) return(NULL)
      data.frame(method = me, t(vapply(f, function(ff) readRDS(ff)$metrics[c("RMSE", "CI_cov")], numeric(2))), row.names = NULL)
    }))
    met$method <- factor(met$method, levels = method_list)
    pdf(file.path(fig_dir, paste0("metrics_box_", tag, ".pdf")), width = 7, height = 3.2)
    par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
    boxplot(RMSE ~ method, data = met, main = "RMSE of tau(x)", xlab = "")
    boxplot(CI_cov ~ method, data = met, main = "95% CI coverage", xlab = "", ylim = c(0, 1))
    abline(h = 0.95, lty = 2, col = "red")
    dev.off()
  }
  cat("figures written to", fig_dir, "\n")
}

################################################################################
# step 4: paper-style figures for one replicate (as in ex_0_post_process.R)
#   pred  : true tau (red points), chain-averaged posterior mean (black) and
#           chain-averaged 2.5% / 97.5% quantiles (green)
#   like  : copula log-likelihood traces, one colour per chain
#   nterm, depth : tree traces (single-tree case 1 only, as in the paper)
# Saved as PDF (families side by side) and as ggplot objects in *_plot.Rdata,
# so they can be re-arranged with patchwork.
################################################################################
if(make_paper_figures){
  library(ggplot2)
  library(patchwork)
  
  fig_dir <- file.path(out_dir, "figures_paper")
  dir.create(fig_dir, showWarnings = FALSE)
  cop_label <- c(gauss = "Gaussian", t = "Student-t", clayton = "Clayton", gumbel = "Gumbel", frank = "Frank")
  
  trace_df <- function(mat){
    data.frame(idx = rep(seq_len(nrow(mat)), ncol(mat)),
               chain = factor(rep(seq_len(ncol(mat)), each = nrow(mat))),
               nn = as.vector(mat))
  }
  trace_plot <- function(mat, ylab){
    ggplot(trace_df(mat), aes(x = idx, y = nn, color = chain)) +
      geom_line() +
      labs(x = "Iteration", y = ylab) +
      guides(color = "none") +
      theme_minimal()
  }
  
  paper_plots <- function(s, title){
    cc <- s$chain_curve
    pred_df <- data.frame(obs = s$curve$x, theta_true = s$curve$tau_true,
                          theta_mean = rowMeans(cc$mean),
                          theta_q975 = rowMeans(cc$q975),
                          theta_q025 = rowMeans(cc$q025))
    pl <- list()
    pl$pred <- ggplot(pred_df) +
      geom_point(aes(obs, theta_true), col = 2) +
      geom_line(aes(obs, theta_mean)) +
      geom_line(aes(obs, theta_q975), col = 3) +
      geom_line(aes(obs, theta_q025), col = 3) +
      xlab("X") + ylab("estimated tau") + ggtitle(title) +
      theme_classic()
    pl$like <- trace_plot(s$traces$loglik, "Log-likelihood") + ggtitle(title)
    if(s$settings$n.tree == 1){
      pl$nterm <- trace_plot(s$traces$nterm[, , 1], "nterm") + ggtitle(title)
      pl$depth <- trace_plot(s$traces$depth[, , 1], "depth") + ggtitle(title)
    }
    pl
  }
  
  for(i in case_list) for(m in marg_list) for(adapt in adapt_list) for(method in method_list){
    tag <- paste0(method, "_case", i, "_marg", m, if(adapt) "_adapt" else "")
    plot_list <- list()
    for(cop in cop_list){
      f <- summ_file(sim_obj_name(cop, i, m, method, adapt), fig_rep)
      if(!file.exists(f)) next
      plot_list[[cop]] <- paper_plots(readRDS(f), cop_label[[cop]])
    }
    if(length(plot_list) == 0) next
    save(plot_list, file = file.path(fig_dir, paste0(tag, "_plot.Rdata")))
    
    # one PDF per plot type, copula families side by side (as in the paper)
    for(type in c("pred", "like", "nterm", "depth")){
      pls <- lapply(plot_list, `[[`, type)
      pls <- pls[!vapply(pls, is.null, TRUE)]
      if(length(pls) == 0) next
      ggsave(file.path(fig_dir, paste0(tag, "_", type, ".pdf")),
             wrap_plots(pls, nrow = 1), width = 3.2 * length(pls), height = 3)
    }
  }
  
  # methods side by side for each family (posterior tau, one replicate)
  for(cop in cop_list) for(i in case_list) for(m in marg_list) for(adapt in adapt_list){
    pls <- list()
    for(method in method_list){
      f <- summ_file(sim_obj_name(cop, i, m, method, adapt), fig_rep)
      if(file.exists(f)) pls[[method]] <- paper_plots(readRDS(f), method)$pred
    }
    if(length(pls) == 0) next
    ggsave(file.path(fig_dir, paste0("compare_methods_", cop, "_case", i, "_marg", m,
                                     if(adapt) "_adapt" else "", "_pred.pdf")),
           wrap_plots(pls, nrow = 1), width = 3.2 * length(pls), height = 3)
  }
  # misspecification: correct vs misspecified fit of the same replicate,
  # one row per method (left: fitted with the true family, right: misspecified)
  if(run_misspec){
    for(ms in misspec_list) for(i in case_list) for(m in marg_list) for(adapt in adapt_list){
      pls <- list()
      for(method in method_list){
        fa <- summ_file(sim_obj_name(ms[["true"]], i, m, method, adapt), fig_rep)
        fb <- summ_file(sim_obj_name(ms[["true"]], i, m, method, adapt, ms[["fit"]]), fig_rep)
        if(!(file.exists(fa) && file.exists(fb))) next
        pls[[paste0(method, "_a")]] <- paper_plots(readRDS(fa),
                                                   paste0(method, ": fitted ", cop_label[[ms[["true"]]]], " (true)"))$pred
        pls[[paste0(method, "_b")]] <- paper_plots(readRDS(fb),
                                                   paste0(method, ": fitted ", cop_label[[ms[["fit"]]]]))$pred
      }
      if(length(pls) == 0) next
      ggsave(file.path(fig_dir, paste0("misspec_", ms[["true"]], "_fit", ms[["fit"]], "_case", i,
                                       "_marg", m, if(adapt) "_adapt" else "", "_pred.pdf")),
             wrap_plots(pls, ncol = 2), width = 7, height = 3 * length(pls) / 2)
    }
  }
  cat("paper-style figures written to", fig_dir, "\n")
}