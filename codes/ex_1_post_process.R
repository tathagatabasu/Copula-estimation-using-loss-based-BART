################################################################################
# Post-processing of the CIA World Factbook analyses (ex_1_cia_cond_margins.R)
#
# Works from cia_out/summaries/<configuration>.rds only. No MCMC is run.
# If n.discard below differs from the burn-in a summary was made with, the summary
# is rebuilt from the saved fit (cia_out/fits/<configuration>.rds) so that the
# curves, WAIC and diagnostics all use the same burn-in.
#
# Output (cia_out/results, cia_out/figures):
#   tau_curves.csv     posterior mean and 95% band of tau(x) at every country
#   diagnostics.csv    rank R-hat, bulk/tail ESS, MCSE, Geweke (thinned), and the
#                      globally-centred MCSE (between-chain disagreement included)
#   clt_checks.csv     kernel ESS, relative MCSE, between-chain z, sqrt(2) ratio
#   chain_agreement.csv  how far the chain-wise tau(x) curves are apart
#   waic.csv           WAIC by family (comparable within a data set and method)
#   gof.csv            posterior predictive checks of the conditional copula
#   figures: tau(x) by family and by method, chain-wise tau(x), log-likelihood
#            traces, fitted margins, Rosenblatt residuals V against log-GDP
################################################################################

library(VineCopula)
library(ggplot2)
library(patchwork)

source('MCMC_BART_copula.R')
source('import_functions.R')
source('MCMC_BART_copula_margins.R')
source('post_process_utils.R')

################################################################################
# settings: must match ex_1_cia_cond_margins.R
################################################################################
data_list   <- c("LE", "LT")
cop_list    <- c("gauss", "t")
method_list <- c("gam2s", "bart2s", "naive")
adapt_list  <- c(TRUE, FALSE)
n.tree_list <- c(5)
n.chain_par <- 4
n.iter_par  <- 20000
init_par    <- "prior"
freeze_par  <- NULL
out_dir     <- "cia_out"

n.discard   <- 5000        # burn-in used for everything below
diag_thin   <- 5           # thinning for Geweke / acf only
gof_draws   <- 400         # posterior draws used by the goodness-of-fit checks
gof_bins    <- 3           # x-bins for the local checks
plot_thin   <- 10          # thinning of the trace plots

res_dir <- file.path(out_dir, "results"); fig_dir <- file.path(out_dir, "figures")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

cia_data <- readRDS(file.path(out_dir, "cia_data.rds"))
data_label <- c(LE = "Life expectancy", LT = "Literacy")
cop_label  <- c(gauss = "Gaussian", t = "Student-t", clayton = "Clayton", gumbel = "Gumbel", frank = "Frank")

real_obj_name <- function(ds, cop, method, nt, adapt){
  paste0(ds, "_", cop, "_", method, "_tree_", nt, if(adapt) "_adapt",
         if(init_par != "root") paste0("_init", init_par),
         if(!is.null(freeze_par) && adapt) paste0("_freeze", freeze_par))
}
fit_path  <- function(obj) file.path(out_dir, "fits", paste0(obj, ".rds"))
summ_path <- function(obj) file.path(out_dir, "summaries", paste0(obj, ".rds"))

grid <- expand.grid(data = data_list, cop = cop_list, method = method_list,
                    tree = n.tree_list, adapt = adapt_list, stringsAsFactors = FALSE)
grid$obj <- mapply(real_obj_name, grid$data, grid$cop, grid$method, grid$tree, grid$adapt)
grid <- grid[file.exists(summ_path(grid$obj)), ]
cat(nrow(grid), "fitted configurations found\n")
if(nrow(grid) == 0) stop("no summaries in ", file.path(out_dir, "summaries"), ": check the settings")

################################################################################
# step 1: load summaries; rebuild from the fit if the burn-in changed
################################################################################
load_summary <- function(r){
  s <- readRDS(summ_path(r$obj))
  if(s$settings$n.discard != n.discard){
    if(file.exists(fit_path(r$obj))){
      cat("re-summarising", r$obj, "with burn-in", n.discard, "\n")
      d <- cia_data[[r$data]]; fit <- readRDS(fit_path(r$obj))
      s_new <- summarise_fit(fit, X = d$X, tau_true = rep(NA_real_, nrow(d$X)), cop_type = r$cop,
                             n.iter = s$settings$n.iter, n.chain = s$settings$n.chain,
                             n.discard = n.discard,
                             U1 = if(is.null(s$U)) NULL else s$U[, 1],
                             U2 = if(is.null(s$U)) NULL else s$U[, 2], Y1 = d$Y1, Y2 = d$Y2)
      s_new[c("U", "data", "method", "adapt")] <- s[c("U", "data", "method", "adapt")]
      s <- s_new; saveRDS(s, summ_path(r$obj)); rm(fit); gc()
    } else {
      warning(r$obj, ": summary has burn-in ", s$settings$n.discard,
              " and no fit is saved; curves and WAIC keep that burn-in")
    }
  }
  s
}
################################################################################
# step 2: tables
# Memory: summaries are read ONE AT A TIME. Every table is computed from the full
# summary, then only a slim copy is kept for the figures (no posterior tau draws,
# traces thinned by plot_thin), so memory stays small however many fits there are.
################################################################################
lab <- function(r) data.frame(data = r$data, cop = r$cop, method = r$method,
                              tree = r$tree, adapt = r$adapt)

slim_summary <- function(s){
  keep <- seq(1, nrow(s$traces$loglik), by = plot_thin)
  list(curve = s$curve, chain_curve = s$chain_curve, extra = s$extra, settings = s$settings,
       traces = list(loglik = s$traces$loglik[keep, , drop = FALSE], iter = keep))
}

S <- list(); GOF <- list()
tabs <- list(curves = list(), diagn = list(), clt = list(), agree = list(), waic = list(), gof = list())
for(k in seq_len(nrow(grid))){
  r <- grid[k, ]; cat("summarising", r$obj, "\n")
  s <- load_summary(r)

  # tau(x) curves
  tabs$curves[[k]] <- cbind(lab(r), country = cia_data[[r$data]]$country,
                            log_gdp = cia_data[[r$data]]$log_gdp,
                            s$curve[, c("x", "tau_mean", "tau_q025", "tau_q975")])

  # convergence diagnostics + globally-centred MCSE
  d <- diag_from_summary(s, n.discard, thin = diag_thin)
  g <- t(sapply(monitored_draws(s, n.discard), gc_lagwin))
  tabs$diagn[[k]] <- cbind(lab(r), d, g[match(d$quantity, rownames(g)), , drop = FALSE], row.names = NULL)

  # CLT checks (kernel MCSE, between-chain z)
  tabs$clt[[k]] <- cbind(lab(r), clt_from_summary(s, n.discard)$table)

  # chain agreement of the whole tau(x) curve:
  #   ratio_i = sd of the chain means of tau(x_i) / posterior sd of tau(x_i);
  #   about 1/sqrt(ESS per chain) if the chains agree, close to 1 or above if they
  #   sit in different modes
  cm <- s$chain_curve$mean
  ratio <- apply(cm, 1, sd) / apply(s$tau_draws$draws, 3, sd)
  tabs$agree[[k]] <- cbind(lab(r), max_abs_diff = max(apply(cm, 1, function(z) diff(range(z)))),
                           ratio_median = median(ratio), ratio_max = max(ratio),
                           share_ratio_gt_0.5 = mean(ratio > 0.5))

  # WAIC (copula part at the fixed pseudo-observations: compare families within
  # the same data set and method only; different methods use different U)
  tabs$waic[[k]] <- cbind(lab(r), t(s$waic), time_sec = unname(s$metrics["time_sec"]))

  # goodness of fit of the conditional copula (posterior predictive checks)
  gf <- gof_ppc(s, n_draws = gof_draws, n_bins = gof_bins)
  if(!is.null(gf)){ GOF[[r$obj]] <- gf["V"]; tabs$gof[[k]] <- cbind(lab(r), gf$table) }

  S[[r$obj]] <- slim_summary(s)
  rm(s, gf); gc()
}

curves <- do.call(rbind, tabs$curves); diagn <- do.call(rbind, tabs$diagn)
clt <- do.call(rbind, tabs$clt); agree <- do.call(rbind, tabs$agree)
waic <- do.call(rbind, tabs$waic); gof <- do.call(rbind, tabs$gof); rm(tabs)
waic <- waic[order(waic$data, waic$method, waic$adapt, waic$waic), ]
write.csv(curves, file.path(res_dir, "tau_curves.csv"), row.names = FALSE)
write.csv(diagn,  file.path(res_dir, "diagnostics.csv"), row.names = FALSE)
write.csv(clt,    file.path(res_dir, "clt_checks.csv"), row.names = FALSE)
write.csv(agree,  file.path(res_dir, "chain_agreement.csv"), row.names = FALSE)
write.csv(waic,   file.path(res_dir, "waic.csv"), row.names = FALSE)
write.csv(gof,    file.path(res_dir, "gof.csv"), row.names = FALSE)

cat("\n--- WAIC ---\n"); print(waic[, c("data", "method", "adapt", "cop", "waic", "p_waic")], row.names = FALSE)
cat("\n--- goodness of fit (ppp; small = misfit) ---\n")
print(reshape(gof[, c("data", "method", "adapt", "cop", "check", "ppp")],
              idvar = c("data", "method", "adapt", "cop"), timevar = "check", direction = "wide"),
      row.names = FALSE, digits = 2)
cat("\n--- convergence (tau at the quartiles of x and log-likelihood) ---\n")
print(diagn[, c("data", "cop", "method", "adapt", "quantity", "rhat_rank", "ess_bulk", "ratio")],
      row.names = FALSE, digits = 3)

################################################################################
# step 3: figures
################################################################################
band_plot <- function(df, colour_by, title){
  ggplot(df, aes(log_gdp, colour = .data[[colour_by]])) +
    geom_line(aes(y = tau_mean)) +
    geom_line(aes(y = tau_q025), linetype = "dotted") +
    geom_line(aes(y = tau_q975), linetype = "dotted") +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = "Log GDP", y = "Estimated tau", colour = NULL, title = title) +
    theme_classic()
}
trace_plot <- function(tr, title){            # tr: thinned traces of a slim summary
  mat <- tr$loglik; keep <- tr$iter
  df <- data.frame(iter = rep(keep, ncol(mat)), chain = factor(rep(seq_len(ncol(mat)), each = length(keep))),
                   ll = as.vector(mat))
  ggplot(df, aes(iter, ll, colour = chain)) + geom_line(linewidth = 0.2) +
    geom_vline(xintercept = n.discard, linetype = "dashed") +
    labs(x = "Iteration", y = "Log-likelihood", title = title) + guides(colour = "none") + theme_minimal()
}

for(ds in data_list) for(nt in n.tree_list){
  # (a) tau(x) by family, without / with adaptation (as Figures 2 and 5 of the paper)
  for(method in method_list){
    pl <- lapply(c(FALSE, TRUE), function(a){
      df <- curves[curves$data == ds & curves$method == method & curves$tree == nt & curves$adapt == a, ]
      if(nrow(df) == 0) return(NULL)
      df$cop <- cop_label[df$cop]
      band_plot(df, "cop", if(a) "With adaptation" else "Without adaptation")
    })
    pl <- Filter(Negate(is.null), pl)
    if(length(pl)) ggsave(file.path(fig_dir, paste0("tau_", ds, "_", method, "_tree", nt, ".pdf")),
                          wrap_plots(pl, nrow = 1, guides = "collect"), width = 9, height = 3.5)

    # (b) log-likelihood traces (as Figures 3 and 6)
    tl <- list()
    for(cop in cop_list) for(a in c(FALSE, TRUE)){
      o <- real_obj_name(ds, cop, method, nt, a)
      if(!is.null(S[[o]])) tl[[length(tl) + 1]] <- trace_plot(S[[o]]$traces,
        paste0(cop_label[cop], if(a) " (with adaptation)" else " (without adaptation)"))
    }
    if(length(tl)) ggsave(file.path(fig_dir, paste0("loglik_", ds, "_", method, "_tree", nt, ".pdf")),
                          wrap_plots(tl, ncol = 2), width = 9, height = 3 * ceiling(length(tl) / 2))
  }

  # (c) global ranks vs conditional margins, per family (adaptive)
  for(cop in cop_list){
    df <- curves[curves$data == ds & curves$cop == cop & curves$tree == nt & curves$adapt, ]
    if(length(unique(df$method)) > 1)
      ggsave(file.path(fig_dir, paste0("tau_methods_", ds, "_", cop, "_tree", nt, ".pdf")),
             band_plot(df, "method", paste(data_label[ds], "-", cop_label[cop])), width = 5, height = 3.5)
  }

  # (d) chain-wise tau(x): shows whether chains agree
  for(o in grid$obj[grid$data == ds & grid$tree == nt]){
    s <- S[[o]]; cm <- s$chain_curve$mean
    df <- data.frame(log_gdp = rep(cia_data[[ds]]$log_gdp, ncol(cm)),
                     tau = as.vector(cm), chain = factor(rep(seq_len(ncol(cm)), each = nrow(cm))))
    p <- ggplot(df[order(df$log_gdp), ], aes(log_gdp, tau, colour = chain)) + geom_line() +
      coord_cartesian(ylim = c(0, 1)) + labs(x = "Log GDP", y = "Chain mean of tau", title = o) + theme_classic()
    ggsave(file.path(fig_dir, paste0("chains_", o, ".pdf")), p, width = 5, height = 3.5)
  }

  # (e) fitted conditional margins (two-step)
  d <- cia_data[[ds]]
  ml <- list()
  for(method in intersect(method_list, c("gam2s", "bart2s"))){
    o <- grid$obj[grid$data == ds & grid$method == method & grid$tree == nt][1]
    if(is.na(o) || is.null(S[[o]]$extra$margins)) next
    for(j in 1:2){
      mm <- S[[o]]$extra$margins[[j]]
      df <- data.frame(log_gdp = d$log_gdp, y = if(j == 1) d$Y1 else d$Y2, mu = mm$mu, sd = mm$sigma)
      df <- df[order(df$log_gdp), ]
      ml[[length(ml) + 1]] <- ggplot(df, aes(log_gdp)) + geom_point(aes(y = y), size = 0.6) +
        geom_line(aes(y = mu), colour = 2) +
        geom_line(aes(y = mu - 2 * sd), colour = 2, linetype = "dotted") +
        geom_line(aes(y = mu + 2 * sd), colour = 2, linetype = "dotted") +
        labs(x = "Log GDP", y = c("Female", "Male")[j], title = method) + theme_classic()
    }
  }
  if(length(ml)) ggsave(file.path(fig_dir, paste0("margins_", ds, ".pdf")),
                        wrap_plots(ml, ncol = 2), width = 8, height = 3 * ceiling(length(ml) / 2))

  # (f) Rosenblatt residuals: V should be uniform and unrelated to log-GDP and to U1
  for(o in intersect(names(GOF), grid$obj[grid$data == ds & grid$tree == nt])){
    v <- GOF[[o]]$V; v$log_gdp <- d$log_gdp
    p1 <- ggplot(v, aes(log_gdp, V)) + geom_point(size = 0.7) + geom_smooth(se = FALSE, method = "loess", formula = y ~ x) +
      labs(x = "Log GDP", y = "V (posterior mean)", title = o) + theme_classic()
    p2 <- ggplot(v, aes(U1, V)) + geom_point(size = 0.7) + labs(x = "U1", y = "V") + theme_classic()
    p3 <- ggplot(v, aes(V)) + geom_histogram(breaks = seq(0, 1, 0.1), colour = "white") + theme_classic()
    ggsave(file.path(fig_dir, paste0("gof_", o, ".pdf")), p1 + p2 + p3, width = 10, height = 3.2)
  }
}

cat("\nresults in", res_dir, "and", fig_dir, "\n")
