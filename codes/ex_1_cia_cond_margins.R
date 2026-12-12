################################################################################
# Real data: CIA World Factbook, conditional copula of (male, female) given log-GDP
#
# Revision version of ex_1_cia_world_fact.R. Changes:
#   * conditional margins: the copula is fitted to F_{j|X}(Y_j | x), estimated by
#     a location-scale GAM ("gam2s") or loss-based BART ("bart2s"); "naive" (global
#     ranks, as in the submitted paper) is kept only for comparison
#   * overdispersed starts (init = "prior"), so that R-hat is meaningful;
#     adaptation continues throughout (freeze_par = NULL)
#   * every fit is checkpointed: a configuration whose summary exists is skipped
#   * a small summary is written next to each fit (see post_process_utils.R);
#     ex_1_post_process.R works from the summaries (and re-summarises from the
#     fits only if you change the burn-in)
#
# Run from the folder that holds countries.csv and the code files.
################################################################################

library(dplyr)
library(readr)
library(VineCopula)

source('MCMC_BART_copula.R')
source('import_functions.R')
source('MCMC_BART_copula_margins.R')
source('post_process_utils.R')       # import_functions.R already sources mclapply.R

################################################################################
# settings
################################################################################
data_list   <- c("LE", "LT")             # LE: life expectancy, LT: literacy
cop_list    <- c("gauss", "t")           # add "clayton", "gumbel", "frank" for the WAIC / GOF comparison
method_list <- c("gam2s", "bart2s", "naive")   # "joint" is possible but assumes Gaussian margins
adapt_list  <- c(TRUE, FALSE)            # A-C-BART, C-BART
n.tree_list <- c(5)                      # paper: 5 (main) and 10 (supplement)

n.chain_par    <- 4
n.cores_par    <- 4                      # chains run in parallel
n.iter_par     <- 20000                  # per chain (submission: 50000)
n.born.out.par <- 500                    # adaptation starts after this many iterations
n.discard_par  <- 5000                   # burn-in for the summaries
init_par       <- "prior"                # "prior": overdispersed starts; "root": single leaf at 0
init_leaf_sd_par <- 1
freeze_par     <- NULL                   # adaptation continues throughout (A-C-BART as in the paper)
n.tree.marg    <- 5                      # joint model only

skip_done     <- TRUE                    # never refit a configuration that has a summary
keep_full_fit <- TRUE                    # keep the fit (needed to change the burn-in later)
out_dir       <- "cia_out"

moves.prob_par <- c(0.1, 0.4, 0.25, 0.25)
incl.split_par <- TRUE
cont.unif_par  <- TRUE
lb.prior.def   <- list(fun = joint.prior.new.tree, param = c(1.5618883, 0.6293944))
lb_margin_args <- list(n.tree = 10, n.iter = 1500, n.burn = 500,
                       prior.list = lb.prior.def, moves.prob = moves.prob_par)

dir.create(file.path(out_dir, "fits"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "summaries"), recursive = TRUE, showWarnings = FALSE)

################################################################################
# data
################################################################################
cia <- read.csv("countries.csv")

get_pair <- function(cols, nm){
  d <- cia %>% dplyr::select(all_of(c("Country", cols, "Economy..Real.GDP.per.capita")))
  colnames(d) <- c("Country", nm, "GDP_PC")
  d <- d %>% mutate(across(-Country, .fns = parse_number))
  na.omit(d)
}
raw <- list(
  LE = get_pair(c("People.and.Society..Life.expectancy.at.birth...female",
                  "People.and.Society..Life.expectancy.at.birth...male"), c("Y1", "Y2")),
  LT = get_pair(c("People.and.Society..Literacy...female",
                  "People.and.Society..Literacy...male"), c("Y1", "Y2")))

# Y1 = female, Y2 = male (as U1_LE, U2_LE in the submission); x = log10 GDP on [0, 1]
cia_data <- lapply(raw, function(d){
  lg <- log10(d$GDP_PC)
  X <- prep_X(matrix((lg - min(lg)) / (max(lg) - min(lg)), ncol = 1,
                     dimnames = list(NULL, "x")))        # row names 1..n: the trees use them as ids
  list(country = d$Country, Y1 = d$Y1, Y2 = d$Y2, log_gdp = lg, X = X,
       U1_naive = pobs(d$Y1), U2_naive = pobs(d$Y2))
})
saveRDS(cia_data, file.path(out_dir, "cia_data.rds"))

################################################################################
# helpers
################################################################################
real_obj_name <- function(ds, cop, method, nt, adapt){
  paste0(ds, "_", cop, "_", method, "_tree_", nt, if(adapt) "_adapt",
         if(init_par != "root") paste0("_init", init_par),
         if(!is.null(freeze_par) && adapt) paste0("_freeze", freeze_par))
}
fit_path  <- function(obj) file.path(out_dir, "fits", paste0(obj, ".rds"))
summ_path <- function(obj) file.path(out_dir, "summaries", paste0(obj, ".rds"))

check_progress <- function(){
  g <- expand.grid(data = data_list, cop = cop_list, method = method_list,
                   tree = n.tree_list, adapt = adapt_list, stringsAsFactors = FALSE)
  g$obj <- mapply(real_obj_name, g$data, g$cop, g$method, g$tree, g$adapt)
  g$summary <- file.exists(summ_path(g$obj)); g$fit <- file.exists(fit_path(g$obj))
  print(g[, c("obj", "summary", "fit")], row.names = FALSE)
  invisible(g)
}

run_real <- function(ds, cop, method, nt, adapt){
  obj <- real_obj_name(ds, cop, method, nt, adapt)
  if(skip_done && file.exists(summ_path(obj))){ cat("skip (done):", obj, "\n"); return(invisible(obj)) }
  cat("running:", obj, "\n")
  d <- cia_data[[ds]]

  common <- list(n.iter = n.iter_par, n.burn = n.born.out.par, n.tree = nt,
                 n.chain = n.chain_par, n.cores = n.cores_par, seed.list = 1:n.chain_par,
                 prior_list = lb.prior.def, moves.prob = moves.prob_par,
                 cont.unif = cont.unif_par, include.split = incl.split_par,
                 prop_mu = 0, prop_sigma = .5,
                 theta_param_1 = 0, theta_param_2 = 1,
                 var_param_1 = 1, var_param_2 = 2,
                 prior_type = "N", cop_type = cop, adapt = adapt,
                 init = init_par, init_leaf_sd = init_leaf_sd_par,
                 freeze_adapt_at = if(adapt) freeze_par else NULL)

  fit <- switch(method,
    naive = {
      tt <- system.time(f <- do.call(multichain_MCMC_copula,
                          c(list(X = d$X, U1 = d$U1_naive, U2 = d$U2_naive, starting.tree = NULL), common)))
      f$time <- tt[["elapsed"]]; f
    },
    gam2s  = do.call(two_step_MCMC_copula,
                     c(list(Y1 = d$Y1, Y2 = d$Y2, X = d$X, X_marg = d$X, margin_method = "gam",
                            pobs_type = "rank", starting.tree = NULL), common)),
    bart2s = do.call(two_step_MCMC_copula,
                     c(list(Y1 = d$Y1, Y2 = d$Y2, X = d$X, X_marg = d$X, margin_method = "bart",
                            pobs_type = "rank", margin_args = list(lb_args = lb_margin_args),
                            starting.tree = NULL), common)),
    joint  = {
      jc <- common[setdiff(names(common), "starting.tree")]
      do.call(multichain_MCMC_copula_joint,
              c(list(Y1 = d$Y1, Y2 = d$Y2, X = d$X, X_marg = d$X,
                     n.tree.marg = n.tree.marg, prop_sigma_marg = 0.1), jc))
    },
    stop("unknown method"))

  # memory: of the per-iteration move records only the acceptance flag is used later;
  # dropping the rest roughly halves the size of the fit kept in memory and on disk
  fit$df_res <- lapply(fit$df_res, function(it) lapply(it, function(dr) list(acceptance = dr$acceptance)))
  gc()

  U1 <- if(method == "naive") d$U1_naive else fit$U1
  U2 <- if(method == "naive") d$U2_naive else fit$U2
  s <- summarise_fit(fit, X = d$X, tau_true = rep(NA_real_, nrow(d$X)), cop_type = cop,
                     n.iter = n.iter_par, n.chain = n.chain_par, n.discard = n.discard_par,
                     U1 = U1, U2 = U2, Y1 = d$Y1, Y2 = d$Y2)
  s$U <- if(is.null(U1)) NULL else cbind(U1 = U1, U2 = U2)   # for the goodness-of-fit checks
  s$data <- ds; s$method <- method; s$adapt <- adapt
  if(keep_full_fit) saveRDS(fit, fit_path(obj))
  saveRDS(s, summ_path(obj))            # written last: its presence marks the configuration done
  rm(fit, s); gc()
  invisible(obj)
}

################################################################################
# run (sequential over configurations, chains in parallel)
################################################################################
check_progress()

for(ds in data_list) for(nt in n.tree_list) for(method in method_list)
  for(cop in cop_list) for(adapt in adapt_list)
    run_real(ds, cop, method, nt, adapt)

check_progress()
