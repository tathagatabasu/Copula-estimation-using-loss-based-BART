# packages
library(VineCopula)

################################################################################
# Simulation with covariate-dependent margins (Reviewer 2, Major comment 3)
#
#   x ~ U(-1, 1),  (U1, U2) | x ~ C(. | tau(x)),  tau(x) as in Section 5
#   (x rescaled to [0,1]),  Y_j = F_{j|x}^{-1}(U_j)  with three marginal designs:
#
#   marg 1 (location, Reviewer 2):  Y1 | x ~ N(x, 1),  Y2 | x ~ N(|x|, 1)
#   marg 2 (nonlinear location-scale):
#            Y1 = 2 sin(pi x) + (0.5 + |x|) Z1,   Y2 = 3 x^2 + exp(x/2) Z2,  Z_j = Phi^{-1}(U_j)
#   marg 3 (non-Gaussian):
#            Y1 = exp(x) * G,  G = Gamma(2,1) quantile of U1   (skewed, scale depends on x)
#            Y2 = 2 x + T,     T = t_3 quantile of U2           (heavy tails)
#
# In every design the global ranks pobs(Y_j) are functions of x, so the
# naive approach mixes the marginal covariate effect into the copula. The true
# conditional pseudo-observations U_j = F_{j|x}(Y_j) are uniform and free of x.
# Design 3 is misspecified for the joint model (Gaussian margins), but not for the
# rank-based two-step estimators.
#
# Methods (each run in parallel over the R replicates):
#   naive  : global ranks pobs(Y)              -> multichain_MCMC_copula
#   bart2s : two-step, loss-based BART conditional margins -> multichain_MCMC_copula
#   gam2s  : two-step, GAM  conditional margins -> multichain_MCMC_copula
#   joint  : full model (margins + copula in one MCMC)
################################################################################

################################################################################
# data generation
################################################################################
set.seed(1e3)

n <- 200
R <- 100
X_obs <- lapply(1:R, function(x)matrix(runif(n, -1, 1), ncol = 1))

# normalise predictors
data_norm <- function(X_obs){
  X_obs.norm <- as.data.frame(apply(X_obs, 2, \(x) (x - min(x))/(max(x) - min(x))))
  X_obs.norm <- as.matrix(X_obs.norm)
  rownames(X_obs.norm) <- 1:nrow(X_obs)
  return(X_obs.norm)
}

X_obs.norm <- lapply(1:R, function(i)data_norm(X_obs[[i]]))

# tau with tree structure (on the normalised predictor)
tree_tau_func <- function(X_obs){
  tau_true_1 <- rep(0,nrow(X_obs))
  tau_true_1[X_obs<0.33] <- 0.3
  tau_true_1[(X_obs>=0.33)&(X_obs<0.66)] <- 0.8
  tau_true_1[(X_obs>=0.66)] <- 0.3
  
  tau_true_1 <- matrix(tau_true_1, ncol = 1)
}

tau_true_1 <- lapply(1:R, function(i){tree_tau_func(X_obs.norm[[i]])})

# periodic
tau_true_2 <- lapply(1:R, function(i){0.2*sin(2*pi*X_obs.norm[[i]]) + 0.5})

plot(X_obs.norm[[1]], tau_true_1[[1]], xlab = "Observations", ylab = "tau")

plot(X_obs.norm[[1]], tau_true_2[[1]], xlab = "Observations", ylab = "tau")

# copula data (identical to ex_0_sim_cond_copula.R)

# gauss # sin(tau*pi/2)

for (i in 1:2) {
  assign(paste0("copula_uu_gauss_",i), lapply(1:R,function(k){BiCopSim(n, family = 1, par = sin(get(paste0("tau_true_",i))[[k]] * pi/2))}))
}

# t # sin(tau*pi/2)

for (i in 1:2) {
  assign(paste0("copula_uu_t_",i), lapply(1:R, function(k){BiCopSim(n, family = 2, par = sin(get(paste0("tau_true_",i))[[k]] * pi/2), par2 = 3)}))
}

# gumbel # 1/(1-tau)

for (i in 1:2) {
  assign(paste0("copula_uu_gumbel_",i), lapply(1:R, function(k){BiCopSim(n, family = 4, par = 1/(1-get(paste0("tau_true_",i))[[k]]))}))
}

# clayton # (2*tau)/(1-tau)

for (i in 1:2) {
  assign(paste0("copula_uu_clayton_",i), lapply(1:R, function(k){BiCopSim(n, family = 3, par = (2*get(paste0("tau_true_",i))[[k]])/(1-get(paste0("tau_true_",i))[[k]]))}))
}

# frank # numerical

for (i in 1:2) {
  assign(paste0("copula_uu_frank_",i), lapply(1:R, function(k){BiCopSim(n, family = 5, par = BiCopTau2Par(5, get(paste0("tau_true_",i))[[k]]))}))
}

# conditional margins: Y_j = F_{j|x}^{-1}(U_j)

marg_transform <- function(uu, x, m){
  x <- x[,1]
  if(m == 1){
    cbind(Y1 = x + qnorm(uu[,1]),
          Y2 = x + qnorm(uu[,2]))
  } else if(m == 2){
    cbind(Y1 = 2*sin(pi*x) + (0.5 + abs(x))*qnorm(uu[,1]),
          Y2 = 3*x^2 + exp(x/2)*qnorm(uu[,2]))
  } else if(m == 3){
    cbind(Y1 = exp(x)*qgamma(uu[,1], shape = 2, rate = 1),
          Y2 = 2*x + qt(uu[,2], df = 3))
  } else stop("Unknown marginal design")
}

for (cop in c("gauss", "t", "gumbel", "clayton", "frank")) {
  for (i in 1:2) {
    for (m in 1:3) {
      assign(paste0("y_", cop, "_", i, "_m", m), lapply(1:R, function(k){marg_transform(get(paste0("copula_uu_", cop, "_", i))[[k]], X_obs[[k]], m)}))
    }
  }
}

# Y against x, and the naive global ranks against x (they depend on x), for each design
par(mfrow = c(3, 3))
for (m in 1:3) {
  yy <- get(paste0("y_gauss_1_m", m))[[1]]
  plot(X_obs[[1]], yy[,1], xlab = "x", ylab = "Y1", main = paste("design", m))
  plot(X_obs[[1]], yy[,2], xlab = "x", ylab = "Y2", main = paste("design", m))
  plot(X_obs[[1]], pobs(yy[,1]), xlab = "x", ylab = "pobs(Y1)", main = "global ranks vs x")
}
par(mfrow = c(1, 1))

# correlation with x: true conditional U1 (~0) vs global ranks pobs(Y1) (clearly non-zero)
print(sapply(1:3, function(m) c(cor_U1_x = cor(copula_uu_gauss_1[[1]][,1], X_obs[[1]][,1]),
                                cor_pobsY1_x = cor(pobs(get(paste0("y_gauss_1_m", m))[[1]][,1]), X_obs[[1]][,1]))))

# mcmc params

n.chain_par <- 4
n.iter_par <- 3000
n.born.out.par <- 500
n.discard_par <- 1500   # draws discarded for posterior summaries
n.thin <- 1

incl.split_par <- TRUE
cont.unif_par <- TRUE

# copula trees per case, as in the paper (Section 5): 1 tree for the
# tree-structured tau (case 1), 5 trees for the periodic tau (case 2)
n.tree_case <- c(1, 5)
n.tree.marg <- 5     # trees per margin (joint model only)
n.cores_par <- 10    # replicates run in parallel

case_list <- 2                                  # 1 = tree tau, 2 = periodic tau
marg_list <- 1 #1:3                                # marginal designs (see top)
adapt_list <- T #c(TRUE, FALSE)                    # A-C-BART and C-BART
method_list <- c("bart2s", "gam2s")#, "naive", "joint")

# copula-family misspecification: data generated from the "true" family and
# fitted with the "fit" family (Reviewer 1, Comment 6). The correctly specified
# fits are the family blocks below; these are run in the "misspecified" block.
run_misspec  <- TRUE
misspec_list <- list(c(true = "t",       fit = "gauss"),    # no tail dependence in the fit
                     c(true = "clayton", fit = "gumbel"))   # lower vs upper tail dependence

# resuming / progress
skip_done  <- TRUE     # TRUE: skip finished configurations and finished replicates
check_only <- FALSE    # TRUE: only print the progress table, run nothing
out_dir <- "sim_cond_margins_out"   # all results go here

# storage / memory
summarise_in_worker <- TRUE  # each worker also saves a small summary of its replicate
# (out_dir/summaries/...), read by ex_2_post_process.R
keep_full_fit  <- TRUE       # FALSE: keep only the summaries (saves disk; the stored
# trees are what make the fit files large)
combine_reps   <- FALSE      # TRUE: old behaviour, one large .Rdata per configuration
# (needs all R replicates in memory at once)
keep_rep_files <- TRUE       # only used when combine_reps = TRUE

################################################################################
# source files
################################################################################

source('MCMC_BART_copula.R')
source('import_functions.R')
source('MCMC_BART_copula_margins.R')
source('post_process_utils.R')

moves.prob_par <- c(0.1, 0.4, 0.25, 0.25)
lb.prior.def <- list(fun = joint.prior.new.tree, param = c(1.5618883, 0.6293944))

# loss-based BART for the two-step margins (bart2s)
lb_margin_args <- list(n.tree = 10, n.iter = 1500, n.burn = 500,
                       prior.list = lb.prior.def,
                       moves.prob = moves.prob_par)

################################################################################
# progress bookkeeping
#   out_dir/<obj_name>/rep_<k>.rds            : fitted replicate k (if keep_full_fit)
#   out_dir/summaries/<obj_name>/rep_<k>.rds  : small summary of replicate k
#   out_dir/<obj_name>.done                   : configuration finished
#   out_dir/<obj_name>.Rdata                  : all replicates combined (combine_reps only)
################################################################################

dir.create(out_dir, showWarnings = FALSE)
out_dir <- normalizePath(out_dir)     # absolute path, so parallel workers write to the same place

# simulated data, saved once for the post-processing script
if(!file.exists(file.path(out_dir, "sim_data.Rdata"))){
  save(list = c("X_obs", "X_obs.norm", "tau_true_1", "tau_true_2",
                ls(pattern = "^y_(gauss|t|clayton|gumbel|frank)_")),
       file = file.path(out_dir, "sim_data.Rdata"))
}

# cop = family the data were generated from; fit_cop = family fitted
sim_obj_name <- function(cop, i, m, method, adapt, fit_cop = cop){
  paste0(cop, if(fit_cop != cop) paste0("_fit", fit_cop) else "", "_",
         method, "_mcmc_", i, "_marg_", m, "_tree_", n.tree_case[i], if(adapt) "_adapt" else "")
}
rep_file  <- function(obj_name, k) file.path(out_dir, obj_name, paste0("rep_", k, ".rds"))
summ_file <- function(obj_name, k) file.path(out_dir, "summaries", obj_name, paste0("rep_", k, ".rds"))
done_file <- function(obj_name) file.path(out_dir, paste0(obj_name, ".done"))

# a replicate counts as done if either its fit or its summary is on disk
rep_is_done <- function(obj_name, k) file.exists(rep_file(obj_name, k)) | file.exists(summ_file(obj_name, k))

reps_done <- function(obj_name){
  if(file.exists(done_file(obj_name)) || file.exists(file.path(out_dir, paste0(obj_name, ".Rdata")))) return(R)
  sum(rep_is_done(obj_name, 1:R))
}

check_progress <- function(cop_list = c("gauss", "t", "clayton", "gumbel", "frank")){
  pairs <- data.frame(copula = cop_list, fit = cop_list, stringsAsFactors = FALSE)
  if(run_misspec) pairs <- rbind(pairs, data.frame(copula = sapply(misspec_list, `[[`, "true"),
                                                   fit = sapply(misspec_list, `[[`, "fit"),
                                                   stringsAsFactors = FALSE))
  grid <- merge(pairs, expand.grid(method = method_list, adapt = adapt_list, marg = marg_list,
                                   case = case_list, stringsAsFactors = FALSE))
  grid <- grid[, c("copula", "fit", "case", "marg", "adapt", "method")]
  grid$reps_done <- mapply(function(cop, fit, i, m, method, adapt) reps_done(sim_obj_name(cop, i, m, method, adapt, fit)),
                           grid$copula, grid$fit, grid$case, grid$marg, grid$method, grid$adapt)
  grid$status <- ifelse(grid$reps_done == R, "complete", ifelse(grid$reps_done == 0, "not started", "partial"))
  cat("\nProgress:", sum(grid$status == "complete"), "of", nrow(grid), "configurations complete,",
      sum(grid$reps_done), "of", nrow(grid) * R, "replicates done\n\n")
  print(grid, row.names = FALSE)
  invisible(grid)
}

progress_tab <- check_progress()
if(check_only) stop("check_only = TRUE: progress printed, nothing run.")

################################################################################
# one call = one method for one copula / case / adapt, parallel over replicates
################################################################################

run_sim <- function(cop, i, m, method, adapt, fit_cop = cop){
  
  Y_list <- get(paste0("y_", cop, "_", i, "_m", m))
  
  # arguments shared by every method
  common <- list(n.iter = n.iter_par, n.burn = n.born.out.par,
                 n.tree = n.tree_case[i], n.chain = n.chain_par,
                 prior_list = lb.prior.def,
                 moves.prob = moves.prob_par,
                 cont.unif = cont.unif_par,
                 include.split = incl.split_par,
                 prop_mu = 0, prop_sigma = .2,
                 theta_param_1 = 0, theta_param_2 = 1,
                 var_param_1 = 1, var_param_2 = 2,
                 prior_type = "N",
                 cop_type = fit_cop,
                 adapt = adapt)
  
  fit_one <- switch(method,
                    
                    naive = \(x){
                      tt <- system.time(
                        fit <- do.call(multichain_MCMC_copula,
                                       c(list(X = X_obs.norm[[x]],
                                              U1 = pobs(Y_list[[x]][,1]),
                                              U2 = pobs(Y_list[[x]][,2]),
                                              starting.tree = NULL, n.cores = 1), common)))
                      fit$time <- tt[["elapsed"]]
                      fit
                    },
                    
                    bart2s = \(x) do.call(two_step_MCMC_copula,
                                          c(list(Y1 = Y_list[[x]][,1], Y2 = Y_list[[x]][,2],
                                                 X = X_obs.norm[[x]], X_marg = X_obs.norm[[x]],
                                                 margin_method = "bart", pobs_type = "rank",
                                                 margin_args = list(lb_args = lb_margin_args),
                                                 starting.tree = NULL, n.cores = 1), common)),
                    
                    gam2s = \(x) do.call(two_step_MCMC_copula,
                                         c(list(Y1 = Y_list[[x]][,1], Y2 = Y_list[[x]][,2],
                                                X = X_obs.norm[[x]], X_marg = X_obs.norm[[x]],
                                                margin_method = "gam", pobs_type = "rank",
                                                starting.tree = NULL, n.cores = 1), common)),
                    
                    joint = \(x) do.call(multichain_MCMC_copula_joint,
                                         c(list(Y1 = Y_list[[x]][,1], Y2 = Y_list[[x]][,2],
                                                X = X_obs.norm[[x]], X_marg = X_obs.norm[[x]],
                                                n.tree.marg = n.tree.marg,
                                                prop_sigma_marg = 0.1,
                                                n.cores = 1), common)),
                    
                    stop("Unknown method"))
  
  obj_name <- sim_obj_name(cop, i, m, method, adapt, fit_cop)
  final_file <- file.path(out_dir, paste0(obj_name, ".Rdata"))
  rep_dir <- file.path(out_dir, obj_name)
  
  # whole configuration already finished
  if(skip_done && (file.exists(done_file(obj_name)) || file.exists(final_file))){
    cat('skip (complete)', obj_name, '\n')
    return(invisible(obj_name))
  }
  
  # replicates still to run
  dir.create(rep_dir, showWarnings = FALSE)
  dir.create(file.path(out_dir, "summaries", obj_name), recursive = TRUE, showWarnings = FALSE)
  todo <- 1:R
  if(skip_done) todo <- todo[!rep_is_done(obj_name, todo)]
  cat(obj_name, ':', R - length(todo), 'of', R, 'replicates already done,', length(todo), 'to run\n')
  
  # each worker saves its replicate as soon as it finishes (checkpoint):
  # the small summary (always, if summarise_in_worker) and the full fit (if keep_full_fit).
  # seed.list[x] uses the replicate index, so a resumed run gives the same result
  if(length(todo) > 0){
    mclapply_manual(todo, \(x){
      fit <- fit_one(x)
      if(summarise_in_worker){
        U1 <- U2 <- NULL
        if(method == "naive"){ U1 <- pobs(Y_list[[x]][,1]); U2 <- pobs(Y_list[[x]][,2]) }
        s <- summarise_fit(fit, X = X_obs.norm[[x]], tau_true = get(paste0("tau_true_", i))[[x]][,1],
                           cop_type = fit_cop, n.iter = n.iter_par, n.chain = n.chain_par,
                           n.discard = n.discard_par, U1 = U1, U2 = U2,
                           Y1 = Y_list[[x]][,1], Y2 = Y_list[[x]][,2])
        saveRDS(s, summ_file(obj_name, x))
      }
      if(keep_full_fit || !summarise_in_worker) saveRDS(fit, rep_file(obj_name, x))
      TRUE
    }, mc.cores = min(n.cores_par, length(todo)), seed.list = rep(1,R))
  }
  
  if(all(rep_is_done(obj_name, 1:R))){
    # optional: old combined format (needs all R fits in memory at once)
    if(combine_reps && all(file.exists(rep_file(obj_name, 1:R)))){
      assign(obj_name, lapply(1:R, function(k) readRDS(rep_file(obj_name, k))))
      save(list = obj_name, file = final_file)
      rm(list = obj_name)
      if(!keep_rep_files) unlink(rep_dir, recursive = TRUE)
    }
    file.create(done_file(obj_name))
    cat('done', obj_name, '\n')
  } else {
    cat('WARNING:', obj_name, 'has missing replicates; rerun the script to finish them\n')
  }
  gc()
  
  invisible(obj_name)
}

################################################################################
# gaussian
################################################################################
if(F){
  for (i in case_list) {
    for (m in marg_list) {
      for (adapt in adapt_list) {
        for (method in method_list) {
          run_sim("gauss", i, m, method, adapt)
        }
      }
    }
  }
}

################################################################################
# t
################################################################################
if(F){
  for (i in case_list) {
    for (m in marg_list) {
      for (adapt in adapt_list) {
        for (method in method_list) {
          run_sim("t", i, m, method, adapt)
        }
      }
    }
  }
}

################################################################################
# clayton
################################################################################
if(F){
  for (i in case_list) {
    for (m in marg_list) {
      for (adapt in adapt_list) {
        for (method in method_list) {
          run_sim("clayton", i, m, method, adapt)
        }
      }
    }
  }
}

################################################################################
# Gumbel
################################################################################
if(F){
  for (i in case_list) {
    for (m in marg_list) {
      for (adapt in adapt_list) {
        for (method in method_list) {
          run_sim("gumbel", i, m, method, adapt)
        }
      }
    }
  }
}

################################################################################
# frank
################################################################################
if(F){
  for (i in case_list) {
    for (m in marg_list) {
      for (adapt in adapt_list) {
        for (method in method_list) {
          run_sim("frank", i, m, method, adapt)
        }
      }
    }
  }
}

################################################################################
# misspecified copula family (data from misspec_list$true, fitted with $fit)
# Kendall's tau is defined for every family, so tau(x) can still be compared
# with the truth; the likelihood-based WAIC in the summaries compares the
# misspecified fit with the correctly specified one.
################################################################################
if(run_misspec){
  for (ms in misspec_list) {
    for (i in case_list) {
      for (m in marg_list) {
        for (adapt in adapt_list) {
          for (method in method_list) {
            run_sim(ms[["true"]], i, m, method, adapt, fit_cop = ms[["fit"]])
          }
        }
      }
    }
  }
}

################################################################################
# results table, diagnostics and figures: run ex_2_post_process.R
# (it reads only the small summaries, one replicate at a time)
################################################################################