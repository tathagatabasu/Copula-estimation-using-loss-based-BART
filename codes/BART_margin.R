################################################################################
# Loss-based BART for a continuous response (used for the conditional margins)
#
#   Y_i = sum_t g(x_i; T_t, M_t) + e_i,   e_i ~ N(0, sigma^2)
#   T_t ~ loss-based tree prior (Serafini et al., joint.prior.new.tree)
#   mu_tl ~ N(mean.prior, var.prior),   sigma^2 ~ InvGamma(nu/2, nu*lambda/2)
#
# Ported from the loss-based BART implementation of
#   https://github.com/Serra314/Loss_based_for_BART  (diabetes_application/BART_binary.R)
# The original code is probit BART (latent Z with error sd fixed to 1). Here the
# same backfitting / tree-step / acceptance structure is kept, with two changes for
# a continuous response:
#   * the Gaussian likelihood and the conjugate leaf update use sigma instead of 1;
#   * sigma^2 gets a Gibbs update (conjugate inverse-gamma), as in Chipman et al. (2010).
#
# All tree utilities (moves, split rules, loss-based prior, transition probabilities)
# are the ones already in this code base. New functions carry the prefix lbm_
# ("loss-based margin") so nothing existing is overwritten.
################################################################################

# ---- leaf values -------------------------------------------------------------

# conjugate draw of a leaf value given the partial residuals at the leaf
lbm_sample_leaf <- function(res, sigma2, mean.prior, var.prior){
  n <- length(res)
  post.var <- 1 / (n / sigma2 + 1 / var.prior)
  post.mean <- post.var * (sum(res) / sigma2 + mean.prior / var.prior)
  rnorm(1, post.mean, sqrt(post.var))
}

lbm_res_at_node <- function(tree_top, node.idx, X, res){
  obs.at.node <- get_obs_at_node(node.idx = node.idx, X = X, tree_top = tree_top, X.orig = X)
  res[as.numeric(rownames(obs.at.node))]
}

lbm_set_leaf <- function(node.idx, tree_top, value){
  if(is.null(tree_top$left) & is.null(tree_top$right)){
    if(tree_top$node.idx == node.idx) tree_top$value <- value
    return(tree_top)
  }
  list(left = lbm_set_leaf(node.idx, tree_top$left, value),
       right = lbm_set_leaf(node.idx, tree_top$right, value),
       node.idx = tree_top$node.idx, cond = tree_top$cond)
}

# draw all leaf values from their full conditionals
lbm_assign_leaves <- function(tree_top, X, res, sigma2, mean.prior, var.prior){
  for(node.idx in get_terminal_nodes_idx(tree_top)){
    r <- lbm_res_at_node(tree_top, node.idx, X, res)
    tree_top <- lbm_set_leaf(node.idx, tree_top, lbm_sample_leaf(r, sigma2, mean.prior, var.prior))
  }
  tree_top
}

lbm_loglik <- function(tree_top, res, X, sigma2){
  sum(dnorm(res, mean = get_value_tree(tree_top, X), sd = sqrt(sigma2), log = TRUE))
}

# ---- grow / prune (as grow_move_probit / prune_move_probit, with sigma) ------

lbm_grow_move <- function(tree_top, X, res, sigma2, mean.prior, var.prior,
                          cont.unif = TRUE, obs.per.term = 1){
  term.node.idx <- get_terminal_nodes_idx(tree_top)
  nobs.at.nodes <- vapply(term.node.idx, \(x) nrow(get_obs_at_node(node.idx = x, X = X, tree_top = tree_top, X.orig = X)), 0)
  term.node.idx <- term.node.idx[nobs.at.nodes > 1]
  check.valid.idx <- vapply(term.node.idx, \(x) check_grow_valid(x, tree_top, X), TRUE)
  term.node.idx <- term.node.idx[check.valid.idx]
  
  if(length(term.node.idx) == 0){
    return(list(tree = tree_top, node.idx = NULL, move = 'grow', valid.pred = NULL, valid.split = NULL))
  }
  grow.idx <- if(length(term.node.idx) > 1) sample(term.node.idx, 1) else term.node.idx
  
  new.cond.list <- gen_node_condition(grow.idx, tree_top, X, obs.per.term, cont.unif = cont.unif, for.grow = TRUE)
  obs.at.node <- new.cond.list$obs.at.node
  res.at.parent <- res[as.numeric(rownames(obs.at.node))]
  if(is.numeric(new.cond.list$cond$x.val)){
    idx.left <- obs.at.node[, new.cond.list$cond$x.idx] <= new.cond.list$cond$x.val
  } else {
    idx.left <- obs.at.node[, new.cond.list$cond$x.idx] %in% new.cond.list$cond$x.val
  }
  
  tree_top_grow <- grow_terminal(node.idx = grow.idx, tree_top = tree_top,
                                 new.cond = new.cond.list$cond,
                                 value.l = lbm_sample_leaf(res.at.parent[idx.left], sigma2, mean.prior, var.prior),
                                 value.r = lbm_sample_leaf(res.at.parent[!idx.left], sigma2, mean.prior, var.prior))
  tree_top_grow <- assign_node_idx(tree_top_grow)
  
  list(tree = tree_top_grow, node.idx = grow.idx, move = 'grow',
       valid.pred = new.cond.list$valid.pred, valid.split = new.cond.list$valid.split)
}

lbm_prune_move <- function(tree_top, X, res, sigma2, mean.prior, var.prior){
  prune.node.idx <- get_prune_idx(tree_top)
  prune.idx <- if(length(prune.node.idx) == 1) prune.node.idx else sample(prune.node.idx, 1)
  r <- lbm_res_at_node(tree_top, prune.idx, X, res)
  tree_top_prune <- prune_terminal(node.idx = prune.idx, tree_top = tree_top,
                                   value.node = lbm_sample_leaf(r, sigma2, mean.prior, var.prior))
  tree_top_prune <- assign_node_idx(tree_top_prune)
  list(tree = tree_top_prune, move = 'prune', node.idx = prune.idx, prune.node.idx = prune.node.idx)
}

# ---- acceptance (as acceptance.prob.list_probit, with sigma) -----------------

lbm_acceptance <- function(move_list, old.tree, X, res, sigma2, prior_input_list,
                           include.split, cont.unif = TRUE){
  if(identical(move_list$tree, old.tree)){
    return(list(prior.ratio = 1, lik.ratio = 1, trans.ratio = 1, alpha = 1))
  }
  prior.old <- prior_input_list$fun(old.tree, prior_input_list$param[1], prior_input_list$param[2]) *
    prior.split.rule(old.tree, X, cont.unif = cont.unif)
  prior.new <- prior_input_list$fun(move_list$tree, prior_input_list$param[1], prior_input_list$param[2]) *
    prior.split.rule(move_list$tree, X, cont.unif = cont.unif)
  
  log.lik.old <- lbm_loglik(old.tree, res, X, sigma2)
  log.lik.new <- lbm_loglik(move_list$tree, res, X, sigma2)
  
  if(move_list$move %in% c('swap', 'change')){
    prob.old.to.new <- 1
    prob.new.to.old <- 1
  } else if(move_list$move == 'grow'){
    prob.old.to.new <- transition.p.grow(move_list, include.split = include.split)
    prob.new.to.old <- transition.p.grow.reverse(move_list)
  } else if(move_list$move == 'prune'){
    prob.old.to.new <- transition.p.prune(move_list)
    prob.new.to.old <- transition.p.prune.reverse(move_list, old.tree, X, obs.per.term = 1,
                                                  include.split = include.split)
  } else stop('Unknown move')
  
  prior.ratio <- prior.new / prior.old
  lik.ratio <- exp(log.lik.new - log.lik.old)
  trans.ratio <- prob.new.to.old / prob.old.to.new
  acc.prob <- prior.ratio * lik.ratio * trans.ratio
  if(!is.finite(acc.prob)) acc.prob <- 0
  list(prior.ratio = prior.ratio, lik.ratio = lik.ratio, trans.ratio = trans.ratio, alpha = min(1, acc.prob))
}

# ---- one tree step (as tree_step_probit) -------------------------------------

lbm_tree_step <- function(move.type, old_tree, X, res, sigma2, mean.prior, var.prior,
                          prior_list, cont.unif = TRUE, include.split,
                          obs.per.term = 1, empty.count.lim = 10){
  empty.flag <- TRUE
  empty.count <- 0
  while(empty.flag & (empty.count <= empty.count.lim)){
    move.list <- switch(move.type,
                        swap = swap_move_copula(old_tree),
                        change = change_move_copula(tree_top = old_tree, X = X,
                                                    obs.per.term = obs.per.term, cont.unif = cont.unif),
                        grow = lbm_grow_move(old_tree, X, res, sigma2, mean.prior, var.prior,
                                             cont.unif = cont.unif, obs.per.term = obs.per.term),
                        prune = lbm_prune_move(old_tree, X, res, sigma2, mean.prior, var.prior))
    nobs.per.term <- vapply(get_terminal_nodes_idx(move.list$tree),
                            \(x) nrow(get_obs_at_node(node.idx = x, X = X, tree_top = move.list$tree, X.orig = X)), 0)
    if(sum(nobs.per.term == 0) > 0) empty.count <- empty.count + 1 else empty.flag <- FALSE
  }
  if(empty.count > empty.count.lim) return('empty count exceeded')
  
  acc <- lbm_acceptance(move.list, old_tree, X, res, sigma2, prior_list, include.split, cont.unif)
  accepted <- runif(1) <= acc$alpha
  list(tree = if(accepted) move.list$tree else old_tree,
       acc.prob = acc$alpha, accepted = accepted)
}

lbm_pick_move <- function(depth, moves.prob){
  if(depth == 0) return('grow')
  if(depth == 1) return(sample(c('change', 'grow'), 1, prob = c(0.8, 0.2)))
  if(is.null(moves.prob)) moves.prob <- c(0.4, 0.4, 0.1, 0.1)
  sample(c('swap', 'change', 'grow', 'prune'), 1, prob = moves.prob)
}

# ---- one backfitting step for one tree (as BART_single_step in BART_binary.R) ----

lbm_single_step <- function(X, res, sigma2, mean.prior, var.prior, prior_list,
                            moves.prob = NULL, starting.tree = NULL,
                            cont.unif = TRUE, include.split){
  if(is.null(starting.tree)){
    rt_old <- generate_random_binary_tree_depth_free(1)
    rt_old <- assign_node_idx(rt_old)
    rt_old <- assign_split_rules(rt_old, X)
    rt_old <- lbm_assign_leaves(rt_old, X, res, sigma2, mean.prior, var.prior)
  } else {
    rt_old <- starting.tree
  }
  
  repeat{
    move.type <- lbm_pick_move(get_depth(rt_old), moves.prob)
    step <- lbm_tree_step(move.type, rt_old, X, res, sigma2, mean.prior, var.prior,
                          prior_list, cont.unif = cont.unif, include.split = include.split)
    if(is.list(step)) break
  }
  # Gibbs update of all leaf values given the (possibly new) tree
  new.tree <- lbm_assign_leaves(step$tree, X, res, sigma2, mean.prior, var.prior)
  list(tree = new.tree, move = move.type, accepted = step$accepted)
}

# ---- full sampler -----------------------------------------------------------

#   Y, X        : response and covariate matrix
#   n.tree      : number of trees
#   prior.list  : loss-based tree prior, list(fun = joint.prior.new.tree, param = c(omega, gamma))
#   k           : leaf prior scale (Chipman et al. calibration on the standardised Y)
#   nu, q       : sigma^2 ~ InvGamma(nu/2, nu*lambda/2) with P(sigma < sigma_hat) = q
MCMC_loss_based_BART <- function(Y, X,
                                 n.tree = 10,
                                 n.iter = 1500,
                                 n.burn = 500,
                                 prior.list = list(fun = joint.prior.new.tree, param = c(1.5618883, 0.6293944)),
                                 moves.prob = c(0.1, 0.4, 0.25, 0.25),
                                 include.split = TRUE,
                                 cont.unif = TRUE,
                                 k = 2,
                                 nu = 3, q = 0.9,
                                 store.trees = FALSE,
                                 verbose = 0){
  X <- as.matrix(X)
  rownames(X) <- seq_len(nrow(X))
  n <- length(Y)
  
  # standardise
  y_center <- mean(Y); y_scale <- sd(Y)
  ys <- (Y - y_center) / y_scale
  
  # leaf prior: sum of n.tree leaves has sd = range(ys) / (2 k)
  mean.prior <- 0
  var.prior <- (diff(range(ys)) / (2 * k))^2 / n.tree
  
  # sigma^2 prior calibrated on a linear-model residual sd
  sigma_hat <- tryCatch(sd(residuals(lm(ys ~ X))), error = function(e) 1)
  lambda <- sigma_hat^2 * qchisq(1 - q, nu) / nu
  sigma2 <- sigma_hat^2
  
  tree.list <- vector("list", n.tree)
  pred.mat <- matrix(0, n, n.tree)
  idx.tree.vec <- seq_len(n.tree)
  
  mu_out <- matrix(NA_real_, n.iter, n)
  sigma_out <- rep(NA_real_, n.iter)
  acc_out <- matrix(NA, n.iter, n.tree)
  trees_out <- if(store.trees) vector("list", n.iter) else NULL
  
  st_time <- Sys.time()
  for(idx.iter in seq_len(n.iter)){
    for(t in idx.tree.vec){
      res <- ys - rowSums(pred.mat[, idx.tree.vec != t, drop = FALSE])
      step <- lbm_single_step(X, res, sigma2, mean.prior, var.prior, prior.list,
                              moves.prob = moves.prob, starting.tree = tree.list[[t]],
                              cont.unif = cont.unif, include.split = include.split)
      tree.list[[t]] <- step$tree
      pred.mat[, t] <- get_value_tree(step$tree, X)
      acc_out[idx.iter, t] <- step$accepted
    }
    f <- rowSums(pred.mat)
    sigma2 <- 1 / rgamma(1, shape = (nu + n) / 2, rate = (nu * lambda + sum((ys - f)^2)) / 2)
    
    mu_out[idx.iter, ] <- y_center + y_scale * f
    sigma_out[idx.iter] <- y_scale * sqrt(sigma2)
    if(store.trees) trees_out[[idx.iter]] <- tree.list
    if(verbose > 0 && idx.iter %% verbose == 0)
      cat('LB-BART iter', idx.iter, '| sigma', round(sigma_out[idx.iter], 3), '\n')
  }
  
  keep <- (n.burn + 1):n.iter
  list(mu = colMeans(mu_out[keep, , drop = FALSE]),
       sigma = mean(sigma_out[keep]),
       mu_draws = mu_out, sigma_draws = sigma_out,
       acceptance = acc_out, trees = trees_out,
       y_center = y_center, y_scale = y_scale,
       time = as.numeric(difftime(Sys.time(), st_time, units = "secs")))
}