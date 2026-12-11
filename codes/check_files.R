# ---- diagnose why fits are not found --------------------------------------
# Run from the same folder (working directory) you run ex_2_post_process.R from,
# after the settings block of ex_2_post_process.R has been run.
cat("working directory:", getwd(), "\n")
od <- normalizePath(out_dir, mustWork = FALSE)
cat("out_dir          :", od, " exists:", dir.exists(od), "\n\n")

nm <- function(cop, i, m, method, adapt, fit_cop = cop)
  paste0(cop, if(fit_cop != cop) paste0("_fit", fit_cop) else "", "_",
         method, "_mcmc_", i, "_marg_", m, "_tree_", n.tree_case[i], if(adapt) "_adapt" else "")

pairs <- data.frame(copula = cop_list, fit = cop_list, stringsAsFactors = FALSE)
if(exists("run_misspec") && run_misspec)
  pairs <- rbind(pairs, data.frame(copula = sapply(misspec_list, `[[`, "true"),
                                   fit = sapply(misspec_list, `[[`, "fit"), stringsAsFactors = FALSE))
g <- merge(pairs, expand.grid(method = method_list, adapt = adapt_list, marg = marg_list,
                              case = case_list, stringsAsFactors = FALSE))
g$expected <- mapply(nm, g$copula, g$case, g$marg, g$method, g$adapt, g$fit)
g$rep_files <- sapply(g$expected, function(o) length(list.files(file.path(od, o), pattern = "^rep_\\d+\\.rds$")))
g$summaries <- sapply(g$expected, function(o) length(list.files(file.path(od, "summaries", o), pattern = "^rep_\\d+\\.rds$")))
g$rdata <- sapply(g$expected, function(o) any(file.exists(file.path(c(od, getwd()), paste0(o, ".Rdata")))))
print(g[, c("expected", "rep_files", "summaries", "rdata")], row.names = FALSE)

# folders / .Rdata on disk that match no expected name (usually a naming mismatch:
# case, marg, number of trees, _adapt suffix, or _fit<family>)
on_disk <- c(list.dirs(od, recursive = FALSE, full.names = FALSE),
             sub("\\.Rdata$", "", list.files(c(od, getwd()), pattern = "_mcmc_.*\\.Rdata$")))
on_disk <- setdiff(unique(on_disk), c("summaries", "figures", "figures_paper"))
extra <- setdiff(on_disk, g$expected)
if(length(extra)){
  cat("\nOn disk but not expected by the current settings:\n")
  for(e in extra){
    close <- g$expected[which.min(adist(e, g$expected))]
    cat(" ", e, " (", length(list.files(file.path(od, e), pattern = "^rep_")), " rep files)",
        "   closest expected: ", close, "\n", sep = "")
  }
}
if(any(g$rep_files > 0 & g$rep_files < R))
  cat("\nNote: some configurations have fewer than R =", R, "replicate files.\n")