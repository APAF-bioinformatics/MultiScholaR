#!/usr/bin/env Rscript
# KIT-434 D1 simulation. Usage: sim.R mode(lifecycle|counted) shard nshards outdir cores [reps]
args <- commandArgs(TRUE)
mode <- args[[1]]; shard <- as.integer(args[[2]]); nshards <- as.integer(args[[3]]); outdir <- args[[4]]; cores <- as.integer(args[[5]])
reps <- if (length(args) >= 6) as.integer(args[[6]]) else if (mode == "lifecycle") 2L else 80L
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "lib.R"))
suppressPackageStartupMessages(library(limma))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
sc <- kit434_scenarios()
if (mode == "lifecycle") sc <- sc[sc$id %in% c("exch_rho+0.00_n6", "exch_rho+0.30_n6", "neg_rho-0.40_n6", "tmt_tau0.1_sig0.1", "neg_rho-0.40_n6_miss20", "tmt_tau0.1_sig0.1_miss20", "neg_rho-0.40_n6_m23"), ]
units <- expand.grid(index = sc$index, arm = seq_along(KIT434_DE_SHARES))
units <- units[order(units$arm, units$index), ]
units <- units[(seq_len(nrow(units)) - 1L) %% nshards == shard - 1L, ]
tasks <- expand.grid(u = seq_len(nrow(units)), rep = seq_len(reps))
cat(sprintf("mode %s shard %d/%d: %d scenario-arms x %d data sets = %d tasks on %d cores; limma %s\n", mode, shard, nshards,
  nrow(units), reps, nrow(tasks), cores, as.character(packageVersion("limma"))))
run_task <- function(i) {
  u <- units[tasks$u[i], ]; s <- sc[sc$index == u$index, ]
  seed <- 434000L + u$index * 1000L + u$arm * 500L + tasks$rep[i]   # fixed before the first run
  r <- tryCatch(kit434_one_dataset(s, KIT434_DE_SHARES[u$arm], seed), error = function(e) {
    cat("ERROR", s$id, seed, conditionMessage(e), "\n"); NULL })
  r
}
t0 <- proc.time()[["elapsed"]]
res <- parallel::mclapply(seq_len(nrow(tasks)), run_task, mc.cores = cores, mc.preschedule = FALSE)
ok <- !vapply(res, is.null, NA)
cat(sprintf("finished %d of %d tasks in %.1f s wall\n", sum(ok), length(ok), proc.time()[["elapsed"]] - t0))
out <- do.call(rbind, res[ok])
utils::write.table(out, file.path(outdir, sprintf("sim-%s-%02d.tsv", mode, shard)), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("mean seconds per data set %.2f (sum %.1f core-s)\n", mean(out$seconds), sum(out$seconds)))
if (mode == "lifecycle") {
  agg <- stats::aggregate(cbind(estimate, A_null_rate, B_null_rate, C_null_rate, A_fdp, B_fdp, A_power, B_power) ~ scenario + de_share, out,
    function(x) mean(x, na.rm = TRUE), na.action = stats::na.pass)
  print(agg, digits = 3); cat("df.residual equal in all data sets with a blocked fit:", all(out$df_equal, na.rm = TRUE), "\n")
}
if (any(!ok)) quit(status = 2L)
