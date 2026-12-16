#!/usr/bin/env Rscript
# KIT-434: what limpa::dpcDE does with block = ... at the pinned version (read from the installed package), and a toy fit.
suppressPackageStartupMessages({library(limma); library(limpa)})
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(here, "lib.R"))
cat("limma", as.character(packageVersion("limma")), " limpa", as.character(packageVersion("limpa")), " R", as.character(getRversion()), "\n\n")
cat("=== limpa::dpcDE ===\n"); print(limpa::dpcDE)
cat("\n=== limpa:::voomaLmFitWithImputation: lines about the block and the correlation ===\n")
src <- deparse(limpa:::voomaLmFitWithImputation, width.cutoff = 200L)
hit <- grep("block|correlation|Block", src)
cat(paste(sprintf("%4d  %s", hit, src[hit]), collapse = "\n"), "\n")
cat("\n=== full source of limpa:::voomaLmFitWithImputation ===\n"); print(limpa:::voomaLmFitWithImputation)
cat("\n=== limma::lmFit: lines about block and correlation in its result ===\n")
cat(paste(grep("correlation|block", deparse(limma::lmFit, width.cutoff = 200L), value = TRUE), collapse = "\n"), "\n")
cat("\n=== toy fits on the tmt_tech-like mechanism (tau 0.1, sigma 0.1), 1000 features, 150 injections ===\n")
set.seed(434)
d <- kit434_gen_tmt(data.frame(tau = 0.1, sigma = 0.1), 0.1)
mk <- function(Y) {
  colnames(Y) <- paste0("s", seq_len(ncol(Y))); rownames(Y) <- paste0("p", seq_len(nrow(Y)))
  new("EList", list(E = Y + 20, other = list(standard.error = matrix(0.05, nrow(Y), ncol(Y), dimnames = dimnames(Y)),
    n.observations = matrix(1, nrow(Y), ncol(Y), dimnames = dimnames(Y)))))
}
y <- mk(d$Y); des <- d$design; rownames(des) <- colnames(y)
dcu <- suppressWarnings(limma::duplicateCorrelation(d$Y, des, block = d$block))$consensus.correlation
cat("unweighted duplicateCorrelation consensus:", format(dcu), "\n")
fb <- tryCatch(suppressMessages(limpa::dpcDE(y, des, plot = FALSE, block = d$block)), error = function(e) { cat("dpcDE with block failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(fb)) {
  cat("names of the dpcDE fit with a block:", paste(names(fb), collapse = ", "), "\n")
  cat("fit$correlation:", format(fb$correlation), "\n")
  cat("fit$block present:", !is.null(fb$block), "  length", length(fb$block), "\n")
  cat("class", class(fb), "\n")
}
fn <- tryCatch(suppressMessages(limpa::dpcDE(y, des, plot = FALSE, block = NULL)), error = function(e) { cat("dpcDE without block failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(fn)) cat("names of the dpcDE fit without a block:", paste(names(fn), collapse = ", "), "; correlation field: ", format(fn$correlation), "\n")
if (!is.null(fb) && !is.null(fn)) cat("df.residual equal, block vs none:", isTRUE(all.equal(fb$df.residual, fn$df.residual)), "\n")
cat("\n=== non-finite estimate on the limpa route: every unit measured once (block of single members) ===\n")
fs <- tryCatch(suppressMessages(limpa::dpcDE(y, des, plot = FALSE, block = seq_len(ncol(y)))), error = function(e) { cat("dpcDE with singleton blocks failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(fs)) cat("singleton blocks: fit$correlation =", format(fs$correlation), "\n")
cat("\n=== messages printed by dpcDE with a block (correlation per iteration) ===\n")
invisible(limpa::dpcDE(y, des, plot = FALSE, block = d$block))
cat("\n=== the DE step with a stubbed duplicateCorrelation returning -0.479 and NA: what voomaLmFitWithImputation does ===\n")
for (val in c(-0.479, NA_real_)) {
  stub <- function(...) list(consensus.correlation = val)
  r <- tryCatch({
    ns <- asNamespace("limpa")
    env <- new.env(parent = ns); assign("duplicateCorrelation", stub, env)
    f <- limpa:::voomaLmFitWithImputation; environment(f) <- env
    fit <- suppressMessages(f(y = y, design = des, imputed = !y$other$n.observations, predictor = log(y$other$standard.error + 1e-6), plot = FALSE, block = d$block))
    format(fit$correlation)
  }, error = function(e) paste("failed:", conditionMessage(e)))
  cat("duplicateCorrelation stubbed to", format(val), ": the final fit's correlation =", r, "\n")
}
cat("\nDONE\n")
