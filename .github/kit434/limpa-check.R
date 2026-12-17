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
  # standard errors vary by feature and sample and the observation counts vary (as in a DPC quantification); a constant
  # standard error gave df.residual 0 in the first toy (VAL-54: an instrument defect of the toy, no result)
  colnames(Y) <- paste0("s", seq_len(ncol(Y))); rownames(Y) <- paste0("p", seq_len(nrow(Y)))
  se <- matrix(0.05 * exp(stats::rnorm(length(Y), 0, 0.4)), nrow(Y), ncol(Y), dimnames = dimnames(Y))
  nobs <- matrix(sample.int(8L, length(Y), replace = TRUE), nrow(Y), ncol(Y), dimnames = dimnames(Y))
  new("EList", list(E = Y + 20, other = list(standard.error = se, n.observations = nobs)))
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
cat("\n=== D434-05: the unit-level EList (averaging, owner B1 VAL-998): dpcDE(block = NULL) and the exact-SE style refit ===\n")
# Predictions written before the run: (1) dpcDE accepts the unit EList; (2) with no block its fit has correlation NULL or NA;
# (3) a refit with a re-parameterised design works; (4) over 20 data sets of the tmt-like (0.1, 0.1) generator the blocked
# dpcDE fit has a null rate at p < 0.05 above 0.06 and the averaged one 0.03 to 0.06.
unit_elist <- function(y, block) {
  m <- as.numeric(table(block)[as.character(sort(unique(block)))])
  rs <- function(M) rowsum(t(M), block)
  E <- t(rs(y$E) / m)
  se <- t(sqrt(rs(y$other$standard.error^2)) / m)   # standard error of a mean of independent replicate estimates
  nobs <- t(rs(y$other$n.observations))             # observations summed; a unit is imputed only when all replicates are
  colnames(E) <- colnames(se) <- colnames(nobs) <- paste0("u", sort(unique(block))); rownames(E) <- rownames(se) <- rownames(nobs) <- rownames(y$E)
  new("EList", list(E = E, other = list(standard.error = se, n.observations = nobs)))
}
null_rate <- function(fit, cm) { p <- limma::eBayes(limma::contrasts.fit(fit, cm))$p.value; mean(p < 0.05) }
yu <- unit_elist(y, d$block); desu <- d$design_unit; rownames(desu) <- colnames(yu)
fa <- tryCatch(suppressMessages(limpa::dpcDE(yu, desu, plot = FALSE, block = NULL)), error = function(e) { cat("dpcDE on the unit EList failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(fa)) {
  cat("unit fit: coefficients", ncol(fa$coefficients), " df.residual", unique(fa$df.residual)[1], " correlation field:", format(fa$correlation), "\n")
  gl <- factor(rep(rep(1:4, length.out = 10), 5)); mx <- factor(rep(1:5, each = 10))
  des2 <- stats::model.matrix(~ gl + mx); rownames(des2) <- colnames(yu)
  f2 <- tryCatch(suppressMessages(limpa::dpcDE(yu, des2, plot = FALSE, block = NULL)), error = function(e) { cat("re-parameterised refit failed:", conditionMessage(e), "\n"); NULL })
  if (!is.null(f2)) cat("re-parameterised refit: coefficients", ncol(f2$coefficients), " df.residual", unique(f2$df.residual)[1], "\n")
}
cat("\n=== null check, 20 data sets of the tmt-like (0.1, 0.1) generator, blocked dpcDE against the averaged unit dpcDE ===\n")
nb <- na <- rep(NA_real_, 20L)
for (i in seq_len(20L)) {
  set.seed(434700L + i); di <- kit434_gen_tmt(data.frame(tau = 0.1, sigma = 0.1), 0)
  yi <- mk(di$Y); dsi <- di$design; rownames(dsi) <- colnames(yi)
  yui <- unit_elist(yi, di$block); dui <- di$design_unit; rownames(dui) <- colnames(yui)
  nb[i] <- tryCatch(null_rate(suppressMessages(limpa::dpcDE(yi, dsi, plot = FALSE, block = di$block)), kit434_contrast_matrix(dsi)), error = function(e) NA_real_)
  na[i] <- tryCatch(null_rate(suppressMessages(limpa::dpcDE(yui, dui, plot = FALSE, block = NULL)), kit434_contrast_matrix(dui)), error = function(e) NA_real_)
}
cat(sprintf("blocked dpcDE: mean null rate %.4f (sd %.4f, %d of 20 fitted); averaged unit dpcDE: mean null rate %.4f (sd %.4f, %d of 20 fitted)\n",
  mean(nb, na.rm = TRUE), stats::sd(nb, na.rm = TRUE), sum(is.finite(nb)), mean(na, na.rm = TRUE), stats::sd(na, na.rm = TRUE), sum(is.finite(na))))

cat("\nDONE\n")
