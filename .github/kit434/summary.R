#!/usr/bin/env Rscript
# KIT-434 D1 summary and the pre-registered rule for t. Usage: summary.R indir outdir
args <- commandArgs(TRUE); indir <- args[[1]]; outdir <- args[[2]]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
files <- list.files(indir, pattern = "^sim-counted-.*\\.tsv$", recursive = TRUE, full.names = TRUE)
d <- do.call(rbind, lapply(files, utils::read.delim))
cat(sprintf("%d files, %d data sets, %d scenarios, %d scenario-arms\n", length(files), nrow(d), length(unique(d$scenario)), nrow(unique(d[c("scenario", "de_share")]))))
TS <- c(0, 0.05, 0.10); measures <- c("null_rate", "fdp", "power", "calls", "false_calls")
pick <- function(d, m, t) ifelse(is.finite(d$estimate) & d$estimate <= t, d[[paste0("A_", m)]], d[[paste0("B_", m)]])
rows <- list()
for (key in split(d, list(d$scenario, d$de_share), drop = TRUE)) {
  base <- key[1, c("scenario", "family", "rho_true", "de_share", "n_blocks")]
  fits <- list(unblocked = function(m) key[[paste0("A_", m)]], blocked = function(m) key[[paste0("B_", m)]], averaged = function(m) key[[paste0("C_", m)]])
  for (t in TS) fits[[sprintf("rule_t%.2f", t)]] <- local({ tt <- t; function(m) pick(key, m, tt) })
  for (nm in names(fits)) {
    r <- base; r$fit <- nm; r$n_datasets <- nrow(key)
    for (m in measures) { v <- fits[[nm]](m); r[[m]] <- mean(v, na.rm = TRUE); r[[paste0(m, "_se")]] <- stats::sd(v, na.rm = TRUE) / sqrt(sum(is.finite(v))) }
    r$estimate_mean <- mean(key$estimate, na.rm = TRUE); r$estimate_sd <- stats::sd(key$estimate, na.rm = TRUE)
    for (t in TS) r[[sprintf("share_estimate_le_%.2f", t)]] <- mean(key$estimate <= t, na.rm = TRUE)
    r$df_equal_all <- all(key$df_equal, na.rm = TRUE)
    rows[[length(rows) + 1L]] <- r
  }
}
S <- do.call(rbind, rows); rownames(S) <- NULL
utils::write.table(S, file.path(outdir, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
options(width = 250)
show <- function(sub, cols) { print(sub[, cols], digits = 3, row.names = FALSE) }
cols <- c("scenario", "de_share", "fit", "null_rate", "null_rate_se", "fdp", "power", "estimate_mean", "share_estimate_le_0.00", "share_estimate_le_0.05", "share_estimate_le_0.10")
cat("\n== Null rate at p < 0.05 (nominal 0.05), FDP at BH 0.05, power; by scenario, arm (de_share) and fit ==\n")
show(S[order(S$scenario, S$de_share, S$fit), ], cols)
# pre-registered rule: t = 0 unless a candidate t > 0 lowers the worst null rate of the rule fit by at least 0.002
# without taking any scenario-arm above 0.06 that t = 0 left at or below 0.06
lib <- 0.06
R <- S[S$fit %in% sprintf("rule_t%.2f", TS), c("scenario", "de_share", "fit", "null_rate")]
w <- stats::aggregate(null_rate ~ fit, R, max)
cat("\n== Worst null rate of each rule fit over all scenario-arms ==\n"); print(w, digits = 4, row.names = FALSE)
r0 <- R[R$fit == "rule_t0.00", ]
chosen <- 0; why <- character()
for (t in TS[-1]) {
  rt <- R[R$fit == sprintf("rule_t%.2f", t), ]
  worst_ok <- w$null_rate[w$fit == sprintf("rule_t%.2f", t)] < w$null_rate[w$fit == "rule_t0.00"] - 0.002
  m <- merge(r0, rt, by = c("scenario", "de_share"), suffixes = c("_0", "_t"))
  newly <- m[m$null_rate_t > lib & m$null_rate_0 <= lib, ]
  why <- c(why, sprintf("t = %.2f: worst %.4f vs %.4f at t = 0 (lowers by 0.002 or more: %s); scenario-arms newly above %.2f: %d", t,
    w$null_rate[w$fit == sprintf("rule_t%.2f", t)], w$null_rate[w$fit == "rule_t0.00"], worst_ok, lib, nrow(newly)))
  if (chosen == 0 && worst_ok && nrow(newly) == 0L) chosen <- t
}
lines <- c(sprintf("RULE RESULT: t = %.2f", chosen), why,
  sprintf("scenario-arms above %.2f under the chosen rule: %s", lib,
    paste(sprintf("%s/arm %g (%.4f)", R$scenario[R$fit == sprintf("rule_t%.2f", chosen) & R$null_rate > lib], R$de_share[R$fit == sprintf("rule_t%.2f", chosen) & R$null_rate > lib], R$null_rate[R$fit == sprintf("rule_t%.2f", chosen) & R$null_rate > lib]), collapse = "; ")),
  sprintf("df.residual of the blocked fit equal to the unblocked fit in every data set: %s", all(d$df_equal, na.rm = TRUE)),
  sprintf("data sets without a finite estimate: %d", sum(!is.finite(d$estimate))))
writeLines(lines, file.path(outdir, "rule-result.txt")); cat("\n", paste(lines, collapse = "\n"), "\n", sep = "")
