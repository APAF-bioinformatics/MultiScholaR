#!/usr/bin/env Rscript
# KIT-434 D1 summary and the pre-registered rule for t. Usage: summary.R indir outdir
args <- commandArgs(TRUE); indir <- args[[1]]; outdir <- args[[2]]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
files <- list.files(indir, pattern = "^sim-counted-.*\\.tsv$", recursive = TRUE, full.names = TRUE)
d <- do.call(rbind, lapply(files, utils::read.delim))
cat(sprintf("%d files, %d data sets, %d scenarios, %d scenario-arms\n", length(files), nrow(d), length(unique(d$scenario)), nrow(unique(d[c("scenario", "de_share")]))))
TS <- c(0, 0.05, 0.10); measures <- c("null_rate", "fdp", "power", "calls", "false_calls")
# D434-01 (owner B1, VAL-998): the rule fit takes the averaged fit (C) when the estimate is at or below t, else the blocked fit (B)
pick <- function(d, m, t) ifelse(is.finite(d$estimate) & d$estimate <= t, d[[paste0("C_", m)]], d[[paste0("B_", m)]])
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
# pre-registered rule (per scenario-arm form, coordinator decision 2026-12-16): t = 0 unless a candidate t > 0 lowers by
# 0.002 or more the null rate of at least one scenario-arm that is above 0.06 at t = 0, and takes no scenario-arm above
# 0.06 that t = 0 left at or below 0.06; the smaller qualifying candidate wins.
lib <- 0.06
R <- S[S$fit %in% sprintf("rule_t%.2f", TS), c("scenario", "de_share", "fit", "null_rate")]
w <- stats::aggregate(null_rate ~ fit, R, max)
cat("\n== Worst null rate of each rule fit over all scenario-arms ==\n"); print(w, digits = 4, row.names = FALSE)
r0 <- R[R$fit == "rule_t0.00", ]
chosen <- 0; why <- character()
for (t in TS[-1]) {
  rt <- R[R$fit == sprintf("rule_t%.2f", t), ]
  m <- merge(r0, rt, by = c("scenario", "de_share"), suffixes = c("_0", "_t"))
  helped <- m[m$null_rate_0 > lib & m$null_rate_0 - m$null_rate_t >= 0.002, ]
  newly <- m[m$null_rate_t > lib & m$null_rate_0 <= lib, ]
  why <- c(why, sprintf("t = %.2f: scenario-arms above %.2f at t = 0 lowered by 0.002 or more: %d; scenario-arms newly above %.2f: %d; worst null rate %.4f (t = 0: %.4f)", t,
    lib, nrow(helped), lib, nrow(newly), w$null_rate[w$fit == sprintf("rule_t%.2f", t)], w$null_rate[w$fit == "rule_t0.00"]))
  if (chosen == 0 && nrow(helped) > 0L && nrow(newly) == 0L) chosen <- t
}
lines <- c(sprintf("RULE RESULT: t = %.2f", chosen), why,
  sprintf("scenario-arms above %.2f under the chosen rule: %s", lib,
    paste(sprintf("%s/arm %g (%.4f)", R$scenario[R$fit == sprintf("rule_t%.2f", chosen) & R$null_rate > lib], R$de_share[R$fit == sprintf("rule_t%.2f", chosen) & R$null_rate > lib], R$null_rate[R$fit == sprintf("rule_t%.2f", chosen) & R$null_rate > lib]), collapse = "; ")),
  sprintf("C1 check (D434-06): scenario-arms where the blocked fit is above %.2f and the mean estimate is positive: %s", lib,
    paste(sprintf("%s/arm %g (null %.4f, estimate %.3f)", S$scenario[S$fit == "blocked" & S$null_rate > lib & S$estimate_mean > 0], S$de_share[S$fit == "blocked" & S$null_rate > lib & S$estimate_mean > 0],
      S$null_rate[S$fit == "blocked" & S$null_rate > lib & S$estimate_mean > 0], S$estimate_mean[S$fit == "blocked" & S$null_rate > lib & S$estimate_mean > 0]), collapse = "; ")),
  sprintf("averaged fit above %.2f (null rate) in: %s", lib, paste(sprintf("%s/arm %g (%.4f)", S$scenario[S$fit == "averaged" & S$null_rate > lib], S$de_share[S$fit == "averaged" & S$null_rate > lib], S$null_rate[S$fit == "averaged" & S$null_rate > lib]), collapse = "; ")),
  sprintf("df.residual of the blocked fit equal to the unblocked fit in every data set: %s", all(d$df_equal, na.rm = TRUE)),
  sprintf("data sets without a finite estimate: %d", sum(!is.finite(d$estimate))))
writeLines(lines, file.path(outdir, "rule-result.txt")); cat("\n", paste(lines, collapse = "\n"), "\n", sep = "")
