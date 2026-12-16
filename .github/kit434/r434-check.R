#!/usr/bin/env Rscript
# KIT-434 R434-01 check (coordinator ruling option A): the averaged fit with ONE unit design row (the mean of the unit's
# injection rows) when a model column varies within units (an injection-level covariate with a true effect), 20 percent
# missing values and m = 2 or 3. Prediction written before dispatch: mean null rate at p < 0.05 over the 40 data sets between
# 0.040 and 0.060. Pass rule: the mean null rate is at or below 0.06 (the pre-registered bound). A failure switches to option B
# (the design per observed-replicate pattern); no further check. Uses the package's own averaging functions.
suppressPackageStartupMessages({library(limma); library(MultiScholaR)})
out <- commandArgs(TRUE)[[1]]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
avg_data <- getFromNamespace("averageReplicateData", "MultiScholaR"); avg_design <- getFromNamespace("averageReplicateDesign", "MultiScholaR")
G <- 1000L; U <- 24L; m <- 3L
one <- function(seed) {
  set.seed(seed)
  group_u <- rep(1:4, each = 6L); unit <- rep(seq_len(U), each = m); group_s <- group_u[unit]
  L <- chol((1 - -0.4) * diag(m) + -0.4 * matrix(1, m, m))
  sd_f <- 0.5 * exp(rnorm(G, 0, 0.4))
  Y <- matrix(0, G, U * m)
  for (u in seq_len(U)) Y[, (u - 1L) * m + seq_len(m)] <- matrix(rnorm(G * m), G, m) %*% L
  Y <- Y * sd_f
  w <- rnorm(U * m)                                    # injection-level covariate, varies within units
  Y <- Y + outer(0.5 * sd_f, w)                        # true effect on every feature
  lose <- seq(3L, U * m, by = 6L)                      # every second unit loses its last replicate (m = 2 or 3)
  Y <- Y[, -lose]; unit <- unit[-lose]; group_s <- group_s[-lose]; w <- w[-lose]
  Y[matrix(runif(length(Y)) < 0.2, nrow(Y))] <- NA_real_
  colnames(Y) <- paste0("S", seq_len(ncol(Y)))
  X <- model.matrix(~ 0 + factor(group_s) + w); colnames(X) <- c(paste0("g", 1:4), "w"); rownames(X) <- colnames(Y)
  uid <- stats::setNames(paste0("unit::", unit), colnames(Y))
  fit <- lmFit(avg_data(Y, uid), avg_design(X, uid))
  cm <- matrix(0, 5L, 6L); pairs <- combn(4L, 2L); for (k in 1:6) { cm[pairs[1, k], k] <- 1; cm[pairs[2, k], k] <- -1 }
  p <- eBayes(contrasts.fit(fit, cm))$p.value
  c(null_rate = mean(p < 0.05, na.rm = TRUE), seconds = 0)
}
res <- t(vapply(434900L + 1:40, one, c(null_rate = 0, seconds = 0)))
write.table(data.frame(seed = 434900L + 1:40, null_rate = res[, "null_rate"]), file.path(out, "r434-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
mean_rate <- mean(res[, "null_rate"]); se <- sd(res[, "null_rate"]) / sqrt(nrow(res))
verdict <- if (mean_rate <= 0.06) "PASS" else "FAIL"
writeLines(sprintf("R434-01 check: mean null rate %.4f (SE %.4f) over 40 data sets; prediction 0.040 to 0.060; %s", mean_rate, se, verdict), file.path(out, "r434-check.txt"))
cat(readLines(file.path(out, "r434-check.txt")), sep = "\n")
