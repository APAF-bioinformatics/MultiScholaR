#!/usr/bin/env Rscript
# KIT-303 limpa unit-weights check: scores P-UW1 to P-UW3 and the weights verdict rule exactly as committed in predictions-limpa-uw.md.
# Usage: Rscript score-limpa-uw.R <dir with runs303-limpa-uw*.tsv> <dir with the weighted counted runs303-limpa[0-9].tsv> <out dir>
args <- commandArgs(TRUE)
read <- function(dir, pattern) do.call(rbind, lapply(list.files(dir, pattern = pattern, full.names = TRUE), utils::read.delim, stringsAsFactors = FALSE))
uw <- read(args[[1L]], "^runs303-limpa-uw[0-9]\\.tsv$")
w <- read(args[[2L]], "^runs303-limpa[0-9]\\.tsv$")
out <- args[[3L]]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
mean_by <- function(x) {
    x <- x[x$status == "ok", , drop = FALSE]
    a <- stats::aggregate(null_p05 ~ cell + arm, data = x, FUN = mean)
    n <- stats::aggregate(null_p05 ~ cell + arm, data = x, FUN = length)
    a$runs <- n$null_p05
    a
}
mu <- mean_by(uw); mw <- mean_by(w)
get <- function(m, cell, arm) { v <- m$null_p05[m$cell == cell & m$arm == arm]; if (length(v)) v[[1L]] else NA_real_ }
rate <- function(d, k) 2 * stats::pt(-stats::qt(0.975, d) * sqrt((d - k) / d), d - k)
dk <- data.frame(cell = c("C0", "C2", "C4", "C1", "C7", "S1", "S4"), d = c(10, 10, 10, 22, 15, 4, 10), k = c(1, 1, 1, 1, 1, 1, 3), stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(seq_len(nrow(dk)), function(i) {
    cell <- dk$cell[[i]]
    f <- rate(dk$d[[i]], dk$k[[i]])
    t0u <- get(mu, cell, "T0"); ta1u <- get(mu, cell, "Ta1"); tbu <- get(mu, cell, "Tb"); a2u <- get(mu, cell, "A2"); t0w <- get(mw, cell, "T0")
    data.frame(cell = cell, runs = mu$runs[mu$cell == cell & mu$arm == "T0"][1L], formula = f, T0u = t0u, T0_weighted = t0w, A2u_ceiling = a2u, Ta1u = ta1u, Tbu = tbu,
        PUW1_diff = t0u - f, PUW1 = abs(t0u - f) <= 0.010, PUW2_diff = ta1u - a2u, PUW2 = abs(ta1u - a2u) <= 0.010, PUW3_diff = tbu - a2u, PUW3 = abs(tbu - a2u) <= 0.010,
        T0u_minus_T0w = t0u - t0w, stringsAsFactors = FALSE)
}))
five <- res$cell %in% c("C0", "C2", "C4", "S1", "S4")
n1 <- sum(res$PUW1, na.rm = TRUE)
lower <- all(res$T0u_minus_T0w[five] <= -0.008, na.rm = TRUE) && !anyNA(res$T0u_minus_T0w[five])
close <- all(abs(res$T0u_minus_T0w[five]) <= 0.005) && !anyNA(res$T0u_minus_T0w[five])
verdict <- if (n1 >= 6L && lower) "the weights explain the excess beyond the formula" else if (close) "the weights are not the cause (the candidate is refuted); the cause stays open" else "not determined"
utils::write.table(res, file.path(out, "limpa-uw-scored.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
writeLines(c(sprintf("P-UW1 holds in %d of 7 cells; P-UW2 in %d of 7; P-UW3 in %d of 7", n1, sum(res$PUW2, na.rm = TRUE), sum(res$PUW3, na.rm = TRUE)),
    sprintf("T0u lower than the weighted T0 by at least 0.008 in all of C0, C2, C4, S1, S4: %s; within 0.005 of it in all five: %s", lower, close),
    paste("verdict:", verdict)), file.path(out, "limpa-uw-verdict.txt"))
cat(readLines(file.path(out, "limpa-uw-verdict.txt")), sep = "\n")
