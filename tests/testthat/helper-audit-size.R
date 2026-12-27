# A synthetic proteome: abundance SD 2.3 log2 with a longer upper tail, biological SD 0.4, technical SD chosen for the
# wished replicate correlation, sample shifts, 10% of the proteins changed by 0.8, 2 groups of 4 units, 2 runs each.
asData <- function(n, seed, icc = 0.6, bio = 0.4) withr::with_seed(seed, {
    run <- sprintf("s%02d", 1:16); group <- rep(c("A", "B"), each = 8); unit <- rep(1:8, each = 2)
    base <- stats::rnorm(n, 23, 2.3) + stats::rexp(n, 2)
    tech <- if (icc > 0) bio * sqrt((1 - icc) / icc) else 0.4
    X <- base + outer(as.numeric(stats::runif(n) < 0.1) * sample(c(-.8, .8), n, TRUE), as.numeric(group == "B")) +
        (if (icc > 0) matrix(stats::rnorm(n * 8, sd = bio), n)[, unit] else 0) + matrix(stats::rnorm(n * 16, sd = tech), n) +
        rep(stats::rnorm(16, sd = .3), each = n)
    dimnames(X) <- list(sprintf("P%05d", 1:n), run)
    list(X = X, design = stats::model.matrix(~ 0 + group, data.frame(group, row.names = run)), block = paste0("u", unit))
})
asNorm <- function(X, method) switch(method, cyclicloess = suppressWarnings(limma::normalizeCyclicLoess(X)), limma::normalizeBetweenArrays(X, method = method))
# `m` proteins made constant (0: none forced)
asForce <- function(X, m) { if (m) { at <- unique(round(seq(1, nrow(X), length.out = m))); X[at, ] <- rowMeans(X[at, , drop = FALSE]) }; X }
asOrders <- function(d, X, n_orders) {
    flat <- aoFlat(X, d$design); rest <- if (length(flat)) X[-flat, , drop = FALSE] else X
    good <- suppressWarnings(limma::duplicateCorrelation(rest, d$design, block = d$block)); arho <- good$atanh.correlations
    # the estimate of the ordinary proteins does not depend on the order (checked once), so only the flat ones are estimated again
    o <- withr::with_seed(99, sample(ncol(X))); again <- suppressWarnings(limma::duplicateCorrelation(rest[, o], d$design[o, ], block = d$block[o]))
    rhos <- vapply(seq_len(n_orders), function(s) {
        if (!length(flat)) return(good$consensus.correlation)
        o <- withr::with_seed(s, sample(ncol(X)))
        two <- rbind(X[flat, , drop = FALSE], rest[1:3, ])
        extra <- suppressWarnings(limma::duplicateCorrelation(two[, o], d$design[o, ], block = d$block[o]))$atanh.correlations[seq_along(flat)]
        tanh(mean(c(arho, extra), trim = .15, na.rm = TRUE))
    }, 0)
    list(flat = flat, good = good$consensus.correlation, order_error = max(abs(tanh(again$atanh.correlations) - tanh(arho))), rhos = rhos)
}
asReport <- function(label, d, X, n_orders = 30) {
    r <- asOrders(d, X, n_orders)
    p0 <- aoP(X, d$design, d$block, r$good); worst <- r$rhos[which.max(abs(r$rhos - r$good))]
    lo <- aoP(X, d$design, d$block, min(r$rhos)); hi <- aoP(X, d$design, d$block, max(r$rhos)); pw <- aoP(X, d$design, d$block, worst)
    ord <- setdiff(names(p0), names(r$flat))
    q <- function(p) stats::p.adjust(p, "BH")
    f0 <- aoFit(X, d$design, d$block, r$good); keep <- ord; f1 <- aoFit(X[keep, ], d$design, d$block, r$good)
    aoSay("%s | proteins %d, flat %d (%.3f%%) | correlation without them %.5f, with them over %d orders %.5f to %.5f | ordinary proteins' own estimate between orders max diff %.1g | order to order: largest p change %.4f%%, q max diff %.5f, significant %d vs %d | against without them: p %.4f%%, q %.5f, significant %d vs %d | flat proteins also left out of the moderation: largest p change %.4f%%, prior df median %.3f vs %.3f",
        label, nrow(X), length(r$flat), 100 * length(r$flat) / nrow(X), r$good, n_orders, min(r$rhos), max(r$rhos), r$order_error,
        100 * aoRatio(lo[ord], hi[ord]), max(abs(q(lo) - q(hi))), aoBH(lo), aoBH(hi), 100 * aoRatio(p0[ord], pw[ord]), max(abs(q(p0) - q(pw))), aoBH(p0), aoBH(pw),
        100 * aoRatio(f0$p.value[keep, 1], f1$p.value[, 1]), stats::median(f0$df.prior), stats::median(f1$df.prior))
}
asSize <- function(n) test_that(paste("audit size", n), {
    for (seed in 1:3) { d <- asData(n, seed)
        for (method in c("quantile", "cyclicloess", "scale", "none")) asReport(sprintf("SIZE seed %d %s", seed, method), d, asNorm(d$X, method)) }
    d <- asData(n, 11); Q <- asNorm(d$X, "cyclicloess")
    for (share in c(.001, .005, .02)) asReport(sprintf("SIZE forced share %.1f%%", 100 * share), d, asForce(Q, max(1, round(share * n))))
    # how many proteins quantile normalisation makes constant, by the size of the noise
    for (bio in c(.1, .2, .4)) { m <- vapply(1:5, function(s) { d <- asData(n, 100 + s, bio = bio); length(aoFlat(asNorm(d$X, "quantile"), d$design)) }, 0L)
        aoSay("SIZE quantile, biological SD %.1f, %d proteins: flat proteins in five data sets %s", bio, n, paste(m, collapse = ",")) }
    aoFlush(); expect_true(TRUE)
})
