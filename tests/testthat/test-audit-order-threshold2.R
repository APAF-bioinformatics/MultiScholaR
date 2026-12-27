test_that("audit threshold 2: data that have proteins without variation", {
    pair <- function(d, X, rho) { pa <- aoAvgP(X, d$design, d$block); pb <- aoP(X, d$design, d$block, rho); ord <- setdiff(names(pb), names(aoFlat(X, d$design)))
        qa <- stats::p.adjust(pa, "BH"); qb <- stats::p.adjust(pb, "BH"); r <- pmax(pa[ord] / pb[ord], pb[ord] / pa[ord])
        c(100 * (max(r) - 1), 100 * (stats::median(r) - 1), max(abs(qa[ord] - qb[ord])), sum(qa < .05), sum(qb < .05)) }
    for (n in c(64, 500, 2000, 8000)) {
        cross <- 0L; withflat <- 0L; near <- 0L; change <- NULL; runs <- if (n == 8000) 15 else if (n == 2000) 60 else 300; width <- numeric()
        for (seed in seq_len(runs)) {
            d <- asData(n, 2000 + seed, icc = 0.05, bio = 0.046); X <- asNorm(d$X, "quantile"); r <- asOrders(d, X, 30)
            if (length(r$flat)) { withflat <- withflat + 1L; width <- c(width, diff(range(r$rhos))) }
            if (min(r$rhos) <= .05 && max(r$rhos) > .05) { cross <- cross + 1L; change <- rbind(change, c(length(r$flat), min(r$rhos), max(r$rhos), r$good, pair(d, X, max(r$rhos)))) }
        }
        aoSay("THRESHOLD2 %d proteins: %d data sets, %d with flat proteins, spread of the common correlation between orders median %.5f largest %.5f; both sides of 0.05 in %d", n, runs, withflat, stats::median(width), max(c(0, width)), cross)
        if (cross) for (i in seq_len(min(cross, 8))) aoSay("THRESHOLD2 %d | flat %d, correlation %.4f to %.4f, without them %.4f | averaged against block: p up to %.1f%%, median %.1f%%, q up to %.4f, significant %d vs %d", n, change[i, 1], change[i, 2], change[i, 3], change[i, 4], change[i, 5], change[i, 6], change[i, 7], change[i, 8], change[i, 9])
    }
    # the package's own fit functions with flat features, low replicate correlation
    for (omic in c("Lipid", "Metab")) for (icc in c(.15, .6)) {
        fit <- getFromNamespace(paste0("fit", omic, "DaAssayModel"), "MultiScholaR")
        for (seed in 1:40) { d <- asData(60, 300 + seed, icc = icc, bio = .1); X <- asNorm(d$X, "quantile"); if (length(aoFlat(X, d$design)) >= 2) break }
        dm <- data.frame(Run = colnames(X), group = rep(c("A", "B"), each = 8), tech_rep_group = d$block)
        got <- lapply(0:30, function(s) { o <- if (s) withr::with_seed(s, sample(16)) else 1:16
            f <- suppressMessages(fit(X[, o], dm, "~ 0 + group", "Run", group_id = "group", technical_replicate_id = "tech_rep_group"))
            list(rho = f$consensus_correlation, avg = isTRUE(f$replicate_averaging$replicates_averaged), p = suppressWarnings(limma::eBayes(limma::contrasts.fit(f, c(-1, 1)), trend = TRUE, robust = TRUE))$p.value[, 1]) })
        rho <- vapply(got, `[[`, 0, "rho"); lo <- got[[which.min(rho)]]$p; hi <- got[[which.max(rho)]]$p; ord <- setdiff(names(lo), names(aoFlat(X, d$design)))
        aoSay("OMIC2 %s replicate correlation %.2f: flat features %d of 60, common correlation over 31 orders %.6f to %.6f, averaged in %d, largest p change %.4f%%", omic, icc, length(aoFlat(X, d$design)), min(rho), max(rho), sum(vapply(got, `[[`, NA, "avg")), 100 * aoRatio(lo[ord], hi[ord]))
    }
    if (requireNamespace("limpa", quietly = TRUE)) for (icc in c(.15, .6)) {
        for (seed in 1:40) { d <- asData(200, 400 + seed, icc = icc, bio = .1); X <- asNorm(d$X, "quantile"); if (length(aoFlat(X, d$design)) >= 2) break }
        se <- withr::with_seed(1, matrix(stats::runif(length(X), .05, .2), nrow(X), dimnames = dimnames(X)))
        el <- methods::new("EList", list(E = X, genes = data.frame(id = rownames(X)), other = list(standard.error = se, n.observations = matrix(3, nrow(X), 16, dimnames = dimnames(X)))))
        got <- lapply(0:20, function(s) { o <- if (s) withr::with_seed(s, sample(16)) else 1:16
            tryCatch(suppressWarnings(suppressMessages(limpa::dpcDE(el[, o], d$design[o, ], plot = FALSE, block = d$block[o]))), error = function(e) conditionMessage(e)) })
        if (is.character(got[[1]])) { aoSay("OMIC2 limpa error: %s", got[[1]]); next }
        rho <- vapply(got, function(f) as.numeric(f$correlation %||% NA)[1], 0); p <- lapply(got[c(which.min(rho), which.max(rho))], function(f) suppressWarnings(limma::eBayes(limma::contrasts.fit(f, c(-1, 1)), robust = TRUE))$p.value[, 1])
        aoSay("OMIC2 limpa dpcDE replicate correlation %.2f after quantile: flat %d of 200, correlation over 21 orders %.8f to %.8f, largest p change %.4f%%", icc, length(aoFlat(X, d$design)), min(rho), max(rho), 100 * aoRatio(p[[1]], p[[2]]))
    }
    # designs without technical replicates: the flat proteins and the moderation only
    for (n in c(64, 500, 2000, 8000)) { for (seed in 1:60) { d <- asData(n, 600 + seed, icc = 0); d$X <- withr::with_seed(seed, d$X * 0 + (rowMeans(d$X) + matrix(stats::rnorm(n * 16, sd = .15), n))); X <- asNorm(d$X, "quantile"); flat <- aoFlat(X, d$design); if (length(flat)) break }
        fit <- function(X) suppressWarnings(limma::eBayes(limma::contrasts.fit(limma::lmFit(X, d$design), c(-1, 1)), trend = TRUE, robust = TRUE))
        o <- withr::with_seed(4, sample(16)); a <- fit(X); b <- suppressWarnings(limma::eBayes(limma::contrasts.fit(limma::lmFit(X[, o], d$design[o, ]), c(-1, 1)), trend = TRUE, robust = TRUE)); w <- fit(X[-flat, ])
        pa <- a$p.value[-flat, 1]
        aoSay("NOREPLICATES %d proteins, flat %d: another order changes p by %.2g%%; without the flat proteins in the moderation p changes by up to %.3f%% (median %.3f%%), prior df median %.1f vs %.1f; own p of the flat ones %s", n, length(flat), 100 * aoRatio(pa, b$p.value[-flat, 1]), 100 * aoRatio(pa, w$p.value[, 1]), 100 * (stats::median(pmax(pa / w$p.value[, 1], w$p.value[, 1] / pa)) - 1), stats::median(a$df.prior), stats::median(w$df.prior), paste(signif(a$p.value[flat, 1], 3), collapse = ",")) }
    aoFlush(); expect_true(TRUE)
})
