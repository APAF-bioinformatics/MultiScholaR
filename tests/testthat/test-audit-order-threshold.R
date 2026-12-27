test_that("audit threshold: the 0.05 rule, the limit, the other omics", {
    limit <- 0.05
    for (n in c(64, 500, 2000)) {
        cross <- 0L; tried <- 0L; change <- NULL
        for (seed in 1:(if (n == 2000) 60 else 200)) {
            d <- asData(n, 1000 + seed, icc = 0.05); X <- asNorm(d$X, "quantile"); r <- asOrders(d, X, 20)
            tried <- tried + 1L
            if (min(r$rhos) <= limit && max(r$rhos) > limit) {
                cross <- cross + 1L
                pa <- aoAvgP(X, d$design, d$block); pb <- aoP(X, d$design, d$block, max(r$rhos))
                ord <- setdiff(names(pb), names(r$flat))
                qa <- p.adjust(pa, "BH"); qb <- p.adjust(pb, "BH")
                change <- rbind(change, c(100 * aoRatio(pa[ord], pb[ord]), 100 * stats::median(pmax(pa[ord] / pb[ord], pb[ord] / pa[ord]) - 1), max(abs(qa[ord] - qb[ord])), sum(qa < .05), sum(qb < .05), min(r$rhos), max(r$rhos)))
            }
        }
        aoSay("THRESHOLD %d proteins, true replicate correlation 0.05, quantile: orders fall on both sides of 0.05 in %d of %d data sets", n, cross, tried)
        if (cross) for (i in seq_len(min(cross, 6))) aoSay("THRESHOLD %d   correlation %.5f to %.5f: averaged against block model: largest p change %.1f%%, median %.2f%%, q max diff %.4f, significant %d vs %d", n, change[i, 6], change[i, 7], change[i, 1], change[i, 2], change[i, 3], change[i, 4], change[i, 5])
    }
    # the limit: one protein whose own noise is 10^k rounding units, estimated in 40 orders
    d <- asData(200, 5); u <- .Machine$double.eps
    for (k in c(-1, 0, 1, 2, 3, 4, 5, 6, 8, 10, 12)) {
        X <- d$X; spread <- vapply(1:20, function(s) {
            noise <- withr::with_seed(s, stats::rnorm(8)[rep(1:8, each = 2)] + stats::rnorm(16)); X[1, ] <- 25 * (1 + u * 10^k * noise)
            got <- vapply(1:10, function(j) { o <- withr::with_seed(j, sample(16)); tanh(suppressWarnings(limma::duplicateCorrelation(X[1:4, o], d$design[o, ], block = d$block[o]))$atanh.correlations[[1]]) }, 0)
            diff(range(got)) }, 0)
        aoSay("LIMIT noise 1e%d rounding units (SD %.1g at value 25): largest spread of its correlation between orders %.3g; residual SD %.3g units", k, 25 * u * 10^k, max(spread, na.rm = TRUE), aoUnits(X, d$design)[[1]])
    }
    # how far a flat protein is moved from flat by RUV-III and by averaging in quantile normalisation
    # lipidomics and metabolomics: the packages' own fit functions, replicates that do correlate, 60 features
    for (omic in c("Lipid", "Metab")) for (method in c("quantile", "cyclicloess")) {
        fit <- getFromNamespace(paste0("fit", omic, "DaAssayModel"), "MultiScholaR")
        d <- asData(60, 21); X <- asNorm(d$X, method)
        dm <- data.frame(Run = colnames(X), group = rep(c("A", "B"), each = 8), tech_rep_group = d$block)
        got <- lapply(0:30, function(s) { o <- if (s) withr::with_seed(s, sample(16)) else 1:16
            f <- suppressMessages(fit(X[, o], dm, "~ 0 + group", "Run", group_id = "group", technical_replicate_id = "tech_rep_group"))
            list(rho = f$consensus_correlation, p = suppressWarnings(limma::eBayes(limma::contrasts.fit(f, c(-1, 1)), trend = TRUE, robust = TRUE))$p.value[, 1]) })
        rho <- vapply(got, `[[`, 0, "rho"); lo <- got[[which.min(rho)]]$p; hi <- got[[which.max(rho)]]$p; flat <- names(aoFlat(X, d$design)); ord <- setdiff(names(lo), flat)
        aoSay("OMIC %s %s: flat features %d, common correlation over 31 orders %.6f to %.6f, largest p change %.4f%%", omic, method, length(flat), min(rho), max(rho), 100 * aoRatio(lo[ord], hi[ord]))
    }
    # limpa's own fit
    if (requireNamespace("limpa", quietly = TRUE)) for (method in c("none", "quantile")) {
        d <- asData(200, 31); X <- asNorm(d$X, method)
        el <- methods::new("EList", list(E = X, genes = data.frame(id = rownames(X)), other = list(standard.error = matrix(.1, nrow(X), 16, dimnames = dimnames(X)), n.observations = matrix(3, nrow(X), 16, dimnames = dimnames(X)))))
        got <- vapply(0:20, function(s) { o <- if (s) withr::with_seed(s, sample(16)) else 1:16
            v <- tryCatch(suppressWarnings(suppressMessages(limpa::dpcDE(el[, o], d$design[o, ], plot = FALSE, block = d$block[o])))$correlation, error = function(e) { aoSay("OMIC limpa error %s", conditionMessage(e)); NA }); as.numeric(v)[1] }, 0)
        aoSay("OMIC limpa dpcDE %s: flat %d, correlation over 21 orders %.8f to %.8f", method, length(aoFlat(X, d$design)), min(got), max(got))
    }
    aoFlush(); expect_true(TRUE)
})
