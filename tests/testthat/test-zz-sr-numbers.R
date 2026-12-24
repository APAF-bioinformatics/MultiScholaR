# Probe (not for merging): what each of the three open switches would change, on a synthetic data set.
library(testthat)

test_that("probe: numbers for the three open choices", {
    skip_if_not_installed("limpa")
    set.seed(1253L)
    runs <- c(paste0("A", 1:6), paste0("B", 1:6), paste0("P", 1:3))
    design <- data.frame(Run = runs, group = c(rep("A", 6), rep("B", 6), rep("Pool", 3)),
        sample_role = c(rep("sample", 12), rep("pooled", 3)))
    n <- 2000L
    base <- stats::rnorm(n, 22, 3)
    values <- matrix(base + stats::rnorm(n * 15L, 0, 0.4), n, 15L, dimnames = list(paste0("p", 1:n), runs))
    values[1:100, 7:12] <- values[1:100, 7:12] + 1.5
    values[, 13:15] <- values[, 13:15] - 1.0 # pooled samples sit lower and are less variable
    missing <- matrix(stats::runif(n * 15L), n, 15L) < stats::plogis(6 - 0.3 * values)
    values[missing] <- NA
    kept <- !colnames(values) %in% omicsExcludedRuns(design)
    message("PROBE share missing: ordinary ", round(mean(is.na(values[, kept])), 4), ", pooled ", round(mean(is.na(values[, !kept])), 4))

    # (a) the percentile that sets the low threshold
    for (p in c(1, 10)) {
        with <- stats::quantile(values, p / 100, na.rm = TRUE); without <- stats::quantile(values[, kept], p / 100, na.rm = TRUE)
        count <- function(threshold) sum((rowSums(values[, 1:6] >= threshold, na.rm = TRUE) >= 3) +
            (rowSums(values[, 7:12] >= threshold, na.rm = TRUE) >= 3) >= 2)
        message("PROBE (a) percentile ", p, ": threshold with pooled ", round(with, 4), ", without ", round(without, 4),
            "; features kept (>=3 values at or above it in both groups) ", count(with), " vs ", count(without), " of ", n)
    }
    # (b) the detection probability curve and the imputation
    full <- limpa::dpc(values); part <- limpa::dpc(values[, kept])
    message("PROBE (b) curve with pooled ", paste(round(full$dpc, 4), collapse = " "), ", without ", paste(round(part$dpc, 4), collapse = " "))
    seen <- rowSums(!is.na(values[, kept])) > 0
    imputed <- function(d) limpa::dpcImpute(values[seen, ], dpc = d)$E[, kept]
    a <- imputed(full); b <- imputed(part)
    gap <- abs(a - b)[is.na(values[seen, kept])]
    message("PROBE (b) imputed values in ordinary samples: ", length(gap), "; median difference ", signif(stats::median(gap), 3),
        ", largest ", signif(max(gap), 3))
    # (c) normalisation with and without the pooled samples in it
    test <- function(m) {
        model <- stats::model.matrix(~ 0 + factor(design$group[kept]))
        colnames(model) <- c("A", "B")
        fit <- limma::contrasts.fit(limma::lmFit(m, model), c(-1, 1))
        table <- limma::topTable(limma::eBayes(fit, trend = TRUE, robust = TRUE), number = Inf, sort.by = "none")
        list(n = sum(table$adj.P.Val < 0.05, na.rm = TRUE), lfc = table$logFC)
    }
    full_rows <- rowSums(!is.na(values[, 1:6])) >= 3 & rowSums(!is.na(values[, 7:12])) >= 3
    message("PROBE (c) proteins tested (>=3 values in both groups): ", sum(full_rows))
    for (method in c("median", "cyclicloess", "quantile")) {
        x <- limma::normalizeBetweenArrays(values, method = if (method == "median") "scale" else method)
        y <- limma::normalizeBetweenArrays(values[, kept], method = if (method == "median") "scale" else method)
        if (method == "median") {
            med <- apply(values, 2, stats::median, na.rm = TRUE)
            x <- sweep(values, 2, med - mean(med)); y <- sweep(values[, kept], 2, med[kept] - mean(med[kept]))
        }
        a <- test(x[full_rows, kept]); b <- test(y[full_rows, ])
        message("PROBE (c) ", method, ": largest value difference in ordinary samples ", signif(max(abs(x[, kept] - y), na.rm = TRUE), 3),
            "; proteins significant ", a$n, " vs ", b$n, "; largest fold-change difference ", signif(max(abs(a$lfc - b$lfc), na.rm = TRUE), 3))
    }
    expect_true(TRUE)
})
