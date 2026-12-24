# Probe (not for merging): RUV factors estimated with and without the pooled samples, on synthetic data.
library(testthat)

probeQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# 2000 proteins, A1-6, B1-6, P1-3 pooled (group "Pool"); proteins 1:100 are 1.5 higher in B. `batch`: the samples of a
# second batch, which shifts 40% of the proteins (protein-specific, sd 1). `pool`: "set" = the set of the earlier
# numbers (pooled samples are one more group, 1.0 lower, same noise); "material" = the pooled sample is the average of
# A and B with technical noise only (ordinary samples then carry biological noise 0.35 and technical noise 0.2).
ruvSet <- function(seed, batch = character(), pool = "set") {
    set.seed(seed)
    runs <- c(paste0("A", 1:6), paste0("B", 1:6), paste0("P", 1:3))
    n <- 2000L
    ids <- paste0("p", seq_len(n))
    base <- stats::rnorm(n, 22, 3)
    truth <- c(rep(1.5, 100L), rep(0, n - 100L))
    values <- matrix(base, n, 15L, dimnames = list(ids, runs))
    values[, 7:12] <- values[, 7:12] + truth
    if (pool == "set") {
        values <- values + stats::rnorm(n * 15L, 0, 0.4)
        values[, 13:15] <- values[, 13:15] - 1.0
    } else {
        values[, 13:15] <- values[, 13:15] + truth / 2
        values[, 1:12] <- values[, 1:12] + stats::rnorm(n * 12L, 0, 0.35)
        values <- values + stats::rnorm(n * 15L, 0, 0.2)
    }
    if (length(batch)) {
        shift <- ifelse(stats::runif(n) < 0.4, stats::rnorm(n, 0, 1), 0)
        values[, batch] <- values[, batch] + shift
    }
    missing <- matrix(stats::runif(n * 15L), n, 15L) < stats::plogis(6 - 0.3 * values)
    values[missing] <- NA
    values <- values[rowSums(!is.na(values[, 1:6])) >= 3 & rowSums(!is.na(values[, 7:12])) >= 3, ]
    imputed <- probeQuiet(limpa::dpcImpute(values, dpc = limpa::dpc(values))$E)
    list(values = imputed, truth = truth[match(rownames(imputed), ids)], batch = batch)
}

ruvObject <- function(values) {
    runs <- colnames(values)
    design <- data.frame(Run = runs, group = c(A = "A", B = "B", P = "Pool")[substr(runs, 1L, 1L)], replicates = runs,
        stringsAsFactors = FALSE)
    table <- data.frame(Protein.Ids = rownames(values), values, check.names = FALSE, stringsAsFactors = FALSE,
        row.names = NULL)
    ProteinQuantitativeData(protein_quant_table = table, design_matrix = design, sample_id = "Run", group_id = "group",
        technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = rownames(values), stringsAsFactors = FALSE), args = list())
}

ruvDa <- function(y, truth, W = NULL) {
    group <- factor(substr(colnames(y), 1L, 1L))
    model <- stats::model.matrix(~ 0 + group)
    colnames(model) <- c("A", "B")
    if (!is.null(W)) model <- cbind(model, W[colnames(y), , drop = FALSE])
    contrast <- c(-1, 1, rep(0, ncol(model) - 2L))
    fit <- limma::contrasts.fit(limma::lmFit(y, model), contrast)
    table <- limma::topTable(limma::eBayes(fit, trend = TRUE, robust = TRUE), number = Inf, sort.by = "none")
    called <- table$adj.P.Val < 0.05
    list(lfc = table$logFC, stats = c(significant = sum(called), true = sum(called & truth != 0),
        false = sum(called & truth == 0), rmse = sqrt(mean((table$logFC - truth)^2))))
}

ruvOne <- function(set, k) {
    values <- set$values
    ordinary <- colnames(values)[1:12]
    design <- data.frame(group = c(rep("A", 6L), rep("B", 6L)), row.names = ordinary)
    controls <- probeQuiet(getNegCtrlProtAnovaHelper(values[, ordinary], design, grouping_variable = "group",
        percentage_as_neg_ctrl = 10))
    with <- probeQuiet(computeRuvCovariates(ruvObject(values), k, controls))
    without <- probeQuiet(computeRuvCovariates(ruvObject(values[, ordinary]), k, controls))
    a <- ruvDa(values[, ordinary], set$truth, with$W)
    b <- ruvDa(values[, ordinary], set$truth, without$W)
    # How much of the batch (ordinary samples, groups taken out) the factors explain.
    explained <- function(W) {
        if (!length(set$batch)) return(NA_real_)
        in_batch <- as.numeric(ordinary %in% set$batch)
        x <- stats::resid(stats::lm(in_batch ~ design$group))
        summary(stats::lm(x ~ stats::resid(stats::lm(W[ordinary, , drop = FALSE] ~ design$group))))$r.squared
    }
    c(with = c(a$stats, batch_r2 = explained(with$W)), without = c(b$stats, batch_r2 = explained(without$W)),
        largest_lfc_gap = max(abs(a$lfc - b$lfc)), controls_true = sum(controls & set$truth != 0))
}

test_that("probe: RUV factors with and without the pooled samples", {
    skip_if_not_installed("limpa")
    scenarios <- list("no batch" = character(), "batch balanced" = c("A4", "A5", "A6", "B4", "B5", "B6", "P3"),
        "batch partly confounded" = c("A5", "A6", "B3", "B4", "B5", "B6", "P3"))
    seeds <- c(1253L, 1:9)
    for (pool in c("set", "material")) for (name in names(scenarios)) {
        sets <- lapply(seeds, ruvSet, batch = scenarios[[name]], pool = pool)
        none <- vapply(sets, function(set) ruvDa(set$values[, 1:12], set$truth)$stats, numeric(4L))
        message("PROBE pool=", pool, " | ", name, " | no RUV | median over ", length(seeds), " seeds: ",
            paste(rownames(none), signif(apply(none, 1L, stats::median), 4), collapse = ", "))
        for (k in 1:3) {
            out <- vapply(sets, ruvOne, numeric(12L), k = k)
            message("PROBE pool=", pool, " | ", name, " | k=", k, " | seed 1253: ",
                paste(rownames(out), signif(out[, 1L], 4), collapse = ", "))
            message("PROBE pool=", pool, " | ", name, " | k=", k, " | median: ",
                paste(rownames(out), signif(apply(out, 1L, stats::median), 4), collapse = ", "))
            message("PROBE pool=", pool, " | ", name, " | k=", k, " | seeds where without has lower rmse: ",
                sum(out["without.rmse", ] < out["with.rmse", ]), "; fewer false positives: ",
                sum(out["without.false", ] < out["with.false", ]), "; more false positives: ",
                sum(out["without.false", ] > out["with.false", ]))
        }
    }
    expect_true(TRUE)
})
