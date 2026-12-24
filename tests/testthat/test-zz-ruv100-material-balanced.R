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

POOL <- "material"
BATCH <- c("A4", "A5", "A6", "B4", "B5", "B6", "P3")
LABEL <- "material-balanced"

ruvObject <- function(values, marked) {
    runs <- colnames(values)
    design <- data.frame(Run = runs, group = c(A = "A", B = "B", P = "Pool")[substr(runs, 1L, 1L)], replicates = runs,
        stringsAsFactors = FALSE)
    # "out": the pooled samples carry the mark, so the package leaves them out of the estimate (VAL-1257).
    if (marked) design$sample_role <- ifelse(substr(runs, 1L, 1L) == "P", "pooled", "sample")
    table <- data.frame(Protein.Ids = rownames(values), values, check.names = FALSE, stringsAsFactors = FALSE,
        row.names = NULL)
    ProteinQuantitativeData(protein_quant_table = table, design_matrix = design, sample_id = "Run", group_id = "group",
        technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = rownames(values), stringsAsFactors = FALSE), args = list())
}

# The test: limma on the ordinary samples, ~ 0 + group (+ W), eBayes(trend = TRUE, robust = TRUE), BH adjusted p < 0.05.
ruvDa <- function(y, truth, W = NULL) {
    group <- factor(substr(colnames(y), 1L, 1L))
    model <- stats::model.matrix(~ 0 + group)
    colnames(model) <- c("A", "B")
    if (!is.null(W)) model <- cbind(model, W[colnames(y), , drop = FALSE])
    fit <- limma::contrasts.fit(limma::lmFit(y, model), c(-1, 1, rep(0, ncol(model) - 2L)))
    table <- limma::topTable(limma::eBayes(fit, trend = TRUE, robust = TRUE), number = Inf, sort.by = "none")
    called <- table$adj.P.Val < 0.05
    c(calls = sum(called), true = sum(called & truth != 0), false = sum(called & truth == 0),
        rmse = sqrt(mean((table$logFC - truth)^2)))
}

test_that("probe: confirming run of the RUV factors, pooled in and out", {
    skip_if_not_installed("limpa")
    ordinary <- c(paste0("A", 1:6), paste0("B", 1:6))
    in_batch <- as.numeric(ordinary %in% BATCH)
    message("PROBE2 design | ", LABEL, " | correlation of batch and group over the ordinary samples: ",
        if (length(BATCH)) signif(stats::cor(in_batch, as.numeric(substr(ordinary, 1L, 1L) == "B")), 4) else "no batch")
    for (seed in 2001:2100) {
        set <- ruvSet(seed, batch = BATCH, pool = POOL)
        values <- set$values
        design <- data.frame(group = c(rep("A", 6L), rep("B", 6L)), row.names = ordinary)
        # Negative controls, the same for "in" and "out": the package's ANOVA selection on the ordinary samples, 10 percent.
        controls <- probeQuiet(getNegCtrlProtAnovaHelper(values[, ordinary], design, grouping_variable = "group",
            percentage_as_neg_ctrl = 10))
        row <- function(arm, k, stats) message("PROBE2 row,", LABEL, ",", seed, ",", k, ",", arm, ",",
            paste(signif(stats, 6), collapse = ","), ",", sum(controls), ",", sum(controls & set$truth != 0))
        row("none", 0L, ruvDa(values[, ordinary], set$truth))
        for (k in 2:3) {
            for (arm in c("in", "out")) {
                factors <- probeQuiet(computeRuvCovariates(ruvObject(values, arm == "out"), k, controls))
                row(arm, k, ruvDa(values[, ordinary], set$truth, factors$W))
            }
        }
    }
    expect_true(TRUE)
})
