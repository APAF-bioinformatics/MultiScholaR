test_that("only proteins without variation are left out of the replicate correlation, whatever the scale of the data", {
    group <- rep(c("A", "B"), each = 4); block <- rep(1:4, each = 2)
    design <- stats::model.matrix(~ 0 + group)
    data <- withr::with_seed(1, matrix(stats::rnorm(80, 23, 0.3), 10))
    dimnames(data) <- list(paste0("P", 1:10), paste0("s", 1:8)); rownames(design) <- colnames(data)
    expect_true(all(MultiScholaR:::replicateCorrelationRows(data, design)))
    data[1, ] <- 23.123456789 # one value everywhere
    data[2, ] <- 23.123456789 * (1 + .Machine$double.eps * c(1, -1, 0, 2, 0, 1, -2, 0)) # rounding only
    data[3, ] <- 23 + 1e-6 * c(1, 2, 4, 3, 1, 5, 2, 2) # a very small, real variation
    data[4, 1:7] <- NA
    kept <- MultiScholaR:::replicateCorrelationRows(data, design)
    expect_identical(names(which(!kept)) %||% which(!kept), if (is.null(names(kept))) 1:2 else c("P1", "P2"))
    for (scale in c(1e-6, 1e6)) expect_identical(unname(MultiScholaR:::replicateCorrelationRows(data * scale, design)), unname(kept))
    fit <- function(order) MultiScholaR:::fitProtDaBaseModel(data[, order], design[order, ], data.frame(group, replicates = block,
        row.names = colnames(data)), colnames(data)[order], messageFn = function(...) NULL)$consensus_correlation
    expect_equal(fit(c(5, 1, 8, 3, 2, 7, 4, 6)), fit(1:8), tolerance = 1e-7)
    expect_equal(fit(1:8), limma::duplicateCorrelation(data[-(1:2), ], design, block = block)$consensus.correlation)
})
