# KIT-348 recon second correction (R1, R5, R6; VAL-913): the share left out is stored and shown, the batch limit is recorded.

test_that("recon R1/R5/R6 (VAL-913): the largest share left out is stored and shown; the batch limit is recorded", {
    supportFor <- function(n, batch = NULL, group = NULL) {
        samples <- sprintf("S%03d", seq_len(n))
        factors <- matrix(seq_len(n) + 0, n, 1L, dimnames = list(samples, "Factor1"))
        weights <- list(v = matrix(seq_len(5L) + 0, 5L, 1L, dimnames = list(sprintf("f%d", 1:5), "Factor1")))
        aligned <- list(views = list(v = matrix(0, 5L, n, dimnames = list(rownames(weights$v), samples))), batch = batch,
            samples = data.frame(biological_sample = samples, group = group %||% "A", stringsAsFactors = FALSE))
        trainer <- function(views, options) stop("not needed: only the plan is checked")
        suppressMessages(integrationSupport(aligned, list(factors = factors, weights = weights), trainer, list(seed = 1L), "none"))
    }
    # 12 single samples: 1/12, shown as 8%.
    single <- supportFor(12L)
    expect_equal(single$left_out_max, 1 / 12)
    expect_match(integrationSupportText(list(support = modifyList(single, list(refits = 12L)))), "(8% of the samples at most)", fixed = TRUE)
    # 4 batches of 3 (25%), with every group keeping two samples.
    samples12 <- sprintf("S%03d", 1:12)
    batches <- supportFor(12L, batch = stats::setNames(rep(1:4, each = 3L), samples12), group = rep(c("A", "B"), 6L))
    expect_identical(batches$unit, "batch")
    expect_equal(batches$left_out_max, 0.25)
    expect_identical(batches$rule$max_batch_share, INTEGRATION_SUPPORT_MAX_BATCH_SHARE)
    expect_match(integrationSupportText(list(support = modifyList(batches, list(refits = 4L)))), "(25% of the samples at most)", fixed = TRUE)
    # 100 samples in ten folds: 10%.
    folded <- supportFor(100L)
    expect_equal(folded$left_out_max, 0.1)
    # Three equal batches: the reason says why, with the numbers.
    three <- integrationLeaveOutUnits(samples12, stats::setNames(rep(1:3, each = 4L), samples12), rep(c("A", "B"), each = 6L))
    expect_identical(three$batch_problem, "a batch holds more than a quarter of the samples (at least four batches are needed)")
    # A support list stored before this change has no clause.
    older <- modifyList(single, list(refits = 12L, left_out_max = NULL))
    older$left_out_max <- NULL
    text <- integrationSupportText(list(support = older))
    expect_false(grepl("of the samples at most", text, fixed = TRUE))
    expect_match(text, "each time leaving out one sample, and each factor", fixed = TRUE)
})
