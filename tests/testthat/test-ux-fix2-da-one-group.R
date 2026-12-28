library(testthat)

# Proteomics with one group left (say after the correlation filter): the refusal told the user to take "group" out of
# the formula, which is no way to compare groups.

oneGroup <- function(values) {
    assertProtDaDesignTerms(stats::as.formula("~ 0 + group"), data.frame(group = values))
}

test_that("one group left is said as such, with a way on", {
    for (values in list(c("a", "a"), factor(c("a", "a")))) {
        error <- tryCatch(oneGroup(values), error = identity)
        expect_s3_class(error, "prot_da_design_term_invalid")
        expect_identical(conditionMessage(error), paste("Only one group has samples ('a'), and a comparison needs two.",
            "Keep samples of another group in the earlier steps, or give samples to another group on the Design tab."))
    }
})

test_that("another variable with one level is still to be taken out of the formula", {
    expect_error(assertProtDaDesignTerms(stats::as.formula("~ 0 + group + batch"),
        data.frame(group = c("a", "b"), batch = c("x", "x"))), "'batch' has a single level .* Remove it from the formula")
    expect_true(oneGroup(c("a", "b")))
})
