library(testthat)

# The Summary's session file follows the saved comparisons: Copy remakes it when only they changed. Made-up data only.

test_that("Copy remakes the session file when only the saved comparisons changed", {
    context <- new.env()
    context$owned_export <- list(metadata_reference = "held", generation = "head")
    manager <- structure(list(.context = context), class = "DIAStateAdapter")
    made <- 0L
    testthat::local_mocked_bindings(
        isDIANativeSession = function(...) TRUE, isDIASessionOwnerPending = function(...) FALSE,
        diaNativeSessionFileState = function(...) "current",
        resolveDIAStateValue = function(...) list(contrasts_tbl = data.frame(contrasts = "groupb-groupa")),
        protSummaryRefreshArchive = function(...) made <<- made + 1L)
    folder <- withr::local_tempdir()
    copy <- function(contrasts) protSummaryEnsureSessionFile(list(state_manager = manager,
        contrasts_tbl = if (length(contrasts)) data.frame(contrasts = contrasts)), folder)
    copy("groupb-groupa")
    expect_identical(made, 0L)
    copy("groupa-groupb")
    expect_identical(made, 1L)
    copy(character())
    expect_identical(made, 2L)
})
