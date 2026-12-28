# A design saved with a pooled, QC or blank sample holds nothing unsaved: the load question does not say entries will
# be lost.

test_that("a saved sample type is not an unsaved entry", {
  page <- function(roles, formula = "~ 0 + group") {
    design <- data.frame(Run = c("r1", "r2", "r3", "r4"), group = c("a", "b", "a", NA), replicates = c(1L, 1L, 2L, NA))
    if (!is.null(roles)) design$sample_role <- roles
    list(design_matrix = function() design, removed_samples = function() character(), factors = function() character(),
      contrasts = function() buildOmicsDesignContrastState(NULL), renames = function() character(),
      formula = function() formula)
  }
  # what the Save writes: blank samples leave the design, every other row has its type
  saved <- function(roles) {
    final <- settleOmicsSampleRoles(page(roles)$design_matrix(), declare = TRUE)$design
    list(design_matrix = final[!is.na(final$group), , drop = FALSE], contrasts_tbl = NULL,
      config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
  }
  qc <- c(NA, NA, "qc", "blank")
  expect_false(omicsDesignUnsavedEntries(page(qc), saved(qc)))
  pooled <- c("sample", "sample", "pooled", "empty")
  expect_false(omicsDesignUnsavedEntries(page(pooled), saved(pooled)))
  # a type set or taken back since the save is still an entry
  expect_true(omicsDesignUnsavedEntries(page(c(NA, "qc", "qc", "blank")), saved(qc)))
  expect_true(omicsDesignUnsavedEntries(page(c(NA, NA, "sample", "blank")), saved(qc)))
  expect_true(omicsDesignUnsavedEntries(page(c("blank", NA, "qc", "blank")), saved(qc)))
})

test_that("a label typed and not yet given to a sample is an unsaved entry", {
  design <- data.frame(Run = c("r1", "r2"), group = c("a", "b"), factor1 = c("a", "b"), replicates = c(1L, 1L))
  page <- function(labels) list(design_matrix = function() design, removed_samples = function() character(),
    factors = function() labels, contrasts = function() buildOmicsDesignContrastState(NULL),
    renames = function() character(), formula = function() "~ 0 + group")
  saved <- list(design_matrix = design, contrasts_tbl = NULL,
    config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
  expect_false(omicsDesignUnsavedEntries(page(c("a", "b")), saved))
  expect_true(omicsDesignUnsavedEntries(page(c("a", "b", "treated")), saved))
})
