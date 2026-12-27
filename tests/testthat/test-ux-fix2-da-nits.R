# Audit nits: small thresholds and an empty box, the q-value note on untested rows, a session file's project name, and
# one "No heatmap was saved" at a time.
test_that("a small threshold is written in full and an empty box is said", {
  results <- data.frame(logFC = c(1, -1), significant = c("Up", "NS"))
  testthat::local_mocked_bindings(omicDaFilterRows = function(data, ...) data)
  summary <- list(noun = "lipids", significance_label = "q", not_tested = FALSE)
  text <- omicDaSummaryText(results, "B-A", "All", 1e-30, summary)
  expect_match(text, "Significant (q < 1e-30)", fixed = TRUE)
  empty <- omicDaSummaryText(results, "B-A", "All", NA_real_, summary, runQValThresh = 0.05)
  expect_false(grepl("NA", empty, fixed = TRUE))
  expect_match(empty, "The threshold box is empty; the analysis ran at q < 0.050.", fixed = TRUE)
  expect_identical(omicDaNothingPassesText(results, "B-A", "All", "significant", NA_real_, 0, list(significance = "x", fold_change = "logFC"),
    "q", "lipids"), "The threshold box is empty. Enter a threshold to see which lipids pass.")
})

test_that("the q-value note is left off rows without a q-value", {
  long <- data.frame(comparison = c("B-A", "B-A"), fdr_qvalue = c(0.1, NA))
  noted <- daAddQvalueNote(long, list(`B-A` = TRUE))
  expect_identical(noted$q_value_note, c(DA_QVALUE_NOTE, ""))
})

test_that("a saved file or open project without a usable name is not called NA", {
  folder <- withr::local_tempdir()
  file <- withr::local_tempfile(fileext = ".rds")
  writeLines("x", file)
  for (project in list("", NA_character_, NULL)) {
    testthat::local_mocked_bindings(readSessionFileOrigin = function(path) list(project = project, saved = NULL))
    question <- sessionOriginQuestion(file, NA_character_, folder)
    expect_match(question, "does not record which project it came from", fixed = TRUE)
    expect_false(grepl("NA|''", question))
  }
})

test_that("a repeated export replaces the heatmap warning instead of stacking a second one", {
  ids <- list()
  report <- function() reportWorkflowOmicsDaExport(list(success = TRUE), notify = function(text, ..., id = NULL) ids <<- c(ids, list(id)),
    logInfo = function(...) NULL, heatmaps_missing = TRUE)
  report()
  expect_identical(ids[[2L]], "da_heatmap_missing")
})
