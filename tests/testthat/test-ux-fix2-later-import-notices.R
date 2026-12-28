library(testthat)

# A notice about one import is taken away when it no longer describes what is held.
taken_away <- function(code) {
  removed <- character()
  testthat::local_mocked_bindings(removeNotification = function(id, ...) removed <<- c(removed, id), .package = "shiny")
  shiny::testServer(function(input, output, session) NULL, shiny::isolate(code()))
  removed
}

test_that("a new import takes away the notice about an earlier folder's data", {
  removed <- taken_away(function() endSessionFilledOptions(shiny::reactiveValues(state_manager = NULL)))
  expect_in("design_folder_data", removed)
})

test_that("reading a FASTA file takes away the notice about an earlier one that could not be read", {
  quiet <- function(...) invisible(NULL)
  removed <- taken_away(function() processProtImportFastaData(shiny::reactiveValues(), character(0), "x",
    logInfo = quiet, logWarn = quiet, showNotification = quiet))
  expect_in("fasta_unread", removed)
})
