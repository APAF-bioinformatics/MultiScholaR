# KIT-364 (DRAFT wording): plain wait notices for the two long calls that run in the app's own R process.
# Each test fails on the old strings (the sentences are absent there).

test_that("KIT-364: the UniProt modal says the window may not respond and that this is normal", {
  modals <- list()
  testthat::local_mocked_bindings(
    showModal = function(ui, ...) {
      modals[[length(modals) + 1L]] <<- as.character(ui)
      invisible(NULL)
    },
    removeModal = function(...) invisible(NULL),
    showNotification = function(...) invisible(NULL),
    removeNotification = function(...) invisible(NULL),
    .package = "shiny"
  )
  workflow_data <- new.env(parent = emptyenv())
  workflow_data$tab_status <- list(design_matrix = "pending")
  session <- shiny::MockShinySession$new()
  utils::capture.output(suppressMessages(shiny::withReactiveDomain(session,
    completeProtDesignPostCheckpoint(workflow_data, list(), session, successMessage = "saved"))))
  expect_length(modals, 1L)
  modal <- gsub("\\s+", " ", modals[[1L]])
  expect_match(modal, "Retrieving UniProt Annotations", fixed = TRUE)
  expect_match(modal, "MultiScholaR may not respond until this finishes, which can take several minutes.", fixed = TRUE)
  expect_match(modal, "This is normal; please leave it open.", fixed = TRUE)
})

test_that("KIT-364: STRING has its own running notice and the other databases keep the short one", {
  texts <- integrationGuiTexts()
  expect_identical(texts[["enrich_running"]], "Running the enrichment.")
  expect_match(texts[["enrich_running_string"]], "sometimes 15 or more", fixed = TRUE)
  expect_match(texts[["enrich_running_string"]], "The window may not respond until it finishes; please leave it open.",
    fixed = TRUE)
  # The run observer chooses the key by the database: STRING gets the long notice, KEGG and Reactome the short one.
  squash <- function(text) gsub("\\s+", "", paste(text, collapse = ""))
  expect_match(squash(deparse(mod_integration_enrichment_server)),
    squash('identical(request$database, "string")) "enrich_running_string" else "enrich_running"'), fixed = TRUE)
})
