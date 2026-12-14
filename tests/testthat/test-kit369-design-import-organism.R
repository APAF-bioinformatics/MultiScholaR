# KIT-369 (with KIT-387 and the design-window line of KIT-384): the proteomics "Import Existing Design" window shows the
# session's organism instead of a fixed 9606 / Homo sapiens, and says which of its fields apply when.

kit369Modal <- function(workflowData, env = parent.frame()) {
  seen <- new.env(parent = emptyenv())
  seen$html <- NULL
  testthat::local_mocked_bindings(
    showModal = function(ui, ...) seen$html <- as.character(ui),
    .package = "shiny", .env = env)
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true", .local_envir = env)
  suppressMessages(shiny::testServer(function(input, output, session) {
    registerProtDesignImportModalShell(input, output, session, c(Home = tempdir()), shiny::reactiveVal(NULL),
      workflowData = workflowData)
  }, {
    session$setInputs(show_import_modal = 1L)
  }))
  seen$html
}

kit369Field <- function(html, id) {
  pattern <- sprintf("id=\"[^\"]*%s\"[^>]*value=\"([^\"]*)\"", id)
  sub(pattern, "\\1", regmatches(html, regexpr(pattern, html)))
}

test_that("KIT-369: a first resume import keeps the session's organism when the box is confirmed as shown", {
  workflow <- new.env(parent = emptyenv())
  workflow$taxon_id <- 562
  workflow$organism_name <- "Escherichia coli"
  workflow$config_list <- list(globalParameters = list(workflow_type = "DIA"))
  workflow$column_mapping <- list(protein_col = "Protein.Ids", run_col = "Run", quantity_col = "Precursor.Quantity")
  workflow$state_manager <- list(setWorkflowType = function(value) invisible(NULL))

  html <- kit369Modal(workflow)
  shownTaxon <- as.numeric(kit369Field(html, "import_taxon_id"))
  shownName <- kit369Field(html, "import_organism_name")
  expect_identical(shownTaxon, 562)
  expect_identical(shownName, "Escherichia coli")

  # What a browser would send for the unedited box, on a first import with no later steps.
  suppressMessages(initializeProtDesignImportedWorkflowState(
    workflowData = workflow,
    importedDesign = data.frame(Run = "S1", group = "A", replicates = 1),
    importedDataCln = data.frame(Run = "S1", Protein.Ids = "P1", Precursor.Quantity = 10),
    importedContrasts = data.frame(contrasts = "groupA-groupB"),
    taxonId = shownTaxon,
    organismName = shownName))
  expect_identical(workflow$taxon_id, 562)
  expect_identical(workflow$organism_name, "Escherichia coli")
})

test_that("KIT-369: an organism that is not set (missing, NA, text, zero) falls back to human, each box on its own", {
  fallback <- function(taxon, name) {
    workflow <- new.env(parent = emptyenv())
    if (!is.null(taxon)) workflow$taxon_id <- taxon
    if (!is.null(name)) workflow$organism_name <- name
    protDesignModalOrganismDefaults(workflow)
  }
  expect_identical(fallback(NULL, NULL), list(taxon_id = 9606, organism_name = "Homo sapiens"))
  expect_identical(fallback(NA, NA_character_), list(taxon_id = 9606, organism_name = "Homo sapiens"))
  expect_identical(fallback("abc", "  ")$taxon_id, 9606)
  expect_identical(fallback(0, "")$organism_name, "Homo sapiens")
  expect_identical(fallback("10090", "Mus musculus"), list(taxon_id = 10090, organism_name = "Mus musculus"))
  expect_identical(fallback(NA, "Mus musculus")$organism_name, "Mus musculus")
  expect_identical(protDesignModalOrganismDefaults(NULL)$taxon_id, 9606)
})

test_that("KIT-387 and KIT-384 (DRAFT): the window says which fields apply when, and helps find the taxonomy ID", {
  html <- kit369Modal(NULL)
  expect_identical(as.numeric(kit369Field(html, "import_taxon_id")), 9606)
  expect_false(grepl("Required for protein accession cleanup", html, fixed = TRUE))
  expect_true(grepl("Only for a folder saved earlier by MultiScholaR. For a design file alone these are not used",
    html, fixed = TRUE))
  expect_true(grepl("https://www.ncbi.nlm.nih.gov/taxonomy", html, fixed = TRUE))
  expect_false(grepl("fills these boxes itself", html, fixed = TRUE))
})
