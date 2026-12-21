# Tester build 3 (COVID pack, MaxQuant LFQ): protein Quality Control tabs showed permanent busy indicators on two
# info boxes, and the "Number of Proteins" figure held one bar per step instead of the steps so far.

k1221Intensity <- function() {
  seen <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    workflowSessionApplication = function(session) NULL,
    installWorkflowManagedStep = function(...) {
      step <- new.env(parent = emptyenv())
      step$cancel <- function(...) invisible(NULL)
      step
    }, .package = "MultiScholaR")
  shiny::testServer(mod_prot_qc_protein_intensity_server,
    args = list(workflow_data = shiny::reactiveValues(state_manager = NULL), experiment_paths = list(),
      omic_type = "proteomics", experiment_label = "t"), {
      session$setInputs(min_reps_per_group = 2, min_groups = 3)
      seen$groupwise <- tryCatch(output$calculated_groupwise_percent, error = function(e) NULL)
      seen$max_groups <- tryCatch(output$calculated_max_groups_percent, error = function(e) NULL)
    })
  as.list(seen)
}

test_that("the protein intensity filter's Calculated Thresholds box is rendered from the replicate inputs", {
  shown <- k1221Intensity()
  expect_identical(shown$groupwise, "Group passes: >= 2 distinct observed runs")
  expect_identical(shown$max_groups, "Protein passes: >= 3 biological groups")
})

k1221Cleanup <- function(workflow) {
  seen <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    workflowSessionApplication = function(session) NULL,
    installWorkflowManagedStep = function(...) {
      step <- new.env(parent = emptyenv())
      step$cancel <- function(...) invisible(NULL)
      step
    }, .package = "MultiScholaR")
  shiny::testServer(mod_prot_qc_protein_cleanup_server,
    args = list(workflow_data = workflow, experiment_paths = list(), omic_type = "proteomics", experiment_label = "t"), {
      seen$delimiters <- tryCatch(output$detected_delimiters, error = function(e) NULL)
      seen$samples <- tryCatch(output$sample_protein_ids, error = function(e) NULL)
    })
  as.list(seen)
}

test_that("the Accession Cleanup info boxes show the delimiters and sample ids of the current protein table", {
  fixture <- protNormCoreOwner()
  shown <- suppressMessages(k1221Cleanup(fixture$workflow))
  ids <- fixture$original@protein_quant_table[[fixture$original@protein_id_column]]
  expect_true(is.character(shown$delimiters) && length(shown$delimiters) == 1L && nzchar(shown$delimiters))
  expect_false(grepl("^(Not available|Unable)", shown$delimiters))
  expect_true(is.character(shown$samples) && length(shown$samples) == 1L && nzchar(shown$samples))
  lines <- strsplit(shown$samples, "\n", fixed = TRUE)[[1L]]
  expect_gt(length(lines), 0L)
  expect_true(all(lines %in% ids))
  # the delimiter counts are those of the table's ids
  for (delimiter in c(";", ":", ",", "|", "/", "_")) {
    n <- sum(grepl(delimiter, ids, fixed = TRUE))
    expect_identical(grepl(paste0(delimiter, " (", n, " IDs)"), shown$delimiters, fixed = TRUE), n > 0L, info = delimiter)
  }
})

test_that("the Accession Cleanup info boxes say so in plain words when there is no protein table yet", {
  shown <- k1221Cleanup(list(state_manager = NULL))
  expect_identical(shown$delimiters, "Not available yet: the protein table has not been loaded.")
  expect_identical(shown$samples, "Not available yet: the protein table has not been loaded.")
})

test_that("a managed protein step's display starts from the progress the session already holds", {
  held <- methods::new("FilteringProgress", steps = "10_protein_accession_cleaned", proteins = 766)
  owner <- new.env()
  owner$filtering_progress <- held
  captured <- new.env()
  testthat::local_mocked_bindings(
    getDIAActiveManager = function(...) list(.context = list(experiment_paths = list())),
    withDIAProteinProgressIds = function(manager, reference, summary, ...) summary,
    publishDIAQvalueOutput = function(manager, result, arguments, render_fn) {
      captured$prior <- result$priorProgress
      invisible(NULL)
    }, .package = "MultiScholaR")
  result <- list(stateReference = list(entity_id = "s"), filteringSummary = list(), resultText = "x")
  domain <- shiny::MockShinySession$new()
  domain$userData$workflow_data <- owner
  shiny::withReactiveDomain(domain, {
    publishDIAProteinProgress(result, "11_protein_intensity_filtered", "proteomics", "t", function(...) NULL)
  })
  expect_identical(captured$prior$steps, "10_protein_accession_cleaned")
  expect_identical(captured$prior$proteins, 766)
})
