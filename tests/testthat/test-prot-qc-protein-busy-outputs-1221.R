# Tester build 3 (COVID pack, MaxQuant LFQ): protein Quality Control tabs showed permanent busy indicators on two
# info boxes, and the "Number of Proteins" figure held one bar per step instead of the steps so far.

k1221Module <- function(server, workflow, inputs = list(), outputs) {
  seen <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    workflowSessionApplication = function(session) NULL,
    installWorkflowManagedStep = function(...) {
      step <- new.env(parent = emptyenv())
      step$cancel <- function(...) invisible(NULL)
      step
    }, .package = "MultiScholaR")
  shiny::testServer(server,
    args = list(workflow_data = workflow, experiment_paths = list(), omic_type = "proteomics", experiment_label = "t"), {
      # an input event is what makes the mock session evaluate its outputs
      do.call(session$setInputs, c(list(tab_opened = 1), inputs))
      if (exists("id_preview", inherits = TRUE)) seen$direct <- tryCatch(id_preview(), error = function(e) conditionMessage(e))
      for (name in outputs) seen[[name]] <- tryCatch(output[[name]], error = function(e) {
        seen$errors <- c(seen$errors, paste(name, conditionMessage(e)))
        NULL
      })
    })
  as.list(seen)
}

expectNoOutputErrors <- function(shown) expect_identical(shown$errors, NULL)

# The cutoffs of the filter, by hand: the largest group's allowed missing share applies to every group.
k1221ByHand <- function(design, minReps, minGroups) {
  sizes <- as.numeric(table(design$group))
  c(groupwise = max(round((sizes - pmin(sizes, minReps)) / sizes * 100, 3)),
    max_groups = round((length(sizes) - minGroups) / length(sizes) * 100, 3))
}

test_that("the Calculated Thresholds box shows the cutoffs the filter applies, from the design matrix", {
  fixture <- protNormCoreOwner()
  design <- fixture$original@design_matrix
  expect_true("group" %in% names(design))
  shown <- suppressMessages(k1221Module(mod_prot_qc_protein_intensity_server, fixture$workflow,
    list(min_reps_per_group = 2, min_groups = 1), c("calculated_groupwise_percent", "calculated_max_groups_percent")))
  expected <- k1221ByHand(design, 2, 1)
  expect_identical(shown$calculated_groupwise_percent, sprintf("Groupwise %% cutoff: %.3f%% (calculated)", expected[["groupwise"]]))
  expect_identical(shown$calculated_max_groups_percent, sprintf("Max groups %% cutoff: %.3f%% (calculated)", expected[["max_groups"]]))
})

test_that("the shared cutoff calculation applies the largest group's missing share to every group", {
  design <- data.frame(group = c(rep("a", 6), rep("b", 3)))
  cutoffs <- missingValueCutoffs(design, 2, 2)
  expect_identical(cutoffs$groupwise_cutoff, 66.667)
  expect_identical(cutoffs$max_groups_cutoff, 0)
  preview <- buildProteinIntensityThresholdPreview(design, 2, 2)
  expect_identical(preview$groupwiseText, "Groupwise % cutoff: 66.667% (calculated)")
  expect_identical(preview$maxGroupsText, "Max groups % cutoff: 0.000% (calculated)")
})

k1221Cleanup <- function(workflow) k1221Module(mod_prot_qc_protein_cleanup_server, workflow, list(),
  c("detected_delimiters", "sample_protein_ids"))

test_that("the Accession Cleanup info boxes show the delimiters and sample ids of the current protein table", {
  fixture <- protNormCoreOwner()
  shown <- suppressMessages(k1221Cleanup(fixture$workflow))
  expectNoOutputErrors(shown)
  expect_identical(shown$direct, "diagnostic")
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
  expectNoOutputErrors(shown)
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

test_that("the design builder's Information box shows the table, factors and contrasts", {
  design <- data.frame(Run = c("r1", "r2", "r3"), group = c("a", NA, "b"))
  state <- list(design_matrix = shiny::reactiveVal(design), removed_samples = shiny::reactiveVal("r3"),
    factors = shiny::reactiveVal(c("batch", "sex")), contrasts = shiny::reactiveVal(NULL), omic_type = "proteomics")
  seen <- new.env(parent = emptyenv())
  shiny::testServer(function(input, output, session) {
    registerOmicsDesignOutputs(input, output, session, NULL, state, list(), NA)
  }, {
    session$setInputs(tab_opened = 1)
    seen$shown <- tryCatch(output$session_info, error = function(e) paste("ERROR", conditionMessage(e)))
  })
  shown <- seen$shown
  lines <- strsplit(shown, "\n", fixed = TRUE)[[1L]]
  expect_identical(lines[1:4], c("Total samples: 2", "Assigned samples: 1", "Available factors: batch, sex", "Defined contrasts: 0"))
  expect_match(lines[5], "^Last modified: [0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8}$")
})
