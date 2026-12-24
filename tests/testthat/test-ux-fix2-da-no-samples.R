# QC audit: a correlation filter that removes every sample. The next press on the DA page ended the app session.
noSamplesCase <- function(omic, env = parent.frame()) {
  testthat::skip_if_not(workflowOwnerCapable())
  type <- if (omic == "lipid") "lipidomics" else "metabolomics"
  object <- omicsDaContrastsFixture(omic)
  paths <- list(source_dir = withr::local_tempdir(.local_envir = env), da_output_dir = withr::local_tempdir(.local_envir = env),
    publication_graphs_dir = withr::local_tempdir(.local_envir = env))
  workflow <- list2env(list(contrasts_tbl = omicsDaContrastsTable(), design_matrix = object@design_matrix,
    config_list = list(da = list(mode = "test")), tab_status = list(normalization = "complete",
      differential_analysis = "pending")), parent = emptyenv())
  workflow <- omicsTestOwner(object, paste0(omic, "_normalized"), workflow = workflow, omic_type = type,
    experiment_paths = paths, env = env)
  list(omic = omic, type = type, workflow = workflow, paths = paths,
    norm = if (omic == "lipid") mod_lipid_norm_server else mod_metab_norm_server,
    da = if (omic == "lipid") mod_lipid_da_server else mod_metab_da_server)
}

# apply the real correlation filter at `threshold` through the Normalization tab's own button
noSamplesFilter <- function(case, threshold) {
  suppressMessages(suppressWarnings(shiny::testServer(case$norm, args = list(id = "norm", workflow_data = case$workflow,
    experiment_paths = case$paths, omic_type = case$type, experiment_label = "test"), {
    norm_data <- session$returned
    norm_data$post_norm_obj <- getWorkflowStateReference(case$workflow$state_manager, paste0(case$omic, "_normalized"))
    norm_data$normalization_complete <- TRUE
    session$setInputs(ruv_grouping_variable = "group", min_pearson_correlation_threshold = threshold)
    session$setInputs(apply_correlation_filter = 1L)
  })))
}

noSamplesPress <- function(case) {
  seen <- new.env()
  seen$notes <- character()
  seen$errors <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) {
    seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " "))
    "id"
  }, removeNotification = function(...) NULL, .package = "shiny")
  suppressMessages(suppressWarnings(shiny::testServer(function(input, output, session) {
    session$onUnhandledError(function(error) seen$errors <- c(seen$errors, conditionMessage(error)))
    case$da("de", case$workflow, case$paths, case$type, "test")
  }, {
    session$setInputs(`de-da_q_val_thresh` = 0.05, `de-treat_lfc_cutoff` = 0, `de-formula_string` = "~ 0 + group")
    session$flushReact()
    seen$status <- paste(output[["de-da_status"]], collapse = " ")
    session$setInputs(`de-run_da_analysis` = 1L)
    session$flushReact()
    seen$closed <- session$isClosed()
  })))
  seen
}

for (omic in c("lipid", "metab")) {
  test_that(paste("a correlation filter that removes every sample: the press is refused and the session lives,", omic), {
    case <- noSamplesCase(omic)
    noSamplesFilter(case, 0.99)
    expect_identical(case$workflow$state_manager$current_state, paste0(omic, "_correlation_filtered"))
    seen <- noSamplesPress(case)
    expect_identical(seen$errors, character())
    expect_false(isTRUE(seen$closed))
    text <- paste("No samples are left: the correlation filter removed all of them. On the Normalization tab, apply the",
      "filter again with a lower threshold, or skip it.")
    expect_true(text %in% seen$notes)
    expect_match(seen$status, text, fixed = TRUE)
    # what the sentence says to do works
    noSamplesFilter(case, 0)
    again <- noSamplesPress(case)
    expect_identical(again$errors, character())
    expect_no_match(again$status, "No samples are left")
  })
}

test_that("the proteomics Run button says the same when no sample is left", {
  testthat::local_mocked_bindings(workflowSessionRunningStep = function(...) NULL, protNormRuvFailed = function(...) FALSE,
    protNormRuvPendingForDa = function(...) FALSE,
    readDIAStateMetadata = function(...) list(slots = list(design_matrix = data.frame(Run = character()))))
  manager <- list2env(list(workflow_type = "TMT", current_state = "correlation_filtered"))
  expect_match(omicDaPluginRunBlocker(list(state_manager = manager)), "^No samples are left: the correlation filter")
})
