library(testthat)
# Audit probe (not for merge): what of the analysis held before stays on the page's record after a load of a session that holds none of it.
test_that("ZZJ leftovers after a load", {
  for (e in parse(testthat::test_path("test-prot-07b-da-handlers-compat.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  testthat::local_mocked_bindings(withProgress = function(message, value, expr) force(expr), incProgress = function(...) invisible(NULL), showNotification = function(...) invisible(NULL), updateTextAreaInput = function(...) invisible(NULL), .package = "shiny")
  obj <- make_mock_protein_da_object(args = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
  session_data <- list(export_timestamp = as.POSIXct("2026-04-23 10:00:00", tz = "UTC"), r6_current_state_name = "correlation_filtered", final_protein_count = 2L, final_sample_count = 2L,
    r6_complete_states = list(correlation_filtered = obj), r6_state_history = "correlation_filtered", contrasts_tbl = data.frame(contrasts = "groupA-groupB", full_format = "A_vs_B=groupA-groupB"),
    design_matrix = obj@design_matrix, config_list = list(globalParameters = list(workflow_type = "DIA")), current_s4_object = obj)
  source_dir <- withr::local_tempdir(); saveRDS(session_data, file.path(source_dir, "filtered_session_data_latest.rds"))
  state_manager <- new.env(parent = emptyenv()); state_manager$states <- list(); state_manager$state_history <- character()
  held <- setdiff(OMIC_RESTART_DERIVED, c("state_manager", "tab_status"))
  start <- c(list(state_manager = state_manager, tab_status = list(normalization = "pending", differential_expression = "locked")), stats::setNames(lapply(held, function(x) list(marker = "of the analysis before")), held))
  workflow_data <- do.call(shiny::reactiveValues, start)
  shiny::testServer(make_prot_da_load_session_module(shiny::reactiveValues(), workflow_data, list(source_dir = source_dir)), { session$setInputs(load_filtered_session = 1); session$flushReact() })
  left <- Filter(function(x) identical(shiny::isolate(workflow_data[[x]]), list(marker = "of the analysis before")), held)
  cat("\n#### LEFTOVERS ####\nfields a new import clears:", paste(held, collapse = ", "), "\nstill those of the analysis before, after the load:", paste(left, collapse = ", "), "\nloaded:", isTRUE(shiny::isolate(workflow_data$tab_status)$normalization == "complete"), "\n")
  expect_true(TRUE)
})
