library(testthat)
# Audit probe: session files that hold the newly recorded fields, opened by this version. Prints "AUN ...".
test_that("AUN files with the new fields open as those without", {
  for (e in parse(testthat::test_path("test-workflow-native-session.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  withr::local_options(multischolar.dia_native_sessions = TRUE)
  said <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) { said <<- c(said, paste(as.character(ui), collapse = " ")); invisible("n") }, .package = "shiny")
  params <- list(q_value_threshold = 0.1, log_fold_change_cutoff = 0.2, treat_enabled = TRUE, formula_string = "~ 0 + group", timestamp = as.POSIXct(1e9), significance_method = "bh")
  fields <- list(da_ui_params = params, enrichment_ui_params = list(up_log2fc_cutoff = 1, q_value_cutoff = 0.05), enrichment_organism_filter = list(enabled = FALSE))
  describe <- function(manager) if (inherits(manager, "DIAStateAdapter")) withDIAStateScope(manager, function() paste("states", paste(unlist(manager$getHistory()), collapse = ","),
    "| table", digest::digest(as.data.frame(manager$getState(manager$current_state)@protein_quant_table)))) else "no owner"
  archive <- function(extra, label) {
    fixture <- makeDIANativeSessionFixture(withr::local_tempdir(.local_envir = parent.frame()))
    manager <- fixture$manager
    convertDIANativeLegacyCheckpoints(manager)
    acknowledgeDIAOutputs(manager, getDIAStateReference(manager), "correlation")
    metadata <- fixture$metadata; metadata[names(extra)] <- extra
    out <- runDIANativeSessionExport(manager, metadata, withr::local_tempdir(.local_envir = parent.frame()))
    closeDIAStateAdapter(manager)
    paths <- makeDIANativeGuiPaths(withr::local_tempdir(.local_envir = parent.frame()))
    workflow <- new.env(parent = emptyenv()); workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    result <- tryCatch({ utils::capture.output({ imported <- openDIANativeSession(out$publication$archive_path, paths$source_dir)
      arguments <- list(imported, workflow, makeDIANativeFixtureSession(), paths$source_dir, paths)
      do.call(adoptDIANativeSession, arguments) }); "opened" }, error = function(e) paste("REFUSED", cli::ansi_strip(conditionMessage(e))))
    message("AUN archive, ", label, " | ", result, " | ", describe(workflow$state_manager), " | page holds settings: ", length(workflow$da_ui_params) > 0L)
    if (inherits(workflow$state_manager, "DIAStateAdapter")) closeDIAStateAdapter(workflow$state_manager)
    expect_identical(result, "opened")
  }
  archive(list(), "without"); archive(fields, "with the new fields")
  rds <- function(extra, label) {
    fixture <- makeDIANativeSessionFixture(withr::local_tempdir(.local_envir = parent.frame()))
    value <- c(fixture$metadata, list(r6_complete_states = fixture$manager$states, r6_state_history = fixture$manager$getHistory(),
      r6_current_state_name = fixture$manager$current_state, current_s4_object = fixture$final, correlation_filtered_s4 = fixture$final))
    value$ruv_mode <- "automatic"; value$export_timestamp <- as.POSIXct(1e9); value[names(extra)] <- extra
    paths <- makeDIANativeGuiPaths(withr::local_tempdir(.local_envir = parent.frame()))
    file <- file.path(paths$source_dir, "filtered_session_data_latest.rds"); saveRDS(value, file)
    workflow <- new.env(parent = emptyenv()); workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    result <- tryCatch({ utils::capture.output(ingestDIANativeLegacySession(readRDS(file), workflow, makeDIANativeFixtureSession(), paths$source_dir, paths)); "opened" },
      error = function(e) paste("REFUSED", cli::ansi_strip(conditionMessage(e))))
    message("AUN .rds, ", label, " | ", result, " | ", describe(workflow$state_manager))
    if (inherits(workflow$state_manager, "DIAStateAdapter")) closeDIAStateAdapter(workflow$state_manager)
    closeDIAStateAdapter(fixture$manager)
    expect_identical(result, "opened")
  }
  rds(list(), "without"); rds(list(da_significance_method = "bh"), "with the method")
  message("AUN said: ", paste(said, collapse = " // "))
})
for (omic in c("lipid", "metab")) test_that(paste("AUN", omic, ".rds with the method"), {
  omics <- function(what) get(sprintf("module_ci_%s_da_%s", omic, what))
  for (method in c("none", "bh")) {
    root <- withr::local_tempdir(); data <- omics("session_data")()
    if (method == "bh") data$da_significance_method <- "bh"
    saveRDS(data, file.path(root, paste0(omic, "_filtered_session_data_latest.rds")))
    result <- omics("load")(list(source_dir = root), omics("workflow")(data$current_s4_object), omics("data_env")(), omics("capture_ui")())
    message("AUN ", omic, " .rds method ", method, " | ", result$status)
    expect_identical(result$status, "success")
  }
})
