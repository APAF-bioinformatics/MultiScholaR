# Audit probe, never merged: study_parameters.txt after loading an older `.rds` session. LOOK lines are read by the
# auditor. Synthetic data only.
library(testthat)
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-ux-fix2-session-prot.R",
    "test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R", "test-workflow-native-session.R",
    "test-ux-fix2-session-h2.R", "test-ux-fix2-session-rds.R")) {
  for (e in parse(testthat::test_path(file))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}

lookLines <- function(workflow, omic, label, object = NULL, extra = list()) {
  manager <- workflow$state_manager
  record <- buildWorkflowAnalysisRecord(manager)
  facts <- reportRecordFacts(record)
  message("LOOK ", label, " record | complete=", facts$complete, " | ", paste(facts$states, vapply(facts$steps,
    function(step) step$operation, ""), sep = ":", collapse = " "))
  root <- withr::local_tempdir()
  for (name in names(extra)) assign(name, extra[[name]], envir = workflow)
  utils::capture.output(suppressMessages(createWorkflowArgsFromConfig(workflow_name = "look", source_dir_path = root,
    final_s4_object = object %||% getWorkflowStateReference(manager), workflow_data = workflow, omic_type = omic)))
  lines <- readLines(file.path(root, "study_parameters.txt"))
  at <- grep("not applied|not recorded|\\* Status|\\* Reason|^RUV-III|\\[ruv|\\* Applied|Whether applied", lines, ignore.case = TRUE)
  for (line in lines[at]) message("LOOK ", label, " file | ", line)
  jsonlite::write_json(record, file.path(root, "analysis_record.json"), auto_unbox = TRUE, null = "null", force = TRUE)
  invisible(list(root = root, lines = lines))
}

test_that("proteomics .rds with its whole history, corrected with RUV", {
  uxfShiny()
  withr::local_options(multischolar.dia_native_sessions = TRUE)
  for (case in c("ruv", "skipped")) {
    old <- makeDIANativeSessionFixture(withr::local_tempdir())
    states <- old$manager$states
    message("LOOK fixture states | ", paste(names(states), collapse = " "))
    last <- states[[old$manager$current_state]]
    object <- old$final
    object@args$ruvIII_C_Varying <- list(ruv_number_k = 2, ruv_grouping_variable = "group")
    last$data <- object
    chain <- c("raw_data_s4", "protein_replicate_filtered", if (case == "ruv") "ruv_corrected" else "normalized", "correlation_filtered")
    records <- stats::setNames(rep(list(last), length(chain)), chain)
    value <- c(old$metadata, list(r6_complete_states = records, r6_state_history = as.list(chain),
      r6_current_state_name = "correlation_filtered", current_s4_object = object, correlation_filtered_s4 = object))
    value$ruv_mode <- if (case == "ruv") "automatic" else "skip"
    value$export_timestamp <- Sys.time()
    loaded <- uxpIngest(value, makeDIANativeGuiPaths(withr::local_tempdir()))
    message("LOOK proteomics ", case, " load | ", loaded$status, " ", loaded$message)
    if (identical(loaded$status, "loaded")) lookLines(loaded$workflow, "proteomics", paste("proteomics", case),
      extra = list(config_list = list(globalParameters = list(workflow_type = "DIA"), ruvIII_C_Varying = list(ruv_number_k = 5),
        srlQvalueProteotypicPeptideClean = list(qvalue_threshold = 0.01)),
        ruv_optimization_result = if (case == "ruv") list(best_k = 2, best_percentage = 10) else list(ruv_skipped = TRUE)))
    closeDIAStateAdapter(old$manager)
  }
  expect_true(TRUE)
})

for (omic in c("lipidomics", "metabolomics")) local({
  omic <- omic
  test_that(paste(omic, "an .rds that records RUV skip, and the report's reading"), {
    case <- omicsSessionCase(omic)
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    loaded <- h2Load(case, paths, rdsFile(case, root))
    message("LOOK ", omic, " load | ", loaded$result$status)
    message("LOOK ", omic, " session | ", shiny::isolate(loaded$workflow$session_norm_tab$ruv_inputs$ruv_mode_recorded))
    out <- lookLines(loaded$workflow, omic, omic)
    template <- readLines(system.file("reports", omic, paste0(omic, "_report.rmd"), package = "MultiScholaR"))
    env <- new.env(parent = globalenv())
    env$d66_log <- function(...) NULL
    for (part in parse(text = knitr::purl(text = template, documentation = 0L, quiet = TRUE))) {
      if (is.call(part) && identical(part[[1L]], as.name("<-")) && is.call(part[[3L]]) &&
          identical(part[[3L]][[1L]], as.name("function"))) eval(part, env)
    }
    env$d66_log <- function(...) NULL
    study <- env$ReadStudyParamsNew(file.path(out$root, "study_parameters.txt"))
    numbers <- env$ExtractStudyParametersNew(study)
    message("LOOK ", omic, " report from file | ruv_applied=", numbers$ruv_applied)
    numbers <- MultiScholaR:::workflowRecordReportParameters(file.path(out$root, "analysis_record.json"), numbers, study)
    message("LOOK ", omic, " report with record | ruv_applied=", numbers$ruv_applied, " itsd=", numbers$itsd_applied)
    expect_true(TRUE)
  })
})
