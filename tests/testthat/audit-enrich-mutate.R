# AUDIT (throwaway branch): break one thing of the Enrichment page at a time and see whether its new tests notice.
out <- file.path(getwd(), "audit-mutate")
dir.create(out, showWarnings = FALSE)
p <- "R/mod_omic_enrich_panels.R"; m <- "R/mod_omic_enrich.R"; h <- "R/func_general_enrichment_engine_helpers.R"
cases <- list(
  none = NULL,
  stale_state = c(p, 'return(page("ready", "outdated", "stale"))', ''),
  refused_state = c(p, 'if (!is.null(unfinished)) return(page("refused"))', ''),
  running_state = c(p, 'if (isTRUE(background$active)) return(page("running"))', ''),
  nothing_tested = c(p, 'return(page("done", "nothing", "nothing_tested"))', 'return(page("done"))'),
  earlier_table = c(p, 'if (earlier_table) return(page("not_ready", if (isTRUE(tab$analysis_complete)) "outdated" else "not_ready", "table"))', ''),
  reason_running = c(p, 'if (isTRUE(background$active)) return("The enrichment analysis is running.")', ''),
  reason_no_da = c(p, 'if (is.null(tab$da_results_data)) return("There is no differential analysis to test yet.")', ''),
  reason_earlier_table = c(p, 'return("The differential analysis was made on an earlier table.")', 'NULL'),
  reason_other_step = c(p, 'if (!is.null(busy)) return(omicDaReasonWords(busy))', ''),
  reason_organism = c(p, 'if (omicEnrichPageNoOrganism(input$organism_taxid)) return("No organism is entered.")', ''),
  reason_cutoff = c(p, 'if (any(c(input$up_cutoff, input$down_cutoff) < 0, na.rm = TRUE)) return("A fold change cutoff is negative.")', ''),
  reason_file = c(p, '"Choose your annotation file, or select UniProt (default)."', 'NULL'),
  download_stale = c(p, 'if (stale()) return("The results are out of date: run the enrichment again.")', ''),
  cancelled_bar = c(p, 'if (state$look == "ready" && isTRUE(background$cancelled)) {', 'if (FALSE) {'),
  results_box = c(p, 'shinyjs::toggle(id = "results_box", condition = shown)', 'shinyjs::toggle(id = "results_box", condition = TRUE)'),
  correction_box = c(p, 'condition = !identical(used, "clusterprofiler"))', 'condition = identical(used, "clusterprofiler"))'),
  organism_changed = c(p, 'if (changed) omicEnrichOrganismChangedNotice()', 'if (FALSE) ""'),
  tool_tab = c(p, 'if (!is.null(used)) shiny::updateTabsetPanel(session, "enrichment_method_tabs", selected = used)', ''),
  page_button = c(p, 'button = omicEnrichRunLabel(), variant = value$variant', 'variant = value$variant'),
  up_down_swapped = c(p, 'found$up, found$down), settings', 'found$down, found$up), settings'),
  settings_of_inputs = c(p, 'protEnrichValue(used$q_cutoff), if', '"0.05", if'),
  undo_restart = c(m, '    restartOmicEnrichState(tab, ran)\n  }, "enrichment_analysis")', '  }, "enrichment_analysis")'),
  forget_restart = c(m, '    forget_run(results = TRUE)\n    restartOmicEnrichState', '    restartOmicEnrichState'),
  forget_loaded = c(m, '    forget_run(results = TRUE)\n    showOmicEnrichLoadedSession', '    showOmicEnrichLoadedSession'),
  forget_new_da = c(m, 'list(workflowData$da_analysis_results_list, workflowData$results_made), forget_run()', 'list(workflowData$da_analysis_results_list), forget_run()'),
  forget_time = c(m, 'if (results) session$userData$omicEnrichDoneAt <- NULL', ''),
  forget_cancel = c(m, 'if (isTRUE(background$cancelled)) {\n      background$cancelled <- FALSE', 'if (FALSE) {'),
  unsaved_state = c(p, 'if (omicEnrichPageUnsaved(tab)) return(page("refused", "unsaved"))', ''),
  unsaved_download = c(p, 'if (omicEnrichPageUnsaved(tab)) return(omicEnrichUnsavedRunText())', ''),
  run_contrasts = c(p, 'tab$da_results_data$contrasts %||% resolveProtEnrichContrastsTable(workflowData)', 'resolveProtEnrichContrastsTable(workflowData)'))
cases <- c(cases, list(
  stale_no_organism = c(p, 'if (omicEnrichPageNoOrganism(input$organism_taxid)) return(page("not_ready", "outdated", "organism"))', ''),
  results_box_resend = c(p, 'if (!is.null(selectedTab)) selectedTab()\n    shown <-', 'shown <-'),
  cancel_over_result = c(p, 'if (state$look %in% c("done", "nothing") && isTRUE(background$cancelled)) {', 'if (FALSE) {'),
  cutoffs_changed = c(p, 'if (cutoffs_changed) omicEnrichCutoffsChangedNotice()', 'if (FALSE) ""'),
  finished_untested = c(p, 'if (length(folder) && !isTRUE(counts()[[shown_name]]$nothing_tested))', 'if (length(folder))'),
  error_notice = c(p, 'if (grepl("organism_taxid", message, fixed = TRUE)) {\n    message', 'if (FALSE) {\n    message')))
one <- function(root, case) {
  setwd(root)
  ns <- loadNamespace("MultiScholaR")
  if (!is.null(case)) {
    text <- paste(readLines(case[1L]), collapse = "\n")
    n <- lengths(regmatches(text, gregexpr(case[2L], text, fixed = TRUE)))
    if (n != 1L) return(paste("NOT APPLIED: found", n))
    code <- parse(text = sub(case[2L], case[3L], text, fixed = TRUE), keep.source = FALSE)
    for (e in code) if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]])) {
      name <- as.character(e[[2L]])
      if (!exists(name, ns, inherits = FALSE)) next
      base::unlockBinding(name, ns)
      assign(name, eval(e[[3L]], ns), ns)
      if (name %in% getNamespaceExports("MultiScholaR") && paste0("package:MultiScholaR") %in% search()) next
    }
  }
  found <- lapply("test-ux-layout-enrich-page.R", function(f) {
    r <- as.data.frame(testthat::test_file(file.path("tests/testthat", f), package = "MultiScholaR",
      load_package = "installed", reporter = "silent", stop_on_failure = FALSE))
    paste(f, "checks", sum(r$nb), "failed", sum(r$failed), "errors", sum(r$error), "skipped", sum(r$skipped))
  })
  paste(unlist(found), collapse = " | ")
}
for (name in names(cases)) {
  said <- tryCatch(callr::r(one, list(getwd(), cases[[name]]), timeout = 420), error = function(e) paste("ERROR", conditionMessage(e)))
  line <- paste("MUTATE", name, ":", said)
  cat(line, "\n", sep = "")
  cat(line, "\n", sep = "", file = file.path(out, "mutate.txt"), append = TRUE)
}
