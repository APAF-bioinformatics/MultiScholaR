note <- function(...) cat(paste0(...), "\n", sep = "", file = file.path(Sys.getenv("AUDIT_OUT"), "probe.txt"), append = TRUE)
fake <- function(history) {
  manager <- structure(new.env(), class = c("DIAStateAdapter", "environment"))
  manager$.context <- list(snapshot = list(state_history = as.list(history)), store = list(execution_owner = NULL))
  manager
}
seenNotes <- function(env = parent.frame()) {
  seen <- new.env(parent = emptyenv()); seen$notes <- character(); seen$modal <- character()
  testthat::local_mocked_bindings(
    showNotification = function(ui, ..., type = "default") { seen$notes <- c(seen$notes, paste0("[", type, "] ", paste(as.character(ui), collapse = " "))); invisible("n") },
    modalDialog = function(title, text, ...) { seen$modal <- c(seen$modal, text); text },
    showModal = function(ui, ...) invisible(force(ui)), removeModal = function(...) invisible(NULL),
    .package = "shiny", .env = env)
  seen
}

test_that("P1: the Q-value tab's Undo in the app when the imported data is not in the history", {
  for (history in list(c("qvalue_filtered", "precursor_rollup"), character(0))) {
    seen <- seenNotes()
    try(suppressWarnings(suppressMessages(shiny::testServer(mod_prot_qc_peptide_qvalue_server, args = list(
      workflow_data = shiny::reactiveValues(state_manager = fake(history)), omic_type = "proteomics", experiment_label = "x"), {
        session$setInputs(revert_qvalue = 1)
      }))))
    note("P1 history=[", paste(history, collapse = ","), "] notes: ", paste(seen$notes, collapse = " || "), " modal: ", paste(seen$modal, collapse = " || "))
  }
  succeed()
})

test_that("P2: the Undo question on one tab while another tab's step is running", {
  seen <- seenNotes()
  manager <- fake(c("raw_data_s4", "qvalue_filtered", "precursor_rollup"))
  workflow <- shiny::reactiveValues(state_manager = manager)
  tab <- function(id) shiny::moduleServer(id, function(input, output, session) {
    installWorkflowManagedStep(session, input, workflow, "peptide_qvalue_filter", publication = list(),
      ui = list(label = id, notification = "q"), deliver = function(result) NULL)
    installQcUndoGuard(input, "revert_x", workflow, undo = function() NULL)
  })
  shiny::testServer(function(input, output, session) { tab("a"); tab("b") }, {
    session$userData$qc_managed_steps[["b-step"]] <- list(active = function() list(phase = "running"))
    session$setInputs(`a-revert_x` = 1)
    session$setInputs(`b-revert_x` = 1)
  })
  note("P2 undo on tab a while tab b's step runs: ", seen$modal[1L])
  note("P2 undo on tab b while tab b's step runs: ", seen$modal[2L])
  succeed()
})

test_that("P3: where the Separation rule's plot is on the proteomics Normalization page", {
  withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
  html <- as.character(htmltools::renderTags(mod_prot_norm_ui("n"))$html)
  writeLines(html, file.path(Sys.getenv("AUDIT_OUT"), "norm-ui.html"), useBytes = TRUE)
  doc <- xml2::read_html(html)
  for (id in c("n-ruv_k_separation_plot", "n-ruv_canonical_correlation_plot", "n-ruv_optimization_table", "n-ruv_optimization_summary", "n-ruv_design")) {
    node <- xml2::xml_find_first(doc, sprintf("//*[@id='%s']", id))
    pane <- xml2::xml_find_first(node, "ancestor::div[contains(concat(' ', @class, ' '), ' tab-pane ')][1]")
    note("P3 ", id, ": found=", !is.na(node), " tab-pane=", if (is.na(pane)) "<none: outside the tabset>" else xml2::xml_attr(pane, "data-value"))
  }
  succeed()
})

test_that("P4: the messages for each kind of held RUV result", {
  separation <- list(best_percentage = NA_real_, best_k = 2L, best_control_genes_index = c(TRUE, TRUE), ruv_applied = TRUE,
    ruv_k_rule = "sweep_bounded", k_sweep = list(best_k = 2L))
  kinds <- list(separation = separation,
    all_features = list(best_percentage = NA_real_, best_k = 2L, best_control_genes_index = c(TRUE, TRUE), ruv_applied = TRUE, ruv_k_rule = "num_sv_be", k_sweep = NULL),
    not_applied = list(best_percentage = NA_real_, best_k = 0L, best_control_genes_index = NULL, ruv_applied = FALSE, ruv_k_rule = "num_sv_be", k_sweep = NULL),
    manual = list(best_percentage = 10, best_k = 2L, best_control_genes_index = c(TRUE, FALSE), best_cancor_plot = NULL),
    skipped = list(ruv_skipped = TRUE))
  for (kind in names(kinds)) {
    plotted <- NULL
    renderProtNormRuvCanonicalCorrelationPlot(list(ruv_optimization_result = kinds[[kind]], normalization_complete = TRUE),
      renderPlotFn = function(expr) eval(substitute(expr), parent.frame()), plotNewFn = function() NULL, textFn = function(x, y, labels, ...) plotted <<- labels)
    note("P4 ", kind, " plot: ", gsub("\n", " / ", plotted))
    note("P4 ", kind, " table: ", prepareProtNormOptimizationResultsTable(kinds[[kind]])$results$Message)
    note("P4 ", kind, " summary: ", gsub("\n", " / ", buildProtNormRuvOptimizationSummary(kinds[[kind]], if (kind == "manual") "manual" else "covariates", "group")))
  }
  succeed()
})
