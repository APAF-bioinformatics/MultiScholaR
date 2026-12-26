# Audit probe (synthetic data only) on the merge: pairs the model cannot estimate, and what a restart leaves on the page.
for (e in parse(testthat::test_path("test-kit204-prot-da-not-tested.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
r10_say <- function(...) cat("\nR10|", ..., "\n")
r10_run <- function(typed, label) {
  design <- k204Design(); design$batch <- rep(c("b1", "b2"), c(8L, 4L)) # C alone in b2: only B against A can be estimated
  f <- k204Owner(k204Object(k204Values(complete = TRUE), design)); f$workflow$contrasts_tbl <- typed; f$da$contrasts_available <- k204Pairs
  m <- k204Quiet(runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group + batch", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0),
    f$da, f$workflow, f$paths, typed, NULL, publish = FALSE))
  copied <- k204Copied(f)
  r10_say(label, "| tested:", paste(m$contrasts$contrasts, collapse = ","), "| results:", paste(names(m$results), collapse = ","), "| generated:", isTRUE(m$comparisons_generated),
    "| not tested:", paste(daNotEstimableLines(m$model$not_estimable), collapse = " "), "| status:", gsub("\n", " ", k204Status(m, k204Pairs)),
    "| page list:", gsub("\n", " // ", daAllPairsNote("list", typed, k204Pairs, TRUE, m, design)),
    "| copied:", paste(copied$table$contrasts, collapse = ","), "| marked:", "chosen_by" %in% names(copied$table), "| report:", copied$report)
  m
}
test_that("R10 pairs that cannot be estimated", {
  a <- r10_run(NULL, "none typed"); expect_null(a$comparisons_generated)
  r10_run(data.frame(contrasts = k204Pairs, stringsAsFactors = FALSE), "all typed")
})
test_that("R10 what a restart, an Undo and a load leave of a run in which nothing could be tested", {
  for (kind in c("restart", "undo")) {
    wd <- shiny::reactiveValues(analysis_restart = 0L, analysis_undone = NULL, tab_status = list(), state_update_trigger = NULL, state_manager = NULL)
    shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) {
      tab <- omicDaPluginTabState()
      onOmicAnalysisRestart(wd, function() restartOmicDaState(tab), "differential_expression")
      registerOmicDaPreRunWarnings(output, wd, "proteomics", input, omicDaNotTested(session))
    }), {
      session$flushReact()
      omicDaNotTested(session)("The comparison C_vs_A was not tested: batch b2 is only in group C.")
      noteDaRunRefusal(tab, wd, "The comparison C_vs_A was not tested"); session$flushReact()
      before <- tryCatch(as.character(output$da_residual_df_lines$html), error = function(e) paste("render error:", conditionMessage(e)))
      if (kind == "restart") wd$analysis_restart <- 1L else wd$analysis_undone <- list(count = 1L, steps = "differential_expression")
      session$flushReact()
      after <- tryCatch(as.character(output$da_residual_df_lines$html), error = function(e) paste("render error:", conditionMessage(e)))
      r10_say(kind, "| status line held:", !is.null(daRunState(tab)$refusal), "| 'not tested' held:", paste(omicDaNotTested(session)(), collapse = " "), "| page before:", before, "| page after:", after)
    })
  }
  succeed()
})
