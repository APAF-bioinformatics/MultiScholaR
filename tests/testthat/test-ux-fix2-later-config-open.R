library(testthat)

# "Load Filtered Session" says "already open" only while the project files it would replace are still the ones the
# window's export wrote. An edited config.ini asks again; what the app itself writes there does not. Made-up data only.

local({
  for (e in parse(testthat::test_path("test-workflow-omics-sessions.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
  }
  for (e in parse(testthat::test_path("test-ux-fix2-rna-session.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
  }
})

laterConfigLines <- c("[deAnalysisParameters]", "formula_string = ~ 0 + group", "", "[qc]", "threshold=0.5")

#' The checks on an exported project: `open()` is what the load button asks.
laterConfigChecks <- function(open, source_dir) {
  config <- file.path(source_dir, "config.ini")
  exported <- readLines(config)
  expect_true(open(), info = "nothing changed since the export")

  writeLines(sub("~ 0 + group", "~ 0 + group + batch", exported, fixed = TRUE), config)
  expect_false(open(), info = "the formula was edited")
  writeLines(sub("threshold=0.5", "threshold=0.9", exported, fixed = TRUE), config)
  expect_false(open(), info = "a setting was edited")
  writeLines(exported, config)
  expect_true(open(), info = "the edit was taken back")

  # A later save or analysis writes the same formula again, with the time it was saved.
  stampOmicsDaFormulaTime(config)
  expect_false(identical(readLines(config), exported))
  expect_true(open(), info = "the app's own time line")

  writeLines("later", file.path(source_dir, "qc_params.RDS"))
  expect_true(open(), info = "a file added since is not replaced by the load")
  unlink(path.expand(file.path(source_dir, "qc_params.RDS")), expand = FALSE)

  unlink(path.expand(config), expand = FALSE)
  expect_false(open(), info = "the file the export wrote is gone")
}

for (omic in c("lipidomics", "metabolomics")) {
  case <- omicsSessionCase(omic)

  test_that(sprintf("%s: an edited config.ini is noticed by the load", omic), {
    skip_if_not(workflowOwnerCapable())
    source_dir <- file.path(withr::local_tempdir(), "source")
    dir.create(source_dir)
    writeLines(laterConfigLines, file.path(source_dir, "config.ini"))
    session <- omicsOwnerSession()
    workflow <- omicsSessionWorkflow(case, source_dir, session)
    withr::defer(closeDIAStateAdapter(workflow$state_manager))
    workflow$config_list <- list(deAnalysisParameters = list(formula_string = "~ 0 + group"), qc = list(threshold = 0.5))
    shiny::withReactiveDomain(session, omicsSessionExport(case, workflow, source_dir))
    file <- omicGuiConfig(omic)$da$session_load$file
    laterConfigChecks(function() shiny::withReactiveDomain(session,
      omicsSessionFileIsOpen(workflow, NULL, list(source_dir = source_dir), file)), source_dir)
  })
}

test_that("transcriptomics: an edited config.ini is noticed by the load", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  exported <- trx_fix$project(root)
  writeLines(laterConfigLines, file.path(exported$source_dir, "config.ini"))
  config_list <- exported$workflow$config_list
  config_list$deAnalysisParameters$formula_string <- "~ 0 + group"
  config_list$qc <- list(threshold = 0.5)
  exported$workflow$config_list <- config_list
  trx_fix$trxSessionExport(exported)
  laterConfigChecks(function() shiny::isolate(omicsSessionFileIsOpen(exported$workflow, NULL, exported$paths)),
    exported$source_dir)
})
