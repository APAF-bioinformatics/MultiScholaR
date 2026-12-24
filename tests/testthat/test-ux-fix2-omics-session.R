library(testthat)

# G1-35 parity: a lipidomics or metabolomics session loaded into a new project keeps the earlier steps in its record,
# ticks the steps it holds and says what to do next. An `.rds` of an earlier version still loads. The owner fixtures and
# the export are test-workflow-omics-sessions.R's.

local({
  for (e in parse(testthat::test_path("test-workflow-omics-sessions.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
  }
})

omicsParityStatus <- function() {
  list(setup_import = "pending", design_matrix = "disabled", quality_control = "disabled", normalization = "disabled",
    differential_analysis = "disabled", session_summary = "disabled")
}

# Press "Load Filtered Session" in an empty project that holds `files`; what the page is told is returned.
omicsParityLoad <- function(case, files, root) {
  source_dir <- file.path(root, "source")
  dir.create(source_dir, recursive = TRUE)
  file.copy(files, source_dir)
  session <- omicsOwnerSession()
  workflow <- omicsSessionWorkflow(case, source_dir, session, commit = FALSE)
  workflow$tab_status <- omicsParityStatus()
  notes <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) notes <<- c(notes, ui),
    removeNotification = quietFn, updateSelectInput = quietFn, updateTextAreaInput = quietFn, .package = "shiny")
  config <- omicGuiConfig(case$omic)
  tab <- new.env()
  shiny::withReactiveDomain(session, shiny::isolate(loadOmicDaSession(session, workflow, tab,
    list(source_dir = source_dir), config$da, config$binding$binding)))
  list(workflow = workflow, tab = tab, notes = paste(notes, collapse = " | "))
}

omicsParityExported <- function(case, root) {
  source_dir <- file.path(root, "source")
  dir.create(source_dir, recursive = TRUE)
  workflow <- omicsSessionWorkflow(case, source_dir, omicsOwnerSession())
  omicsSessionExport(case, workflow, source_dir)
  list(workflow = workflow, source_dir = source_dir,
    files = list.files(source_dir, full.names = TRUE),
    steps = buildWorkflowAnalysisRecord(workflow$state_manager)$steps,
    history = as.character(unlist(workflow$state_manager$getHistory())))
}

for (omic in c("lipidomics", "metabolomics")) {
  case <- omicsSessionCase(omic)

  test_that(sprintf("a loaded %s session keeps the record, ticks its steps and says what is next", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    exported <- omicsParityExported(case, file.path(root, "a"))
    loaded <- omicsParityLoad(case, exported$files, file.path(root, "b"))
    owner <- loaded$workflow$state_manager
    expect_identical(as.character(unlist(owner$getHistory())), exported$history)
    expect_identical(buildWorkflowAnalysisRecord(owner)$steps, exported$steps)
    expect_identical(unname(unlist(loaded$workflow$tab_status[c("setup_import", "design_matrix", "quality_control",
      "normalization", "differential_analysis")])), c("complete", "complete", "complete", "complete", "pending"))
    expect_match(loaded$notes, "loaded. Next: press 'Run Differential Abundance'", fixed = TRUE)
    expect_identical(loaded$tab$current_state_name, case$states[[2]])
    expect_identical(loaded$tab$assays_available, names(methods::slot(case$object, case$slot)))
    expect_identical(loaded$workflow$contrasts_tbl, exported$workflow$contrasts_tbl)
  })

  test_that(sprintf("an .rds-only %s session, and one written after the archive, still load", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    exported <- omicsParityExported(case, file.path(root, "a"))
    latest <- paste0(case$prefix, "_filtered_session_data_latest.rds")

    # An earlier version wrote the `.rds` files only.
    old <- omicsParityLoad(case, file.path(exported$source_dir, latest), file.path(root, "old"))
    expect_identical(old$tab$current_state_name, case$states[[2]])
    expect_match(old$notes, "loaded. Next: press 'Run Differential Abundance'", fixed = TRUE)
    expect_identical(old$workflow$tab_status$normalization, "complete")

    # An earlier version exported again over this one: its `.rds` is the newer file and is the one read.
    newer <- omicsSessionLegacyList(case)
    saveRDS(newer, file.path(exported$source_dir, latest))
    stale <- omicsParityLoad(case, list.files(exported$source_dir, full.names = TRUE), file.path(root, "stale"))
    expect_identical(as.character(unlist(stale$workflow$state_manager$getHistory())), case$states[[2]])
    expect_match(stale$notes, "Session of 2026-10-28", fixed = TRUE)
  })
}
