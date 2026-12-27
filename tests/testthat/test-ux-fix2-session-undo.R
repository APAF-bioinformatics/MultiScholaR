library(testthat)

# A load restores the whole history: after it each Undo step gives exactly the table that state held before the export,
# down to the saved design. Where the session holds no earlier table, Undo offers nothing and changes nothing.

for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-ux-fix2-session-prot.R",
    "test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R", "test-workflow-native-session.R")) {
  for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  }
}

# The table a state holds, as a plain data frame or matrix list; NULL where the state holds none.
.uxu_table <- function(manager, state) {
  value <- withDIAStateScope(manager, function() manager$getState(state))
  if (is.null(value)) return(NULL)
  slot <- intersect(c("protein_quant_table", "peptide_data", "lipid_data", "metabolite_data"), methods::slotNames(value))[[1L]]
  held <- methods::slot(value, slot)
  if (is.data.frame(held)) as.data.frame(held) else lapply(held, as.data.frame)
}

.uxu_history <- function(manager) setdiff(as.character(unlist(manager$getHistory())), "initial")

.uxu_tables <- function(manager) {
  states <- .uxu_history(manager)
  stats::setNames(lapply(states, function(state) .uxu_table(manager, state)), states)
}

# Press Undo until it offers nothing; at every step the table is the one `before` holds for that state.
.uxu_undo_all <- function(manager, before) {
  steps <- 0L
  while (!is.null(plan <- qcUndoPlan(manager))) {
    withDIAStateScope(manager, function() selectWorkflowStateReference(manager, plan$back))
    expect_identical(.uxu_table(manager, plan$back), before[[plan$back]], info = plan$back)
    steps <- steps + 1L
  }
  steps
}

test_that("proteomics: undo after loading the archive gives the tables as they were before the export", {
  uxfShiny()
  fixture <- uxpExported()
  before <- .uxu_tables(fixture$manager)
  expect_gt(length(before), 1L)

  paths <- makeDIANativeGuiPaths(withr::local_tempdir())
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
  session <- new.env(parent = emptyenv())
  session$userData <- new.env(parent = emptyenv())
  session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
  imported <- protNormCoreQuiet(openDIANativeSession(uxpHeld(fixture), paths$source_dir))
  protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, paths$source_dir, paths))
  withr::defer(closeDIAStateAdapter(workflow$state_manager))
  expect_identical(.uxu_history(workflow$state_manager), names(before))
  expect_identical(.uxu_tables(workflow$state_manager), before)
  expect_gt(.uxu_undo_all(workflow$state_manager, before), 0L)
})

# The proteomics `.rds` is the form written before the session archive: the whole history is in the file.
test_that("proteomics: undo after loading an .rds gives the tables the file holds for each state", {
  uxfShiny()
  old <- makeDIANativeSessionFixture(withr::local_tempdir())
  withr::defer(closeDIAStateAdapter(old$manager))
  before <- .uxu_tables(old$manager)
  expect_gt(length(before), 1L)
  value <- c(old$metadata, list(r6_complete_states = old$manager$states, r6_state_history = old$manager$getHistory(),
    r6_current_state_name = old$manager$current_state, current_s4_object = old$final,
    correlation_filtered_s4 = old$final))
  value$export_timestamp <- Sys.time()
  loaded <- uxpIngest(value, makeDIANativeGuiPaths(withr::local_tempdir()))
  expect_identical(loaded$status, "loaded", info = loaded$message)
  manager <- loaded$workflow$state_manager
  expect_identical(.uxu_history(manager), names(before))
  expect_identical(.uxu_tables(manager), before)
  expect_gt(.uxu_undo_all(manager, before), 0L)
})

test_that("lipidomics: undo after loading the archive gives the earlier table; the .rds holds none and Undo offers nothing", {
  skip_if_not(workflowOwnerCapable())
  case <- omicsSessionCase("lipidomics")
  root <- withr::local_tempdir()
  source_dir <- file.path(root, "a", "source")
  dir.create(source_dir, recursive = TRUE)
  workflow <- omicsSessionWorkflow(case, source_dir, omicsOwnerSession(), commit = FALSE)
  # two states with tables that differ
  later <- case$object
  later@lipid_data <- lapply(later@lipid_data, function(assay) {
    numeric <- vapply(assay, is.numeric, logical(1))
    assay[numeric] <- lapply(assay[numeric], function(value) value * 2)
    assay
  })
  workflow$state_manager$saveState(case$states[[1]], case$object, workflow$config_list, "the design's object")
  workflow$state_manager$saveState(case$states[[2]], later, workflow$config_list, "the correlation filter's object")
  omicsSessionExport(case, workflow, source_dir)
  before <- .uxu_tables(workflow$state_manager)
  expect_false(identical(before[[1L]], before[[2L]]))

  loaded <- omicsParityLoad(case, list.files(source_dir, full.names = TRUE), file.path(root, "b"))
  manager <- loaded$workflow$state_manager
  expect_identical(.uxu_tables(manager), before)
  expect_identical(.uxu_undo_all(manager, before), 1L)

  rds <- omicsParityLoad(case, file.path(source_dir, "lipid_filtered_session_data_latest.rds"), file.path(root, "c"))
  manager <- rds$workflow$state_manager
  held <- .uxu_tables(manager)
  expect_identical(held[[case$states[[2]]]], before[[case$states[[2]]]])
  expect_null(qcUndoPlan(manager))
  expect_identical(.uxu_tables(manager), held)
})
