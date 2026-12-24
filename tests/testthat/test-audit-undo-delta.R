# Audit probe (throwaway branch, not for merge): an Undo while a real worker runs a step of another tab.

audit_import <- function(file, pattern, env = parent.frame()) {
  for (e in parse(testthat::test_path(file), keep.source = FALSE))
    if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]]) && grepl(pattern, as.character(e[[2L]])))
      eval(e, env)
}
audit_import("test-workflow-execution-process.R", "^processTest")
audit_import("test-kit249-prot-da-qvalue-fallback.R", "^kit249")

audit_say <- function(...) cat("AUDIT", ..., "\n")

audit_ui <- function(env = parent.frame()) {
  seen <- new.env()
  seen$asked <- character(); seen$notes <- character()
  testthat::local_mocked_bindings(modalDialog = function(title, text, ...) seen$asked <- c(seen$asked, text),
    showModal = function(ui, ...) invisible(force(ui)), removeModal = function(...) invisible(NULL),
    showNotification = function(ui, ...) { seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " ")); invisible("n") },
    removeNotification = function(...) invisible(NULL), .package = "shiny", .env = env)
  seen
}

audit_wait <- function(session, done, seconds = 240) {
  end <- proc.time()[["elapsed"]] + seconds
  while (!isTRUE(done()) && proc.time()[["elapsed"]] < end) { Sys.sleep(0.1); session$elapse(60) }
  isTRUE(done())
}

test_that("audit T1: Undo on the rollup tab while a real worker runs another tab's step; then own tab, finished, failed", {
  root <- withr::local_tempdir()
  processTestRuntime(root)
  application <- processTestManagedApplication(root)
  manager <- processTestProject(root, "undo")
  withr::defer(try(closeDIAStateAdapter(manager)))
  object <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small", testthat::test_path("..", "..")))
  store <- manager$.context$store
  head_id <- function() workflowExecutionHead(store)$entity_id
  previous <- function() { h <- diaStateHistory(manager); h[[length(h) - 1L]] }
  seen <- audit_ui()
  workflow <- shiny::reactiveValues(state_manager = manager, qc_params = list(protein_qc = list(), peptide_qc = list()))
  step <- NULL
  shiny::testServer(function(input, output, session) {
    session$userData$workflow_execution <- application
    mod_prot_qc_peptide_rollup_server("rollup", workflow, "proteomics", "test", list(source_dir = root))
    step <<- shiny::moduleServer("other", function(input, output, session) {
      s <- installWorkflowManagedStep(session, input, workflow, "wfx_fixture",
        publication = list(experiment_label = "test", experiment_paths = list(source_dir = root), omic_type = "proteomics"),
        ui = list(label = "sample filter", notification = "sample"), deliver = function(result) { seen$delivered <- TRUE; NULL },
        read_result = function(...) list(resultText = "done"))
      installQcUndoGuard(input, "revert", workflow, undo = function() {
        s$cancel("reverted"); selectDIAStateReference(workflow$state_manager, previous())
      })
      s
    })
  }, {
    n <- 0L
    press <- function(id) { n <<- n + 1L; do.call(session$setInputs, stats::setNames(list(n), id)); tail(seen$asked, 1L) }
    confirm <- function(id) press(paste0(id, "_confirm"))
    begin <- function(...) { seen$delivered <- FALSE; step$apply(list(...), context = NULL); session$flushReact() }
    started <- function() {
      job <- step$active()$owner$job
      file <- file.path(job$paths$request_dir, "worker-started.rds")
      expect_true(audit_wait(session, function() file.exists(file)))
      list(pid = readRDS(file)$pid, paths = job$paths, owner = step$active()$owner)
    }
    session$flushReact()
    manager$saveState("audit_second", object, list(), "second")

    # failed step
    before <- head_id()
    begin(mode = "fail")
    expect_true(audit_wait(session, function() is.null(step$active())))
    text <- press("rollup-revert_rollup")
    audit_say("failed step, question:", text); audit_say("notes:", tail(seen$notes, 2L))
    expect_false(grepl("still running", text)); expect_identical(head_id(), before)

    # finished step
    begin(mode = "identity")
    expect_true(audit_wait(session, function() is.null(step$active())))
    text <- press("rollup-revert_rollup")
    audit_say("finished step, question:", text, "| delivered:", seen$delivered)
    expect_true(seen$delivered); expect_false(grepl("still running", text)); expect_false(identical(head_id(), before))

    # another tab's step running, the real rollup tab's Undo confirmed
    begin(mode = "sleep", seconds = 20)
    worker <- started()
    text <- press("rollup-revert_rollup")
    audit_say("other tab running, question:", text)
    expect_match(text, "Sample filter is still running on another tab; undoing does not stop it, but its result will not be used.",
      fixed = TRUE)
    before <- head_id()
    confirm("rollup-revert_rollup")
    undone <- head_id()
    history <- diaStateHistory(manager)
    audit_say("undo note:", tail(seen$notes, 1L), "| history:", history)
    expect_false(identical(undone, before))
    Sys.sleep(3); session$elapse(60)
    expect_true(processTestAlive(worker$pid)); expect_identical(step$active()$phase, "running")
    audit_say("3 s after the undo, worker alive:", processTestAlive(worker$pid), "| phase:", step$active()$phase)
    expect_true(audit_wait(session, function() is.null(step$active())))
    result <- readRDS(file.path(worker$paths$request_dir, "worker-result.rds"))
    audit_say("worker ended by itself:", result$status, "| journal:", readWorkflowExecutionJournal(worker$paths)$status,
      "| delivered:", seen$delivered, "| note:", tail(seen$notes, 1L))
    expect_identical(result$status, "complete"); expect_false(seen$delivered)
    expect_match(tail(seen$notes, 1L), "so its result was not used", fixed = TRUE)
    expect_identical(head_id(), undone); expect_identical(diaStateHistory(manager), history)
    manager$saveState("audit_third", object, list(), "third")
    text <- press("rollup-revert_rollup")
    audit_say("after the refused step, question:", text)
    expect_false(grepl("still running", text))

    # the own tab's step running
    begin(mode = "sleep", seconds = 50)
    worker <- started()
    text <- press("other-revert")
    audit_say("own tab running, question:", text)
    expect_match(text, " A step that is still running is stopped.", fixed = TRUE)
    before <- head_id()
    confirm("other-revert")
    gone <- processTestGone(worker$pid, 10)
    audit_say("own tab's worker stopped:", gone, "| active:", is.null(step$active()), "| head moved:", !identical(head_id(), before))
    expect_true(gone); expect_null(step$active()); expect_false(identical(head_id(), before))
  })
})

for (late in c(TRUE, FALSE)) test_that(paste("audit T2: Undo on another tab while a real worker runs the DA publication,",
  if (late) "after it has read its input" else "before it has read its input"), {
  skip_if_not_installed("Glimma")
  root <- normalizePath(withr::local_tempdir())
  processTestRuntime(root)
  application <- processTestManagedApplication(root)
  paths <- list(source_dir = file.path(root, "source"), protein_qc_dir = file.path(root, "protein_qc"),
    time_dir = file.path(root, "time"), da_output_dir = file.path(root, "da"), publication_graphs_dir = file.path(root, "graphs"))
  for (path in paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "auditda", "DIA"), WorkflowState$new(audit_enabled = FALSE))
  withr::defer(try(closeDIAStateAdapter(manager)))
  manager$.context$reference_states <- TRUE
  manager$setWorkflowType("DIA")
  manager$.context$experiment_paths <- paths
  setDIAStepProvenance(manager, "design_builder")
  manager$saveState("normalized", kit249Object(list()), list(), "earlier")
  manager$saveState("correlation_filtered", kit249Object(list()), list(), "fixture")
  contrasts <- kit249Contrasts()
  plain <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list(), tab_status = list(),
    contrasts_tbl = contrasts))
  da <- new.env(parent = emptyenv())
  da$contrasts_available <- contrasts$contrasts
  da$current_s4_object <- getDIAStateReference(manager)
  settings <- list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, da_significance_method = "storey")
  kit249Quiet(runDIAReferenceDaAnalysis(settings, da, plain, paths, contrasts, NULL, publish = FALSE))
  audit_say("DA history:", diaStateHistory(manager))
  files <- function() list.files(c(paths$da_output_dir, paths$publication_graphs_dir), recursive = TRUE)
  store <- manager$.context$store
  seen <- audit_ui()
  workflow <- shiny::reactiveValues(state_manager = manager)
  step <- NULL
  shiny::testServer(function(input, output, session) {
    session$userData$workflow_execution <- application
    step <<- shiny::moduleServer("da", function(input, output, session)
      installWorkflowManagedStep(session, input, workflow, "da_publication",
        publication = list(experiment_label = "core", experiment_paths = paths, omic_type = "proteomics"),
        ui = list(label = "DA publication", notification = "da_publication"),
        deliver = function(result) { seen$delivered <- TRUE; NULL }, read_result = readManagedDaResult))
    shiny::moduleServer("qc", function(input, output, session)
      installQcUndoGuard(input, "revert", workflow, undo = function() {
        h <- diaStateHistory(manager); selectDIAStateReference(manager, h[[length(h) - 1L]])
      }))
  }, {
    session$flushReact()
    ask <- local({ n <- 0L; function(id) { n <<- n + 1L; do.call(session$setInputs, stats::setNames(list(n), id)); tail(seen$asked, 1L) } })
    seen$delivered <- FALSE
    step$apply(list(annotations = NULL)); session$flushReact()
    job <- step$active()$owner$job
    expect_false(is.null(job))
    expect_true(audit_wait(session, function() identical(step$active()$owner$job$stage, "running")))
    # late: the worker has computed everything and written its result, and the application has not read it yet
    # (no `session$elapse` while waiting, so the 50 ms poll does not run)
    written <- file.path(job$paths$request_dir, "worker-result.rds")
    if (late) expect_true(processTestFile(written, 300))
    audit_say(if (late) "LATE" else "EARLY", "stage:", step$active()$owner$job$stage, "| result written:", file.exists(written))
    text <- ask("qc-revert")
    audit_say("DA running, question:", text)
    expect_match(text, "The differential analysis is still running on another tab; undoing does not stop it, but its result will not be used.",
      fixed = TRUE)
    # the undo is confirmed while the worker runs; the DA goes on and is refused
    ask("qc-revert_confirm")
    head <- workflowExecutionHead(store)$entity_id
    audit_say("after the undo, history:", diaStateHistory(manager), "| phase:", step$active()$phase)
    expect_identical(step$active()$phase, "running")
    expect_true(audit_wait(session, function() is.null(step$active()), 400))
    result <- readRDS(file.path(job$paths$request_dir, "worker-result.rds"))
    audit_say("DA worker:", result$status, result$error, "| journal:", readWorkflowExecutionJournal(job$paths)$status, "| delivered:",
      seen$delivered, "| files in the project:", length(files()), "| note:", tail(seen$notes, 1L))
    expect_false(seen$delivered); expect_identical(files(), character())
    if (late) expect_match(tail(seen$notes, 1L), "so its result was not used", fixed = TRUE)
    expect_identical(workflowExecutionHead(store)$entity_id, head)
  })
})

test_that("audit T3 (control): the same DA publication without an undo is accepted", {
  skip_if_not_installed("Glimma")
  root <- normalizePath(withr::local_tempdir())
  processTestRuntime(root)
  application <- processTestManagedApplication(root)
  fixture <- kit249Owner("DIA")
  manager <- fixture$workflow$state_manager
  contrasts <- kit249Contrasts()
  fixture$workflow$contrasts_tbl <- contrasts
  fixture$da$contrasts_available <- contrasts$contrasts
  fixture$da$current_s4_object <- getDIAStateReference(manager)
  settings <- list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, da_significance_method = "storey")
  kit249Quiet(runDIAReferenceDaAnalysis(settings, fixture$da, fixture$workflow, fixture$paths, contrasts, NULL, publish = FALSE))
  owner <- newWorkflowExecutionController(manager, application)
  withr::defer(try(closeWorkflowExecutionController(owner)))
  reservation <- beginWorkflowGUIAction(application, manager, "da_publication", list(experiment_label = "core",
    experiment_paths = fixture$paths, omic_type = "proteomics"))
  runWorkflowAction("da_publication", list(state = getDIAStateReference(manager)), list(annotations = NULL), owner, reservation = reservation)
  done <- processTestAction(owner, seconds = 400)
  audit_say("DA control:", done$status, "| files in the project:",
    length(list.files(c(fixture$paths$da_output_dir, fixture$paths$publication_graphs_dir), recursive = TRUE)))
  expect_identical(done$status, "complete")
})
