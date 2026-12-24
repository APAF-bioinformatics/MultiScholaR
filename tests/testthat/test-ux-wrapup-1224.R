# UX review wrap-up (audit findings F-1 to F-5, R-1): texts that were false in a named combination. Each test fails on
# 04c504a5f.

test_that("F-1: after a failed RUV request the no-RUV notice says the press is needed, not optional", {
  testthat::local_mocked_bindings(
    omicNormRuvDesignChoice = function(...) list(ruv_design = "none"),
    omicNormRuvInput = function(...) list(),
    omicNormRuvRunTable = function(...) list())
  notice <- function(bus) buildProtNormCompletionNotification(protNormLimpaNoticeMode(list(), bus, list(ruv_mode = "covariates")))
  failed <- notice(list(ruv_run_failed = TRUE))
  expect_false(grepl("optional", failed, fixed = TRUE))
  expect_match(failed, "press \"Compute RUV-III Covariates\" to confirm your choice", fixed = TRUE)
  expect_match(notice(list()), "is optional: it only records this choice", fixed = TRUE)
})

wrapupPlaceholders <- function(result) {
  plotted <- NULL
  data <- list(ruv_optimization_result = result, normalization_complete = TRUE)
  renderProtNormRuvCanonicalCorrelationPlot(data, renderPlotFn = function(expr) eval(substitute(expr), parent.frame()),
    plotNewFn = function() NULL, textFn = function(x, y, labels, ...) plotted <<- labels)
  list(plot = plotted, table = prepareProtNormOptimizationResultsTable(result)$results$Message)
}

test_that("F-2: a held result with no search does not tell the user to run the normalisation", {
  none <- wrapupPlaceholders(list(best_percentage = NA_real_, best_k = 2L, k_sweep = NULL))
  expect_match(none$plot, "No control search ran in this run", fixed = TRUE)
  expect_identical(none$table, "No control search ran in this run, so there is nothing to show here.")
  separation <- wrapupPlaceholders(list(best_percentage = NA_real_, best_k = 2L, k_sweep = list(best_k = 2L)))
  expect_false(grepl("No control search|Run normalization", paste(separation$plot, separation$table)))
  expect_identical(separation$table, paste("The Separation rule's plot for this run is further down on this tab,",
    "while the Separation rule is selected."))
  # without any result the earlier text stands
  expect_identical(wrapupPlaceholders(NULL)$table, "Run normalization to see optimization results")
})

test_that("F-3: the search block's label and the table's help allow for the user's own control list", {
  used <- list(best_percentage = 100, best_k = 2L, best_control_genes_index = c(TRUE, TRUE),
    sweep_diagnostic = list(best_percentage = 50, best_k = 3L), ruv_control_rule = "supplied_list")
  expect_match(buildProtNormRuvOptimizationSummary(used, "covariates", "group"),
    "under the Separation rule without your own control list", fixed = TRUE)
  withr::with_options(list(MultiScholaR.ruv_design_panel = TRUE),
    expect_match(as.character(omicNormRuvSingleResult(identity)),
      "with the Separation rule without your own control list", fixed = TRUE))
})

test_that("F-4, F-5: the limpa summary states a missing share truthfully and says where the Separation rule's plot is", {
  limpa <- list(best_percentage = NA_real_, best_k = 2L, best_control_genes_index = c(TRUE, TRUE, TRUE),
    ruv_applied = TRUE, ruv_k_rule = "sweep_bounded", k_sweep = list(best_k = 2L))
  text <- buildProtNormRuvOptimizationSummary(limpa, "covariates", "group")
  expect_match(text, "Share of proteins used as controls: not recorded", fixed = TRUE)
  expect_match(text, "The Separation rule set k; its plot is further down on this tab while the Separation rule is selected.",
    fixed = TRUE)
  estimated <- utils::modifyList(limpa, list(ruv_k_rule = "num_sv_be", k_sweep = NULL, best_control_genes_index = NULL))
  text <- buildProtNormRuvOptimizationSummary(estimated, "covariates", "group")
  expect_match(text, "Share of proteins used as controls: not applicable", fixed = TRUE)
  expect_false(grepl("Separation rule", text, fixed = TRUE))
})

test_that("R-1: the Undo question mentions a running step only while the tab's step is running", {
  manager <- structure(new.env(), class = c("DIAStateAdapter", "environment"))
  manager$.context <- list(snapshot = list(state_history = list("raw_data_s4", "qvalue_filtered")),
    store = list(execution_owner = NULL))
  asked <- character()
  testthat::local_mocked_bindings(modalDialog = function(title, text, ...) asked <<- c(asked, text),
    showModal = function(ui, ...) invisible(force(ui)), .package = "shiny")
  workflow <- shiny::reactiveValues(state_manager = manager)
  phase <- NULL
  shiny::testServer(function(input, output, session) {
    installWorkflowManagedStep(session, input, workflow, "peptide_qvalue_filter", publication = list(),
      ui = list(label = "q-value filter", notification = "q"), deliver = function(result) NULL)
    installQcUndoGuard(input, "revert_x", workflow, undo = function() NULL)
  }, {
    registered <- session$userData$qc_managed_steps[[session$ns("step")]]
    expect_true(is.function(registered$active))
    session$setInputs(revert_x = 1)
    session$userData$qc_managed_steps[[session$ns("step")]] <- list(active = function() list(phase = "running"))
    session$setInputs(revert_x = 2)
  })
  expect_false(grepl("still running", asked[[1L]], fixed = TRUE))
  expect_match(asked[[2L]], "A step that is still running is stopped.", fixed = TRUE)
})

test_that("W-1: the Separation rule's plot is below the RUV summary, plot and table, in the same RUV QC tab", {
  html <- withr::with_options(list(MultiScholaR.ruv_design_panel = TRUE),
    as.character(htmltools::renderTags(mod_prot_norm_ui("norm"))$html))
  at <- function(id) {
    found <- regexpr(paste0("id=\"norm-", id, "\""), html, fixed = TRUE)[[1L]]
    expect_gt(found, 0L)
    found
  }
  above <- vapply(c("ruv_canonical_correlation_plot", "ruv_optimization_summary", "ruv_optimization_table"), at, integer(1))
  plot <- at("ruv_k_separation_plot")
  expect_lt(max(above), plot)
  # no tab pane starts between them, so they are on one tab
  expect_false(grepl("class=\"tab-pane", substr(html, min(above), plot), fixed = TRUE))
  # the design settings are not where that plot is
  expect_lt(regexpr("id=\"norm-ruv_design\"", html, fixed = TRUE)[[1L]], min(above))
})

test_that("W-2: the Undo question warns for a running step on any tab, named, and not otherwise", {
  manager <- structure(new.env(), class = c("DIAStateAdapter", "environment"))
  owner <- new.env()
  owner$manager <- manager
  owner$job <- NULL
  manager$.context <- list(snapshot = list(state_history = list("raw_data_s4", "qvalue_filtered")),
    store = list(execution_owner = owner))
  workflow <- shiny::reactiveValues(state_manager = manager)
  asked <- character()
  testthat::local_mocked_bindings(modalDialog = function(title, text, ...) asked <<- c(asked, text),
    showModal = function(ui, ...) invisible(force(ui)), .package = "shiny")
  outcome <- "running"
  testthat::local_mocked_bindings(
    workflowSessionApplication = function(...) new.env(),
    usesWorkflowReferenceStates = function(...) TRUE,
    beginWorkflowGUIAction = function(...) list2env(list(id = "gui", closed = FALSE)),
    finishWorkflowGUIAction = function(reservation, ...) { reservation$closed <- TRUE; list() },
    cancelWorkflowAction = function(...) NULL,
    getWorkflowStateReference = function(...) list(entity_id = "head"),
    runWorkflowAction = function(...) "worker-one",
    pollWorkflowAction = function(...) list(status = outcome),
    resumeWorkflowAction = function(...) list(),
    withWorkflowStateScope = function(manager, operation) operation(),
    .package = "MultiScholaR")
  tab <- function(id, label) shiny::moduleServer(id, function(input, output, session) {
    step <- installWorkflowManagedStep(session, input, workflow, "minimum_peptides_per_sample", publication = list(),
      ui = list(label = label, notification = id), deliver = function(result) NULL,
      read_result = function(...) list(resultText = "done"))
    installQcUndoGuard(input, "revert", workflow, undo = function() NULL)
    step
  })
  steps <- list()
  shiny::testServer(function(input, output, session) {
    steps$a <<- tab("a", "protein replicate filter")
    steps$b <<- tab("b", "Q-value filter")
    steps$da <<- tab("da", "DA publication")
    steps$omics <<- tab("o", "proteomics step")
  }, {
    ask <- local({
      n <- 0L
      function() { n <<- n + 1L; session$setInputs(`a-revert` = n); asked[[length(asked)]] }
    })
    run <- function(step) { step$apply(list(), context = list()); session$flushReact() }
    stop_step <- function(step) { step$cancel("test"); session$flushReact() }
    session$flushReact()
    expect_false(grepl("still running", ask(), fixed = TRUE)) # nothing running
    run(steps$a)
    expect_identical(steps$a$active()$phase, "running")
    expect_match(ask(), "A step that is still running is stopped.", fixed = TRUE) # own tab
    expect_false(grepl("another tab", ask(), fixed = TRUE))
    stop_step(steps$a)
    other <- function(name) paste0(" ", name,
      " is still running on another tab; undoing does not stop it, but its result will not be used.")
    for (case in list(list(steps$b, "Q-value filter"), list(steps$da, "The differential analysis"),
        list(steps$omics, "A step"))) {
      run(case[[1L]])
      text <- ask()
      expect_match(text, other(case[[2L]]), fixed = TRUE)
      expect_false(grepl("is stopped", text, fixed = TRUE))
      stop_step(case[[1L]])
    }
    run(steps$b)
    outcome <<- "complete"
    session$elapse(100)
    expect_null(steps$b$active())
    expect_false(grepl("still running", ask(), fixed = TRUE)) # finished step
    # a step of another project (another omic's) is not touched by this undo, so nothing is said about it
    outcome <<- "running"
    other_manager <- structure(new.env(), class = c("DIAStateAdapter", "environment"))
    other_manager$.context <- list(store = list(execution_owner = list2env(list(manager = other_manager, job = NULL))))
    run(steps$b)
    action <- steps$b$active()
    expect_identical(action$owner$manager, manager)
    steps$b$active <- function() utils::modifyList(action, list(owner = list2env(list(manager = other_manager))))
    expect_false(grepl("still running", ask(), fixed = TRUE))
  })
})

test_that("W-2: an undo while a step runs does not stop it, and that step's result is then refused as stale", {
  root <- withr::local_tempdir()
  fixture <- lipidDeclarationsOwner(root)
  owner <- fixture$owner
  owner$saveState("lipid_second", fixture$object, fixture$workflow$config_list, "second")
  store <- owner$.context$store
  controller <- omicsWorkerController(fixture)
  head <- workflowExecutionHead(store)
  token <- list(request_id = "wfx-undo", incarnation = store$identity$incarnation, expected_head = head$entity_id,
    generation = controller$control$generation, controller_id = controller$control$controller_id)
  job <- list(request = list(token = token))
  controller$job <- job
  selectWorkflowStateReference(owner, "lipid_raw_data_s4") # what every tab's undo calls
  undone <- workflowExecutionHead(store)
  expect_false(identical(undone$entity_id, head$entity_id))
  expect_identical(controller$job, job) # the running job is left running
  testthat::local_mocked_bindings(finishWorkflowExecutionJob = function(owner, status, ...) list(status = status),
    .package = "MultiScholaR")
  expect_identical(acceptWorkflowActionResult(controller, list(token = token, result = NULL))$status, "stale")
  expect_identical(workflowExecutionHead(store), undone)
})
