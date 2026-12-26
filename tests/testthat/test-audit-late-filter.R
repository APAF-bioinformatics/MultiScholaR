# Independent audit (throwaway branch): a late Q-value filter that fails, is refused or is cancelled changes nothing.
source_fixture <- function() {
    env <- new.env(parent = asNamespace("MultiScholaR"))
    for (e in parse(testthat::test_path("test-ux-g132b-qvalue-after-later-steps.R")))
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
    env
}
marks <- list(setup_import = "complete", design_matrix = "complete", quality_control = "complete", normalization = "complete",
    differential_expression = "complete", enrichment_analysis = "complete", session_summary = "complete")
analysed <- function(f, env = parent.frame()) {
    workflow <- f$g132bFixture("DIA", env = env)
    f$g132bRollup(workflow)
    suppressMessages(workflow$state_manager$saveState("normalized", workflow$state_manager$getState("raw_data_s4"), list(), "n"))
    list(workflow = workflow, bus = do.call(shiny::reactiveValues, c(as.list(workflow), list(tab_status = marks))))
}
arguments <- function(bus) list(workflow_data = bus, omic_type = "proteomics", experiment_label = "a")

test_that("in process: a filter that fails before its table is saved changes nothing", {
    f <- source_fixture(); w <- analysed(f); before <- f$g132bHistory(w$workflow)
    testthat::local_mocked_bindings(runPeptideQvalueApplyObserver = function(...) list(status = "error"))
    shiny::testServer(mod_prot_qc_peptide_qvalue_server, args = arguments(w$bus), suppressMessages(session$setInputs(apply_qvalue_filter = 1L)))
    expect_identical(f$g132bHistory(w$workflow), before)
    expect_identical(shiny::isolate(w$bus$tab_status), marks)
    expect_null(shiny::isolate(w$bus$analysis_undone))
})
test_that("in process: the real step, its commit failing, changes nothing", {
    f <- source_fixture(); w <- analysed(f); before <- f$g132bHistory(w$workflow); called <- 0L
    testthat::local_mocked_bindings(commitWorkflowReferenceState = function(...) { called <<- called + 1L; stop("audit: disk full") })
    shiny::testServer(mod_prot_qc_peptide_qvalue_server, args = arguments(w$bus), suppressMessages(session$setInputs(apply_qvalue_filter = 1L)))
    expect_gt(called, 0L)
    expect_identical(f$g132bHistory(w$workflow), before)
    expect_identical(shiny::isolate(w$bus$tab_status), marks)
    expect_null(shiny::isolate(w$bus$analysis_undone))
})
test_that("in process: a filter saved whose figure fails still sets the later results aside", {
    f <- source_fixture(); w <- analysed(f)
    testthat::local_mocked_bindings(updatePeptideQvalueOutputs = function(...) stop("audit: no figure"))
    shiny::testServer(mod_prot_qc_peptide_qvalue_server, args = arguments(w$bus), suppressMessages(session$setInputs(apply_qvalue_filter = 1L)))
    expect_identical(f$g132bHistory(w$workflow), c("raw_data_s4", "qvalue_filtered"))
    expect_identical(shiny::isolate(w$bus$tab_status)$normalization, "disabled")
})
managed_case <- function(f, w, act) {
    hooks <- NULL
    testthat::local_mocked_bindings(workflowSessionApplication = function(...) list(audit = TRUE),
        updatePeptideQvalueOutputs = function(...) invisible(NULL),
        installWorkflowManagedStep = function(session, input, workflow_data, operation, publication, ui, deliver, ...) {
            hooks <<- list(failed = ui$failed, deliver = deliver)
            list(apply = function(...) act(hooks, w), pending = function() NULL, cancel = function(...) NULL, active = function() NULL)
        })
    shiny::testServer(mod_prot_qc_peptide_qvalue_server, args = arguments(w$bus), suppressMessages(session$setInputs(apply_qvalue_filter = 1L)))
}
test_that("worker: refused, failed or cancelled changes nothing; saved then failed sets aside", {
    f <- source_fixture()
    for (kind in c("failed", "cancelled")) {
        w <- analysed(f); before <- f$g132bHistory(w$workflow); ran <- FALSE
        managed_case(f, w, function(hooks, w) { ran <<- TRUE; if (kind == "failed") hooks$failed(simpleError("worker stopped")) })
        expect_true(ran); expect_identical(f$g132bHistory(w$workflow), before)
        expect_identical(shiny::isolate(w$bus$tab_status), marks, info = kind); expect_null(shiny::isolate(w$bus$analysis_undone))
    }
    w <- analysed(f)
    managed_case(f, w, function(hooks, w) { f$g132bQvalue(w$workflow); hooks$failed(simpleError("figure")) })
    expect_identical(shiny::isolate(w$bus$tab_status)$normalization, "disabled")
    w <- analysed(f)
    managed_case(f, w, function(hooks, w) { f$g132bQvalue(w$workflow); hooks$deliver(list()); hooks$failed(simpleError("late")) })
    expect_identical(shiny::isolate(w$bus$analysis_undone)$count, 1L)
})
test_that("worker: a project replaced while the filter runs keeps the new project's own marks", {
    f <- source_fixture(); w <- analysed(f); other <- f$g132bFixture("DIA")
    fresh <- list(setup_import = "complete", design_matrix = "pending", quality_control = "disabled", normalization = "disabled")
    managed_case(f, w, function(hooks, w) {
        shiny::isolate({ w$bus$state_manager <- other$state_manager; w$bus$tab_status <- fresh })
        hooks$failed(simpleError("project was replaced"))
    })
    expect_identical(shiny::isolate(w$bus$tab_status), fresh)
})
