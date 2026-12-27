# UX review round two: G1-07 (a second import asks, then starts again), G1-34 (the shared pages' Undo), G3-01 (step
# marks after an undo), G3-02 (history), G3-19 (step bar on DIA with limpa), G3-20 (an applied step is a notice).

undo1224Status <- function() list(setup_import = "complete", design_matrix = "complete", quality_control = "complete",
    normalization = "complete", differential_expression = "complete", enrichment_analysis = "disabled",
    session_summary = "pending")

test_that("G1-07: after the question, the second import starts from an empty analysis", {
    fixture <- protNormCoreOwner()
    bus <- fixture$workflow
    bus$tab_status <- undo1224Status()
    bus$design_matrix <- data.frame(Run = "a")
    bus$da_analysis_results_list <- list(1)
    expect_true(omicAnalysisExists(bus))
    fixture$manager$.context$kit247_design_compared <- list(design_matrix = bus$design_matrix)
    suppressMessages(restartOmicAnalysis(bus, omicGuiConfig("proteomics")))
    expect_identical(diaStateHistory(fixture$manager), "initial")
    expect_identical(fixture$manager$current_state, "initial")
    expect_null(bus$design_matrix)
    expect_null(bus$da_analysis_results_list)
    expect_null(fixture$manager$.context$kit247_design_compared)
    expect_identical(unname(unlist(bus$tab_status[-1L])), rep("disabled", 6L))
    expect_false(omicAnalysisExists(bus))
})

test_that("G1-07: the guard asks only when there is something to lose; only the confirmed, checked file restarts", {
    fixture <- protNormCoreOwner()
    bus <- fixture$workflow
    bus$tab_status <- undo1224Status()
    handler <- NULL
    shown <- 0L
    guard <- installReimportGuard(list(), list(ns = function(id) id), bus, omicGuiConfig("proteomics"),
        # Evaluated at each press, as an observer is (a promise would run once only).
        observeEventFn = function(event, expr) {
            body <- substitute(expr)
            caller <- parent.frame()
            handler <<- function() eval(body, caller)
        },
        showModal = function(ui) shown <<- shown + 1L, removeModal = function() NULL)
    proceeded <- 0L
    readable <- FALSE
    importFile <- function(restart) {
        proceeded <<- proceeded + 1L
        if (readable) restart()
    }
    guard(importFile)
    expect_identical(c(shown, proceeded), c(1L, 0L)) # asked; nothing runs until it is answered
    expect_identical(bus$tab_status, undo1224Status())
    handler() # "Import and start again" with a file that cannot be read
    expect_identical(proceeded, 1L)
    expect_true(length(diaStateHistory(fixture$manager)) > 1L) # M2: the open analysis stays
    expect_identical(bus$tab_status, undo1224Status())
    readable <- TRUE
    guard(importFile)
    bus$uniprot_dat_cln <- data.frame(x = 1)
    handler()
    expect_identical(diaStateHistory(fixture$manager), "initial")
    expect_null(bus$uniprot_dat_cln) # M1

    empty <- list2env(list(state_manager = NULL, design_matrix = NULL), parent = emptyenv())
    ran <- 0L
    guard <- installReimportGuard(list(), list(ns = identity), empty, omicGuiConfig("proteomics"),
        observeEventFn = function(event, expr) NULL, showModal = function(ui) stop("asked"))
    guard(function(restart) ran <<- ran + 1L)
    expect_identical(ran, 1L)
})

test_that("G1-34: the shared states are named and Undo stops at the saved design", {
    fake <- function(history) list(getHistory = function() as.list(history))
    for (omic in c("lipid", "metab", "trx")) {
        design <- paste0(omic, "_raw_data_s4")
        expect_null(qcUndoPlan(fake(c("initial", design))), info = omic)
        history <- fake(c("initial", design, paste0(omic, "_qc_complete")))
        expect_identical(qcUndoConfirmText(history),
            "Undo Finalize QC? The table goes back to how it was when you saved the design.", info = omic)
    }
})

test_that("G1-34, G3-01: the shared Revert asks first and marks the later steps to do", {
    history <- c("initial", "lipid_raw_data_s4", "lipid_qc_complete", "lipid_log2", "lipid_normalized")
    manager <- list(getHistory = function() as.list(history))
    bus <- list2env(list(state_manager = manager, tab_status = list(setup_import = "complete",
        design_matrix = "complete", quality_control = "complete", normalization = "complete",
        differential_analysis = "complete", session_summary = "pending")), parent = emptyenv())
    said <- character()
    markStepsUndone(bus, history[1:3], notify = function(ui, ...) said <<- c(said, ui))
    expect_identical(unname(unlist(bus$tab_status)),
        c("complete", "complete", "pending", "disabled", "disabled", "disabled"))
    expect_identical(said, "Run Normalisation, Differential abundance again: the earlier results no longer match your table.")
})

test_that("G3-02: every shared state has a plain name in the history", {
    states <- paste0("lipid_", c("itsd_norm", "log2", "normalized", "ruv_corrected", "correlation_filtered"))
    expect_identical(omicQcStepLabel(states), c("Internal standard step done", "Log2 transformation done",
        "Between-sample normalisation done", "RUV step done", "Correlation filter applied"))
})

test_that("G3-19: on DIA with limpa, Normalisation is marked done only by the RUV step", {
    bus <- list2env(list(tab_status = list(normalization = "pending", differential_expression = "pending")),
        parent = emptyenv())
    markProtNormStepDone(bus)
    expect_identical(bus$tab_status$normalization, "complete")
})

test_that("G3-20: an already applied step is a notice, another failure an error", {
    types <- character()
    notify <- function(ui, type, duration) types <<- c(types, type)
    showQcApplyFailure(structure(class = c("prot_qc_step_applied", "error", "condition"),
        list(message = "already done", call = NULL)), "Error: already done", notify)
    showQcApplyFailure(simpleError("x"), "Error: x", notify)
    expect_identical(types, c("warning", "error"))
})
