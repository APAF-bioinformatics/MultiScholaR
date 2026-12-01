# KIT-290 (DIAG-KIT-286 side finding): a managed worker whose step result is above the 8 MiB handoff bound leaves a small
# failed handoff that carries the reason, and the notice says so in plain words (DRAFT for the owner's wording pass,
# VAL-41, row QC-8; docs/qa/workflow-execution/kit/kit-290/wording.md). Written before the fix: on the tests-only commit
# no handoff is written for an over-size result, so T1 (T1a to T1c) and the over-size part of nothing else fail by value;
# T2, T3 and T4 pass on both commits. The worker runs in this process through `workflowWorkerMain` with only the compute
# entry mocked (the writer is the real one, so a rewording of the bound's text fails T1); the controller leg is the
# poll of test-prot-norm-core.R's A111-03 harness (one copy), for the systemd-shaped and the plain launcher.

kit290Bound <- "bounded immutable metadata"

kit290Text <- paste("the step finished, but its result is larger than the 8 MiB that one step can hand back to the",
    "application, so it was not saved. Running it again on the same data gives the same result, so pressing the button",
    "again will not help.")

#' TRUE for one string that holds the bound's technical text (a NULL gives FALSE, so a missing reason fails by value).
kit290Has <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && grepl(kit290Bound, x, fixed = TRUE)

kit290Stopped <- paste("the step's process stopped before it finished (for example, the computer ran out of memory or the",
    "process was closed). Its result was not saved. Press the button again; if it stops again, the application's log",
    "has the details.")

#' Run one frozen request through `workflowWorkerMain` in this process. `compute` stands in for the omics compute entry;
#' `writer` (when given) replaces the namespace's writer. Returns the request's directory, whether the compute was
#' entered, and the outcome of the worker (a `try-error` or NULL).
kit290Worker <- function(compute, writer = NULL, env = parent.frame()) {
    directory <- withr::local_tempdir(.local_envir = env)
    token <- list(request_id = "wfx-kit290")
    entered <- new.env(parent = emptyenv())
    entered$flag <- FALSE
    testthat::local_mocked_bindings(
        workflowExecutionBuildIdentity = function() strrep("f", 64),
        workflowActionSpec = function(operation) list(compute = "omics"),
        computeWorkflowOmicsAction = function(request) {
            entered$flag <- TRUE
            compute()
        },
        .package = "MultiScholaR", .env = env)
    request <- list(schema = 1L, build = workflowExecutionBuildIdentity(), operation = "kit290_operation",
        token = token, directory = directory)
    path <- file.path(directory, "request.rds")
    writeWorkflowExecutionMessage(path, request)
    if (!is.null(writer)) testthat::local_mocked_bindings(writeWorkflowExecutionMessage = writer,
        .package = "MultiScholaR", .env = env)
    outcome <- withr::with_envvar(c(MULTISCHOLAR_WORKFLOW_WORKER = "1"), {
        role <- Sys.getenv("MULTISCHOLAR_WORKFLOW_WORKER")
        suppressWarnings(suppressMessages(utils::capture.output(
            ended <- try(workflowWorkerMain(c(path, digest::digest(file = path, algo = "sha256"))), silent = TRUE))))
        list(role = role, outcome = ended)
    })
    list(directory = directory, entered = entered$flag, role = outcome$role, outcome = outcome$outcome, token = token)
}

#' The poll of the A111-03 harness (test-prot-norm-core.R) on a request directory, systemd-shaped or plain; the receipt's
#' `status` and `error`.
kit290Poll <- function(directory, launcher = c("systemd", "process")) {
    launcher <- match.arg(launcher)
    config <- list(root = directory, policy = list(monitor_interval = 0.01))
    if (identical(launcher, "process")) config$launcher <- "process"
    owner <- new.env()
    owner$job <- list2env(list(stage = "running", monitor_borrowed = FALSE, monitor_unit = "monitor",
        worker_unit = "worker", paths = list(request_dir = directory), error = NULL))
    owner$application <- list(config = config)
    owner$manager <- list(.context = list(store = NULL))
    testthat::local_mocked_bindings(
        workflowExecutionStoreValid = function(store) TRUE,
        workflowServiceProperties = function(unit) if (identical(unit, "monitor")) list(available = TRUE,
            SubState = "running") else list(available = TRUE, SubState = "failed", Result = "exit-code"),
        workflowProcessState = function(unit) list(available = TRUE, SubState = "failed", Result = "exit-code"),
        finishWorkflowExecutionJob = function(owner, status) list(status = status, error = owner$job$error),
        .package = "MultiScholaR")
    pollWorkflowAction(owner)
}

#' The over-size plant: a numeric vector of 1.2 million values (9.6 MB; `object.size` counts every element of a numeric
#' vector). The worker is run with it, and the three preconditions of T1 are asserted: the compute was entered, the whole
#' handoff is above the bound, the worker role was set.
kit290OverSize <- function(env = parent.frame()) {
    value <- numeric(1200000L)
    ran <- kit290Worker(function() value, env = env)
    handoff <- list(schema = 1L, status = "complete", token = ran$token, result = value)
    expect_true(ran$entered, info = "precondition: the mocked compute was entered")
    expect_gt(as.numeric(utils::object.size(handoff)), 8388608)
    expect_identical(ran$role, "1")
    ran
}

test_that("KIT-290 T1a: a result above the 8 MiB bound leaves a failed handoff with the reason, and the worker still ends in error", {
    ran <- kit290OverSize()
    path <- file.path(ran$directory, "worker-result.rds")
    expect_true(file.exists(path))
    reason <- workflowWorkerFailureReason(path)
    expect_true(kit290Has(reason))
    expect_s3_class(ran$outcome, "try-error")
    expect_true(grepl(kit290Bound, as.character(ran$outcome), fixed = TRUE))
})

test_that("KIT-290 T1b: through the poll (systemd-shaped) the receipt keeps the technical text and the notice is the plain draft", {
    ran <- kit290OverSize()
    receipt <- kit290Poll(ran$directory, "systemd")
    expect_identical(receipt$status, "worker_failed")
    expect_true(kit290Has(receipt$error))
    expect_identical(workflowManagedFailureText(receipt, 30), kit290Text)
    expect_false(grepl("Press the button again", workflowManagedFailureText(receipt, 30), fixed = TRUE))
})

test_that("KIT-290 T1c: through the poll (plain launcher) the receipt keeps the technical text and the notice is the plain draft", {
    ran <- kit290OverSize()
    receipt <- kit290Poll(ran$directory, "process")
    expect_identical(receipt$status, "worker_failed")
    expect_true(kit290Has(receipt$error))
    expect_identical(workflowManagedFailureText(receipt, 30), kit290Text)
    expect_false(grepl("Press the button again", workflowManagedFailureText(receipt, 30), fixed = TRUE))
})

test_that("KIT-290 T2: a result just under the bound is written complete and read back", {
    value <- numeric(1000000L)
    ran <- kit290Worker(function() value)
    handoff <- list(schema = 1L, status = "complete", token = ran$token, result = value)
    expect_true(ran$entered)
    expect_lte(as.numeric(utils::object.size(handoff)), 8388608)
    path <- file.path(ran$directory, "worker-result.rds")
    expect_true(file.exists(path))
    expect_lte(file.size(path), 8388608)
    expect_null(ran$outcome)
    written <- readRDS(path)
    expect_identical(written$status, "complete")
    expect_identical(written$result, value)
    expect_null(workflowWorkerFailureReason(path))
})

test_that("KIT-290 T3: a compute error still leaves the failed handoff with its own text", {
    ran <- kit290Worker(function() stop("kit290 compute failed", call. = FALSE))
    path <- file.path(ran$directory, "worker-result.rds")
    expect_true(ran$entered)
    expect_true(file.exists(path))
    expect_identical(workflowWorkerFailureReason(path), "kit290 compute failed")
    expect_s3_class(ran$outcome, "try-error")
    expect_match(as.character(ran$outcome), "kit290 compute failed", fixed = TRUE)
})

test_that("KIT-290 T4 (A5): another error of the write is not caught: no handoff, no reason, the generic notice", {
    real <- get("writeWorkflowExecutionMessage", envir = asNamespace("MultiScholaR"), inherits = FALSE)
    writer <- function(path, value) {
        if (identical(basename(path), "worker-result.rds")) stop("kit290 mocked write failure", call. = FALSE)
        real(path, value)
    }
    ran <- kit290Worker(function() list(small = 1), writer = writer)
    path <- file.path(ran$directory, "worker-result.rds")
    expect_true(ran$entered)
    expect_s3_class(ran$outcome, "try-error")
    expect_match(as.character(ran$outcome), "kit290 mocked write failure", fixed = TRUE)
    expect_false(file.exists(path))
    for (launcher in c("systemd", "process")) {
        receipt <- kit290Poll(ran$directory, launcher)
        expect_identical(receipt, list(status = "worker_failed", error = NULL), info = launcher)
        expect_identical(workflowManagedFailureText(receipt, 30), kit290Stopped, info = launcher)
    }
})
