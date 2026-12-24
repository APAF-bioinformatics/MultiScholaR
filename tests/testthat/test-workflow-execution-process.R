# KIT-131: the managed worker without systemd (the plain `processx` launcher), forced here by its configuration
# (`launcher = "process"`) and by the option `multischolar.workflow_launcher`. Layer 1 drives the process side of the
# unit functions with trivial R scripts and needs no project. Layer 2 drives the real protocol with the diagnostic
# fixture through a plain application whose controller is this process.
#
# A worker is `Rscript` loading the package. Against the installed package the launcher's own command line runs. From
# source (`load_all`) no installed build exists for a child to load, so `processTestRuntime()` replaces the entry
# expression of each child with a script that loads this source tree and then calls the same entry point, and fixes
# the build identity, as the other source tests do; the command line the launcher built is asserted before it is
# replaced. Each test starts at most one worker at a time.

processTestRscript <- function() {
    file.path(R.home("bin"), if (identical(.Platform$OS.type, "windows")) "Rscript.exe" else "Rscript")
}

processTestLibraries <- function() c(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))

#' The source tree when the package is loaded from source, `"-"` when it is installed (an empty argument does not
#' survive every command line).
processTestSourceRoot <- function() {
    if (nzchar(system.file("R", "MultiScholaR.rdb", package = "MultiScholaR"))) return("-")
    normalizePath(testthat::test_path("..", ".."), winslash = "/")
}

processTestUnit <- function(label) paste0("multischolarwfxtest", Sys.getpid(), "-", label, ".service")

#' Start one unit running an R script, stopped and forgotten when the calling test ends.
processTestStart <- function(root, label, lines, arguments = character(), deadline = 60L, env = parent.frame(),
    cap = NULL) {
    script <- file.path(root, paste0(label, ".R"))
    writeLines(lines, script)
    unit <- processTestUnit(label)
    withr::defer({
        workflowProcessStop(unit)
        workflowProcessForget(unit)
    }, envir = env)
    start <- function(...) workflowProcessStart(unit, processTestRscript(), c("--vanilla", script, arguments),
        processTestLibraries(), root, file.path(root, paste0(label, ".log")), deadline, ...)
    # A start without a cap is the call every test made before KIT-431.
    if (is.null(cap)) start() else start(cap)
    unit
}

processTestAwait <- function(config, unit, seconds = 60) {
    deadline <- proc.time()[["elapsed"]] + seconds
    repeat {
        state <- workflowUnitState(config, unit)
        if (!isTRUE(state$available) || !state$SubState %in% c("running", "start")) return(state)
        if (proc.time()[["elapsed"]] > deadline) stop("bounded unit wait exceeded")
        Sys.sleep(0.05)
    }
}

processTestFile <- function(path, seconds = 180) {
    deadline <- proc.time()[["elapsed"]] + seconds
    while (!file.exists(path) && proc.time()[["elapsed"]] < deadline) Sys.sleep(0.05)
    file.exists(path)
}

processTestAlive <- function(pid) {
    tryCatch({
        handle <- ps::ps_handle(as.integer(pid))
        ps::ps_is_running(handle) && !identical(ps::ps_status(handle), "zombie")
    }, error = function(error) FALSE)
}

processTestGone <- function(pids, seconds = 5) {
    deadline <- proc.time()[["elapsed"]] + seconds
    repeat {
        alive <- vapply(pids, processTestAlive, logical(1))
        if (!any(alive) || proc.time()[["elapsed"]] > deadline) return(!any(alive))
        Sys.sleep(0.05)
    }
}

processTestApplication <- function(root) {
    application <- WorkflowExecutionApplication$new()
    application$config <- list(launcher = "process", root = root, mode = "gui",
        library = dirname(system.file(package = "MultiScholaR")))
    application$pid <- Sys.getpid()
    application
}

# --- Layer 1: the process side of the unit functions ---

test_that("L1.1 a plain unit reports its exit status, and a command that cannot start is refused", {
    root <- withr::local_tempdir()
    config <- processTestApplication(root)$config
    succeeded <- processTestStart(root, "succeeds", "quit(status = 0L)")
    running <- workflowUnitState(config, succeeded)
    expect_true(running$available)
    state <- processTestAwait(config, succeeded)
    expect_identical(state$SubState, "exited")
    expect_identical(state$Result, "success")
    expect_identical(state$MainPID, running$MainPID)
    # The handle keeps the status until the unit is forgotten: a second read gives the same answer.
    expect_identical(workflowUnitState(config, succeeded)$Result, "success")
    failed <- processTestStart(root, "fails", "stop('intentional unit failure')")
    state <- processTestAwait(config, failed)
    expect_identical(state$SubState, "failed")
    expect_identical(state$Result, "exit-code")
    missing <- processTestUnit("missing")
    expect_error(workflowProcessStart(missing, file.path(root, "no-such-command"), character(), character(), root,
        file.path(root, "missing.log"), 60L), class = "workflow_execution_unsupported")
    expect_false(workflowUnitState(config, missing)$available)
    # One name is one unit.
    expect_error(workflowProcessStart(succeeded, processTestRscript(), c("--vanilla", "-e", "1"), character(), root,
        file.path(root, "again.log"), 60L), class = "workflow_execution_invalid")
})

test_that("L1.2 stopping a unit ends everything it started, and the unit is then empty", {
    root <- withr::local_tempdir()
    application <- processTestApplication(root)
    record <- file.path(root, "pids.rds")
    unit <- processTestStart(root, "tree", c(
        "record <- commandArgs(TRUE)[[1L]]",
        "rscript <- file.path(R.home('bin'), if (identical(.Platform$OS.type, 'windows')) 'Rscript.exe' else 'Rscript')",
        # The grandchild leaves the unit's process group (processx starts it in its own session).
        "child <- processx::process$new(rscript, c('--vanilla', '-e', 'Sys.sleep(120)'), cleanup = FALSE)",
        "saveRDS(list(unit = Sys.getpid(), child = child$get_pid()), paste0(record, '.tmp'))",
        "file.rename(paste0(record, '.tmp'), record)",
        "Sys.sleep(120)"), arguments = record)
    expect_true(processTestFile(record))
    pids <- readRDS(record)
    launched <- workflowUnitState(application$config, unit)$MainPID
    expect_true(processTestAlive(pids$unit) && processTestAlive(pids$child))
    expect_false(workflowServiceEmpty(application, unit))
    # Whether the R session is the launched process or its child is the platform's business (on windows-latest with
    # R 4.6.1, run 1, it was the launched `Rscript.exe` itself): the stop below must end both either way.
    started <- proc.time()[["elapsed"]]
    workflowUnitStop(application$config, unit)
    expect_lt(proc.time()[["elapsed"]] - started, 3)
    expect_true(processTestGone(c(pids$unit, pids$child, launched)))
    expect_true(workflowServiceEmpty(application, unit))
    state <- workflowUnitState(application$config, unit)
    expect_identical(state$SubState, "failed")
    expect_false(identical(state$Result, "success"))
    expect_silent(workflowUnitStop(application$config, unit))
})

test_that("L1.3 a unit that outlives its deadline is stopped by the state read and reported as a timeout", {
    root <- withr::local_tempdir()
    application <- processTestApplication(root)
    record <- file.path(root, "pid.rds")
    started <- proc.time()[["elapsed"]]
    unit <- processTestStart(root, "deadline", c("saveRDS(Sys.getpid(), commandArgs(TRUE)[[1L]])", "Sys.sleep(30)"),
        arguments = record, deadline = 2L)
    expect_identical(workflowUnitState(application$config, unit)$SubState, "running")
    state <- processTestAwait(application$config, unit)
    elapsed <- proc.time()[["elapsed"]] - started
    expect_identical(state$Result, "timeout")
    expect_identical(state$SubState, "failed")
    expect_gte(elapsed, 2)
    expect_lt(elapsed, 6)
    expect_true(processTestGone(c(readRDS(record), state$MainPID)))
    expect_true(workflowServiceEmpty(application, unit))
    expect_identical(workflowUnitState(application$config, unit)$Result, "timeout")
})

test_that("L1.4 a unit does not outlive a controller that is killed", {
    root <- withr::local_tempdir()
    sleeper <- file.path(root, "sleeper.R")
    writeLines("Sys.sleep(120)", sleeper)
    record <- file.path(root, "started.rds")
    script <- file.path(root, "controller.R")
    writeLines(c(
        "arguments <- commandArgs(TRUE)",
        "if (!identical(arguments[[1L]], '-')) suppressMessages(pkgload::load_all(arguments[[1L]], quiet = TRUE, helpers = FALSE, attach_testthat = FALSE))",
        "ns <- asNamespace('MultiScholaR')",
        "rscript <- file.path(R.home('bin'), if (identical(.Platform$OS.type, 'windows')) 'Rscript.exe' else 'Rscript')",
        "ns$workflowProcessStart('lifetime.service', rscript, c('--vanilla', arguments[[3L]]), character(), arguments[[2L]],",
        "    file.path(arguments[[2L]], 'unit.log'), 120L)",
        "saveRDS(list(controller = Sys.getpid(), unit = ns$workflowProcessState('lifetime.service')$MainPID), paste0(arguments[[4L]], '.tmp'))",
        "file.rename(paste0(arguments[[4L]], '.tmp'), arguments[[4L]])",
        "Sys.sleep(120)"), script)
    controller <- processx::process$new(processTestRscript(), c("--vanilla", script, processTestSourceRoot(), root, sleeper, record),
        env = c("current", processTestLibraries()), stdout = file.path(root, "controller.log"), stderr = "2>&1", cleanup = TRUE)
    withr::defer(controller$kill())
    expect_true(processTestFile(record))
    pids <- readRDS(record)
    withr::defer(if (processTestAlive(pids$unit)) ps::ps_kill(ps::ps_handle(as.integer(pids$unit))))
    expect_true(processTestAlive(pids$unit))
    # A hard kill of the controller alone: no exit handler runs, and the unit is in its own process group.
    ps::ps_kill(ps::ps_handle(as.integer(pids$controller)))
    expect_true(processTestGone(pids$controller))
    expect_true(processTestGone(pids$unit))
})

test_that("L1.5 a worker unit gets the contract's environment, its scratch directory as working directory, and its own log", {
    root <- withr::local_tempdir()
    application <- processTestApplication(root)
    request_dir <- file.path(root, "request")
    dir.create(request_dir)
    path <- file.path(request_dir, "request.rds")
    saveRDS(list(schema = 1L), path)
    hash <- digest::digest(file = path, algo = "sha256")
    record <- file.path(root, "seen.rds")
    script <- file.path(root, "report.R")
    writeLines(c(
        "message('unit standard error line')",
        "names <- c('MULTISCHOLAR_WORKFLOW_WORKER', 'TMPDIR', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',",
        "    'DUCKPLYR_FALLBACK_AUTOUPLOAD', 'DUCKPLYR_FALLBACK_COLLECT', 'R_LIBS')",
        "saveRDS(list(environment = Sys.getenv(names), directory = getwd(), arguments = commandArgs(TRUE)), commandArgs(TRUE)[[1L]])"),
        script)
    unit <- processTestUnit("worker")
    withr::defer({
        workflowProcessStop(unit)
        workflowProcessForget(unit)
    })
    start <- workflowProcessStart
    built <- NULL
    testthat::local_mocked_bindings(workflowProcessStart = function(unit, command, args, ...) {
        built <<- list(command = command, args = args)
        start(unit, command, c("--vanilla", script, record), ...)
    }, .package = "MultiScholaR")
    before <- names(Sys.getenv())
    set.seed(131)
    expected_draw <- stats::runif(1)
    set.seed(131)
    workflowLaunchService(application$config, unit, "worker", path, hash, cap = 2 * 1024^3,
        binds = "ignored.service", deadline = 60L)
    # Starting a unit leaves the controller's random stream and environment as they were.
    expect_identical(stats::runif(1), expected_draw)
    expect_identical(names(Sys.getenv()), before)
    expect_identical(basename(built$command), basename(processTestRscript()))
    expect_identical(built$args, c("--vanilla", "-e", "MultiScholaR:::workflowWorkerMain(commandArgs(TRUE))", path, hash))
    expect_identical(processTestAwait(application$config, unit)$Result, "success")
    seen <- readRDS(record)
    scratch <- file.path(request_dir, "worker-scratch")
    expect_identical(normalizePath(seen$directory, winslash = "/"), normalizePath(scratch, winslash = "/"))
    environment <- as.list(seen$environment)
    expect_identical(environment$MULTISCHOLAR_WORKFLOW_WORKER, "1")
    expect_identical(normalizePath(environment$TMPDIR, winslash = "/"), normalizePath(scratch, winslash = "/"))
    for (name in c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")) expect_identical(environment[[name]], "1")
    for (name in c("DUCKPLYR_FALLBACK_AUTOUPLOAD", "DUCKPLYR_FALLBACK_COLLECT")) expect_identical(environment[[name]], "0")
    expect_identical(environment$R_LIBS, paste(unique(c(application$config$library, .libPaths())), collapse = .Platform$path.sep))
    log <- file.path(root, paste0("worker-", unit, ".log"))
    expect_true(any(grepl("unit standard error line", readLines(log, warn = FALSE), fixed = TRUE)))
    # The plain launcher starts workers only: the application runs in the launching process and there is no monitor.
    for (role in c("application", "monitor")) expect_error(workflowLaunchService(application$config,
        processTestUnit(role), role, path, hash), class = "workflow_execution_unsupported")
})

test_that("L1.6 a unit that was never started is unavailable, empty, and silent to stop", {
    application <- processTestApplication(withr::local_tempdir())
    unit <- processTestUnit("never")
    expect_identical(workflowUnitState(application$config, unit), list(available = FALSE))
    expect_silent(workflowUnitStop(application$config, unit))
    expect_true(workflowServiceEmpty(application, unit))
})

# Audit F10: the stop's errors were discarded. A failure is logged; with the unit still running after the wait, it is raised.
test_that("L1.6b a stop that fails is logged and, when the unit is left running, raised with the failure's message", {
    root <- withr::local_tempdir()
    unit <- processTestStart(root, "unstoppable", "Sys.sleep(60)")
    logged <- character()
    testthat::local_mocked_bindings(ps_kill_tree = function(...) stop("access is denied"), .package = "ps")
    testthat::local_mocked_bindings(log_warn = function(...) logged <<- c(logged, paste(...)), .package = "logger")
    testthat::local_mocked_bindings(workflowProcessEmpty = function(unit) FALSE, .package = "MultiScholaR")
    error <- expect_error(workflowProcessStop(unit), class = "workflow_execution_stop_failed")
    expect_match(cli::ansi_strip(paste(conditionMessage(error), collapse = " ")), "access is denied", fixed = TRUE)
    expect_match(logged, "access is denied", fixed = TRUE)
})

test_that("L1.6c a stop whose tree kill fails but whose unit ends anyway is logged only", {
    root <- withr::local_tempdir()
    unit <- processTestStart(root, "stoppable", "Sys.sleep(60)")
    logged <- character()
    testthat::local_mocked_bindings(ps_kill_tree = function(...) stop("access is denied"), .package = "ps")
    testthat::local_mocked_bindings(log_warn = function(...) logged <<- c(logged, paste(...)), .package = "logger")
    expect_null(workflowProcessStop(unit))
    expect_true(workflowProcessEmpty(unit))
    expect_match(logged, "access is denied", fixed = TRUE)
})

test_that("L1.7 the option chooses the launcher; without it only a system with systemctl gets systemd", {
    expect_identical(workflowLauncherChoice("process", "Linux", "/usr/bin/systemctl"), "process")
    expect_identical(workflowLauncherChoice("systemd", "Windows", ""), "systemd")
    expect_identical(workflowLauncherChoice(NULL, "Linux", "/usr/bin/systemctl"), "systemd")
    expect_identical(workflowLauncherChoice(NULL, "Linux", ""), "process")
    expect_identical(workflowLauncherChoice(NULL, "Windows", ""), "process")
    expect_identical(workflowLauncherChoice(NULL, "Darwin", ""), "process")
    for (invalid in list("plain", c("process", "systemd"), NA_character_, TRUE)) expect_error(
        workflowLauncherChoice(invalid, "Linux", "/usr/bin/systemctl"), class = "workflow_execution_invalid")
    # The configuration carries the choice: an absent launcher is systemd, as every stored configuration is today.
    expect_false(workflowPlainLauncher(list(mode = "gui")))
    expect_false(workflowPlainLauncher(NULL))
    expect_true(workflowPlainLauncher(list(launcher = "process")))
})

# --- KIT-431: the memory ceiling of the plain launcher (a Windows Job Object) ---

#' A unit record for a fake handle, so that the state read can be driven without a process.
processTestFakeUnit <- function(unit, alive, status, env = parent.frame()) {
    record <- new.env(parent = emptyenv())
    record$process <- list(get_pid = function() 4242L, is_alive = function() alive,
        get_exit_status = function() if (alive) NULL else status)
    record$marker <- "no-marker"
    record$started <- proc.time()[["elapsed"]]
    record$deadline <- 600
    record$timed_out <- FALSE
    record$memory_limit <- FALSE
    record$job <- "fake-job"
    record$ceiling <- "windows_job"
    record$ceiling_reason <- "fake"
    assign(unit, record, envir = .workflowProcessUnits)
    withr::defer(rm(list = unit, envir = .workflowProcessUnits), envir = env)
    invisible(record)
}

test_that("L1.8 a limit notice makes an ended unit oom-kill whatever its exit status, and a second read says the same", {
    testthat::local_mocked_bindings(workflowJobPoll = function(job) TRUE, .package = "MultiScholaR")
    logged <- character()
    testthat::local_mocked_bindings(log_warn = function(...) logged <<- c(logged, paste(...)), .package = "logger")
    for (status in c(1L, 0L, -9L)) {
        unit <- processTestUnit(paste0("fake", status))
        processTestFakeUnit(unit, alive = FALSE, status = status)
        state <- workflowProcessState(unit)
        expect_identical(state$SubState, "failed", info = status)
        expect_identical(state$Result, "oom-kill", info = status)
        expect_identical(state$Ceiling, "windows_job")
        # The receipt reads the state a second time.
        expect_identical(workflowProcessState(unit)$Result, "oom-kill", info = status)
    }
    expect_length(logged, 3L)
    expect_match(logged, "memory limit", fixed = TRUE)
})

test_that("L1.8 the notice is drained on every read and a running unit is stopped on it, the job first", {
    unit <- processTestUnit("fakerunning")
    record <- processTestFakeUnit(unit, alive = TRUE, status = NULL)
    calls <- character()
    polls <- 0L
    testthat::local_mocked_bindings(
        workflowJobPoll = function(job) { polls <<- polls + 1L; polls > 1L },
        workflowJobTerminate = function(job) calls <<- c(calls, "job"),
        workflowProcessStop = function(unit) { calls <<- c(calls, "stop"); record$process$is_alive <- function() FALSE },
        .package = "MultiScholaR")
    testthat::local_mocked_bindings(log_warn = function(...) NULL, .package = "logger")
    expect_identical(workflowProcessState(unit)$SubState, "running")
    expect_identical(calls, character())
    record$process$get_exit_status <- function() -1L
    state <- workflowProcessState(unit)
    expect_identical(calls, c("job", "stop"))
    expect_identical(state$Result, "oom-kill")
    expect_identical(state$SubState, "failed")
})

test_that("L1.8 the latch wins over a deadline that has also passed", {
    unit <- processTestUnit("fakedeadline")
    record <- processTestFakeUnit(unit, alive = FALSE, status = 1L)
    record$deadline <- 0
    record$timed_out <- TRUE
    testthat::local_mocked_bindings(workflowJobPoll = function(job) TRUE, .package = "MultiScholaR")
    testthat::local_mocked_bindings(log_warn = function(...) NULL, .package = "logger")
    expect_identical(workflowProcessState(unit)$Result, "oom-kill")
})

test_that("L1.8 a unit that ends between the liveness read and the notice drain is not reported as finished before its notice (K431-I03)", {
    unit <- processTestUnit("fakeorder")
    record <- processTestFakeUnit(unit, alive = TRUE, status = NULL)
    ended <- FALSE
    record$process$is_alive <- function() !ended
    record$process$get_exit_status <- function() if (ended) 0L else NULL
    polls <- 0L
    # The first drain finds nothing; the worker is refused and exits just after it, and the notice is queued by then.
    testthat::local_mocked_bindings(workflowJobPoll = function(job) {
        polls <<- polls + 1L
        if (polls == 1L) { ended <<- TRUE; FALSE } else TRUE
    }, workflowJobTerminate = function(job) NULL, workflowProcessStop = function(unit) NULL, .package = "MultiScholaR")
    testthat::local_mocked_bindings(log_warn = function(...) NULL, .package = "logger")
    first <- workflowProcessState(unit)
    # A running unit reports Result "success" as a placeholder; what must not happen is a finished unit.
    expect_identical(first$SubState, "running")
    expect_identical(workflowProcessState(unit)$Result, "oom-kill")
})

test_that("L1.8 the plain launch passes the worker's cap to the plain start", {
    root <- withr::local_tempdir()
    application <- processTestApplication(root)
    request_dir <- file.path(root, "request")
    dir.create(request_dir)
    path <- file.path(request_dir, "request.rds")
    saveRDS(list(schema = 1L), path)
    seen <- list()
    testthat::local_mocked_bindings(workflowProcessStart = function(unit, command, args, environment, directory, log,
        deadline, cap = NULL) {
        seen <<- list(cap = cap)
        invisible(NULL)
    }, .package = "MultiScholaR")
    workflowLaunchService(application$config, processTestUnit("capped"), "worker", path, strrep("0", 64),
        cap = 3 * 1024^3, deadline = 60L)
    expect_identical(seen$cap, 3 * 1024^3)
})

test_that("L1.8 where there is no Job Object the cap is recorded as not enforced, and the unit runs as before", {
    skip_if(identical(.Platform$OS.type, "windows"))
    root <- withr::local_tempdir()
    config <- processTestApplication(root)$config
    unit <- processTestStart(root, "unenforced", "quit(status = 0L)", cap = 2 * 1024^3)
    state <- processTestAwait(config, unit)
    expect_identical(state$Result, "success")
    expect_identical(state$Ceiling, "none")
    expect_match(state$CeilingReason, "not enforced", fixed = TRUE)
    expect_null(.workflowProcessUnits[[unit]]$job)
    # A unit started without a cap carries no ceiling fields: the state is what it was.
    plain <- processTestStart(root, "uncapped", "quit(status = 0L)")
    expect_false(any(c("Ceiling", "CeilingReason") %in% names(processTestAwait(config, plain))))
})

# The Windows ceiling, on the real routines. Each case starts a real worker (Rscript) through the plain launcher's
# start with a small cap, called directly and not through admission (the admission floor is 768 MiB).

windowsCeilingAllocation <- c(
    "progress <- commandArgs(TRUE)[[1L]]",
    "held <- list()",
    "for (i in seq_len(as.integer(commandArgs(TRUE)[[2L]]))) {",
    "    held[[i]] <- rep(1, 50 * 1024^2 / 8)",
    "    cat(i * 50, '\\n', file = progress, append = TRUE, sep = '')",
    "}",
    "cat('end\\n', file = progress, append = TRUE, sep = '')")

windowsCeilingRun <- function(root, label, cap, steps, script = windowsCeilingAllocation, seconds = 120,
    arguments = NULL) {
    progress <- file.path(root, paste0(label, ".progress"))
    unit <- processTestStart(root, label, script, arguments = arguments %||% c(progress, as.character(steps)), cap = cap)
    config <- processTestApplication(root)$config
    state <- processTestAwait(config, unit, seconds)
    record <- .workflowProcessUnits[[unit]]
    list(unit = unit, state = state, peak = if (!is.null(record$job)) workflowJobPeak(record$job) else NULL,
        progress = if (file.exists(progress)) readLines(progress, warn = FALSE) else character(),
        log = file.path(root, paste0(label, ".log")))
}

test_that("W1 a worker that allocates past a 300 MiB job-wide limit is stopped, reported oom-kill, and leaves nothing (5 runs)", {
    skip_if_not(identical(.Platform$OS.type, "windows"))
    root <- withr::local_tempdir()
    logged <- character()
    testthat::local_mocked_bindings(log_warn = function(...) logged <<- c(logged, paste(...)), .package = "logger")
    cap <- 300 * 1024^2
    notices <- 0L
    for (repetition in 1:5) {
        run <- windowsCeilingRun(root, paste0("over", repetition), cap, steps = 20L)
        info <- paste("repetition", repetition)
        expect_identical(run$state$Ceiling, "windows_job", info = info)
        notices <- notices + identical(run$state$Result, "oom-kill")
        expect_identical(run$state$Result, "oom-kill", info = info)
        expect_identical(run$state$SubState, "failed", info = info)
        # Stopped before the end: no end marker, and no progress past the cap or 1 GiB.
        expect_false("end" %in% run$progress, info = info)
        reached <- suppressWarnings(max(as.numeric(run$progress), 0, na.rm = TRUE))
        expect_lte(reached, 300, label = paste("MiB reached,", info))
        expect_true(workflowProcessEmpty(run$unit), info = info)
        expect_true(processTestGone(run$state$MainPID), info = info)
        expect_gt(run$peak[["job_peak_commit_bytes"]], 0)
        cat(sprintf("KIT431 W1 repetition %d: Result=%s reached_MiB=%g job_peak_commit_MiB=%.1f process_peak_working_set_MiB=%.1f\n",
            repetition, run$state$Result, reached, run$peak[["job_peak_commit_bytes"]] / 1024^2,
            run$peak[["process_peak_working_set_bytes"]] / 1024^2))
        workflowProcessStop(run$unit)
        workflowProcessForget(run$unit)
    }
    cat(sprintf("KIT431 W1 notices arrived: %d of 5\n", notices))
    expect_identical(notices, 5L)
    expect_length(logged, 5L)
    expect_match(logged, "reached its memory limit", fixed = TRUE)
    # The controller is healthy: a following unit started by the same controller completes with success.
    after <- windowsCeilingRun(root, "after", 2 * 1024^3, steps = 2L)
    expect_identical(after$state$Result, "success")
    expect_true("end" %in% after$progress)
})

test_that("W2 a control under a 2 GiB limit that allocates 100 MiB completes with success, and its peak is read", {
    skip_if_not(identical(.Platform$OS.type, "windows"))
    root <- withr::local_tempdir()
    run <- windowsCeilingRun(root, "control", 2 * 1024^3, steps = 2L)
    expect_identical(run$state$Result, "success")
    expect_identical(run$state$Ceiling, "windows_job")
    expect_true("end" %in% run$progress)
    expect_gt(run$peak[["job_peak_commit_bytes"]], 100 * 1024^2)
    cat(sprintf("KIT431 W2 control: job_peak_commit_MiB=%.1f process_peak_working_set_MiB=%.1f\n",
        run$peak[["job_peak_commit_bytes"]] / 1024^2, run$peak[["process_peak_working_set_bytes"]] / 1024^2))
    workflowProcessForget(run$unit)
})

# W3: a child of the worker counts against the job-wide limit and is stopped with it. Designed from the declared diagnostic of
# 2026-12-16: the worker holds 150 MiB and WAITS for its child; the controller samples the marked tree every 20 ms for the
# child's peak commit; the unit deadline (150 s) is longer than the child's run, so a run without a notice cannot read as a timeout.
windowsChildVariant <- function(root, label, cap) {
    child_script <- file.path(root, paste0(label, "-child.R"))
    writeLines(c("cat('started\\n', file = commandArgs(TRUE)[[1L]], sep = '')", windowsCeilingAllocation), child_script)
    child_progress <- file.path(root, paste0(label, "-child.progress"))
    child_status <- file.path(root, paste0(label, "-child.status"))
    parent <- c("held <- rep(1, 150 * 1024^2 / 8)", "args <- commandArgs(TRUE)",
        "rscript <- file.path(R.home('bin'), 'Rscript.exe')",
        "status <- system2(rscript, c('--vanilla', args[[1L]], args[[2L]], '20'), wait = TRUE)",
        "cat(status, '\\n', file = args[[3L]], sep = '')")
    unit <- processTestStart(root, label, parent, arguments = c(child_script, child_progress, child_status),
        deadline = 150L, cap = cap)
    config <- processTestApplication(root)$config
    record <- .workflowProcessUnits[[unit]]
    started <- proc.time()[["elapsed"]]
    peaks <- list()
    repeat {
        tree <- tryCatch(ps::ps_find_tree(record$marker), error = function(error) list())
        for (handle in tree) tryCatch({
            pid <- as.character(ps::ps_pid(handle))
            peak <- unname(ps::ps_memory_info(handle)[["peak_pagefile"]])
            previous <- peaks[[pid]]
            peaks[[pid]] <- list(name = if (is.null(previous)) ps::ps_name(handle) else previous$name,
                peak = max(peak, previous$peak, 0))
        }, error = function(error) NULL)
        state <- workflowUnitState(config, unit)
        if (!isTRUE(state$available) || !state$SubState %in% c("running", "start")) break
        if (proc.time()[["elapsed"]] - started > 170) stop("diagnostic wait exceeded")
        Sys.sleep(0.02)
    }
    elapsed <- proc.time()[["elapsed"]] - started
    job_peak <- if (!is.null(record$job)) workflowJobPeak(record$job)[["job_peak_commit_bytes"]] else NA_real_
    child <- if (file.exists(child_progress)) readLines(child_progress, warn = FALSE) else character()
    status <- if (file.exists(child_status)) trimws(readLines(child_status, warn = FALSE)) else "none"
    reached <- suppressWarnings(max(as.numeric(child), 0, na.rm = TRUE))
    others <- peaks[setdiff(names(peaks), as.character(state$MainPID))]
    child_peak <- if (length(others)) max(vapply(others, function(x) x$peak, numeric(1))) else NA_real_
    cat(sprintf(paste("KIT431 W3 %s: limit_MiB=%g Result=%s SubState=%s elapsed_s=%.1f job_peak_MiB=%.1f child_peak_commit_MiB=%.1f",
        "child_started=%s child_reached_MiB=%g child_ended=%s child_exit_status=%s processes_seen=%s\n"), label, cap / 1024^2,
        state$Result, state$SubState, elapsed, job_peak / 1024^2, child_peak / 1024^2, "started" %in% child, reached,
        "end" %in% child, status, paste(vapply(names(peaks), function(p) sprintf("%s:%s:%.0fMiB", p, peaks[[p]]$name,
            peaks[[p]]$peak / 1024^2), ""), collapse = ",")))
    empty <- workflowProcessEmpty(unit)
    workflowProcessStop(unit)
    workflowProcessForget(unit)
    list(result = state$Result, started = "started" %in% child, ended = "end" %in% child, status = status, reached = reached,
        empty = empty)
}

test_that("W3 the limit is job-wide: a child the worker waits for allocates under it and is stopped with the worker's tree", {
    skip_if_not(identical(.Platform$OS.type, "windows"))
    root <- withr::local_tempdir()
    logged <- character()
    testthat::local_mocked_bindings(log_warn = function(...) logged <<- c(logged, paste(...)), .package = "logger")
    # Control: with room (2 GiB) the child starts, allocates 1000 MiB and ends; so a stop below is the limit and not the script.
    control <- windowsChildVariant(root, "w3control", 2 * 1024^3)
    expect_identical(control$result, "success")
    expect_true(control$started)
    expect_true(control$ended)
    expect_length(logged, 0L)
    # 1 GiB and 600 MiB: the worker holds 150 MiB, so the child can reach about 650 and 250 MiB. It starts, is refused at the
    # job limit, the notice arrives, and the whole tree is stopped before the child ends.
    for (variant in list(list("w3gib", 1024^3, 1000), list("w3mib", 600 * 1024^2, 400))) {
        before <- length(logged)
        run <- windowsChildVariant(root, variant[[1L]], variant[[2L]])
        expect_identical(run$result, "oom-kill", info = variant[[1L]])
        expect_true(run$started, info = variant[[1L]])
        expect_false(run$ended, info = variant[[1L]])
        expect_lt(run$reached, variant[[3L]])
        expect_true(run$empty, info = variant[[1L]])
        expect_length(logged, before + 1L)
        expect_match(logged[[length(logged)]], "reached its memory limit", fixed = TRUE)
    }
})

test_that("W4 the worker and a child it starts after the assignment are members of the job", {
    skip_if_not(identical(.Platform$OS.type, "windows"))
    root <- withr::local_tempdir()
    go <- file.path(root, "go")
    record <- file.path(root, "pids.rds")
    child_script <- file.path(root, "member-child.R")
    writeLines(c("writeLines(as.character(Sys.getpid()), commandArgs(TRUE)[[1L]])", "Sys.sleep(60)"), child_script)
    unit <- processTestStart(root, "members", c(
        "args <- commandArgs(TRUE)",
        "while (!file.exists(args[[1L]])) Sys.sleep(0.05)",
        "rscript <- file.path(R.home('bin'), 'Rscript.exe')",
        "pidfile <- paste0(args[[2L]], '.child')",
        "system2(rscript, c('--vanilla', args[[3L]], pidfile), wait = FALSE)",
        "while (!file.exists(pidfile) || !length(readLines(pidfile, warn = FALSE))) Sys.sleep(0.05)",
        "saveRDS(list(unit = Sys.getpid(), child = as.integer(readLines(pidfile))), args[[2L]])",
        "Sys.sleep(60)"), arguments = c(go, record, child_script), cap = 2 * 1024^3)
    job <- .workflowProcessUnits[[unit]]$job
    expect_false(is.null(job))
    file.create(go)
    expect_true(processTestFile(record))
    pids <- readRDS(record)
    expect_identical(pids$unit, workflowProcessState(unit)$MainPID)
    expect_true(workflowJobContains(job, pids$unit))
    expect_true(workflowJobContains(job, pids$child))
    workflowProcessStop(unit)
    workflowProcessForget(unit)
})

test_that("W5 a job that cannot be applied runs the unit without the ceiling and says so", {
    skip_if_not(identical(.Platform$OS.type, "windows"))
    root <- withr::local_tempdir()
    logged <- character()
    testthat::local_mocked_bindings(workflowJobCreate = function(pid, cap) stop("simulated job failure"),
        .package = "MultiScholaR")
    testthat::local_mocked_bindings(log_info = function(...) logged <<- c(logged, paste(...)), .package = "logger")
    run <- windowsCeilingRun(root, "unapplied", 300 * 1024^2, steps = 8L)
    expect_identical(run$state$Result, "success")
    expect_identical(run$state$Ceiling, "none")
    expect_match(run$state$CeilingReason, "simulated job failure", fixed = TRUE)
    expect_true("end" %in% run$progress)
    expect_match(logged, "memory ceiling none", fixed = TRUE)
    workflowProcessForget(run$unit)
})

# --- D4: the state owner's paths where normalizePath() answers with backslashes (Windows) ---

test_that("D4 the state owner's containment checks hold where normalizePath() defaults to backslashes", {
    root <- withr::local_tempdir()
    real <- normalizePath
    # Windows' normalizePath() joins with "\\" unless asked for "/"; the store's checks compare with "/"-joined paths.
    windows <- function(path, winslash = "\\", mustWork = NA) gsub("/", winslash, real(path, "/", mustWork), fixed = TRUE)
    store <- testthat::with_mocked_bindings(newWorkflowEntityStore(root, "d4", "DIA"), normalizePath = windows,
        .package = "base")
    withr::defer(closeWorkflowEntityStore(store))
    payload <- file.path(store$directory, "entities", "d4", "payload.rds")
    dir.create(dirname(payload), recursive = TRUE)
    saveRDS(1L, payload)
    testthat::with_mocked_bindings({
        expect_true(checkWorkflowEntityStore(store))
        expect_identical(checkSavedEntityPath(store, "entities/d4/payload.rds"), "entities/d4/payload.rds")
        expect_true(syncSavedWorkflowPaths(store, c(payload, store$directory)))
        expect_error(syncSavedWorkflowPaths(store, root), NA)
        expect_error(syncSavedWorkflowPaths(store, tempdir()), class = "saved_entity_path")
        expect_identical(hashWorkflowOwnedFile(store, payload), digest::digest(file = payload, algo = "sha256"))
        paths <- workflowExportPaths(root, "d4-request")
        expect_true(startsWith(paths$request_dir, paste0(paths$root, "/")))
        expect_true(syncWorkflowExportPaths(paths$request_dir, paths$root))
    }, normalizePath = windows, .package = "base")
})

test_that("D4 reading a staged table's metadata leaves no handle or mapping on the file (Windows cannot rename around one)", {
    # Windows refuses to rename a directory while a file inside it is open or mapped: the staged table's commit
    # (run 1 on windows-latest: "cannot rename file ... reason 'Access is denied'"). Linux shows the same leak in /proc.
    skip_if_not(dir.exists("/proc/self/fd") && file.exists("/proc/self/maps"))
    root <- withr::local_tempdir()
    path <- file.path(root, "payload.parquet")
    writeSavedWorkflowParquet(data.frame(a = 1:3, b = c("x", "y", "z")), ".rownames", path, metadata_version = 3L)
    target <- normalizePath(path)
    held <- function() {
        descriptors <- list.files("/proc/self/fd", full.names = TRUE)
        # A descriptor can close between the listing and its read (the listing's own): its link reads as NA.
        any(grepl(target, readLines("/proc/self/maps", warn = FALSE), fixed = TRUE)) ||
            target %in% vapply(descriptors, Sys.readlink, character(1))
    }
    invisible(gc())
    expect_false(held())
    expect_identical(readSavedWorkflowTableMetadata(path)$rows, 3L)
    expect_false(held())
})

# --- Layer 2: the protocol under the plain launcher, with the diagnostic fixture ---

#' From source, make every child of this test load this source tree (see the head of the file). Against the installed
#' package nothing is replaced.
#' @return The script a child controller sources first, or `"-"` against the installed package.
processTestRuntime <- function(root, env = parent.frame()) {
    source_root <- processTestSourceRoot()
    if (identical(source_root, "-")) return("-")
    testthat::skip_if_not_installed("pkgload")
    preamble <- file.path(root, "source-runtime.R")
    worker <- file.path(root, "source-worker.R")
    entry <- c("--vanilla", "-e", "MultiScholaR:::workflowWorkerMain(commandArgs(TRUE))")
    writeLines(c(
        sprintf("suppressMessages(pkgload::load_all(%s, quiet = TRUE, helpers = FALSE, attach_testthat = FALSE))", deparse(source_root)),
        "utils::assignInNamespace('workflowExecutionBuildIdentity', function() strrep('f', 64), 'MultiScholaR')",
        "local({",
        "    start <- get('workflowProcessStart', asNamespace('MultiScholaR'))",
        sprintf("    worker <- %s", deparse(worker)),
        "    utils::assignInNamespace('workflowProcessStart', function(unit, command, args, ...)",
        "        start(unit, command, c('--vanilla', worker, args[-(1:3)]), ...), 'MultiScholaR')",
        "})"), preamble)
    writeLines(c(sprintf("source(%s)", deparse(preamble)), entry[[3L]]), worker)
    start <- workflowProcessStart
    testthat::local_mocked_bindings(
        workflowExecutionBuildIdentity = function() strrep("f", 64),
        workflowProcessStart = function(unit, command, args, ...) {
            stopifnot(identical(args[1:3], entry))
            start(unit, command, c("--vanilla", worker, args[-(1:3)]), ...)
        }, .package = "MultiScholaR", .env = env)
    preamble
}

#' A plain managed application whose controller is this process, with the diagnostic policy the fixture needs.
processTestManagedApplication <- function(root) {
    directory <- tempfile("application-", tmpdir = root)
    dir.create(directory)
    application <- WorkflowExecutionApplication$new()
    application$config <- workflowProcessApplicationConfig(directory, diagnostic = TRUE, port = 0L)
    application$pid <- Sys.getpid()
    application
}

processTestProject <- function(root, label) {
    project <- file.path(root, label)
    dir.create(project)
    store <- newWorkflowEntityStore(project, label, "DIA")
    manager <- newDIAStateAdapter(store, WorkflowState$new(audit_enabled = FALSE))
    manager$.context$reference_states <- TRUE
    object <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small", testthat::test_path("..", "..")))
    manager$saveState("protein_peptide_filtered", object, list(), "execution fixture")
    manager
}

processTestAction <- function(owner, until_started = FALSE, seconds = 180) {
    deadline <- proc.time()[["elapsed"]] + seconds
    repeat {
        if (until_started && !is.null(owner$job) &&
            file.exists(file.path(owner$job$paths$request_dir, "worker-started.rds"))) return(list(status = "started"))
        result <- pollWorkflowAction(owner)
        if (!result$status %in% c("admitting", "running")) return(result)
        if (proc.time()[["elapsed"]] > deadline) stop("bounded lifecycle wait exceeded")
        Sys.sleep(0.05)
    }
}

processTestFixture <- function(owner, parameters, reservation = NULL) {
    runWorkflowAction("wfx_fixture", list(state = getDIAStateReference(owner$manager)), parameters, owner,
        reservation = reservation)
}

test_that("L2.1 a GUI action runs on a plain worker: one commit, the result read back, a receipt without measurements", {
    skip_on_cran()
    root <- withr::local_tempdir()
    processTestRuntime(root)
    application <- processTestManagedApplication(root)
    expect_true(checkWorkflowApplication(application))
    manager <- processTestProject(root, "identity")
    withr::defer(closeDIAStateAdapter(manager))
    owner <- newWorkflowExecutionController(manager, application)
    withr::defer(closeWorkflowExecutionController(owner))
    store <- manager$.context$store
    before <- workflowExecutionHead(store)
    states <- length(manager$getHistory())
    reservation <- beginWorkflowGUIAction(application, manager, "wfx_fixture", list(experiment_label = "test",
        experiment_paths = list(source_dir = root), omic_type = "proteomics"))
    expect_null(reservation$peak)
    id <- processTestFixture(owner, list(mode = "identity"), reservation)
    paths <- owner$job$paths
    unit <- owner$job$worker_unit
    done <- processTestAction(owner)
    expect_identical(done$status, "complete")
    # One commit: the head moved once, by one state.
    expect_false(identical(workflowExecutionHead(store)$entity_id, before$entity_id))
    expect_identical(length(manager$getHistory()), states + 1L)
    # The result was computed in another process and read back from its file.
    started <- readRDS(file.path(paths$request_dir, "worker-started.rds"))
    expect_false(identical(started$pid, Sys.getpid()))
    handoff <- readRDS(file.path(paths$request_dir, "worker-result.rds"))
    expect_identical(handoff$status, "complete")
    expect_identical(handoff$token$request_id, id)
    accepted <- resumeWorkflowAction(owner, id)
    expect_identical(accepted$state_reference, getDIAStateReference(manager))
    expect_identical(readWorkflowExecutionJournal(paths)$status, "complete")
    # L2.7: the admitted cap is a number handed to the step; nothing enforces it.
    admitted <- readRDS(file.path(paths$request_dir, "admitted.rds"))
    expect_true(is.finite(admitted$worker_cap) && admitted$worker_cap > 0)
    expect_identical(readRDS(file.path(paths$request_dir, "request.rds"))$worker_cap, admitted$worker_cap)
    # The receipt: the worker stopped, and no measurement is claimed.
    expect_identical(done$worker$Result, "success")
    expect_true(done$cleanup$worker_stopped)
    expect_true(is.na(done$cleanup$application_monitor_active))
    expect_false(done$measurement_valid)
    expect_true(is.na(done$peak_bytes) && is.na(done$whole_service_peak_bytes))
    expect_true(all(is.na(done$accounting_delta)))
    expect_null(done$monitor)
    expect_identical(readRDS(file.path(paths$request_dir, "completion.rds"))$status, "complete")
    expect_false(dir.exists(file.path(paths$request_dir, "worker-scratch")))
    expect_false(workflowUnitState(application$config, unit)$available)
    expect_null(owner$job)
    # The GUI action closes on the browser's acknowledgement, without waiting for a monitor.
    closing <- proc.time()[["elapsed"]]
    receipt <- finishWorkflowGUIAction(reservation, "complete", list(request_id = reservation$id,
        content_id = "content", plot_ready = TRUE, stable_seconds = 0.2))
    expect_lt(proc.time()[["elapsed"]] - closing, 1.5)
    expect_identical(receipt$status, "complete")
    expect_identical(receipt$worker_request_id, id)
    expect_false(receipt$measurement_valid)
    expect_true(is.na(receipt$peak_bytes) && is.na(receipt$whole_service_peak_bytes))
    expect_null(application$active)
    expect_identical(store$open_resources, 0L)
})

test_that("L2.2 a failing worker and a worker that tries to commit end as worker_failed, and the head stays", {
    skip_on_cran()
    root <- withr::local_tempdir()
    processTestRuntime(root)
    application <- processTestManagedApplication(root)
    manager <- processTestProject(root, "failure")
    withr::defer(closeDIAStateAdapter(manager))
    owner <- newWorkflowExecutionController(manager, application)
    withr::defer(closeWorkflowExecutionController(owner))
    store <- manager$.context$store
    before <- workflowExecutionHead(store)
    expected <- c(fail = "intentional bounded worker failure", forbidden_commit = "workers cannot mutate workflow heads")
    for (mode in names(expected)) {
        processTestFixture(owner, list(mode = mode))
        done <- processTestAction(owner)
        expect_identical(done$status, "worker_failed", info = mode)
        expect_match(done$error, expected[[mode]], fixed = TRUE, info = mode)
        expect_identical(done$worker$Result, "exit-code", info = mode)
        expect_true(done$cleanup$worker_stopped, info = mode)
        expect_identical(workflowExecutionHead(store), before, info = mode)
        expect_null(application$active)
        expect_identical(store$open_resources, 0L)
    }
})

test_that("L2.3 a cancellation stops the worker and leaves the head, the history and the action lock as they were", {
    skip_on_cran()
    root <- withr::local_tempdir()
    processTestRuntime(root)
    application <- processTestManagedApplication(root)
    manager <- processTestProject(root, "cancel")
    withr::defer(closeDIAStateAdapter(manager))
    owner <- newWorkflowExecutionController(manager, application)
    withr::defer(closeWorkflowExecutionController(owner))
    store <- manager$.context$store
    before <- workflowExecutionHead(store)
    history <- manager$getHistory()
    processTestFixture(owner, list(mode = "sleep", seconds = 60))
    paths <- owner$job$paths
    token <- owner$job$request$token
    expect_identical(processTestAction(owner, until_started = TRUE)$status, "started")
    worker <- readRDS(file.path(paths$request_dir, "worker-started.rds"))$pid
    expect_true(processTestAlive(worker))
    started <- proc.time()[["elapsed"]]
    cancelWorkflowAction(owner, "reverted")
    expect_lt(proc.time()[["elapsed"]] - started, 4)
    expect_true(processTestGone(worker))
    expect_identical(workflowExecutionHead(store), before)
    expect_identical(manager$getHistory(), history)
    expect_gt(owner$control$generation, token$generation)
    expect_error(acceptWorkflowActionResult(owner, list(token = token)), class = "workflow_execution_stale")
    receipt <- readRDS(file.path(paths$request_dir, "completion.rds"))
    expect_identical(receipt$status, "reverted")
    expect_true(receipt$cleanup$worker_stopped)
    expect_false(dir.exists(file.path(paths$request_dir, "worker-scratch")))
    expect_null(owner$job)
    expect_null(application$active)
    lock <- filelock::lock(file.path(application$config$root, ".heavy-action.lock"), timeout = 0)
    expect_false(is.null(lock))
    filelock::unlock(lock)
})

test_that("L2.4 a worker past the per-step deadline ends as worker_failed", {
    skip_on_cran()
    root <- withr::local_tempdir()
    processTestRuntime(root)
    testthat::local_mocked_bindings(workflowActionWorkerDeadline = function(operation, policy) 2L, .package = "MultiScholaR")
    application <- processTestManagedApplication(root)
    manager <- processTestProject(root, "deadline")
    withr::defer(closeDIAStateAdapter(manager))
    owner <- newWorkflowExecutionController(manager, application)
    withr::defer(closeWorkflowExecutionController(owner))
    before <- workflowExecutionHead(manager$.context$store)
    processTestFixture(owner, list(mode = "sleep", seconds = 60))
    started <- proc.time()[["elapsed"]]
    done <- processTestAction(owner)
    elapsed <- proc.time()[["elapsed"]] - started
    expect_identical(done$status, "worker_failed")
    expect_identical(done$worker$Result, "timeout")
    expect_gte(elapsed, 2)
    expect_lt(elapsed, 8)
    expect_true(done$cleanup$worker_stopped)
    expect_identical(workflowExecutionHead(manager$.context$store), before)
    expect_null(application$active)
})

test_that("L2.5 closing the application stops a running worker and releases the project", {
    skip_on_cran()
    root <- withr::local_tempdir()
    processTestRuntime(root)
    application <- processTestManagedApplication(root)
    manager <- processTestProject(root, "shutdown")
    withr::defer(closeDIAStateAdapter(manager))
    owner <- newWorkflowExecutionController(manager, application)
    withr::defer(closeWorkflowExecutionController(owner))
    store <- manager$.context$store
    before <- workflowExecutionHead(store)
    processTestFixture(owner, list(mode = "sleep", seconds = 60))
    paths <- owner$job$paths
    expect_identical(processTestAction(owner, until_started = TRUE)$status, "started")
    worker <- readRDS(file.path(paths$request_dir, "worker-started.rds"))$pid
    closeWorkflowManagedApplication(application)
    expect_true(processTestGone(worker))
    expect_true(application$closed)
    expect_true(owner$closed)
    expect_identical(readRDS(file.path(paths$request_dir, "completion.rds"))$status, "controller_closed")
    expect_identical(workflowExecutionHead(store), before)
    expect_error(checkWorkflowApplication(application), class = "workflow_execution_unsupported")
    lease <- acquireWorkflowMutationLease(store)
    expect_false(is.null(lease))
    filelock::unlock(lease)
})

test_that("L2.6 after a controller is killed its worker goes, and a new controller recovers the project and runs an action", {
    skip_on_cran()
    root <- withr::local_tempdir()
    preamble <- processTestRuntime(root)
    manager <- processTestProject(root, "lost")
    store <- manager$.context$store
    project <- dirname(store$directory)
    before <- workflowExecutionHead(store)
    closeDIAStateAdapter(manager)
    lost_root <- file.path(root, "lost-application")
    dir.create(lost_root)
    record <- file.path(root, "lost.rds")
    script <- file.path(root, "lost-controller.R")
    writeLines(c(
        "arguments <- commandArgs(TRUE)",
        "if (!identical(arguments[[1L]], '-')) source(arguments[[1L]])",
        "ns <- asNamespace('MultiScholaR')",
        "application <- ns$WorkflowExecutionApplication$new()",
        "application$config <- ns$workflowProcessApplicationConfig(arguments[[2L]], TRUE, 0L)",
        "application$pid <- Sys.getpid()",
        "store <- ns$newWorkflowEntityStore(arguments[[3L]], 'lost', 'DIA')",
        "manager <- ns$newDIAStateAdapter(store, reopen = TRUE)",
        "owner <- ns$newWorkflowExecutionController(manager, application)",
        "id <- ns$runWorkflowAction('wfx_fixture', list(state = ns$getDIAStateReference(manager)), list(mode = 'sleep', seconds = 60), owner)",
        "started <- file.path(owner$job$paths$request_dir, 'worker-started.rds')",
        "repeat {",
        "    ns$pollWorkflowAction(owner)",
        "    if (file.exists(started)) break",
        "    Sys.sleep(0.05)",
        "}",
        "saveRDS(list(controller = Sys.getpid(), worker = readRDS(started)$pid, request_id = id), paste0(arguments[[4L]], '.tmp'))",
        "file.rename(paste0(arguments[[4L]], '.tmp'), arguments[[4L]])",
        "repeat {",
        "    ns$pollWorkflowAction(owner)",
        "    Sys.sleep(0.05)",
        "}"), script)
    controller <- processx::process$new(processTestRscript(), c("--vanilla", script, preamble, lost_root, project, record),
        env = c("current", processTestLibraries()), stdout = file.path(root, "lost-controller.log"), stderr = "2>&1", cleanup = TRUE)
    withr::defer(controller$kill())
    expect_true(processTestFile(record, seconds = 240))
    pids <- readRDS(record)
    withr::defer(if (processTestAlive(pids$worker)) ps::ps_kill(ps::ps_handle(as.integer(pids$worker))))
    expect_true(processTestAlive(pids$worker))
    ps::ps_kill(ps::ps_handle(as.integer(pids$controller)))
    expect_true(processTestGone(pids$controller))
    expect_true(processTestGone(pids$worker))
    application <- processTestManagedApplication(root)
    store <- newWorkflowEntityStore(project, "lost", "DIA")
    manager <- newDIAStateAdapter(store, reopen = TRUE)
    withr::defer(closeDIAStateAdapter(manager))
    owner <- newWorkflowExecutionController(manager, application)
    withr::defer(closeWorkflowExecutionController(owner))
    expect_identical(workflowExecutionHead(store), before)
    expect_identical(readWorkflowExecutionJournal(workflowExportPaths(store$directory, pids$request_id))$status, "controller_lost")
    expect_null(owner$control$active_request)
    processTestFixture(owner, list(mode = "identity"))
    expect_identical(processTestAction(owner)$status, "complete")
    expect_false(identical(workflowExecutionHead(store)$entity_id, before$entity_id))
})

test_that("L2.8 the plain launch is the GUI application in the calling process; suites, a supervisor and a journey record are refused", {
    root <- withr::local_tempdir()
    withr::local_options(multischolar.workflow_launcher = "process")
    arguments <- NULL
    testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        workflowHostAvailable = function() 64 * 1024^3,
        workflowSystemd = function(...) stop("the plain launch must not reach systemd"),
        workflowManagedMain = function(arguments) arguments <<- arguments, .package = "MultiScholaR")
    for (mode in c("protocol", "resources", "adapters")) expect_error(
        launchWorkflowApplication(root, diagnostic = TRUE, mode = mode, test_root = root), class = "workflow_execution_unsupported")
    expect_error(launchWorkflowApplication(root, supervisor_unit = "multischolar-dia003-browser-smoke.abcdef.service"),
        class = "workflow_execution_unsupported")
    expect_error(launchWorkflowApplication(file.path(root, "absent")), class = "workflow_execution_unsupported")
    journey <- file.path(root, "journey")
    dir.create(journey)
    saveRDS(list(schema = 1L, programme = "kit-journey-v1", deadline = 600), file.path(journey, "gui-member.rds"))
    expect_error(launchWorkflowApplication(journey), class = "workflow_execution_unsupported")
    expect_null(arguments)
    expect_false(file.exists(file.path(root, "application.rds")))
    config <- launchWorkflowApplication(root, port = 4321L)
    expect_identical(config$launcher, "process")
    expect_identical(config$mode, "gui")
    expect_identical(config$port, 4321L)
    expect_identical(config$policy, workflowExecutionPolicy(FALSE))
    expect_null(config$slice)
    expect_identical(arguments, c(file.path(config$root, "application.rds"),
        digest::digest(file = file.path(config$root, "application.rds"), algo = "sha256")))
    expect_identical(readWorkflowExecutionRequest(arguments), config)
    expect_error(launchWorkflowApplication(root), "already used")
})

test_that("L2.8 the plain controller is the calling process: no control group, checked by class, owner and launcher, closed at exit", {
    root <- withr::local_tempdir()
    withr::local_options(multischolar.workflow_launcher = "process")
    served <- NULL
    testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        workflowHostAvailable = function() 64 * 1024^3,
        workflowSystemd = function(...) stop("the plain launch must not reach systemd"),
        run_app = function(...) list(...)$workflow_execution, .package = "MultiScholaR")
    testthat::local_mocked_bindings(runApp = function(appDir, ...) {
        served <<- list(application = appDir, checked = checkWorkflowApplication(appDir), closed = appDir$closed, options = list(...))
        invisible(NULL)
    }, .package = "shiny")
    config <- launchWorkflowApplication(root, port = 4322L)
    expect_s3_class(served$application, "WorkflowExecutionApplication")
    expect_identical(served$application$config, config)
    expect_null(served$application$cgroup)
    expect_identical(served$application$pid, Sys.getpid())
    expect_true(served$checked)
    expect_false(served$closed)
    expect_identical(served$options$port, 4322L)
    expect_true(served$application$closed)
    # Another process, or a closed application, is not a managed application.
    other <- WorkflowExecutionApplication$new()
    other$config <- config
    other$pid <- Sys.getpid() + 1L
    expect_error(checkWorkflowApplication(other), class = "workflow_execution_unsupported")
})

test_that("L2.8 without the option a system with systemctl takes the systemd launch, as before", {
    skip_if_not(identical(Sys.info()[["sysname"]], "Linux") && nzchar(Sys.which("systemctl")))
    root <- withr::local_tempdir()
    reached <- function(args, ...) cli::cli_abort("the systemd launch was reached", class = "process_test_systemd")
    testthat::local_mocked_bindings(workflowHostAvailable = function() 64 * 1024^3, workflowSystemd = reached,
        workflowManagedMain = function(arguments) stop("the plain launch was reached"), .package = "MultiScholaR")
    withr::with_options(list(multischolar.workflow_launcher = NULL),
        expect_error(launchWorkflowApplication(root), class = "process_test_systemd"))
    withr::with_options(list(multischolar.workflow_launcher = "systemd"),
        expect_error(launchWorkflowApplication(root), class = "process_test_systemd"))
    expect_false(file.exists(file.path(root, "application.rds")))
})

# --- KIT-431 on the real protocol (after the Layer 2 helpers) ---

test_that("L1.8 the existing mapping turns an oom-kill unit into memory_guard even when its result file says complete", {
    skip_on_cran()
    root <- withr::local_tempdir()
    processTestRuntime(root)
    application <- processTestManagedApplication(root)
    manager <- processTestProject(root, "ceiling")
    withr::defer(closeDIAStateAdapter(manager))
    owner <- newWorkflowExecutionController(manager, application)
    withr::defer(closeWorkflowExecutionController(owner))
    store <- manager$.context$store
    before <- workflowExecutionHead(store)
    # The worker runs the identity fixture to completion; the job reports the limit notice (a fake job handle).
    testthat::local_mocked_bindings(
        workflowJobCreate = function(pid, cap) "fake-job",
        # The notice arrives once the worker has finished its work and written its result.
        workflowJobPoll = function(job) !is.null(owner$job) &&
            file.exists(file.path(owner$job$paths$request_dir, "worker-result.rds")),
        workflowJobTerminate = function(job) invisible(NULL),
        workflowJobClose = function(job) invisible(NULL),
        .package = "MultiScholaR")
    testthat::local_mocked_bindings(log_warn = function(...) NULL, .package = "logger")
    processTestFixture(owner, list(mode = "identity"))
    done <- processTestAction(owner)
    expect_identical(done$status, "memory_guard")
    expect_identical(done$worker$Result, "oom-kill")
    expect_identical(done$worker$Ceiling, "windows_job")
    expect_identical(workflowExecutionHead(store), before)
    expect_null(application$active)
})

# KIT-431 fact 2 (not a test): one managed step on a synthetic input, declared in the ticket before the run. The real plain
# launcher runs `precursor_rollup` on a generated peptide fixture (512 proteins, 48 samples, 4 peptides, 2 forms: 196,608
# rows) at the cap it was admitted with. Windows reports the job's peak commit and the worker's peak working set; Linux
# reports the worker's peak anonymous memory (sampled RssAnon every 20 ms) and VmHWM. Runs only with KIT431_MEASURE set.
processTestSampleLinux <- function(pid) {
    path <- file.path("/proc", pid, "status")
    lines <- tryCatch(readLines(path, warn = FALSE), error = function(error) character())
    take <- function(name) {
        line <- grep(paste0("^", name, ":"), lines, value = TRUE)
        if (length(line)) as.numeric(gsub("[^0-9]", "", line[[1L]])) * 1024 else NA_real_
    }
    c(anon = take("RssAnon"), hwm = take("VmHWM"))
}

test_that("M the declared step reports its peak commit (Windows) or its peak anonymous memory (Linux)", {
    skip_on_cran()
    skip_if(!nzchar(Sys.getenv("KIT431_MEASURE")))
    root <- withr::local_tempdir()
    processTestRuntime(root)
    application <- processTestManagedApplication(root)
    project <- file.path(root, "measure")
    dir.create(project)
    store <- newWorkflowEntityStore(project, "measure", "DIA")
    manager <- newDIAStateAdapter(store, WorkflowState$new(audit_enabled = FALSE))
    manager$.context$reference_states <- TRUE
    recipe <- readWorkflowCheckpointRecipe("small", testthat::test_path("..", ".."))
    recipe$n_proteins <- 512L
    recipe$n_samples <- 48L
    recipe$peptides_per_protein <- 4L
    recipe$forms_per_peptide <- 2L
    object <- makeWorkflowCheckpointPeptide(recipe)
    manager$saveState("protein_peptide_filtered", object, list(), "kit-431 measurement")
    withr::defer(closeDIAStateAdapter(manager))
    owner <- newWorkflowExecutionController(manager, application)
    withr::defer(closeWorkflowExecutionController(owner))
    peaks <- NULL
    forget <- workflowProcessForget
    testthat::local_mocked_bindings(workflowProcessForget = function(unit) {
        record <- .workflowProcessUnits[[unit]]
        if (!is.null(record$job)) peaks <<- workflowJobPeak(record$job)
        forget(unit)
    }, .package = "MultiScholaR")
    runWorkflowAction("precursor_rollup", list(state = getDIAStateReference(manager)), list(), owner)
    sampled <- c(anon = 0, hwm = 0)
    cap_seen <- NA_real_
    deadline <- proc.time()[["elapsed"]] + 900
    repeat {
        if (!is.null(owner$job$worker_cap)) cap_seen <- owner$job$worker_cap
        record <- if (!is.null(owner$job)) .workflowProcessUnits[[owner$job$worker_unit]] else NULL
        if (!is.null(record) && identical(Sys.info()[["sysname"]], "Linux")) {
            now <- processTestSampleLinux(record$process$get_pid())
            sampled <- pmax(sampled, now, na.rm = TRUE)
        }
        result <- pollWorkflowAction(owner)
        if (!result$status %in% c("admitting", "running")) break
        if (proc.time()[["elapsed"]] > deadline) stop("bounded measurement wait exceeded")
        Sys.sleep(0.02)
    }
    cat(sprintf("KIT431 M status=%s worker_cap_MiB=%.0f Ceiling=%s\n", result$status, cap_seen / 1024^2,
        result$worker$Ceiling %||% "-"))
    if (!is.null(peaks)) cat(sprintf("KIT431 M windows job_peak_commit_MiB=%.1f process_peak_working_set_MiB=%.1f process_peak_commit_MiB=%.1f\n",
        peaks[["job_peak_commit_bytes"]] / 1024^2, peaks[["process_peak_working_set_bytes"]] / 1024^2,
        peaks[["process_peak_commit_bytes"]] / 1024^2))
    if (identical(Sys.info()[["sysname"]], "Linux")) cat(sprintf("KIT431 M linux peak_anon_MiB=%.1f vmhwm_MiB=%.1f\n",
        sampled[["anon"]] / 1024^2, sampled[["hwm"]] / 1024^2))
    expect_identical(result$status, "complete")
})

# --- Project folders with spaces (ux-fix-spaces) ---
# R stops at start-up when its temporary folder's path holds white space, and a unit's temporary folder was made beside
# the request, inside the project: every step of a project in "My data" failed.

test_that("S1 a unit's scratch stays beside its request, and leaves a path with white space", {
    plain <- list(launcher = "process")
    systemd <- list()
    # Not normalised: the session's temporary folder is free of white space, its long name on Windows need not be.
    root <- file.path(tempdir(), paste0("s1-", Sys.getpid()))
    dir.create(root)
    withr::defer(unlink(root, recursive = TRUE))
    folder <- file.path(root, "request")
    for (role in c("worker", "monitor", "application"))
        expect_identical(workflowUnitScratch(plain, folder, role), file.path(folder, paste0(role, "-scratch")))
    spaced <- c(file.path(root, "a b"), file.path(root, "two  spaces here"), file.path(root, "a b \u00e9"))
    scratch <- vapply(spaced, function(folder) workflowUnitScratch(plain, folder, "worker"), character(1))
    expect_false(any(grepl("[[:space:]]", scratch)))
    expect_identical(anyDuplicated(scratch), 0L)
    # One private folder of this session on disk; where there is no /var/tmp, the session's temporary folder.
    held <- workflowPrivateScratch() %||% dirname(file.path(tempdir(), "x"))
    expect_identical(dirname(unname(scratch[1:3])), rep(held, 3L))
    # The teardown derives the same folder again, and each role has its own.
    expect_identical(workflowUnitScratch(plain, spaced[[1L]], "worker"), scratch[[1L]])
    expect_false(identical(workflowUnitScratch(plain, spaced[[1L]], "monitor"), scratch[[1L]]))
    # An application or monitor can outlive its launcher: its folder is not inside the launcher's session folder.
    expect_false(startsWith(workflowUnitScratch(systemd, spaced[[1L]], "application"), paste0(tempdir(), "/")))
    created <- createWorkflowUnitScratch(plain, spaced[[1L]], "worker")
    withr::defer(unlink(created, recursive = TRUE))
    expect_true(dir.exists(created))
    expect_error(createWorkflowUnitScratch(plain, file.path(root, "absent", "request"), "worker"),
        class = "workflow_execution_unsupported")
})

test_that("S4 a folder outside the request that is already there is not used", {
    plain <- list(launcher = "process")
    folder <- file.path(tempdir(), paste0("s4 ", Sys.getpid()), "request")
    scratch <- createWorkflowUnitScratch(plain, folder, "worker")
    withr::defer(unlink(scratch, recursive = TRUE))
    # Made by somebody else first, as far as this call can tell.
    expect_error(createWorkflowUnitScratch(plain, folder, "worker"), class = "workflow_execution_unsupported")
})

test_that("S5 the private folder is new, closed to others, and only an unheld old one of this user is swept", {
    skip_on_os("windows")
    held <- workflowPrivateScratch()
    skip_if(is.null(held), "no /var/tmp")
    expect_identical(format(file.info(held)$mode), "700")
    expect_identical(workflowPrivateScratch(), held)
    parent <- withr::local_tempdir()
    expect_null(workflowNewScratchFolder(file.path(parent, "absent")))
    left <- file.path(parent, paste0(workflowScratchPrefix(), c("left", "linked-target", "young", "busy")))
    for (folder in left) dir.create(folder)
    other <- file.path(parent, "multischolar-tmp-999999-x")
    dir.create(other)
    Sys.setFileTime(left[1:2], Sys.time() - 3600)
    Sys.setFileTime(left[[4L]], Sys.time() - 3600)
    link <- file.path(parent, paste0(workflowScratchPrefix(), "link"))
    file.symlink(other, link)
    # Another process holds one, as a running application's monitor does.
    ready <- file.path(parent, "ready")
    holder <- processx::process$new(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", paste0(
        "l <- filelock::lock(commandArgs(TRUE)[[1]], exclusive = FALSE); file.create(commandArgs(TRUE)[[2]]); Sys.sleep(60)"),
        file.path(left[[4L]], ".owner.lock"), ready), env = c("current", R_LIBS = paste(.libPaths(), collapse = ":")))
    withr::defer(holder$kill())
    for (i in seq_len(600)) if (file.exists(ready)) break else Sys.sleep(0.05)
    Sys.setFileTime(left[[4L]], Sys.time() - 3600)
    removed <- sweepWorkflowPrivateScratch(parent)
    expect_setequal(removed, left[1:2])
    expect_true(all(dir.exists(c(left[3:4], other))))
    holder$kill()
    holder$wait()
    expect_identical(sweepWorkflowPrivateScratch(parent), left[[4L]])
})

test_that("S6 createOutputDir() stops when the rename fails and keeps the earlier backup", {
    root <- withr::local_tempdir()
    out <- file.path(root, "my results")
    dir.create(out)
    dir.create(paste0(out, "_prev"))
    writeLines("earlier", file.path(paste0(out, "_prev"), "kept.txt"))
    writeLines("current", file.path(out, "now.txt"))
    rename <- base::file.rename
    testthat::local_mocked_bindings(file.rename = function(from, to) if (identical(from, out)) FALSE else
        rename(from, to), .package = "base")
    expect_error(createOutputDir(out, no_backup = FALSE), "could not be renamed")
    expect_identical(readLines(file.path(paste0(out, "_prev"), "kept.txt")), "earlier")
    expect_true(file.exists(file.path(out, "now.txt")))
    expect_length(list.files(root), 2L)
})

test_that("S7 a full disk is not used for a private folder", {
    skip_on_os("windows")
    held <- workflowPrivateScratch()
    skip_if(is.null(held), "no /var/tmp")
    testthat::local_mocked_bindings(workflowScratchWritable = function(folder, bytes = 0) FALSE)
    parent <- withr::local_tempdir()
    expect_null(workflowNewScratchFolder(parent))
    expect_length(list.files(parent, all.files = TRUE, no.. = TRUE), 0L)
    expect_null(workflowPrivateScratch())
})

test_that("S8 a held folder's lock file is refreshed, and made again where a cleaner deleted it", {
    skip_on_os("windows")
    held <- workflowPrivateScratch()
    skip_if(is.null(held), "no /var/tmp")
    lock <- file.path(held, ".owner.lock")
    Sys.setFileTime(lock, Sys.time() - 86400)
    workflowPrivateScratch()
    expect_lt(as.numeric(difftime(Sys.time(), file.mtime(lock), units = "secs")), 60)
    unlink(lock)
    workflowPrivateScratch()
    expect_true(file.exists(lock))
    # Another process cannot take it, so a sweep leaves the folder.
    other <- processx::run(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e",
        "cat(is.null(filelock::lock(commandArgs(TRUE)[[1]], timeout = 0)))", lock),
        env = c("current", R_LIBS = paste(.libPaths(), collapse = ":")))
    expect_identical(other$stdout, "TRUE")
})

test_that("S9 createOutputDir() with a trailing slash puts the backup beside the folder", {
    root <- withr::local_tempdir()
    out <- file.path(root, "res")
    dir.create(out)
    writeLines("current", file.path(out, "now.txt"))
    createOutputDir(paste0(out, "/"), no_backup = FALSE)
    expect_true(file.exists(file.path(paste0(out, "_prev"), "now.txt")))
    expect_length(list.files(out), 0L)
})

test_that("S10 the folder a unit was given is the one asked for again, however full the disk is by then", {
    skip_on_os("windows")
    skip_if(is.null(workflowPrivateScratch()), "no /var/tmp")
    config <- list(root = withr::local_tempdir())
    request <- file.path(withr::local_tempdir(), "a project", "request")
    full <- FALSE
    testthat::local_mocked_bindings(workflowScratchWritable = function(folder, bytes = 0) !full)
    private <- createWorkflowUnitScratch(config, request, "worker")
    full <- TRUE
    expect_identical(workflowUnitScratch(config, request, "worker"), private)
    expect_error(createWorkflowUnitScratch(config, request, "worker"), class = "workflow_execution_unsupported")
    fallback <- createWorkflowUnitScratch(config, request, "monitor")
    withr::defer(unlink(c(private, fallback), recursive = TRUE))
    full <- FALSE
    expect_identical(workflowUnitScratch(config, request, "monitor"), fallback)
})

processTestSpacedFolders <- c(plain = "Analyse-data", space = "Analyse data", two = "Analyse  my data",
    accent = "Analyse donn\u00e9es \u00e9")

test_that("S2 a real step on a plain worker gives the same values in a project folder with spaces", {
    skip_on_cran()
    root <- withr::local_tempdir()
    processTestRuntime(root)
    values <- list()
    for (label in names(processTestSpacedFolders)) {
        parent <- file.path(root, processTestSpacedFolders[[label]])
        dir.create(parent)
        # The application's run folder has the same spaces as the project.
        application <- processTestManagedApplication(parent)
        manager <- processTestProject(parent, "project")
        owner <- newWorkflowExecutionController(manager, application)
        runWorkflowAction("precursor_rollup", list(state = getDIAStateReference(manager)), list(), owner)
        paths <- owner$job$paths
        scratch <- workflowUnitScratch(application$config, paths$request_dir, "worker")
        done <- processTestAction(owner)
        log <- list.files(application$config$root, pattern = "[.]log$", full.names = TRUE)
        expect_identical(done$status, "complete",
            info = paste(c(label, done$error, unlist(lapply(log, readLines, warn = FALSE))), collapse = "\n"))
        expect_false(dir.exists(scratch), info = label)
        expect_false(dir.exists(file.path(paths$request_dir, "worker-scratch")), info = label)
        if (identical(done$status, "complete"))
            values[[label]] <- digest::digest(manager$getState()@peptide_data, algo = "sha256")
        closeWorkflowExecutionController(owner)
        closeDIAStateAdapter(manager)
    }
    cat(sprintf("\nUXSPACES %s %s %s\n", Sys.info()[["sysname"]], names(values), unlist(values)), sep = "")
    expect_identical(names(values), names(processTestSpacedFolders))
    expect_length(unique(unlist(values)), 1L)
})

test_that("S3 a failed and a cancelled worker of a project with spaces leave nothing and keep the head", {
    skip_on_cran()
    root <- withr::local_tempdir()
    processTestRuntime(root)
    parent <- file.path(root, "Analyse  my data")
    dir.create(parent)
    application <- processTestManagedApplication(parent)
    manager <- processTestProject(parent, "project")
    withr::defer(closeDIAStateAdapter(manager))
    owner <- newWorkflowExecutionController(manager, application)
    withr::defer(closeWorkflowExecutionController(owner))
    store <- manager$.context$store
    before <- workflowExecutionHead(store)

    processTestFixture(owner, list(mode = "fail"))
    paths <- owner$job$paths
    scratch <- workflowUnitScratch(application$config, paths$request_dir, "worker")
    done <- processTestAction(owner)
    expect_identical(done$status, "worker_failed")
    expect_match(done$error, "intentional bounded worker failure", fixed = TRUE)
    expect_false(dir.exists(scratch))
    expect_identical(workflowExecutionHead(store), before)

    processTestFixture(owner, list(mode = "sleep", seconds = 60))
    paths <- owner$job$paths
    scratch <- workflowUnitScratch(application$config, paths$request_dir, "worker")
    expect_identical(processTestAction(owner, until_started = TRUE)$status, "started")
    expect_true(dir.exists(scratch))
    worker <- readRDS(file.path(paths$request_dir, "worker-started.rds"))$pid
    cancelWorkflowAction(owner, "reverted")
    expect_true(processTestGone(worker))
    expect_false(dir.exists(scratch))
    expect_identical(workflowExecutionHead(store), before)

    # The session ends while a step runs.
    processTestFixture(owner, list(mode = "sleep", seconds = 60))
    scratch <- workflowUnitScratch(application$config, owner$job$paths$request_dir, "worker")
    expect_identical(processTestAction(owner, until_started = TRUE)$status, "started")
    closeWorkflowExecutionController(owner)
    expect_false(dir.exists(scratch))
})
