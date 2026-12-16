# KIT-440 (VAL-1014), the instrument of the timing check: the verdict and the lifecycle check of packaging/verify/blas-timing.R
# (top-level base-R definitions, extracted by name: the script reads the command line and runs, so it is never sourced), and the
# protocol pinned in the driver (packaging/linux/build.sh, phase timing), the script and the workflow input. The thresholds
# and workloads were fixed in the ticket before any run and do not change after one. packaging/ and .github/ are not in the
# built package (.Rbuildignore), hence the skips. On the base commit the script does not exist: every block fails.

timingScript <- testthat::test_path("..", "..", "packaging", "verify", "blas-timing.R")

timingFunctions <- function() {
    testthat::skip_if_not(file.exists(timingScript), "packaging/ is not part of the built package")
    expressions <- as.list(parse(timingScript, keep.source = FALSE))
    env <- new.env(parent = baseenv())
    for (name in c("k440ReadResults", "k440Verdict", "k440Lifecycle")) {
        found <- Filter(function(e) is.call(e) && identical(e[[1L]], as.name("<-")) && identical(e[[2L]], as.name(name)), expressions)
        if (length(found) == 1L) assign(name, eval(found[[1L]][[3L]], envir = env), envir = env)
    }
    env
}

workloads <- c("W1", "W2", "W3", "W4_crossprod", "W4_solve", "W4_svd")
base_seconds <- c(W1 = 150, W2 = 10, W3 = 12, W4_crossprod = 4, W4_solve = 2, W4_svd = 3)

# The rows of a counted run: seconds = base x factor of the arm; `change` edits the table before it is returned.
plannedRun <- function(factor = c(R = 1.2, O1 = 1, O4 = 0.5), change = function(rows) rows) {
    rows <- do.call(rbind, lapply(c("R", "O1", "O4"), function(arm) do.call(rbind, lapply(1:3, function(repeat_no) {
        data.frame(arm = arm, repeat_no = repeat_no, mode = "full", workload = workloads, seconds = unname(base_seconds[workloads]) * factor[[arm]],
            calls = 1L, status = "ok", note = "", stringsAsFactors = FALSE)
    }))))
    change(rows)
}

setSeconds <- function(rows, arm, workload, seconds) {
    rows$seconds[rows$arm == arm & rows$workload == workload] <- seconds
    rows
}

test_that("KIT-440: the verdict function exists and carries the thresholds fixed before the run", {
    fns <- timingFunctions()
    expect_true(is.function(fns$k440Verdict))
    if (!is.function(fns$k440Verdict)) return(invisible())
    expect_identical(formals(fns$k440Verdict)$ratio_limit, 1.5)
    expect_identical(formals(fns$k440Verdict)$deadline, 270)
    expect_identical(formals(fns$k440Verdict)$repeats, 3L)
})

test_that("KIT-440: a run inside every threshold passes; W4 and the O4 arm are reported and do not decide", {
    fns <- timingFunctions()
    expect_true(is.function(fns$k440Verdict))
    if (!is.function(fns$k440Verdict)) return(invisible())
    pass <- fns$k440Verdict(plannedRun())
    expect_identical(pass$verdict, "PASS")
    expect_length(pass$reasons, 0L)
    # W4 ten times slower on R, and R slower than O4: reported only
    wild <- plannedRun(change = function(rows) {
        rows$seconds[rows$arm == "R" & startsWith(rows$workload, "W4")] <- 400
        rows$seconds[rows$arm == "O4"] <- 0.01
        rows
    })
    expect_identical(fns$k440Verdict(wild)$verdict, "PASS")
    # exactly the limit is inside it
    exact <- plannedRun(factor = c(R = 1.5, O1 = 1, O4 = 1))
    expect_identical(fns$k440Verdict(exact)$verdict, "PASS")
})

test_that("KIT-440: (i) a median of R above 1.5 times the median of O1 on W1, W2 or W3 fails, naming the workload", {
    fns <- timingFunctions()
    expect_true(is.function(fns$k440Verdict))
    if (!is.function(fns$k440Verdict)) return(invisible())
    for (w in c("W1", "W2", "W3")) {
        slow <- plannedRun(factor = c(R = 1, O1 = 1, O4 = 1), change = function(rows) setSeconds(rows, "R", w, base_seconds[[w]] * 1.6))
        outcome <- fns$k440Verdict(slow)
        expect_identical(outcome$verdict, "FAIL", info = w)
        expect_true(any(grepl(sprintf("^\\(i\\) %s:", w), outcome$reasons)), info = w)
    }
    # one slow repeat among three does not move the median
    one <- plannedRun(factor = c(R = 1, O1 = 1, O4 = 1), change = function(rows) {
        rows$seconds[rows$arm == "R" & rows$workload == "W2" & rows$repeat_no == 2L] <- 1000
        rows
    })
    expect_identical(fns$k440Verdict(one)$verdict, "PASS")
})

test_that("KIT-440: (ii) W1 on R at most 270 s, the median and every repeat", {
    fns <- timingFunctions()
    expect_true(is.function(fns$k440Verdict))
    if (!is.function(fns$k440Verdict)) return(invisible())
    # O1 as slow as R, so (i) cannot be what fails
    base <- plannedRun(factor = c(R = 1, O1 = 1, O4 = 1))
    inside <- base
    inside$seconds[inside$workload == "W1"] <- 270
    expect_identical(fns$k440Verdict(inside)$verdict, "PASS")
    for (seconds in list(c(260, 265, 275), c(280, 281, 282))) {
        rows <- base
        rows$seconds[rows$workload == "W1"] <- 265
        rows$seconds[rows$arm == "R" & rows$workload == "W1"] <- seconds
        outcome <- fns$k440Verdict(rows)
        expect_identical(outcome$verdict, "FAIL", info = paste(seconds, collapse = " "))
        expect_true(any(grepl("^\\(ii\\) W1 on R", outcome$reasons)), info = paste(seconds, collapse = " "))
    }
})

test_that("KIT-440: (iii) a timeout or an error in any arm fails; missing rows with none are incomplete, not a result", {
    fns <- timingFunctions()
    expect_true(is.function(fns$k440Verdict))
    if (!is.function(fns$k440Verdict)) return(invisible())
    # the sequence ends at the first timeout: the later rows do not exist
    stopped <- plannedRun(change = function(rows) {
        rows <- rows[!(rows$arm == "O4" & rows$repeat_no >= 2L), , drop = FALSE]
        rows$status[rows$arm == "O4" & rows$repeat_no == 1L & rows$workload == "W2"] <- "timeout"
        rows
    })
    outcome <- fns$k440Verdict(stopped)
    expect_identical(outcome$verdict, "FAIL")
    expect_true(any(grepl("^\\(iii\\) arm O4 workload W2 repeat 1: timeout", outcome$reasons)))
    errored <- plannedRun(change = function(rows) {
        rows$status[rows$arm == "O1" & rows$workload == "W3" & rows$repeat_no == 3L] <- "error"
        rows$note[rows$arm == "O1" & rows$workload == "W3" & rows$repeat_no == 3L] <- "boom"
        rows
    })
    expect_identical(fns$k440Verdict(errored)$verdict, "FAIL")
    # a process that never reported its rows, with no timeout or error row: no verdict
    missing <- plannedRun(change = function(rows) rows[!(rows$arm == "O1" & rows$repeat_no == 3L), , drop = FALSE])
    expect_identical(fns$k440Verdict(missing)$verdict, "INCOMPLETE")
    expect_identical(fns$k440Verdict(plannedRun()[0L, ])$verdict, "INCOMPLETE")
    # tiny and forced rows never count in the counted verdict
    tiny <- plannedRun(change = function(rows) { rows$mode <- "tiny"; rows })
    expect_identical(fns$k440Verdict(tiny)$verdict, "INCOMPLETE")
})

test_that("KIT-440: the lifecycle check needs every tiny row ok on every arm and the forced time limit recorded as a timeout", {
    fns <- timingFunctions()
    expect_true(is.function(fns$k440Lifecycle))
    if (!is.function(fns$k440Lifecycle)) return(invisible())
    tiny <- plannedRun(change = function(rows) { rows <- rows[rows$repeat_no == 1L, , drop = FALSE]; rows$mode <- "tiny"; rows })
    forced <- data.frame(arm = "R", repeat_no = 1L, mode = "forcefail", workload = "W3", seconds = 0.01, calls = 0L, status = "timeout",
        note = "reached elapsed time limit", stringsAsFactors = FALSE)
    expect_true(isTRUE(fns$k440Lifecycle(rbind(tiny, forced))))
    expect_false(isTRUE(fns$k440Lifecycle(tiny)))
    expect_false(isTRUE(fns$k440Lifecycle(rbind(tiny, transform(forced, status = "ok")))))
    broken <- tiny
    broken$status[broken$arm == "O1" & broken$workload == "W1"] <- "error"
    expect_false(isTRUE(fns$k440Lifecycle(rbind(broken, forced))))
    expect_false(isTRUE(fns$k440Lifecycle(rbind(tiny[tiny$arm != "O4", , drop = FALSE], forced))))
})

test_that("KIT-440: the log lines are read back as rows", {
    fns <- timingFunctions()
    expect_true(is.function(fns$k440ReadResults))
    if (!is.function(fns$k440ReadResults)) return(invisible())
    lines <- c("some other line", "K440 LIBS arm=R repeat=1 mode=full", "K440 RESULT\tO1\t2\tfull\tW2\t12.500\t1\tok\tsha256:abc",
        "K440 RESULT\tR\t3\tfull\tW3\t40.250\t4\ttimeout\treached elapsed time limit", "K440 DONE arm=R repeat=3 mode=full")
    rows <- fns$k440ReadResults(lines)
    expect_identical(nrow(rows), 2L)
    expect_identical(rows$arm, c("O1", "R"))
    expect_identical(rows$repeat_no, c(2L, 3L))
    expect_identical(rows$seconds, c(12.5, 40.25))
    expect_identical(rows$calls, c(1L, 4L))
    expect_identical(rows$status, c("ok", "timeout"))
    expect_identical(nrow(fns$k440ReadResults("nothing here")), 0L)
})

test_that("KIT-440: the protocol is pinned in the script, the driver and the workflow", {
    testthat::skip_if_not(file.exists(timingScript), "packaging/ is not part of the built package")
    script <- paste(readLines(timingScript, warn = FALSE), collapse = "\n")
    # the workloads and their sizes, limits and calls
    for (text in c("W1 = c(17361L, 24L), W2 = c(300L, 8000L), W3 = c(10000L, 40L), W4 = c(2000L, 1500L, 1000L)",
        "internal(\"imputeNipalsMatrix\")(x, ncomp = 5L)", "MultiScholaR::runTestsContrastsMetabDA(", "requested = TRUE",
        "limit = 540", "limit = 300", "limit = 120, seconds = 10", "set.seed(440201L)", "set.seed(440301L)", "round(0.15 * samples * features)")) {
        expect_true(grepl(text, script, fixed = TRUE), info = text)
    }
    build <- readLines(testthat::test_path("..", "..", "packaging", "linux", "build.sh"), warn = FALSE)
    start <- which(build == "timing)")
    expect_length(start, 1L)
    driver <- if (length(start) == 1L) paste(build[start:min(length(build), start + 80L)], collapse = "\n") else ""
    # the three thread variables: all 1 for R and O1, all unset for O4; the O-arm library directory; the rotated order
    for (text in c("env -u OMP_NUM_THREADS -u OPENBLAS_NUM_THREADS -u MKL_NUM_THREADS", "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1",
        "dir=openblas-pthread", 'order=("R O1 O4" "O1 O4 R" "O4 R O1")', "for rep in 1 2 3")) {
        expect_true(grepl(text, driver, fixed = TRUE), info = text)
    }
    workflow <- paste(readLines(testthat::test_path("..", "..", ".github", "workflows", "distributable.yml"), warn = FALSE), collapse = "\n")
    for (text in c("k440_blas_timing:", "options: [\"off\", lifecycle, counted]", "k440_blas_timing needs a dispatch with stage library and platform linux",
        "if: ${{ needs.plan.outputs.k440_mode != 'off' }}", "timeout-minutes: 90")) {
        expect_true(grepl(text, workflow, fixed = TRUE), info = text)
    }
})
