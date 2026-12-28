# KIT-412: the background-task helper. One plain child R process (`processx`) whose end resolves a promise, for an
# `ExtendedTask` (conventions/R-shiny.md: long work leaves the app's process). Start, progress, cancel and collect, and
# nothing more. KIT-361 (STRING) and KIT-418 (Enrichment) reuse it.
#
# Arguments reach the child as `serialize()` bytes on its standard input, never on the command line. That is the
# default. On Windows, a caller that declares its arguments to hold no key has them go through a file in the task's
# private folder instead, which the child removes once read: R 4.6.1 can die at start when its standard input is a pipe
# (`R_is_redirection_tty`). A task whose arguments hold a key must not declare that; its key then reaches no file.
# The child's console output goes to a log file in a private per-task folder, which also holds a one-line progress file
# and the result (an RDS written under a temporary name and renamed when complete). A killed child therefore leaves no
# file the main process reads. The child does not see `STRING_API_KEY`.

#' A second guard behind the caller's declaration: whether the arguments visibly hold a key or another secret. It sees
#' names at any depth that end in `key` or name a token, password or the like, `api_key=` in a string, the value of
#' `STRING_API_KEY`, and objects it cannot look through. It does not see a key under another name, in an unnamed value,
#' an attribute or raw bytes, so it cannot stand in for the declaration.
#' @noRd
backgroundHoldsKey <- function(x) {
    if (is.null(x)) return(FALSE)
    if (any(grepl("key$|api[_.-]?key|token|secret|passw|authori[sz]ation|credential|bearer", names(x),
        ignore.case = TRUE))) return(TRUE)
    if (is.list(x)) return(any(vapply(unclass(x), backgroundHoldsKey, logical(1))))
    if (is.factor(x)) x <- levels(x)
    if (is.character(x)) {
        key <- Sys.getenv("STRING_API_KEY")
        return(any(grepl("api_key=", x, ignore.case = TRUE, useBytes = TRUE)) ||
            (nzchar(key) && any(grepl(key, x, fixed = TRUE, useBytes = TRUE))))
    }
    !(is.atomic(x) && !isS4(x))
}

#' How a background child gets its payload: `"file"` only on Windows, for arguments the caller declares to hold no key
#' and in which `backgroundHoldsKey` sees none; otherwise `"pipe"` (its standard input), a failed check included.
#' @noRd
backgroundPayloadRoute <- function(args, no_key = FALSE, os = .Platform$OS.type) {
    if (!isTRUE(no_key) || !identical(os, "windows")) return("pipe")
    holds <- tryCatch(backgroundHoldsKey(args), error = function(e) TRUE)
    if (isFALSE(holds)) "file" else "pipe"
}

#' `backgroundTaskStart` for a caller whose arguments hold no key. Use it only where every value in them is known.
#' @noRd
backgroundKeylessTaskStart <- function(code, args = list()) backgroundTaskStart(code, args, no_key = TRUE)

#' The R code the child runs (written to the task's private folder). It reads its payload, from the file named after the
#' script or else from standard input, before it loads anything, evaluates the payload's `code` with `args` and `progress` in scope, and writes the outcome.
#' @noRd
backgroundTaskChildScript <- function() {
    c("from <- commandArgs(TRUE)",
      'con <- file(if (length(from)) from else "stdin", "rb")',
      "payload <- unserialize(con)",
      "close(con)",
      "if (length(from)) unlink(from, expand = FALSE)",
      "dir <- payload$dir",
      "progress <- function(current, total) {",
      '    try(writeLines(paste(current, total, sep = "\\t"), file.path(dir, "progress.txt")), silent = TRUE)',
      "    invisible(NULL)",
      "}",
      "scope <- list2env(list(args = payload$args, progress = progress), parent = globalenv())",
      "outcome <- tryCatch(",
      '    list(status = "ok", value = eval(parse(text = payload$code), scope)),',
      '    error = function(e) list(status = "error", message = conditionMessage(e)))',
      'saveRDS(outcome, file.path(dir, "result.tmp"))',
      'file.rename(file.path(dir, "result.tmp"), file.path(dir, "result.rds"))')
}

#' The environment a background child gets: this process's, without `STRING_API_KEY` (KIT-361 puts the key only in
#' the child that needs it, on its standard input), and with this session's library paths. A complete named vector,
#' not `"current"`, because `processx` refuses a vector with an unset element.
#' @return A named character vector.
#' @noRd
backgroundTaskEnvironment <- function() {
    vars <- Sys.getenv()
    values <- as.character(vars)
    names(values) <- names(vars)
    values <- values[nzchar(names(values)) & !startsWith(names(values), "=") & toupper(names(values)) != "STRING_API_KEY"]
    values[["R_LIBS"]] <- paste(.libPaths(), collapse = .Platform$path.sep)
    values
}

#' Start a background task: a plain child R process that evaluates `code` with `args` and `progress` in scope.
#' @param code R code as text (package code, never user input); its value is the task's result.
#' @param args Plain values (no S4 object, environment or reactive); sent on the child's standard input, or see `no_key`.
#' @param no_key `TRUE` only when the caller knows that `args` holds no key or other secret.
#' @param os The operating system family (tests set it).
#' @return A task: a list with the private folder `dir` and the functions `is_alive()`, `progress()` (`list(current, total)` or NULL), `collect()`
#'   (`list(status = "ok", value)`, `"error"`, `"crashed"` or `"cancelled"`), `cancel()` and `cleanup()` (removes
#'   the task's private folder).
#' @noRd
backgroundTaskStart <- function(code, args = list(), no_key = FALSE, os = .Platform$OS.type) {
    dir <- tempfile("msr-task-")
    dir.create(dir, recursive = TRUE, mode = "0700")
    script <- file.path(dir, "child.R")
    writeLines(backgroundTaskChildScript(), script)
    rscript <- file.path(R.home("bin"), if (identical(.Platform$OS.type, "windows")) "Rscript.exe" else "Rscript")
    payload <- serialize(list(code = code, args = args, dir = dir), NULL)
    payloadFile <- if (identical(backgroundPayloadRoute(args, no_key, os), "file")) file.path(dir, "payload.rds")
    removePayload <- function() if (!is.null(payloadFile)) unlink(path.expand(payloadFile), force = TRUE, expand = FALSE)
    process <- tryCatch({
        if (!is.null(payloadFile)) writeBin(payload, payloadFile)
        processx::process$new(rscript, c("--vanilla", script, payloadFile), env = backgroundTaskEnvironment(),
            stdin = if (is.null(payloadFile)) "|", stdout = file.path(dir, "child.log"), stderr = "2>&1",
            cleanup = TRUE, cleanup_tree = TRUE, supervise = TRUE, windows_hide_window = TRUE)
    }, error = function(e) {
        unlink(path.expand(dir), recursive = TRUE, force = TRUE, expand = FALSE)
        stop(e)
    })
    # The payload can exceed a pipe buffer (64 KiB on Linux): write until nothing is left, then close the input.
    if (is.null(payloadFile)) {
        rest <- payload
        tryCatch({
            while (length(rest) > 0L && process$is_alive()) {
                rest <- process$write_input(rest, sep = "")
                if (length(rest) > 0L) Sys.sleep(0.005)
            }
            close(process$get_input_connection())
        }, error = function(e) log_warn(paste("The background task's input could not be written:", conditionMessage(e))))
    }
    # The closures below keep this frame alive for the task's life: free the payload and the arguments now.
    rest <- NULL
    rm(payload, rest, args)
    state <- new.env(parent = emptyenv())
    state$cancelled <- FALSE
    list(
        dir = dir,
        is_alive = function() process$is_alive(),
        progress = function() backgroundTaskReadProgress(dir),
        collect = function() {
            removePayload() # the child removed it once read; this is for a child that never got that far
            if (isTRUE(state$cancelled)) return(list(status = "cancelled"))
            resultFile <- file.path(dir, "result.rds")
            outcome <- if (file.exists(resultFile)) tryCatch(readRDS(resultFile), error = function(e) NULL)
            if (is.null(outcome)) {
                outcome <- list(status = "crashed", message = "the background task ended without a result",
                    exit_status = process$get_exit_status())
            }
            outcome
        },
        cancel = function() {
            state$cancelled <- TRUE
            tryCatch(process$kill_tree(),
                error = function(e) log_warn(paste("The background task could not be stopped:", conditionMessage(e))))
            tryCatch(process$wait(2000),
                error = function(e) log_warn(paste("The stopped background task did not end in time:", conditionMessage(e))))
            removePayload()
            invisible(NULL)
        },
        cleanup = function() {
            unlink(path.expand(dir), recursive = TRUE, force = TRUE, expand = FALSE)
            invisible(NULL)
        }
    )
}

#' The child's last progress record (`current<TAB>total`), or NULL when there is none or it is half written.
#' @noRd
backgroundTaskReadProgress <- function(dir) {
    file <- file.path(dir, "progress.txt")
    if (!file.exists(file)) return(NULL)
    line <- tryCatch(readLines(file, n = 1L, warn = FALSE), error = function(e) character())
    parts <- suppressWarnings(as.numeric(strsplit(line, "\t", fixed = TRUE)[[1L]]))
    if (length(line) != 1L || length(parts) != 2L || anyNA(parts)) return(NULL)
    list(current = parts[[1L]], total = parts[[2L]])
}

#' A promise that resolves, never rejects, with the task's collected outcome when its process has ended; it polls the
#' process on the `later` loop, so it needs the Shiny event loop (or `later::run_now()`).
#' @param task A task (`backgroundTaskStart`).
#' @param interval Seconds between polls.
#' @noRd
backgroundTaskPromise <- function(task, interval = 0.25) {
    promises::promise(function(resolve, reject) {
        session <- shiny::getDefaultReactiveDomain()
        sendDesktopStep(session, task$dir, TRUE)
        poll <- function() {
            if (task$is_alive()) {
                later::later(poll, interval)
            } else {
                sendDesktopStep(session, task$dir, FALSE)
                resolve(tryCatch(task$collect(),
                    error = function(e) list(status = "crashed", message = conditionMessage(e))))
            }
        }
        poll()
    })
}

#' A condition as plain data, to cross a process boundary: an allowlist, never the whole object. It keeps the class
#' vector, the message (passed through `redact`) and the atomic fields; the call, traces, parents, requests and
#' any other object are dropped.
#' @param cnd A condition.
#' @param redact A function applied to the message.
#' @return `list(class, message, fields)`.
#' @noRd
backgroundPlainCondition <- function(cnd, redact = identity) {
    fields <- unclass(cnd)
    fields <- fields[setdiff(names(fields), c("message", "call"))]
    keep <- vapply(fields, function(x) is.atomic(x) && is.null(attributes(x)), logical(1))
    list(class = class(cnd), message = redact(conditionMessage(cnd)), fields = fields[keep])
}

#' The condition a `backgroundPlainCondition` came from, rebuilt with its classes, message and fields.
#' @noRd
backgroundRebuildCondition <- function(plain) {
    structure(c(list(message = plain$message), plain$fields, list(call = NULL)), class = plain$class)
}
