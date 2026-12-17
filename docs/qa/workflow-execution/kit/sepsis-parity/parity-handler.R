# Sepsis parity (post hoc, descriptive): the fixed-code condition handler (plan 8.2, 8.3).
# Only a code of PH_CODES is ever printed. The text, call and traceback of an error, a warning or a message go only to the local
# condition log (default parity-conditions.log in the working folder), which is never shared and is deleted at session end.
# Base R only.

PH_CODES <- c(
    E01 = "self-test failed or not passed",
    E02 = "output guard refused the table",
    E03 = "input or script hash differs from its pin",
    E04 = "an input is missing, unreadable or not in the expected shape",
    E05 = "application DA record does not match the frozen model (formula, residual df, contrast, status)",
    E06 = "orientation or scale check of a public source failed or had too few features",
    E07 = "re-read of the written file failed",
    E08 = "regenerated DA table differs from the run record",
    E09 = "unknown option or mode",
    E99 = "unexpected condition")

ph_env <- new.env()
ph_env$log <- NULL
ph_env$warnings <- 0L
ph_env$messages <- 0L

ph_set_log <- function(path) { ph_env$log <- path; invisible(path) }

#' A condition that carries only its code as message.
ph_error <- function(code) {
    if (!code %in% names(PH_CODES)) code <- "E99"
    structure(class = c(paste0("parity_", code), "parity_error", "error", "condition"),
        list(message = code, call = NULL, code = code))
}
ph_stop <- function(code) stop(ph_error(code))

ph_log_line <- function(kind, cond, trace = NULL) {
    if (is.null(ph_env$log)) return(invisible(NULL))
    text <- tryCatch(paste(conditionMessage(cond), collapse = " "), error = function(e) "<unreadable>")
    call <- tryCatch(paste(deparse(conditionCall(cond), nlines = 1L), collapse = " "), error = function(e) "<no call>")
    lines <- c(sprintf("[%s] %s | call: %s", kind, text, call), trace)
    cat(lines, file = ph_env$log, append = TRUE, sep = "\n")
    invisible(NULL)
}

ph_code_of <- function(e) if (inherits(e, "parity_error")) e$code else "E99"

#' Run fn(); every condition is replaced. Returns list(ok, code, value). Nothing is printed here.
ph_run <- function(fn) {
    failed <- NULL
    value <- tryCatch(
        withCallingHandlers(fn(),
            message = function(m) {
                ph_env$messages <- ph_env$messages + 1L
                ph_log_line("message", m)
                invokeRestart("muffleMessage")
            },
            warning = function(w) {
                ph_env$warnings <- ph_env$warnings + 1L
                ph_log_line("warning", w)
                invokeRestart("muffleWarning")
            },
            error = function(e) {
                calls <- tryCatch(vapply(sys.calls(), function(cl) paste(deparse(cl, nlines = 1L), collapse = " "), ""), error = function(x) character())
                ph_log_line("error", e, c("traceback:", calls))
            }),
        error = function(e) { failed <<- ph_code_of(e); NULL })
    if (!is.null(failed)) list(ok = FALSE, code = failed, value = NULL) else list(ok = TRUE, code = "", value = value)
}

#' The only console text for a failure.
ph_print_failure <- function(code) cat("CODE ", code, "\n", sep = "")

#' Top level: run fn() under the handler; on failure print the code and quit with status 1.
ph_main <- function(fn) {
    res <- ph_run(fn)
    if (!res$ok) { ph_print_failure(res$code); quit(save = "no", status = 1L) }
    invisible(res$value)
}
