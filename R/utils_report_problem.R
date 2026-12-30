# P-7 (owner decision, 29 Dec 2026): where a problem is reported. The addresses are in one place, inst/report-problem.json,
# which the desktop window reads too (packaging/electron/main.js). While "email" is empty no text mentions e-mail.

#' @return `list(issues, email)` from inst/report-problem.json.
#' @noRd
reportProblemSettings <- function() {
  jsonlite::fromJSON(system.file("report-problem.json", package = "MultiScholaR", mustWork = TRUE))
}

#' The sentences that lead to the issue page, for every message that asks to report something. DRAFT wording.
#' @param settings `list(issues, email)`.
#' @return One string.
#' @noRd
reportProblemText <- function(settings = reportProblemSettings()) {
  attach <- if (nzchar(Sys.getenv("MSR_BUNDLE"))) {
    "the two newest files in the logs folder, r-*.log and shell-*.log (Help > Open the logs folder)"
  } else {
    "the messages of the R console"
  }
  paste0("To report a problem, open an issue at ", settings$issues, " and attach ", attach,
    ". Logs can hold sample names and file paths, and the issue page is public: anyone can read what you attach.",
    if (nzchar(settings$email)) paste0(" You can also send them by e-mail to ", settings$email, "."))
}
