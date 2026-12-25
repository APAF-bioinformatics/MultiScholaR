# Audit tooling, never merged. Each mutant lets one press through (its refusal line removed) and runs the lane's refusal
# test on it in a new process; "none" is the unchanged code.
dir.create("tools/audit-nr/out-mutants", recursive = TRUE, showWarnings = FALSE)
refusal <- "workflowPressRefused\\("
M <- list(
  none = NULL,
  apply_filter = list("R/mod_omic_qc_tabs.R", 'workflowPressRefused(session, own = "intensity_filter")', 1L),
  finalize_button = list("R/mod_omic_qc_tabs.R", "input$finalize_qc, {", 1L, after = TRUE),
  finalize_anyway = list("R/mod_omic_qc_tabs.R", "input$finalize_without_filter, {", 1L, after = TRUE),
  finalize_run = list("R/mod_omic_qc_tabs.R", "runOmicQcFinalize <- function", 1L, after = TRUE),
  remove_samples = list("R/mod_omic_qc_samples.R", 'workflowPressRefused(session, own = "remove_samples")', 1L),
  rna_filter = list("R/mod_trx_qc_filter.R", 'workflowPressRefused(session, own = "expression_filter")', 1L),
  revert = list("R/mod_omic_qc.R", "if (workflowPressRefused()) return(invisible(NULL))", 1L),
  save_design = list("R/mod_omic_design_builder.R", "input$save_results, {", 1L, after = TRUE),
  save_design_answer = list("R/mod_omic_design_builder.R", "answer <- function(keep) {", 1L, after = TRUE),
  resolve_duplicates = list("R/mod_omic_qc_tabs.R", 'workflowPressRefused(session, own = "duplicate")', 1L),
  run_normalization = list("R/mod_omic_norm.R", "input$run_normalization, if (workflowPressRefused())", 1L, sub = c("if (workflowPressRefused())", "if (FALSE)")),
  run_without_standards = list("R/mod_omic_norm.R", "input$run_without_standards, {", 1L, after = TRUE),
  rollup_anyway = list("R/mod_prot_qc_peptide_rollup.R", "input$rollup_without_qvalue, {", 1L, after = TRUE),
  protein_peptide_anyway = list("R/mod_prot_qc_peptide_protein.R", "input$protein_peptide_without_qvalue, {", 1L, after = TRUE)
)
rows <- list()
for (name in names(M)) {
  m <- M[[name]]
  if (!is.null(m)) {
    old <- readLines(m[[1L]], warn = FALSE)
    at <- grep(m[[2L]], old, fixed = TRUE)
    stopifnot(length(at) == 1L)
    new <- old
    if (isTRUE(m$after)) { # the first refusal after the handler's start
      hit <- grep(refusal, old)
      at <- hit[hit > at][[1L]]
    }
    new[at] <- if (is.null(m$sub)) sub("if \\(workflowPressRefused\\(.*\\)\\) return\\(invisible\\((NULL|FALSE)\\)\\)", "NULL", old[at]) else
      sub(m$sub[[1L]], m$sub[[2L]], old[at], fixed = TRUE)
    stopifnot(!identical(new, old))
    cat("AUDM", name, m[[1L]], at, "|", trimws(old[at]), "->", trimws(new[at]), "\n")
    writeLines(new, m[[1L]])
  }
  log <- file.path("tools/audit-nr/out-mutants", paste0(name, ".log"))
  code <- paste("options(warn = 1); pkgload::load_all('.', export_all = TRUE, helpers = TRUE, quiet = TRUE);",
    "r <- as.data.frame(testthat::test_file('tests/testthat/test-ux-normrefuse-press-refused.R', reporter = 'summary', stop_on_failure = FALSE));",
    "for (i in seq_len(nrow(r))) if (r$failed[i] > 0 || r$error[i]) cat('AUDF', r$failed[i], r$error[i], r$test[i], '\\n');",
    "cat('AUDR', sum(r$nb), sum(r$failed), sum(r$error), sum(r$skipped), '\\n')")
  status <- system2("timeout", c("900", file.path(R.home("bin"), "Rscript"), "--vanilla", "-e", shQuote(code)), stdout = log, stderr = log)
  if (!is.null(m)) writeLines(old, m[[1L]])
  text <- readLines(log, warn = FALSE)
  cat("AUDM", name, "exit", status, grep("^AUDR", text, value = TRUE), "\n")
  cat(paste("   ", name, grep("^AUDF", text, value = TRUE)), sep = "\n")
}
