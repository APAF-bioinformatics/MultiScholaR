# UX capture run (opt-in): one browser lane test file with MULTISCHOLAR_UX_CAPTURE_DIR set, from the package root.
# Usage: Rscript tests/ux-capture/run-ux-capture.R <test file under tests/testthat>
# The capture directory (env MULTISCHOLAR_UX_CAPTURE_DIR, relative to the package root) is the run's uploaded `out`.
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 1L) stop("usage: Rscript run-ux-capture.R <test file>")
capture_dir <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR")
if (!nzchar(capture_dir)) stop("MULTISCHOLAR_UX_CAPTURE_DIR is not set")
dir.create(capture_dir, recursive = TRUE, showWarnings = FALSE)
capture_dir <- normalizePath(capture_dir)
Sys.setenv(MULTISCHOLAR_UX_CAPTURE_DIR = capture_dir)
package <- normalizePath(".")

suppressMessages(pkgload::load_all(package, quiet = TRUE, export_all = TRUE, helpers = TRUE))

# The tabs the DIA routes declare in the UI code (cross-check for the coverage table).
tabs_in <- function(ui) {
  html <- paste(as.character(htmltools::renderTags(ui)$html), collapse = "\n")
  hits <- gregexpr("<ul[^>]*\\bid=\"[^\"]+\"|<a[^>]*data-toggle=\"tab\"[^>]*data-value=\"[^\"]*\"", html)[[1L]]
  if (identical(hits[[1L]], -1L)) return(list())
  tokens <- regmatches(html, list(hits))[[1L]]
  current <- NA_character_
  out <- list()
  for (token in tokens) {
    if (startsWith(token, "<ul")) {
      current <- sub(".*\\bid=\"([^\"]+)\".*", "\\1", token)
    } else {
      out[[length(out) + 1L]] <- list(tabset = current, value = sub(".*data-value=\"([^\"]*)\".*", "\\1", token))
    }
  }
  out
}
static <- list(
  shell = tryCatch(tabs_in(mod_proteomics_ui("proteomics_workflow")), error = function(e) conditionMessage(e)),
  qc_peptide_DIA = tryCatch(vapply(getProtQcPeptideModuleSpecs("DIA"), function(s) s$title, ""), error = function(e) conditionMessage(e)),
  qc_peptide_DIA_LIMPA = tryCatch(vapply(getProtQcPeptideModuleSpecs("DIA_LIMPA"), function(s) s$title, ""), error = function(e) conditionMessage(e)),
  qc_protein_DIA = tryCatch(vapply(getProtQcProteinModuleSpecs("DIA"), function(s) s$title, ""), error = function(e) conditionMessage(e)),
  qc_protein_DIA_LIMPA = tryCatch(vapply(getProtQcProteinModuleSpecs("DIA_LIMPA"), function(s) s$title, ""), error = function(e) conditionMessage(e))
)
jsonlite::write_json(static, file.path(capture_dir, "static_tabs.json"), auto_unbox = TRUE, pretty = TRUE)

path <- file.path(package, "tests", "testthat", arguments[[1L]])
result <- testthat::test_file(path, reporter = "summary", stop_on_failure = FALSE)
df <- as.data.frame(result)
cat(sprintf("\nUX-CAPTURE %s: passed %d failed %d errors %d skipped %d\n", arguments[[1L]], sum(df$passed), sum(df$failed),
  sum(df$error), sum(df$skipped)))
captured <- length(list.files(capture_dir, pattern = "[.]png$", recursive = TRUE))
cat(sprintf("UX-CAPTURE PNG files: %d\n", captured))
if (captured == 0L) quit(save = "no", status = 1L)
