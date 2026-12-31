# Owner decision, 29 Dec 2026 (S-19): a comparison that uses a group of one sample is not tested; every other comparison
# still gets its files. Driven through the tabs.

#' The transcriptomics corpus with the two runs of one Sera sample moved to a group of their own, `Extra`.
ux3_trx_one_sample_dir <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  corpus <- module_ci_trx_corpus()
  file.copy(file.path(corpus, "counts.tsv"), file.path(dir, "counts.tsv"))
  design <- utils::read.delim(file.path(corpus, "design_matrix.tab"), stringsAsFactors = FALSE)
  design$group[design$group == "Sera" & design$replicates == 3] <- "Extra"
  utils::write.table(design, file.path(dir, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
  dir
}

module_ci_trx_summary_steps_ux3 <- function(session, output, out) {
  session$setInputs(`summary-experiment_label` = "kit097", `summary-description` = "one sample group")
  for (button in c("save_workflow_args", "copy_to_publication", "generate_report")) {
    do.call(session$setInputs, stats::setNames(list(1L), paste0("summary-", button)))
    session$flushReact()
  }
}

module_ci_trx_docx_text <- function(path) {
  xml <- utils::unzip(path, "word/document.xml", exdir = tempfile())
  gsub("<[^>]+>", "", paste(readLines(xml, warn = FALSE), collapse = " "))
}

test_that("RNA: a refused comparison leaves the other comparisons' files, integration input, copy and report", {
  testthat::skip_if_not(workflowOwnerCapable())
  contrasts <- c("Extra_vs_RPMI=groupExtra-groupRPMI", "Sera_vs_RPMI=groupSera-groupRPMI")
  fixture <- module_ci_trx_project(ux3_trx_one_sample_dir(), contrasts = contrasts, levels = c("RPMI", "Sera", "Extra"))
  assign("project_dirs", fixture$project_dirs, envir = globalenv())
  withr::defer(if (exists("project_dirs", envir = globalenv())) rm("project_dirs", envir = globalenv()))
  out <- module_ci_trx_tabs_journey(fixture, ruviii = "group", summary = module_ci_trx_summary_steps_ux3)
  expect_identical(out$errors, character())
  shown <- vapply(out$notes, `[[`, "", "message")
  expect_false(any(grepl("subscript|Could not save", shown)), info = paste(shown, collapse = "\n"))
  summary_dir <- fixture$paths$results_summary_dir
  tables <- list.files(summary_dir, recursive = TRUE)
  expect_true(any(grepl("de_results_Sera_vs_RPMI.csv", tables, fixed = TRUE)), info = paste(tables, collapse = "\n"))
  expect_false(any(grepl("Extra_vs_RPMI", tables, fixed = TRUE)))
  expect_true(any(grepl("volcano_plot_Sera_vs_RPMI.png", tables, fixed = TRUE)))
  dir <- file.path(fixture$paths$integration_dir, "transcriptomics")
  manifest <- jsonlite::read_json(file.path(dir, "integration_input.json"), simplifyVector = FALSE)
  expect_true("da_transcriptomics.parquet" %in% names(manifest$files),
    info = paste(jsonlite::toJSON(manifest$differential_analysis, auto_unbox = TRUE)))
  expect_match(paste(jsonlite::toJSON(manifest$differential_analysis, auto_unbox = TRUE)), "Sera_vs_RPMI", fixed = TRUE)
  report <- list.files(summary_dir, pattern = "^transcriptomics_report.*\\.docx$", full.names = TRUE)
  expect_length(report, 1L)
  text <- module_ci_trx_docx_text(report[[1L]])
  expect_match(text, "Extra_vs_RPMI", fixed = TRUE)
  expect_match(text, "has one", fixed = TRUE)
})

test_that("RNA: a comparison naming the pool group is named with the reason, and the other one's files are written", {
  testthat::skip_if_not(workflowOwnerCapable())
  dir <- ux3_trx_one_sample_dir()
  design <- utils::read.delim(file.path(dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  design$group[design$group == "Extra"] <- "Pool"
  design$sample_role <- ifelse(design$group == "Pool", "pooled", "sample")
  utils::write.table(design, file.path(dir, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
  contrasts <- c("Pool_vs_RPMI=groupPool-groupRPMI", "Sera_vs_RPMI=groupSera-groupRPMI")
  fixture <- module_ci_trx_project(dir, contrasts = contrasts, levels = c("RPMI", "Sera", "Pool"))
  assign("project_dirs", fixture$project_dirs, envir = globalenv())
  withr::defer(if (exists("project_dirs", envir = globalenv())) rm("project_dirs", envir = globalenv()))
  out <- module_ci_trx_tabs_journey(fixture, summary = module_ci_trx_summary_steps_ux3)
  expect_identical(out$errors, character())
  shown <- paste(vapply(out$notes, `[[`, "", "message"), collapse = "\n")
  expect_match(shown, "The comparison Pool_vs_RPMI was not tested: group Pool has only pooled, QC, blank or empty samples.",
    fixed = TRUE)
  expect_false(grepl("failed for|subscript|Could not save", shown), info = shown)
  tables <- list.files(fixture$paths$results_summary_dir, recursive = TRUE)
  expect_true(any(grepl("de_results_Sera_vs_RPMI.csv", tables, fixed = TRUE)), info = paste(tables, collapse = "\n"))
  expect_false(any(grepl("Pool_vs_RPMI", tables, fixed = TRUE)))
})
