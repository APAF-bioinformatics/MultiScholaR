library(testthat)
# AUDIT PROBE, never merged: made-up projects written by this version, kept as artifacts.
source(testthat::test_path("apr-helpers.R"), local = TRUE)
.apr_make <- function(lane_id) test_that(paste("APR make", lane_id), {
  skip_if_no_e2e_browser(); if (identical(lane_id, "prot_dia_limpa")) skip_if_not_installed("limpa")
  lane <- read_e2e_manifest()[[lane_id]]; omic <- .apr_omic(lane_id); out <- .apr_out(lane_id)
  app <- .apr_start(paste0("OLD-", lane_id), omic, lane_id)
  .apr_step(app, "import", .apr_data(app, lane)); .apr_step(app, "design", .uxd_design(app, lane))
  .apr_step(app, "batch and formula", { .apr_batch_formula(app); .uxd_save(app) }); .apr_said(app, "after the design")
  cat("APR", app$label, "config.ini:", .apr_ini(app), "files:", paste(list.files(app$source_dir), collapse = ", "), "\n")
  .apr_copy(app, file.path(out, "folder"))
  if (!identical(omic, "transcriptomics")) {
    .apr_step(app, "QC, normalisation, export", .apr_qc_norm(app)); .apr_step(app, "load", .apr_load(app, "old"))
    .apr_step(app, "DA", utils::write.table(.apr_da(app, "old"), file.path(out, "da.tsv"), sep = "\t", row.names = FALSE, quote = FALSE))
  }
  Sys.sleep(3); e2e_stop_driver(app$driver); Sys.sleep(2)
  all <- list.files(app$base, recursive = TRUE, all.files = TRUE); all <- all[!grepl("[.]rmd$", all)]; cat("APR", app$label, "project holds", length(all), "files,", round(sum(file.size(file.path(app$base, all))) / 1e6, 2), "MB; hidden:", length(grep("(^|/)[.]", all)), "\n")
  # plain files, so that each one is scanned before the upload; a leading dot becomes "DOT."
  to <- file.path(out, "project", basename(app$base), gsub("(^|/)[.]", "\\1DOT.", all)); for (d in unique(dirname(to))) dir.create(d, recursive = TRUE, showWarnings = FALSE); ok <- file.copy(file.path(app$base, all), to)
  expect_true(all(ok))
})
.apr_make("lipid_canonical")
