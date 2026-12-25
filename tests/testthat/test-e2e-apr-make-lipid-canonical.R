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
  owd <- setwd(dirname(app$base)); on.exit(setwd(owd)); utils::tar(file.path(out, "project.tar.gz"), basename(app$base), compression = "gzip", tar = "internal")
  expect_true(file.exists(file.path(out, "project.tar.gz")))
})
.apr_make("lipid_canonical")
