options(chromote.timeout = 90)
library(testthat)
# Audit probe (not for merge): the lane's journey, with the FASTA file it leaves out.

# A parquet report whose q-values are single precision, as DIA-NN stores them, with very small ones among them: the
# project's own folder is imported and the design saved with nothing changed. The data table's file is left as it is and
# the session opens.
source(testthat::test_path("uxb1-lanes.R"), local = TRUE)

.uxg_parquet <- function(lane) {
  table <- utils::read.delim(e2e_lane_seed_path(lane), check.names = FALSE, quote = "")
  single <- function(x) readBin(writeBin(as.double(x), raw(), size = 4), "double", length(x), size = 4)
  for (name in names(table)[vapply(table, is.double, logical(1))]) {
    value <- table[[name]]
    if (grepl("Q.Value", name, fixed = TRUE)) {
      value <- value / 100
      value[1:2] <- c(1.66533e-16, 3.45e-23)
    }
    table[[name]] <- single(value)
  }
  path <- file.path(tempdir(), "report.parquet")
  arrow::write_parquet(table, path)
  path
}

test_that("UXB1 prot_dia: a parquet report's unchanged design save leaves the data table and the session opens", {
  skip_if_not_installed("arrow")
  project <- .uxb_project("prot_dia", "n10")
  project$upload <- function(app, lane) {
    path <- .uxg_parquet(lane)
    e2e_upload_file(app$driver, e2e_input_id("proteomics", "import", "search_results_standard"), path)
    Sys.sleep(5)
    e2e_wait_for_idle(app$driver, timeout = 120000L)
    up <- e2e_upload_lane_inputs; environment(up) <- list2env(list(e2e_lane_seed_path = function(...) path), parent = environment(up)); up(app$driver, lane)
    e2e_set_input(app$driver, e2e_input_id("proteomics", "import", "format_override"), lane$import_tool)
    Sys.sleep(5)
    e2e_wait_for_idle(app$driver, timeout = 120000L)
  }
  .uxb_session(project, function(app) {
    .uxb_prepare(project, app)
    .uxb_summary(project, app)
  })
  .uxb_session(project, function(app) {
    file <- file.path(app$source_dir, "data_cln.tab")
    before <- list(unname(tools::md5sum(file)), file.mtime(file))
    written <- readLines(file)
    cat("UXB1", app$label, "lines with the small q-values:", sum(grepl("e-23", written, fixed = TRUE)),
      sum(grepl("e-16", written, fixed = TRUE)), "\n")
    expect_true(any(grepl("e-23", written, fixed = TRUE)))
    .uxd_tab(app)
    .uxd_import(app, app$source_dir)
    .uxb_save(app, .uxb_first)
    after <- list(unname(tools::md5sum(file)), file.mtime(file))
    cat("UXB1", app$label, "data table unchanged by the save:", identical(before, after), "| lines differing:",
      sum(written != readLines(file)), "\n")
    expect_identical(after, before)
    said <- .uxb_load(app)
    expect_match(said, "Session loaded successfully", fixed = TRUE)
  })
})
