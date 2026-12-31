library(testthat)

# A project whose last run in v0.9.2 was "~ 0 + group + replicates": this version shows those results with the sentence
# that replicates were used as a measurement, on the analysis page and in the report; after a new run it is gone.
source(testthat::test_path("uxb1-lanes.R"), local = TRUE)
Sys.setenv(UXB1_VERSION = tempfile("uxb1-version"))

.uxi_words <- "used as a measurement"
.uxi_page <- function(app) .uxr_js(app, paste0("Array.from(document.querySelectorAll('.da-fitted-as-numbers'))",
  ".map(function(e){return e.innerText;}).join(' | ')"))

.uxi_report <- function(project, app) {
  report <- e2e_run_prot_summary_report
  environment(report) <- list2env(list(e2e_seed_report_template = function(...) invisible(NULL)),
    parent = environment(report))
  .uxb_summary(project, app)
  report(app$driver, lane = read_e2e_manifest()[[project$lane_id]],
    project_base_dir = e2e_project_base_dir(project$root, "uxb"), experiment_label = "uxb",
    case_id = paste0(project$name, "-report"), description = "earlier results", timeout = 600000L)
  found <- list.files(file.path(e2e_project_base_dir(project$root, "uxb"), "results_summary"), "[.]docx$",
    full.names = TRUE, recursive = TRUE)
  found <- found[order(file.mtime(found), decreasing = TRUE)]
  found <- found[!duplicated(basename(found))]
  stats::setNames(vapply(found, function(file) {
    text <- officer::docx_summary(officer::read_docx(file))$text
    any(grepl(.uxi_words, text, fixed = TRUE))
  }, logical(1)), basename(found))
}

# Without the lanes there is no test to make: say so, so that an empty run is not read as a pass.
if (!nzchar(Sys.getenv("UXB1_LANES"))) test_that("UXB1: v0.9.2 results with replicates as a measurement", {
  skip("needs UXB1_LANES and UXB1_OLD_LIB")
})

for (lane_id in strsplit(Sys.getenv("UXB1_LANES"), ",", fixed = TRUE)[[1L]]) local({
  lane_id <- lane_id
  test_that(sprintf("UXB1 %s: results of v0.9.2 with replicates as a measurement say so", lane_id), {
    skip_if(!nzchar(Sys.getenv("UXB1_OLD_LIB")), "no earlier version installed")
    testthat::skip_if_not_installed("officer")
    project <- .uxb_project(lane_id, "i-numbers", old = Sys.getenv("UXB1_OLD_LIB"))
    file.create(Sys.getenv("UXB1_VERSION"))
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      .uxb_summary(project, app)
    }, old = TRUE)
    version <- readLines(Sys.getenv("UXB1_VERSION"))
    cat("UXB1", lane_id, "old app was", version, "\n")
    expect_true(any(grepl("^0[.]9[.]2.*has this change: FALSE", version)))
    .uxb_session(project, function(app) {
      said <- .uxb_load(app)
      expect_match(said, "Session loaded successfully", fixed = TRUE)
      expect_identical(.uxr_box(app), .uxb_first)
      .uxr_go_da(app)
      Sys.sleep(5)
      e2e_wait_for_idle(app$driver, timeout = 240000L)
      page <- e2e_read_until(function() .uxi_page(app), .uxi_words)
      cat("UXB1", app$label, "page says with the old results:", page, "\n")
      expect_match(page, .uxi_words, fixed = TRUE)
      reports <- .uxi_report(project, app)
      cat("UXB1", app$label, "reports that say it:", paste(names(reports), reports, sep = "=", collapse = " "), "\n")
      expect_true(length(reports) >= 2L && all(reports))
      before <- project$results[[.uxb_first]]
      .uxb_run(project, app, .uxb_first)
      .uxr_go_da(app)
      Sys.sleep(5)
      page <- .uxi_page(app)
      cat("UXB1", app$label, "page says after a new run:", page, "\n")
      expect_false(grepl(.uxi_words, page, fixed = TRUE))
      cat("UXB1", app$label, "new values differ from v0.9.2's:",
        !isTRUE(all.equal(project$results[[.uxb_first]], before, check.attributes = FALSE)), "\n")
    })
  })
})
