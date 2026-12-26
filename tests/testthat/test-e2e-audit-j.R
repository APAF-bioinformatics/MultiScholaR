library(testthat)
# Independent check, made-up data. Projects of v0.9.2 whose design file writes values otherwise than the session holds
# them: a real change in that file has to be refused with no file changed; the file put back has to open with v0.9.2's
# values. Dates and times: whether v0.9.2 can make such a session at all. Lines starting `UXB1` are what the run found.
source(testthat::test_path("uxb1-lanes.R"), local = TRUE)
for (.aud_call in parse(testthat::test_path("test-e2e-ux-fix2-designio-i-n12.R"))) {
  if (is.call(.aud_call) && identical(.aud_call[[1L]], as.name("<-"))) eval(.aud_call, environment())
}
Sys.setenv(UXB1_VERSION = tempfile("uxb1-version"))
aud_say <- function(...) cat("UXB1 AUDIT", ..., "\n")
aud_column <- function(file, column, value) {
  design <- utils::read.delim(file, colClasses = "character", check.names = FALSE, na.strings = character())
  design[[column]] <- value(if (is.null(design[[column]])) character(nrow(design)) else design[[column]], nrow(design))
  utils::write.table(design, file, sep = "\t", row.names = FALSE, quote = FALSE)
}
aud_kinds <- list(day = c("2026-01-05", "2026-01-06"), taken = c("10:30", "14:15"),
  stamp = c("2026-01-05 10:30", "2026-01-06 14:15"), ratio = c("1:10", "1:20"))
# The real changes made to the file after the session, one at a time.
aud_edits <- list(
  doses = list("factor2: one 1.0 becomes 2.0" = list("factor2", function(x, n) replace(x, which(x == "1.0")[1L], "2.0")),
    "batch: b1 and b2" = list("batch", function(x, n) rep_len(c("b1", "b2"), n)),
    "batch: 1 and 2" = list("batch", function(x, n) rep_len(c("1", "2"), n))),
  covariates = list("smoker: one T becomes F" = list("smoker", function(x, n) replace(x, which(x == "T")[1L], "F")),
    "bmi: one value becomes a word" = list("bmi", function(x, n) replace(x, 1L, "low")),
    "cells: 100000 becomes 100001" = list("cells", function(x, n) replace(x, which(x == "100000")[1L], "100001"))))
for (.kind in names(aud_kinds)) aud_edits[[.kind]] <- local({
  other <- rev(aud_kinds[[.kind]]); column <- .kind
  stats::setNames(list(list(column, function(x, n) replace(x, 1L, other[[1L]]))), paste0(column, ": one value changed"))
})

aud_import_folder <- function(app) {
  .uxd_tab(app)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "show_import_modal"), timeout = 120000L)
  field <- e2e_input_id(app$omic, "design", "import_dir_text")
  e2e_wait_for_js(app$driver, sprintf(paste0("(function(){var e=document.getElementById(%s); return !!(e && ",
    "e.classList.contains('shiny-bound-input') && !document.documentElement.classList.contains('shiny-busy'));})()"),
    jsonlite::toJSON(field, auto_unbox = TRUE)), timeout = 60000L)
  e2e_set_input_and_idle(app$driver, field, app$source_dir, timeout = 60000L)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_import"), timeout = 120000L)
  said <- character()
  for (attempt in 1:90) {
    said <- unique(c(said, .uxr_said(app)))
    if (any(grepl("imported successfully|Error during import|Import failed", said))) break
    Sys.sleep(1)
  }
  aud_say(app$label, "v0.9.2's import says:", substr(paste(said[nzchar(said)], collapse = " || "), 1L, 700L))
  if (any(grepl("Error during import|Import failed", said))) return(FALSE)
  e2e_wait_for_step_status(app$driver, app$omic, "design_matrix", "complete", timeout = 180000L)
  TRUE
}

aud_case <- function(lane_id, case) test_that(paste("UXB1 audit:", lane_id, case), {
  lane <- read_e2e_manifest()[[lane_id]]
  project <- .uxb_project(lane_id, paste0("j-", case), old = Sys.getenv("UXB1_OLD_LIB"))
  file.create(Sys.getenv("UXB1_VERSION"))
  .uxb_session(project, function(app) {
    .uxf_import_data(app, lane)
    if (case == "doses") .uxf_design_doses(app, lane) else .uxd_design(app, lane)
    project$source_dir <- app$source_dir
  }, old = TRUE)
  file <- file.path(project$source_dir, "design_matrix.tab")
  if (case == "covariates") .uxf_covariates(project$source_dir)
  if (case %in% names(aud_kinds)) aud_column(file, case, function(x, n) rep_len(aud_kinds[[case]], n))
  imported <- FALSE
  .uxb_session(project, function(app) {
    .uxf_import_data(app, lane)
    imported <<- aud_import_folder(app)
    if (!imported) return(invisible(NULL))
    .uxr_qc_norm(app, project$lane_id)
    .uxr_go_da(app)
    .uxb_run(project, app, .uxb_last)
    .uxb_summary(project, app)
  }, old = TRUE)
  aud_say(lane_id, case, "old app was", unique(readLines(Sys.getenv("UXB1_VERSION"))))
  aud_say(lane_id, case, "design file:", paste(readLines(file)[1:3], collapse = " // "))
  if (!imported) {
    aud_say(lane_id, case, "NO SESSION: v0.9.2 does not import such a design")
    return(succeed())
  }
  kept <- readBin(file, "raw", file.size(file))
  edits <- aud_edits[[case]]
  for (name in names(edits)) {
    aud_column(file, edits[[name]][[1L]], edits[[name]][[2L]])
    .uxb_session(project, function(app) {
      before <- .uxf_folder(project)
      said <- .uxb_load(app)
      after <- .uxf_folder(project)
      refused <- grepl("differs from the session's design", said, fixed = TRUE)
      named <- grepl(paste0("'", edits[[name]][[1L]], "'"), said, fixed = TRUE)
      aud_say(lane_id, case, "| changed", name, "| REFUSED:", refused, "| column named:", named, "| files unchanged:",
        identical(before, after), "of", length(before))
      expect_true(refused)
      expect_identical(before, after)
    })
    writeBin(kept, file)
  }
  .uxb_session(project, function(app) {
    said <- .uxb_load(app)
    opened <- !grepl("Error loading session", said, fixed = TRUE)
    aud_say(lane_id, case, "| file put back | OPENED:", opened)
    expect_true(opened)
    if (!opened) return(invisible(NULL))
    .uxr_go_da(app)
    e2e_set_input_and_idle(app$driver, e2e_input_id("proteomics", "da", "formula_string"), .uxb_last, timeout = 60000L)
    .uxr_run(app, .uxb_last)
    now <- .uxm_results(app, "opened")
    old <- project$results[[.uxb_last]]
    same <- isTRUE(all.equal(now[, names(old)], old, tolerance = 1e-6, check.attributes = FALSE))
    aud_say(lane_id, case, "| values equal to v0.9.2's:", same, "| rows", nrow(now), nrow(old))
    expect_true(same)
  })
})
for (.lane in strsplit(Sys.getenv("UXB1_LANES"), ",", fixed = TRUE)[[1L]]) {
  for (.case in strsplit(Sys.getenv("AUDIT_CASES"), ",", fixed = TRUE)[[1L]]) aud_case(.lane, .case)
}
