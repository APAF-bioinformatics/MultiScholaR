library(testthat)
# Independent check of N12. Projects of v0.9.2 whose design file and session hold the same design, written differently
# (covariates added to the project's own design file and imported there; doses typed on the Design page), a list of
# comparisons changed after the session, and names exchanged. Lines starting `UXB1` are what the run found.
source(testthat::test_path("uxb1-lanes.R"), local = TRUE)
if (!exists("readOmicsDesignFolderFormula")) assign("readOmicsDesignFolderFormula", function(folder) {
  path <- file.path(folder, "config.ini")
  if (file.exists(path)) trimws(ini::read.ini(path)$deAnalysisParameters$formula_string)
}, globalenv())
for (.aud_call in parse(testthat::test_path("test-e2e-ux-fix2-designio-i-n12.R"))) {
  if (is.call(.aud_call) && identical(.aud_call[[1L]], as.name("<-"))) eval(.aud_call, environment())
}
aud_env <- environment()
Sys.setenv(UXB1_VERSION = tempfile("uxb1-version"))
aud_say <- function(...) cat("UXB1 AUDIT", ..., "\n")

# Every file of the whole project, hidden ones too.
aud_all <- function(project) {
  base <- e2e_project_base_dir(project$root, "uxb")
  files <- list.files(base, recursive = TRUE, all.files = TRUE)
  stats::setNames(unname(tools::md5sum(file.path(base, files))), files)
}
aud_changes <- function(before, after) paste0("changed: ", paste(names(before)[!(names(before) %in% names(after)) |
  after[names(before)] != before], collapse = ", "), " | new: ", paste(setdiff(names(after), names(before)), collapse = ", "))

# What the integration's sample table holds.
aud_samples <- function(project, when) {
  file <- file.path(e2e_project_base_dir(project$root, "uxb"), "integration", "proteomics", "samples.parquet")
  if (!file.exists(file)) return(aud_say(project$name, when, "no samples.parquet"))
  table <- as.data.frame(arrow::read_parquet(file))
  show <- function(x) paste(unique(ifelse(is.na(x), "<NA>", ifelse(nzchar(x), x, "<empty>"))), collapse = ",")
  aud_say(project$name, when, "samples.parquet:", paste(names(table), vapply(table, function(x) show(as.character(x)),
    character(1)), sep = "=", collapse = " ; "))
}

aud_import_raw <- function(app, lane) {
  e2e_wait_for_selector(app$driver, "prot-import-process", timeout = 180000L)
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  e2e_upload_lane_inputs(app$driver, lane)
  e2e_click_process_import(app$driver, "proteomics")
  e2e_wait_for_step_status(app$driver, "proteomics", "setup_import", "complete", timeout = 180000L)
}

# Groups KO and WT with a dose typed as a second factor.
aud_design_doses <- function(app, lane) {
  design <- e2e_read_lane_design(lane)
  groups <- unique(design$group)
  .uxd_tab(app)
  .uxd_set(app, "main_tabs", "Factors")
  for (factor in c(groups, "0.5", "1.0")) {
    .uxd_set(app, "new_factor", factor)
    .uxd_click(app, "add_factor")
  }
  runs <- .uxd_runs(app)
  for (group in groups) {
    all <- design$sample[design$group == group]
    for (dose in c("1.0", "0.5")) {
      these <- if (dose == "1.0") all[1:3] else all[-(1:3)]
      e2e_set_selectize_values(app$driver, .uxd_builder(app, "selected_runs"), e2e_match_available_values(these, runs),
        timeout = 60000L)
      e2e_wait_for_input_id(app$driver, .uxd_builder(app, "replicate_start"), timeout = 60000L)
      e2e_set_selectize_values(app$driver, .uxd_builder(app, "factor1_select"), group, timeout = 60000L, multiple = FALSE)
      e2e_set_selectize_values(app$driver, .uxd_builder(app, "factor2_select"), dose, timeout = 60000L, multiple = FALSE)
      .uxd_click(app, "assign_metadata")
      e2e_wait_for_idle(app$driver, timeout = 60000L)
    }
  }
  .uxd_set(app, "main_tabs", "Contrasts")
  choices <- e2e_selectize_option_values(app$driver, .uxd_builder(app, "contrast_group1"), timeout = 60000L)
  aud_say("groups offered:", paste(choices, collapse = ", "))
  first <- grep(groups[[1L]], grep("1.0", choices, fixed = TRUE, value = TRUE), value = TRUE)[1L]
  second <- grep(groups[[2L]], grep("1.0", choices, fixed = TRUE, value = TRUE), value = TRUE)[1L]
  e2e_set_selectize_values(app$driver, .uxd_builder(app, "contrast_group1"), first, timeout = 60000L, multiple = FALSE)
  e2e_set_selectize_values(app$driver, .uxd_builder(app, "contrast_group2"), second, timeout = 60000L, multiple = FALSE)
  .uxd_click(app, "add_contrast")
  .uxd_set(app, "main_tabs", "Formula")
  .uxd_set(app, "formula_string", .uxb_last)
  .uxd_save(app)
}

# Covariates written into the project's own design file, as a spreadsheet or another program writes them.
aud_covariates <- function(source_dir) {
  file <- file.path(source_dir, "design_matrix.tab")
  design <- utils::read.delim(file, colClasses = "character", check.names = FALSE)
  n <- nrow(design)
  design$bmi <- sprintf("%.1f", 20 + seq_len(n))
  design$dose <- rep_len(c("0.50", "1.25"), n)
  design$cells <- rep_len(c("100000", "250000"), n)
  design$smoker <- rep_len(c("T", "F"), n)
  design$taken <- rep_len(c("10:30", "14:15"), n)
  design$day <- rep_len(c("2026-01-05", "2026-01-06"), n)
  design$age <- as.character(40 + seq_len(n))
  utils::write.table(design, file, sep = "\t", row.names = FALSE, quote = FALSE)
}

# v0.9.2 exports no session after a folder import alone: the raw data are imported first, as its users have to.
aud_resume <- function(project, app, lane) {
  aud_import_raw(app, lane)
  .uxd_import(app, app$source_dir)
  .uxr_qc_norm(app, project$lane_id)
  .uxr_go_da(app)
  .uxb_run(project, app, .uxb_last)
  .uxb_summary(project, app)
}

aud_keep <- function(app, stash) {
  kept <- list.files(app$source_dir, "^(filtered_session|native_export).*([.]msdia[.]tar|[.]json)$", full.names = TRUE)
  stopifnot(length(kept) > 0L, all(file.copy(kept, stash, copy.date = TRUE)))
  file.path(stash, basename(kept))
}

aud_format <- function(case) test_that(paste("UXB1 audit: the same design written differently,", case), {
  lane <- read_e2e_manifest()[["prot_lfq"]]
  project <- .uxb_project("prot_lfq", paste0("a-", case), old = Sys.getenv("UXB1_OLD_LIB"))
  file.create(Sys.getenv("UXB1_VERSION"))
  .uxb_session(project, function(app) {
    aud_import_raw(app, lane)
    if (case == "doses") aud_design_doses(app, lane) else .uxd_design(app, lane)
    project$source_dir <- app$source_dir
  }, old = TRUE)
  if (case == "covariates") aud_covariates(project$source_dir)
  stash <- withr::local_tempdir()
  files <- character()
  .uxb_session(project, function(app) {
    aud_resume(project, app, lane)
    files <<- aud_keep(app, stash)
  }, old = TRUE)
  aud_say(case, "old app was", readLines(Sys.getenv("UXB1_VERSION")))
  aud_samples(project, "after v0.9.2, own folder imported,")
  aud_say(case, "design file:", paste(readLines(file.path(project$source_dir, "design_matrix.tab"))[1:3], collapse = " // "))
  seen <- new.env(parent = emptyenv())
  .uxb_session(project, function(app) {
    before <- aud_all(project)
    seen$said <- .uxb_load(app)
    after <- aud_all(project)
    seen$opened <- grepl("Session loaded successfully|saved by an earlier version", seen$said) &&
      !grepl("Error loading session", seen$said, fixed = TRUE)
    aud_say(case, "OPENED:", seen$opened, "|", if (!seen$opened) aud_changes(before, after))
    if (seen$opened) {
      .uxr_run(app, .uxb_last)
      now <- .uxm_results(app, "opened")
      old <- project$results[[.uxb_last]]
      aud_say(case, "values equal to v0.9.2's:", isTRUE(all.equal(now[, names(old)], old, tolerance = 1e-6,
        check.attributes = FALSE)), "rows", nrow(now))
      .uxb_summary(project, app)
      aud_samples(project, "after this version")
    }
  })
  if (!seen$opened) .uxf_new_project(project, files)
  expect_true(seen$opened)
})

aud_comparisons <- function() test_that("UXB1 audit: only the comparisons were changed after the session", {
  project <- .uxb_project("prot_lfq", "a-comparisons", old = Sys.getenv("UXB1_OLD_LIB"))
  file.create(Sys.getenv("UXB1_VERSION"))
  .uxb_session(project, function(app) {
    .uxb_prepare(project, app)
    .uxb_run(project, app, .uxb_last)
    .uxb_summary(project, app)
    aud_samples(project, "after v0.9.2, design typed,")
    project$source_dir <- app$source_dir
    project$first <- readLines(file.path(app$source_dir, "contrast_strings.tab"))
    .uxd_tab(app)
    .uxd_set(app, "main_tabs", "Contrasts")
    choices <- e2e_selectize_option_values(app$driver, .uxd_builder(app, "contrast_group1"), timeout = 60000L)
    groups <- unique(e2e_read_lane_design(read_e2e_manifest()[["prot_lfq"]])$group)
    for (side in 1:2) e2e_set_selectize_values(app$driver, .uxd_builder(app, paste0("contrast_group", side)),
      e2e_match_available_values(rev(groups)[[side]], choices), timeout = 60000L, multiple = FALSE)
    .uxd_click(app, "add_contrast")
    .uxf_save_design(app)
    project$second <- readLines(file.path(app$source_dir, "contrast_strings.tab"))
  }, old = TRUE)
  aud_say("comparisons with the session:", paste(project$first, collapse = ";"), "| later:", paste(project$second, collapse = ";"))
  .uxb_session(project, function(app) {
    before <- aud_all(project)
    said <- .uxb_load(app)
    after <- aud_all(project)
    aud_say("comparisons,", aud_changes(before, after))
    folder <- list.files(app$source_dir, "^earlier_design_", full.names = TRUE)
    aud_say("comparisons now:", paste(readLines(file.path(app$source_dir, "contrast_strings.tab")), collapse = ";"),
      "| kept:", if (length(folder)) paste(readLines(file.path(folder[[1L]], "contrast_strings.tab")), collapse = ";") else "none")
    .uxr_run(app, .uxb_last)
    now <- .uxm_results(app, "opened")
    old <- project$results[[.uxb_last]]
    aud_say("comparisons, values equal to v0.9.2's:", isTRUE(all.equal(now[, names(old)], old, tolerance = 1e-6,
      check.attributes = FALSE)), "rows", nrow(now), nrow(old))
  })
  expect_true(TRUE)
})

# The final test's own comparison, with the features' names, and with another formula.
aud_value <- function() test_that("UXB1 audit: names exchanged; the comparison of the final test", {
  project <- .uxb_project("prot_lfq", "a-value", old = Sys.getenv("UXB1_OLD_LIB"))
  file.create(Sys.getenv("UXB1_VERSION"))
  .uxb_session(project, function(app) {
    .uxb_prepare(project, app)
    .uxb_run(project, app, .uxb_last)
    .uxb_summary(project, app)
    project$fitted <- .uxf_groups(file.path(app$source_dir, "design_matrix.tab"))
    .uxf_change(project, app, "swapped")
  }, old = TRUE)
  .uxb_session(project, function(app) {
    before <- aud_all(project)
    said <- .uxb_load(app)
    aud_say("exchanged, whole project, hidden files too:", aud_changes(before, aud_all(project)))
    expect_match(said, "Error loading session", fixed = TRUE)
  })
  .uxb_session(project, function(app) {
    ok <- .uxf_import_own(project, app, "swapped")
    aud_say("final test's comparison, same formula, passes:", ok)
    now <- .uxm_results(app, "own-again")
    old <- project$results[[.uxb_last]]
    keys <- names(now)[!vapply(now, is.numeric, logical(1))]
    aud_say("text columns:", paste(keys, collapse = ","), "| numeric:", paste(names(now)[vapply(now, is.numeric, logical(1))], collapse = ","))
    aud_say("the same features in the same rows:", identical(lapply(now[keys], as.character), lapply(old[keys], as.character)),
      "| missing values in the same places:", identical(lapply(now[intersect(names(old), names(now))], is.na), lapply(old[intersect(names(old), names(now))], is.na)),
      "| missing statistics:", sum(is.na(now[c("log2FC", "raw_pvalue", "fdr_qvalue")])))
    expect_true(ok)
  })
  # the same function in a new window, with the analysis run with the other formula
  .uxb_session(project, function(app) {
    old <- project$results[[.uxb_last]]
    other <- .uxb_last
    assign(".uxb_last", .uxb_first, aud_env)
    held <- project$results
    project$results <- stats::setNames(list(old), .uxb_first)
    wrong <- tryCatch(.uxf_import_own(project, app, "swapped"), finally = assign(".uxb_last", other, aud_env))
    project$results <- held
    aud_say("final test's comparison, other formula, passes:", wrong)
    expect_false(wrong)
  })
})

for (.aud_case in strsplit(Sys.getenv("AUDIT_CASES"), ",", fixed = TRUE)[[1L]]) switch(.aud_case,
  comparisons = aud_comparisons(), value = aud_value(), aud_format(.aud_case))
