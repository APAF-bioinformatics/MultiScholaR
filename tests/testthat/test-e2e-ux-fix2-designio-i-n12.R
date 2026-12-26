library(testthat)

# Sessions saved by v0.9.2 itself, opened by this version (N4, N12). Beside a project that holds the session's design
# they open: ordinary sample names, names 01, 02, ..., letters outside ASCII, an unchanged design folder imported over
# the saved one. Beside another design they are refused with nothing written, and open in a new, empty project with the
# old values and a report: another design folder imported (v0.9.2 leaves the older file), names exchanged, renamed or
# removed on v0.9.2's Design page after the session, a changed batch column.
source(testthat::test_path("uxb1-lanes.R"), local = TRUE)
# the helpers' formula reader, which this build does not have
if (!exists("readOmicsDesignFolderFormula")) assign("readOmicsDesignFolderFormula", function(folder) {
  path <- file.path(folder, "config.ini")
  if (file.exists(path)) trimws(ini::read.ini(path)$deAnalysisParameters$formula_string)
}, globalenv())
Sys.setenv(UXB1_VERSION = tempfile("uxb1-version"))

.uxf_groups <- function(file) {
  table <- utils::read.delim(file, colClasses = "character", check.names = FALSE, encoding = "UTF-8")
  value <- stats::setNames(enc2utf8(table$group), enc2utf8(table$Run))
  value[order(names(value), method = "radix")]
}

.uxf_save_design <- function(app) {
  .uxd_click(app, "save_results")
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  e2e_click_optional_input_id(app$driver, e2e_input_id("proteomics", "design", "confirm_design_resave"), timeout = 20000L)
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  Sys.sleep(5)
  e2e_wait_for_idle(app$driver, timeout = 240000L)
}

.uxf_step <- function(project, case) function(app) {
  file <- file.path(app$source_dir, "design_matrix.tab")
  if (case %in% c("numbers", "letters")) {
    runs <- utils::read.delim(file, colClasses = "character")$Run
    .uxd_tab(app)
    for (i in seq_along(runs)) .uxd_rename(app, runs[[i]],
      if (case == "numbers") sprintf("%02d", i) else paste0("Pr\u00e9_\u00b5", i))
    .uxf_save_design(app)
  }
  if (case %in% c("imported", "reimported")) {
    folder <- file.path(project$root, "uxf-import")
    .uxd_copy(app, folder)
    design <- utils::read.delim(file.path(folder, "design_matrix.tab"), colClasses = "character", check.names = FALSE)
    if (case == "imported") {
      a <- which(design$group == unique(design$group)[1L])[1L]
      b <- which(design$group == unique(design$group)[2L])[1L]
      rest <- setdiff(names(design), "Run")
      design[c(a, b), rest] <- design[c(b, a), rest]
    }
    utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    .uxd_import(app, folder)
    project$fitted <- .uxf_groups(file.path(folder, "design_matrix.tab"))
    cat("UXB1", app$label, "folder holds the imported design after import:",
      identical(.uxf_groups(file), project$fitted), "\n")
  } else {
    project$fitted <- .uxf_groups(file)
  }
  cat("UXB1", app$label, "fitted design:", paste(names(project$fitted), project$fitted, sep = "=", collapse = " "), "\n")
}

.uxf_cases <- c(plain = "", numbers = "", letters = "", reimported = "", imported = "groups", swapped = "groups",
  renamed = "sample names", removed = "sample names", batch = "column 'batch'")
.uxf_wanted <- Sys.getenv("UXB1_CASES", paste(names(.uxf_cases), collapse = ","))

# Every file of the project's scripts folder with its digest.
.uxf_folder <- function(project) {
  base <- e2e_project_base_dir(project$root, "uxb")
  files <- list.files(base, recursive = TRUE, all.files = TRUE)
  stats::setNames(unname(tools::md5sum(file.path(base, files))), files)
}

# The design changed in the old app, after its session.
.uxf_change <- function(project, app, case) {
  runs <- names(project$fitted)
  first <- runs[project$fitted == unique(project$fitted)[1L]][1L]
  second <- runs[project$fitted == unique(project$fitted)[2L]][1L]
  if (case == "batch") {
    file <- file.path(app$source_dir, "design_matrix.tab")
    design <- utils::read.delim(file, colClasses = "character", check.names = FALSE, encoding = "UTF-8")
    design$batch <- rep_len(c("b1", "b2"), nrow(design))
    utils::write.table(design, file, sep = "\t", row.names = FALSE, quote = FALSE, fileEncoding = "UTF-8")
    return(invisible(NULL))
  }
  .uxd_tab(app)
  if (case == "swapped") {
    .uxd_rename(app, first, "uxf_hold")
    .uxd_rename(app, second, first)
    .uxd_rename(app, "uxf_hold", second)
  } else if (case == "renamed") {
    .uxd_rename(app, first, paste0(first, "_new"))
    .uxd_rename(app, second, paste0(second, "_new"))
  } else {
    .uxd_set(app, "main_tabs", "Remove Samples")
    e2e_set_selectize_values(app$driver, .uxd_builder(app, "samples_to_remove"), first, timeout = 60000L)
    .uxd_click(app, "remove_samples")
    e2e_wait_for_idle(app$driver, timeout = 120000L)
  }
  .uxf_save_design(app)
}

# A new, empty project takes the session file: the old values again, and a report.
.uxf_new_project <- function(project, files) {
  other <- .uxb_project(project$lane_id, paste0(project$name, "-new"))
  other$results <- project$results
  .uxb_session(other, function(app) {
    dir.create(app$source_dir, recursive = TRUE, showWarnings = FALSE)
    stopifnot(length(files) > 0L, all(file.copy(files, app$source_dir, copy.date = TRUE)))
    .uxb_check(other, app, .uxb_last)
    report <- e2e_run_prot_summary_report
    environment(report) <- list2env(list(e2e_seed_report_template = function(...) invisible(NULL)),
      parent = environment(report))
    .uxb_summary(other, app)
    report(app$driver, lane = read_e2e_manifest()[[other$lane_id]],
      project_base_dir = e2e_project_base_dir(other$root, "uxb"), experiment_label = "uxb",
      case_id = paste0(other$name, "-report"), description = "new project", timeout = 600000L)
    found <- list.files(file.path(e2e_project_base_dir(other$root, "uxb"), "results_summary"), "[.]docx$",
      recursive = TRUE)
    cat("UXB1", app$label, "report files:", paste(basename(found), collapse = " "), "\n")
    expect_gte(length(found), 1L)
  })
}

# The project's own folder imported in a new window, then the analysis run with the earlier run's formula typed in the
# box (the folder brings back the formula it holds, which is another one here): the statistics are v0.9.2's.
.uxf_import_own <- function(project, app, case) {
  .uxd_import(app, app$source_dir)
  .uxr_qc_norm(app, project$lane_id)
  .uxr_go_da(app)
  e2e_set_input_and_idle(app$driver, e2e_input_id("proteomics", "da", "formula_string"), .uxb_last, timeout = 60000L)
  .uxr_run(app, .uxb_last)
  now <- .uxm_results(app, paste0("own", project$sessions))
  old <- project$results[[.uxb_last]]
  numbers <- c("log2FC", "raw_pvalue", "fdr_qvalue")
  key <- intersect(c("comparison", "Protein.Ids", "uniprot_acc"), names(now))
  sorted <- function(x) if (length(key)) x[do.call(order, x[key]), , drop = FALSE] else x
  cat("UXB1", app$label, "own folder imported: rows", nrow(now), "; v0.9.2 gave", nrow(old), "\n")
  # one sample fewer than the session: other statistics by intent
  if (case == "removed") return(nrow(now) > 0L)
  if (nrow(now) != nrow(old)) return(FALSE)
  gap <- vapply(numbers, function(column)
    max(abs(sorted(now)[[column]] - sorted(old)[[column]]), na.rm = TRUE), numeric(1))
  cat("UXB1", app$label, "own folder: largest differences from v0.9.2's results:",
    paste(numbers, signif(gap, 3), sep = "=", collapse = " "), "\n")
  all(gap < 1e-6)
}

# The same design written otherwise: v0.9.2 guesses the column types when it imports a design folder, so its session
# holds 1 and 0.5 where the file says 1.0 and 0.5 (`doses`, typed on the Design page), or 0.5, 1e+05 and FALSE where
# the file says 0.50, 100000 and F (`covariates`, columns another program wrote into the project's design file).
.uxf_import_data <- function(app, lane) {
  e2e_wait_for_selector(app$driver, "prot-import-process", timeout = 180000L)
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  e2e_upload_lane_inputs(app$driver, lane)
  if (identical(lane$lane_id, "prot_dia_limpa")) stop("not covered")
  e2e_click_process_import(app$driver, "proteomics")
  e2e_wait_for_step_status(app$driver, "proteomics", "setup_import", "complete", timeout = 180000L)
}

# Groups with a dose typed as a second factor.
.uxf_design_doses <- function(app, lane) {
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
      these <- if (dose == "1.0") all[seq_len(length(all) %/% 2L + 1L)] else all[-seq_len(length(all) %/% 2L + 1L)]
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
  for (side in 1:2) e2e_set_selectize_values(app$driver, .uxd_builder(app, paste0("contrast_group", side)),
    grep(groups[[side]], grep("1.0", choices, fixed = TRUE, value = TRUE), value = TRUE)[1L], timeout = 60000L,
    multiple = FALSE)
  .uxd_click(app, "add_contrast")
  .uxd_set(app, "main_tabs", "Formula")
  .uxd_set(app, "formula_string", .uxb_last)
  .uxd_save(app)
}

# Observation: groups typed as numbers.
.uxf_design_numgroups <- function(app, lane) {
  design <- e2e_read_lane_design(lane)
  groups <- unique(design$group)
  typed <- c("1.0", "2.0")
  .uxd_tab(app)
  .uxd_set(app, "main_tabs", "Factors")
  for (factor in typed) {
    .uxd_set(app, "new_factor", factor)
    .uxd_click(app, "add_factor")
  }
  runs <- .uxd_runs(app)
  for (i in 1:2) {
    e2e_set_selectize_values(app$driver, .uxd_builder(app, "selected_runs"),
      e2e_match_available_values(design$sample[design$group == groups[[i]]], runs), timeout = 60000L)
    e2e_wait_for_input_id(app$driver, .uxd_builder(app, "replicate_start"), timeout = 60000L)
    e2e_set_selectize_values(app$driver, .uxd_builder(app, "factor1_select"), typed[[i]], timeout = 60000L, multiple = FALSE)
    .uxd_click(app, "assign_metadata")
  }
  .uxd_set(app, "main_tabs", "Contrasts")
  choices <- e2e_selectize_option_values(app$driver, .uxd_builder(app, "contrast_group1"), timeout = 60000L)
  cat("UXB1 numgroups: groups offered:", paste(choices, collapse = ", "), "\n")
  for (side in 1:2) e2e_set_selectize_values(app$driver, .uxd_builder(app, paste0("contrast_group", side)),
    e2e_match_available_values(typed[[side]], choices), timeout = 60000L, multiple = FALSE)
  .uxd_click(app, "add_contrast")
  .uxd_set(app, "main_tabs", "Formula")
  .uxd_set(app, "formula_string", .uxb_last)
  .uxd_save(app)
  cat("UXB1 numgroups: design file:", paste(readLines(file.path(app$source_dir, "design_matrix.tab")), collapse = " // "),
    "| comparisons:", paste(readLines(file.path(app$source_dir, "contrast_strings.tab")), collapse = ";"), "\n")
}

.uxf_covariates <- function(source_dir) {
  file <- file.path(source_dir, "design_matrix.tab")
  design <- utils::read.delim(file, colClasses = "character", check.names = FALSE)
  n <- nrow(design)
  design$bmi <- sprintf("%.1f", 20 + seq_len(n))
  design$dose <- rep_len(c("0.50", "1.25"), n)
  design$cells <- rep_len(c("100000", "250000"), n)
  design$smoker <- rep_len(c("T", "F"), n)
  design$age <- as.character(40 + seq_len(n))
  utils::write.table(design, file, sep = "\t", row.names = FALSE, quote = FALSE)
}

.uxf_written_otherwise <- function(lane_id, case) {
  lane <- read_e2e_manifest()[[lane_id]]
  project <- .uxb_project(lane_id, paste0("f-", case), old = Sys.getenv("UXB1_OLD_LIB"))
  file.create(Sys.getenv("UXB1_VERSION"))
  .uxb_session(project, function(app) {
    .uxf_import_data(app, lane)
    if (case == "numgroups") .uxf_design_numgroups(app, lane) else
      if (case == "doses") .uxf_design_doses(app, lane) else .uxd_design(app, lane)
    project$source_dir <- app$source_dir
  }, old = TRUE)
  if (case == "covariates") .uxf_covariates(project$source_dir)
  stash <- withr::local_tempdir()
  files <- character()
  # v0.9.2 exports no session after a folder import alone: the data are imported first
  .uxb_session(project, function(app) {
    .uxf_import_data(app, lane)
    .uxd_import(app, app$source_dir)
    .uxr_qc_norm(app, project$lane_id)
    .uxr_go_da(app)
    .uxb_run(project, app, .uxb_last)
    .uxb_summary(project, app)
    kept <- list.files(app$source_dir, "^(filtered_session|native_export).*([.]msdia[.]tar|[.]json)$", full.names = TRUE)
    stopifnot(length(kept) > 0L, all(file.copy(kept, stash, copy.date = TRUE)))
    files <<- file.path(stash, basename(kept))
  }, old = TRUE)
  cat("UXB1", lane_id, case, "design file:",
    paste(readLines(file.path(project$source_dir, "design_matrix.tab"))[1:3], collapse = " // "), "\n")
  seen <- new.env(parent = emptyenv())
  .uxb_session(project, function(app) {
    said <- .uxb_load(app)
    seen$said <- said
    seen$opened <- !grepl("Error loading session", said, fixed = TRUE)
    cat("UXB1", app$label, "opened:", seen$opened, "|", substr(said, 1L, 500L), "\n")
    if (!seen$opened) return(invisible(NULL))
    .uxr_go_da(app)
    e2e_set_input_and_idle(app$driver, e2e_input_id("proteomics", "da", "formula_string"), .uxb_last, timeout = 60000L)
    .uxr_run(app, .uxb_last)
    now <- .uxm_results(app, "opened")
    old <- project$results[[.uxb_last]]
    seen$equal <- isTRUE(all.equal(now[, names(old)], old, tolerance = 1e-6, check.attributes = FALSE))
    cat("UXB1", app$label, "values equal to v0.9.2's:", seen$equal, "; rows", nrow(now), "\n")
  })
  expect_true(seen$opened)
  expect_match(seen$said, "saved by an earlier version", fixed = TRUE)
  expect_true(seen$equal)
}

for (lane_id in strsplit(Sys.getenv("UXB1_LANES"), ",", fixed = TRUE)[[1L]]) {
  for (case in strsplit(.uxf_wanted, ",", fixed = TRUE)[[1L]]) local({
    lane_id <- lane_id
    case <- case
    if (case %in% c("doses", "covariates", "numgroups")) {
      return(test_that(sprintf("UXB1 %s %s: a v0.9.2 session opens beside its design written otherwise", lane_id, case), {
        skip_if(!nzchar(Sys.getenv("UXB1_OLD_LIB")), "no earlier version installed")
        .uxf_written_otherwise(lane_id, case)
      }))
    }
    differs <- .uxf_cases[[case]]
    test_that(sprintf("UXB1 %s %s: a v0.9.2 session beside this project's design", lane_id, case), {
      skip_if(!nzchar(Sys.getenv("UXB1_OLD_LIB")), "no earlier version installed")
      project <- .uxb_project(lane_id, paste0("f-", case), old = Sys.getenv("UXB1_OLD_LIB"))
      project$design_step <- .uxf_step(project, case)
      file.create(Sys.getenv("UXB1_VERSION"))
      stash <- withr::local_tempdir()
      files <- character()
      .uxb_session(project, function(app) {
        .uxb_prepare(project, app)
        .uxb_run(project, app, .uxb_last)
        .uxb_summary(project, app)
        if (case %in% c("swapped", "renamed", "removed", "batch")) .uxf_change(project, app, case)
        # the session files as the old app left them, before anything later is exported beside them
        kept <- list.files(app$source_dir, "^(filtered_session|native_export).*([.]msdia[.]tar|[.]json)$",
          full.names = TRUE)
        stopifnot(all(file.copy(kept, stash, copy.date = TRUE)))
        files <<- file.path(stash, basename(kept))
      }, old = TRUE)
      version <- readLines(Sys.getenv("UXB1_VERSION"))
      cat("UXB1", lane_id, case, "old app was", version, "\n")
      expect_true(any(grepl("^0[.]9[.]2.*has this change: FALSE", version)))
      seen <- new.env(parent = emptyenv())
      .uxb_session(project, function(app) {
        before <- .uxf_folder(project)
        said <- .uxb_load(app)
        if (!nzchar(differs)) {
          # the lasting notice comes only with a load that succeeded; the success message goes away by itself
          expect_false(grepl("Error loading session", said, fixed = TRUE))
          expect_match(said, "saved by an earlier version", fixed = TRUE)
          published <- .uxf_groups(.uxb_copy(project, app))
          cat("UXB1", app$label, "published design equals fitted:", identical(published, project$fitted), "\n")
          expect_identical(published, project$fitted)
          .uxb_check(project, app, .uxb_last)
          return(invisible(NULL))
        }
        seen$said <- said
        seen$unchanged <- identical(before, .uxf_folder(project))
        cat("UXB1", app$label, "refused, project files unchanged:", seen$unchanged, "| files:", length(before), "\n")
      })
      if (!nzchar(differs)) return(invisible(NULL))
      # everything is looked at before anything fails, so that a build without the refusal is measured by value too
      own <- TRUE
      if (case %in% c("swapped", "renamed", "removed")) .uxb_session(project, function(app) {
        own <<- .uxf_import_own(project, app, case)
      })
      expect_match(seen$said, "Error loading session", fixed = TRUE)
      expect_match(seen$said, paste0("differs from the session's design in its ", differs), fixed = TRUE)
      expect_match(seen$said, "new, empty project", fixed = TRUE)
      expect_true(seen$unchanged)
      expect_true(own)
      if (nzchar(differs)) .uxf_new_project(project, files)
    })
  })
}
