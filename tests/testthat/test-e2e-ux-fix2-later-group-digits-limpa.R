# Group names that start with a digit, through the page: Design, Save, Run. The advice in the tester notes (start every
# name with a letter) and the repaired names are checked against the same data under the lane's own names.

# The protein, the fold change and the p and q values of a saved result table, by protein.
.uxgd_numbers <- function(file) {
  read <- utils::read.delim(file, check.names = FALSE, quote = "", comment.char = "")
  columns <- c("Protein.Group", "log2FC", "raw_pvalue", "fdr_qvalue", "fdr_value_bh_adjustment")
  stopifnot(all(columns %in% names(read)), nrow(read) > 0L, !anyDuplicated(read$Protein.Group))
  table <- read[order(read$Protein.Group), columns]
  rownames(table) <- NULL
  table
}

# The written files (by their names, text and workbook cells) that hold `grp_` before a digit.
.uxgd_fit_names <- function(root) {
  files <- list.files(root, recursive = TRUE, all.files = TRUE)
  holds <- function(file) {
    path <- file.path(root, file)
    text <- if (grepl("[.](tab|tsv|csv|txt|html|json|md|svg|yaml|yml|rmd|R)$", file, ignore.case = TRUE)) {
      readLines(path, warn = FALSE)
    } else if (grepl("[.]xlsx$", file)) {
      unlist(lapply(openxlsx::getSheetNames(path), function(sheet) {
        read <- openxlsx::read.xlsx(path, sheet = sheet)
        c(sheet, names(read), unlist(lapply(read, as.character)))
      }))
    }
    any(grepl("grp_[0-9]", c(file, text), useBytes = TRUE))
  }
  files[vapply(files, holds, logical(1L))]
}

.uxgd_run <- function(entry, renamed) {
  skip_if_no_e2e_browser()
  case_id <- paste0("UXGD-", entry, "-", renamed[[1L]] %||% "own")
  lane <- read_e2e_manifest()[[entry]]
  groups <- unique(e2e_read_lane_design(lane)$group)
  # NULL: the lane's own names, the reference for the numbers
  map <- stats::setNames(if (is.null(renamed)) groups else renamed[seq_along(groups)], groups)
  parts <- strsplit(lane$expected_contrasts[[1L]], "_vs_", fixed = TRUE)[[1L]]
  lane$expected_contrasts <- list(paste(map[parts], collapse = "_vs_"))
  complete <- e2e_complete_prot_design_from_manifest
  changed <- new.env(parent = environment(complete))
  changed$e2e_read_lane_design <- function(lane) {
    design <- e2e_read_lane_design(lane)
    design$group <- unname(map[design$group])
    design
  }
  environment(complete) <- changed

  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  table <- NULL
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    limpa <- identical(entry, "prot_dia_limpa")
    if (limpa) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    complete(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
    if (limpa) {
      e2e_run_prot_dia_limpa_qc(driver, timeout = 240000L)
      e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 60000L)
      e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 300000L)
    } else {
      e2e_run_prot_dia_qc(driver, timeout = 240000L)
      e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 240000L)
      e2e_run_prot_normalization_export(driver, timeout = 900000L)
    }
    e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
    driver$run_js(paste0("window.__uxgd = []; new MutationObserver(function(){document.querySelectorAll(",
      "'.shiny-notification').forEach(function(e){var t = e.innerText; if (window.__uxgd.indexOf(t) < 0) ",
      "window.__uxgd.push(t);});}).observe(document.body, {childList: true, subtree: true, characterData: true});"))
    said <- function() {
      message("UXGD ", entry, " | notices: ", gsub("\\s+", " ", as.character(driver$get_js("window.__uxgd.join(' // ')"))))
      message("UXGD ", entry, " | status line: ", gsub("\\s+", " ", as.character(driver$get_js(sprintf(
        "(document.getElementById('%s') || {}).innerText || 'absent'",
        e2e_input_id("proteomics", "da", "da_status"))))))
    }
    on.exit(said(), add = TRUE)
    e2e_run_prot_da(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 300000L)
    files <- list.files(paths$da_output_dir, "^da_proteins_.*_long_annot[.]tsv$", full.names = TRUE)
    expect_length(files, 1L)
    table <- .uxgd_numbers(files[[1L]])
    # no file the run wrote carries the name the fit used for a group that starts with a digit
    leaked <- .uxgd_fit_names(root)
    message("UXGD ", case_id, " | files with the fit's names: ", paste(leaked, collapse = ", "))
    if (!is.null(renamed)) expect_identical(leaked, character(), info = paste(case_id, "files"))
    # the whole table goes to the run's log, so that the numbers can be compared whatever an expectation says
    message(paste(c(paste("UXGD TABLE", case_id, c(paste(names(table), collapse = "\t"),
      do.call(paste, c(lapply(table, function(x) if (is.numeric(x)) sprintf("%.17g", x) else x), sep = "\t")))),
      ""), collapse = "\n"))
  })
  table
}


.uxgd_own <- new.env()

.uxgd_reference <- function() {
  if (is.null(.uxgd_own$table)) .uxgd_own$table <- .uxgd_run("prot_dia_limpa", NULL)
  .uxgd_own$table
}

test_that("DIA limpa: T11h and T1h run, with the numbers of the same data under other names", {
  expect_equal(.uxgd_run("prot_dia_limpa", c("T11h", "T1h", "T21h", "T31h")), .uxgd_reference(), ignore_attr = TRUE)
})

test_that("DIA limpa: 11h and 1h run, with the numbers of the same data under other names", {
  expect_equal(.uxgd_run("prot_dia_limpa", c("11h", "1h", "21h", "31h")), .uxgd_reference(), ignore_attr = TRUE)
})
