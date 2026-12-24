library(testthat)

# The model fitted is the model asked for, in the running app (lipidomics, metabolomics, MaxQuant LFQ): "~ 0 + group + batch"
# typed on the Design page with batches 1, 2, 3; then the saved folder opened in a new project. Read back: the analysis
# page's box, the results against a separate limma fit with the batch as a label, and the four record files.
# Lines starting `UXM` are what the run found.

.uxm_formula <- "~ 0 + group + batch"

# What the page says now: notifications and the Summary's status text.
.uxm_said <- function(app, when) {
  said <- app$driver$get_js(paste0("Array.from(document.querySelectorAll('.shiny-notification, .modal-body, ",
    "[id$=summary-session_summary]')).map(function(e) { return e.innerText; }).join(' | ')"))
  cat("UXM", app$omic, when, "page says:", substr(gsub("[[:space:]]+", " ", said), 1L, 1500L), "\n")
  invisible(said)
}

.uxm_start <- function(case_id, omic, envir = parent.frame()) {
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = envir)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
  paths <- switch(omic, proteomics = e2e_proteomics_project_paths(root, case_id),
    lipidomics = e2e_lipidomics_project_paths(root, case_id), metabolomics = e2e_metabolomics_project_paths(root, case_id))
  list(driver = driver, omic = omic, label = case_id, paths = paths, base = paths$base_dir)
}

.uxm_tab <- function(app, what) {
  tab <- if (identical(app$omic, "proteomics")) c(design = "design_matrix", da = "differential_expression",
    summary = "session_summary")[[what]] else c(design = "design", da = "de", summary = "summary")[[what]]
  e2e_switch_workflow_tab(app$driver, app$omic, tab, timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
}

.uxm_box <- function(app) {
  id <- e2e_input_id(app$omic, "da", "formula_string")
  app$driver$get_js(sprintf("(document.getElementById(%s)||{}).value", jsonlite::toJSON(id, auto_unbox = TRUE)))
}

# The design with groups, batches 1, 2, 3 (by replicate, so balanced over the groups), the contrast and the formula.
.uxm_design <- function(app, lane) {
  driver <- app$driver
  builder <- function(input) e2e_input_id(app$omic, "design", paste0("builder-", input))
  design <- e2e_read_lane_design(lane)
  .uxm_tab(app, "design")
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = 60000L)
  for (group in unique(design$group)) {
    e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = 60000L)
    e2e_click_input_id(driver, builder("add_factor"), timeout = 60000L)
  }
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = 60000L)
  runs <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = 60000L)
  batch <- integer(0)
  for (group in unique(design$group)) {
    selected <- e2e_match_available_values(design$sample[design$group == group], runs)
    batch[selected] <- rep_len(1:3, length(selected))
    e2e_set_selectize_values(driver, builder("selected_runs"), selected, timeout = 60000L)
    e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = 60000L)
    e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = 60000L, multiple = FALSE)
    e2e_click_input_id(driver, builder("assign_metadata"), timeout = 60000L)
  }
  for (value in 1:3) {
    e2e_set_selectize_values(driver, builder("selected_runs"), names(batch)[batch == value], timeout = 60000L)
    e2e_set_input_and_idle(driver, builder("batch_value"), as.character(value), timeout = 60000L)
    e2e_click_input_id(driver, builder("assign_batch"), timeout = 60000L)
  }
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = 60000L)
  choices <- e2e_selectize_option_values(driver, builder("contrast_group1"), timeout = 60000L)
  e2e_set_selectize_values(driver, builder("contrast_group1"), e2e_match_available_values("KO", choices),
    timeout = 60000L, multiple = FALSE)
  e2e_set_selectize_values(driver, builder("contrast_group2"), e2e_match_available_values("WT", choices),
    timeout = 60000L, multiple = FALSE)
  e2e_click_input_id(driver, builder("add_contrast"), timeout = 60000L)
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Formula", timeout = 60000L)
  e2e_set_input_and_idle(driver, builder("formula_string"), .uxm_formula, timeout = 60000L)
  e2e_click_input_id(driver, builder("save_results"), timeout = 120000L)
  e2e_wait_for_step_status(driver, app$omic, "design_matrix", "complete", timeout = 180000L)
}

.uxm_qc_norm <- function(app) {
  driver <- app$driver
  if (identical(app$omic, "proteomics")) {
    if (identical(app$lane_id, "prot_dia_limpa")) {
      e2e_run_prot_dia_limpa_qc(driver, timeout = 300000L)
      e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 300000L)
    } else {
      if (identical(app$lane_id, "prot_dia")) e2e_run_prot_dia_qc(driver, timeout = 300000L) else
        e2e_run_prot_protein_qc(driver, timeout = 180000L)
      e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
      e2e_run_prot_normalization_export(driver, timeout = 240000L)
    }
    e2e_wait_for_idle(driver, timeout = 240000L)
    .uxm_said(app, "after the session export")
    expect_true(file.exists(file.path(app$paths$source_dir, "filtered_session_data_latest.rds")))
  } else {
    if (identical(app$omic, "lipidomics")) e2e_run_lipid_qc_finalize(driver, timeout = 180000L) else
      e2e_run_metab_qc_finalize(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, app$omic, "quality_control", "complete", timeout = 180000L)
    if (identical(app$omic, "lipidomics")) e2e_run_lipid_normalization_export(driver, timeout = 240000L) else
      e2e_run_metab_normalization_export(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, app$omic, "normalization", "complete", timeout = 240000L)
  }
}

# The downloaded results against a separate limma fit of ~ 0 + group + factor(batch) on the normalised values.
.uxm_compare <- function(app, lane, route) {
  omic <- app$omic
  file <- e2e_get_download(app$driver, e2e_input_id(omic, "da", "download_da_results"),
    artifact_dir = e2e_case_artifact_dir(app$label), filename = "da.download")
  magic <- readBin(file, "raw", 2L)
  results <- if (identical(magic, charToRaw("PK"))) {
    sheet <- paste0(file, ".xlsx")
    file.copy(file, sheet, overwrite = TRUE)
    as.data.frame(openxlsx::read.xlsx(sheet))
  } else utils::read.delim(file, sep = if (grepl("\t", readLines(file, n = 1L))) "\t" else ",", check.names = FALSE)
  design <- utils::read.delim(file.path(app$design_dir, "design_matrix.tab"), colClasses = "character", check.names = FALSE)
  tables <- if (identical(omic, "proteomics")) {
    list(data = utils::read.delim(file.path(app$paths$results_dir, "protein_qc",
      "normalised_results_cln_with_replicates.tsv"), check.names = FALSE))
  } else {
    session_file <- file.path(app$paths$source_dir, omicGuiConfig(omic)$da$session_load$file)
    object <- readRDS(session_file)$current_s4_object
    methods::slot(object, if (identical(omic, "lipidomics")) "lipid_data" else "metabolite_data")
  }
  id <- intersect(c("lipid_id", "metabolite_id", "Protein.Ids", "uniprot_acc"), names(results))[[1L]]
  cat("UXM", omic, route, "result columns:", paste(names(results), collapse = ", "), "\n")
  for (assay in names(tables)) {
    table <- as.data.frame(tables[[assay]])
    values <- as.matrix(table[, design$Run])
    key <- if (id %in% names(table)) id else names(table)[[1L]]
    rownames(values) <- as.character(table[[key]])
    own <- function(batch) {
      x <- if (batch == "label") stats::model.matrix(~ 0 + group + batch,
        data.frame(group = design$group, batch = factor(design$batch))) else if (batch == "number")
        stats::model.matrix(~ 0 + group + batch, data.frame(group = design$group, batch = as.numeric(design$batch))) else
        stats::model.matrix(~ 0 + group, design)
      fit <- limma::lmFit(values, x)
      contrast <- limma::makeContrasts(contrasts = "groupKO-groupWT", levels = colnames(x))
      list(fit = limma::eBayes(limma::contrasts.fit(fit, contrast), trend = TRUE, robust = TRUE), x = x)
    }
    here <- if ("assay" %in% names(results) && assay %in% results$assay) results[results$assay == assay, ] else results
    rows <- match(rownames(values), as.character(here[[id]]))
    keep <- !is.na(rows)
    fc <- intersect(c("logFC", "log2FC"), names(here))[[1L]]
    p <- intersect(c("raw_pvalue", "P.Value", "pvalue"), names(here))[[1L]]
    for (batch in c("label", "number", "none")) {
      mine <- own(batch)
      cat(sprintf("UXM %s %s %s: own fit, batch as %s: columns %s; residual df %d; features %d; max |logFC diff| %.3g; max |p diff| %.3g\n",
        omic, route, assay, batch, paste(colnames(mine$x), collapse = ","), nrow(mine$x) - qr(mine$x)$rank, sum(keep),
        max(abs(here[[fc]][rows[keep]] - mine$fit$coefficients[keep, 1L]), na.rm = TRUE),
        max(abs(here[[p]][rows[keep]] - mine$fit$p.value[keep, 1L]), na.rm = TRUE)))
      if (batch == "label") {
        expect_gt(sum(keep), 1L)
        expect_equal(as.numeric(here[[fc]][rows[keep]]), unname(mine$fit$coefficients[keep, 1L]), tolerance = 1e-8)
        expect_equal(as.numeric(here[[p]][rows[keep]]), unname(mine$fit$p.value[keep, 1L]), tolerance = 1e-8)
      }
    }
  }
}

# The record files: study_parameters.txt, config.ini, analysis_record.json and the report.
.uxm_records <- function(app, lane, route) {
  driver <- app$driver
  omic <- app$omic
  .uxm_tab(app, "summary")
  e2e_set_input_and_idle(driver, e2e_input_id(omic, "summary", "experiment_label"), app$label, timeout = 60000L)
  e2e_click_summary_action(driver, omic, "save_workflow_args")
  e2e_wait_for_idle(driver, timeout = 240000L)
  source_dir <- app$paths$source_dir
  config <- grep("^\\s*formula_string", readLines(file.path(source_dir, "config.ini")), value = TRUE)
  cat("UXM", omic, route, "config.ini:", config, "\n")
  expect_identical(trimws(sub("^[^=]*=", "", config)), .uxm_formula)
  study <- readLines(file.path(source_dir, "study_parameters.txt"))
  named <- grep("formula[_ ]?string|formula_used|^ *formula( \\[|:| =)", study, ignore.case = TRUE, value = TRUE)
  cat("UXM", omic, route, "study_parameters.txt:", paste0("\n  ", named), "\n")
  expect_gt(length(named), 0L)
  expect_true(all(grepl("batch", named, fixed = TRUE) | grepl("analysis_type", named, fixed = TRUE)))
  record <- jsonlite::read_json(file.path(source_dir, "analysis_record.json"))$analyses$differential_abundance
  fitted <- Filter(function(entry) identical(entry$name, "formula"), record$parameters)[[1L]]$value
  cat("UXM", omic, route, "analysis_record.json formula:", unlist(fitted$value), "; residual df:",
    jsonlite::toJSON(record$model$da_residual_df, auto_unbox = TRUE), "\n")
  expect_identical(unlist(fitted$value), .uxm_formula)
  e2e_click_summary_action(driver, omic, "copy_publication")
  e2e_wait_for_idle(driver, timeout = 240000L)
  e2e_click_summary_action(driver, omic, "generate_report")
  prefix <- switch(omic, proteomics = "prot", lipidomics = "lipid", metabolomics = "metab")
  e2e_wait_for_selector(driver, paste0(prefix, "-summary-download-report"), timeout = 240000L)
  docx <- e2e_get_download(driver, e2e_input_id(omic, "summary", "download_report"),
    artifact_dir = e2e_case_artifact_dir(app$label), filename = paste0(route, "-report.docx"))
  .uxm_said(app, paste(route, "after the report"))
  cat("UXM", omic, route, "downloaded report: bytes", file.size(docx), "; starts",
    paste(readBin(docx, "raw", 4L), collapse = " "), "; summary folder:",
    paste(list.files(app$paths$results_summary_dir, pattern = "[.](docx|html|pdf)$", recursive = TRUE), collapse = ", "), "\n")
  # The proteomics report is the file the app says it wrote (the app's own LFQ template, not the lanes' HTML stub).
  if (identical(omic, "proteomics")) docx <- list.files(app$paths$results_summary_dir,
    pattern = "_report_proteomics_.*[.]docx$", full.names = TRUE)[[1L]]
  # The report's paragraphs, from the document's XML.
  cat("UXM", omic, route, "report file read:", basename(docx), "; bytes", file.size(docx), "; starts",
    paste(readBin(docx, "raw", 4L), collapse = " "), "\n")
  unpacked <- tempfile("uxm-docx-")
  utils::unzip(docx, files = "word/document.xml", exdir = unpacked)
  xml <- paste(readLines(file.path(unpacked, "word", "document.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "")
  paragraphs <- gsub("<[^>]+>", "", strsplit(xml, "</w:p>", fixed = TRUE)[[1L]])
  paragraphs <- paragraphs[nzchar(trimws(paragraphs))]
  sentences <- grep("~ ?0", paragraphs, value = TRUE)
  cat("UXM", omic, route, "report:", paste0("\n  ", substr(sentences, 1L, 300L)), "\n")
  expect_gt(length(sentences), 0L)
  expect_true(all(grepl("~ 0 + group + batch", sentences, fixed = TRUE)))
}

.uxm_run_da <- function(app, lane, route) {
  .uxm_tab(app, "da")
  box <- .uxm_box(app)
  cat("UXM", app$omic, route, "analysis page's formula box:", box, "\n")
  expect_identical(box, .uxm_formula)
  e2e_click_da_run(app$driver, app$omic, timeout = 60000L)
  if (identical(app$omic, "proteomics")) e2e_click_optional_input_id(app$driver,
    e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 30000L)
  e2e_wait_for_step_status(app$driver, app$omic,
    if (identical(app$omic, "proteomics")) "differential_expression" else "differential_analysis", "complete",
    timeout = 240000L)
  .uxm_compare(app, lane, route)
}

# The exported session loaded again: the same results, from the same data as the project the folder was saved from.
.uxm_session_again <- function(app, first, lane) {
  values <- function(project) {
    object <- readRDS(file.path(project$paths$source_dir, "filtered_session_data_latest.rds"))$current_s4_object
    table <- as.data.frame(object@protein_quant_table)
    table[order(table[[object@protein_id_column]]), sort(names(table))]
  }
  expect_equal(values(app), values(first), tolerance = 1e-12, ignore_attr = TRUE)
  before <- utils::read.delim(file.path(app$paths$results_dir, "protein_qc", "normalised_results_cln_with_replicates.tsv"))
  .uxm_tab(app, "da")
  e2e_click_da_load_session(app$driver, "proteomics")
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  .uxm_said(app, "after the session was loaded")
  .uxm_run_da(app, lane, "loaded")
  expect_identical(utils::read.delim(file.path(app$paths$results_dir, "protein_qc",
    "normalised_results_cln_with_replicates.tsv")), before)
  invisible(NULL)
}

.uxm_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  saved <- file.path(tempdir(), paste0("uxm-saved-", lane_id, "-", Sys.getpid()))
  import_testid <- switch(omic, proteomics = "prot", lipidomics = "lipid", metabolomics = "metab")

  first <- .uxm_start(paste0("UXM-", lane_id), omic)
  first$lane_id <- lane_id
  e2e_with_failure_artifacts(first$driver, first$label, {
    if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(first$paths)
    e2e_upload_lane_inputs(first$driver, lane)
    e2e_click_process_import(first$driver, omic)
    e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxm_design(first, lane)
    first$design_dir <- first$paths$source_dir
    dir.create(saved)
    file.copy(list.files(first$paths$source_dir, pattern = "^(design_matrix|contrast_strings|data_cln.*|assay_manifest|column_mapping|manifest|config)\\.(tab|txt|json|ini)$",
      full.names = TRUE), saved)
    .uxm_qc_norm(first)
    .uxm_run_da(first, lane, "typed")
    .uxm_records(first, lane, "typed")
  })
  e2e_stop_driver(first$driver)

  second <- .uxm_start(paste0("UXMB-", lane_id), omic)
  second$design_dir <- saved
  second$lane_id <- lane_id
  e2e_with_failure_artifacts(second$driver, second$label, {
    if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(second$paths)
    .uxm_tab(second, "design")
    e2e_click_input_id(second$driver, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L)
    e2e_set_input_and_idle(second$driver, e2e_input_id(omic, "design",
      if (identical(omic, "proteomics")) "import_dir_text" else "import_dir"), saved, timeout = 60000L)
    e2e_click_input_id(second$driver, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
    e2e_wait_for_idle(second$driver, timeout = 120000L)
    cat("UXM", omic, "saved folder holds:", paste(list.files(saved), collapse = ", "), "\n")
    said <- .uxm_said(second, "folder after the import")
    expect_false(grepl("Error during import", said, fixed = TRUE))
    e2e_wait_for_step_status(second$driver, omic, "design_matrix", "complete", timeout = 180000L)
    # The reports read these from the project: the import writes them.
    expect_true(all(file.exists(file.path(second$paths$source_dir, c("design_matrix.tab", "contrast_strings.tab")))))
    .uxm_qc_norm(second)
    .uxm_run_da(second, lane, "folder")
    if (identical(omic, "proteomics")) .uxm_session_again(second, first, lane)
    .uxm_records(second, lane, "folder")
  })
}

test_that("UXM lipidomics: the typed formula is fitted with batches as labels, here and from the saved folder", {
  .uxm_lane("lipid_canonical", "lipidomics")
})

test_that("UXM metabolomics: the typed formula is fitted with batches as labels, here and from the saved folder", {
  .uxm_lane("metab_lc", "metabolomics")
})

test_that("UXM MaxQuant LFQ: the typed formula is fitted with batches as labels, here and from the saved folder", {
  .uxm_lane("prot_lfq", "proteomics")
})

# DIA, DIA with limpa and TMT: a project started from the saved folder makes a session file, loads it again and gives the
# same protein table and differential abundance results as the project the folder was saved from.
.uxm_results <- function(app, route) {
  file <- e2e_get_download(app$driver, e2e_input_id("proteomics", "da", "download_da_results"),
    artifact_dir = e2e_case_artifact_dir(app$label), filename = paste0(route, "-da.download"))
  results <- if (identical(readBin(file, "raw", 2L), charToRaw("PK"))) {
    sheet <- paste0(file, ".xlsx")
    file.copy(file, sheet, overwrite = TRUE)
    as.data.frame(openxlsx::read.xlsx(sheet))
  } else utils::read.delim(file, sep = if (grepl("\t", readLines(file, n = 1L))) "\t" else ",", check.names = FALSE)
  keys <- intersect(c("assay", "comparison", "contrast", "Protein.Ids", "uniprot_acc"), names(results))
  results <- results[do.call(order, unname(as.list(results[keys]))), c(keys, names(results)[vapply(results, is.numeric,
    logical(1))])]
  rownames(results) <- NULL
  results
}

.uxm_protein_table <- function(app) {
  object <- readRDS(file.path(app$paths$source_dir, "filtered_session_data_latest.rds"))$current_s4_object
  table <- as.data.frame(object@protein_quant_table)
  table <- table[order(table[[object@protein_id_column]]), sort(names(table))]
  rownames(table) <- NULL
  table
}

.uxm_session_lane <- function(lane_id) {
  skip_if_no_e2e_browser()
  if (identical(lane_id, "prot_dia_limpa")) skip_if_not_installed("limpa")
  lane <- read_e2e_manifest()[[lane_id]]
  saved <- file.path(tempdir(), paste0("uxm-saved-", lane_id, "-", Sys.getpid()))
  found <- new.env(parent = emptyenv())
  for (which in c("typed", "folder")) local({
    app <- .uxm_start(paste0("UXS-", which, "-", lane_id), "proteomics")
    app$lane_id <- lane_id
    e2e_with_failure_artifacts(app$driver, app$label, {
      guiEntryInstallUniprotCache(app$paths)
      if (which == "typed") {
        e2e_upload_lane_inputs(app$driver, lane)
        e2e_click_process_import(app$driver, "proteomics")
        e2e_wait_for_step_status(app$driver, "proteomics", "setup_import", "complete", timeout = 180000L)
        .uxm_design(app, lane)
        dir.create(saved)
        file.copy(list.files(app$paths$source_dir, pattern = "^(design_matrix|contrast_strings|data_cln|manifest|config)\\.(tab|json|ini)$|^(aa_seq_tbl_final|fasta_metadata|uniprot_dat_cln)\\.RDS$",
          full.names = TRUE), saved)
      } else {
        .uxm_tab(app, "design")
        e2e_click_input_id(app$driver, e2e_input_id("proteomics", "design", "show_import_modal"), timeout = 120000L)
        e2e_set_input_and_idle(app$driver, e2e_input_id("proteomics", "design", "import_dir_text"), saved, timeout = 60000L)
        e2e_click_input_id(app$driver, e2e_input_id("proteomics", "design", "confirm_import"), timeout = 120000L)
        e2e_wait_for_idle(app$driver, timeout = 120000L)
        .uxm_said(app, "after the folder import")
        e2e_wait_for_step_status(app$driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
        expect_true(all(file.exists(file.path(app$paths$source_dir, c("design_matrix.tab", "contrast_strings.tab")))))
      }
      .uxm_qc_norm(app)
      table <- .uxm_protein_table(app)
      .uxm_tab(app, "da")
      e2e_click_da_load_session(app$driver, "proteomics")
      e2e_wait_for_idle(app$driver, timeout = 240000L)
      .uxm_said(app, "after the session was loaded")
      expect_identical(.uxm_box(app), .uxm_formula)
      e2e_click_da_run(app$driver, "proteomics", timeout = 60000L)
      e2e_click_optional_input_id(app$driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"),
        timeout = 30000L)
      e2e_wait_for_step_status(app$driver, "proteomics", "differential_expression", "complete", timeout = 300000L)
      assign(which, list(table = table, results = .uxm_results(app, which)), envir = found)
    })
    e2e_stop_driver(app$driver)
  })
  cat("UXM", lane_id, "protein table rows", nrow(found$typed$table), nrow(found$folder$table), "; result rows",
    nrow(found$typed$results), nrow(found$folder$results), "\n")
  expect_gt(nrow(found$typed$results), 0L)
  expect_equal(found$folder$table, found$typed$table, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(found$folder$results, found$typed$results, tolerance = 1e-6, ignore_attr = TRUE)
}

test_that("UXM DIA: a project from a saved folder exports, reloads and gives the same results", {
  .uxm_session_lane("prot_dia")
})

test_that("UXM DIA with limpa: a project from a saved folder exports, reloads and gives the same results", {
  .uxm_session_lane("prot_dia_limpa")
})

test_that("UXM TMT: a project from a saved folder exports, reloads and gives the same results", {
  .uxm_session_lane("prot_tmt")
})
