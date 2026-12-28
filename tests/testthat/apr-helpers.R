# AUDIT PROBE (branches audit-designio-1225*, never merged): helpers copied from the lane's two app tests, and the auditor's own.
.uxm_formula <- "~ 0 + group + batch"
.apr_no_uniprot <- FALSE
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
.uxm_design <- function(app, lane, unbatched = character()) {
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
    e2e_set_selectize_values(driver, builder("selected_runs"), setdiff(names(batch)[batch == value], unbatched),
      timeout = 60000L)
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
    expect_match(.uxm_said(app, "after the session export"), "Filtered session data exported successfully!", fixed = TRUE)
  } else {
    if (identical(app$omic, "lipidomics")) e2e_run_lipid_qc_finalize(driver, timeout = 180000L) else
      e2e_run_metab_qc_finalize(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, app$omic, "quality_control", "complete", timeout = 180000L)
    if (identical(app$omic, "lipidomics")) e2e_run_lipid_normalization_export(driver, timeout = 240000L) else
      e2e_run_metab_normalization_export(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, app$omic, "normalization", "complete", timeout = 240000L)
  }
}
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
    .uxm_records(second, lane, "folder")
  })
}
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
        if (identical(lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(app$driver,
          e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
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
      .uxm_tab(app, "da")
      e2e_click_da_load_session(app$driver, "proteomics")
      e2e_wait_for_idle(app$driver, timeout = 240000L)
      .uxm_said(app, "after the session was loaded")
      expect_identical(.uxm_box(app), .uxm_formula)
      e2e_click_da_run(app$driver, "proteomics", timeout = 60000L)
      e2e_click_optional_input_id(app$driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"),
        timeout = 30000L)
      e2e_wait_for_step_status(app$driver, "proteomics", "differential_expression", "complete", timeout = 300000L)
      assign(which, .uxm_results(app, which), envir = found)
    })
    e2e_stop_driver(app$driver)
  })
  cat("UXM", lane_id, "result rows", nrow(found$typed), nrow(found$folder), "; numeric columns:",
    paste(names(found$typed)[vapply(found$typed, is.numeric, logical(1))], collapse = ", "), "\n")
  expect_gt(nrow(found$typed), 0L)
  expect_equal(found$folder, found$typed, tolerance = 1e-6, ignore_attr = TRUE)
}
.uxd_builder <- function(app, input) e2e_input_id(app$omic, "design", paste0("builder-", input))
.uxd_start <- function(case_id, omic, envir = parent.frame()) {
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = envir)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
  list(driver = driver, omic = omic, label = case_id,
    source_dir = file.path(e2e_project_base_dir(root, case_id), "scripts", omic))
}
.uxd_tab <- function(app, what = "design") {
  tab <- if (identical(app$omic, "proteomics") && what == "design") "design_matrix" else what
  e2e_switch_workflow_tab(app$driver, app$omic, tab, timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
}
.uxd_click <- function(app, input) e2e_click_input_id(app$driver, .uxd_builder(app, input), timeout = 90000L)
.uxd_set <- function(app, input, value) e2e_set_input_and_idle(app$driver, .uxd_builder(app, input), value, timeout = 90000L)
.uxd_table <- function(app) {
  id <- jsonlite::toJSON(.uxd_builder(app, "data_table"), auto_unbox = TRUE)
  script <- sprintf(paste0("(function(){var el=document.getElementById(%s); if(!el) return null;",
    "var size=el.querySelector('.dataTables_length select'); if(size && size.value!=='100'){size.value='100';",
    "jQuery(size).trigger('change'); return 'wait';}",
    "var head=el.querySelector('.dataTables_scrollHead thead tr')||el.querySelector('thead tr'); if(!head) return null;",
    "return JSON.stringify({head: Array.from(head.cells).map(function(c){return c.textContent.trim()}),",
    "rows: Array.from(el.querySelectorAll('tbody tr')).map(function(r){",
    "return Array.from(r.cells).map(function(c){return c.textContent})})})})()"), id)
  head <- rows <- character()
  for (attempt in 1:20) {
    found <- app$driver$get_js(script)
    e2e_wait_for_idle(app$driver, timeout = 120000L)
    if (!is.null(found) && !identical(found, "wait")) {
      table <- jsonlite::fromJSON(found, simplifyVector = FALSE)
      head <- unlist(table$head)
      rows <- Filter(function(row) length(row) == length(head), table$rows)
      if (length(rows)) break
    }
    Sys.sleep(1)
  }
  if (!length(rows)) return(NULL)
  out <- as.data.frame(matrix(unlist(rows), ncol = length(head), byrow = TRUE, dimnames = list(NULL, head)),
    stringsAsFactors = FALSE, check.names = FALSE)
  names(out)[tolower(names(out)) == "run"] <- "Run"
  out[, names(out) != "", drop = FALSE]
}
.uxd_text <- function(app, output) {
  app$driver$get_js(sprintf("(document.getElementById(%s)||{}).innerText || ''",
    jsonlite::toJSON(.uxd_builder(app, output), auto_unbox = TRUE)))
}
.uxd_runs <- function(app) {
  .uxd_set(app, "main_tabs", "Assign Metadata")
  e2e_selectize_option_values(app$driver, .uxd_builder(app, "selected_runs"), timeout = 60000L)
}
.uxd_design <- function(app, lane) {
  design <- e2e_read_lane_design(lane)
  groups <- unique(design$group)
  .uxd_tab(app)
  .uxd_set(app, "main_tabs", "Factors")
  for (group in groups) {
    .uxd_set(app, "new_factor", group)
    .uxd_click(app, "add_factor")
  }
  runs <- .uxd_runs(app)
  for (group in groups) {
    e2e_set_selectize_values(app$driver, .uxd_builder(app, "selected_runs"),
      e2e_match_available_values(design$sample[design$group == group], runs), timeout = 60000L)
    e2e_wait_for_input_id(app$driver, .uxd_builder(app, "replicate_start"), timeout = 60000L)
    e2e_set_selectize_values(app$driver, .uxd_builder(app, "factor1_select"), group, timeout = 60000L, multiple = FALSE)
    .uxd_click(app, "assign_metadata")
  }
  contrast <- strsplit(lane$expected_contrasts[[1L]], "_vs_", fixed = TRUE)[[1L]]
  .uxd_set(app, "main_tabs", "Contrasts")
  choices <- e2e_selectize_option_values(app$driver, .uxd_builder(app, "contrast_group1"), timeout = 60000L)
  for (side in 1:2) e2e_set_selectize_values(app$driver, .uxd_builder(app, paste0("contrast_group", side)),
    e2e_match_available_values(contrast[[side]], choices), timeout = 60000L, multiple = FALSE)
  .uxd_click(app, "add_contrast")
  .uxd_save(app)
}
.uxd_save <- function(app) {
  .uxd_click(app, "save_results")
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  e2e_wait_for_step_status(app$driver, app$omic, "design_matrix", "complete", timeout = 180000L)
}
.uxd_rename <- function(app, from, to) {
  .uxd_set(app, "main_tabs", "Rename Samples")
  e2e_set_selectize_values(app$driver, .uxd_builder(app, "sample_to_rename"), from, timeout = 60000L, multiple = FALSE)
  .uxd_set(app, "new_sample_name", to)
  .uxd_click(app, "rename_sample")
  e2e_wait_for_idle(app$driver, timeout = 120000L)
}
.uxd_rename_and_swap <- function(app) {
  design <- utils::read.delim(file.path(app$source_dir, "design_matrix.tab"), colClasses = "character")
  first <- design$Run[design$group == unique(design$group)[1L]]
  second <- design$Run[design$group == unique(design$group)[2L]]
  a <- first[1L]
  b <- second[1L]
  renamed <- first[2L]
  map <- stats::setNames(design$Run, design$Run)
  map[c(a, b, renamed)] <- c(b, a, paste0(renamed, "_new"))
  .uxd_rename(app, renamed, paste0(renamed, "_new"))
  .uxd_rename(app, a, "uxd_swap_hold")
  .uxd_rename(app, b, a)
  .uxd_rename(app, "uxd_swap_hold", b)
  map
}
.uxd_read <- function(dir, file) utils::read.delim(file.path(dir, file), check.names = FALSE, stringsAsFactors = FALSE)
.uxd_sums <- function(data) {
  numbers <- names(data)[vapply(data, is.numeric, logical(1))]
  sums <- rowsum(data.matrix(data[, numbers, drop = FALSE]), as.character(data$Run), na.rm = TRUE)
  sums[order(rownames(sums)), , drop = FALSE]
}
.uxd_copy <- function(app, to) {
  dir.create(to)
  file.copy(list.files(app$source_dir, full.names = TRUE,
    pattern = "^(design_matrix|contrast_strings|data_cln.*|assay_manifest|column_mapping|manifest|config)\\.(tab|txt|json|ini)$|^(aa_seq_tbl_final|fasta_metadata|uniprot_dat_cln)\\.RDS$"), to)
}
.uxd_import <- function(app, folder) {
  .uxd_tab(app)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "show_import_modal"), timeout = 120000L)
  e2e_set_input_and_idle(app$driver, e2e_input_id(app$omic, "design",
    if (identical(app$omic, "proteomics")) "import_dir_text" else "import_dir"), folder, timeout = 60000L)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_import"), timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  e2e_wait_for_step_status(app$driver, app$omic, "design_matrix", "complete", timeout = 180000L)
}
.uxd_check_page <- function(app, folder, when) {
  .uxd_tab(app)
  table <- .uxd_table(app)
  saved <- utils::read.delim(file.path(folder, "design_matrix.tab"), colClasses = "character", check.names = FALSE)
  cat("UXD", app$label, when, ": design table rows:", if (is.null(table)) "none" else nrow(table),
    "; comparisons shown:", gsub("[[:space:]]+", " ", .uxd_text(app, "defined_contrasts_display")), "\n")
  expect_false(is.null(table), info = paste(app$label, when, "no design table"))
  if (is.null(table)) return(invisible(NULL))
  cat("UXD", app$label, when, "rows:", paste0("\n  ", apply(table, 1L, paste, collapse = " | ")), "\n")
  expect_setequal(table$Run, saved$Run)
  for (column in intersect(c("group", "factor1", "replicates"), names(saved))) {
    expect_identical(as.character(table[[column]][match(saved$Run, table$Run)]), saved[[column]],
      info = paste(app$label, when, column))
  }
  shown <- .uxd_text(app, "defined_contrasts_display")
  for (group in unique(saved$group)) expect_true(grepl(paste0("group", group), shown, fixed = TRUE), info = shown)
  info <- paste(.uxd_text(app, "session_info"), .uxd_text(app, "contrast_factors_info"),
    .uxd_text(app, "available_factors_display"))
  cat("UXD", app$label, when, "information:", gsub("[[:space:]]+", " ", info), "\n")
  .uxd_set(app, "main_tabs", "Contrasts")
  choices <- e2e_selectize_option_values(app$driver, .uxd_builder(app, "contrast_group1"), timeout = 60000L)
  cat("UXD", app$label, when, "groups offered:", paste(choices, collapse = ", "), "\n")
  expect_true(all(unique(saved$group) %in% choices))
  invisible(table)
}
.uxd_import_status <- function(app) {
  text <- app$driver$get_js(sprintf("(document.getElementById(%s)||{}).innerText || ''",
    jsonlite::toJSON(e2e_input_id(app$omic, "import", "import_status"), auto_unbox = TRUE)))
  cat("UXD", app$label, "import tab status:", gsub("[[:space:]]+", " ", text), "\n")
  text
}
.uxd_qc_undo_export <- function(app, lane_id) {
  driver <- app$driver
  qc <- function(input) e2e_input_id("proteomics", "qc", input)
  if (lane_id == "prot_dia_limpa") {
    e2e_run_prot_dia_limpa_qc(driver, timeout = 300000L)
    e2e_click_input_id(driver, qc("protein_qc-peptide_count-revert_peptide_count"), timeout = 120000L)
    e2e_wait_for_r6_state(driver, "proteomics", "protein_normalised", timeout = 180000L)
    cat("UXD", app$label, "undo: back to protein_normalised\n")
    e2e_click_input_id(driver, qc("protein_qc-peptide_count-apply_peptide_count"), timeout = 120000L)
    e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 180000L)
    e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 300000L)
  } else {
    if (lane_id == "prot_dia") e2e_run_prot_dia_qc(driver, timeout = 300000L) else
      e2e_run_prot_protein_qc(driver, timeout = 180000L)
    e2e_click_input_id(driver, qc("protein_qc-replicate_filter-revert_protein_replicate_filter"), timeout = 120000L)
    e2e_wait_for_r6_state(driver, "proteomics", "duplicates_removed", timeout = 180000L)
    cat("UXD", app$label, "undo: back to duplicates_removed\n")
    e2e_trigger_action_input_id(driver, qc("protein_qc-replicate_filter-apply_protein_replicate_filter"),
      timeout = 120000L)
    e2e_wait_for_r6_state(driver, "proteomics", "protein_replicate_filtered", timeout = 180000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_run_prot_normalization_export(driver, timeout = 240000L)
  }
  e2e_wait_for_idle(driver, timeout = 240000L)
  expect_true(any(grepl("^session_state_.*[.]RDS$|filtered", list.files(app$source_dir, recursive = TRUE))),
    info = paste(list.files(app$source_dir, recursive = TRUE), collapse = ", "))
  cat("UXD", app$label, "files after the session export:", paste(list.files(app$source_dir), collapse = ", "), "\n")
}
.uxd_proteomics <- function(lane_id) {
  skip_if_no_e2e_browser()
  if (identical(lane_id, "prot_dia_limpa")) skip_if_not_installed("limpa")
  lane <- read_e2e_manifest()[[lane_id]]
  saved <- file.path(tempdir(), paste0("uxd-saved-", lane_id, "-", Sys.getpid()))
  held <- new.env(parent = emptyenv())

  first <- .uxd_start(paste0("UXD-", lane_id), "proteomics")
  e2e_with_failure_artifacts(first$driver, first$label, {
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(dirname(dirname(dirname(first$source_dir))), first$label))
    e2e_wait_for_selector(first$driver, "prot-import-process", timeout = 180000L)
    e2e_wait_for_idle(first$driver, timeout = 180000L)
    e2e_upload_lane_inputs(first$driver, lane)
    if (identical(lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(first$driver,
      e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(first$driver, "proteomics")
    e2e_wait_for_step_status(first$driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    .uxd_design(first, lane)
    original <- .uxd_sums(.uxd_read(first$source_dir, "data_cln.tab"))
    held$map <- .uxd_rename_and_swap(first)
    .uxd_save(first)
    after <- .uxd_sums(.uxd_read(first$source_dir, "data_cln.tab"))
    expect_setequal(rownames(after), unname(held$map))
    expect_equal(after[held$map[rownames(original)], ], original, ignore_attr = TRUE)
    held$sums <- after
    held$design <- .uxd_read(first$source_dir, "design_matrix.tab")
    .uxd_copy(first, saved)
  })
  e2e_stop_driver(first$driver)

  second <- .uxd_start(paste0("UXDB-", lane_id), "proteomics")
  e2e_with_failure_artifacts(second$driver, second$label, {
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(dirname(dirname(dirname(second$source_dir))), second$label))
    .uxd_import(second, saved)
    .uxd_check_page(second, saved, "after the folder import")
    expect_false(grepl("imported successfully", .uxd_import_status(second), fixed = TRUE))
    # Undo on the Design page: the reset returns to the folder's samples, unassigned; importing again restores them.
    .uxd_tab(second)
    .uxd_set(second, "main_tabs", "Settings")
    .uxd_click(second, "reset_changes")
    e2e_click_input_id(second$driver, .uxd_builder(second, "confirm_reset"), timeout = 60000L)
    e2e_wait_for_idle(second$driver, timeout = 120000L)
    reset <- .uxd_table(second)
    cat("UXD", second$label, "after Reset: rows", if (is.null(reset)) "none" else nrow(reset), "\n")
    expect_setequal(reset$Run, held$design$Run)
    .uxd_import(second, saved)
    .uxd_check_page(second, saved, "after importing again")
    # Saving again writes the same design and values, by sample name.
    .uxd_save(second)
    again <- .uxd_read(second$source_dir, "design_matrix.tab")
    cat("UXD", second$label, "saved again: rows", nrow(again), "\n")
    expect_equal(again[order(again$Run), ], held$design[order(held$design$Run), ], ignore_attr = TRUE)
    expect_equal(.uxd_sums(.uxd_read(second$source_dir, "data_cln.tab")), held$sums)
    .uxd_qc_undo_export(second, lane_id)
    .uxd_check_page(second, saved, "after QC and the export")
  })
}
.uxd_other <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  saved <- file.path(tempdir(), paste0("uxd-saved-", lane_id, "-", Sys.getpid()))
  first <- .uxd_start(paste0("UXD-", lane_id), omic)
  e2e_with_failure_artifacts(first$driver, first$label, {
    if (identical(omic, "transcriptomics")) {
      e2e_upload_file(first$driver, e2e_input_id(omic, "import", "assay1_file_std"), e2e_lane_seed_path(lane))
      e2e_wait_for_idle(first$driver, timeout = 180000L)
      e2e_click_testid(first$driver, "trx-import-process", timeout = 180000L)
    } else {
      e2e_upload_lane_inputs(first$driver, lane)
      e2e_click_process_import(first$driver, omic)
    }
    e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxd_design(first, lane)
    .uxd_copy(first, saved)
  })
  e2e_stop_driver(first$driver)
  second <- .uxd_start(paste0("UXDB-", lane_id), omic)
  e2e_with_failure_artifacts(second$driver, second$label, {
    .uxd_import(second, saved)
    .uxd_check_page(second, saved, "after the folder import")
  })
}
.uxd_labels <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  saved <- file.path(tempdir(), paste0("uxd-labels-", lane_id, "-", Sys.getpid()))
  first <- .uxd_start(paste0("UXDL-", lane_id), omic)
  e2e_with_failure_artifacts(first$driver, first$label, {
    if (identical(omic, "proteomics")) {
      guiEntryInstallUniprotCache(e2e_proteomics_project_paths(dirname(dirname(dirname(first$source_dir))), first$label))
      e2e_wait_for_selector(first$driver, "prot-import-process", timeout = 180000L)
      e2e_wait_for_idle(first$driver, timeout = 180000L)
    }
    e2e_upload_lane_inputs(first$driver, lane)
    e2e_click_process_import(first$driver, omic)
    e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxd_design(first, lane)
    .uxd_copy(first, saved)
  })
  e2e_stop_driver(first$driver)
  design <- utils::read.delim(file.path(saved, "design_matrix.tab"), check.names = FALSE)
  design$donor <- stats::ave(seq_len(nrow(design)), design$group, FUN = seq_along)
  design$age <- 20 + seq_len(nrow(design))
  utils::write.table(design, file.path(saved, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  config <- readLines(file.path(saved, "config.ini"))
  config[grepl("^\\s*formula_string\\s*=", config)] <- "formula_string = ~ 0 + group + donor + age"
  writeLines(config, file.path(saved, "config.ini"))
  second <- .uxd_start(paste0("UXDLB-", lane_id), omic)
  e2e_with_failure_artifacts(second$driver, second$label, {
    if (identical(omic, "proteomics")) {
      guiEntryInstallUniprotCache(e2e_proteomics_project_paths(dirname(dirname(dirname(second$source_dir))), second$label))
    }
    .uxd_import(second, saved)
    e2e_switch_workflow_tab(second$driver, omic, if (identical(omic, "proteomics")) "differential_expression" else "de",
      timeout = 120000L)
    e2e_wait_for_idle(second$driver, timeout = 120000L)
    text <- ""
    for (attempt in 1:30) {
      text <- second$driver$get_js(
        "Array.from(document.querySelectorAll('[id$=\"-da_residual_df_lines\"]')).map(function(e){return e.innerText}).join(' ')")
      if (nzchar(text)) break
      Sys.sleep(2)
    }
    cat("UXD", second$label, "formula box:", second$driver$get_js(
      "Array.from(document.querySelectorAll('[id$=\\'-formula_string\\']')).map(function(e){return e.id+'='+e.value}).join(' | ')"),
      "\n")
    cat("UXD", second$label, "analysis page before Run:", gsub("[[:space:]]+", " ", text), "\n")
    expect_match(text, "'donor' holds numbers and is used as labels", fixed = TRUE)
    expect_match(text, "'age' is used as a number", fixed = TRUE)
  })
}
# ---- the auditor's ----
.apr_out <- function(...) { root <- utils::tail(commandArgs(trailingOnly = TRUE), 1L); d <- file.path(if (length(root) && dir.exists(root)) root else tempdir(), "apr", ...); dir.create(d, recursive = TRUE, showWarnings = FALSE); normalizePath(d) }
.apr_set <- "^(design_matrix|contrast_strings|data_cln.*|assay_manifest|column_mapping|manifest|config|ruv_control_list)\\.(tab|txt|json|ini)$|^(aa_seq_tbl_final|fasta_metadata|uniprot_dat_cln)\\.RDS$"
.apr_prot_paths <- function(app) e2e_proteomics_project_paths(dirname(dirname(dirname(app$source_dir))), app$label)
.apr_start <- function(case_id, omic, lane_id, envir = parent.frame()) {
  app <- .uxd_start(case_id, omic, envir); app$lane_id <- lane_id
  app$base <- dirname(dirname(app$source_dir)); app$paths <- list(source_dir = app$source_dir, results_dir = file.path(app$base, "results", omic), base_dir = app$base)
  if (identical(omic, "proteomics")) { p <- .apr_prot_paths(app); app$paths <- p; if (!isTRUE(.apr_no_uniprot)) guiEntryInstallUniprotCache(p) }
  app
}
.apr_data <- function(app, lane) {
  if (identical(app$omic, "transcriptomics")) {
    e2e_wait_for_idle(app$driver, timeout = 180000L); Sys.sleep(3)
    for (attempt in 1:12) { up <- try(e2e_upload_file(app$driver, e2e_input_id(app$omic, "import", "assay1_file_std"), e2e_lane_seed_path(lane)), silent = TRUE); if (!inherits(up, "try-error")) break; Sys.sleep(5) }; if (inherits(up, "try-error")) stop(up)
    e2e_wait_for_idle(app$driver, timeout = 180000L)
    e2e_click_testid(app$driver, "trx-import-process", timeout = 180000L)
  } else {
    if (identical(app$omic, "proteomics")) { e2e_wait_for_selector(app$driver, "prot-import-process", timeout = 180000L); e2e_wait_for_idle(app$driver, timeout = 180000L) }
    e2e_wait_for_idle(app$driver, timeout = 180000L); Sys.sleep(3); e2e_upload_lane_inputs(app$driver, lane)
    if (identical(app$lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(app$driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(app$driver, app$omic)
  }
  e2e_wait_for_step_status(app$driver, app$omic, "setup_import", "complete", timeout = 180000L)
}
.apr_said <- function(app, when) {
  said <- app$driver$get_js("Array.from(document.querySelectorAll('.shiny-notification, .modal-body')).map(function(e) { return e.innerText; }).join(' | ')")
  said <- gsub("[[:space:]]+", " ", said); cat("APR", app$label, when, "page says:", substr(said, 1L, 1600L), "\n"); invisible(said)
}
.apr_md5 <- function(dir) { f <- list.files(dir, pattern = .apr_set); stats::setNames(unname(tools::md5sum(file.path(dir, f))), f) }
.apr_differs <- function(a, b) { all <- union(names(a), names(b)); all[!vapply(all, function(n) identical(unname(a[n]), unname(b[n])), NA)] }
.apr_copy <- function(app, to) { unlink(to, recursive = TRUE); dir.create(to, recursive = TRUE); file.copy(list.files(app$source_dir, pattern = .apr_set, full.names = TRUE), to); to }
# sample name -> its numbers, whatever the omic's table shape
.apr_values <- function(dir) {
  design <- .uxd_read(dir, "design_matrix.tab"); runs <- as.character(design$Run); files <- list.files(dir, pattern = "^data_cln.*[.]tab$"); out <- list()
  for (file in files) { d <- .uxd_read(dir, file)
    m <- if (all(runs %in% names(d))) { id <- names(d)[[1L]]; lapply(stats::setNames(runs, runs), function(r) { v <- d[[r]]; names(v) <- d[[id]]; v[order(names(v), v)] }) } else {
      id <- intersect(c("Precursor.Id", "Stripped.Sequence", "Protein.Ids"), names(d))[[1L]]; q <- intersect(c("Precursor.Quantity", "Abundance", "Intensity"), names(d))[[1L]]
      lapply(stats::setNames(runs, runs), function(r) { k <- d$Run == r; v <- d[[q]][k]; names(v) <- d[[id]][k]; v[order(names(v), v)] }) }
    out[[file]] <- m }
  out
}
.apr_same_values <- function(now, before, map) { # map: earlier name -> name now
  all(vapply(names(before), function(f) all(vapply(names(map), function(old) isTRUE(all.equal(unname(now[[f]][[map[[old]]]]), unname(before[[f]][[old]]))) && length(before[[f]][[old]]) > 0L, NA)), NA)) }

.apr_results <- function(app, route) {
  file <- e2e_get_download(app$driver, e2e_input_id(app$omic, "da", "download_da_results"), artifact_dir = e2e_case_artifact_dir(app$label), filename = paste0(route, "-da.download"))
  if (identical(readBin(file, "raw", 2L), charToRaw("PK"))) { sheet <- paste0(file, ".xlsx"); file.copy(file, sheet, overwrite = TRUE); as.data.frame(openxlsx::read.xlsx(sheet)) } else
    utils::read.delim(file, sep = if (grepl("\t", readLines(file, n = 1L))) "\t" else ",", check.names = FALSE)
}
.apr_box <- function(app) app$driver$get_js(sprintf("(document.getElementById(%s)||{}).value", jsonlite::toJSON(e2e_input_id(app$omic, "da", "formula_string"), auto_unbox = TRUE)))
.apr_ini <- function(app) { p <- file.path(app$source_dir, "config.ini"); if (file.exists(p)) paste(grep("formula", readLines(p, warn = FALSE), value = TRUE), collapse = " / ") else "no config.ini" }
.apr_load <- function(app, route) {
  .uxm_tab(app, "da"); e2e_click_da_load_session(app$driver, app$omic); e2e_wait_for_idle(app$driver, timeout = 240000L); Sys.sleep(1)
  cat("APR", app$label, route, "box after Load Filtered Session:", .apr_box(app), "| config.ini:", .apr_ini(app), "\n")
}
.apr_da <- function(app, route) {
  .uxm_tab(app, "da"); key <- if (identical(app$omic, "proteomics")) "differential_expression" else "differential_analysis"
  e2e_click_da_run(app$driver, app$omic, timeout = 60000L)
  if (identical(app$omic, "proteomics")) e2e_click_optional_input_id(app$driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 30000L)
  e2e_wait_for_step_status(app$driver, app$omic, key, "complete", timeout = 300000L)
  out <- .apr_results(app, route)
  cat("APR", app$label, route, "after the run: box", .apr_box(app), "| config.ini:", .apr_ini(app), "| rows", nrow(out), "\n"); out
}
.apr_compare <- function(a, b, what) {
  id <- intersect(c("lipid_id", "metabolite_id", "Protein.Ids"), names(a))[[1L]]; key <- function(t) paste(t[[id]], if (is.null(t[["assay"]])) "" else t[["assay"]])
  fc <- function(t) t[[intersect(c("logFC", "log2FC"), names(t))[[1L]]]]; p <- function(t) t[[intersect(c("raw_pvalue", "P.Value"), names(t))[[1L]]]]
  both <- intersect(key(a), key(b)); i <- match(both, key(a)); j <- match(both, key(b))
  cat("APR", what, ": rows", nrow(a), "and", nrow(b), "; in both", length(both), "; comparison", unique(a$comparison), "/", unique(b$comparison), "; max |fold change difference|", format(max(abs(fc(a)[i] - fc(b)[j]), na.rm = TRUE), digits = 3),
    "; max |p difference|", format(max(abs(p(a)[i] - p(b)[j]), na.rm = TRUE), digits = 3), "\n")
  invisible(max(abs(fc(a)[i] - fc(b)[j]), na.rm = TRUE))
}
.apr_omic <- function(lane_id) switch(sub("_.*", "", lane_id), prot = "proteomics", lipid = "lipidomics", metab = "metabolomics", trx = "transcriptomics")
.apr_files <- function(app) { f <- list.files(app$base, recursive = TRUE, all.files = TRUE); f <- f[!grepl("[.]log$|/\\.", f)]; stats::setNames(unname(tools::md5sum(file.path(app$base, f))), f) }
# groups, batches by replicate as text (b1, b2, b3), the comparison and the formula, saved
.apr_batch_formula <- function(app, formula = "~ 0 + group + batch") {
  design <- .uxd_read(app$source_dir, "design_matrix.tab"); batch <- stats::ave(seq_len(nrow(design)), design$group, FUN = seq_along) %% 3 + 1
  .uxd_tab(app); .uxd_set(app, "main_tabs", "Assign Metadata")
  for (value in 1:3) { e2e_set_selectize_values(app$driver, .uxd_builder(app, "selected_runs"), as.character(design$Run[batch == value]), timeout = 60000L)
    .uxd_set(app, "batch_value", paste0("b", value)); .uxd_click(app, "assign_batch") }
  .uxd_set(app, "main_tabs", "Formula"); .uxd_set(app, "formula_string", formula)
}
# expect_match reports instead of stopping a step
expect_match <- function(object, regexp, ...) { if (!any(grepl(regexp, object, fixed = TRUE))) cat("APR did not say:", regexp, "\n"); invisible(object) }
.apr_qc_norm <- function(app) {
  if (identical(app$omic, "proteomics") && !grepl("dia", app$lane_id) && !exists("e2e_run_prot_protein_qc")) { # v0.9.0: no such step for LFQ and TMT
    e2e_wait_for_step_status(app$driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_run_prot_normalization_export(app$driver, timeout = 240000L); e2e_wait_for_idle(app$driver, timeout = 240000L)
  } else .uxm_qc_norm(app)
  Sys.sleep(2); .apr_said(app, "after normalisation and export")
}
.apr_step <- function(app, what, code) { r <- tryCatch({ force(code); "ok" }, error = function(e) paste("FAILED:", substr(gsub("[[:space:]]+", " ", conditionMessage(e)), 1, 500))); cat("APR", app$label, "step", what, r, "\n"); identical(r, "ok") }
.apr_run_all <- function(app, route) { .apr_qc_norm(app); .apr_load(app, route); .apr_da(app, route) }
# import without waiting for success
.apr_try_import <- function(app, folder) {
  .uxd_tab(app)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "show_import_modal"), timeout = 120000L)
  e2e_set_input_and_idle(app$driver, e2e_input_id(app$omic, "design", if (identical(app$omic, "proteomics")) "import_dir_text" else "import_dir"), folder, timeout = 60000L)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_import"), timeout = 120000L)
  Sys.sleep(2); e2e_wait_for_idle(app$driver, timeout = 180000L); said <- .apr_said(app, paste("after importing", basename(folder)))
  app$driver$get_js("(function(){var b=document.querySelector('.modal.in .modal-footer [data-dismiss], .modal.show .modal-footer [data-dismiss], .modal.show [data-bs-dismiss]'); if(b){b.click();} return true;})()"); Sys.sleep(1); said
}
.apr_confirm <- function(app) { for (id in c("confirm_design_resave")) e2e_click_optional_input_id(app$driver, e2e_input_id(app$omic, "design", id), timeout = 120000L); e2e_wait_for_idle(app$driver, timeout = 180000L) }
.apr_save_any <- function(app, when) { .uxd_click(app, "save_results"); Sys.sleep(2); e2e_wait_for_idle(app$driver, timeout = 180000L); said <- .apr_said(app, when); .apr_confirm(app); Sys.sleep(2); .apr_said(app, paste(when, "(settled)")); said }
# X (group A) and Y (group B) change groups on the Design page
.apr_swap_groups <- function(app) {
  design <- .uxd_read(app$source_dir, "design_matrix.tab"); groups <- unique(design$group); x <- which(design$group == groups[[1L]])[[3L]]; y <- which(design$group == groups[[2L]])[[3L]]
  .uxd_set(app, "main_tabs", "Assign Metadata")
  for (pair in list(c(x, y), c(y, x))) {
    e2e_set_selectize_values(app$driver, .uxd_builder(app, "selected_runs"), as.character(design$Run[pair[[1L]]]), timeout = 60000L)
    e2e_wait_for_input_id(app$driver, .uxd_builder(app, "replicate_start"), timeout = 60000L)
    .uxd_set(app, "replicate_start", as.integer(gsub("[^0-9]", "", design$replicates[pair[[2L]]])))
    e2e_set_selectize_values(app$driver, .uxd_builder(app, "factor1_select"), as.character(design$group[pair[[2L]]]), timeout = 60000L, multiple = FALSE)
    .uxd_click(app, "assign_metadata")
  }
  want <- stats::setNames(as.character(design$group), design$Run); want[c(x, y)] <- want[c(y, x)]; cat("APR", app$label, "groups exchanged on the page:", names(want)[c(x, y)], "\n"); want
}
.apr_check_values <- function(what, now, before, map) { ok <- .apr_same_values(now, before, map); cat("APR", what, "values by sample name:", if (ok) "the same" else "DIFFERENT", "\n"); expect_true(ok, info = what) }
.apr_check_groups <- function(what, dir, want) { d <- .uxd_read(dir, "design_matrix.tab"); ok <- setequal(d$Run, names(want)) && identical(unname(want[as.character(d$Run)]), as.character(d$group)); cat("APR", what, "groups by sample name:", if (ok) "as wanted" else "DIFFERENT", "\n"); expect_true(ok, info = what) }
# Case 8: a folder opened in a new project and saved without a change
.apr_case8 <- function(lane_id) test_that(paste("APR8", lane_id), {
  skip_if_no_e2e_browser(); if (identical(lane_id, "prot_dia_limpa")) skip_if_not_installed("limpa")
  lane <- read_e2e_manifest()[[lane_id]]; omic <- .apr_omic(lane_id); F1 <- file.path(tempdir(), paste0("apr8-F1-", lane_id)); typed <- NULL
  a <- .apr_start(paste0("APR8A-", lane_id), omic, lane_id)
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); if (omic == "proteomics") { .uxd_rename_and_swap(a); .uxd_save(a) }; .apr_copy(a, F1); if (omic != "transcriptomics") typed <- .apr_run_all(a, "typed") })
  e2e_stop_driver(a$driver); m1 <- .apr_md5(F1)
  b <- .apr_start(paste0("APR8B-", lane_id), omic, lane_id)
  e2e_with_failure_artifacts(b$driver, b$label, {
    .uxd_import(b, F1); .apr_said(b, "after the import"); .uxd_check_page(b, F1, "after the import"); m2 <- .apr_md5(b$source_dir)
    cat("APR", b$label, "files that differ from the folder after the import:", paste(.apr_differs(m1, m2), collapse = ", "), "| kept:", paste(list.files(b$source_dir, pattern = "^earlier"), collapse = ", "), "\n")
    .uxd_tab(b); .apr_save_any(b, "after saving unchanged"); m3 <- .apr_md5(b$source_dir); d <- .apr_differs(m1, m3)
    cat("APR", b$label, "files that differ from the folder after the unchanged save:", paste(d, collapse = ", "), "| kept:", paste(list.files(b$source_dir, pattern = "^earlier"), collapse = ", "), "\n")
    for (f in intersect(d, names(m1))) if (f %in% names(m3) && !grepl("RDS$", f)) { x <- readLines(file.path(F1, f), warn = FALSE); y <- readLines(file.path(b$source_dir, f), warn = FALSE); cat("APR", b$label, f, "lines", length(x), length(y), "\n   folder:", head(setdiff(x, y), 6), "\n   now:", head(setdiff(y, x), 6), "\n") }
    run <- .uxd_read(F1, "design_matrix.tab")$Run; .apr_check_values(b$label, .apr_values(b$source_dir), .apr_values(F1), stats::setNames(as.character(run), run))
    .uxd_check_page(b, F1, "after the unchanged save")
    if (omic != "transcriptomics") .apr_compare(typed, .apr_run_all(b, "folder"), paste(b$label, "typed against folder"))
  })
})
# Case 5: a folder opened in a new project, the design changed there, saved, and that folder opened in another project
.apr_case5 <- function(lane_id) test_that(paste("APR5", lane_id), {
  skip_if_no_e2e_browser(); if (identical(lane_id, "prot_dia_limpa")) skip_if_not_installed("limpa")
  lane <- read_e2e_manifest()[[lane_id]]; omic <- .apr_omic(lane_id); F1 <- file.path(tempdir(), paste0("apr5-F1-", lane_id)); F2 <- file.path(tempdir(), paste0("apr5-F2-", lane_id)); changed <- NULL
  a <- .apr_start(paste0("APR5A-", lane_id), omic, lane_id)
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .apr_copy(a, F1) }); e2e_stop_driver(a$driver); v1 <- .apr_values(F1); map <- want <- NULL
  b <- .apr_start(paste0("APR5B-", lane_id), omic, lane_id)
  e2e_with_failure_artifacts(b$driver, b$label, {
    .uxd_import(b, F1); .uxd_check_page(b, F1, "after the import"); if (omic == "proteomics") { map <- .uxd_rename_and_swap(b); .apr_save_any(b, "after the rename and swap") } else { run <- as.character(.uxd_read(F1, "design_matrix.tab")$Run); map <- stats::setNames(run, run) }
    .apr_check_values(paste(b$label, "after rename and swap:"), .apr_values(b$source_dir), v1, map)
    design1 <- .uxd_read(F1, "design_matrix.tab"); .apr_check_groups(paste(b$label, "after rename and swap:"), b$source_dir, stats::setNames(as.character(design1$group), map[as.character(design1$Run)]))
    want <- .apr_swap_groups(b); .apr_save_any(b, "after the exchange of groups")
    .apr_check_values(paste(b$label, "after the exchange of groups:"), .apr_values(b$source_dir), v1, map); .apr_check_groups(paste(b$label, "after the exchange of groups:"), b$source_dir, want)
    .apr_copy(b, F2); .uxd_check_page(b, F2, "after the exchange of groups"); if (omic != "transcriptomics") changed <- .apr_run_all(b, "changed")
  }); e2e_stop_driver(b$driver)
  c <- .apr_start(paste0("APR5C-", lane_id), omic, lane_id)
  e2e_with_failure_artifacts(c$driver, c$label, {
    .uxd_import(c, F2); .uxd_check_page(c, F2, "reopened"); .apr_check_values(paste(c$label, "reopened:"), .apr_values(c$source_dir), v1, map); .apr_check_groups(paste(c$label, "reopened:"), c$source_dir, want)
    if (omic != "transcriptomics") .apr_compare(changed, .apr_run_all(c, "reopened"), paste(c$label, "changed against reopened"))
  })
})
# Texts: files that cannot be replaced, a folder that cannot be written
.apr_case_lock <- function(lane_id) test_that(paste("APRL", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; omic <- .apr_omic(lane_id); F1 <- file.path(tempdir(), paste0("aprl-F1-", lane_id))
  a <- .apr_start(paste0("APRL-", lane_id), omic, lane_id); sudo <- function(...) { s <- system2("sudo", c("-n", ...), stdout = TRUE, stderr = TRUE); cat("APR sudo", ..., ":", attr(s, "status") %||% 0L, s, "\n") }
  on.exit({ sudo("chattr", "-R", "-i", a$source_dir); Sys.chmod(a$source_dir, "0755") }, add = TRUE)
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .apr_copy(a, F1); state <- function(when, before) { now <- .apr_md5(a$source_dir); cat("APR", a$label, when, "files changed:", paste(.apr_differs(before, now), collapse = ", "), "| left over:", paste(list.files(a$source_dir, pattern = "^(design-write|earlier)"), collapse = ", "), "\n"); now }
    d <- .uxd_read(F1, "design_matrix.tab"); names2 <- c(d$Run[d$group == unique(d$group)[1]][1], d$Run[d$group == unique(d$group)[2]][1]); d$group[match(names2, d$Run)] <- d$group[rev(match(names2, d$Run))]
    utils::write.table(d, file.path(F1, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    m <- .apr_md5(a$source_dir)
    for (file in c("design_matrix.tab", grep("^data_cln", names(m), value = TRUE)[[1L]], "config.ini")) { path <- file.path(a$source_dir, file); sudo("chattr", "+i", path)
      .apr_step(a, paste("import with", file, "locked"), .apr_try_import(a, F1)); m <- state(paste("import with", file, "locked:"), m)
      .apr_step(a, paste("page with", file, "locked"), { .uxd_tab(a); t <- .uxd_table(a); cat("APR", a$label, "page groups:", paste(t$Run, t$group, collapse = "; "), "\n") }); sudo("chattr", "-i", path) }
    want <- NULL; .apr_step(a, "exchange groups", want <- .apr_swap_groups(a)); path <- file.path(a$source_dir, "design_matrix.tab"); sudo("chattr", "+i", path)
    .apr_step(a, "save while locked", .apr_save_any(a, "after saving while design_matrix.tab is locked")); m <- state("save while locked:", m); sudo("chattr", "-i", path)
    Sys.chmod(a$source_dir, "0555"); .apr_step(a, "save in a read-only folder", .apr_save_any(a, "after saving in a read-only folder")); m <- state("save in a read-only folder:", m)
    .apr_step(a, "import into a read-only folder", .apr_try_import(a, F1)); m <- state("import into a read-only folder:", m); Sys.chmod(a$source_dir, "0755")
    .apr_step(a, "save again once writable", { .uxd_tab(a); .apr_save_any(a, "after saving once writable") }); m <- state("save once writable:", m); print(.uxd_read(a$source_dir, "design_matrix.tab")[, c("Run", "group")])
  }); expect_true(TRUE)
})
# A formula-only save after normalisation, then normalised again, exported and loaded
.apr_case_renorm <- function(lane_id) test_that(paste("APRN", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; omic <- .apr_omic(lane_id); a <- .apr_start(paste0("APRN-", lane_id), omic, lane_id)
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .apr_batch_formula(a); .uxd_save(a); cat("APR", a$label, "config.ini:", .apr_ini(a), "\n"); .apr_qc_norm(a)
    .uxd_tab(a); .uxd_set(a, "main_tabs", "Formula"); .uxd_set(a, "formula_string", "~ 0 + group"); .apr_save_any(a, "after the formula-only save"); cat("APR", a$label, "config.ini:", .apr_ini(a), "\n")
    .apr_step(a, "normalise again and export", { if (omic == "proteomics") e2e_run_prot_normalization_export(a$driver, timeout = 240000L) else if (omic == "lipidomics") e2e_run_lipid_normalization_export(a$driver, timeout = 240000L) else e2e_run_metab_normalization_export(a$driver, timeout = 240000L); e2e_wait_for_idle(a$driver, timeout = 240000L); Sys.sleep(3) })
    .apr_said(a, "after the second normalisation"); .apr_load(a, "renormalised"); got <- .apr_da(a, "renormalised"); cat("APR", a$label, if (identical(.apr_box(a), "~ 0 + group")) "KEPT the formula of the Design page" else "WENT BACK to the earlier formula", "\n")
    .uxd_tab(a); .uxd_set(a, "main_tabs", "Formula"); .uxd_set(a, "formula_string", "~ 0 + group + batch"); .apr_save_any(a, "after returning to batch"); .apr_step(a, "with batch", { .uxm_tab(a, "da"); cat("APR", a$label, "box:", .apr_box(a), "\n"); with <- .apr_da(a, "with batch"); .apr_compare(got, with, paste(a$label, "after normalising again (design ~ 0 + group) against ~ 0 + group + batch")); .uxd_tab(a); .uxd_set(a, "main_tabs", "Formula"); .uxd_set(a, "formula_string", "~ 0 + group"); .apr_save_any(a, "back to group only"); .uxm_tab(a, "da"); cat("APR", a$label, "box:", .apr_box(a), "\n"); .apr_compare(got, .apr_da(a, "group only"), paste(a$label, "after normalising again (design ~ 0 + group) against ~ 0 + group")) })
  })
})
# ---- second round: projects and folders of earlier versions, folders of another omic ----
.apr_branch <- c(v090 = "audit-designio-1225-o90", v091 = "audit-designio-1225-o91", v092 = "audit-designio-1225-o92", stag = "audit-designio-1225-ost")
# the made-up project of `lane_id` as `version` writes it: folder/, project/<label>/, da.tsv. "head": the design folder only, from the
# files beside this test. An earlier version is fetched (public repository) and its own app makes the project in its own process.
.apr_fixture <- function(version, lane_id) {
  to <- file.path(tempdir(), paste0("fx-", version, "-", lane_id)); if (dir.exists(to)) return(to)
  if (identical(version, "head")) { dir.create(to); utils::untar(testthat::test_path("apr-fixtures", paste0(version, "-", lane_id, ".tar.gz")), exdir = to, tar = "internal"); return(to) }
  pkg <- file.path(tempdir(), paste0("src-", version)); out <- file.path(tempdir(), paste0("made-", version, "-", lane_id)); dir.create(out)
  if (!dir.exists(pkg)) withr::with_envvar(c(GIT_LFS_SKIP_SMUDGE = "1"), system2("git", c("clone", "-q", "--depth", "1", "--branch", .apr_branch[[version]], "https://github.com/APAF-bioinformatics/MultiScholaR.git", pkg)))
  script <- tempfile(fileext = ".R"); writeLines(c("a <- commandArgs(trailingOnly = TRUE)", "suppressMessages(pkgload::load_all(a[[1L]], quiet = TRUE, export_all = TRUE, helpers = TRUE))", "testthat::test_file(a[[2L]], reporter = 'summary', stop_on_failure = FALSE)"), script)
  said <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script, pkg, file.path(pkg, "tests", "testthat", paste0("test-e2e-apr-proj-", gsub("_", "-", lane_id), ".R")), out), stdout = TRUE, stderr = TRUE))
  cat("APR made by", version, ":", "\n"); cat(paste0("   ", substr(grep("APR", said, value = TRUE), 1, 330)), sep = "\n"); if (!any(grepl("project holds", said))) cat(utils::tail(said, 30), sep = "\n")
  made <- file.path(out, "apr", lane_id); for (hidden in rev(list.files(made, pattern = "^DOT[.]", recursive = TRUE, include.dirs = TRUE))) file.rename(file.path(made, hidden), file.path(made, dirname(hidden), sub("^DOT", "", basename(hidden))))
  file.rename(made, to); to
}
.apr_old_da <- function(fx) { f <- file.path(fx, "da.tsv"); if (file.exists(f)) utils::read.delim(f, check.names = FALSE) }
.apr_old_values <- function(app, fx) { run <- as.character(.uxd_read(file.path(fx, "folder"), "design_matrix.tab")$Run); .apr_check_values(app$label, .apr_values(app$source_dir), .apr_values(file.path(fx, "folder")), stats::setNames(run, run)) }
.apr_old_folder <- function(version, lane_id) test_that(paste("APRF", version, lane_id), {
  skip_if_no_e2e_browser(); fx <- .apr_fixture(version, lane_id); omic <- .apr_omic(lane_id)
  a <- .apr_start(paste0("APRF-", gsub("[.]", "", version), "-", lane_id), omic, lane_id)
  e2e_with_failure_artifacts(a$driver, a$label, {
    said <- .apr_try_import(a, file.path(fx, "folder")); expect_false(grepl("Error during import", said)); e2e_wait_for_step_status(a$driver, omic, "design_matrix", "complete", timeout = 60000L)
    .uxd_check_page(a, file.path(fx, "folder"), "old folder"); .apr_old_values(a, fx); cat("APR", a$label, "config.ini:", .apr_ini(a), "\n")
    if (omic != "transcriptomics") { got <- .apr_run_all(a, "old folder"); old <- .apr_old_da(fx); if (!is.null(old)) .apr_compare(old, got, paste(a$label, "old version against the head, folder")) }
  })
})
.apr_old_project <- function(version, lane_id) test_that(paste("APRP", version, lane_id), {
  skip_if_no_e2e_browser(); fx <- .apr_fixture(version, lane_id); omic <- .apr_omic(lane_id); label <- list.files(file.path(fx, "project"))[[1L]]
  root <- file.path(tempdir(), paste0("open-", version, "-", lane_id)); dir.create(root); file.copy(file.path(fx, "project", label), root, recursive = TRUE)
  driver <- e2e_new_app_driver(case_id = paste0("APRP-", version, "-", lane_id), launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L); withr::defer(e2e_stop_driver(driver))
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L); e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L); e2e_complete_project_setup(driver, label, root, timeout = 60000L)
  e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
  a <- list(driver = driver, omic = omic, lane_id = lane_id, label = paste0("APRP-", version, "-", lane_id), base = file.path(root, label), source_dir = file.path(root, label, "scripts", omic))
  if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, label))
  e2e_with_failure_artifacts(driver, a$label, {
    m <- .apr_md5(a$source_dir)
    if (omic != "transcriptomics") { .apr_step(a, "load the old session", .apr_load(a, "old project")); .apr_said(a, "after loading the old session")
      got <- NULL; .apr_step(a, "run", got <- .apr_da(a, "old project")); old <- .apr_old_da(fx); if (!is.null(old) && !is.null(got)) .apr_compare(old, got, paste(a$label, "old version against the head, session")) }
    .apr_step(a, "import the project's own folder", { .apr_try_import(a, a$source_dir); .uxd_check_page(a, file.path(fx, "folder"), "own folder"); .apr_old_values(a, fx) })
    cat("APR", a$label, "design files changed by all this:", paste(.apr_differs(m, .apr_md5(a$source_dir)), collapse = ", "), "| config.ini:", .apr_ini(a), "| kept:", paste(list.files(a$source_dir, "^earlier"), collapse = ", "), "\n")
    .apr_step(a, "change the design and save", { .uxd_tab(a); run <- as.character(.uxd_read(a$source_dir, "design_matrix.tab")$Run); map <- stats::setNames(run, run)
      if (omic == "proteomics") { map <- .uxd_rename_and_swap(a); .apr_save_any(a, "after rename and swap in the old project") }; want <- .apr_swap_groups(a); .apr_save_any(a, "after the exchange of groups in the old project")
      .apr_check_values(paste(a$label, "after the changes:"), .apr_values(a$source_dir), .apr_values(file.path(fx, "folder")), map); .apr_check_groups(paste(a$label, "after the changes:"), a$source_dir, want) })
  }); expect_true(TRUE)
})
.apr_page <- function(app) { .uxd_tab(app); t <- .uxd_table(app); if (is.null(t)) "empty" else paste(t$Run, t$group, collapse = "; ") }
# folders of other omics into a project with a saved design
.apr_other <- function(target) test_that(paste("APRO", target), {
  skip_if_no_e2e_browser(); omic <- .apr_omic(target); lane <- read_e2e_manifest()[[target]]; a <- .apr_start(paste0("APRO-", target), omic, target)
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); m <- .apr_files(a); page <- .apr_page(a)
    for (from in c("trx_screen", "lipid_canonical", "metab_lc", "prot_tmt", "prot_lfq", "prot_dia")) for (mapping in c(TRUE, FALSE)) {
      if (identical(from, target) || (identical(.apr_omic(from), omic) && omic != "proteomics") || (!mapping && .apr_omic(from) == "proteomics") || (from == "prot_tmt" && omic != "proteomics")) next
      f <- file.path(tempdir(), paste0("of-", target, "-", from, "-", mapping)); dir.create(f); file.copy(list.files(file.path(.apr_fixture("head", from), "folder"), full.names = TRUE), f); if (!mapping) unlink(file.path(f, "column_mapping.json"))
      cat("\nAPR", a$label, "<-", from, if (mapping) "" else "(no column_mapping.json)", "\n"); .apr_step(a, "import", .apr_try_import(a, f)); Sys.sleep(1); now <- .apr_files(a); p2 <- .apr_page(a)
      cat("APR", a$label, "<-", from, if (mapping) "" else "(no mapping)", ": files changed:", paste(.apr_differs(m, now), collapse = ", "), "| page", if (identical(page, p2)) "as before" else paste("CHANGED:", substr(p2, 1, 200)), "\n")
      m <- now; page <- p2
    }
  }); expect_true(TRUE)
})
# a DIA folder into an LFQ project with finished results
.apr_dia_into_lfq <- function() test_that("APR DIA folder into a finished LFQ project", {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[["prot_lfq"]]; a <- .apr_start("APRX", "proteomics", "prot_lfq"); F <- file.path(.apr_fixture("head", "prot_dia"), "folder")
  tree <- function(when) { f <- .apr_files(a); cat("APR", a$label, when, "results:", length(grep("^results/", names(f))), "files;", paste(utils::head(grep("^results/.*(DA|de_|da_|volcano|differential)", names(f), value = TRUE), 6), collapse = ", "), "| scripts:", paste(basename(grep("^scripts/proteomics/[^/]*$", names(f), value = TRUE)), collapse = ", "), "\n"); f }
  tabs <- function(when) { d <- e2e_state_digest(a$driver); s <- vapply(c("setup_import", "design_matrix", "quality_control", "normalization", "differential_expression", "enrichment_analysis", "session_summary"), function(k) as.character(e2e_digest_step_status(d, "proteomics", k) %||% "none"), ""); cat("APR", a$label, when, "tabs:", paste(names(s), s, collapse = "; "), "| type", .apr_digest_type(d), "\n") }
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); first <- .apr_run_all(a, "LFQ"); m <- tree("before"); tabs("before")
    said <- .apr_try_import_keep(a, F); tabs("after pressing Import"); m2 <- tree("after pressing Import"); cat("APR", a$label, "changed so far:", paste(.apr_differs(m, m2), collapse = ", "), "\n")
    .apr_confirm(a); Sys.sleep(3); .apr_said(a, "after confirming"); tabs("after confirming"); m3 <- tree("after confirming"); cat("APR", a$label, "changed after confirming:", paste(.apr_differs(m2, m3), collapse = ", "), "\n")
    cat("APR", a$label, "page:", .apr_page(a), "| box:", .apr_box(a), "\n"); print(utils::head(.uxd_read(a$source_dir, "data_cln.tab"), 2)); cat(grep("workflow_type", readLines(file.path(a$source_dir, "config.ini")), value = TRUE), "\n")
    .apr_step(a, "analysis page", { .uxm_tab(a, "da"); cat("APR", a$label, "analysis page text:", substr(gsub("[[:space:]]+", " ", a$driver$get_js("(document.querySelector('.tab-pane.active [id*=-da-], .tab-pane.active')||{}).innerText")), 1, 900), "\n") })
    .apr_step(a, "load the filtered session after the import", { .apr_load(a, "after the DIA folder"); .apr_said(a, "after loading the session") })
    .apr_step(a, "summary", { .uxm_tab(a, "summary"); cat("APR", a$label, "summary text:", substr(gsub("[[:space:]]+", " ", a$driver$get_js("document.body.innerText")), 1, 1500), "\n") })
    a$lane_id <- "prot_dia"; .apr_step(a, "DIA steps in the same project", { second <- .apr_run_all(a, "DIA"); old <- .apr_old_da(.apr_fixture("head", "prot_dia")); if (!is.null(old)) .apr_compare(old, second, "DIA in the former LFQ project against a DIA project") }); m4 <- tree("after the DIA analysis"); tabs("after the DIA analysis")
    cat("APR", a$label, "result files of the LFQ analysis unchanged after the DIA analysis:", paste(utils::head(grep("^results", names(m)[m == m4[names(m)] & !is.na(m4[names(m)])], value = TRUE), 25), collapse = ", "), "\n")
  }); expect_true(TRUE)
})
.apr_digest_type <- function(d) paste(unlist(d$workflow_types), collapse = ",")
.apr_try_import_keep <- function(app, folder) {
  .uxd_tab(app); e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "show_import_modal"), timeout = 120000L)
  e2e_set_input_and_idle(app$driver, e2e_input_id(app$omic, "design", if (identical(app$omic, "proteomics")) "import_dir_text" else "import_dir"), folder, timeout = 60000L)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_import"), timeout = 120000L); Sys.sleep(3); e2e_wait_for_idle(app$driver, timeout = 180000L); .apr_said(app, "after pressing Import (nothing confirmed)")
}
# ---- third round: a proteomics folder of another type into a project whose design was saved ----
.apr_tabs_now <- function(a, when) { d <- e2e_state_digest(a$driver); s <- vapply(c("design_matrix", "quality_control", "normalization", "differential_expression", "session_summary"), function(k) as.character(e2e_digest_step_status(d, "proteomics", k) %||% "none"), ""); cat("APR", a$label, when, "steps:", paste(names(s), s, collapse = "; "), "\n") }
.apr_qc_page <- function(a, when) { e2e_switch_workflow_tab(a$driver, "proteomics", "quality_control"); Sys.sleep(2); e2e_wait_for_idle(a$driver, timeout = 120000L); cat("APR", a$label, when, "QC page:", substr(gsub("[[:space:]]+", " ", a$driver$get_js("(document.querySelector('[id$=dynamic_qc_tabs]')||{}).innerText||'none'")), 1, 500), "\n") }
.apr_type_change <- function(from, to, finished = FALSE) test_that(paste("APR", to, "folder into a", from, "project"), {
  skip_if_no_e2e_browser(); m <- read_e2e_manifest(); a <- .apr_start(paste0("APRY-", from, "-", to, if (finished) "-finished"), "proteomics", from); F <- file.path(.apr_fixture("head", to), "folder"); old <- .apr_old_da(.apr_fixture("head", to))
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, m[[from]]); .uxd_design(a, m[[from]]); if (finished) .apr_run_all(a, from); .apr_tabs_now(a, "before"); .apr_qc_page(a, "before")
    .apr_try_import_keep(a, F); .apr_confirm(a); Sys.sleep(5); .apr_said(a, "after confirming"); .apr_tabs_now(a, "after the import"); .apr_qc_page(a, "after the import")
    if (finished) .apr_step(a, "summary page", { r <- try(e2e_run_prot_summary_report(a$driver, m[[from]], a$base, basename(a$base), case_id = a$label), silent = TRUE); cat("APR", a$label, "summary run:", if (inherits(r, "try-error")) substr(gsub("[[:space:]]+", " ", r), 1, 400) else paste("report made:", r), "\n"); .apr_said(a, "after the summary steps")
      f <- list.files(a$base, recursive = TRUE); cat("APR", a$label, "summary files:", paste(utils::head(grep("results_summary|study_param|report", f, value = TRUE), 40), collapse = ", "), "\n")
      s <- grep("study_parameters", list.files(a$base, recursive = TRUE, full.names = TRUE), value = TRUE); for (x in utils::head(s, 1)) cat("APR", a$label, "study parameters:", paste(utils::head(grep("workflow|type|sample|group|formula", readLines(x, warn = FALSE), ignore.case = TRUE, value = TRUE), 25), collapse = " / "), "\n")
      d <- grep("results_summary.*design_matrix", list.files(a$base, recursive = TRUE, full.names = TRUE), value = TRUE); for (x in d) cat("APR", a$label, "published design has", nrow(utils::read.delim(x)), "samples\n") })
    b <- a; b$lane_id <- to; .apr_step(a, paste(to, "QC and analysis in the same session"), { got <- .apr_run_all(b, "same session"); if (!is.null(old)) .apr_compare(old, got, paste(a$label, "same session against a", to, "project")) }); .apr_tabs_now(a, "at the end")
  })
  e2e_stop_driver(a$driver); driver <- e2e_new_app_driver(case_id = paste0(a$label, "-again"), launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L); withr::defer(e2e_stop_driver(driver))
  e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L); e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L); e2e_complete_project_setup(driver, basename(a$base), dirname(a$base), timeout = 60000L); e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
  b <- a; b$driver <- driver; b$lane_id <- to; b$label <- paste0(a$label, "-again")
  e2e_with_failure_artifacts(driver, b$label, { .apr_step(b, "own folder", { .apr_try_import(b, b$source_dir); .apr_tabs_now(b, "after its own folder") }); .apr_step(b, "run", { got <- .apr_run_all(b, "new session"); if (!is.null(old)) .apr_compare(old, got, paste(b$label, "against a", to, "project")) }) })
  expect_true(TRUE)
})
# ---- the Design page of a finished project that is opened again ----
.apr_reopen <- function(a, suffix) {
  driver <- e2e_new_app_driver(case_id = paste0(a$label, suffix), launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  e2e_wait_for_selector(driver, paste0("tile-", a$omic), timeout = 60000L); e2e_select_omics(driver, a$omic, assert_digest = TRUE, timeout = 60000L); e2e_complete_project_setup(driver, basename(a$base), dirname(a$base), timeout = 60000L); e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
  b <- a; b$driver <- driver; b$label <- paste0(a$label, suffix); b
}
.apr_design_again <- function(lane_id) test_that(paste("APRD", lane_id), {
  skip_if_no_e2e_browser(); m <- read_e2e_manifest(); omic <- .apr_omic(lane_id); a <- .apr_start(paste0("APRD-", lane_id), omic, lane_id)
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, m[[lane_id]]); .uxd_design(a, m[[lane_id]]); .apr_run_all(a, "first"); cat("APR", a$label, "page in the first session:", .apr_page(a), "\n") }); e2e_stop_driver(a$driver)
  b <- .apr_reopen(a, "-loaded"); .apr_step(b, "loaded session", { .apr_load(b, "again"); cat("APR", b$label, "page after Load Filtered Session:", .apr_page(b), "\n"); .apr_try_import(b, b$source_dir); cat("APR", b$label, "page after importing its own folder:", .apr_page(b), "\n") }); e2e_stop_driver(b$driver)
  b <- .apr_reopen(a, "-folder"); .apr_step(b, "own folder only", { .apr_try_import(b, b$source_dir); cat("APR", b$label, "page after importing its own folder, no session loaded:", .apr_page(b), "\n") }); e2e_stop_driver(b$driver)
  expect_true(TRUE)
})
.apr_load_again <- function(lane_id, times = 3L) test_that(paste("APRE", lane_id), {
  skip_if_no_e2e_browser(); m <- read_e2e_manifest(); omic <- .apr_omic(lane_id); a <- .apr_start(paste0("APRE-", lane_id), omic, lane_id)
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, m[[lane_id]]); .uxd_design(a, m[[lane_id]]); .apr_run_all(a, "first") }); e2e_stop_driver(a$driver)
  for (i in seq_len(times)) { b <- .apr_reopen(a, paste0("-", i)); .apr_step(b, "loaded session", { .apr_load(b, "again"); .apr_said(b, "after loading"); Sys.sleep(5); .apr_said(b, "5 s later"); cat("APR", b$label, "page:", .apr_page(b), "\n"); .apr_try_import(b, b$source_dir); cat("APR", b$label, "page after importing its own folder:", .apr_page(b), "\n")
    got <- NULL; .apr_step(b, "analysis", got <- .apr_da(b, "after that")) }); e2e_stop_driver(b$driver) }
  expect_true(TRUE)
})
# ---- third audit: formulas of a reopened session, config.ini beside a session, refusals ----
.apr_watch <- function(a) a$driver$get_js("(function(){ if(window.aprLog) return true; window.aprLog=[]; new MutationObserver(function(ms){ms.forEach(function(m){m.addedNodes.forEach(function(n){ if(n.nodeType!=1) return; var e=(n.classList&&n.classList.contains('shiny-notification'))?n:(n.querySelector?n.querySelector('.shiny-notification'):null); if(e) setTimeout(function(){window.aprLog.push(e.innerText)},250); var b=(n.id=='shiny-modal-wrapper'||(n.classList&&n.classList.contains('modal')))?n:(n.querySelector?n.querySelector('.modal-body'):null); if(b) setTimeout(function(){window.aprLog.push('[dialog] '+b.innerText)},400);});});}).observe(document.body,{childList:true,subtree:true}); return true;})()")
.apr_heard <- function(a, when) { x <- a$driver$get_js("(function(){var x=(window.aprLog||['no log']).join(' | '); window.aprLog=[]; return x;})()"); x <- gsub("[[:space:]]+", " ", x); cat("APR", a$label, when, "HEARD:", substr(x, 1L, 2200L), "\n"); invisible(x) }
.apr_lines <- function(a, when) { x <- gsub("[[:space:]]+", " ", a$driver$get_js("Array.from(document.querySelectorAll('[id$=\"-da_residual_df_lines\"]')).map(function(e){return e.innerText}).join(' ')")); cat("APR", a$label, when, "PAGE BEFORE RUN:", substr(x, 1, 900), "\n"); invisible(x) }
.apr_ini_md5 <- function(a) unname(tools::md5sum(file.path(a$source_dir, "config.ini")))
.apr_set_box <- function(a, f) e2e_set_input_and_idle(a$driver, e2e_input_id(a$omic, "da", "formula_string"), f, timeout = 60000L)
.apr_hash <- function(t) { t <- as.data.frame(t); t <- t[do.call(order, unname(lapply(t[intersect(c("assay", "comparison", "Protein.Ids", "lipid_id", "metabolite_id"), names(t))], as.character))), sort(names(t)), drop = FALSE]; rownames(t) <- NULL; rlang::hash(lapply(t, function(x) if (is.numeric(x)) as.double(x) else as.character(x))) }
.apr_rel <- function(a, files) sub("[0-9]{8}[_-][0-9]{6}", "TIME", files)
# md5 of every table the project holds, one line each
.apr_tables <- function(a, when) { f <- list.files(a$base, recursive = TRUE); f <- grep("[.](tab|tsv|csv|ini)$|column_mapping[.]json$|assay_manifest[.]txt$", f, value = TRUE); f <- grep("earlier_design|[.]dia-|cache", f, value = TRUE, invert = TRUE)
  for (x in f) { l <- readLines(file.path(a$base, x), warn = FALSE); if (grepl("ini$", x)) l <- grep("^; formula saved:", l, value = TRUE, invert = TRUE); cat("APRV", a$lane_id, when, .apr_rel(a, x), rlang::hash(l), "\n") } }
.apr_click_da <- function(a) { .uxm_tab(a, "da"); e2e_click_da_run(a$driver, a$omic, timeout = 60000L); if (identical(a$omic, "proteomics")) e2e_click_optional_input_id(a$driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 20000L); Sys.sleep(5); e2e_wait_for_idle(a$driver, timeout = 300000L) }
# the analysis with what the box holds, then the results; `old`: results that must be replaced before they count (up to 150 s)
.apr_run <- function(a, route, old = NULL) { .apr_click_da(a); e2e_wait_for_step_status(a$driver, a$omic, if (identical(a$omic, "proteomics")) "differential_expression" else "differential_analysis", "complete", timeout = 300000L)
  out <- NULL; for (i in 1:15) { Sys.sleep(8); e2e_wait_for_idle(a$driver, timeout = 300000L); out <- tryCatch(.apr_results(a, paste0(route, i)), error = function(e) NULL); if (!is.null(out) && (is.null(old) || !identical(.apr_hash(out), .apr_hash(old)))) break }
  cat("APR", a$label, route, "RUN: box", .apr_box(a), "| config.ini:", .apr_ini(a), "| rows", NROW(out), "| digest", .apr_hash(out), "| tries", i, "\n"); out }
.apr_which <- function(a, got, known, when) { d <- vapply(known, function(k) { id <- intersect(c("lipid_id", "metabolite_id", "Protein.Ids"), names(got))[[1L]]; p <- function(t) t[[intersect(c("raw_pvalue", "P.Value"), names(t))[[1L]]]]; key <- function(t) paste(t[[id]], if (is.null(t[["assay"]])) "" else t[["assay"]]); max(abs(p(got) - p(k)[match(key(got), key(k))]), na.rm = TRUE) }, 0)
  cat("APR", a$label, when, "FITTED: the largest p-value difference from each known fit:", paste(names(known), format(d, digits = 3), collapse = "; "), "=> it is", names(known)[which.min(d)], if (min(d) < 1e-9) "" else "(NOT EXACT)", "\n") }
.apr_archives <- function(a) list.files(a$source_dir, "[.]msdia[.]tar$|filtered_session_data_.*rds$")
.apr_save_args <- function(a, when) { before <- .apr_archives(a); .uxm_tab(a, "summary"); e2e_set_input_and_idle(a$driver, e2e_input_id(a$omic, "summary", "experiment_label"), basename(a$base), timeout = 60000L); .apr_heard(a, paste(when, "(before Save Workflow Arguments)"))
  e2e_click_summary_action(a$driver, a$omic, "save_workflow_args"); for (i in 1:20) { Sys.sleep(5); e2e_wait_for_idle(a$driver, timeout = 300000L); if (a$omic != "proteomics" || length(setdiff(.apr_archives(a), before))) break }; Sys.sleep(5); .apr_heard(a, paste(when, "Save Workflow Arguments"))
  cat("APR", a$label, when, "session files before:", paste(before, collapse = ", "), "| new:", paste(setdiff(.apr_archives(a), before), collapse = ", "), "| config.ini:", .apr_ini(a), "\n") }
.apr_formula_save <- function(a, f, when = paste("formula-only save of", f)) { .uxd_tab(a); .uxd_set(a, "main_tabs", "Formula"); .uxd_set(a, "formula_string", f); .apr_heard(a, "(earlier)"); m <- .apr_ini_md5(a); .uxd_click(a, "save_results"); Sys.sleep(3); e2e_wait_for_idle(a$driver, timeout = 180000L); .apr_confirm(a); Sys.sleep(3); .apr_heard(a, when); cat("APR", a$label, when, "config.ini", if (identical(m, .apr_ini_md5(a))) "untouched" else "written", ":", .apr_ini(a), "\n") }
.apr_plain_save <- function(a, when) { .uxd_tab(a); .apr_heard(a, "(earlier)"); m <- .apr_ini_md5(a); l0 <- readLines(file.path(a$source_dir, "config.ini"), warn = FALSE); .uxd_click(a, "save_results"); Sys.sleep(3); e2e_wait_for_idle(a$driver, timeout = 180000L); .apr_confirm(a); Sys.sleep(3); .apr_heard(a, when); cat("APR", a$label, when, "config.ini", if (identical(m, .apr_ini_md5(a))) "untouched" else "written", ":", .apr_ini(a), "\n"); l1 <- readLines(file.path(a$source_dir, "config.ini"), warn = FALSE); cat("APR", a$label, when, "config.ini lines gone:", paste(utils::head(setdiff(l0, l1), 25), collapse = " // "), "| new:", paste(utils::head(setdiff(l1, l0), 25), collapse = " // "), "\n") }
.apr_norm <- function(a) { if (identical(a$lane_id, "prot_dia_limpa")) e2e_run_prot_dia_limpa_normalization_export(a$driver, timeout = 300000L) else if (a$omic == "proteomics") e2e_run_prot_normalization_export(a$driver, timeout = 240000L) else if (a$omic == "lipidomics") e2e_run_lipid_normalization_export(a$driver, timeout = 240000L) else e2e_run_metab_normalization_export(a$driver, timeout = 240000L); Sys.sleep(20); e2e_wait_for_idle(a$driver, timeout = 300000L); Sys.sleep(3) }
.apr_snapshot <- function(a, name) { e2e_wait_for_idle(a$driver, timeout = 240000L); root <- file.path(tempdir(), paste0("snap-", a$lane_id, "-", name)); dir.create(root); file.copy(a$base, root, recursive = TRUE, copy.date = TRUE); b <- a; b$driver <- NULL; b$base <- file.path(root, basename(a$base)); b$source_dir <- file.path(b$base, "scripts", a$omic); b$label <- paste0(a$label, "-", name); cat("APR", b$label, "snapshot; session files:", paste(.apr_archives(b), collapse = ", "), "| config.ini:", .apr_ini(b), "\n"); b }
# opens a snapshot, presses Load Filtered Session, reports; `then(b, known results shown)` runs in the open app
.apr_open <- function(s, then = NULL) { b <- .apr_reopen(s, "-open"); on.exit(e2e_stop_driver(b$driver)); .apr_step(b, "open and load", { .apr_watch(b); m <- .apr_ini_md5(b); .uxm_tab(b, "da"); e2e_click_da_load_session(b$driver, b$omic); for (i in 1:40) { Sys.sleep(3); if (grepl("loaded successfully|Error|Which model formula", paste(b$driver$get_js("(window.aprLog||[]).join(' ')"), ""))) break }; e2e_wait_for_idle(b$driver, timeout = 240000L); Sys.sleep(3)
    .apr_heard(b, "Load Filtered Session"); cat("APR", b$label, "LOADED: box", .apr_box(b), "| config.ini:", .apr_ini(b), if (identical(m, .apr_ini_md5(b))) "(untouched)" else "(written)", "\n"); .apr_lines(b, "after the load"); cat("APR", b$label, "results shown for:", gsub("[[:space:]]+", " ", b$driver$get_js(sprintf("(function(){var e=document.getElementById(%s); return e?Array.from(e.options||[]).map(function(o){return o.text}).join(', '):'none'})()", jsonlite::toJSON(e2e_input_id(b$omic, "da", "volcano_contrast"), auto_unbox = TRUE)))), "| files in results/da:", length(list.files(file.path(b$base, "results", b$omic), "^de_|^da_", recursive = TRUE)), "\n") })
  if (!is.null(then)) .apr_step(b, "after the load", then(b)); invisible(NULL) }
.apr_begin <- function(case, lane_id, envir) { a <- .apr_start(paste0(case, "-", lane_id), .apr_omic(lane_id), lane_id, envir); .apr_watch(a); a }

# G: the formula is edited on the analysis page, run, and Save Workflow Arguments pressed; then the project is opened again
.apr_case_args <- function(lane_id) test_that(paste("APRG", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRG", lane_id, environment()); plain <- with <- s1 <- s2 <- s3 <- s4 <- NULL
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .apr_batch_formula(a, "~ 0 + group"); .uxd_save(a); .apr_qc_norm(a); .apr_tables(a, "normalised")
    m <- .apr_ini_md5(a); .uxm_tab(a, "da"); cat("APR", a$label, "box:", .apr_box(a), "\n"); plain <- .apr_run(a, "plain"); cat("APR", a$label, "config.ini after an unchanged run:", if (identical(m, .apr_ini_md5(a))) "the same bytes" else "WRITTEN", "\n"); .apr_tables(a, "plain"); s1 <- .apr_snapshot(a, "plainrun")
    .apr_set_box(a, "~ 0 + group + batch"); with <- .apr_run(a, "batch", plain); .apr_tables(a, "batch"); .apr_compare(plain, with, paste(a$label, "~ 0 + group against ~ 0 + group + batch")); s2 <- .apr_snapshot(a, "batchrun")
    .apr_save_args(a, "after the run with batch"); s3 <- .apr_snapshot(a, "args") }); e2e_stop_driver(a$driver); known <- list(group = plain, batch = with)
  check <- function(b) { got <- .apr_run(b, "again"); .apr_which(b, got, known, "as loaded"); invisible(got) }
  .apr_open(s1); .apr_open(s2, check)
  .apr_open(s3, function(b) { check(b); .apr_save_args(b, "in the reopened project"); s4 <<- .apr_snapshot(b, "argsagain") }); if (!is.null(s4)) .apr_open(s4, check); expect_true(TRUE)
})
# B: the data hold ~ 0 + group, the session + batch, config.ini + replicates (saved last); and the session alone
.apr_case_both <- function(lane_id) test_that(paste("APRB", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRB", lane_id, environment()); s1 <- s2 <- NULL; known <- list()
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .apr_batch_formula(a, "~ 0 + group"); .uxd_save(a); .apr_qc_norm(a)
    .apr_formula_save(a, "~ 0 + group + batch"); .apr_norm(a); .apr_said(a, "after the second normalisation"); s1 <- .apr_snapshot(a, "session")
    .apr_formula_save(a, "~ 0 + group + replicates"); s2 <- .apr_snapshot(a, "later")
    .uxm_tab(a, "da"); cat("APR", a$label, "box in the same session:", .apr_box(a), "\n"); known$replicates <- .apr_run(a, "replicates"); .apr_set_box(a, "~ 0 + group + batch"); known$batch <- .apr_run(a, "batch", known$replicates); .apr_set_box(a, "~ 0 + group"); known$group <- .apr_run(a, "group", known$batch) }); e2e_stop_driver(a$driver)
  check <- function(b) .apr_which(b, .apr_run(b, "as loaded"), known, "as loaded")
  .apr_open(s1, check); .apr_open(s2, check); expect_true(TRUE)
})
# S: ordinary sequences beside one saved session, and files that must be refused
.apr_case_sequence <- function(lane_id) test_that(paste("APRS", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRS", lane_id, environment()); s <- list(); drv <- a$driver
  e2e_with_failure_artifacts(drv, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .apr_batch_formula(a, "~ 0 + group"); .uxd_save(a)
    if (lane_id == "prot_dia") e2e_run_prot_dia_qc(drv, timeout = 300000L) else if (lane_id == "prot_dia_limpa") e2e_run_prot_dia_limpa_qc(drv, timeout = 300000L) else e2e_run_prot_protein_qc(drv, timeout = 180000L); .apr_plain_save(a, "Save Design after the QC steps"); .apr_norm(a)
    s$export <- .apr_snapshot(a, "export"); .apr_plain_save(a, "Save Design after the export"); s$designsave <- .apr_snapshot(a, "designsave")
    .apr_step(a, "second export", { e2e_switch_workflow_tab(drv, "proteomics", "normalization", timeout = 120000L); e2e_click_testid(drv, "prot-norm-export-session", timeout = 60000L); Sys.sleep(25); e2e_wait_for_idle(drv, timeout = 240000L); .apr_heard(a, "second export") }); s$second <- .apr_snapshot(a, "second")
    .apr_run(a, "unchanged"); .apr_save_args(a, "after an unchanged run"); s$args <- .apr_snapshot(a, "args")
    .apr_formula_save(a, "~ 0 + group + batch"); s$formula <- .apr_snapshot(a, "formula"); .apr_step(a, "analysis and arguments", { .apr_run(a, "with batch"); .apr_save_args(a, "after the formula-only save and its run") }); s$args2 <- .apr_snapshot(a, "args2")
    .uxd_tab(a); .apr_swap_groups(a); .apr_plain_save(a, "Save Design with two samples exchanged"); s$groups <- .apr_snapshot(a, "groups") })
  e2e_stop_driver(drv)
  edit <- function(from, name, change) { b <- s[[from]]; root <- file.path(tempdir(), paste0("snap-", lane_id, "-", name)); dir.create(root); file.copy(b$base, root, recursive = TRUE, copy.date = TRUE); b$base <- file.path(root, basename(b$base)); b$source_dir <- file.path(b$base, "scripts", b$omic); b$label <- paste0(a$label, "-", name); p <- file.path(b$source_dir, "config.ini"); l <- change(readLines(p, warn = FALSE)); writeLines(l, p); b }
  s$hand <- edit("second", "hand", function(l) sub("^(\\s*formula_string\\s*=).*", "\\1 ~ 0 + group + replicates", l)); s$setting <- edit("formula", "setting", function(l) { i <- grep("^\\s*(peptides_per_sample_cutoff|de_q_val_thresh|min_reps_per_group)\\s*=", l)[[1L]]; cat("APR changed by hand:", l[[i]], "-> 1\n"); l[[i]] <- sub("=.*", "=1", l[[i]]); l })
  for (n in names(s)) .apr_open(s[[n]]); expect_true(TRUE)
})
# O: another project's session beside a project whose own design is saved
.apr_case_other_project <- function(lane_id) test_that(paste("APRQ", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRQ", lane_id, environment()); s <- NULL
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .apr_batch_formula(a, "~ 0 + group + batch"); .uxd_save(a); .apr_qc_norm(a); s <- .apr_snapshot(a, "export") }); e2e_stop_driver(a$driver)
  for (how in c("same", "swapped")) { b <- .apr_begin(paste0("APRQ2", how), lane_id, environment())
    .apr_step(b, paste("project of its own,", how), { .apr_data(b, lane); .uxd_design(b, lane); if (how == "swapped") { .uxd_tab(b); .apr_swap_groups(b); .apr_plain_save(b, "its own groups") }; cat("APR", b$label, "own config.ini:", .apr_ini(b), "\n"); own <- .uxd_read(b$source_dir, "design_matrix.tab")
      file.copy(file.path(s$source_dir, c(.apr_archives(s), "filtered_session_latest.json")), b$source_dir); .apr_heard(b, "(earlier)"); .uxm_tab(b, "da"); e2e_click_da_load_session(b$driver, b$omic); Sys.sleep(40); e2e_wait_for_idle(b$driver, timeout = 240000L); .apr_heard(b, "Load of the other project's session"); cat("APR", b$label, "LOADED: box", .apr_box(b), "| config.ini:", .apr_ini(b), "\n"); .apr_lines(b, "after the load") }); e2e_stop_driver(b$driver) }
  expect_true(TRUE)
})
# R: saves that are refused, a read-only folder, and a folder without a formula
.apr_case_refused <- function(lane_id) test_that(paste("APRR", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRR", lane_id, environment()); on.exit(Sys.chmod(a$source_dir, "0755"), add = TRUE)
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .apr_batch_formula(a, "~ 0 + group"); .uxd_save(a); .apr_heard(a, "first save")
    for (f in c("~ 0 + group + nosuch", "~ 0 + group +", "~ 0 + batch", "group", " ")) .apr_step(a, paste("save", f), .apr_formula_save(a, f, paste0("save with the formula '", f, "'")))
    .apr_formula_save(a, "~ 0 + group + batch"); Sys.chmod(a$source_dir, "0555"); .apr_step(a, "save in a read-only folder", { .apr_swap_groups(a); .apr_plain_save(a, "save in a read-only folder") }); Sys.chmod(a$source_dir, "0755"); .apr_step(a, "save once writable", .apr_plain_save(a, "save once writable"))
    F1 <- file.path(tempdir(), paste0("noformula-", lane_id)); .apr_copy(a, F1); unlink(file.path(F1, "config.ini")); F2 <- paste0(F1, "-nobatch"); dir.create(F2); file.copy(list.files(F1, full.names = TRUE), F2); d <- .uxd_read(F2, "design_matrix.tab"); d$batch <- NULL; utils::write.table(d, file.path(F2, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    if (a$omic != "proteomics") for (x in c(F1, F2)) .apr_step(a, paste("import", basename(x)), { .apr_heard(a, "(earlier)"); .apr_try_import(a, x); .apr_confirm(a); Sys.sleep(3); .apr_heard(a, paste("import of", basename(x))); cat("APR", a$label, "after", basename(x), "config.ini:", .apr_ini(a), "\n") })
    Sys.chmod(a$source_dir, "0555"); .apr_step(a, "import into a read-only folder", { .apr_try_import(a, if (a$omic == "proteomics") { F3 <- paste0(F1, "-full"); .apr_copy(a, F3); d <- .uxd_read(F3, "design_matrix.tab"); i <- match(unique(d$group), d$group); d$group[i] <- rev(d$group[i]); utils::write.table(d, file.path(F3, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE); F3 } else F2); .apr_confirm(a); Sys.sleep(3); .apr_heard(a, "import into a read-only folder") }); Sys.chmod(a$source_dir, "0755")
  }); expect_true(TRUE)
})
# T: a folder of another proteomics type with data loaded: refused, cancelled, accepted; then what the message advises
.apr_case_type <- function(from, to) test_that(paste("APRT", from, to), {
  skip_if_no_e2e_browser(); m <- read_e2e_manifest(); a <- .apr_begin(paste0("APRT-", to, "-into"), from, environment()); F <- file.path(.apr_fixture("head", to), "folder"); old <- .apr_old_da(.apr_fixture("head", to)); bad <- file.path(tempdir(), "badformula"); dir.create(bad); file.copy(list.files(F, full.names = TRUE), bad); p <- file.path(bad, "config.ini"); writeLines(sub("^(\\s*formula_string\\s*=).*", "\\1 ~ 0 + group + nosuch", readLines(p)), p)
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, m[[from]]); .uxd_design(a, m[[from]]); .apr_run_all(a, from); .apr_heard(a, "(earlier)"); .apr_tabs_now(a, "before"); type <- function(when) cat("APR", a$label, when, "type in config.ini:", grep("workflow_type", readLines(file.path(a$source_dir, "config.ini")), value = TRUE), "| type in the app:", .apr_digest_type(e2e_state_digest(a$driver)), "\n"); type("before")
    .apr_step(a, "folder with a wrong formula", { .apr_try_import(a, bad); .apr_heard(a, "folder of another type with a wrong formula"); type("after the refused folder"); .apr_tabs_now(a, "after the refused folder") })
    .apr_step(a, "folder, then Cancel", { .apr_try_import(a, F); .apr_heard(a, "folder of another type, cancelled at the question"); type("after Cancel"); .apr_tabs_now(a, "after Cancel"); .apr_said(a, "after Cancel") })
    .apr_step(a, "analysis again after Cancel", { got <- .apr_run(a, "after Cancel") })
    .apr_step(a, "folder, confirmed", { .apr_try_import_keep(a, F); .apr_confirm(a); Sys.sleep(5); .apr_heard(a, "folder of another type, confirmed"); .apr_said(a, "after confirming"); type("after the import"); .apr_tabs_now(a, "after the import"); .apr_qc_page(a, "after the import") }) }); e2e_stop_driver(a$driver)
  b <- .apr_reopen(a, "-again"); on.exit(e2e_stop_driver(b$driver), add = TRUE); b$lane_id <- to; .apr_step(b, "the project opened again, its own folder", { .apr_watch(b); .apr_try_import(b, b$source_dir); .apr_heard(b, "own folder"); .apr_tabs_now(b, "after its own folder"); got <- .apr_run_all(b, "opened again"); if (!is.null(old)) .apr_compare(old, got, paste(b$label, "against a", to, "project")) }); expect_true(TRUE)
})
# F: a finished project (arguments, copy, report), another analysis after it, and Load pressed in the same session
.apr_changed <- function(a, before, when) { f <- list.files(a$base, recursive = TRUE); now <- stats::setNames(unname(tools::md5sum(file.path(a$base, f))), f); if (!is.null(before)) { d <- .apr_differs(before, now); d <- grep("[.]dia-|[.]msdia|latest[.]json|cache/", d, value = TRUE, invert = TRUE); cat("APR", a$label, when, "files changed:", length(d), ":", paste(utils::head(grep("results_summary", d, value = TRUE, invert = TRUE), 25), collapse = ", "), "\n") }; invisible(now) }
.apr_case_after <- function(lane_id) test_that(paste("APRF", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRF", lane_id, environment()); s <- list(); known <- list()
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .apr_batch_formula(a, "~ 0 + group"); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); known$group <- .apr_run(a, "group"); m <- .apr_changed(a, NULL, "")
    .apr_step(a, "summary", { e2e_run_prot_summary_report(a$driver, lane, a$base, basename(a$base), case_id = a$label); .apr_heard(a, "summary") }); m <- .apr_changed(a, m, "after the summary steps"); s$finished <- .apr_snapshot(a, "finished")
    .uxm_tab(a, "da"); .apr_run(a, "the same analysis again"); m <- .apr_changed(a, m, "after the same analysis again"); s$again <- .apr_snapshot(a, "again")
    .apr_set_box(a, "~ 0 + group + batch"); known$batch <- .apr_run(a, "batch", known$group); m <- .apr_changed(a, m, "after an analysis with batch"); s$changed <- .apr_snapshot(a, "changed")
    .apr_save_args(a, "after the run with batch"); .apr_heard(a, "(earlier)"); .uxm_tab(a, "da"); e2e_click_da_load_session(a$driver, a$omic); Sys.sleep(25); e2e_wait_for_idle(a$driver, timeout = 240000L); .apr_heard(a, "Load pressed in the same session"); cat("APR", a$label, "same session LOADED: box", .apr_box(a), "| config.ini:", .apr_ini(a), "\n") }); e2e_stop_driver(a$driver)
  for (n in names(s)) .apr_open(s[[n]], function(b) .apr_which(b, .apr_run(b, "as loaded"), known, "as loaded")); expect_true(TRUE)
})
# N: DIA with limpa normalised again without its RUV covariates step (the lane's full suite stopped here), then the analysis
.apr_case_limpa_again <- function(formula_save) test_that(paste("APRN limpa", formula_save), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[["prot_dia_limpa"]]; a <- .apr_begin(paste0("APRNL", if (formula_save) "f" else "n"), "prot_dia_limpa", environment()); norm <- function(input) e2e_input_id("proteomics", "norm", input)
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); if (formula_save) { .uxd_set(a, "main_tabs", "Formula"); .uxd_set(a, "formula_string", "~ 0 + group + replicates"); .uxd_save(a) }; .apr_qc_norm(a); if (formula_save) .apr_formula_save(a, "~ 0 + group"); .apr_heard(a, "(earlier)")
    e2e_switch_workflow_tab(a$driver, "proteomics", "normalization", timeout = 120000L); e2e_click_testid(a$driver, "prot-norm-run", timeout = 240000L); Sys.sleep(20); e2e_wait_for_idle(a$driver, timeout = 240000L); e2e_set_input_and_idle(a$driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L); e2e_click_input_id(a$driver, norm("skip_correlation_filter"), timeout = 240000L); e2e_wait_for_r6_state(a$driver, "proteomics", "correlation_filtered", timeout = 240000L); Sys.sleep(5); e2e_click_testid(a$driver, "prot-norm-export-session", timeout = 60000L); Sys.sleep(20); e2e_wait_for_idle(a$driver, timeout = 240000L); .apr_heard(a, "normalised again without the RUV covariates step")
    .uxm_tab(a, "da"); e2e_click_da_load_session(a$driver, "proteomics"); Sys.sleep(20); e2e_wait_for_idle(a$driver, timeout = 240000L); .apr_heard(a, "load"); .apr_step(a, "analysis", .apr_run(a, "after that")); .apr_heard(a, "after pressing Run"); .apr_tabs_now(a, "at the end"); cat("APR", a$label, "analysis page:", substr(gsub("[[:space:]]+", " ", a$driver$get_js("(document.querySelector('.tab-pane.active')||{}).innerText")), 1, 1500), "\n") }); expect_true(TRUE)
})
# ---- fourth audit: what an accepted session holds beside newer files; settings, comparisons, covariates and data changed since ----
.apr_disk <- function(dir) { f <- list.files(dir, "long_annot[.]tsv$", recursive = TRUE, full.names = TRUE); if (!length(f)) f <- list.files(dir, "long_annot[.]xlsx$", recursive = TRUE, full.names = TRUE); if (!length(f)) return(NULL); if (grepl("tsv$", f[[1L]])) utils::read.delim(f[[1L]], check.names = FALSE) else as.data.frame(openxlsx::read.xlsx(f[[1L]])) }
.apr_who <- function(a, got, known, when) if (is.null(got)) cat("APR", a$label, when, "FITTED: none\n") else .apr_which(a, got, known, when)
.apr_shown <- function(b, known, when = "shown on the page before Run") .apr_step(b, when, .apr_who(b, .apr_results(b, "shown"), known, when))
.apr_ruv_lines <- function(a, when) { l <- readLines(file.path(a$source_dir, "config.ini"), warn = FALSE); i <- grep("^\\[ruvParameters\\]", l); cat("APR", a$label, when, "config.ini RUV:", if (length(i)) paste(grep("=", utils::head(l[-seq_len(i)], 5), value = TRUE), collapse = " / ") else "no section", "\n"); s <- file.path(a$source_dir, "study_parameters.txt"); if (file.exists(s)) cat("APR", a$label, when, "study_parameters.txt:", paste(trimws(grep("best_k|ruv_k|num_neg|as_neg|formula|RUV mode|Number of|workflow_type", readLines(s, warn = FALSE), ignore.case = TRUE, value = TRUE)), collapse = " / "), "\n") }
.apr_record_formula <- function(a, when) { p <- file.path(a$source_dir, "analysis_record.json"); if (!file.exists(p)) return(cat("APR", a$label, when, "no analysis record\n")); x <- unlist(jsonlite::read_json(p)); cat("APR", a$label, when, "analysis record:", paste(unique(grep("~ 0", x, value = TRUE, fixed = TRUE)), collapse = " / "), "\n") }
# M: Summary save (results of ~ group), another run with batch, closed; opened again, loaded, and NOT run: what the page shows, and what Save, Copy and Report write
.apr_case_mixed <- function(lane_id) test_that(paste("APRM", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRM", lane_id, environment()); known <- list(); s <- list()
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .apr_batch_formula(a, "~ 0 + group"); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); known$group <- .apr_run(a, "group")
    .apr_step(a, "summary", { e2e_run_prot_summary_report(a$driver, lane, a$base, basename(a$base), case_id = a$label); .apr_heard(a, "summary") })
    .apr_set_box(a, "~ 0 + group + batch"); known$batch <- .apr_run(a, "batch", known$group); s$mixed <- .apr_snapshot(a, "mixed") }); e2e_stop_driver(a$driver)
  .apr_open(s$mixed, function(b) {
    pub <- function(when) { d <- list.dirs(file.path(b$base, "results_summary"), recursive = FALSE); for (x in d) { .apr_who(b, .apr_disk(x), known, paste(when, "result tables in", basename(x))); p <- list.files(x, "study_parameters", recursive = TRUE, full.names = TRUE); for (y in p) cat("APR", b$label, when, "copied study_parameters.txt:", paste(trimws(grep("formula", readLines(y, warn = FALSE), ignore.case = TRUE, value = TRUE)), collapse = " / "), "\n") } }
    .apr_shown(b, known); .apr_who(b, .apr_disk(file.path(b$base, "results", b$omic, "da_proteins")), known, "files in results/da_proteins"); .apr_tabs_now(b, "after the load"); pub("before"); .apr_record_formula(b, "before")
    e2e_switch_workflow_tab(b$driver, "proteomics", "differential_expression"); cat("APR", b$label, "analysis page text:", substr(gsub("[[:space:]]+", " ", b$driver$get_js("(document.querySelector('[id$=da_residual_df_lines]')||document.body).closest('.tab-pane').innerText")), 1, 2600), "\n")
    .apr_step(b, "Save Workflow Arguments without a run", .apr_save_args(b, "no run")); .apr_ruv_lines(b, "after Save"); .apr_record_formula(b, "after Save")
    for (x in c("copy_publication", "generate_report")) { .apr_step(b, x, { e2e_seed_report_template(lane, b$base); e2e_click_summary_action(b$driver, "proteomics", x); Sys.sleep(20); e2e_wait_for_idle(b$driver, timeout = 300000L) }); .apr_heard(b, x) }
    pub("after Copy"); r <- list.files(b$base, "[.](docx|html)$", recursive = TRUE, full.names = TRUE); r <- r[file.mtime(r) > Sys.time() - 600]; cat("APR", b$label, "new report files:", paste(sub(b$base, "", r, fixed = TRUE), collapse = ", "), "\n")
    for (x in r) { t <- tryCatch(if (grepl("docx$", x)) { d <- tempfile(); utils::unzip(x, "word/document.xml", exdir = d); gsub("<[^>]+>", "", paste(readLines(file.path(d, "word/document.xml"), warn = FALSE), collapse = " ")) } else paste(readLines(x, warn = FALSE), collapse = " "), error = function(e) ""); m <- unlist(regmatches(t, gregexpr(".{0,120}~ ?0 ?\\+ ?group.{0,60}", t))); cat("APR", b$label, basename(x), "says:", paste(utils::head(unique(m), 6), collapse = " || "), "\n") }
    s$after <<- .apr_snapshot(b, "after") })
  if (!is.null(s$after)) .apr_open(s$after, function(b) { .apr_shown(b, known); .apr_who(b, .apr_run(b, "as loaded"), known, "as loaded") }); expect_true(TRUE)
})
# X: RUV with k = 2, exported; then normalised again with k = 1 (whole, or up to the correlation filter), the design saved unchanged, the first session loaded
.apr_ruv <- function(a, k, pct, correlation = TRUE, export = TRUE) { d <- a$driver; norm <- function(i) e2e_input_id("proteomics", "norm", i); limpa <- identical(a$lane_id, "prot_dia_limpa"); e2e_switch_workflow_tab(d, "proteomics", "normalization", timeout = 120000L); e2e_wait_for_selector(d, "prot-tab-normalization", timeout = 120000L); .apr_heard(a, "(earlier)")
  if (limpa) { e2e_set_input_and_idle(d, norm("ruv_k_rule"), "user", timeout = 60000L); e2e_set_input_and_idle(d, norm("ruv_k_user"), k, timeout = 60000L) } else { e2e_set_input_and_idle(d, norm("ruv_mode"), "manual", timeout = 60000L); e2e_set_input_and_idle(d, norm("ruv_percentage"), pct, timeout = 60000L); e2e_set_input_and_idle(d, norm("ruv_k"), k, timeout = 60000L) }
  e2e_click_testid(d, "prot-norm-run", timeout = 240000L); Sys.sleep(25); e2e_wait_for_idle(d, timeout = 300000L)
  if (correlation) { e2e_set_input_and_idle(d, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 120000L); e2e_click_input_id(d, norm("skip_correlation_filter"), timeout = 120000L); Sys.sleep(15); e2e_wait_for_idle(d, timeout = 300000L); if (limpa) { e2e_click_input_id(d, norm("apply_ruv_covariates"), timeout = 120000L); Sys.sleep(25); e2e_wait_for_idle(d, timeout = 300000L) } }
  if (export) { e2e_click_testid(d, "prot-norm-export-session", timeout = 60000L); Sys.sleep(25); e2e_wait_for_idle(d, timeout = 300000L) }; .apr_heard(a, paste("normalised with k =", k)) }
.apr_case_ruv <- function(lane_id) test_that(paste("APRX", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRX", lane_id, environment()); known <- list(); s <- list()
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); if (lane_id == "prot_dia") e2e_run_prot_dia_qc(a$driver, timeout = 300000L) else if (lane_id == "prot_dia_limpa") e2e_run_prot_dia_limpa_qc(a$driver, timeout = 300000L) else e2e_run_prot_protein_qc(a$driver, timeout = 180000L)
    .apr_ruv(a, 2, 5); .apr_ruv_lines(a, "after the export with k = 2"); .uxm_tab(a, "da"); .apr_step(a, "run k2", known$k2 <- .apr_run(a, "k2")); .apr_save_args(a, "k = 2"); .apr_ruv_lines(a, "after Save with k = 2"); .apr_plain_save(a, "Save Design, k = 2"); s$ruvsave <- .apr_snapshot(a, "ruvsave")
    .apr_ruv(a, 1, 20, correlation = FALSE, export = FALSE); .apr_plain_save(a, "Save Design, half normalised with k = 1"); .apr_ruv_lines(a, "half k = 1"); s$half <- .apr_snapshot(a, "half")
    .apr_ruv(a, 1, 20, export = FALSE); .apr_plain_save(a, "Save Design, normalised with k = 1, not exported"); .apr_ruv_lines(a, "k = 1, not exported"); s$notexported <- .apr_snapshot(a, "notexported")
    .uxm_tab(a, "da"); .apr_step(a, "run k1", known$k1 <- .apr_run(a, "k1", known$k2)); .apr_save_args(a, "k = 1, not exported"); .apr_ruv_lines(a, "after Save with k = 1"); s$args <- .apr_snapshot(a, "args") }); e2e_stop_driver(a$driver)
  for (n in names(s)) .apr_open(s[[n]], function(b) { .apr_shown(b, known); .apr_ruv_lines(b, "after the load"); .apr_who(b, .apr_run(b, "as loaded"), known, "as loaded"); .apr_save_args(b, "loaded and run"); .apr_ruv_lines(b, "after Save in the reopened project") }); expect_true(TRUE)
})
# K: a second comparison is saved after the export and the run; loaded in the same open session and in a reopened one
.apr_case_contrast <- function(lane_id) test_that(paste("APRK", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRK", lane_id, environment()); s <- NULL
  comps <- function(b, when) .apr_step(b, when, cat("APR", b$label, when, "comparisons run:", paste(unique(.apr_run(b, when)$comparison), collapse = ", "), "| contrast_strings.tab:", paste(readLines(file.path(b$source_dir, "contrast_strings.tab"), warn = FALSE), collapse = ", "), "\n"))
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); comps(a, "first")
    .uxd_tab(a); .uxd_set(a, "main_tabs", "Contrasts"); choices <- e2e_selectize_option_values(a$driver, .uxd_builder(a, "contrast_group1"), timeout = 60000L); for (side in 1:2) e2e_set_selectize_values(a$driver, .uxd_builder(a, paste0("contrast_group", side)), e2e_match_available_values(c("WT", "KO")[[side]], choices), timeout = 60000L, multiple = FALSE); .uxd_click(a, "add_contrast"); .apr_plain_save(a, "Save Design with a second comparison"); s <- .apr_snapshot(a, "contrast")
    .uxm_tab(a, "da"); .apr_heard(a, "(earlier)"); e2e_click_da_load_session(a$driver, a$omic); Sys.sleep(25); e2e_wait_for_idle(a$driver, timeout = 240000L); .apr_heard(a, "Load pressed in the same session"); comps(a, "after the load in the same session") }); e2e_stop_driver(a$driver)
  .apr_open(s, function(b) comps(b, "after the load in the reopened project")); expect_true(TRUE)
})
# V: the design holds a column of numbers (age) used by the formula; after the export the ages are changed by importing the design file again
.apr_case_covariate <- function(lane_id) test_that(paste("APRV2", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRV2", lane_id, environment()); s <- NULL; known <- list()
  with_age <- function(name, age) { d <- .uxd_read(a$source_dir, "design_matrix.tab"); d$age <- age[seq_len(nrow(d))]; f <- file.path(tempdir(), name); dir.create(f); utils::write.table(d, file.path(f, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE, na = ""); file.copy(file.path(a$source_dir, "contrast_strings.tab"), f); f }
  ages <- function(b, when) cat("APR", b$label, when, "design_matrix.tab ages:", paste(.uxd_read(b$source_dir, "design_matrix.tab")$age, collapse = " "), "\n")
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_heard(a, "(earlier)"); .apr_try_import(a, with_age("age1", c(31, 52, 44, 38, 61, 47, 29, 55, 40, 66))); .apr_confirm(a); Sys.sleep(5); .apr_heard(a, "design with ages imported"); ages(a, "first")
    .apr_formula_save(a, "~ 0 + group + age"); .apr_qc_norm(a); .uxm_tab(a, "da"); known$age1 <- .apr_run(a, "age1"); .apr_save_args(a, "ages 1")
    .apr_heard(a, "(earlier)"); .apr_try_import_keep(a, with_age("age2", c(66, 29, 40, 61, 38, 55, 47, 31, 52, 44))); .apr_confirm(a); Sys.sleep(5); .apr_heard(a, "design with other ages imported"); .apr_tabs_now(a, "after the other ages"); ages(a, "changed"); s <- .apr_snapshot(a, "ages")
    .apr_step(a, "analysis with the other ages", { .apr_qc_norm(a); .uxm_tab(a, "da"); .apr_set_box(a, "~ 0 + group + age"); known$age2 <- .apr_run(a, "age2", known$age1); .apr_compare(known$age1, known$age2, paste(a$label, "first ages against other ages")) }) }); e2e_stop_driver(a$driver)
  .apr_open(s, function(b) { ages(b, "after the load"); .apr_shown(b, known); .apr_who(b, .apr_run(b, "as loaded"), known, "as loaded") }); expect_true(TRUE)
})
# U: the project is opened again, other values are imported under the same sample names and the design is saved again; then the first session is loaded
.apr_case_data <- function(lane_id) test_that(paste("APRU", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRU", lane_id, environment()); s <- NULL; known <- list(); s2 <- NULL; sum1 <- function(b, when) { d <- .uxd_read(b$source_dir, "data_cln.tab"); n <- vapply(d, is.numeric, NA); cat("APR", b$label, when, "data_cln.tab:", nrow(d), "rows, sum of the numbers", format(sum(as.matrix(d[n]), na.rm = TRUE), digits = 12), "\n") }
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_qc_norm(a); sum1(a, "first"); .uxm_tab(a, "da"); known$first <- .apr_run(a, "first"); s <- .apr_snapshot(a, "first") }); e2e_stop_driver(a$driver)
  seed <- e2e_lane_seed_path(lane); t <- utils::read.delim(seed, check.names = FALSE, colClasses = "character", quote = ""); cols <- grep("intensity|quantity|normalised", names(t), ignore.case = TRUE, value = TRUE); cat("APR columns changed:", paste(utils::head(cols, 12), collapse = ", "), "\n"); i <- seq(1L, nrow(t), by = 3L); for (x in cols) { v <- suppressWarnings(as.numeric(t[[x]])); if (!all(is.na(v))) t[[x]][i] <- ifelse(is.na(v[i]), t[[x]][i], as.character(v[i] * if (grepl("KO|ko", x) || !any(grepl("KO|ko", cols))) 3 else 1)) }
  other <- file.path(tempdir(), basename(lane$seed_file)); utils::write.table(t, other, sep = "\t", row.names = FALSE, quote = FALSE); b <- .apr_reopen(s, "-newdata"); real <- e2e_lane_seed_path
  .apr_step(b, "other values imported, design saved", { .apr_watch(b); p <- .apr_prot_paths(list(source_dir = b$source_dir, label = basename(b$base))); e2e_wait_for_selector(b$driver, "prot-import-process", timeout = 180000L); Sys.sleep(3); e2e_wait_for_idle(b$driver, timeout = 180000L); e2e_upload_lane_inputs(b$driver, lane); e2e_upload_file(b$driver, e2e_input_id("proteomics", "import", "search_results_standard"), other); e2e_wait_for_idle(b$driver, timeout = 120000L); e2e_click_process_import(b$driver, "proteomics"); e2e_wait_for_step_status(b$driver, "proteomics", "setup_import", "complete", timeout = 180000L); .apr_heard(b, "import"); .uxd_design(b, lane); .apr_confirm(b); Sys.sleep(5); .apr_heard(b, "design saved"); sum1(b, "other values"); s2 <- .apr_snapshot(b, "saved") }); e2e_stop_driver(b$driver)
  if (!is.null(s2)) .apr_open(s2, function(c) { sum1(c, "after the load"); .apr_who(c, .apr_run(c, "as loaded"), known, "as loaded") }); expect_true(TRUE)
})
# H: a design save cut off in the middle of the moves; the project is opened again
.apr_case_cutoff <- function(lane_id) test_that(paste("APRH", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRH", lane_id, environment()); s <- NULL
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); s <- .apr_snapshot(a, "cut") }); e2e_stop_driver(a$driver); m <- .apr_md5(s$source_dir)
  w <- file.path(s$source_dir, "design-write-test"); dir.create(file.path(w, "before"), recursive = TRUE); f <- c(names(m), "config.ini"); f <- unique(f[file.exists(file.path(s$source_dir, f))]); file.copy(file.path(s$source_dir, f), file.path(w, "before")); writeLines("ruv_control_list.txt", file.path(w, "moving")); writeLines("P1", file.path(s$source_dir, "ruv_control_list.txt")); d <- .uxd_read(s$source_dir, "design_matrix.tab"); d$group <- rev(d$group); utils::write.table(d, file.path(s$source_dir, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  b <- .apr_reopen(s, "-open"); on.exit(e2e_stop_driver(b$driver), add = TRUE); .apr_step(b, "open", { Sys.sleep(5); e2e_wait_for_idle(b$driver, timeout = 120000L); .uxd_tab(b); .apr_said(b, "after opening"); cat("APR", b$label, "files that differ from the earlier set:", paste(.apr_differs(m, .apr_md5(b$source_dir)), collapse = ", "), "| left:", paste(list.files(b$source_dir, "^design-write|control_list"), collapse = ", "), "\n"); .apr_try_import(b, b$source_dir); cat("APR", b$label, "page:", .apr_page(b), "\n") }); expect_true(TRUE)
})
# Q2: the protein intensity filter is undone and applied with other limits after the export; the design is saved unchanged; the first session is loaded
.apr_case_qc <- function(lane_id) test_that(paste("APRC2", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRC2", lane_id, environment()); s <- list(); d <- a$driver; qc <- function(i) e2e_input_id("proteomics", "qc", i)
  e2e_with_failure_artifacts(d, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_qc_norm(a); .apr_step(a, "undo and apply again", { e2e_switch_workflow_tab(d, "proteomics", "quality_control")
      for (x in list(c("Protein Replicate Filter", "replicate_filter-revert_protein_replicate_filter"), c("Protein Replicate Filter", "replicate_filter-revert_protein_replicate_filter"), c("Duplicate Removal", "duplicate_removal-revert_duplicate_removal"), c("Protein Intensity Filter", "intensity_filter-revert_protein_intensity_filter"), c("Protein Intensity Filter", "intensity_filter-revert_protein_intensity_filter"))) { e2e_set_input_and_idle(d, qc("protein_qc-protein_filter_tabs"), x[[1L]], timeout = 60000L); e2e_click_input_id(d, qc(paste0("protein_qc-", x[[2L]])), timeout = 60000L); Sys.sleep(4); e2e_wait_for_idle(d, timeout = 120000L); d$get_js("(function(){var b=document.querySelector('.modal.in .modal-footer .btn-primary, .modal.show .modal-footer .btn-primary, .modal.in .modal-footer .btn-warning, .modal.show .modal-footer .btn-warning, .modal.in .modal-footer .btn-danger, .modal.show .modal-footer .btn-danger'); if(b) b.click(); return !!b;})()"); Sys.sleep(4); e2e_wait_for_idle(d, timeout = 120000L); .apr_heard(a, x[[1L]]) }
      e2e_set_input_and_idle(d, qc("protein_qc-intensity_filter-proteins_intensity_cutoff_percentile"), 25, timeout = 60000L); e2e_click_input_id(d, qc("protein_qc-intensity_filter-apply_protein_intensity_filter"), timeout = 60000L); Sys.sleep(10); e2e_wait_for_idle(d, timeout = 180000L); .apr_heard(a, "applied with 25") })
    s$nosave <- .apr_snapshot(a, "nosave"); .apr_plain_save(a, "Save Design after the other limits"); s$save <- .apr_snapshot(a, "save") }); e2e_stop_driver(d)
  for (n in names(s)) .apr_open(s[[n]], function(b) { i <- readLines(file.path(b$source_dir, "config.ini"), warn = FALSE); cat("APR", b$label, "config.ini cutoff:", grep("proteins_intensity_cutoff_percentile", i, value = TRUE), "\n"); .apr_step(b, "run", .apr_run(b, "as loaded")) }); expect_true(TRUE)
})
# W: a session refused because the groups were exchanged, in a reopened project: can the user do what the message says?
.apr_case_then <- function(lane_id) test_that(paste("APRW", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRW", lane_id, environment()); s <- NULL
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_qc_norm(a); .uxd_tab(a); .apr_swap_groups(a); .apr_plain_save(a, "groups exchanged"); s <- .apr_snapshot(a, "swapped") }); e2e_stop_driver(a$driver)
  .apr_open(s, function(b) { .apr_tabs_now(b, "after the refusal"); .apr_step(b, "Normalization tab", { b$driver$get_js("(function(){var l=Array.from(document.querySelectorAll('a[data-value=normalization]')); l.forEach(function(x){x.click()}); return l.length;})()"); Sys.sleep(4); e2e_wait_for_idle(b$driver, timeout = 60000L)
      cat("APR", b$label, "Normalization tab link:", b$driver$get_js("(function(){var l=document.querySelector('a[data-value=normalization]'); return l? l.outerHTML+' | parent: '+l.parentElement.className : 'none'})()"), "\n")
      cat("APR", b$label, "active page text:", substr(gsub("[[:space:]]+", " ", b$driver$get_js("(function(){var p=Array.from(document.querySelectorAll('.tab-pane.active')).filter(function(e){return e.offsetParent!==null}); return p.length? p[p.length-1].innerText : ''})()")), 1, 1200), "\n"); .apr_heard(b, "Normalization tab pressed") })
    .apr_step(b, "Export pressed", { .apr_heard(b, "(earlier)"); e2e_click_testid(b$driver, "prot-norm-export-session", timeout = 30000L); Sys.sleep(8); .apr_heard(b, "Export pressed") }); cat("APR", b$label, "Design page:", .apr_page(b), "\n") }); expect_true(TRUE)
})

# M2: as M, with the tables, figures and report that Copy and Report write read as written; and the same with the older results first on the page
.apr_pub <- function(b, known, when) { f <- list.files(file.path(b$base, "results_summary"), "^DA_results_.*xlsx$", recursive = TRUE, full.names = TRUE); if (!length(f)) cat("APR", b$label, when, "no copied result table\n"); for (x in f) for (s in setdiff(openxlsx::getSheetNames(x), "DA_Results_Index")) { t <- as.data.frame(openxlsx::read.xlsx(x, sheet = s)); .apr_who(b, t, known, paste(when, sub(b$base, "", x, fixed = TRUE), s)) } }
.apr_docx <- function(x) { d <- tempfile(); utils::unzip(x, "word/document.xml", exdir = d); t <- paste(readLines(file.path(d, "word/document.xml"), warn = FALSE), collapse = " "); t <- gsub("</w:p>", " ## ", t, fixed = TRUE); gsub("&lt;", "<", gsub("[[:space:]]+", " ", gsub("<[^>]+>", "", t)), fixed = TRUE) }
.apr_case_mixed2 <- function(lane_id) test_that(paste("APRM2", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRM2", lane_id, environment()); known <- list(); s <- list()
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .apr_batch_formula(a, "~ 0 + group"); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); known$group <- .apr_run(a, "group")
    .apr_step(a, "summary", e2e_run_prot_summary_report(a$driver, lane, a$base, basename(a$base), case_id = a$label)); .apr_heard(a, "(earlier)"); .apr_pub(a, known, "first report")
    .apr_set_box(a, "~ 0 + group + batch"); known$batch <- .apr_run(a, "batch", known$group); s$mixed <- .apr_snapshot(a, "mixed") }); e2e_stop_driver(a$driver)
  sig <- function(t) sum(t[[intersect(c("fdr_qvalue", "fdr_value_bh", "q.mod", "adj.P.Val"), names(t))[[1L]]]] < 0.05, na.rm = TRUE); for (k in names(known)) cat("APR", lane_id, "fit", k, "columns", paste(utils::head(names(known[[k]]), 14), collapse = ","), "| significant", tryCatch(sig(known[[k]]), error = function(e) NA), "\n")
  if (!is.null(s$mixed)) .apr_open(s$mixed, function(b) {
    .apr_shown(b, known); .apr_who(b, .apr_disk(file.path(b$base, "results", b$omic, "da_proteins")), known, "files in results/da_proteins"); .apr_pub(b, known, "before"); .apr_tabs_now(b, "after the load")
    .uxm_tab(b, "summary"); cat("APR", b$label, "summary link:", b$driver$get_js("(function(){var l=document.querySelector('a[data-value=session_summary]'); if(!l) return 'none'; var c=getComputedStyle(l); return l.outerHTML.slice(0,300)+' | pointer-events '+c.pointerEvents+' | parent '+l.parentElement.className})()"), "| page:", substr(gsub("[[:space:]]+", " ", b$driver$get_js("(function(){var p=Array.from(document.querySelectorAll('.tab-pane.active')).filter(function(e){return e.offsetParent!==null}); return p.length? p[p.length-1].innerText : ''})()")), 1, 1500), "\n")
    .apr_step(b, "Save, Copy, Report without a run", { e2e_run_prot_summary_report(b$driver, lane, b$base, basename(b$base), case_id = b$label) }); .apr_heard(b, "Save, Copy, Report without a run"); .apr_pub(b, known, "after Copy without a run"); .apr_record_formula(b, "after Save without a run")
    .apr_step(b, "the package's own report", { file.copy(system.file("reports", "proteomics", lane$report_template, package = "MultiScholaR"), file.path(b$source_dir, lane$report_template), overwrite = TRUE); .apr_heard(b, "(earlier)"); e2e_click_summary_action(b$driver, "proteomics", "generate_report"); for (i in 1:20) { Sys.sleep(8); e2e_wait_for_idle(b$driver, timeout = 300000L); if (grepl("generated|rror", paste(b$driver$get_js("(window.aprLog||[]).join(' ')"), ""))) break }; .apr_heard(b, "the package's own report") })
    r <- list.files(file.path(b$base, "results_summary", "proteomics"), "[.]docx$", full.names = TRUE); for (x in r) { t <- .apr_docx(x); m <- unlist(strsplit(t, " ## ", fixed = TRUE)); m <- m[grepl("~|formula|residual|degrees of freedom|significan", m, ignore.case = TRUE)]; cat("APR", b$label, basename(x), "sentences:", paste(substr(utils::head(unique(m), 14), 1, 350), collapse = " || "), "\n") } }); expect_true(TRUE)
})
# U2: in a reopened project the project's own design folder with corrected values (the same names) is imported; then the first session is loaded
.apr_case_data2 <- function(lane_id) test_that(paste("APRU2", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRU2", lane_id, environment()); s <- NULL; known <- list(); s2 <- NULL
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); known$first <- .apr_run(a, "first"); s <- .apr_snapshot(a, "first") }); e2e_stop_driver(a$driver)
  folder <- .apr_copy(s, file.path(tempdir(), paste0("corrected-", lane_id))); d <- .uxd_read(folder, "data_cln.tab"); n <- names(d)[vapply(d, is.numeric, NA)]; ko <- grepl("ko", d[[intersect(c("Run", "run"), names(d))[[1L]]]], ignore.case = TRUE); id <- d[[1L]]; pick <- ko & seq_len(nrow(d)) %% 3 == 0; v <- intersect(c("Intensity", "Log_Intensity", "Precursor.Quantity", "Precursor.Normalised"), n); if (!length(v)) v <- n; for (x in v) d[[x]][pick] <- d[[x]][pick] * 4; utils::write.table(d, file.path(folder, "data_cln.tab"), sep = "\t", row.names = FALSE, quote = FALSE, na = ""); cat("APR corrected folder: columns", paste(v, collapse = ","), "rows", sum(pick), "files", paste(list.files(folder), collapse = ", "), "\n")
  b <- .apr_reopen(s, "-corrected"); m <- .apr_md5(b$source_dir)
  .apr_step(b, "corrected folder imported", { .apr_watch(b); .apr_try_import_keep(b, folder); .apr_confirm(b); Sys.sleep(6); e2e_wait_for_idle(b$driver, timeout = 240000L); .apr_heard(b, "corrected folder imported"); cat("APR", b$label, "files changed by the import:", paste(.apr_differs(m, .apr_md5(b$source_dir)), collapse = ", "), "\n"); s2 <- .apr_snapshot(b, "saved")
    .uxm_tab(b, "da"); .apr_heard(b, "(earlier)"); e2e_click_da_load_session(b$driver, b$omic); Sys.sleep(25); e2e_wait_for_idle(b$driver, timeout = 240000L); .apr_heard(b, "Load pressed after the import"); .apr_step(b, "run after the load", .apr_who(b, .apr_run(b, "after the load"), known, "after the load, first values")) }); e2e_stop_driver(b$driver)
  if (!is.null(s2)) .apr_open(s2, function(c) .apr_who(c, .apr_run(c, "as loaded"), known, "project opened again: first values")); expect_true(TRUE)
})

# I: in a reopened project the project's own design folder is imported unchanged; then the session is loaded, at once and after another opening
.apr_rds <- function(a, b) { x <- readRDS(a); y <- readRDS(b); cat("APR annotation table: same values", identical(as.list(as.data.frame(x)), as.list(as.data.frame(y))), "| rows", nrow(x), nrow(y), "| columns", length(x), length(y), "| attributes", paste(names(attributes(x)), collapse = ","), "/", paste(names(attributes(y)), collapse = ","), "| compare:", paste(utils::head(all.equal(x, y), 4), collapse = "; "), "\n") }
.apr_case_own <- function(lane_id) test_that(paste("APRI", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRI", lane_id, environment()); s <- NULL; known <- list(); s2 <- NULL
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); known$first <- .apr_run(a, "first"); s <- .apr_snapshot(a, "first") }); e2e_stop_driver(a$driver)
  b <- .apr_reopen(s, "-own"); m <- .apr_md5(b$source_dir); keep <- file.path(tempdir(), "annotation-before.RDS"); u <- file.path(b$source_dir, "uniprot_dat_cln.RDS"); if (file.exists(u)) file.copy(u, keep, overwrite = TRUE)
  .apr_step(b, "own folder imported", { .apr_watch(b); .apr_try_import_keep(b, b$source_dir); .apr_confirm(b); Sys.sleep(6); e2e_wait_for_idle(b$driver, timeout = 240000L); cat("APR", b$label, "files changed by the import:", paste(.apr_differs(m, .apr_md5(b$source_dir)), collapse = ", "), "\n"); if (file.exists(u) && file.exists(keep)) .apr_rds(keep, u); .apr_tabs_now(b, "after the import"); cat("APR", b$label, "Design page:", .apr_page(b), "\n"); s2 <- .apr_snapshot(b, "saved")
    .uxm_tab(b, "da"); .apr_heard(b, "(earlier)"); e2e_click_da_load_session(b$driver, b$omic); Sys.sleep(25); e2e_wait_for_idle(b$driver, timeout = 240000L); .apr_heard(b, "Load pressed after the import"); .apr_step(b, "run after the load", .apr_who(b, .apr_run(b, "after the load"), known, "after the load")) }); e2e_stop_driver(b$driver)
  if (!is.null(s2)) .apr_open(s2, function(c) .apr_who(c, .apr_run(c, "as loaded"), known, "project opened again")); expect_true(TRUE)
})

# ==== fifth check (de951f91) ====
.apr_doc_md5 <- function(b) { f <- list.files(file.path(b$base, "results_summary"), "[.]docx$", recursive = TRUE, full.names = TRUE); stats::setNames(unname(tools::md5sum(f)), f) }
.apr_act <- function(b, action, when, words) { .uxm_tab(b, "summary"); .apr_heard(b, "(earlier)"); e2e_click_summary_action(b$driver, b$omic, action); for (i in 1:45) { Sys.sleep(4); e2e_wait_for_idle(b$driver, timeout = 300000L); if (grepl(words, paste(b$driver$get_js("(window.aprLog||[]).join(' ')"), ""), ignore.case = TRUE)) break }; Sys.sleep(2); .apr_heard(b, paste(when, action)) }
# Save (optional), Copy, Report with the package's own report template; what each says, which fit the copied tables hold, what a new report says
.apr_sum_all <- function(b, known, when, save = TRUE) {
  .uxm_tab(b, "summary"); e2e_set_input_and_idle(b$driver, e2e_input_id(b$omic, "summary", "experiment_label"), basename(b$base), timeout = 60000L); e2e_set_input_and_idle(b$driver, e2e_input_id(b$omic, "summary", "description"), "made-up data", timeout = 60000L)
  template <- read_e2e_manifest()[[b$lane_id]]$report_template; file.copy(system.file("reports", "proteomics", template, package = "MultiScholaR"), file.path(b$source_dir, template), overwrite = TRUE)
  if (save) .apr_step(b, paste(when, "Save"), .apr_save_args(b, when)); docs <- .apr_doc_md5(b)
  .apr_step(b, paste(when, "Copy"), .apr_act(b, "copy_publication", when, "copied|copy error|rror")); .apr_pub(b, known, when)
  .apr_step(b, paste(when, "Report"), .apr_act(b, "generate_report", when, "generated|rror|please copy")); now <- .apr_doc_md5(b); new <- names(now)[!now %in% docs]
  cat("APR", b$label, when, "NEW REPORT:", if (length(new)) paste(basename(new), collapse = ", ") else "none", "\n"); for (x in new) { m <- unlist(strsplit(.apr_docx(x), " ## ", fixed = TRUE)); m <- m[grepl("~ ?0|formula|q-value|FDR|threshold", m, ignore.case = TRUE)]; cat("APR", b$label, when, "REPORT SAYS:", paste(substr(utils::head(unique(m), 10), 1, 300), collapse = " || "), "\n") }
  .apr_record_formula(b, when) }
.apr_load_now <- function(b, known, when) { .uxm_tab(b, "da"); .apr_heard(b, "(earlier)"); e2e_click_da_load_session(b$driver, b$omic); for (i in 1:40) { Sys.sleep(3); if (grepl("loaded successfully|Error|Which model formula", paste(b$driver$get_js("(window.aprLog||[]).join(' ')"), ""))) break }; e2e_wait_for_idle(b$driver, timeout = 240000L); Sys.sleep(3); .apr_heard(b, paste(when, "Load pressed")); cat("APR", b$label, when, "box:", .apr_box(b), "\n"); .apr_shown(b, known, paste(when, "shown")) }

# P: the normal order (run, Save, Copy, Report), the project opened again: are the user's own results kept?
.apr_case_keep <- function(lane_id) test_that(paste("APRP5", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRP5", lane_id, environment()); known <- list(); s <- list()
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); known$first <- .apr_run(a, "first"); .apr_sum_all(a, known, "first session"); s$done <- .apr_snapshot(a, "done")
    .apr_load_now(a, known, "same session after Report") }); e2e_stop_driver(a$driver)
  .apr_open(s$done, function(b) { .apr_shown(b, known); .apr_sum_all(b, known, "reopened, no Run", save = FALSE); s$copied <<- .apr_snapshot(b, "copied") })
  if (!is.null(s$copied)) .apr_open(s$copied, function(b) { .apr_shown(b, known); .apr_who(b, .apr_run(b, "the same analysis again"), known, "the same analysis again"); s$again <<- .apr_snapshot(b, "again"); .apr_load_now(b, known, "same session after the new run"); .apr_who(b, .apr_run(b, "and again"), known, "and again"); .apr_sum_all(b, known, "after the new run"); s$saved <<- .apr_snapshot(b, "saved"); .apr_load_now(b, known, "same session after the new Save") })
  for (n in intersect(c("again", "saved"), names(s))) .apr_open(s[[n]], function(b) { .apr_shown(b, known); if (n == "saved") .apr_sum_all(b, known, "opened after the new Save, no Run", save = FALSE) }); expect_true(TRUE)
})
# N2 on another type: run group, Save, Copy, Report, run batch; the same session and a reopened one
.apr_case_mixed3 <- function(lane_id) test_that(paste("APRM5", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRM5", lane_id, environment()); known <- list(); s <- list()
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .apr_batch_formula(a, "~ 0 + group"); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); known$group <- .apr_run(a, "group"); .apr_sum_all(a, known, "group run")
    .uxm_tab(a, "da"); .apr_set_box(a, "~ 0 + group + batch"); known$batch <- .apr_run(a, "batch", known$group); s$mixed <- .apr_snapshot(a, "mixed"); .apr_sum_all(a, known, "same session, batch run, not saved", save = FALSE) }); e2e_stop_driver(a$driver)
  if (!is.null(s$mixed)) .apr_open(s$mixed, function(b) { .apr_shown(b, known); .apr_who(b, .apr_disk(file.path(b$base, "results", b$omic, "da_proteins")), known, "files in results/da_proteins"); .apr_sum_all(b, known, "reopened, no Run")
    .uxm_tab(b, "da"); .apr_who(b, .apr_run(b, "run as loaded"), known, "run as loaded"); .apr_sum_all(b, known, "reopened, run as loaded"); s$rerun <<- .apr_snapshot(b, "rerun"); .apr_load_now(b, known, "same session after the new run and Save") })
  if (!is.null(s$rerun)) .apr_open(s$rerun, function(b) { .apr_shown(b, known); .apr_sum_all(b, known, "opened again, no Run", save = FALSE) }); expect_true(TRUE)
})
# W: other ways to a report that names a model the results were not fitted with
.apr_case_ways <- function(lane_id) test_that(paste("APRW5", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRW5", lane_id, environment()); known <- list(); s <- list()
  q <- function(b, v) .apr_step(b, paste("q-value set to", v), e2e_set_input_and_idle(b$driver, e2e_input_id("proteomics", "da", "da_q_val_thresh"), v, timeout = 60000L))
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .apr_batch_formula(a, "~ 0 + group"); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); known$group <- .apr_run(a, "group"); s$run <- .apr_snapshot(a, "run")
    .apr_set_box(a, "~ 0 + group + batch"); .apr_sum_all(a, known, "1. formula changed in the box, not run"); .uxm_tab(a, "da"); .apr_set_box(a, "~ 0 + group"); q(a, 0.2); .apr_sum_all(a, known, "2. q-value changed on the page, not run"); s$q <- .apr_snapshot(a, "q"); .uxm_tab(a, "da"); q(a, 0.05)
    .apr_formula_save(a, "~ 0 + group + batch"); .apr_sum_all(a, known, "3. formula saved on the Design page, not run"); s$design <- .apr_snapshot(a, "design") }); e2e_stop_driver(a$driver)
  b <- .apr_reopen(s$run, "-noload"); .apr_step(b, "4. project opened, nothing loaded", { .apr_watch(b); .apr_sum_all(b, known, "4. project opened, nothing loaded") }); e2e_stop_driver(b$driver)
  for (n in c("q", "design")) .apr_open(s[[n]], function(b) { .apr_shown(b, known); .apr_sum_all(b, known, paste("5. opened after", n, ", no Run")) })
  .apr_open(s$run, function(b) { .apr_shown(b, known); known2 <- known; .uxm_tab(b, "da"); .apr_set_box(b, "~ 0 + group + batch"); known2$batch <- .apr_run(b, "batch", known$group); .apr_load_now(b, known2, "6. the saved session loaded again after the batch run"); .apr_sum_all(b, known2, "6. after that load, no Run") }); expect_true(TRUE)
})
# O: own folder imported in a reopened project and Save Design pressed with nothing changed; `kind`: plain, ext (design with dates, numbers, an empty column), parquet (a report.parquet whose Genes is empty for some proteins)
.apr_case_own2 <- function(lane_id, kind = "plain") test_that(paste("APRO5", lane_id, kind), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin(paste0("APRO5", kind), lane_id, environment()); known <- list(); s <- list()
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane)
    if (kind == "parquet") { t <- utils::read.delim(e2e_lane_seed_path(lane), check.names = FALSE, quote = ""); t$Genes[t$Protein.Group == t$Protein.Group[[1L]]] <- ""; t$Precursor.Lib.Index <- 99990L + as.integer(factor(t$Precursor.Id)); p <- file.path(tempdir(), "report.parquet"); arrow::write_parquet(t, p)
      .apr_step(a, "parquet report imported", { e2e_upload_file(a$driver, e2e_input_id("proteomics", "import", "search_results_standard"), p); e2e_wait_for_idle(a$driver, timeout = 120000L); e2e_click_process_import(a$driver, "proteomics"); Sys.sleep(20); .apr_heard(a, "parquet import"); ok <- try(e2e_wait_for_step_status(a$driver, "proteomics", "setup_import", "complete", timeout = 120000L), silent = TRUE); if (inherits(ok, "try-error")) { cat("APR", a$label, "second press\n"); e2e_click_process_import(a$driver, "proteomics"); Sys.sleep(20); .apr_heard(a, "second press"); e2e_wait_for_step_status(a$driver, "proteomics", "setup_import", "complete", timeout = 180000L) } }) }
    .uxd_design(a, lane); .uxd_save(a)
    if (kind == "ext") { d <- .uxd_read(a$source_dir, "design_matrix.tab"); n <- nrow(d); d$age <- (300 + 7 * seq_len(n)) / 10; d$visit <- as.character(as.Date("2026-03-01") + seq_len(n)); d$collected <- sprintf("%02d:%02d", 8 + seq_len(n), 5 * seq_len(n)); d$stamp <- paste(d$visit, "00:00:00"); d$notes <- ""; d$dose <- sprintf("%.1f", seq_len(n)); d$sex <- "F"
      f <- file.path(tempdir(), "extdesign"); dir.create(f); utils::write.table(d, file.path(f, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE, na = ""); file.copy(file.path(a$source_dir, "contrast_strings.tab"), f); .apr_try_import_keep(a, f); .apr_confirm(a); Sys.sleep(5); .apr_heard(a, "design with extra columns imported"); cat("APR", a$label, "design file:", paste(readLines(file.path(a$source_dir, "design_matrix.tab"), n = 2L), collapse = " // "), "\n") }
    .apr_qc_norm(a); .uxm_tab(a, "da"); known$first <- .apr_run(a, "first"); .apr_save_args(a, "first"); m <- .apr_md5(a$source_dir); .apr_plain_save(a, "Save Design, nothing changed"); cat("APR", a$label, "files changed by Save Design:", paste(.apr_differs(m, .apr_md5(a$source_dir)), collapse = ", "), "\n"); s$one <- .apr_snapshot(a, "one"); .apr_load_now(a, known, "same session after Save Design") }); e2e_stop_driver(a$driver)
  .apr_open(s$one, function(b) .apr_shown(b, known))
  b <- .apr_reopen(s$one, "-own"); .apr_step(b, "own folder, then Save Design", { .apr_watch(b); m <- .apr_md5(b$source_dir); .apr_try_import_keep(b, b$source_dir); .apr_confirm(b); Sys.sleep(6); e2e_wait_for_idle(b$driver, timeout = 240000L); .apr_heard(b, "own folder imported"); .apr_plain_save(b, "Save Design in the reopened project"); now <- .apr_md5(b$source_dir); cat("APR", b$label, "files changed by the import and Save Design:", paste(.apr_differs(m, now), collapse = ", "), "\n")
    for (x in c("data_cln.tab", "design_matrix.tab")) { o <- readLines(file.path(s$one$source_dir, x), warn = FALSE); }; s$two <- .apr_snapshot(b, "two"); .apr_load_now(b, known, "after the own folder and Save Design") }); e2e_stop_driver(b$driver)
  if (!is.null(s$two)) .apr_open(s$two, function(b) .apr_shown(b, known)); expect_true(TRUE)
})
# T: a refused session in a reopened project; the message's advice followed to the end
.apr_case_advice <- function(lane_id) test_that(paste("APRT5", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRT5", lane_id, environment()); s <- list(); known <- list()
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_qc_norm(a); .uxd_tab(a); .apr_swap_groups(a); .apr_plain_save(a, "groups exchanged"); s$swapped <- .apr_snapshot(a, "swapped") }); e2e_stop_driver(a$driver)
  .apr_open(s$swapped, function(b) { .apr_tabs_now(b, "after the refusal"); cat("APR", b$label, "Design page:", .apr_page(b), "\n"); .apr_step(b, "own folder imported", { .apr_try_import_keep(b, b$source_dir); .apr_confirm(b); Sys.sleep(6); e2e_wait_for_idle(b$driver, timeout = 240000L); .apr_heard(b, "own folder imported"); .apr_tabs_now(b, "after the import") })
    .apr_step(b, "QC, normalisation, export", .apr_qc_norm(b)); .apr_heard(b, "QC, normalisation, export"); .apr_load_now(b, known, "after the new export"); known$new <<- .apr_run(b, "new run"); .apr_sum_all(b, known, "new run"); s$new <<- .apr_snapshot(b, "new") })
  if (!is.null(s$new)) .apr_open(s$new, function(b) .apr_shown(b, known)); expect_true(TRUE)
})
# R: a project an earlier version made (samples renamed on its Design page, or its run saved) opened with this version
.apr_fixture2 <- function(version, lane_id, kind) {
  to <- file.path(tempdir(), paste0("fx-", version, "-", kind, "-", lane_id)); pkg <- file.path(tempdir(), paste0("src-", version)); out <- file.path(tempdir(), paste0("made-", version, "-", kind, "-", lane_id)); dir.create(out)
  if (!dir.exists(pkg)) withr::with_envvar(c(GIT_LFS_SKIP_SMUDGE = "1"), system2("git", c("clone", "-q", "--depth", "1", "--branch", .apr_branch[[version]], "https://github.com/APAF-bioinformatics/MultiScholaR.git", pkg)))
  script <- tempfile(fileext = ".R"); writeLines(c("a <- commandArgs(trailingOnly = TRUE)", "suppressMessages(pkgload::load_all(a[[1L]], quiet = TRUE, export_all = TRUE, helpers = TRUE))", "testthat::test_file(a[[2L]], reporter = 'summary', stop_on_failure = FALSE)"), script)
  said <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script, pkg, file.path(pkg, "tests", "testthat", paste0("test-e2e-apr-ren-", kind, "-", gsub("_", "-", lane_id), ".R")), out), stdout = TRUE, stderr = TRUE))
  cat("APR made by", version, kind, ":", "\n"); cat(paste0("   ", substr(grep("APR", said, value = TRUE), 1, 700)), sep = "\n"); if (!any(grepl("project holds", said))) cat(utils::tail(said, 30), sep = "\n")
  made <- file.path(out, "apr", lane_id); for (hidden in rev(list.files(made, pattern = "^DOT[.]", recursive = TRUE, include.dirs = TRUE))) file.rename(file.path(made, hidden), file.path(made, dirname(hidden), sub("^DOT", "", basename(hidden)))); file.rename(made, to); to
}
.apr_case_earlier <- function(version, lane_id, kind) test_that(paste("APRR5", version, lane_id, kind), {
  skip_if_no_e2e_browser(); fx <- .apr_fixture2(version, lane_id, kind); label <- list.files(file.path(fx, "project"))[[1L]]; root <- file.path(tempdir(), paste0("open-", version, "-", kind, "-", lane_id)); dir.create(root); file.copy(file.path(fx, "project", label), root, recursive = TRUE, copy.date = TRUE)
  s <- list(omic = "proteomics", lane_id = lane_id, label = paste("APRR5", version, lane_id, kind, sep = "-"), base = file.path(root, label), source_dir = file.path(root, label, "scripts", "proteomics")); guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, label)); known <- list(); old <- .apr_old_da(fx); if (!is.null(old)) known$old <- old
  .apr_open(s, function(b) { .apr_shown(b, known); .apr_who(b, .apr_run(b, "as loaded"), known, "as loaded") }); expect_true(TRUE)
})
# F: which result files a second run of the same analysis changes, and a run with other thresholds after the Save
.apr_result_md5 <- function(b) { f <- list.files(b$base, recursive = TRUE); f <- grep("/da_proteins/|/(Volcano_Plots|NumSigDaMolecules)/", f, value = TRUE); f <- grep("results_summary|_backup_", f, value = TRUE, invert = TRUE); stats::setNames(unname(tools::md5sum(file.path(b$base, f))), f) }
.apr_archive_files <- function(b, when) { for (x in .apr_archives(b)) { f <- tryCatch(utils::untar(file.path(b$source_dir, x), list = TRUE, tar = "internal"), error = function(e) character()); cat("APR", b$label, when, x, "holds", length(f), "files; of the analysis:", length(grep("(^|/)da/|Volcano|NumSig", f)), "\n") } }
.apr_case_files <- function(lane_id) test_that(paste("APRF5", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRF5", lane_id, environment()); known <- list(); s <- list()
  lfc <- function(b, v) .apr_step(b, paste("fold-change threshold set to", v), { e2e_set_input_and_idle(b$driver, e2e_input_id("proteomics", "da", "treat_lfc_cutoff"), v, timeout = 60000L) })
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); known$first <- .apr_run(a, "first"); .apr_sum_all(a, known, "first"); m <- .apr_result_md5(a); .apr_archive_files(a, "after Save"); s$same <- .apr_snapshot(a, "same")
    .uxm_tab(a, "da"); lfc(a, 1); known$lfc1 <- .apr_run(a, "lfc 1", known$first); cat("APR", a$label, "result files changed by the run with a threshold:", paste(.apr_differs(m, .apr_result_md5(a)), collapse = ", "), "\n"); s$lfc <- .apr_snapshot(a, "lfc") }); e2e_stop_driver(a$driver)
  .apr_open(s$same, function(b) { .apr_shown(b, known); m <- .apr_result_md5(b); .apr_who(b, .apr_run(b, "the same analysis again"), known, "the same analysis again"); now <- .apr_result_md5(b); cat("APR", b$label, "result files:", length(now), "| changed by the same analysis again:", paste(.apr_differs(m, now), collapse = ", "), "\n"); .apr_load_now(b, known, "same session after the new run") })
  .apr_open(s$lfc, function(b) { .apr_shown(b, known); .apr_who(b, .apr_disk(file.path(b$base, "results", b$omic, "da_proteins")), known, "files in results/da_proteins"); .apr_sum_all(b, known, "opened after the run with a threshold, no Run") }); expect_true(TRUE)
})
# ---- sixth round: sessions without a record of the project's files ----
.apr_groups <- function(f) { if (!length(f) || !file.exists(f[[1L]])) return("no file"); d <- utils::read.delim(f[[1L]], check.names = FALSE, colClasses = "character"); paste0(paste(d$Run, d$group, sep = "=", collapse = ","), " [", paste(setdiff(names(d), c("Run", "group")), collapse = ","), "]") }
.apr_designs <- function(b, when, was = NULL) { f <- function(folder, name) list.files(folder, name, recursive = TRUE, full.names = TRUE); con <- function(x) if (length(x) && file.exists(x[[1L]])) paste(readLines(x[[1L]], warn = FALSE), collapse = ",") else "none"
  kept <- list.files(b$source_dir, "^earlier_design_", full.names = TRUE); sumdir <- file.path(b$base, "results_summary", b$omic)
  cat("APR", b$label, when, "PROJECT DESIGN:", .apr_groups(file.path(b$source_dir, "design_matrix.tab")), "comparisons", con(file.path(b$source_dir, "contrast_strings.tab")), "| PUBLISHED:", .apr_groups(f(sumdir, "^design_matrix[.]tab$")), "| data_cln.tab", if (!is.null(was)) if (identical(unname(tools::md5sum(file.path(b$source_dir, "data_cln.tab"))), was$data)) "untouched" else "CHANGED", "\n")
  for (k in kept) cat("APR", b$label, when, "KEPT", basename(k), ":", paste(list.files(k), collapse = ","), "| design:", .apr_groups(file.path(k, "design_matrix.tab")), if (!is.null(was) && file.exists(file.path(k, "design_matrix.tab"))) paste("| the project's earlier file byte for byte:", identical(unname(tools::md5sum(file.path(k, "design_matrix.tab"))), was$design)), "\n") }
.apr_was <- function(b) list(design = unname(tools::md5sum(file.path(b$source_dir, "design_matrix.tab"))), data = unname(tools::md5sum(file.path(b$source_dir, "data_cln.tab"))))
.apr_project6 <- function(fx, version, lane_id, kind, copy) { label <- list.files(file.path(fx, "project"))[[1L]]; root <- file.path(tempdir(), paste0("open-", version, "-", kind, "-", lane_id, "-", copy)); dir.create(root); file.copy(file.path(fx, "project", label), root, recursive = TRUE, copy.date = TRUE); s <- list(omic = "proteomics", lane_id = lane_id, label = paste("APRS6", version, lane_id, kind, copy, sep = "-"), base = file.path(root, label), source_dir = file.path(root, label, "scripts", "proteomics")); guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, label)); s }
.apr_case_old6 <- function(version, lane_id, kind, more = character(), full = TRUE) test_that(paste("APRS6", version, lane_id, kind), {
  skip_if_no_e2e_browser(); fx <- .apr_fixture2(version, lane_id, kind); known <- list(old = .apr_old_da(fx)); da2 <- file.path(fx, "da2.tsv"); if (file.exists(da2)) known$second <- utils::read.delim(da2, check.names = FALSE); s2 <- NULL
  cat("APR", version, lane_id, kind, "design of the first session:", .apr_groups(file.path(fx, "folder", "design_matrix.tab")), "\n")
  point <- function(s, name) { p <- file.path(fx, name); if (file.exists(p)) { file.copy(p, file.path(s$source_dir, "filtered_session_latest.json"), overwrite = TRUE); cat("APR", s$label, "the session chosen:", name, "\n") } }
  s <- .apr_project6(fx, version, lane_id, kind, "a"); was <- .apr_was(s); if (kind != "two") point(s, "first.json"); .apr_designs(s, "before", was)
  .apr_open(s, function(b) { .apr_shown(b, known); .apr_designs(b, "loaded", was)
    if (kind == "two") { point(b, "first.json"); .apr_load_now(b, known, "the first session loaded after the second"); .apr_designs(b, "first session", was); point(b, "second.json"); .apr_load_now(b, known, "the second again"); .apr_designs(b, "second again", was); point(b, "first.json"); .apr_load_now(b, known, "the first again"); .apr_designs(b, "first again", was) }
    .apr_step(b, "run as loaded", .apr_who(b, .apr_run(b, "run as loaded"), known, "run as loaded")); if (full) { .apr_sum_all(b, known, "opened"); .apr_designs(b, "after the report", was) }
    .apr_load_now(b, known, "loaded a second time"); .apr_designs(b, "second load", was); s2 <<- .apr_snapshot(b, "again") })
  if (!is.null(s2)) .apr_open(s2, function(b) { .apr_shown(b, known); .apr_designs(b, "reopened", was); if (kind %in% c("late", "swap", "gone")) .apr_step(b, "own folder imported", { .apr_try_import_keep(b, b$source_dir); .apr_confirm(b); Sys.sleep(6); e2e_wait_for_idle(b$driver, timeout = 240000L); .apr_heard(b, "own folder imported"); cat("APR", b$label, "Design page:", .apr_page(b), "\n"); .apr_designs(b, "own folder imported", was) }) })
  if ("data" %in% more) { d <- .apr_project6(fx, version, lane_id, kind, "data"); f <- file.path(d$source_dir, "data_cln.tab"); x <- utils::read.delim(f, check.names = FALSE, quote = ""); n <- names(x)[vapply(x, is.double, NA)]; x[n] <- lapply(x[n], `*`, 4); utils::write.table(x, f, sep = "\t", row.names = FALSE, quote = FALSE); w <- .apr_was(d); cat("APR", d$label, "data_cln.tab replaced by other values\n"); .apr_open(d, function(b) { .apr_shown(b, known); .apr_who(b, .apr_run(b, "as loaded"), known, "as loaded"); .apr_designs(b, "data replaced", w) }) }
  if ("locked" %in% more) for (x in c("design_matrix.tab", "contrast_strings.tab")) { d <- .apr_project6(fx, version, lane_id, kind, sub("_.*", "", x)); w <- .apr_was(d); if (x == "contrast_strings.tab") writeLines("groupWT-groupKO", file.path(d$source_dir, x)); Sys.chmod(file.path(d$source_dir, x), "0444"); .apr_open(d, function(b) { .apr_shown(b, known); .apr_designs(b, paste(x, "read-only"), w) }) }
  expect_true(TRUE)
})
# other settings run after the Save: is the session opened without its older results?
.apr_case_diff6 <- function(lane_id) test_that(paste("APRD6", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRD6", lane_id, environment()); known <- list(); s <- list(); set <- function(b, id, v) .apr_step(b, paste(id, "set to", v), e2e_set_input_and_idle(b$driver, e2e_input_id("proteomics", "da", id), v, timeout = 60000L))
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); known$first <- .apr_run(a, "first"); .apr_sum_all(a, known, "first"); m <- .apr_result_md5(a)
    for (q in c(0.0501, 0.01)) { .uxm_tab(a, "da"); set(a, "da_q_val_thresh", q); known[[paste0("q", q)]] <- .apr_run(a, paste("q-value", q)); cat("APR", a$label, "changed by the run with q-value", q, ":", paste(basename(.apr_differs(m, .apr_result_md5(a))), collapse = ", "), "\n"); s[[paste0("q", q)]] <- .apr_snapshot(a, paste0("q", q)) } }); e2e_stop_driver(a$driver)
  for (n in names(s)) .apr_open(s[[n]], function(b) { .apr_shown(b, known); .apr_sum_all(b, known, paste("opened after the run with", n)) }); expect_true(TRUE)
})
# parquet report whose q-values are stored in single precision, as DIA-NN stores them
.apr_case_f32 <- function() test_that("APRF32 prot_dia", {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[["prot_dia"]]; a <- .apr_begin("APRF32", "prot_dia", environment()); known <- list(); s <- list(); f32 <- function(x) readBin(writeBin(as.double(x), raw(), size = 4), "double", length(x), size = 4)
  t <- utils::read.delim(e2e_lane_seed_path(lane), check.names = FALSE, quote = ""); for (n in names(t)[vapply(t, is.double, NA)]) t[[n]] <- f32(if (grepl("Q.Value", n)) t[[n]] / 100 else t[[n]]); p <- file.path(tempdir(), "report.parquet"); arrow::write_parquet(t, p)
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .apr_step(a, "parquet report imported", { for (i in 1:12) { up <- try(e2e_upload_file(a$driver, e2e_input_id("proteomics", "import", "search_results_standard"), p), silent = TRUE); if (!inherits(up, "try-error")) break; Sys.sleep(5) }; e2e_wait_for_idle(a$driver, timeout = 120000L); e2e_click_process_import(a$driver, "proteomics"); Sys.sleep(20); .apr_heard(a, "parquet import"); ok <- try(e2e_wait_for_step_status(a$driver, "proteomics", "setup_import", "complete", timeout = 120000L), silent = TRUE); if (inherits(ok, "try-error")) { cat("APR", a$label, "second press\n"); e2e_click_process_import(a$driver, "proteomics"); Sys.sleep(20); .apr_heard(a, "second press"); e2e_wait_for_step_status(a$driver, "proteomics", "setup_import", "complete", timeout = 180000L) } })
    .uxd_design(a, lane); .uxd_save(a); .apr_qc_norm(a); .uxm_tab(a, "da"); known$first <- .apr_run(a, "first"); .apr_save_args(a, "first"); s$one <- .apr_snapshot(a, "one") }); e2e_stop_driver(a$driver)
  .apr_open(s$one, function(b) { .apr_shown(b, known); f <- file.path(b$source_dir, "data_cln.tab"); one <- readLines(f); .apr_step(b, "own folder, then Save Design", { .apr_try_import_keep(b, b$source_dir); .apr_confirm(b); Sys.sleep(6); e2e_wait_for_idle(b$driver, timeout = 240000L); .apr_plain_save(b, "Save Design, nothing changed") }); two <- readLines(f); i <- which(one != two); cat("APR", b$label, "data_cln.tab:", length(i), "of", length(one), "lines differ after Save Design\n"); if (length(i)) cat("APR", b$label, "before:", one[i[1L]], "\nAPR", b$label, "after:", two[i[1L]], "\n"); .apr_load_now(b, known, "after Save Design"); s$two <<- .apr_snapshot(b, "two") })
  if (!is.null(s$two)) .apr_open(s$two, function(b) .apr_shown(b, known)); expect_true(TRUE)
})
# ---- which settings lines differ after a design change in an earlier version, and the same project with only the design changed ----
.apr_case_cfg6 <- function(version, lane_id, kind) test_that(paste("APRG6", version, lane_id, kind), {
  skip_if_no_e2e_browser(); fx <- .apr_fixture2(version, lane_id, kind); known <- list(old = .apr_old_da(fx)); s <- .apr_project6(fx, version, lane_id, kind, "only"); s$label <- sub("APRS6", "APRG6", s$label); ini <- file.path(s$source_dir, "config.ini"); s2 <- NULL
  first <- paste(readLines(file.path(fx, "first.json"), warn = FALSE), collapse = " "); tars <- list.files(s$source_dir, "[.]msdia[.]tar$", full.names = TRUE); tar <- tars[vapply(basename(tars), grepl, NA, x = first, fixed = TRUE)][[1L]]
  x <- tempfile("tar"); dir.create(x); utils::untar(tar, exdir = x); held <- Filter(function(f) any(grepl("^plots_format=", readLines(f, warn = FALSE), useBytes = TRUE)), Filter(function(f) file.size(f) < 1e5, list.files(file.path(x, "files"), full.names = TRUE)))
  cat("APR", s$label, "session file", basename(tar), "| settings files in it:", length(held), "| project config.ini has the app's time:", !is.null(getFromNamespace("readOmicsDaFormulaTime", "MultiScholaR")(s$source_dir)), "\n")
  a <- readLines(held[[1L]], warn = FALSE); b <- readLines(ini, warn = FALSE); cat("APR", s$label, "config.ini lines of the session:", paste(setdiff(a, b), collapse = " // "), "\n"); cat("APR", s$label, "config.ini lines of the project:", paste(setdiff(b, a), collapse = " // "), "\n")
  file.copy(held[[1L]], ini, overwrite = TRUE); cat("APR", s$label, "config.ini set to the session's: only the design differs now\n")
  file.copy(file.path(fx, "first.json"), file.path(s$source_dir, "filtered_session_latest.json"), overwrite = TRUE); was <- .apr_was(s); .apr_designs(s, "before", was)
  .apr_open(s, function(b) { .apr_shown(b, known); .apr_designs(b, "loaded", was); .apr_step(b, "run as loaded", .apr_who(b, .apr_run(b, "run as loaded"), known, "run as loaded")); .apr_sum_all(b, known, "opened"); .apr_designs(b, "after the report", was); .apr_load_now(b, known, "loaded a second time"); .apr_designs(b, "second load", was); s2 <<- .apr_snapshot(b, "again") })
  if (!is.null(s2)) .apr_open(s2, function(b) { .apr_shown(b, known); .apr_designs(b, "reopened", was); .apr_step(b, "own folder imported", { .apr_try_import_keep(b, b$source_dir); .apr_confirm(b); Sys.sleep(6); e2e_wait_for_idle(b$driver, timeout = 240000L); .apr_heard(b, "own folder imported"); cat("APR", b$label, "Design page:", .apr_page(b), "\n"); .apr_designs(b, "own folder imported", was) }) })
  expect_true(TRUE)
})
# ---- seventh round: is data_cln.tab ever left alone although the table in use differs, or written wrongly? The probe branch writes the table in use beside the project after each save ----
.apr_tab <- function(f) { x <- suppressWarnings(vroom::vroom(f, delim = "\t", col_types = vroom::cols(.default = "c"), show_col_types = FALSE, altrep = FALSE, quote = "")); as.data.frame(x) }
.apr_same_table <- function(a, b) { # by value: text equal, or both numbers equal to 14 digits, or both missing
  if (!identical(dim(a), dim(b)) || !identical(names(a), names(b))) return(sprintf("DIFFERENT SHAPE %s x %s against %s x %s", nrow(a), ncol(a), nrow(b), ncol(b)))
  bad <- vapply(names(a), function(n) { x <- a[[n]]; y <- b[[n]]; x[x %in% c("NA", "")] <- NA; y[y %in% c("NA", "")] <- NA; same <- (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y); same[is.na(same)] <- FALSE; i <- which(!same); if (!length(i)) return(0L); p <- suppressWarnings(as.numeric(x[i])); q <- suppressWarnings(as.numeric(y[i])); ok <- !is.na(p) & !is.na(q) & abs(p - q) <= 1e-13 * pmax(abs(p), abs(q)); sum(!ok) }, 1L)
  if (sum(bad)) paste("DIFFERENT VALUES", paste(names(bad)[bad > 0], bad[bad > 0], sep = ":", collapse = ", ")) else "same values" }
.apr_oracle <- function(b, when, before = NULL) { d <- file.path(dirname(b$base), "apr_oracle"); f <- list.files(d, "[.]tab$", full.names = TRUE); f <- f[order(as.integer(gsub("\\D", "", basename(f))))]; file <- file.path(b$source_dir, "data_cln.tab"); now <- unname(tools::md5sum(file))
  if (!length(f)) { cat("APR", b$label, when, "ORACLE: no save seen\n"); return(invisible(now)) }; last <- f[length(f)]; want <- .apr_tab(last); have <- .apr_tab(file); d <- .uxd_read(b$source_dir, "design_matrix.tab")
  cat("APR", b$label, when, "ORACLE save", basename(last), "| app left the file alone:", readLines(sub("tab$", "txt", last)), "| file", if (identical(now, before)) "untouched" else "written", "| the file against the table in use:", .apr_same_table(have, want), "| rows", nrow(have), "| runs in file, not in design:", paste(setdiff(have$Run, as.character(d$Run)), collapse = ","), "| in design, not in file:", paste(setdiff(as.character(d$Run), have$Run), collapse = ","), "\n"); invisible(now) }
.apr_md <- function(b) unname(tools::md5sum(file.path(b$source_dir, "data_cln.tab")))
.apr_imp <- function(b, folder, when) { .apr_try_import_keep(b, folder); .apr_confirm(b); Sys.sleep(6); e2e_wait_for_idle(b$driver, timeout = 240000L); .apr_heard(b, paste(when, "imported")); cat("APR", b$label, when, "Design page:", .apr_page(b), "\n") }
.apr_f32_file <- function(lane) { f32 <- function(x) readBin(writeBin(as.double(x), raw(), size = 4), "double", length(x), size = 4); t <- utils::read.delim(e2e_lane_seed_path(lane), check.names = FALSE, quote = ""); q <- grep("Q.Value", names(t), value = TRUE); for (n in q) { t[[n]] <- t[[n]] / 100; t[[n]][1:3] <- c(1.66533e-16, 3.45e-23, 1e-30) }; for (n in names(t)[vapply(t, is.double, NA)]) t[[n]] <- f32(t[[n]]); if ("Genes" %in% names(t)) t$Genes[t$Protein.Group == t$Protein.Group[[1L]]] <- ""; t$Precursor.Lib.Index <- 99990L + as.integer(factor(t$Precursor.Id)); p <- file.path(tempdir(), "report.parquet"); arrow::write_parquet(t, p); p }
.apr_edit <- function(file, k = 1L) { l <- readLines(file); h <- strsplit(l[[1L]], "\t")[[1L]]; c <- which(h %in% c("Precursor.Quantity", "Intensity", "Abundance", "Precursor.Normalised"))[[1L]]; s0 <- file.size(file); for (i in 2:6) { p <- strsplit(l[[i]], "\t")[[1L]]; v <- p[[c]]; first <- regmatches(v, regexpr("[1-9]", v)); if (!length(first)) next; p[[c]] <- sub("[1-9]", if (first == "9") "7" else "9", v); l[[i]] <- paste(p, collapse = "\t") }; writeLines(l, file); identical(s0, file.size(file)) }
.apr_case_save8 <- function(lane_id, kind = "plain", part = "a") test_that(paste("APRV8", lane_id, kind, part), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin(paste0("APRV8", kind, part), lane_id, environment()); known <- list(); s <- list()
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane)
    if (kind == "parquet") .apr_step(a, "parquet report imported", { e2e_upload_file(a$driver, e2e_input_id("proteomics", "import", "search_results_standard"), .apr_f32_file(lane)); e2e_wait_for_idle(a$driver, timeout = 120000L); e2e_click_process_import(a$driver, "proteomics"); Sys.sleep(20); .apr_heard(a, "parquet import"); e2e_wait_for_step_status(a$driver, "proteomics", "setup_import", "complete", timeout = 180000L) })
    .uxd_design(a, lane); .uxd_save(a); .apr_oracle(a, "first save"); .apr_qc_norm(a); .uxm_tab(a, "da"); known$first <- .apr_run(a, "first"); .apr_save_args(a, "first"); s$one <- .apr_snapshot(a, "one") }); e2e_stop_driver(a$driver)
  start <- function(what) { b <- .apr_reopen(s$one, paste0("-", what)); .apr_watch(b); b }
  copy <- function(b, name) { to <- file.path(tempdir(), paste(kind, part, name, lane_id, sep = "-")); .uxd_copy(b, to); to }
  if (part == "a") { b <- start("own"); .apr_step(b, "own folder, unchanged save", { m <- .apr_md(b); .apr_imp(b, b$source_dir, "own folder"); .apr_plain_save(b, "unchanged save"); .apr_oracle(b, "unchanged save", m); cat("APR", b$label, "bytes as before:", identical(m, .apr_md(b)), "\n"); .apr_load_now(b, known, "after the unchanged save") })
    .apr_step(b, "own folder again, two samples renamed", { .apr_imp(b, b$source_dir, "own folder again"); m <- .apr_md(b); run <- as.character(.uxd_read(b$source_dir, "design_matrix.tab")$Run); for (k in 1:2) .uxd_rename(b, run[[k]], paste0("new_", run[[k]])); .apr_save_any(b, "renamed"); .apr_oracle(b, "renamed", m); m <- .apr_md(b); for (k in 1:2) .uxd_rename(b, paste0("new_", run[[k]]), run[[k]]); .apr_save_any(b, "renamed back"); .apr_oracle(b, "renamed back", m) })
    .apr_step(b, "names of two samples exchanged", { m <- .apr_md(b); .apr_imp(b, b$source_dir, "own folder third"); .uxd_rename_and_swap(b); .apr_save_any(b, "names exchanged"); .apr_oracle(b, "names exchanged", m) }); e2e_stop_driver(b$driver)
    b <- start("gone"); .apr_step(b, "own folder, a sample removed", { m <- .apr_md(b); .apr_imp(b, b$source_dir, "own folder"); run <- as.character(.uxd_read(b$source_dir, "design_matrix.tab")$Run); .uxd_set(b, "main_tabs", "Remove Samples"); e2e_set_selectize_values(b$driver, .uxd_builder(b, "samples_to_remove"), run[[2L]], timeout = 60000L); .uxd_click(b, "remove_samples"); .apr_save_any(b, "sample removed"); .apr_oracle(b, "sample removed", m) })
    .apr_step(b, "the shorter folder imported again, unchanged save", { .apr_imp(b, b$source_dir, "shorter folder"); m <- .apr_md(b); .apr_save_any(b, "shorter, unchanged"); .apr_oracle(b, "shorter, unchanged", m) }); e2e_stop_driver(b$driver)
  } else { b <- start("same"); .apr_step(b, "a folder of the same size with other values", { other <- copy(b, "other"); cat("APR", b$label, "edited copy has the same size:", .apr_edit(file.path(other, "data_cln.tab")), "\n"); .apr_imp(b, b$source_dir, "own folder"); .apr_save_any(b, "own, unchanged"); .apr_oracle(b, "own, unchanged"); .apr_imp(b, other, "same size, other values"); m <- .apr_md(b); cat("APR", b$label, "project file is the imported file:", identical(m, unname(tools::md5sum(file.path(other, "data_cln.tab")))), "\n"); .apr_save_any(b, "same size, unchanged"); .apr_oracle(b, "same size, unchanged", m) }); e2e_stop_driver(b$driver)
    b <- start("hand"); .apr_step(b, "the file edited by hand after the import", { .apr_imp(b, b$source_dir, "own folder"); f <- file.path(b$source_dir, "data_cln.tab"); keep <- file.path(tempdir(), paste0("keep-", kind, lane_id)); file.copy(f, keep, overwrite = TRUE); cat("APR", b$label, "edited by hand, same size:", .apr_edit(f), "\n"); m <- .apr_md(b); .apr_save_any(b, "edited by hand"); .apr_oracle(b, "edited by hand", m); cat("APR", b$label, "after the save the file holds the values before the edit:", .apr_same_table(.apr_tab(f), .apr_tab(keep)), "\n") }); e2e_stop_driver(b$driver)
    b <- start("tech"); .apr_step(b, "technical replicates set", { m <- .apr_md(b); .apr_imp(b, b$source_dir, "own folder"); run <- as.character(.uxd_read(b$source_dir, "design_matrix.tab")$Run); .uxd_set(b, "main_tabs", "Technical Replicates"); e2e_set_selectize_values(b$driver, .uxd_builder(b, "tech_rep_samples"), run[1:2], timeout = 60000L); .uxd_click(b, "assign_tech_reps"); .apr_save_any(b, "technical replicates"); .apr_oracle(b, "technical replicates", m) }); e2e_stop_driver(b$driver)
    b <- start("session"); .apr_step(b, "session loaded, own folder, group exchanged", { .apr_load_now(b, known, "session"); m <- .apr_md(b); .apr_imp(b, b$source_dir, "own folder"); .apr_swap_groups(b); .apr_save_any(b, "groups exchanged"); .apr_oracle(b, "groups exchanged", m) }); e2e_stop_driver(b$driver) }
  expect_true(TRUE)
})
# ---- seventh round, second part: a session loaded, the Design page's Save pressed with nothing changed, and the same session loaded again ----
.apr_case_loadsave9 <- function(lane_id, kind = "parquet", part = "raw") test_that(paste("APRV9", lane_id, kind, part), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin(paste0("APRV9", kind, part), lane_id, environment()); known <- list(); s <- list()
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane)
    if (kind == "parquet") .apr_step(a, "parquet report imported", { e2e_upload_file(a$driver, e2e_input_id("proteomics", "import", "search_results_standard"), .apr_f32_file(lane)); e2e_wait_for_idle(a$driver, timeout = 120000L); e2e_click_process_import(a$driver, "proteomics"); Sys.sleep(20); .apr_heard(a, "parquet import"); e2e_wait_for_step_status(a$driver, "proteomics", "setup_import", "complete", timeout = 180000L) })
    .uxd_design(a, lane); .uxd_save(a); cat("APR", a$label, "first save bytes:", .apr_md(a), "\n"); .apr_qc_norm(a); .uxm_tab(a, "da"); known$first <- .apr_run(a, "first"); .apr_save_args(a, "first"); s$one <- .apr_snapshot(a, "one") }); e2e_stop_driver(a$driver)
  again <- function(snap, tag, known) { b <- .apr_reopen(snap, paste0("-", tag)); .apr_watch(b); .apr_step(b, paste(tag, "loaded, saved unchanged, loaded again"), { .apr_load_now(b, known, paste(tag, "first load")); m <- .apr_md(b); keep <- file.path(tempdir(), paste0("k9-", tag)); file.copy(file.path(b$source_dir, "data_cln.tab"), keep, overwrite = TRUE); cat("APR", b$label, tag, "Design page:", .apr_page(b), "\n"); .apr_plain_save(b, paste(tag, "unchanged save")); n <- .apr_md(b); f <- file.path(b$source_dir, "data_cln.tab"); cat("APR", b$label, tag, "data file bytes as before the save:", identical(m, n), "| values:", .apr_same_table(.apr_tab(f), .apr_tab(keep)), "| lines that differ:", sum(readLines(f) != readLines(keep)), "\n") }); e2e_stop_driver(b$driver)
    c <- .apr_reopen(b, paste0("-", tag, "again")); .apr_watch(c); .apr_step(c, paste(tag, "loaded in a new app"), { .apr_load_now(c, known, paste(tag, "second load")); cat("APR", c$label, tag, "Design page after the second load:", .apr_page(c), "\n") }); e2e_stop_driver(c$driver) }
  if (part == "raw") again(s$one, "raw", known) else { b <- .apr_reopen(s$one, "-own"); .apr_watch(b)
    .apr_step(b, "own folder, unchanged save, analysis again", { m <- .apr_md(b); .apr_imp(b, b$source_dir, "own folder"); .apr_save_any(b, "own, unchanged save"); cat("APR", b$label, "own folder saved unchanged, bytes as before:", identical(m, .apr_md(b)), "\n"); .apr_qc_norm(b); .uxm_tab(b, "da"); known$second <- .apr_run(b, "second"); .apr_save_args(b, "second"); s$two <- .apr_snapshot(b, "two") }); e2e_stop_driver(b$driver); if (!is.null(s$two)) again(s$two, "own", known) }
  expect_true(TRUE)
})
# ---- seventh round, third part: names changed after an import of the own folder, no session loaded in between ----
.apr_case_names10 <- function(lane_id) test_that(paste("APRV10", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; a <- .apr_begin("APRV10", lane_id, environment()); s <- list()
  e2e_with_failure_artifacts(a$driver, a$label, { .apr_data(a, lane); .uxd_design(a, lane); .uxd_save(a); .apr_oracle(a, "first save"); s$one <- .apr_snapshot(a, "one") }); e2e_stop_driver(a$driver)
  b <- .apr_reopen(s$one, "-names"); .apr_watch(b)
  .apr_step(b, "two samples renamed", { m <- .apr_md(b); .apr_imp(b, b$source_dir, "own folder"); run <- as.character(.uxd_read(b$source_dir, "design_matrix.tab")$Run); for (k in 1:2) .uxd_rename(b, run[[k]], paste0("new_", run[[k]])); .apr_save_any(b, "renamed"); .apr_oracle(b, "renamed", m); m <- .apr_md(b); for (k in 1:2) .uxd_rename(b, paste0("new_", run[[k]]), run[[k]]); .apr_save_any(b, "renamed back"); .apr_oracle(b, "renamed back", m) })
  .apr_step(b, "names of two samples exchanged", { m <- .apr_md(b); .apr_imp(b, b$source_dir, "own folder again"); .uxd_rename_and_swap(b); .apr_save_any(b, "names exchanged"); .apr_oracle(b, "names exchanged", m) }); e2e_stop_driver(b$driver)
  expect_true(TRUE)
})
# ---- seventh round, fourth part: an earlier version's project whose two sample NAMES were exchanged after the session; exchanged names change nothing in the results, so the first session's results are the right ones for the folder too ----
.apr_truth <- function(b, when, fx) { sums <- function(dir) { x <- utils::read.delim(file.path(dir, "data_cln.tab"), check.names = FALSE, quote = ""); q <- intersect(c("Precursor.Quantity", "Intensity", "Abundance"), names(x))[[1L]]; tapply(x[[q]], x$Run, sum, na.rm = TRUE) }
  first <- sums(file.path(fx, "folder")); g0 <- .uxd_read(file.path(fx, "folder"), "design_matrix.tab"); g0 <- stats::setNames(as.character(g0$group), g0$Run); now <- sums(b$source_dir); d <- .uxd_read(b$source_dir, "design_matrix.tab")
  from <- vapply(as.character(d$Run), function(r) { if (!r %in% names(now)) return("no data"); i <- which(abs(first - now[[r]]) <= 1e-9 * abs(first)); if (length(i) == 1L) names(first)[[i]] else "unknown" }, ""); wrong <- from %in% names(g0) & g0[from] != as.character(d$group)
  cat("APR", b$label, when, "PROJECT FOLDER by value (name in the folder <- sample whose values it holds, its real group, its group in the folder's design):", paste0(d$Run, "<-", from, "(", g0[from], "/", d$group, ")", ifelse(wrong, " WRONG GROUP", ""), collapse = ", "), "| samples in a wrong group:", sum(wrong), "\n") }
.apr_case_exch11 <- function(version, lane_id) test_that(paste("APRV11", version, lane_id), {
  skip_if_no_e2e_browser(); fx <- .apr_fixture2(version, lane_id, "exch"); known <- list(old = .apr_old_da(fx)); point <- function(s) file.copy(file.path(fx, "first.json"), file.path(s$source_dir, "filtered_session_latest.json"), overwrite = TRUE)
  own <- function(b, when) .apr_step(b, paste(when, "own folder, analysis"), { .apr_imp(b, b$source_dir, when); .apr_confirm(b); cat("APR", b$label, when, "page:", .apr_page(b), "\n"); .apr_truth(b, paste(when, "after the import"), fx); .apr_qc_norm(b); .uxm_tab(b, "da"); .apr_who(b, .apr_run(b, when), known, when) })
  a <- .apr_project6(fx, version, lane_id, "exch", "fresh"); b <- .apr_reopen(a, "-1"); .apr_watch(b); .apr_truth(b, "as the earlier version left it", fx); own(b, "no session loaded"); e2e_stop_driver(b$driver)
  a <- .apr_project6(fx, version, lane_id, "exch", "loaded"); point(a); b <- .apr_reopen(a, "-1"); .apr_watch(b); .apr_step(b, "session loaded", { .apr_load_now(b, known, "earlier session"); .apr_truth(b, "after loading the session", fx) }); e2e_stop_driver(b$driver)
  b <- .apr_reopen(a, "-2"); .apr_watch(b); own(b, "next window"); e2e_stop_driver(b$driver)
  a <- .apr_project6(fx, version, lane_id, "exch", "same"); point(a); b <- .apr_reopen(a, "-1"); .apr_watch(b); .apr_step(b, "session loaded", .apr_load_now(b, known, "earlier session")); own(b, "same window"); e2e_stop_driver(b$driver)
  expect_true(TRUE)
})
# ---- seventh round, fifth part: a sample removed (gone) or two renamed (late) in the earlier version after the session; the folder analysed again without and with the session loaded before ----
.apr_case_again12 <- function(version, lane_id, kind) test_that(paste("APRV12", version, lane_id, kind), {
  skip_if_no_e2e_browser(); fx <- .apr_fixture2(version, lane_id, kind); known <- list(old = .apr_old_da(fx)); point <- function(s) file.copy(file.path(fx, "first.json"), file.path(s$source_dir, "filtered_session_latest.json"), overwrite = TRUE); right <- NULL
  own <- function(b, when) .apr_step(b, paste(when, "own folder, analysis"), { .apr_imp(b, b$source_dir, when); .apr_confirm(b); Sys.sleep(5); e2e_wait_for_idle(b$driver, timeout = 240000L); .apr_heard(b, paste(when, "import settled")); cat("APR", b$label, when, "page:", .apr_page(b), "\n"); .apr_truth(b, paste(when, "after the import"), fx); .apr_qc_norm(b); .uxm_tab(b, "da"); got <- .apr_run(b, when); .apr_who(b, got, known, when); if (is.null(right)) right <<- got })
  a <- .apr_project6(fx, version, lane_id, kind, "fresh"); b <- .apr_reopen(a, "-1"); .apr_watch(b); .apr_truth(b, "as the earlier version left it", fx); own(b, "no session loaded"); e2e_stop_driver(b$driver); known$folder <- right
  a <- .apr_project6(fx, version, lane_id, kind, "loaded"); point(a); b <- .apr_reopen(a, "-1"); .apr_watch(b); .apr_step(b, "session loaded", { .apr_load_now(b, known, "earlier session"); .apr_truth(b, "after loading the session", fx) }); e2e_stop_driver(b$driver)
  b <- .apr_reopen(a, "-2"); .apr_watch(b); own(b, "next window"); e2e_stop_driver(b$driver)
  expect_true(TRUE)
})

# ==== the replicate estimate (28 Dec): technical replicates, Quantile and features that never vary ====
.apr_rep_design <- data.frame(sample = c(paste0("WT_", 1:6), paste0("KO_", 1:6)), group = rep(c("WT", "KO"), each = 6), unit = rep(1:6, each = 2))
.apr_rep_values <- function(n, seed, alike, top = TRUE, bottom = FALSE) withr::with_seed(seed, { d <- .apr_rep_design; y <- rnorm(n, 22, 2) + matrix(rnorm(n * 6, 0, if (alike) .5 else 0), n)[, d$unit] + matrix(rnorm(n * 12, 0, .3), n) + outer(rep(c(0, 1.4, rep(0, 6)), length.out = n), as.numeric(d$group == "KO")); if (top) y[1, ] <- 34 + rnorm(12, 0, .3); if (bottom) y[2, ] <- 13 + rnorm(12, 0, .3); y <- round(2^y, 1); colnames(y) <- d$sample; y })
.apr_rep_files <- function(lane) { dir <- file.path(testthat::test_path("..", "testdata", "e2e"), lane$fixture_dir); utils::write.table(.apr_rep_design[1:2], file.path(dir, "design.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  if (lane$lane_id == "prot_lfq") { f <- file.path(dir, lane$seed_file); t <- utils::read.delim(f, check.names = FALSE); t <- t[!grepl("CON__|REV__", t[[1]]), ][1:150, ]; y <- .apr_rep_values(150, 5, TRUE); keep <- t[!grepl("^LFQ", names(t))]; v <- as.data.frame(y); names(v) <- paste0("LFQ.intensity.", colnames(y)); utils::write.table(cbind(keep[1:4], v, keep[-(1:4)]), f, sep = "\t", row.names = FALSE, quote = FALSE, na = ""); rownames(y) <- t[[1]]; list(all = y) } else {
    one <- function(file, seed, alike, bottom, tag) { y <- .apr_rep_values(45, seed, alike, bottom = bottom); id <- sprintf("%s %d:%d", rep(c("PC", "PE", "TG", "SM", "CE"), 9), 30 + seq_len(45) + if (tag == "neg") 50 else 0, seq_len(45) %% 5); utils::write.table(data.frame(LipidName = id, LipidClass = sub(" .*", "", id), FattyAcid = "16:0/18:1", IonType = if (tag == "neg") "[M-H]-" else "[M+H]+", BaseRt = round(3 + seq_len(45) / 5, 2), CalcMz = 600 + seq_len(45), Grade = "A", y, check.names = FALSE), file.path(dir, file), sep = "\t", row.names = FALSE, quote = FALSE); rownames(y) <- id; y }
    list(LCMS_Pos = one(lane$seed_file, 6, TRUE, TRUE, "pos"), LCMS_Neg = one(lane$assay2_file, 7, FALSE, FALSE, "neg")) } }
# own calculation from the raw numbers of the features the results hold: log2, limma's quantile normalisation, the varying features only
.apr_rep_own <- function(y, offset) { d <- .apr_rep_design; q <- limma::normalizeQuantiles(log2(y + offset)); X <- stats::model.matrix(~ 0 + group, d); b <- paste(d$group, d$unit); r <- apply(q, 1, function(v) max(diff(range(v[1:6])), diff(range(v[7:12])))); use <- r > 1e-9; dc <- function(z) limma::duplicateCorrelation(z, X, block = b)$consensus.correlation; rho <- dc(q[use, ])
  f <- if (rho > .05) limma::lmFit(q, X, block = b, correlation = rho) else { m <- sapply(unique(b), function(u) rowMeans(q[, b == u])); limma::lmFit(m, stats::model.matrix(~ 0 + group, d[match(unique(b), b), ])) }
  e <- limma::eBayes(limma::contrasts.fit(f, limma::makeContrasts(contrasts = "groupKO-groupWT", levels = colnames(X))), trend = TRUE, robust = TRUE); list(rho = rho, all = dc(q), left = sum(!use), p = e$p.value[, 1], lfc = e$coefficients[, 1]) }
.apr_rep_check <- function(a, got, raw, when) { id <- intersect(c("lipid_id", "Protein.Ids"), names(got))[[1L]]; if (when == "run") cat("APR", a$label, "result columns:", paste(utils::head(names(got), 30), collapse = ", "), "\n"); for (s in names(raw)) { t <- if (is.null(got[["assay"]])) got else got[got$assay == s, ]; ids <- rownames(raw[[s]])[rownames(raw[[s]]) %in% t[[id]]]; o <- .apr_rep_own(raw[[s]][ids, ], if (a$omic == "lipidomics") 1 else 0); k <- match(ids, t[[id]]); p <- t[[intersect(c("raw_pvalue", "P.Value"), names(t))[[1L]]]][k]; fc <- as.numeric(t[[intersect(c("logFC", "log2FC"), names(t))[[1L]]]][k])
  cat(sprintf("APR %s %s %s: features %d of %d; own estimate %.6f on the varying ones (%d constant), %.6f on all; largest relative difference in p %.3g, in log2 fold change %.3g\n", a$label, when, s, length(ids), nrow(raw[[s]]), o$rho, o$left, o$all, max(abs(p - o$p) / pmax(o$p, 1e-14)), max(abs(fc - o$lfc)))) } }
.apr_case_rep <- function(lane_id) test_that(paste("APRR", lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; raw <- .apr_rep_files(lane); a <- .apr_begin("APRR", lane_id, environment()); got <- NULL; s <- NULL
  e2e_with_failure_artifacts(a$driver, a$label, {
    .apr_data(a, lane); .uxd_design(a, lane); .apr_heard(a, "(earlier)"); .uxd_set(a, "main_tabs", "Technical Replicates")
    for (g in c("WT", "KO")) for (i in c(1, 3, 5)) { e2e_set_selectize_values(a$driver, .uxd_builder(a, "tech_rep_samples"), e2e_match_available_values(paste0(g, "_", i + 0:1), e2e_selectize_option_values(a$driver, .uxd_builder(a, "tech_rep_samples"), timeout = 60000L)), timeout = 60000L); .uxd_click(a, "assign_tech_reps"); Sys.sleep(1); e2e_wait_for_idle(a$driver, timeout = 90000L) }
    .apr_heard(a, "technical replicates assigned"); .uxd_save(a); Sys.sleep(3); .apr_confirm(a); Sys.sleep(3); e2e_wait_for_idle(a$driver, timeout = 240000L); d <- .uxd_read(a$source_dir, "design_matrix.tab"); cat("APR saved design:", paste(d$Run, d$group, d$replicates, d$tech_rep_group, collapse = "; "), "\n")
    if (a$omic == "proteomics") { e2e_run_prot_protein_qc(a$driver, timeout = 180000L); e2e_wait_for_step_status(a$driver, "proteomics", "quality_control", "complete", timeout = 180000L) } else { e2e_run_lipid_qc_finalize(a$driver, timeout = 180000L); e2e_wait_for_step_status(a$driver, a$omic, "quality_control", "complete", timeout = 180000L) }
    n <- function(x) e2e_input_id(a$omic, "norm", x); pre <- if (a$omic == "proteomics") "prot" else "lipid"; e2e_switch_workflow_tab(a$driver, a$omic, if (pre == "prot") "normalization" else "norm", timeout = 120000L); e2e_wait_for_selector(a$driver, paste0(pre, "-tab-", if (pre == "prot") "normalization" else "norm"), timeout = 120000L)
    if (pre == "lipid") e2e_set_input_and_idle(a$driver, n("apply_itsd"), FALSE, timeout = 120000L); e2e_set_input_and_idle(a$driver, n("norm_method"), "quantile", timeout = 120000L); e2e_set_input_and_idle(a$driver, n("ruv_mode"), "skip", timeout = 120000L); .apr_heard(a, "(earlier)"); e2e_click_testid(a$driver, paste0(pre, "-norm-run"), timeout = 120000L); Sys.sleep(15); e2e_wait_for_idle(a$driver, timeout = 300000L); .apr_heard(a, "Run Normalization with Quantile")
    e2e_set_input_and_idle(a$driver, n("norm_qc_tabs"), "Correlation Filtering", timeout = 120000L); e2e_click_input_id(a$driver, n("skip_correlation_filter"), timeout = 120000L); e2e_click_norm_export(a$driver, a$omic); Sys.sleep(20); e2e_wait_for_idle(a$driver, timeout = 300000L); .apr_heard(a, "correlation filter skipped, session exported")
    .uxm_tab(a, "da"); got <- .apr_run(a, "run"); .apr_heard(a, "Run Differential Analysis"); .apr_rep_check(a, got, raw, "run")
    cat("APR", a$label, "page after the run:", substr(gsub("[[:space:]]+", " ", a$driver$get_js("Array.from(document.querySelectorAll('.tab-pane.active')).filter(function(e){return e.offsetParent!==null}).map(function(e){return e.innerText}).filter(function(t){return /replicate|vary/i.test(t)}).slice(-1).join(' ')")), 1, 2500), "\n")
    .uxm_tab(a, "summary"); e2e_set_input_and_idle(a$driver, e2e_input_id(a$omic, "summary", "experiment_label"), basename(a$base), timeout = 60000L); e2e_set_input_and_idle(a$driver, e2e_input_id(a$omic, "summary", "description"), "made-up data", timeout = 60000L); file.copy(system.file("reports", a$omic, lane$report_template, package = "MultiScholaR"), file.path(a$source_dir, lane$report_template), overwrite = TRUE)
    .apr_step(a, "Save", .apr_save_args(a, "Save")); .apr_step(a, "Copy", .apr_act(a, "copy_publication", "Copy", "copied|copy error|rror")); .apr_step(a, "Report", .apr_act(a, "generate_report", "Report", "generated|rror|please copy"))
    f <- file.path(a$source_dir, "study_parameters.txt"); if (file.exists(f)) { l <- readLines(f, warn = FALSE); cat("APR", a$label, "STUDY PARAMETERS:", paste0("\n   ", grep("replicate|vary|correlation between", l, ignore.case = TRUE, value = TRUE)), "\n") }
    r <- jsonlite::read_json(file.path(a$source_dir, "analysis_record.json"))$analyses$differential_abundance$model; cat("APR", a$label, "RECORD:", as.character(jsonlite::toJSON(r[grepl("replicate|block|correlation", names(r))], auto_unbox = TRUE)), "\n")
    x <- list.files(file.path(a$base, "results_summary"), "[.]docx$", recursive = TRUE, full.names = TRUE); cat("APR", a$label, "reports:", paste(basename(x), file.size(x), collapse = ", "), "\n"); keep <- file.path(testthat::test_path("..", ".."), "re-out"); dir.create(keep, showWarnings = FALSE); for (k in x) { m <- unlist(strsplit(.apr_docx(k), " ## ", fixed = TRUE)); m <- unique(m[grepl("replicate|did not vary", m, ignore.case = TRUE)]); cat("APR", a$label, basename(k), "REPORT SAYS:", paste0("\n   * ", substr(m, 1, 1500)), "\n") }
    s <- .apr_snapshot(a, "done") }); e2e_stop_driver(a$driver)
  if (!is.null(s)) .apr_open(s, function(b) { b1 <- .apr_results(b, "shown"); .apr_rep_check(b, b1, raw, "project opened again, results shown"); .apr_rep_check(b, .apr_run(b, "again"), raw, "run again") }); expect_true(TRUE)
})
