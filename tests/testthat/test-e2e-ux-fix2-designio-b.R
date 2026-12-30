library(testthat)

# A saved design folder opened in a new project, in the running app: the Design page lists the folder's samples, groups,
# factors and comparisons, each value with its own sample name (one sample renamed and two names swapped before the
# folder was saved), and saving again, undo and the session export work. Lines starting `UXD` are what the run found.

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

# The design table as the page shows it (all rows), or NULL when the page shows no table.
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
  # the page's column words, back to the file's names
  words <- c(Sample = "Run", Group = "group", "Factor 1" = "factor1", "Factor 2" = "factor2", "Factor 3" = "factor3",
    "Biological replicate" = "replicates", "Technical replicate" = "tech_reps", Batch = "batch",
    "Sample type" = "sample_role")
  shown <- names(out) %in% names(words)
  names(out)[shown] <- unname(words[names(out)[shown]])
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

# Groups from the lane's design file, every sample assigned, the first contrast KO vs WT (else the two groups), saved.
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

# One sample renamed and the names of one sample of each group swapped; returns old name -> new name.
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

# Per sample name, the sum of every numeric column of the long table.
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
  field <- e2e_input_id(app$omic, "design", if (identical(app$omic, "proteomics")) "import_dir_text" else "import_dir")
  # the field is bound after the dialog opens
  e2e_wait_for_js(app$driver, sprintf(paste0("(function(){var e=document.getElementById(%s); return !!(e && ",
    "e.classList.contains('shiny-bound-input') && !document.documentElement.classList.contains('shiny-busy'));})()"),
    jsonlite::toJSON(field, auto_unbox = TRUE)), timeout = 60000L)
  e2e_set_input_and_idle(app$driver, field, folder, timeout = 60000L)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_import"), timeout = 120000L)
  e2e_answer_start_again(app$driver)
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  e2e_wait_for_step_status(app$driver, app$omic, "design_matrix", "complete", timeout = 180000L)
}

# What the Design page shows against the saved folder's own files.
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
  groups <- paste0("group", unique(saved$group))
  shown <- e2e_read_until(function() .uxd_text(app, "defined_contrasts_display"),
    function(x) all(vapply(groups, grepl, NA, x = x, fixed = TRUE)))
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

# QC and normalisation, one QC step undone and done again, and the session export.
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
  # the export writes its files in the worker: they can follow the page going idle
  until <- Sys.time() + 300
  while (!any(grepl("^session_state_.*[.]RDS$|filtered", list.files(app$source_dir, recursive = TRUE))) &&
      Sys.time() < until) Sys.sleep(2)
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
    e2e_answer_start_again(first$driver)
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

test_that("UXD DIA: the Design page of a project opened from a saved folder", {
  .uxd_proteomics("prot_dia")
})

test_that("UXD DIA with limpa: the Design page of a project opened from a saved folder", {
  .uxd_proteomics("prot_dia_limpa")
})

test_that("UXD MaxQuant LFQ: the Design page of a project opened from a saved folder", {
  .uxd_proteomics("prot_lfq")
})

test_that("UXD TMT: the Design page of a project opened from a saved folder", {
  .uxd_proteomics("prot_tmt")
})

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
      e2e_answer_start_again(first$driver)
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

test_that("UXD lipidomics: the Design page of a project opened from a saved folder", {
  .uxd_other("lipid_canonical", "lipidomics")
})

test_that("UXD metabolomics: the Design page of a project opened from a saved folder", {
  .uxd_other("metab_lc", "metabolomics")
})

test_that("UXD transcriptomics: the Design page of a project opened from a saved folder", {
  .uxd_other("trx_screen", "transcriptomics")
})

# VAL-1259: a saved folder with a donor column and an age column, opened in a new project: the analysis page says how each
# will be used before anything is run.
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
    e2e_answer_start_again(first$driver)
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

test_that("UXD MaxQuant LFQ: the analysis page says how number columns are used before Run", {
  .uxd_labels("prot_lfq", "proteomics")
})

test_that("UXD lipidomics: the analysis page says how number columns are used before Run", {
  .uxd_labels("lipid_canonical", "lipidomics")
})
