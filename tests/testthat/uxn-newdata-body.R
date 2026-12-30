# Used by test-e2e-ux-fix2-session-newdata-*.R. In the real app: a project is analysed and its session exported; the
# session is loaded and then OTHER intensities (same samples and groups) are imported and analysed. The tables must be
# those of a new project given the other intensities, by value, and not the loaded session's. Proteomics loads into an
# empty project (a project whose data table differs from the session's refuses it). The other omics load in the
# session's own project, in a window that has meanwhile saved the other intensities as a design.
#
# The options of the Normalization and differential pages are read before the runs, by value: the loaded project was run
# with options other than the defaults, and after the load and the new import every option must show what the new project
# shows, except the one changed by hand after the load.

.uxn_options <- c("ruv_design", "ruv_k_rule", "ruv_k_user", "ruv_k_seed", "ruv_k", "ruv_percentage", "ruv_mode",
  "ruv_grouping_variable", "ruv_estimation_counts", "auto_percentage_min", "auto_percentage_max", "k_penalty_weight",
  "norm_method", "apply_itsd", "itsd_aggregation", "log_offset", "min_pearson_correlation_threshold", "formula_string",
  "da_q_val_thresh", "treat_lfc_cutoff", "da_significance_method", "da_test")

.uxn_page <- function(driver, omic, norm_tab, da_tab) {
  for (tab in c(norm_tab, da_tab)) {
    e2e_switch_workflow_tab(driver, omic, tab, timeout = 240000L)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 240000L)
  }
  prefix <- vapply(c("norm", "da"), function(step) sub("x$", "", e2e_input_id(omic, step, "x")), "")
  values <- jsonlite::fromJSON(driver$get_js(paste0("(function(){var v=Shiny.shinyapp.$inputValues,o={};",
    "Object.keys(v).forEach(function(k){o[k.split(':')[0]]=v[k];}); return JSON.stringify(o);})()")), simplifyVector = FALSE)
  ids <- unlist(lapply(prefix, paste0, .uxn_options), use.names = FALSE)
  ids <- ids[ids %in% names(values)]
  stats::setNames(vapply(values[ids], function(value) paste(format(unlist(value)), collapse = ","), ""),
    sub("^.*-", "", ids))
}

# Choose options other than the defaults, by hand, before a run. TRUE when the RUV design is one of them, so that the
# run keeps it.
.uxn_choose <- function(driver, omic, choices) {
  for (step in names(choices)) for (id in names(choices[[step]])) {
    e2e_set_input_and_idle(driver, e2e_input_id(omic, step, id), choices[[step]][[id]], timeout = 240000L)
  }
  invisible(!is.null(choices$norm$ruv_design))
}

# A copy of the lane's import file, under its own name, with the KO samples of every other feature multiplied by four.
.uxn_alter <- function(source) {
  table <- utils::read.delim(source, check.names = FALSE, colClasses = "character", quote = "")
  if ("Precursor.Quantity" %in% names(table)) {
    group <- as.integer(factor(table$Protein.Group))
    rows <- which(startsWith(table$Run, "KO") & group %% 2L == 0L)
    columns <- c("Precursor.Quantity", "Precursor.Normalised")
  } else {
    rows <- seq(2L, nrow(table), by = 2L)
    columns <- grep("KO[_.]|^Sera_", names(table), value = TRUE)
  }
  stopifnot(length(rows) > 0L, length(columns) > 0L)
  for (column in columns) {
    value <- suppressWarnings(as.numeric(table[[column]][rows]))
    changed <- !is.na(value)
    table[[column]][rows][changed] <- format(value[changed] * 4, scientific = FALSE, trim = TRUE)
  }
  folder <- tempfile("uxn-altered-")
  dir.create(folder)
  out <- file.path(folder, basename(source))
  utils::write.table(table, out, sep = "\t", quote = FALSE, row.names = FALSE)
  out
}

.uxn_start <- function(omic, label, root, reopen = FALSE) {
  driver <- e2e_new_app_driver(case_id = paste0(label, if (reopen) "-again"), launch_surface = "run_app",
    timeout = 60000L, load_timeout = 180000L)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, label, root, timeout = 60000L)
  if (reopen) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
  e2e_wait_for_idle(driver, timeout = 240000L)
  driver
}

.uxn_wait_for_file <- function(path) {
  until <- Sys.time() + 300
  while (!file.exists(path)) {
    if (Sys.time() > until) stop("Timed out waiting for the session file", call. = FALSE)
    Sys.sleep(1)
  }
}

.uxn_watch <- function(driver) driver$get_js(paste0("window.__seen=[]; new MutationObserver(function(){",
  "document.querySelectorAll('.shiny-notification-content-text,.shiny-notification-message').forEach(",
  "function(e){var t=e.innerText.trim(); if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(",
  "document.body,{childList:true,subtree:true,characterData:true}); true"))

# Answer the load's questions until it says it has finished.
.uxn_answer_load <- function(driver, omic, done) {
  until <- Sys.time() + 600
  said <- ""
  heard <- character() # every notice seen: they close by themselves, so the last look alone can hold none
  while (!grepl(done, said) && Sys.time() < until) {
    Sys.sleep(1)
    for (confirm in c("confirm_load_session", "confirm_replace_session")) driver$get_js(sprintf(
      "var b=document.getElementById(%s); if (b) b.click(); true",
      jsonlite::toJSON(e2e_input_id(omic, "da", confirm), auto_unbox = TRUE)))
    said <- as.character(driver$get_js(
      "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' ')"))
    heard <- union(heard, said)
  }
  cat("\n---- said ----\n", said, "\n")
  if (!grepl(done, said)) cat("\n---- heard on the way ----", heard, sep = "\n")
  if (!grepl(done, said)) {
    cat("\n---- page ----", as.character(driver$get_js(paste0("JSON.stringify({modal: Array.from(document.querySelectorAll(",
      "'.modal-body')).map(function(e){return e.innerText;}), tab: Array.from(document.querySelectorAll('.tab-pane.active'))",
      ".map(function(e){return e.getAttribute('data-value');}), buttons: Array.from(document.querySelectorAll(",
      "'[data-testid$=da-load-session]')).map(function(e){return [e.id, e.disabled, e.className, e.offsetParent !== null];})})"))),
      sep = "\n")
    cat("---- app log ----", substr(utils::tail(as.character(unlist(driver$get_logs()$message)), 80), 1L, 300L), sep = "\n")
    stop("the load did not finish: ", said)
  }
  e2e_wait_for_idle(driver, timeout = 600000L)
  invisible(said)
}

# The result tables of the differential analysis, and the imported table the design save wrote.
.uxn_tables <- function(paths) {
  da <- list.files(paths$da_output_dir, "[.]tsv$", recursive = TRUE)
  files <- c(stats::setNames(file.path(paths$da_output_dir, da), da))
  imported <- file.path(paths$source_dir, "data_cln.tab")
  if (file.exists(imported)) files <- c(files, "data_cln.tab" = imported)
  stats::setNames(unname(tools::md5sum(files)), names(files))
}

# Two batches, alternating over each group's samples, entered before the design is saved.
.uxn_assign_batches <- function(driver, lane) {
  builder <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
  design <- e2e_read_lane_design(lane)
  batch <- stats::ave(seq_len(nrow(design)), design$group, FUN = function(x) seq_along(x) %% 2L + 1L)
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = 60000L)
  for (value in 1:2) {
    available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = 60000L)
    e2e_set_selectize_values(driver, builder("selected_runs"),
      e2e_match_available_values(design$sample[batch == value], available), timeout = 60000L)
    e2e_set_input_and_idle(driver, builder("batch_value"), as.character(value), timeout = 60000L)
    e2e_click_input_id(driver, builder("assign_batch"), timeout = 60000L)
    e2e_wait_for_idle(driver, timeout = 60000L)
  }
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = 60000L)
}

.uxn_archives <- function(paths) list.files(paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE)

.uxn_export_again <- function(driver, omic, paths, press) {
  before <- .uxn_archives(paths)
  e2e_switch_workflow_tab(driver, omic, if (identical(omic, "proteomics")) "normalization" else "norm", timeout = 240000L)
  press(driver)
  until <- Sys.time() + 600
  while (!length(setdiff(.uxn_archives(paths), before))) {
    if (Sys.time() > until) stop("Timed out waiting for the second session file", call. = FALSE)
    Sys.sleep(1)
  }
  e2e_wait_for_idle(driver, timeout = 600000L)
}

# `shipped`: the journey leaves the RUV choice as the app ships it (the others choose it).
.uxn_prot <- function(lane_id, batch = FALSE, shipped = FALSE) {
  lane <- read_e2e_manifest()[[lane_id]]
  limpa <- identical(lane_id, "prot_dia_limpa")
  omic <- "proteomics"
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  list(omic = omic, seed = e2e_lane_seed_path(lane), paths = e2e_proteomics_project_paths,
    norm_tab = "normalization", da_tab = "differential_expression",
    export = function(driver) e2e_click_norm_export(driver, omic),
    choices = list(norm = if (!limpa) list(norm_method = "quantile", ruv_design = "groups_all_features",
      ruv_k_rule = "user", ruv_k_user = 2), da = list(da_q_val_thresh = 0.1, treat_lfc_cutoff = 0.1)),
    analyse = function(driver, file, paths, design_only = FALSE, ready = function(driver) NULL) {
      guiEntryInstallUniprotCache(paths)
      upload <- e2e_upload_lane_inputs
      environment(upload) <- list2env(list(e2e_lane_seed_path = function(...) file), parent = environment(upload))
      e2e_switch_workflow_tab(driver, omic, "setup_import", timeout = 240000L)
      upload(driver, lane)
      if (limpa) e2e_set_input_and_idle(driver, input("import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
      e2e_click_process_import(driver, omic)
      e2e_answer_start_again(driver)
      e2e_wait_for_idle(driver, timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
      .uxn_watch(driver)
      complete <- e2e_complete_prot_design_from_manifest
      if (batch) environment(complete) <- list2env(list(e2e_click_input_id = function(driver, input_id, ...) {
        if (identical(input_id, input("design", "builder-save_results"))) .uxn_assign_batches(driver, lane)
        e2e_click_input_id(driver, input_id, ...)
      }), parent = environment(complete))
      complete(driver, lane, timeout = 180000L)
      e2e_click_optional_input_id(driver, input("design", "confirm_design_resave"), timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
      said <- paste(unlist(driver$get_js("window.__seen")), collapse = " | ")
      cat("\n---- design save said ----\n", said, "\n")
      expect_false(grepl("nothing changed", said, fixed = TRUE))
      if (design_only) return(invisible(NULL))
      if (limpa) {
        e2e_run_prot_dia_limpa_qc(driver, timeout = 240000L)
        e2e_wait_for_r6_state(driver, omic, "peptide_count_filtered", timeout = 60000L)
        chosen <- isTRUE(ready(driver))
        e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 900000L,
          ruv_design = if (shipped || chosen) NULL else "groups_all_features")
      } else {
        if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(driver, timeout = 240000L) else
          e2e_run_prot_protein_qc(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 240000L)
        chosen <- isTRUE(ready(driver))
        e2e_run_prot_normalization_export(driver, timeout = 900000L, ruv_design = if (shipped || chosen) NULL else "none")
      }
      e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 900000L)
      e2e_switch_workflow_tab(driver, omic, "differential_expression", timeout = 240000L)
      e2e_click_da_run(driver, omic)
      e2e_click_optional_input_id(driver, input("da", "acknowledge_qvalue_warning"), timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "differential_expression", "complete", timeout = 600000L)
      e2e_wait_for_idle(driver, timeout = 600000L)
    },
    # The test file chooser cannot hand a proteomics archive to another project: it and its pointer are put into the
    # empty project's session folder, and Load reads it without a choice.
    empty_project = TRUE,
    load = function(driver, archive,
                    done = "Its differential abundance results are shown[.] Next: open 'Summary and report'[.]") {
      e2e_switch_workflow_tab(driver, omic, "differential_expression", timeout = 240000L)
      e2e_click_da_load_session(driver, omic)
      # results brought back by the session are the finished step, and the message then points to the summary
      .uxn_answer_load(driver, omic, done)
    })
}

.uxn_wide <- function(omic) {
  lane <- read_e2e_manifest()[[c(lipidomics = "lipid_canonical", metabolomics = "metab_gc")[[omic]]]]
  lipid <- identical(omic, "lipidomics")
  list(omic = omic, seed = e2e_lane_seed_path(lane),
    paths = if (lipid) e2e_lipidomics_project_paths else e2e_metabolomics_project_paths,
    norm_tab = "norm", da_tab = "de",
    export = function(driver) e2e_click_norm_export(driver, omic),
    choices = list(norm = list(ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_user = 2),
      da = list(da_q_val_thresh = 0.1, treat_lfc_cutoff = 0.1)),
    analyse = function(driver, file, paths, design_only = FALSE, ready = function(driver) NULL) {
      upload <- e2e_upload_lane_inputs
      environment(upload) <- list2env(list(e2e_lane_seed_path = function(...) file), parent = environment(upload))
      e2e_switch_workflow_tab(driver, omic, "import", timeout = 240000L)
      upload(driver, lane)
      e2e_click_process_import(driver, omic)
      e2e_answer_start_again(driver)
      e2e_wait_for_idle(driver, timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
      design <- if (lipid) e2e_complete_lipid_design_from_manifest else e2e_complete_metab_design_from_manifest
      design(driver, lane, timeout = 180000L)
      e2e_click_optional_input_id(driver, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
      if (design_only) return(invisible(NULL))
      (if (lipid) e2e_run_lipid_qc_finalize else e2e_run_metab_qc_finalize)(driver, timeout = 180000L)
      e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
      chosen <- isTRUE(ready(driver))
      (if (lipid) e2e_run_lipid_normalization_export else e2e_run_metab_normalization_export)(driver, timeout = 600000L,
        ruv_design = if (chosen) NULL else "none")
      e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
      e2e_click_da_run(driver, omic, timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = 600000L)
      e2e_wait_for_idle(driver, timeout = 600000L)
    },
    load = function(driver, archive) {
      e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
      e2e_upload_file(driver, e2e_input_id(omic, "da", "session_archive_standard"), archive)
      Sys.sleep(5)
      e2e_wait_for_idle(driver, timeout = 240000L)
      e2e_click_da_load_session(driver, omic)
      .uxn_answer_load(driver, omic, "loaded[.]")
    })
}

.uxn_rna <- function(envir = parent.frame()) {
  skipWithoutTrxDeclReference()
  omic <- "transcriptomics"
  h <- new.env(parent = environment())
  for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, h)
  }
  reference <- trxDeclReference("trx_edge_12", env = envir)
  design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  timeout <- 300000L
  list(omic = omic, seed = file.path(reference$dir, "counts.tsv"), paths = h$.e2e_trx_project_paths,
    norm_tab = "norm", da_tab = "de",
    export = function(driver) e2e_click_testid(driver, "trx-norm-export-session", timeout = timeout),
    choices = list(norm = list(ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_user = 2),
      da = list(da_q_val_thresh = 0.1, treat_lfc_cutoff = 0.1, da_test = "limma_voom")),
    analyse = function(driver, file, paths, design_only = FALSE, ready = function(driver) NULL) {
      e2e_switch_workflow_tab(driver, omic, "import", timeout = timeout)
      h$.e2e_trx_import(driver, file, timeout)
      e2e_answer_start_again(driver)
      e2e_wait_for_idle(driver, timeout = timeout)
      e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = timeout)
      h$.e2e_trx_design(driver, design, timeout)
      e2e_click_optional_input_id(driver, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = timeout)
      if (design_only) return(invisible(NULL))
      h$.e2e_trx_qc(driver, timeout)
      e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = timeout)
      ready(driver)
      e2e_switch_workflow_tab(driver, omic, "norm", timeout = timeout)
      e2e_choose_ruv_design(driver, omic, "groups_all_features", timeout = timeout)
      e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
      e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = timeout)
      e2e_click_testid(driver, "trx-norm-export-session", timeout = timeout)
      e2e_wait_for_idle(driver, timeout = timeout)
      e2e_switch_workflow_tab(driver, omic, "de", timeout = timeout)
      e2e_click_testid(driver, "trx-da-run", timeout = timeout)
      e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = timeout)
      e2e_wait_for_idle(driver, timeout = timeout)
    },
    load = function(driver, archive) {
      e2e_switch_workflow_tab(driver, omic, "de", timeout = timeout)
      e2e_upload_file(driver, e2e_input_id(omic, "da", "session_archive_standard"), archive)
      Sys.sleep(5)
      e2e_wait_for_idle(driver, timeout = timeout)
      e2e_click_testid(driver, "trx-da-load-session", timeout = timeout)
      .uxn_answer_load(driver, omic, "loaded[.]")
    })
}

uxn_journey <- function(family, tag) {
  skip_if_no_e2e_browser()
  root <- file.path(tempdir(), paste0("E2E-UXN-", tag, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  labels <- c(a = paste0("UXN-", tag, "-a"), r = paste0("UXN-", tag, "-r"))
  altered <- .uxn_alter(family$seed)
  run <- function(label, code, reopen = FALSE) {
    driver <- .uxn_start(family$omic, label, root, reopen)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, label, code(driver))
  }
  reference_paths <- family$paths(root, labels[["r"]])
  pages <- new.env()
  page <- function(driver) .uxn_page(driver, family$omic, family$norm_tab, family$da_tab)
  run(labels[["r"]], function(driver) family$analyse(driver, altered, reference_paths,
    ready = function(driver) pages$new <- page(driver)))
  reference <- .uxn_tables(reference_paths)
  paths <- family$paths(root, labels[["a"]])
  run(labels[["a"]], function(driver) {
    family$analyse(driver, family$seed, paths, ready = function(driver) .uxn_choose(driver, family$omic, family$choices))
    .uxn_export_again(driver, family$omic, paths, family$export)
  })
  .uxn_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json"))
  original <- .uxn_tables(paths)
  # The comparison below can fail: the other intensities give other result tables.
  expect_gt(length(reference), 0L)
  expect_false(identical(reference, original[names(reference)]))
  archives <- .uxn_archives(paths)
  archive <- archives[[which.max(as.numeric(file.mtime(archives)))]]
  loaded_paths <- paths
  # One option changed by hand after the load stays.
  by_hand <- function(driver) {
    pages$loaded <- page(driver)
    .uxn_choose(driver, family$omic, list(norm = list(k_penalty_weight = 0.7)))
  }
  finish <- function(driver) {
    family$analyse(driver, altered, loaded_paths, ready = function(driver) pages$after <- page(driver))
    for (id in union(names(pages$new), names(pages$after))) cat("\nPAGE |", tag, "|", id, "| new project:",
      pages$new[id], "| after the load:", pages$loaded[id], "| after the new import:", pages$after[id])
    cat("\n")
    expected <- pages$new
    if ("k_penalty_weight" %in% names(expected)) expected[["k_penalty_weight"]] <- "0.7"
    # The load did fill something, so that the comparison can fail.
    expect_false(identical(pages$loaded[names(expected)], pages$new))
    expect_identical(pages$after[names(expected)], expected)
    after <- .uxn_tables(loaded_paths)
    cat("\nCOMPARED |", tag, "| files:", length(reference), "| equal to the new project's:",
      identical(after[names(reference)], reference), "| equal to the loaded session's:",
      identical(after[names(reference)], original[names(reference)]), "\n")
    expect_identical(after[names(reference)], reference)
  }
  if (isTRUE(family$empty_project)) {
    loaded_paths <- family$paths(root, paste0(labels[["a"]], "-empty"))
    run(paste0(labels[["a"]], "-empty"), function(second) {
      dir.create(loaded_paths$source_dir, recursive = TRUE, showWarnings = FALSE)
      stopifnot(all(file.copy(c(archive, file.path(paths$source_dir, "filtered_session_latest.json")),
        loaded_paths$source_dir)))
      family$load(second, archive)
      by_hand(second)
      finish(second)
    })
  } else {
    # The session's own project in a new window, so that nothing chosen by hand is left on the pages. The other
    # intensities are saved as a design first, so that the window holds a design commit of its own.
    run(labels[["a"]], reopen = TRUE, function(second) {
      family$analyse(second, altered, paths, design_only = TRUE)
      family$load(second, archive)
      by_hand(second)
      finish(second)
    })
  }
}
