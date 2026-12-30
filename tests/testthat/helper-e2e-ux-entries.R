# The real app, one window per omic: what "Load Filtered Session" and a new import do to entries typed on the Design
# page and not saved. Made-up data only.

.uxe_prefix <- c(proteomics = "prot", lipidomics = "lipid", metabolomics = "metab", transcriptomics = "trx")

.uxe_window <- function(omic, label, env = parent.frame()) {
  prefix <- .uxe_prefix[[omic]]
  root <- file.path(tempdir(), paste0(label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  app <- new.env(parent = environment())
  app$omic <- omic
  app$root <- root
  app$source_dir <- file.path(e2e_project_base_dir(root, label), "scripts", omic)
  driver <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = env)
  app$driver <- driver
  app$input <- function(tab, id) e2e_input_id(omic, tab, id)
  app$builder <- function(id) e2e_input_id(omic, "design", paste0("builder-", id))
  app$tab <- function(tab) {
    if (identical(omic, "proteomics")) tab <- c(import = "setup_import", design = "design_matrix", norm = "normalization",
      de = "differential_expression")[[tab]]
    e2e_switch_workflow_tab(driver, omic, tab, timeout = 240000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
  }
  app$text <- function(id) as.character(driver$get_js(sprintf(
    "var e=document.getElementById(%s); e ? e.textContent.trim() : ''", jsonlite::toJSON(id, auto_unbox = TRUE))))
  app$said <- function() as.character(driver$get_js(paste0("Array.from(document.querySelectorAll(",
    "'.shiny-notification, .modal-body')).map(function(e){return e.innerText;}).join(' | ')")))
  app$press <- function(id) driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
    jsonlite::toJSON(id, auto_unbox = TRUE)))
  app$clear <- function() driver$get_js(paste0("document.querySelectorAll('.shiny-notification-close').forEach(",
    "function(e){e.click();}); true"))
  app$listed <- function() {
    app$tab("design")
    app$text(app$builder("defined_contrasts_display"))
  }
  app$saved <- function() gsub('"', "", readLines(file.path(app$source_dir, "contrast_strings.tab"), warn = FALSE))
  # The listed comparison is taken away and `pair` added: typed, not saved.
  app$type <- function(pair) {
    app$tab("design")
    e2e_set_input_and_idle(driver, app$builder("main_tabs"), "Contrasts", timeout = 180000L)
    driver$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
      jsonlite::toJSON(app$builder("defined_contrasts_display"), auto_unbox = TRUE)))
    e2e_wait_for_idle(driver, timeout = 180000L)
    choices <- e2e_selectize_option_values(driver, app$builder("contrast_group1"), timeout = 180000L)
    for (i in 1:2) e2e_set_selectize_values(driver, app$builder(paste0("contrast_group", i)),
      e2e_match_available_values(pair[[i]], choices), timeout = 180000L, multiple = FALSE)
    e2e_click_input_id(driver, app$builder("add_contrast"), timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
    app$listed()
  }
  app$save <- function() {
    app$tab("design")
    app$clear()
    e2e_click_input_id(driver, app$builder("save_results"), timeout = 180000L)
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 600000L)
    app$press(app$input("design", "confirm_design_resave"))
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 600000L)
    app$said()
  }
  # Press Load, with a chosen file or none; what the page then says.
  app$load <- function(file = NULL) {
    app$tab("de")
    app$clear()
    if (!is.null(file)) {
      e2e_upload_file(driver, app$input("da", "session_archive_standard"), file)
      until <- Sys.time() + 120
      while (!identical(driver$get_value(input = app$input("da", "session_archive_standard"))$name, basename(file))) {
        if (Sys.time() > until) stop("Timed out waiting for the chosen session file to arrive", call. = FALSE)
        Sys.sleep(0.5)
      }
    }
    # Messages close by themselves: they are collected as they appear.
    driver$get_js(paste0("window.__seen=[]; if (!window.__watch) { window.__watch=new MutationObserver(function(){",
      "document.querySelectorAll('.shiny-notification, .modal-body').forEach(function(e){var t=e.textContent.trim();",
      "if (t && window.__seen.indexOf(t)<0) window.__seen.push(t);});});",
      "window.__watch.observe(document.body,{childList:true,subtree:true,characterData:true}); } true"))
    e2e_click_testid(driver, paste0(prefix, "-da-load-session"), timeout = 240000L)
    Sys.sleep(8)
    e2e_wait_for_idle(driver, timeout = 600000L)
    said <- as.character(driver$get_js("window.__seen.join(' | ')"))
    cat("\n---- ", omic, " load ", if (is.null(file)) "(no file)" else basename(file), " said: ", said, "\n", sep = "")
    said
  }
  app$cancel <- function() {
    driver$get_js(paste0("Array.from(document.querySelectorAll('.modal-footer button')).filter(function(e){",
      "return /cancel/i.test(e.innerText);}).forEach(function(e){e.click();}); true"))
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 240000L)
  }
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, label, root, timeout = 60000L)
  e2e_wait_for_idle(driver, timeout = 240000L)
  app
}

# The omic's import (of `seed`, else the made-up table of its lane) and its analysis to an exported session.
.uxe_family <- function(omic) {
  if (identical(omic, "transcriptomics")) {
    helpers <- new.env(parent = environment())
    for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
      if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
    }
    reference <- trxDeclReference("trx_edge_12", env = parent.frame())
    design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
    seed <- file.path(reference$dir, "counts.tsv")
    import <- function(app, file = seed) {
      app$tab("import")
      helpers$.e2e_trx_import(app$driver, file, 300000L)
      e2e_answer_start_again(app$driver)
      e2e_wait_for_step_status(app$driver, omic, "setup_import", "complete", timeout = 300000L)
    }
    return(list(pair = c("Sera", "RPMI"), seed = seed, import = import, analyse = function(app) {
      driver <- app$driver
      import(app)
      helpers$.e2e_trx_design(driver, design, 300000L)
      e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 300000L)
      helpers$.e2e_trx_qc(driver, 300000L)
      e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 300000L)
      app$tab("norm")
      e2e_choose_ruv_design(driver, omic, "none", timeout = 300000L)
      e2e_click_testid(driver, "trx-norm-run", timeout = 300000L)
      e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 300000L)
      e2e_click_testid(driver, "trx-norm-export-session", timeout = 300000L)
    }, again = function(app) {
      driver <- app$driver
      helpers$.e2e_trx_qc(driver, 300000L)
      e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 300000L)
      app$tab("norm")
      e2e_choose_ruv_design(driver, omic, "none", timeout = 300000L)
      e2e_click_testid(driver, "trx-norm-run", timeout = 300000L)
      e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 300000L)
      e2e_click_testid(driver, "trx-norm-export-session", timeout = 300000L)
    }))
  }
  lane_id <- c(proteomics = "prot_lfq", lipidomics = "lipid_canonical", metabolomics = "metab_gc")[[omic]]
  lane <- read_e2e_manifest()[[lane_id]]
  import <- function(app, file = NULL) {
    app$tab("import")
    upload <- e2e_upload_lane_inputs
    if (!is.null(file)) environment(upload) <- list2env(list(e2e_lane_seed_path = function(lane) file),
      parent = environment(upload))
    upload(app$driver, lane)
    e2e_click_process_import(app$driver, omic)
    e2e_answer_start_again(app$driver)
    e2e_wait_for_step_status(app$driver, omic, "setup_import", "complete", timeout = 180000L)
  }
  again <- function(app) {
    driver <- app$driver
    switch(omic,
      lipidomics = {
        e2e_run_lipid_qc_finalize(driver, timeout = 180000L)
        e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
        e2e_run_lipid_normalization_export(driver, timeout = 600000L)
      },
      metabolomics = {
        e2e_run_metab_qc_finalize(driver, timeout = 180000L)
        e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
        e2e_run_metab_normalization_export(driver, timeout = 600000L)
      })
    e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 900000L)
  }
  list(pair = strsplit(lane$expected_contrasts[[1]], "_vs_", fixed = TRUE)[[1]], seed = e2e_lane_seed_path(lane),
    again = again, import = import, analyse = function(app) {
      driver <- app$driver
      if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(app$root,
        basename(dirname(dirname(app$source_dir)))))
      import(app)
      switch(omic,
        proteomics = {
          e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
          e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
          e2e_run_prot_protein_qc(driver, timeout = 120000L)
          e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
          e2e_run_prot_normalization_export(driver, timeout = 900000L)
        },
        lipidomics = {
          e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
          e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
          e2e_run_lipid_qc_finalize(driver, timeout = 180000L)
          e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
          e2e_run_lipid_normalization_export(driver, timeout = 600000L)
        },
        metabolomics = {
          e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
          e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
          e2e_run_metab_qc_finalize(driver, timeout = 180000L)
          e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
          e2e_run_metab_normalization_export(driver, timeout = 600000L)
        })
      e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 900000L)
    })
}

.uxe_journey <- function(omic) {
  skip_if_no_e2e_browser()
  if (identical(omic, "transcriptomics")) skipWithoutTrxDeclReference()
  family <- .uxe_family(omic)
  wide <- !identical(omic, "proteomics")
  app <- .uxe_window(omic, paste0("ENTRIES-", .uxe_prefix[[omic]]))
  driver <- app$driver
  e2e_with_failure_artifacts(driver, paste0("entries-", omic), {
    family$analyse(app)
    .uxe_wait_for_file(file.path(app$source_dir, "filtered_session_latest.json"))
    Sys.sleep(8)
    e2e_wait_for_idle(driver, timeout = 600000L)
    other <- file.path(app$root, "elsewhere_session.msdia.tar")
    expect_true(file.copy(list.files(app$source_dir, "[.]msdia[.]tar$", full.names = TRUE)[[1L]], other))
    exported <- app$saved()
    reversed <- rev(family$pair)

    # The window's own latest export, nothing changed: the entries stay.
    typed <- app$type(reversed)
    said <- app$load()
    if (wide) expect_match(said, "This analysis is already open, so there is nothing to load.", fixed = TRUE)
    expect_false(grepl("Load it?", said, fixed = TRUE), info = said)
    expect_identical(app$listed(), typed)
    own <- list.files(app$source_dir, "session_data_latest[.]rds$", full.names = TRUE)
    if (omic %in% c("lipidomics", "metabolomics")) {
      copy <- file.path(app$root, "own.rds")
      expect_true(file.copy(own[[1L]], copy))
      said <- app$load(copy)
      expect_match(said, "This analysis is already open, so there is nothing to load.", fixed = TRUE)
      expect_identical(app$listed(), typed)
    }

    # Something saved since the export, and entries not saved: any load asks first, and Cancel changes nothing.
    app$save()
    expect_false(identical(app$saved(), exported))
    kept <- app$saved()
    typed <- app$type(family$pair)
    said <- if (wide) app$load() else app$load(other)
    # lipidomics, metabolomics and transcriptomics: the saved design's files would be moved, so the load's own question
    expect_match(said, if (wide) "Loading it moves those files" else "replaces the analysis that is open", fixed = TRUE)
    expect_match(said, "Entries on the Design page that are not saved will be lost.", fixed = TRUE)
    expect_false(grepl("differential results on this page", said, fixed = TRUE), info = said)
    app$cancel()
    expect_identical(app$listed(), typed)
    expect_identical(app$saved(), kept)

    # The same table again keeps the entries; a changed one starts the page again.
    family$import(app)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 600000L)
    expect_identical(app$listed(), typed)
    lines <- readLines(family$seed, warn = FALSE)
    changed <- file.path(tempfile("changed"), basename(family$seed))
    dir.create(dirname(changed))
    writeLines(lines[-length(lines)], changed)
    family$import(app, changed)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 600000L)
    expect_false(identical(app$listed(), typed))
    cat("\n---- ", omic, " after the changed table the page lists: ", app$listed(), "\n", sep = "")
  })
}

.uxe_wait_for_file <- function(path) {
  until <- Sys.time() + 300
  while (!file.exists(path)) {
    if (Sys.time() > until) stop("Timed out waiting for ", basename(path), call. = FALSE)
    Sys.sleep(2)
  }
}

# Press "Load it" on the question a session load asked.
.uxe_confirm <- function(app) {
  # One button or the other, by which question was asked.
  for (button in c("confirm_load_session", "confirm_replace_session")) app$press(app$input("da", button))
  Sys.sleep(8)
  e2e_wait_for_idle(app$driver, timeout = 600000L)
}

# The runs the Design page offers.
.uxe_runs <- function(app) {
  app$tab("design")
  e2e_set_input_and_idle(app$driver, app$builder("main_tabs"), "Assign Metadata", timeout = 180000L)
  e2e_selectize_option_values(app$driver, app$builder("selected_runs"), timeout = 180000L)
}

# The design the project folder holds: group by run.
.uxe_design_on_disk <- function(app) {
  design <- utils::read.delim(file.path(app$source_dir, "design_matrix.tab"), colClasses = "character")
  stats::setNames(design$group, design$Run)[order(design$Run)]
}

.uxe_copy <- function(app, pattern, name) {
  copy <- file.path(app$root, name)
  stopifnot(file.copy(list.files(app$source_dir, pattern, full.names = TRUE)[[1L]], copy, overwrite = TRUE))
  copy
}

# Item 1: the same file imported again with other sample columns. `by` is "tick" (KO_3 unticked) or "pattern" (a column
# pattern that leaves KO_3 out, on a custom format); `first` says which of the two imports comes first.
.uxe_columns_case <- function(omic, by, first) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[c(lipidomics = "lipid_canonical", metabolomics = "metab_gc")[[omic]]]]
  if (identical(omic, "lipidomics") && identical(by, "pattern")) lane$import_tool <- "custom"
  prefix <- .uxe_prefix[[omic]]
  app <- .uxe_window(omic, paste("COLS", prefix, by, first, sep = "-"))
  driver <- app$driver
  import <- function(samples) {
    app$tab("import")
    e2e_upload_lane_inputs(driver, lane)
    e2e_wait_for_idle(driver, timeout = 240000L)
    if (identical(by, "pattern")) {
      if (identical(omic, "lipidomics")) {
        e2e_wait_for_option(driver, app$input("import", "lipid_id_col_custom"), "LipidName")
        e2e_set_input_and_idle(driver, app$input("import", "lipid_id_col_custom"), "LipidName")
      }
      e2e_set_input_and_idle(driver, app$input("import", "sample_cols_pattern"),
        if (identical(samples, "all")) "^(WT|KO)_[123]$" else "^(WT_[123]|KO_[12])$")
    } else if (identical(samples, "fewer")) {
      driver$get_js(sprintf("document.querySelector('#' + %s + ' input[value=\"KO_3\"]').click(); true",
        jsonlite::toJSON(app$input("import", "sample_tick"), auto_unbox = TRUE)))
    }
    e2e_wait_for_idle(driver, timeout = 240000L)
    Sys.sleep(3)
    e2e_click_process_import(driver, omic)
    e2e_answer_start_again(driver)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  design <- if (identical(omic, "lipidomics")) e2e_complete_lipid_design_from_manifest else
    e2e_complete_metab_design_from_manifest
  read_design <- e2e_read_lane_design
  environment(design) <- list2env(list(e2e_read_lane_design = function(lane) {
    table <- read_design(lane)
    if (identical(first, "fewer")) table[table$sample != "KO_3", , drop = FALSE] else table
  }), parent = environment(design))
  e2e_with_failure_artifacts(driver, paste("columns", prefix, by, first, sep = "-"), {
    import(first)
    design(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
    expect_identical("KO_3" %in% .uxe_runs(app), identical(first, "all"))
    import(if (identical(first, "all")) "fewer" else "all")
    runs <- .uxe_runs(app)
    cat("\n----", omic, by, first, "first; after the second import the page offers:", runs, "\n")
    expect_identical("KO_3" %in% runs, identical(first, "fewer"))
    if (identical(first, "all")) {
      # The page started again with the chosen samples: the groups are entered and saved as on any new table.
      first <- "fewer"
      design(driver, lane, timeout = 180000L)
      e2e_wait_for_idle(driver, timeout = 600000L)
      Sys.sleep(5)
      cat("\n---- after assigning and saving:", app$said(), "\n")
      expect_identical(sort(names(.uxe_design_on_disk(app))), c("KO_1", "KO_2", "WT_1", "WT_2", "WT_3"))
    }
  })
}

# Item 2: after a session file, the page lists that session's comparisons and design, and Save writes them.
.uxe_after_load <- function(omic) {
  skip_if_no_e2e_browser()
  if (identical(omic, "transcriptomics")) skipWithoutTrxDeclReference()
  family <- .uxe_family(omic)
  app <- .uxe_window(omic, paste0("AFTER-", .uxe_prefix[[omic]]))
  driver <- app$driver
  e2e_with_failure_artifacts(driver, paste0("after-load-", omic), {
    family$analyse(app)
    .uxe_wait_for_file(file.path(app$source_dir, "filtered_session_latest.json"))
    Sys.sleep(8)
    e2e_wait_for_idle(driver, timeout = 600000L)
    session <- .uxe_copy(app, "[.]msdia[.]tar$", "session_a.msdia.tar")
    listed <- app$listed()
    exported <- app$saved()
    design <- .uxe_design_on_disk(app)
    load_session <- function() {
      said <- app$load(session)
      expect_match(said, "Load it?", fixed = TRUE)
      .uxe_confirm(app)
      expect_identical(app$listed(), listed)
      app$save()
      expect_identical(app$saved(), exported)
      expect_identical(.uxe_design_on_disk(app), design)
    }

    # Other comparisons, saved since the export.
    app$type(rev(family$pair))
    app$save()
    expect_false(identical(app$saved(), exported))
    load_session()

    # A sample moved to the other group, saved since the export.
    app$tab("design")
    e2e_set_input_and_idle(driver, app$builder("main_tabs"), "Assign Metadata", timeout = 180000L)
    moved <- names(design)[design == family$pair[[1L]]][[1L]]
    e2e_set_selectize_values(driver, app$builder("selected_runs"), moved, timeout = 180000L)
    e2e_wait_for_input_id(driver, app$builder("replicate_start"), timeout = 180000L)
    e2e_set_input_and_idle(driver, app$builder("replicate_start"), 9, timeout = 180000L)
    choices <- e2e_selectize_option_values(driver, app$builder("factor1_select"), timeout = 180000L)
    e2e_set_selectize_values(driver, app$builder("factor1_select"),
      e2e_match_available_values(family$pair[[2L]], choices), timeout = 180000L, multiple = FALSE)
    e2e_click_input_id(driver, app$builder("assign_metadata"), timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
    app$save()
    expect_identical(unname(.uxe_design_on_disk(app)[moved]), family$pair[[2L]])
    load_session()
  })
}

# Item 3: a renamed sample, an `.rds` load, then the same table imported again: the page and the table agree.
.uxe_rds_rename <- function(omic) {
  skip_if_no_e2e_browser()
  family <- .uxe_family(omic)
  lane <- read_e2e_manifest()[[c(lipidomics = "lipid_canonical", metabolomics = "metab_gc")[[omic]]]]
  app <- .uxe_window(omic, paste0("RENAME-", .uxe_prefix[[omic]]))
  driver <- app$driver
  e2e_with_failure_artifacts(driver, paste0("rds-rename-", omic), {
    family$import(app)
    lipid <- identical(omic, "lipidomics")
    (if (lipid) e2e_complete_lipid_design_from_manifest else e2e_complete_metab_design_from_manifest)(driver, lane,
      timeout = 180000L)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
    e2e_set_input_and_idle(driver, app$builder("main_tabs"), "Rename Samples", timeout = 180000L)
    e2e_set_selectize_values(driver, app$builder("sample_to_rename"), "WT_1", timeout = 180000L, multiple = FALSE)
    e2e_set_input_and_idle(driver, app$builder("new_sample_name"), "Renamed_One", timeout = 180000L)
    e2e_click_input_id(driver, app$builder("rename_sample"), timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
    app$save()
    expect_true("Renamed_One" %in% names(.uxe_design_on_disk(app)))
    (if (lipid) e2e_run_lipid_qc_finalize else e2e_run_metab_qc_finalize)(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
    (if (lipid) e2e_run_lipid_normalization_export else e2e_run_metab_normalization_export)(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 900000L)
    .uxe_wait_for_file(file.path(app$source_dir, "filtered_session_latest.json"))
    Sys.sleep(8)
    e2e_wait_for_idle(driver, timeout = 600000L)
    session <- .uxe_copy(app, "session_data_latest[.]rds$", "own.rds")
    app$type(rev(family$pair))
    app$save()
    said <- app$load(session)
    expect_match(said, "Load it?", fixed = TRUE)
    .uxe_confirm(app)
    family$import(app)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 600000L)
    said <- app$save()
    cat("\n----", omic, "Save after the .rds load and the same table says:", said, "\n")
    expect_false(grepl("absent from", said, fixed = TRUE), info = said)
  })
}

# Every message the page shows from now on, also one that closes by itself.
.uxe_watch <- function(app) app$driver$get_js(paste0("window.__seen=[]; if (!window.__watch) { ",
  "window.__watch=new MutationObserver(function(){document.querySelectorAll('.shiny-notification, .modal-body')",
  ".forEach(function(e){var t=e.textContent.trim(); if (t && window.__seen.indexOf(t)<0) window.__seen.push(t);});});",
  "window.__watch.observe(document.body,{childList:true,subtree:true,characterData:true}); } true"))

.uxe_save_seen <- function(app) {
  app$tab("design")
  app$clear()
  .uxe_watch(app)
  app$save()
  said <- as.character(app$driver$get_js("window.__seen.join(' | ')"))
  cat("\n---- Save said:", said, "\n")
  said
}

# Every entry again, from the imported sample list: groups added in the order given, then the comparison. Not saved.
.uxe_enter <- function(app, groups, pair) {
  driver <- app$driver
  app$tab("design")
  e2e_set_input_and_idle(driver, app$builder("main_tabs"), "Settings", timeout = 180000L)
  e2e_set_input_and_idle(driver, app$builder("reset_scope"), "all", timeout = 180000L)
  e2e_click_input_id(driver, app$builder("reset_changes"), timeout = 180000L)
  e2e_click_input_id(driver, app$builder("confirm_reset"), timeout = 180000L)
  e2e_wait_for_idle(driver, timeout = 180000L)
  Sys.sleep(3)
  e2e_set_input_and_idle(driver, app$builder("main_tabs"), "Factors", timeout = 180000L)
  for (group in names(groups)) {
    e2e_set_input_and_idle(driver, app$builder("new_factor"), group, timeout = 180000L)
    e2e_click_input_id(driver, app$builder("add_factor"), timeout = 180000L)
  }
  e2e_set_input_and_idle(driver, app$builder("main_tabs"), "Assign Metadata", timeout = 180000L)
  available <- e2e_selectize_option_values(driver, app$builder("selected_runs"), timeout = 180000L)
  for (group in names(groups)) {
    e2e_set_selectize_values(driver, app$builder("selected_runs"),
      e2e_match_available_values(groups[[group]], available), timeout = 180000L)
    e2e_wait_for_input_id(driver, app$builder("replicate_start"), timeout = 180000L)
    e2e_set_selectize_values(driver, app$builder("factor1_select"), group, timeout = 180000L, multiple = FALSE)
    e2e_click_input_id(driver, app$builder("assign_metadata"), timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
  }
  e2e_set_input_and_idle(driver, app$builder("main_tabs"), "Contrasts", timeout = 180000L)
  e2e_set_selectize_values(driver, app$builder("contrast_group1"), pair[[1L]], timeout = 180000L, multiple = FALSE)
  e2e_set_selectize_values(driver, app$builder("contrast_group2"), pair[[2L]], timeout = 180000L, multiple = FALSE)
  e2e_click_input_id(driver, app$builder("add_contrast"), timeout = 180000L)
  e2e_wait_for_idle(driver, timeout = 180000L)
}

# The sample types the saved design holds other than "sample", by run.
.uxe_types <- function(app) {
  design <- utils::read.delim(file.path(app$source_dir, "design_matrix.tab"), colClasses = "character")
  if (!"sample_role" %in% names(design)) return(character())
  typed <- !design$sample_role %in% c("sample", "", NA)
  stats::setNames(design$sample_role[typed], design$Run[typed])
}

.uxe_group_order <- function(app) {
  unlist(jsonlite::read_json(file.path(app$source_dir, "manifest.json"))$group_levels)
}

# A session over a page that differs from it only in a sample's type (`what` = "page_qc": the page has a QC sample and
# the session none; "session_qc": the reverse) or in the order of the groups ("order").
.uxe_only <- function(omic, what) {
  skip_if_no_e2e_browser()
  if (identical(omic, "transcriptomics")) skipWithoutTrxDeclReference()
  family <- .uxe_family(omic)
  app <- .uxe_window(omic, paste0("ONLY-", .uxe_prefix[[omic]], "-", what))
  driver <- app$driver
  e2e_with_failure_artifacts(driver, paste0("only-", omic, "-", what), {
    family$analyse(app)
    .uxe_wait_for_file(file.path(app$source_dir, "filtered_session_latest.json"))
    Sys.sleep(8)
    e2e_wait_for_idle(driver, timeout = 600000L)
    newest <- function(name) {
      files <- list.files(app$source_dir, "[.]msdia[.]tar$", full.names = TRUE)
      file <- files[order(file.mtime(files), decreasing = TRUE)][[1L]]
      copy <- file.path(app$root, name)
      stopifnot(file.copy(file, copy, overwrite = TRUE))
      copy
    }
    session <- newest("session_a.msdia.tar")
    design <- .uxe_design_on_disk(app)
    order <- .uxe_group_order(app)
    stopifnot(length(order) == 2L, setequal(order, unique(design)))
    groups <- split(names(design), design)[order]
    typed_run <- groups[[family$pair[[2L]]]][[1L]]
    qc <- function() {
      app$tab("design")
      e2e_set_selectize_values(driver, app$builder("sample_role_runs"), typed_run, timeout = 180000L)
      e2e_set_input_and_idle(driver, app$builder("sample_role_type"), "qc", timeout = 180000L)
      e2e_click_input_id(driver, app$builder("set_sample_role"), timeout = 180000L)
      e2e_wait_for_idle(driver, timeout = 180000L)
    }
    types <- character()
    if (identical(what, "page_qc")) {
      qc()
      .uxe_save_seen(app)
      expect_identical(.uxe_types(app), stats::setNames("qc", typed_run))
    } else if (identical(what, "session_qc")) {
      types <- stats::setNames("qc", typed_run)
      qc()
      .uxe_save_seen(app)
      expect_identical(.uxe_types(app), types)
      family$again(app)
      Sys.sleep(8)
      e2e_wait_for_idle(driver, timeout = 600000L)
      session <- newest("session_b.msdia.tar")
      .uxe_enter(app, groups, family$pair)
      .uxe_save_seen(app)
      expect_identical(.uxe_types(app), character())
    } else {
      .uxe_enter(app, rev(groups), family$pair)
      .uxe_save_seen(app)
      expect_identical(.uxe_group_order(app), rev(order))
      # A newer export of the window's own, so that the first one is not the open one.
      app$tab("norm")
      e2e_click_testid(driver, paste0(.uxe_prefix[[omic]], "-norm-export-session"), timeout = 300000L)
      Sys.sleep(8)
      e2e_wait_for_idle(driver, timeout = 600000L)
    }
    said <- app$load(session)
    expect_match(said, "Load it?", fixed = TRUE)
    .uxe_confirm(app)
    said <- .uxe_save_seen(app)
    expect_match(said, "nothing changed", fixed = TRUE)
    expect_identical(.uxe_types(app), types)
    expect_identical(.uxe_group_order(app), order)
    expect_identical(.uxe_design_on_disk(app), design)
  })
}
