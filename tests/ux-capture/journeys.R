# The routes of the UX capture (test tooling only). Each route is an ordered list of stages that drive the app with the
# browser lanes' own helpers (helper-e2e-*.R, sourced into `h` by run-route.R). A stage takes the route's context `x`.

uxTimeout <- 240000L

# ---- shared stages ---------------------------------------------------------------------------------------------------

uxStageSetup <- function(tile_omics, ready_testid = NULL) {
  function(x) {
    d <- x$driver
    h$e2e_wait_for_selector(d, paste0("tile-", tile_omics[[1L]]), timeout = 60000L)
    uxShot(d, "home", "the app as first loaded", "landing", force = TRUE)
    h$e2e_select_omics(d, tile_omics, timeout = 60000L)
    h$e2e_complete_project_setup(d, x$label, x$project_root, timeout = 60000L)
    if (!is.null(ready_testid)) h$e2e_wait_for_selector(d, ready_testid, timeout = 120000L)
    uxShot(d, "after_setup", "the omic's page after project setup", force = TRUE)
  }
}

# ---- proteomics ------------------------------------------------------------------------------------------------------

uxProtStages <- function(lane, enrich = character(), shipped_ruv = FALSE) {
  list(
    setup = function(x) {
      uxStageSetup("proteomics", "prot-tab-setup")(x)
      x$paths <- h$e2e_proteomics_project_paths(x$project_root, x$label)
      h$guiEntryInstallUniprotCache(x$paths)
    },
    import = function(x) {
      h$e2e_upload_lane_inputs(x$driver, lane)
      if (isTRUE(lane$use_limpa)) {
        h$e2e_set_input_and_idle(x$driver, h$e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
      }
      h$e2e_click_process_import(x$driver, "proteomics")
      h$e2e_wait_for_step_status(x$driver, "proteomics", "setup_import", "complete", timeout = uxTimeout)
    },
    design = function(x) {
      h$e2e_complete_prot_design_from_manifest(x$driver, lane, timeout = uxTimeout)
      h$e2e_wait_for_step_status(x$driver, "proteomics", "design_matrix", "complete", timeout = uxTimeout)
    },
    qc = function(x) {
      if (isTRUE(lane$use_limpa)) {
        h$e2e_run_prot_dia_limpa_qc(x$driver, timeout = uxTimeout)
        h$e2e_wait_for_r6_state(x$driver, "proteomics", "peptide_count_filtered", timeout = uxTimeout)
      } else if (identical(lane$workflow_type, "DIA")) {
        if (nzchar(Sys.getenv("UX_QVALUE_LATE"))) {
          # Round two: go on without the Q-value filter, apply it afterwards, undo, then the usual path.
          qc <- function(input) h$e2e_input_id("proteomics", "qc", input)
          tab <- function(name) h$e2e_set_input_and_idle(x$driver, qc("peptide_qc-peptide_filter_tabs"), name, timeout = uxTimeout)
          press <- function(id) h$e2e_click_input_id(x$driver, qc(id), timeout = uxTimeout)
          h$e2e_switch_workflow_tab(x$driver, "proteomics", "quality_control")
          h$e2e_wait_for_selector(x$driver, "prot-tab-qc", timeout = uxTimeout)
          h$e2e_set_input_and_idle(x$driver, qc("qc_tabs_lfq"), "Peptide QC", timeout = uxTimeout)
          tab("Precursor Rollup")
          press("peptide_qc-rollup-apply_rollup")
          uxShot(x$driver, "late_qvalue_1_question", "pressed Apply rollup with no Q-value filter", force = TRUE)
          press("peptide_qc-rollup-rollup_without_qvalue")
          h$e2e_wait_for_r6_state(x$driver, "proteomics", "precursor_rollup", timeout = uxTimeout)
          uxShot(x$driver, "late_qvalue_2_rollup", "went on without it", force = TRUE)
          tab("Q-Value Filter")
          press("peptide_qc-qvalue_filter-apply_qvalue_filter")
          h$e2e_wait_for_r6_state(x$driver, "proteomics", "qvalue_filtered", timeout = uxTimeout)
          Sys.sleep(8)
          uxShot(x$driver, "late_qvalue_3_applied", "applied the Q-value filter after the rollup", force = TRUE)
          press("peptide_qc-qvalue_filter-revert_qvalue")
          press("peptide_qc-qvalue_filter-revert_qvalue_confirm")
          h$e2e_wait_for_r6_state(x$driver, "proteomics", "raw_data_s4", timeout = uxTimeout)
        }
        h$e2e_run_prot_dia_qc(x$driver, timeout = uxTimeout)
        h$e2e_wait_for_step_status(x$driver, "proteomics", "quality_control", "complete", timeout = uxTimeout)
      } else {
        h$e2e_run_prot_protein_qc(x$driver, timeout = uxTimeout)
        h$e2e_wait_for_step_status(x$driver, "proteomics", "quality_control", "complete", timeout = uxTimeout)
      }
    },
    norm = function(x) {
      if (shipped_ruv) {
        uxStageShippedRuv("proteomics", "normalization", "prot-norm-run")(x)
      } else if (isTRUE(lane$use_limpa)) {
        h$e2e_run_prot_dia_limpa_normalization_export(x$driver, timeout = 600000L)
      } else {
        h$e2e_run_prot_normalization_export(x$driver, timeout = 600000L)
      }
      h$e2e_wait_for_step_status(x$driver, "proteomics", "normalization", "complete", timeout = 600000L)
    },
    da = function(x) {
      h$e2e_run_prot_da(x$driver, timeout = uxTimeout)
      h$e2e_wait_for_step_status(x$driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    },
    enrich = function(x) {
      for (backend in enrich) {
        h$e2e_run_prot_enrichment_backend(x$driver, backend = backend,
          expected_contrast = lane$expected_contrasts[[1L]], timeout = 600000L)
        uxShot(x$driver, paste0("enrichment_results_", backend), paste("ran enrichment with", backend), force = TRUE)
      }
    },
    summary = function(x) {
      h$e2e_run_prot_summary_report(x$driver, lane = lane, project_base_dir = h$e2e_project_base_dir(x$project_root, x$label),
        experiment_label = x$label, case_id = x$label, description = "UX capture", timeout = 600000L)
    }
  )[if (length(enrich)) c("setup", "import", "design", "qc", "norm", "da", "enrich", "summary")
    else c("setup", "import", "design", "qc", "norm", "da", "summary")]
}

# ---- metabolomics and lipidomics -------------------------------------------------------------------------------------

uxFeatureStages <- function(lane, shipped_ruv = FALSE) {
  omic <- lane$omic_type
  prefix <- if (identical(omic, "metabolomics")) "metab" else "lipid"
  run <- function(name) h[[sprintf("e2e_run_%s_%s", prefix, name)]]
  list(
    setup = function(x) {
      uxStageSetup(omic, paste0(prefix, "-tab-import"))(x)
      x$paths <- h[[sprintf("e2e_%s_project_paths", omic)]](x$project_root, x$label)
    },
    import = function(x) {
      h$e2e_upload_lane_inputs(x$driver, lane)
      h$e2e_click_process_import(x$driver, omic)
      h$e2e_wait_for_step_status(x$driver, omic, "setup_import", "complete", timeout = uxTimeout)
    },
    design = function(x) {
      h[[sprintf("e2e_complete_%s_design_from_manifest", prefix)]](x$driver, lane, timeout = uxTimeout)
      h$e2e_wait_for_step_status(x$driver, omic, "design_matrix", "complete", timeout = uxTimeout)
    },
    qc = function(x) {
      run("qc_finalize")(x$driver, timeout = uxTimeout)
      h$e2e_wait_for_step_status(x$driver, omic, "quality_control", "complete", timeout = uxTimeout)
    },
    norm = function(x) {
      if (shipped_ruv) {
        uxStageShippedRuv(omic, "norm", paste0(prefix, "-norm-run"))(x)
      } else {
        run("normalization_export")(x$driver, timeout = 600000L)
      }
      h$e2e_wait_for_step_status(x$driver, omic, "normalization", "complete", timeout = 600000L)
    },
    da = function(x) {
      run("da")(x$driver, timeout = uxTimeout)
      h$e2e_wait_for_step_status(x$driver, omic, "differential_analysis", "complete", timeout = 600000L)
    },
    summary = function(x) {
      run("summary_report")(x$driver, lane = lane, project_base_dir = h$e2e_project_base_dir(x$project_root, x$label),
        experiment_label = x$label, case_id = x$label, description = "UX capture", timeout = 600000L)
    }
  )
}

# The RUV section as shipped: captured before and after Run Normalization with the panel's own defaults. The design
# panel's controls are swept by the controls mode, which stops before this stage's run button.
uxStageShippedRuv <- function(omic, tab, run_testid) {
  function(x) {
    h$e2e_switch_workflow_tab(x$driver, omic, tab, timeout = uxTimeout)
    uxShot(x$driver, "ruv_as_shipped", "the Normalization tab with the shipped RUV section, nothing changed", "before", force = TRUE)
    h$e2e_click_testid(x$driver, run_testid, timeout = 600000L)
    uxIdle(x$driver, duration = 3000, timeout = 600000L)
    uxShot(x$driver, "ruv_as_shipped_run", "pressed Run Normalization with the shipped defaults", force = TRUE)
    # outside transcriptomics the step is complete only once the normalised data are exported (as the lanes' helpers do)
    if (!identical(omic, "transcriptomics")) {
      module <- if (identical(omic, "proteomics")) "norm" else tab
      h$e2e_set_input_and_idle(x$driver, h$e2e_input_id(omic, module, "norm_qc_tabs"), "Correlation Filtering", timeout = uxTimeout)
      # A threshold that would remove every sample: the refusal is read on the page before the filter is skipped.
      try(h$e2e_set_input_and_idle(x$driver, h$e2e_input_id(omic, module, "min_pearson_correlation_threshold"), 1, timeout = uxTimeout))
      try(h$e2e_click_input_id(x$driver, h$e2e_input_id(omic, module, "apply_correlation_filter"), timeout = uxTimeout))
      h$e2e_click_input_id(x$driver, h$e2e_input_id(omic, module, "skip_correlation_filter"), timeout = uxTimeout)
      h$e2e_click_norm_export(x$driver, omic)
    }
  }
}

# ---- transcriptomics (the trx_screen lane's steps) -------------------------------------------------------------------

uxTrxStages <- function(lane, shipped_ruv = FALSE) {
  trx <- function(step, input) h$e2e_input_id("transcriptomics", step, input)
  builder <- function(input) trx("design", paste0("builder-", input))
  step <- function(x, name) h$e2e_wait_for_step_status(x$driver, "transcriptomics", name, "complete", timeout = 600000L)
  go <- function(x, tab) h$e2e_switch_workflow_tab(x$driver, "transcriptomics", tab, timeout = uxTimeout)
  list(
    setup = uxStageSetup("transcriptomics", "trx-tab-import"),
    import = function(x) {
      h$e2e_upload_file(x$driver, trx("import", "assay1_file_std"), h$e2e_lane_seed_path(lane))
      h$e2e_click_testid(x$driver, "trx-import-process", timeout = uxTimeout)
      step(x, "setup_import")
    },
    design = function(x) {
      d <- x$driver
      design <- h$e2e_read_lane_design(lane)
      groups <- unlist(lane$groups)
      contrast <- strsplit(lane$expected_contrasts[[1L]], "_vs_", fixed = TRUE)[[1L]]
      go(x, "design")
      h$e2e_set_input_and_idle(d, builder("main_tabs"), "Factors", timeout = uxTimeout)
      for (group in groups) {
        h$e2e_set_input_and_idle(d, builder("new_factor"), group, timeout = uxTimeout)
        h$e2e_click_input_id(d, builder("add_factor"), timeout = uxTimeout)
      }
      h$e2e_set_input_and_idle(d, builder("main_tabs"), "Assign Metadata", timeout = uxTimeout)
      available <- h$e2e_selectize_option_values(d, builder("selected_runs"), timeout = uxTimeout)
      for (group in groups) {
        h$e2e_set_selectize_values(d, builder("selected_runs"),
          h$e2e_match_available_values(design$sample[design$group == group], available), timeout = uxTimeout)
        h$e2e_set_selectize_values(d, builder("factor1_select"), group, timeout = uxTimeout, multiple = FALSE)
        h$e2e_click_input_id(d, builder("assign_metadata"), timeout = uxTimeout)
      }
      h$e2e_set_input_and_idle(d, builder("main_tabs"), "Contrasts", timeout = uxTimeout)
      h$e2e_set_selectize_values(d, builder("contrast_group1"), contrast[[1L]], timeout = uxTimeout, multiple = FALSE)
      h$e2e_set_selectize_values(d, builder("contrast_group2"), contrast[[2L]], timeout = uxTimeout, multiple = FALSE)
      h$e2e_click_input_id(d, builder("add_contrast"), timeout = uxTimeout)
      h$e2e_click_input_id(d, builder("save_results"), timeout = uxTimeout)
      step(x, "design_matrix")
    },
    qc = function(x) {
      go(x, "qc")
      h$e2e_click_testid(x$driver, "trx-qc-apply-filter", timeout = uxTimeout)
      h$e2e_wait_for_r6_state(x$driver, "transcriptomics", "trx_expression_filtered", timeout = uxTimeout)
      h$e2e_set_input_and_idle(x$driver, trx("qc", "trx_qc_tabs"), "Finalize QC", timeout = uxTimeout)
      h$e2e_click_input_id(x$driver, trx("qc", "s4_finalize-finalize_qc"), timeout = uxTimeout)
      step(x, "quality_control")
    },
    norm = function(x) {
      if (shipped_ruv) {
        uxStageShippedRuv("transcriptomics", "norm", "trx-norm-run")(x)
      } else {
        go(x, "norm")
        h$e2e_click_testid(x$driver, "trx-norm-run", timeout = uxTimeout)
      }
      step(x, "normalization")
    },
    da = function(x) {
      go(x, "de")
      h$e2e_click_testid(x$driver, "trx-da-run", timeout = uxTimeout)
      step(x, "differential_analysis")
    },
    summary = function(x) {
      d <- x$driver
      go(x, "summary")
      h$e2e_click_testid(d, "trx-summary-ruviii-export", timeout = uxTimeout)
      h$e2e_set_input_and_idle(d, trx("summary", "experiment_label"), x$label, timeout = uxTimeout)
      h$e2e_set_input_and_idle(d, trx("summary", "description"), "UX capture", timeout = uxTimeout)
      h$e2e_seed_report_template(lane, h$e2e_project_base_dir(x$project_root, x$label))
      for (button in c("save-args", "copy-publication", "generate-report")) {
        h$e2e_click_testid(d, paste0("trx-summary-", button), timeout = 600000L)
      }
      h$e2e_wait_for_selector(d, "trx-summary-download-report", timeout = 600000L)
      h$e2e_click_testid(d, "trx-summary-export-state", timeout = uxTimeout)
    }
  )
}

# ---- integration -----------------------------------------------------------------------------------------------------

# A project whose integration folder already holds the tier-1 corpus (four omics), so setting it up again is the app's
# "open an existing project" path.
uxSeedIntegrationProject <- function(x) {
  corpus <- normalizePath(file.path("tests", "testdata", "integration", "corpus"))
  base <- h$e2e_project_base_dir(x$project_root, x$label)
  for (omic in c("lipidomics", "metabolomics", "proteomics", "transcriptomics")) {
    target <- file.path(base, "integration", omic)
    dir.create(target, recursive = TRUE, showWarnings = FALSE)
    file.copy(list.files(file.path(corpus, omic), full.names = TRUE), target)
  }
}

uxPrimary <- function(x, tab, testid, long = 600000L) {
  h$e2e_wait_for_js(x$driver, sprintf(
    "(function(){var t=document.getElementById('integration_workflow-integration_tabs');var a=t&&t.querySelector('a[data-value=\"%s\"]');if(!a){return false;}a.click();return true;})()", tab),
    timeout = 60000L)
  uxIdle(x$driver, duration = 2000, timeout = 120000L)
  uxShot(x$driver, paste0("integration_", tab), paste("opened the", tab, "tab"), "before", force = TRUE)
  if (is.null(testid)) return(invisible())
  h$e2e_wait_for_js(x$driver, sprintf(
    "(function(){var el=document.querySelector('[data-testid=\"%s\"]');if(!el){return false;}var b=el.matches('button,a')?el:el.querySelector('button,a');return !!b&&!b.disabled&&!b.classList.contains('disabled');})()", testid),
    timeout = long)
  h$e2e_call_driver_method(x$driver, "click", selector = sprintf("[data-testid=\"%s\"]", testid))
  Sys.sleep(2)
  uxIdle(x$driver, duration = 5000, timeout = long)
  uxShot(x$driver, paste0("integration_", tab, "_done"), paste("pressed", testid), force = TRUE)
}

uxIntegrationStages <- function() {
  list(
    setup = function(x) {
      uxSeedIntegrationProject(x)
      d <- x$driver
      h$e2e_wait_for_selector(d, "tile-integration", timeout = 60000L)
      uxShot(d, "home", "the app as first loaded", "landing", force = TRUE)
      h$e2e_click_testid(d, "tile-integration", timeout = 60000L)
      h$e2e_complete_project_setup(d, x$label, x$project_root, timeout = 60000L)
      uxShot(d, "open_existing_dialog", "Continue on a folder that already holds a project", force = TRUE)
      h$e2e_click_testid(d, "btn-reuse-project", timeout = 60000L)
      uxIdle(d, duration = 3000, timeout = 180000L)
      uxShot(d, "after_reuse", "Use Existing Project", force = TRUE)
    },
    import = function(x) uxPrimary(x, "import", "integration-import-commit"),
    alignment = function(x) uxPrimary(x, "alignment", "integration-alignment-confirm"),
    model = function(x) uxPrimary(x, "model", "integration-model-run", long = 1500000L),
    results = function(x) uxPrimary(x, "results", "integration-results-save"),
    enrichment = function(x) uxPrimary(x, "enrichment", "integration-enrichment-run", long = 900000L),
    record = function(x) uxPrimary(x, "record", "integration-record-save"),
    coregulation = function(x) uxPrimary(x, "coregulation", NULL)
  )
}

# ---- Home, project setup, opening an existing project, adding an omic ------------------------------------------------

uxShellStages <- function() {
  click <- function(x, testid, did) {
    h$e2e_click_testid(x$driver, testid, timeout = 60000L)
    uxShot(x$driver, testid, did, force = TRUE)
  }
  home <- function(x) {
    uxClickTab(x$driver, "sidebar", "home")
    uxShot(x$driver, "home_again", "opened Home from the sidebar", force = TRUE)
  }
  set <- function(x, id, value) h$e2e_set_input(x$driver, id, value, timeout = 30000L)
  dismiss <- function(x) { uxDismiss(x$driver); uxIdle(x$driver) }
  list(
    setup = function(x) {
      h$e2e_wait_for_selector(x$driver, "tile-proteomics", timeout = 60000L)
      uxShot(x$driver, "home", "the app as first loaded", "landing", force = TRUE)
      click(x, "btn-start-analysis", "Start Analysis with no omic selected")
      dismiss(x)
      click(x, "tile-proteomics", "selected Proteomics")
      click(x, "btn-start-analysis", "Start Analysis: the setup dialog")
      click(x, "btn-browse-dir", "pressed Browse (test mode: the fallback button)")
      set(x, "experiment_label", "")
      click(x, "btn-confirm-setup", "Continue with an empty label")
      set(x, "experiment_label", "bad / label <x>")
      set(x, "project_dir", "/does/not/exist")
      click(x, "btn-confirm-setup", "Continue with a folder that does not exist")
      set(x, "experiment_label", x$label)
      set(x, "project_dir", normalizePath(x$project_root))
      click(x, "btn-confirm-setup", "Continue with a valid label and folder")
      uxIdle(x$driver, duration = 3000, timeout = 180000L)
      uxShot(x$driver, "project_started", "the project after setup", force = TRUE)
    },
    add_omic = function(x) {
      home(x)
      click(x, "tile-metabolomics", "added Metabolomics")
      click(x, "btn-start-analysis", "Start Analysis again")
      set(x, "experiment_label", x$label)
      set(x, "project_dir", normalizePath(x$project_root))
      click(x, "btn-confirm-setup", "Continue on the same folder")
      uxShot(x$driver, "existing_project_dialog", "the existing-project dialog", force = TRUE)
      click(x, "btn-reuse-project", "Use Existing Project")
      uxIdle(x$driver, duration = 3000, timeout = 180000L)
      uxShot(x$driver, "omic_added", "after adding an omic", force = TRUE)
    },
    other_folder = function(x) {
      home(x)
      click(x, "btn-start-analysis", "Start Analysis again")
      set(x, "experiment_label", paste0(x$label, "_other"))
      set(x, "project_dir", normalizePath(x$project_root))
      click(x, "btn-confirm-setup", "Continue with a different folder after workflows started")
      dismiss(x)
    },
    overwrite = function(x) {
      home(x)
      click(x, "btn-start-analysis", "Start Analysis again")
      set(x, "experiment_label", x$label)
      set(x, "project_dir", normalizePath(x$project_root))
      click(x, "btn-confirm-setup", "Continue on the same folder")
      click(x, "btn-overwrite-project", "Overwrite Project while workflows are running")
      dismiss(x)
    },
    open_existing = function(x) {
      uxRestart(x)
      h$e2e_wait_for_selector(x$driver, "tile-proteomics", timeout = 60000L)
      click(x, "tile-proteomics", "new session: selected Proteomics")
      click(x, "btn-start-analysis", "Start Analysis")
      set(x, "experiment_label", x$label)
      set(x, "project_dir", normalizePath(x$project_root))
      click(x, "btn-confirm-setup", "Continue on the existing project's folder")
      click(x, "btn-reuse-project", "Use Existing Project in a new session")
      uxIdle(x$driver, duration = 3000, timeout = 180000L)
      uxShot(x$driver, "reopened", "the reopened project", force = TRUE)
    }
  )
}

# ---- shell: several omics added, the left menu, and reopening a finished analysis --------------------------------------
uxShellExtraStages <- function(lane) {
  click <- function(x, testid, did) {
    h$e2e_click_testid(x$driver, testid, timeout = 60000L)
    uxShot(x$driver, testid, did, force = TRUE)
  }
  tabs <- function(x, did) {
    uxWalk(x$driver, function(driver, state) uxShot(driver, paste0(did, "_", substr(gsub("[^A-Za-z0-9]+", "-", uxPageTitle(state)), 1L, 60L)),
      did, force = TRUE))
  }
  setup <- function(x, did) {
    h$e2e_set_input(x$driver, "experiment_label", x$label, timeout = 30000L)
    h$e2e_set_input(x$driver, "project_dir", normalizePath(x$project_root), timeout = 30000L)
    click(x, "btn-confirm-setup", did)
    uxIdle(x$driver, duration = 2000, timeout = 60000L)
  }
  c(uxProtStages(lane), list(
    add_omics = function(x) {
      uxClickTab(x$driver, "sidebar", "home")
      click(x, "tile-metabolomics", "added Metabolomics after a finished proteomics analysis")
      click(x, "tile-transcriptomics", "added Transcriptomics")
      click(x, "btn-start-analysis", "Start Analysis again")
      setup(x, "Continue on the same folder")
      click(x, "btn-reuse-project", "Use Existing Project")
      uxIdle(x$driver, duration = 3000, timeout = 180000L)
      for (value in c("home", "metabolomics_tab", "transcriptomics_tab", "proteomics_tab", "metabolomics_tab")) {
        uxClickTab(x$driver, "sidebar", value)
        uxIdle(x$driver, duration = 2000, timeout = 60000L)
        uxShot(x$driver, paste0("menu_", value), paste("pressed", value, "in the left menu with several omics added"), force = TRUE)
      }
    },
    reopen = function(x) {
      uxRestart(x)
      h$e2e_wait_for_selector(x$driver, "tile-proteomics", timeout = 60000L)
      click(x, "tile-proteomics", "new session: selected Proteomics")
      click(x, "btn-start-analysis", "Start Analysis")
      setup(x, "Continue on the folder that holds a finished analysis")
      click(x, "btn-reuse-project", "Use Existing Project in a new session")
      uxIdle(x$driver, duration = 5000, timeout = 180000L)
      uxShot(x$driver, "reopened_finished", "the reopened finished project", force = TRUE)
      tabs(x, "reopened")
    }
  ))
}

# ---- the chooser driven with real input events (Chrome DevTools), as a user's mouse would ------------------------------
# Presses the element the JavaScript expression returns, `clicks` times in quick succession. FALSE when there is none.
uxRealClick <- function(driver, element, clicks = 1L) {
  at <- driver$get_js(sprintf(paste0("(function(){var el=%s;if(!el){return null;}el.scrollIntoView({block:'center'});",
    "var r=el.getBoundingClientRect();return [r.left+r.width/2, r.top+r.height/2];})()"), element))
  if (is.null(at)) return(FALSE)
  input <- driver$get_chromote_session()$Input
  x <- as.numeric(at[[1L]]); y <- as.numeric(at[[2L]])
  input$dispatchMouseEvent(type = "mouseMoved", x = x, y = y)
  for (count in seq_len(clicks)) {
    input$dispatchMouseEvent(type = "mousePressed", x = x, y = y, button = "left", buttons = 1L, clickCount = count)
    input$dispatchMouseEvent(type = "mouseReleased", x = x, y = y, button = "left", buttons = 0L, clickCount = count)
  }
  uxIdle(driver, duration = 1500, timeout = 30000L)
  TRUE
}

uxChooserRealStages <- function(lane) {
  fixtures <- file.path(Sys.getenv("HOME"), "ux-fixtures")
  # the named row of the open chooser window: the file list, or the folder tree
  entry <- function(name) sprintf(paste0("(function(n){return Array.from(document.querySelectorAll('.sF-modalContainer .sF-fileList > div, ",
    ".sF-modalContainer .sF-file-name, .sF-modalContainer .sF-dirList .sF-file-name, .sF-modalContainer .sF-directory')).filter(function(e){",
    "return e.offsetParent!==null && (e.innerText||'').trim().split('\\n')[0].trim()===n;})[0]||null;})(%s)"), jsonlite::toJSON(name, auto_unbox = TRUE))
  byId <- function(id) sprintf("document.getElementById(%s)", jsonlite::toJSON(id, auto_unbox = TRUE))
  list(
    setup = function(x) {
      d <- x$driver
      dir.create(fixtures, showWarnings = FALSE)
      file.copy(c(h$e2e_lane_seed_path(lane), file.path("tests", "testdata", "e2e", lane$fixture_dir, lane$fasta_file)), fixtures)
      h$e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L)
      h$e2e_click_testid(d, "tile-proteomics")
      h$e2e_click_testid(d, "btn-start-analysis")
      h$e2e_set_input(d, "experiment_label", x$label)
      h$e2e_set_input(d, "project_dir", normalizePath(x$project_root))
      h$e2e_click_testid(d, "btn-confirm-setup")
      uxIdle(d, duration = 3000, timeout = 180000L)
      x$paths <- h$e2e_proteomics_project_paths(x$project_root, x$label)
      h$guiEntryInstallUniprotCache(x$paths)
      uxShot(d, "import_as_shipped", "the Setup and Import tab, test mode off", force = TRUE)
    },
    import = function(x) {
      d <- x$driver
      pick <- function(id, wanted) {
        note <- list(opened = uxRealClick(d, byId(id)))
        uxShot(d, paste0("real_window_", id), "opened the file chooser with a real mouse press", force = TRUE)
        note$folder <- uxRealClick(d, entry("ux-fixtures"), clicks = 2L)
        uxShot(d, paste0("real_folder_", id), "double-clicked the folder", force = TRUE)
        note$file <- uxRealClick(d, entry(wanted))
        uxShot(d, paste0("real_selected_", id), paste("clicked", wanted), force = TRUE)
        note$select <- uxRealClick(d, "document.getElementById('sF-selectButton')")
        note$window_closed <- !isTRUE(d$get_js("(function(){var m=document.querySelector('.sF-modalContainer');return !!m && m.offsetParent!==null;})()"))
        uxShot(d, paste0("real_chosen_", id), "pressed Select", force = TRUE)
        if (!note$window_closed) uxDismiss(d)
        x$notes[[id]] <- note
      }
      pick("proteomics_workflow-setup_import-search_results", lane$seed_file)
      pick("proteomics_workflow-setup_import-fasta_file", lane$fasta_file)
      h$e2e_click_testid(d, "prot-import-process")
      uxIdle(d, duration = 5000, timeout = 300000L)
      uxShot(d, "real_processed", "pressed Process Imported Data", force = TRUE)
      h$e2e_wait_for_step_status(d, "proteomics", "setup_import", "complete", timeout = 180000L)
      uxShot(d, "real_import_complete", "the import completed through the real file chooser", force = TRUE)
    }
  )
}

# ---- the surface as shipped: test mode off, so the real file and folder choosers are on the page ---------------------

# Clicks the entry of an open shinyFiles window whose name is `name` (a folder is opened by double click).
uxChooserPick <- function(driver, name, open = FALSE) {
  found <- isTRUE(driver$get_js(sprintf(paste0("(function(n){var m=document.querySelector('.sF-modalContainer, .modal.in, .modal.show');",
    "if(!m){return false;}var el=Array.from(m.querySelectorAll('.sF-fileList > div, .sF-dirList li, .sF-file, .sF-directory')).filter(function(e){",
    "return (e.innerText||'').trim().split('\\n')[0].trim()===n;})[0];if(!el){return false;}var t=el.querySelector('.sF-file-name')||el;",
    "$(t).trigger('mousedown').trigger('mouseup').trigger('click');%sreturn true;})(%s)"),
    if (open) "$(t).trigger('dblclick');" else "", jsonlite::toJSON(name, auto_unbox = TRUE))))
  uxIdle(driver, duration = 1000, timeout = 30000L)
  found
}

uxChooserStages <- function(lane) {
  fixtures <- file.path(Sys.getenv("HOME"), "ux-fixtures")
  press <- function(x, id, did) {
    ok <- isTRUE(x$driver$get_js(sprintf("(function(){var el=document.getElementById(%s);if(!el){return false;}el.click();return true;})()",
      jsonlite::toJSON(id, auto_unbox = TRUE))))
    uxIdle(x$driver, duration = 2000, timeout = 60000L)
    uxShot(x$driver, paste0("chooser_", id), paste(did, if (!ok) "(control not found)"), force = TRUE)
    ok
  }
  confirm <- function(x) {
    x$driver$get_js("(function(){var b=document.querySelector('#sF-selectButton, .sF-modalContainer button.btn-primary, .modal.in button.btn-primary');if(b){b.click();return true;}return false;})()")
    uxIdle(x$driver, duration = 2000, timeout = 60000L)
  }
  list(
    setup = function(x) {
      d <- x$driver
      dir.create(fixtures, showWarnings = FALSE)
      file.copy(c(h$e2e_lane_seed_path(lane), file.path("tests", "testdata", "e2e", lane$fixture_dir, lane$fasta_file)), fixtures)
      h$e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L)
      uxShot(d, "home", "the app as first loaded, test mode off", "landing", force = TRUE)
      h$e2e_click_testid(d, "tile-proteomics")
      h$e2e_click_testid(d, "btn-start-analysis")
      press(x, "browse_dir", "pressed Browse for the project folder")
      x$notes$chooser_dir_entries <- d$get_js("Array.from(document.querySelectorAll('.sF-modalContainer, .modal.in')).map(function(m){return m.innerText;}).join(' | ')")
      # close the chooser window only: the setup dialog under it stays open for the two inputs below
      d$get_js("(function(){var b=document.querySelector('.sF-modalContainer #sF-cancelButton');if(b){b.click();return true;}return false;})()")
      uxIdle(d, duration = 1000, timeout = 30000L)
      h$e2e_set_input(d, "experiment_label", x$label)
      h$e2e_set_input(d, "project_dir", normalizePath(x$project_root))
      h$e2e_click_testid(d, "btn-confirm-setup")
      uxIdle(d, duration = 3000, timeout = 180000L)
      uxShot(d, "import_as_shipped", "the Setup and Import tab, test mode off", force = TRUE)
    },
    import = function(x) {
      d <- x$driver
      ids <- unlist(d$get_js("Array.from(document.querySelectorAll('.shinyFiles, .shinySave, .shinyDirectories')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.id;})"))
      x$notes$chooser_buttons <- ids
      for (id in ids) {
        press(x, id, paste("opened the file chooser of", id))
        wanted <- if (grepl("fasta", id, ignore.case = TRUE)) lane$fasta_file else lane$seed_file
        if (grepl("search_results|fasta", id, ignore.case = TRUE)) {
          opened <- uxChooserPick(d, "ux-fixtures", open = TRUE)
          picked <- uxChooserPick(d, wanted)
          uxShot(d, paste0("chooser_picked_", id), paste("chose", wanted, "in the chooser:", opened, picked), force = TRUE)
          confirm(x)
          x$notes[[paste0("chooser_", id)]] <- list(folder_opened = opened, file_clicked = picked)
        }
        uxDismiss(d)
      }
      uxShot(d, "files_chosen", "after choosing files in the real chooser", force = TRUE)
      h$e2e_click_testid(d, "prot-import-process")
      uxIdle(d, duration = 5000, timeout = 300000L)
      uxShot(d, "processed", "pressed Process", force = TRUE)
    }
  )
}

# ---- the standalone design applet ------------------------------------------------------------------------------------

uxAppletStages <- function() {
  list(
    open = function(x) {
      uxShot(x$driver, "applet_open", "the design applet as first opened", "landing", force = TRUE)
      for (tab in c("Factors", "Assign Metadata", "Contrasts")) {
        x$driver$get_js(sprintf("(function(){var a=Array.from(document.querySelectorAll('a[data-toggle=\"tab\"],a[data-bs-toggle=\"tab\"]')).filter(function(e){return (e.getAttribute('data-value')||e.innerText.trim())===%s;})[0];if(a){a.click();}return !!a;})()",
          jsonlite::toJSON(tab, auto_unbox = TRUE)))
        uxIdle(x$driver)
        uxShot(x$driver, paste0("applet_", tab), paste("opened", tab), force = TRUE)
      }
    }
  )
}

# ---- the table of routes ---------------------------------------------------------------------------------------------

uxRoute <- function(route) {
  manifest <- h$read_e2e_manifest()
  if (route %in% names(manifest)) {
    lane <- manifest[[route]]
    stages <- switch(lane$omic_type, proteomics = uxProtStages(lane), transcriptomics = uxTrxStages(lane), uxFeatureStages(lane))
    return(list(stages = stages))
  }
  ruv <- function(id) {
    lane <- manifest[[id]]
    stages <- switch(lane$omic_type, proteomics = uxProtStages(lane, shipped_ruv = TRUE),
      transcriptomics = uxTrxStages(lane, shipped_ruv = TRUE), uxFeatureStages(lane, shipped_ruv = TRUE))
    list(stages = stages, env = list(UX_SHIPPED_RUV = "1"), sweep_after = "qc", sweep_only = "Normali|Norm")
  }
  switch(route,
    ruv_prot = ruv("prot_tmt"),
    ruv_lipid = ruv("lipid_canonical"),
    ruv_metab = ruv("metab_lc"),
    ruv_trx = ruv("trx_screen"),
    enrichment = list(stages = uxProtStages(manifest[["prot_dia"]], enrich = c("gprofiler2", "clusterprofiler"))),
    enrichment_doubles = list(stages = uxProtStages(manifest[["prot_dia"]], enrich = "gprofiler2"),
      env = list(UX_GOST_DOUBLE = "1")),
    integration = list(stages = uxIntegrationStages(), env = list(UX_COREGULATION = "1")),
    shell = list(stages = uxShellStages(), extra = uxShellExtraStages(manifest[["prot_lfq"]])),
    chooser = list(stages = uxChooserStages(manifest[["prot_dia"]]), real = uxChooserRealStages(manifest[["prot_dia"]]), env = list(UX_TEST_MODE_OFF = "1", UX_SHIPPED_RUV = "1")),
    applet = list(stages = uxAppletStages(), applet = TRUE),
    stop("unknown route: ", route)
  )
}
