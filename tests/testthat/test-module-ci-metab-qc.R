test_that("MCI-014.1 intensity filter matrix covers thresholds, zeros, missingness, and per-assay effects", {
  assay <- module_ci_metab_qc_assay(include_duplicates = FALSE, include_itsd = FALSE)

  strict <- metaboliteIntensityFilteringHelper(
    assay_table = assay,
    min_metabolite_intensity_threshold = 50,
    metabolites_proportion_of_samples_below_cutoff = 0.5,
    metabolite_id_column = "database_identifier"
  )
  expect_identical(module_ci_metab_qc_ids(strict), c("M_keep", "M_missing"))
  expect_false("M_boundary" %in% module_ci_metab_qc_ids(strict))
  expect_false("M_zero" %in% module_ci_metab_qc_ids(strict))

  relaxed <- metaboliteIntensityFilteringHelper(
    assay_table = assay,
    min_metabolite_intensity_threshold = 50,
    metabolites_proportion_of_samples_below_cutoff = 0.51,
    metabolite_id_column = "database_identifier"
  )
  expect_true("M_boundary" %in% module_ci_metab_qc_ids(relaxed))

  all_pass <- metaboliteIntensityFilteringHelper(
    assay_table = assay,
    min_metabolite_intensity_threshold = -1,
    metabolites_proportion_of_samples_below_cutoff = 1,
    metabolite_id_column = "database_identifier"
  )
  expect_equal(nrow(all_pass), nrow(assay))

  all_fail <- metaboliteIntensityFilteringHelper(
    assay_table = assay,
    min_metabolite_intensity_threshold = 10000,
    metabolites_proportion_of_samples_below_cutoff = 0.01,
    metabolite_id_column = "database_identifier"
  )
  expect_equal(nrow(all_fail), 0L)

  s4 <- module_ci_metab_qc_object(layout = "combined", include_duplicates = FALSE, include_itsd = FALSE)
  filtered <- metaboliteIntensityFiltering(
    theObject = s4,
    metabolites_intensity_cutoff_percentile = 20,
    metabolites_proportion_of_samples_below_cutoff = 0.5
  )
  expect_s4_class(filtered, "MetaboliteAssayData")
  expect_identical(names(filtered@metabolite_data), c("LCMS_Pos", "GCMS"))
  expect_true(all(module_ci_metab_qc_feature_counts(filtered) <= module_ci_metab_qc_feature_counts(s4)))
})

test_that("MCI-014.2 duplicate matrix covers IDs, annotations, ties, conflicts, and aggregation stats", {
  assay <- module_ci_metab_qc_assay(include_duplicates = TRUE, include_itsd = FALSE)

  detected <- findMetabDuplicateFeatureIDs(module_ci_metab_qc_object(layout = "gc", include_duplicates = TRUE, include_itsd = FALSE))
  expect_true("M_DUP" %in% detected$GCMS$database_identifier)
  expect_true("M_TIE" %in% detected$GCMS$database_identifier)

  resolved_ids <- resolveDuplicateFeaturesByIntensity(
    assay_tibble = assay,
    id_col = "database_identifier",
    sample_cols = module_ci_metab_qc_samples()
  )
  expect_false(anyDuplicated(resolved_ids$database_identifier) > 0L)
  expect_identical(
    resolved_ids$S1[resolved_ids$database_identifier == "M_DUP"],
    90
  )
  expect_identical(
    resolved_ids$S1[resolved_ids$database_identifier == "M_TIE"],
    50
  )

  resolved_annotations <- resolveDuplicateFeaturesByIntensity(
    assay_tibble = assay,
    id_col = "metabolite",
    sample_cols = module_ci_metab_qc_samples()
  )
  same_annotation <- resolved_annotations[resolved_annotations$metabolite == "SameAnnotation", , drop = FALSE]
  expect_equal(nrow(same_annotation), 1L)
  expect_identical(same_annotation$database_identifier, "M_ANN_B")

  dispatched <- resolveMetabDuplicateAssayData(
    assayList = list(LCMS_Pos = assay, GCMS = assay),
    metaboliteIdCol = "database_identifier",
    logWarnFn = function(...) invisible(NULL)
  )
  expect_identical(names(dispatched$resolvedAssayList), c("LCMS_Pos", "GCMS"))
  expect_true(all(vapply(dispatched$statsList, `[[`, numeric(1), "removed") >= 2))
})

test_that("MCI-014.3 ITSD matrix covers absent, valid, multi-assay, no-match, and malformed metadata", {
  # KIT-104 W6: the analysis is the core's (analyzeWorkflowOmicsItsd under metab's configuration), as the shared ITSD
  # sub-tab runs it on the state; it replaces analyzeMetabQcItsdData.
  analyze <- function(object, pattern) {
    analyzeWorkflowOmicsItsd(metabolomicsDeclarationBinding, module_ci_metab_qc_workflow(object)$state_manager, pattern,
      omicGuiConfig("metabolomics")$qc$itsd)
  }
  no_itsd <- module_ci_metab_qc_object(layout = "gc", include_itsd = FALSE)
  expect_error(
    analyze(no_itsd, "^IS_"),
    "No internal standards found",
    fixed = TRUE
  )

  valid <- analyze(module_ci_metab_qc_object(layout = "combined", include_itsd = TRUE), "^IS_")
  expect_identical(valid$pattern, "^IS_")
  expect_identical(names(valid$metrics_by_assay), c("LCMS_Pos", "GCMS"))
  expect_true(valid$total >= 4L)
  expect_true(all(valid$metrics$cv < 5))
  expect_true(all(c("LCMS_Pos", "GCMS") %in% unique(valid$long_data$assay)))

  no_match <- module_ci_metab_qc_object(layout = "gc", include_itsd = TRUE)
  # S-5: the pattern only, as the run; no other patterns are tried.
  expect_error(analyze(no_match, "^NO_MATCH$"), class = "omics_itsd_none_found")

  testthat::skip(paste("quarantined: Q-76 (KIT-104 W6) the malformed object (an id column the assay lacks) cannot be",
    "committed to the owner the core analysis reads (the class's validity refuses it), so this case only ran on",
    "analyzeMetabQcItsdData's in-memory object, which W6 deleted; the core's 'Columns searched:' refusal is held by the",
    "no-ITSD case above; passed at 827f2328"))
  malformed <- module_ci_metab_qc_object(layout = "gc", include_itsd = TRUE)
  malformed@metabolite_data$GCMS <- malformed@metabolite_data$GCMS[
    ,
    c("database_identifier", module_ci_metab_qc_samples()),
    drop = FALSE
  ]
  malformed@metabolite_id_column <- "missing_id"
  malformed@annotation_id_column <- "missing_annotation"
  expect_error(
    analyze(malformed, "^IS_"),
    "Columns searched:",
    fixed = TRUE
  )
})

test_that("MCI-014.4 S4 plotting matrix covers PCA, Pearson, RLE, density, small-n, constants, and missing groups", {
  s4 <- module_ci_metab_qc_object(layout = "gc", include_duplicates = FALSE, include_itsd = FALSE)

  pca <- suppressMessages(plotPca(s4, grouping_variable = "group", title = "Module CI PCA"))
  expect_true(is.list(pca))
  expect_named(pca, "GCMS")

  rle <- suppressMessages(plotRle(s4, grouping_variable = "group"))
  expect_true(is.list(rle))
  expect_named(rle, "GCMS")

  density <- suppressWarnings(suppressMessages(plotDensity(s4, grouping_variable = "group", title = "Module CI Density")))
  expect_true(is.list(density))

  pearson <- suppressWarnings(suppressMessages(plotPearson(s4, tech_rep_remove_regex = "", correlation_group = "tech_rep_group")))
  expect_true(is.list(pearson))

  small_n <- calculateMetaboliteCVs(
    assay_data = module_ci_metab_qc_assay(include_duplicates = FALSE, include_itsd = FALSE),
    design_matrix = module_ci_metab_qc_design(small_n = TRUE),
    group_id_col = "group",
    replicate_id_col = "tech_rep_group",
    sample_id_col = "Run",
    metabolite_id_col = "database_identifier",
    sample_columns = module_ci_metab_qc_samples()
  )
  expect_true(all(is.na(small_n$cv)))

  constant <- module_ci_metab_qc_object(layout = "gc", include_duplicates = FALSE, include_itsd = FALSE, constant = TRUE)
  constant_pearson <- suppressWarnings(plotPearson(constant, tech_rep_remove_regex = "", correlation_group = "tech_rep_group"))
  expect_true(is.list(constant_pearson))

  expect_error(
    plotPca(s4, grouping_variable = "missing_group"),
    "not found in design_matrix",
    fixed = TRUE
  )
})

test_that("MCI-014.5 finalization validates current S4 state and unlocks normalization handoff", {
  current <- module_ci_metab_qc_object(layout = "combined")
  workflow <- module_ci_metab_qc_workflow(current)
  output <- new.env(parent = emptyenv())
  captured <- new.env(parent = emptyenv())

  # KIT-104 W6: the shared finalise (runOmicQcFinalize) under metab's configuration; its figure and its report are
  # captured as the injected collaborators were.
  config <- omicGuiConfig("metabolomics")
  config$qc$filtering_figure <- function(theObject, step_name, omics_type, ...) {
    captured$tracking <- list(currentS4 = theObject, omicType = omics_type)
    "qc-progress-plot"
  }
  testthat::with_mocked_bindings(
    runOmicQcFinalize(workflow, "metabolomics", function(value = NULL) {
      if (!missing(value)) captured$filter_plot <- value
      captured$filter_plot
    }, output, config),
    reportOmicQcFinalizeSuccess = function(text, output, config) {
      captured$success <- list(text = text, history = workflow$state_manager$getHistory())
      output$finalize_results <- "finalized"
      invisible("finalized")
    },
    reportOmicQcFinalizeError = function(error) {
      captured$error <- conditionMessage(error)
      invisible(captured$error)
    },
    .package = "MultiScholaR"
  )

  expect_identical(workflow$tab_status$quality_control, "complete")
  expect_identical(captured$filter_plot, "qc-progress-plot")
  expect_identical(captured$tracking$omicType, "metabolomics")
  expect_true("metab_qc_complete" %in% workflow$state_manager$getHistory())
  expect_identical(output$finalize_results, "finalized")
  expect_true(any(captured$success$history == "metab_qc_complete"))

  invalid_workflow <- module_ci_metab_qc_workflow(current)
  # KIT-072: the owner's current state holds a value that is not the omic's S4.
  invalid_workflow$state_manager$saveState("metab_not_s4", list(not = "s4"), invalid_workflow$config_list, "not an S4")
  testthat::with_mocked_bindings(
    runOmicQcFinalize(invalid_workflow, "metabolomics", function(...) NULL, new.env(parent = emptyenv()), config),
    reportOmicQcFinalizeSuccess = function(...) stop("should not finalize"),
    reportOmicQcFinalizeError = function(error) {
      captured$invalid_error <- conditionMessage(error)
      invisible(NULL)
    },
    .package = "MultiScholaR"
  )
  expect_match(captured$invalid_error, "Current state is not a MetaboliteAssayData object|requires explicit legacy conversion") # KIT-075: refused either way
  expect_identical(invalid_workflow$tab_status$quality_control, "pending")

  empty_design <- current
  empty_design@design_matrix <- empty_design@design_matrix[0, , drop = FALSE]
  expect_error(
    validateWorkflowOmicsQcFinalize(empty_design, config$qc, metabolomicsDeclarationBinding),
    "no design matrix rows",
    fixed = TRUE
  )
})

test_that("MCI-014.6 browser smoke exposes every metabolomics QC tab control", {
  ui_fragments <- list(
    orchestrator = htmltools::renderTags(mod_metab_qc_ui("metab-qc"))$html,
    intensity = htmltools::renderTags(mod_metab_qc_intensity_ui("metab-qc-intensity"))$html,
    duplicates = htmltools::renderTags(mod_metab_qc_duplicates_ui("metab-qc-duplicates"))$html,
    itsd = htmltools::renderTags(mod_metab_qc_itsd_ui("metab-qc-itsd"))$html,
    finalize = htmltools::renderTags(mod_metab_qc_s4_ui("metab-qc-s4"))$html
  )

  expect_match(ui_fragments$orchestrator, "dynamic_qc_tabs", fixed = TRUE)
  expect_match(ui_fragments$intensity, "apply_filter", fixed = TRUE)
  expect_match(ui_fragments$intensity, "revert_filter", fixed = TRUE)
  expect_match(ui_fragments$duplicates, "detect_duplicates", fixed = TRUE)
  expect_match(ui_fragments$duplicates, "resolve_duplicates", fixed = TRUE)
  expect_match(ui_fragments$itsd, "analyze_is", fixed = TRUE)
  expect_match(ui_fragments$itsd, "is_pattern", fixed = TRUE)
  expect_match(ui_fragments$finalize, "finalize_qc", fixed = TRUE)
  expect_match(ui_fragments$finalize, "assay_stats_table", fixed = TRUE)
})

#' KIT-101 F-24: the QC tab as the design leaves it (initial, metab_raw_data_s4). `button` is clicked (1) before the
#' design's trigger starts the sub-modules (before the design the tab has no state: the state manager is unset), then
#' clicked again (2) after the start. Returns the owner's history and the QC status at the start and after the click.
metabQcClickBeforeStart <- function(button) {
  workflow <- module_ci_metab_qc_workflow()
  owner <- workflow$state_manager
  selectWorkflowStateReference(owner, "metab_raw_data_s4")
  workflow$state_manager <- NULL
  out <- new.env(parent = emptyenv())
  suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(function(input, output, session) {
    session$userData$trigger <- shiny::reactiveVal(NULL)
    mod_metab_qc_server("qc", workflow, list(), "metabolomics", "kit101", session$userData$trigger)
  }, {
    click <- function(value) do.call(session$setInputs, stats::setNames(list(value), paste0("qc-", button)))
    session$setInputs(`qc-intensity-intensity_cutoff_percentile` = 10L, `qc-intensity-proportion_below_cutoff` = 0.5)
    click(1L)
    workflow$state_manager <- owner
    session$userData$trigger(TRUE)
    session$flushReact()
    out$at_start <- list(history = owner$getHistory(), qc = workflow$tab_status$quality_control)
    # G1-34: Undo stops at the design's table and asks first, so a step is applied for a revert to take back.
    revert <- grepl("revert", button)
    if (revert) {
      session$setInputs(`qc-intensity-apply_filter` = 1L)
      out$applied <- owner$getHistory()
    }
    click(2L)
    if (startsWith(button, "s4_finalize") && omicQcNoFilterApplied(owner, "metabolomics")) {
      session$setInputs(`qc-s4_finalize-finalize_without_filter` = 1L) # G1-32: the question is answered
    }
    if (revert) do.call(session$setInputs, stats::setNames(list(1L), paste0("qc-", button, "_confirm")))
    out$after_click <- list(history = owner$getHistory(), qc = workflow$tab_status$quality_control)
  }))))
  as.list(out)
}

test_that("KIT-101 F-24: a metab QC apply or revert click made before the QC sub-modules start is not run when they start", {
  design <- c("initial", "metab_raw_data_s4")
  after_click <- list(
    `intensity-apply_filter` = list(history = c(design, "metab_intensity_filtered"), qc = "pending"),
    `intensity-revert_filter` = list(history = design, qc = "pending"),
    `duplicates-resolve_duplicates` = list(history = c(design, "metab_duplicates_resolved"), qc = "pending"),
    `duplicates-revert_duplicates` = list(history = design, qc = "pending"),
    `s4_finalize-finalize_qc` = list(history = c(design, "metab_qc_complete"), qc = "complete")
  )
  for (button in names(after_click)) {
    out <- metabQcClickBeforeStart(button)
    expect_identical(out$at_start, list(history = design, qc = "pending"), info = button)
    if (grepl("revert", button)) expect_identical(out$applied, c(design, "metab_intensity_filtered"), info = button)
    # A click after the start runs as before.
    expect_identical(out$after_click, after_click[[button]], info = button)
  }
})
