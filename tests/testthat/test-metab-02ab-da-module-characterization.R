# fidelity-coverage-compare: shared
library(testthat)
library(shiny)
library(htmltools)

source("helpers-scoped-mocked-bindings.R")

register_binding_teardown(
  asNamespace("shiny"),
  c(
    "updateSelectInput",
    "updateTextAreaInput",
    "showNotification",
    "removeNotification"
  ),
  .local_envir = environment()
)
register_binding_teardown(
  asNamespace("MultiScholaR"),
  c(
    "runMetabReferenceDaAnalysis",
    "generateMetabDAVolcanoPlotGlimma",
    "generateMetabDAHeatmap",
    "outputMetabDaResultsAllContrasts",
    "save_heatmap_products",
    "generateMetabDAVolcanoStatic"
  ),
  .local_envir = environment()
)

if (!methods::isClass("MetaboliteAssayData")) {
  methods::setClass(
    "MetaboliteAssayData",
    slots = c(
      metabolite_data = "list",
      design_matrix = "data.frame",
      sample_id = "character",
      group_id = "character",
      metabolite_id_column = "character",
      annotation_id_column = "character",
      args = "list"
    ),
    prototype = list(
      metabolite_data = list(),
      design_matrix = data.frame(),
      sample_id = "Run",
      group_id = "group",
      metabolite_id_column = "metabolite_id",
      annotation_id_column = "annotation_id",
      args = list()
    )
  )
}

makeMetabDaCurrentS4 <- function(label = "metab_da_fixture") {
  methods::new(
    "MetaboliteAssayData",
    metabolite_data = list(
      LCMS_Pos = data.frame(
        metabolite_id = c(paste0(label, "_m1"), paste0(label, "_m2")),
        annotation_id = c("a1", "a2"),
        S1 = c(10, 20),
        S2 = c(30, 40),
        stringsAsFactors = FALSE
      )
    ),
    design_matrix = data.frame(
      Run = c("S1", "S2"),
      group = c("A", "B"),
      batch = c("B1", "B2"),
      replicates = c("R1", "R2"),
      stringsAsFactors = FALSE
    ),
    sample_id = "Run",
    group_id = "group",
    metabolite_id_column = "metabolite_id",
    annotation_id_column = "annotation_id",
    args = list(
      label = label,
      daAnalysisParameters = list(formula_string = "~ 0 + group")
    )
  )
}

makeMetabDaResults <- function() {
  data.frame(
    metabolite_id = c("M1", "M2", "M3"),
    metabolite_name = c("Met One", "Met Two", "Met Three"),
    comparison = c("groupB-groupA", "groupB-groupA", "groupB-groupA"),
    friendly_name = c("B vs A", "B vs A", "B vs A"),
    assay = c("LCMS_Pos", "LCMS_Pos", "LCMS_Neg"),
    logFC = c(1.2, -1.1, 0.5),
    raw_pvalue = c(0.001, 0.004, 0.02),
    fdr_qvalue = c(0.01, 0.02, 0.03),
    significant = c("Up", "Down", "Up"),
    stringsAsFactors = FALSE
  )
}

makeMetabDaSessionData <- function(current_s4 = makeMetabDaCurrentS4()) {
  list(
    current_s4_object = current_s4,
    omic_type = "metabolomics", # KIT-072: the owner adopts a session of its own omic only (KIT-071)
    r6_current_state_name = "filtered_ready",
    contrasts_tbl = data.frame(
      friendly_names = "B vs A",
      contrasts = "groupB-groupA",
      stringsAsFactors = FALSE
    ),
    assay_names = names(current_s4@metabolite_data)
  )
}

metabDaInternal <- function(name) {
  get(name, envir = asNamespace("MultiScholaR"), inherits = FALSE)
}

metabDaHasDownloadHelpers <- function() {
  all(vapply(
    c("buildMetabDaResultsDownloadHandler", "writeMetabDaResultsDownloadCsv"),
    exists,
    logical(1),
    envir = asNamespace("MultiScholaR"),
    inherits = FALSE
  ))
}

metabDaHasAnalysisInputResolver <- function() {
  exists(
    "resolveMetabDaAnalysisInputs",
    envir = asNamespace("MultiScholaR"),
    inherits = FALSE
  )
}

makeMetabDaHarness <- function(session_file_mode = c("valid", "corrupt", "missing"), env = parent.frame()) {
  session_file_mode <- match.arg(session_file_mode)

  capture <- new.env(parent = emptyenv())
  capture$notifications <- list()
  capture$removed_notifications <- character()
  capture$update_select_calls <- list()
  capture$update_textarea_calls <- list()
  capture$saved_states <- list()
  capture$analysis_calls <- list()
  capture$glimma_calls <- list()
  capture$heatmap_calls <- list()
  capture$heatmap_saves <- list()
  capture$output_results_calls <- list()

  root_dir <- tempfile("metab-da-characterization-")
  dir.create(root_dir, recursive = TRUE)
  da_output_dir <- file.path(root_dir, "da_output")
  publication_graphs_dir <- file.path(root_dir, "publication_graphs")
  dir.create(da_output_dir, recursive = TRUE)
  dir.create(publication_graphs_dir, recursive = TRUE)

  session_file <- file.path(root_dir, "metab_filtered_session_data_latest.rds")
  if (identical(session_file_mode, "valid")) {
    saveRDS(makeMetabDaSessionData(), session_file)
  } else if (identical(session_file_mode, "corrupt")) {
    writeLines("not an rds payload", session_file)
  }

  # KIT-072: the bus holds a real metabolomics owner (the modules' only state manager); the DA tab's Open adopts
  # the session file into it and the tab reads the object back by state name.
  workflow_data <- new.env(parent = emptyenv())
  omicsTestOwner(workflow = workflow_data, omic_type = "metabolomics", env = env)
  workflow_data$contrasts_tbl <- NULL
  workflow_data$tab_status <- list(differential_analysis = "pending", other = "keep")

  list(
    capture = capture,
    workflow_data = workflow_data,
    experiment_paths = list(
      source_dir = root_dir,
      export_dir = root_dir,
      da_output_dir = da_output_dir,
      publication_graphs_dir = publication_graphs_dir
    ),
    session = shiny::MockShinySession$new()
  )
}

launchMetabDaModule <- function(harness) {
  shiny::withReactiveDomain(harness$session, {
    mod_metab_da_server(
      id = "da",
      workflow_data = harness$workflow_data,
      experiment_paths = harness$experiment_paths,
      omic_type = "metabolomics",
      experiment_label = "Metabolomics"
    )
  })

  harness$session$getReturned()
}

setMetabDaInputs <- function(session, ...) {
  values <- list(...)
  names(values) <- paste0("da-", names(values))
  do.call(session$setInputs, values)
  shiny:::flushReact()
}

renderMetabDaOutput <- function(session, output_id) {
  htmltools::renderTags(session$getOutput(paste0("da-", output_id)))$html
}

installMetabDaModuleMocks <- function(
  harness,
  run_analysis_fn = function(...) {
    harness$capture$analysis_calls[[length(harness$capture$analysis_calls) + 1L]] <<- list(...)
    list(
      da_metabolites_long = makeMetabDaResults(),
      significant_counts = list(LCMS_Pos = list(up = 1L, down = 1L, ns = 0L))
    )
  },
  glimma_fn = function(...) {
    harness$capture$glimma_calls[[length(harness$capture$glimma_calls) + 1L]] <<- list(...)
    htmltools::div("glimma widget")
  },
  heatmap_fn = function(...) {
    harness$capture$heatmap_calls[[length(harness$capture$heatmap_calls) + 1L]] <<- list(...)
    list(
      plot = ggplot2::ggplot(),
      row_clusters = c(M1 = 1, M2 = 2),
      col_clusters = NULL
    )
  },
  output_results_fn = function(...) {
    harness$capture$output_results_calls[[length(harness$capture$output_results_calls) + 1L]] <<- list(...)
    TRUE
  },
  save_heatmap_fn = function(...) {
    harness$capture$heatmap_saves[[length(harness$capture$heatmap_saves) + 1L]] <<- list(...)
    invisible(NULL)
  },
  .local_envir = parent.frame()
) {
  scoped_mocked_bindings(
    updateSelectInput = function(session, inputId, choices = NULL, selected = NULL) {
      harness$capture$update_select_calls[[length(harness$capture$update_select_calls) + 1L]] <<- list(
        session = session,
        inputId = inputId,
        choices = choices,
        selected = selected
      )
      invisible(NULL)
    },
    updateTextAreaInput = function(session, inputId, value = NULL, label = NULL, placeholder = NULL) {
      harness$capture$update_textarea_calls[[length(harness$capture$update_textarea_calls) + 1L]] <<- list(
        session = session,
        inputId = inputId,
        value = value,
        label = label,
        placeholder = placeholder
      )
      invisible(NULL)
    },
    showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL, type = "default", session = getDefaultReactiveDomain()) {
      harness$capture$notifications[[length(harness$capture$notifications) + 1L]] <<- list(
        ui = ui,
        id = id,
        type = type,
        duration = duration
      )
      invisible(if (is.null(id)) paste0("notification-", length(harness$capture$notifications)) else id)
    },
    removeNotification = function(id, session = getDefaultReactiveDomain()) {
      harness$capture$removed_notifications <<- c(harness$capture$removed_notifications, id)
      invisible(NULL)
    },
    .env = asNamespace("shiny"),
    .local_envir = .local_envir
  )

  scoped_mocked_bindings(
    # KIT-076: the tab reaches the DA through the wrapper; the settings are what it hands over.
    runMetabReferenceDaAnalysis = function(manager, source, settings, contrasts) {
      list(results = run_analysis_fn(contrasts_tbl = contrasts, formula_string = settings$formula_string,
        da_q_val_thresh = settings$da_q_val_thresh, treat_lfc_cutoff = settings$treat_lfc_cutoff))
    },
    generateMetabDAVolcanoPlotGlimma = glimma_fn,
    generateMetabDAHeatmap = heatmap_fn,
    outputMetabDaResultsAllContrasts = output_results_fn,
    save_heatmap_products = save_heatmap_fn,
    generateMetabDAVolcanoStatic = function(...) ggplot2::ggplot(),
    .env = asNamespace("MultiScholaR"),
    .local_envir = .local_envir
  )
}

test_that("mod_metab_da_server preserves load-session public success behavior", {
  harness <- makeMetabDaHarness(session_file_mode = "valid")
  installMetabDaModuleMocks(harness)

  launchMetabDaModule(harness)
  setMetabDaInputs(harness$session, load_filtered_session = 1)

  expect_identical(harness$workflow_data$contrasts_tbl$friendly_names, "B vs A")
  # KIT-071/072: the session file adopts into the owner under its state name.
  expect_identical(harness$workflow_data$state_manager$current_state, "filtered_ready")
  expect_s4_class(harness$workflow_data$state_manager$getState("filtered_ready"), "MetaboliteAssayData")
})

test_that("mod_metab_da_server preserves load-session public error behavior", {
  harness <- makeMetabDaHarness(session_file_mode = "corrupt")
  installMetabDaModuleMocks(harness)

  launchMetabDaModule(harness)
  setMetabDaInputs(harness$session, load_filtered_session = 1)

  expect_false("filtered_ready" %in% harness$workflow_data$state_manager$getHistory())
  expect_length(harness$capture$update_select_calls, 0)
  expect_identical(harness$workflow_data$contrasts_tbl, NULL)
})

test_that("mod_metab_da_server preserves run-analysis public success behavior", {
  testthat::skip("quarantined: Q-145 (KIT-106 W4) it counts calls to a mocked `outputMetabDaResultsAllContrasts` from the in-process run on a mocked `runMetabReferenceDaAnalysis` that accepts no DA manifest; the tab's in-process export is now the binding's `metab_da_publication` run through `runWorkflowOmicsPublicationInProcess` on the head's accepted manifest (D4, mod_omic_da.R), covered by test-omic-da-module.R (b) metab_main's run step and test-omics-da-core.R")
  harness <- makeMetabDaHarness(session_file_mode = "valid")
  installMetabDaModuleMocks(harness)

  launchMetabDaModule(harness)
  setMetabDaInputs(harness$session, load_filtered_session = 1)
  setMetabDaInputs(
    harness$session,
    formula_string = "~ 0 + group",
    da_q_val_thresh = 0.01,
    treat_lfc_cutoff = 1.5,
    run_da_analysis = 1
  )

  expect_identical(harness$workflow_data$tab_status$differential_analysis, "complete")
  expect_identical(harness$capture$analysis_calls[[1]]$formula_string, "~ 0 + group")
  expect_identical(harness$capture$analysis_calls[[1]]$da_q_val_thresh, 0.01)
  expect_identical(harness$capture$analysis_calls[[1]]$treat_lfc_cutoff, 1.5)
  expect_length(harness$capture$output_results_calls, 1)
})

test_that("mod_metab_da_server preserves run-analysis public error behavior", {
  harness <- makeMetabDaHarness(session_file_mode = "valid")
  installMetabDaModuleMocks(
    harness,
    run_analysis_fn = function(...) {
      harness$capture$analysis_calls[[length(harness$capture$analysis_calls) + 1L]] <<- list(...)
      stop("model matrix singular")
    }
  )

  launchMetabDaModule(harness)
  setMetabDaInputs(harness$session, load_filtered_session = 1)
  setMetabDaInputs(
    harness$session,
    formula_string = "~ 0 + group",
    da_q_val_thresh = 0.05,
    treat_lfc_cutoff = 0,
    run_da_analysis = 1
  )

  expect_identical(harness$workflow_data$tab_status$differential_analysis, "pending")
  expect_length(harness$capture$output_results_calls, 0)
  expect_length(harness$capture$analysis_calls, 1)
})

test_that("mod_metab_da_server preserves Glimma error and heatmap-save public behavior", {
  testthat::skip("quarantined: Q-146 (KIT-106 W4) it reads `volcano_glimma` without ticking the interactive volcano and expects a mocked `generateMetabDAVolcanoPlotGlimma` to raise on the tab's results; the volcano is off by default and, ticked, is the binding's `metab_volcano_page` built from the head's manifest (D3, mod_omic_da.R); covered by test-omic-da-module.R's W4 D3 blocks and (b) metab_main (heatmap, cluster summary, Save Heatmap's params and prefix, the table)")
  harness <- makeMetabDaHarness(session_file_mode = "valid")
  installMetabDaModuleMocks(
    harness,
    glimma_fn = function(...) {
      harness$capture$glimma_calls[[length(harness$capture$glimma_calls) + 1L]] <<- list(...)
      stop("plot backend failed")
    }
  )

  launchMetabDaModule(harness)
  setMetabDaInputs(harness$session, load_filtered_session = 1)
  setMetabDaInputs(
    harness$session,
    formula_string = "~ 0 + group",
    da_q_val_thresh = 0.05,
    treat_lfc_cutoff = 0,
    run_da_analysis = 1
  )

  setMetabDaInputs(
    harness$session,
    volcano_contrast = "B vs A",
    volcano_assay = "LCMS_Pos"
  )
  glimma_html <- renderMetabDaOutput(harness$session, "volcano_glimma")
  expect_match(glimma_html, "Error generating plot: plot backend failed", fixed = TRUE)

  setMetabDaInputs(
    harness$session,
    heatmap_contrast = "B vs A",
    heatmap_assay = "LCMS_Pos",
    heatmap_top_n = 25,
    heatmap_cluster_method = "average",
    heatmap_distance_method = "manhattan",
    heatmap_clustering = "column",
    heatmap_scaling = "row",
    heatmap_color_scheme = "Viridis",
    heatmap_tree_cut_method = "dynamic",
    heatmap_n_clusters = 4,
    heatmap_cut_height = 0.8,
    heatmap_min_cluster_size = 3
  )
  expect_no_error(harness$session$getOutput("da-heatmap_plot"))

  setMetabDaInputs(harness$session, save_heatmap = 1)

  expect_length(harness$capture$glimma_calls, 1)
  expect_length(harness$capture$heatmap_calls, 1)
  expect_length(harness$capture$heatmap_saves, 1)
  expect_s3_class(harness$capture$heatmap_saves[[1]]$heatmap_obj, "ggplot")
  expect_identical(harness$capture$heatmap_saves[[1]]$file_prefix, "metab_B_vs_A")
  expect_identical(harness$capture$heatmap_saves[[1]]$params_list$top_n, 25)
  expect_identical(harness$capture$heatmap_saves[[1]]$params_list$cluster_cols, TRUE)
  expect_identical(harness$capture$heatmap_saves[[1]]$params_list$cluster_rows, FALSE)
})

test_that("metabolomics differential abundance analysis input resolver preserves state and guard behavior", {
  testthat::skip("quarantined: Q-147 (KIT-106 W4) it calls `resolveMetabDaAnalysisInputs` (mod_metab_da_observer_helpers.R, deleted by W4); the run's refusals and preflight are the shared frame's `runOmicDaAnalysis` and `omicDaPreflight` under metab's configuration (`preflight_first`, the preflight adapter in utils_omic_gui_config.R), covered by test-omic-da-module.R (b) metab_refusals, metab_no_contrasts and metab_invalid_preflight, (c) the refusal order, its W4 F106-05 block and MCI-016.2")
  skip_if_not(
    metabDaHasAnalysisInputResolver(),
    "Extracted metabolomics differential abundance analysis input resolver is target-only."
  )

  resolve_inputs <- metabDaInternal("resolveMetabDaAnalysisInputs")
  current_s4 <- makeMetabDaCurrentS4()
  workflow_data <- new.env(parent = emptyenv())
  workflow_data$contrasts_tbl <- data.frame(
    friendly_names = "B vs A",
    contrasts = "groupB-groupA",
    stringsAsFactors = FALSE
  )

  direct <- resolve_inputs(
    currentS4Object = current_s4,
    workflowData = workflow_data
  )
  expect_true(direct$ok)
  expect_identical(direct$currentS4, current_s4)
  expect_identical(direct$contrastsTbl, workflow_data$contrasts_tbl)
  expect_null(direct$errorMessage)

  fallback <- resolve_inputs(
    currentS4Object = NULL,
    workflowData = workflow_data,
    getState = function() current_s4
  )
  expect_true(fallback$ok)
  expect_identical(fallback$currentS4, current_s4)

  missing_data <- resolve_inputs(
    currentS4Object = NULL,
    workflowData = workflow_data,
    getState = function() NULL
  )
  expect_false(missing_data$ok)
  expect_null(missing_data$contrastsTbl)
  expect_match(missing_data$errorMessage, "No metabolomics data loaded", fixed = TRUE)

  invalid_data <- resolve_inputs(
    currentS4Object = list(not = "an assay"),
    workflowData = workflow_data
  )
  expect_false(invalid_data$ok)
  expect_identical(invalid_data$currentS4, list(not = "an assay"))

  workflow_data$contrasts_tbl <- workflow_data$contrasts_tbl[0, ]
  missing_contrasts <- resolve_inputs(
    currentS4Object = current_s4,
    workflowData = workflow_data
  )
  expect_false(missing_contrasts$ok)
  expect_identical(nrow(missing_contrasts$contrastsTbl), 0L)
  expect_match(missing_contrasts$errorMessage, "No contrasts defined", fixed = TRUE)

  workflow_data$contrasts_tbl <- NULL
  null_contrasts <- resolve_inputs(
    currentS4Object = current_s4,
    workflowData = workflow_data
  )
  expect_false(null_contrasts$ok)
  expect_null(null_contrasts$contrastsTbl)
})

test_that("metabolomics DA download helpers write full result CSV payloads", {
  testthat::skip("quarantined: Q-148 (KIT-106 W4) it calls `buildMetabDaResultsDownloadHandler` (mod_metab_da_observer_helpers.R, deleted by W4); the download is the panel library's `omicDaDownloadHandler` under metab's `download` (stem `metabolomics_da_results_`), covered by test-omic-da-module.R (b) metab_main's download step, test-omic-gui-config.R's download values and test-workflow-omics-application-reads.R's managed download")
  skip_if_not(
    metabDaHasDownloadHelpers(),
    "Extracted metabolomics DA download helpers are target-only."
  )

  da_data <- new.env(parent = emptyenv())
  da_data$da_results_list <- list(da_metabolites_long = makeMetabDaResults())

  build_handler <- metabDaInternal("buildMetabDaResultsDownloadHandler")
  handler <- build_handler(
    daData = da_data,
    downloadHandler = function(filename, content) {
      list(filename = filename, content = content)
    }
  )

  expect_match(
    handler$filename(),
    "^metabolomics_da_results_[0-9]{4}-[0-9]{2}-[0-9]{2}[.]csv$"
  )

  output_file <- tempfile(fileext = ".csv")
  handler$content(output_file)

  written <- utils::read.csv(output_file, stringsAsFactors = FALSE)
  expect_identical(written$metabolite_id, makeMetabDaResults()$metabolite_id)
  expect_identical(written$friendly_name, makeMetabDaResults()$friendly_name)
  expect_identical(written$significant, makeMetabDaResults()$significant)
})
