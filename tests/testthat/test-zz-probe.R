test_that("probe: DA after a correlation filter that empties", {
  testthat::skip_if_not(workflowOwnerCapable())
  for (omic in c("lipid", "metab")) for (case in c("none", "one_group", "no_group_c")) {
    type <- if (omic == "lipid") "lipidomics" else "metabolomics"
    object <- omicsDaContrastsFixture(omic)
    slot_name <- paste0(omic, if (omic == "lipid") "_data" else "olite_data")
    good <- switch(case, none = character(), one_group = "A", no_group_c = c("A", "B"))
    design <- object@design_matrix
    methods::slot(object, slot_name) <- lapply(methods::slot(object, slot_name), function(a) {
      for (g in good) { s <- design$Run[design$group == g]; for (x in s[-1]) a[[x]] <- a[[s[1]]] + stats::rnorm(nrow(a), 0, 1e-3) }
      a
    })
    paths <- list(source_dir = tempfile(), da_output_dir = tempfile(), publication_graphs_dir = tempfile())
    for (p in paths) dir.create(p)
    workflow <- list2env(list(contrasts_tbl = omicsDaContrastsTable(), design_matrix = design, config_list = list(da = list(mode = "probe")),
      tab_status = list(normalization = "complete", differential_analysis = "pending")), parent = emptyenv())
    workflow <- omicsTestOwner(object, paste0(omic, "_normalized"), workflow = workflow, omic_type = type, experiment_paths = paths)
    cfg <- MultiScholaR:::omicGuiConfig(type)
    notes <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") { notes <<- c(notes, paste(as.character(ui), collapse = " ")); "id" },
      removeNotification = function(...) NULL, .package = "shiny")
    norm_server <- if (omic == "lipid") MultiScholaR:::mod_lipid_norm_server else MultiScholaR:::mod_metab_norm_server
    cat("\n=====", omic, case, "\n"); cat("norm args:", names(formals(norm_server)), "\n")
    r <- tryCatch(shiny::testServer(norm_server, args = list(id = "norm", workflow_data = workflow, experiment_paths = paths, omic_type = type, experiment_label = "probe"), {
      norm_data <- session$returned
      norm_data$post_norm_obj <- MultiScholaR:::getWorkflowStateReference(workflow$state_manager)
      norm_data$normalization_complete <- TRUE
      session$setInputs(ruv_grouping_variable = "group", min_pearson_correlation_threshold = 0.99)
      session$setInputs(apply_correlation_filter = 1L)
      cat("log:", shiny::isolate(norm_data$normalization_log), sep = "\n")
    }), error = function(e) cat("NORM ERROR:", conditionMessage(e), "\n"))
    cat("head:", workflow$state_manager$current_state, "norm status:", workflow$tab_status$normalization, "\n")
    meta <- tryCatch(MultiScholaR:::readWorkflowOmicsMetadata(cfg$binding$binding, workflow$state_manager), error = function(e) cat("META ERROR:", conditionMessage(e), "\n"))
    if (!is.null(meta)) print(table(factor(meta$slots$design_matrix$group, levels = c("A", "B", "C"))))
    notes <- character()
    server <- if (omic == "lipid") MultiScholaR:::mod_lipid_da_server else MultiScholaR:::mod_metab_da_server
    tryCatch(shiny::testServer(function(input, output, session) {
      session$onUnhandledError(function(error) cat("UNHANDLED:", conditionMessage(error), "\n"))
      server("de", workflow, paths, type, "probe")
    }, {
      session$setInputs(`de-da_q_val_thresh` = 0.05, `de-treat_lfc_cutoff` = 0, `de-formula_string` = "~ 0 + group")
      session$flushReact()
      cat("status:", tryCatch(output[["de-analysis_status"]], error = function(e) paste("ERR", conditionMessage(e))), "\n")
      session$setInputs(`de-run_da_analysis` = 1L)
      session$flushReact()
      cat("closed:", session$isClosed(), "\n")
    }), error = function(e) cat("DA ERROR:", conditionMessage(e), "\n"))
    cat("notes:", notes, sep = "\n  ")
  }
  expect_true(TRUE)
})
