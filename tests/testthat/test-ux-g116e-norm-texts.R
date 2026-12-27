# QC and normalisation texts: the DIA refusal of a peptide table, the step names, the processing history and the wrap of
# the skip button.

test_that("DIA: Run Normalization on a peptide table is refused in words before anything changes (fails before)", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    object <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    utils::capture.output(config <- readConfigFile(system.file("config", "config.ini", package = "MultiScholaR"),
        create_workers = FALSE))
    config$globalParameters$workflow_type <- "DIA"
    config$fixture <- object@args$fixture
    object@args <- config
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "g116e", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    suppressMessages(manager$saveState("raw_data_s4", object, list(), "g116e fixture"))
    norm_data <- new.env(parent = emptyenv())
    withDIAStateScope(manager, function() {
        expect_error(diaNormalizationRequest(manager, list(norm_method = "cyclicloess", ruv_mode = "skip"), norm_data, "group"),
            "needs the protein table that IQ Protein Rollup makes, and the current table is still a peptide table",
            class = "prot_norm_peptide_input")
    })
    expect_null(norm_data$normalization_input_reference)
})

test_that("the step titles are the Quality Control tab's names", {
    titles <- qcStepTitles("proteomics", "DIA")
    expect_identical(DIA_QC_PEPTIDE_STEP_TITLES[["intensity_filtered"]], titles[["intensity_filtered"]])
    expect_identical(DIA_QC_PEPTIDE_STEP_TITLES[["log2_matrix"]], "Log2 Matrix")
})

test_that("the processing history names every normalisation state in plain words (fails before)", {
    for (omic in c("lipidomics", "metabolomics")) {
        states <- omicNormStates(omicsDeclarationBindings()[[omic]])
        labels <- omicQcStepLabel(states)
        expect_false(any(grepl("_", labels, fixed = TRUE)), info = paste(omic, paste(labels, collapse = " | ")))
        expect_identical(anyDuplicated(labels), 0L, info = omic)
    }
    expect_identical(omicQcStepLabel(c("lipid_itsd_norm", "lipid_log2")),
        c("Internal standard step done", "Log2 transformation done"))
})

test_that("the skip button of the correlation filter wraps its text (fails before)", {
    for (omic in c("lipidomics", "metabolomics", "proteomics")) {
        html <- as.character(mod_omic_norm_ui("norm", omicGuiConfig(omic)$norm))
        button <- regmatches(html, regexpr("<button[^>]*id=\"norm-skip_correlation_filter\"[^>]*>", html))
        expect_length(button, 1L)
        expect_match(button, "white-space: normal", fixed = TRUE, info = omic)
    }
})

test_that("the none-found internal standards figure is shown and not saved (fails before)", {
    plots <- list(a = ggplot2::ggplot(), is_cv = omicsItsdNoneFigure())
    dir <- withr::local_tempdir()
    testthat::local_mocked_bindings(writeWorkflowOmicsFigure = function(filename, render, ...) file.create(filename))
    suppressMessages(saveLipidFilteringPlots(plots, "step", dir, return_grid = FALSE))
    expect_identical(list.files(dir), "step_a.png")
    # Shown: the page's figure is built from every panel.
    expect_length(returnLipidFilteringPlots(plots, return_grid = TRUE)$grobs, 2L)
    # With standards found, both internal-standard figures are saved.
    found <- list(is_cv = ggplot2::ggplot(), is_intensity = ggplot2::ggplot())
    expect_named(omicsSavedFilteringPlots(found), c("is_cv", "is_intensity"))
})
