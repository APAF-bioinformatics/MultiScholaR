# Lipidomics and metabolomics: an analysis loaded from its `.rds` session (one state, no step history), as a session saved
# by an earlier version is loaded. The integration input written from it must be the one the analysis wrote when it was
# made: the values before correction as the matrix, the corrected ones beside it, the correction with its design and k.
# Made-up data only.
laterRdsQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

laterRdsInput <- function(omic, workflow, root) {
    paths <- list(source_dir = file.path(root, "scripts", omic), integration_dir = file.path(root, "integration"),
        base_dir = root)
    dir.create(paths$source_dir, recursive = TRUE, showWarnings = FALSE)
    failure <- NULL
    laterRdsQuiet(saveWorkflowSummaryParameters(omicGuiConfig(omic)$summary, workflow,
        projectDirs = stats::setNames(list(paths), omic), omicType = omic, label = "later", description = "d",
        notify = function(...) NULL, done = function(value) NULL, failed = function(error) failure <<- error,
        createWorkflowArgsFn = function(...) "study_parameters.txt", writeAnalysisRecordFn = function(...) NULL,
        catFn = function(...) NULL))
    if (!is.null(failure)) stop(failure)
    readIntegrationInputWithMatrices(file.path(paths$integration_dir, omic))
}

#' The analysis up to the correlation filter with `ruv`, its input, then the same analysis loaded from an `.rds` alone.
laterRdsRun <- function(omic, ruv, env = parent.frame(), strip = identity) {
    root <- withr::local_tempdir(.local_envir = env)
    lipid <- identical(omic, "lipidomics")
    prefix <- if (lipid) "lipid" else "metab"
    binding <- omicsDeclarationBindings()[[omic]]
    fixture <- if (lipid) lipidDeclarationsOwner(file.path(root, "owner")) else metabDeclarationsOwner(file.path(root, "owner"))
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    owner <- fixture$owner
    config <- fixture$workflow$config_list
    step <- function(name) get(sprintf(name, if (lipid) "Lipid" else "Metab"))
    laterRdsQuiet({
        step("run%sReferenceIntensityFilter")(owner, 1, 0.5, config, hydrate = FALSE)
        step("run%sReferenceDuplicateResolution")(owner, config, hydrate = FALSE)
        commitWorkflowOmicsStoreStep(owner, paste0(prefix, "_qc_finalize"), paste0(prefix, "_qc_complete"), config, "QC")
        step("run%sReferenceItsdNormalisation")(owner, "median", NULL, config, hydrate = FALSE)
        step("run%sReferenceLog2")(owner, 1, config, hydrate = FALSE)
        step("run%sReferenceBetweenSampleNormalisation")(owner, "cyclicloess", config, hydrate = FALSE)
        runWorkflowOmicsReferenceRuv(binding, owner, ruv, list())
        step("run%sReferenceCorrelation")(owner, "group", 0.5, config, hydrate = FALSE)
    })
    made <- laterRdsInput(omic, fixture$workflow, file.path(root, "made"))

    object <- strip(owner$getState(owner$current_state))
    session_dir <- file.path(root, "session")
    dir.create(session_dir)
    load <- omicGuiConfig(omic)$da$session_load
    saveRDS(list(omic_type = omic, current_s4_object = object, r6_current_state_name = owner$current_state,
        contrasts_tbl = fixture$workflow$contrasts_tbl, design_matrix = as.data.frame(object@design_matrix),
        config_list = config, assay_names = names(methods::slot(object, binding$data_slot)),
        normalization_complete = TRUE, correlation_filtering_complete = TRUE), file.path(session_dir, load$file))
    bus <- list2env(list(config_list = config, contrasts_tbl = NULL, state_manager = NULL,
        tab_status = list(quality_control = "pending", normalization = "pending")), parent = emptyenv())
    # The window the file is loaded into: its state owner, holding nothing yet.
    window <- omicsOwnerSession()
    bus$state_manager <- createDIASessionOwner(bus, list(source_dir = session_dir), window, omic_type = omic)
    loaded <- laterRdsQuiet(shiny::withReactiveDomain(window, loadWorkflowOmicsDaSession(binding, bus,
        new.env(parent = emptyenv()), list(source_dir = session_dir, da_output_dir = file.path(root, "da-loaded"),
            publication_graphs_dir = file.path(root, "pub-loaded")), load, replace = TRUE)))
    stopifnot(identical(loaded$status, "success"))
    withr::defer(closeDIAStateAdapter(bus$state_manager), envir = env)
    list(made = made, owner = bus$state_manager, save = function() laterRdsInput(omic, bus, file.path(root, "loaded")))
}

laterRdsDesign <- function(design) list(ruv_design = design, ruv_grouping_variable = "group",
    ruv_k = if (design != "none") 1L, ruv_k_rule = if (design != "none") "user", ruv_k_seed = NULL, ruv_control_ids = NULL)

for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    test_that(paste("an input written after an .rds load is the one the analysis wrote:", omic), {
        withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
        run <- laterRdsRun(omic, laterRdsDesign("groups_all_features"))
        history <- diaStateHistory(run$owner)
        cat("\nhistory after the .rds load: ", paste(history, collapse = ", "), "\n", sep = "")
        expect_false(any(grepl("_ruv_corrected$|_normalized$", history))) # the cause: the writer finds no RUV state
        after <- run$save()
        expect_identical(names(after$views), names(run$made$views))
        for (view in names(run$made$views)) {
            made <- run$made$views[[view]]
            expect_equal(after$views[[view]]$matrix, made$matrix, tolerance = 0, info = view)
            expect_equal(after$views[[view]]$corrected_matrix, made$corrected_matrix, tolerance = 0, info = view)
        }
        same <- setdiff(names(run$made$manifest$correction), "state")
        expect_equal(after$manifest$correction[same], run$made$manifest$correction[same])
    })
    test_that(paste("without RUV the input after an .rds load is unchanged:", omic), {
        withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
        run <- laterRdsRun(omic, laterRdsDesign("none"))
        after <- run$save()
        expect_null(after$manifest$correction)
        for (view in names(run$made$views)) {
            expect_equal(after$views[[view]]$matrix, run$made$views[[view]]$matrix, tolerance = 0, info = view)
        }
    })
    test_that(paste("a corrected session without the values before correction is refused:", omic), {
        withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
        run <- laterRdsRun(omic, laterRdsDesign("groups_all_features"), strip = function(object) {
            object@args$ruv_uncorrected_assays <- NULL
            object
        })
        expect_error(run$save(), "does not hold the values before correction")
    })
    test_that(paste("a session corrected by the approach of earlier versions is refused:", omic), {
        parameters <- get(paste0(if (identical(omic, "lipidomics")) "lipid" else "metab", "DeclarationsRuvParameters"))
        run <- laterRdsRun(omic, parameters())
        expect_error(run$save(), "does not hold the values before correction")
    })
})
