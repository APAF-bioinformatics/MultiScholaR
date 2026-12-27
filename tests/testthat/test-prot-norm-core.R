# KIT-105 W3: proteomics' normalisation back-references #10 to #22, their six module-file callees and the DIA_LIMPA
# pass-through moved, unchanged and with their names kept, into R/utils_workflow_dia_norm.R (design 2.2, 4.7). These
# blocks show where they live, that their definitions are the ones the module files held, and that their core
# callers (the normalisation and correlation actions, the pass-through, the legacy restore, the summary archive and
# the lipid/metab RUV declaration) give the output recorded before the move through them.
#
# KIT-122: the fixtures this file shares with test-prot-norm-worker-figures.R (protNormCoreQuiet, protNormCoreOwner,
# protNormW1Sha, protNormW1Mask, protNormW1LimpaOwner, protNormW2Dispatch, protNormW3Inputs, protNormW3Notices,
# protNormW3Managed, protNormW3Clicker) are in helper-prot-norm-core.R, moved unchanged. The worker-figures drives
# (the managed-equals-unmanaged image tests) are in that file: this one reached the suite's per-file ceiling.

protNormCoreMoved <- c(
    "buildProtNormSkippedRuvResult", "resolveProtRuvParameters", "validateProtNormRuvK", "stripProtNormQcPlotOwners",
    "buildProtNormQcPlotProduct", "buildProtNormDensityPlot", "buildProtNormCorrelationPlot",
    "resolveProtNormCorrelationResultFilenames", "saveProtNormCorrelationResults", "saveProtNormExportMetadataFiles",
    "buildProtNormExportSummaryContent", "generateProtNormCompositeQcFigure", "finalizeProtNormWorkflowState",
    "buildProtNormManualRuvResult", "resolveProtNormCompositeFigureInputs", "generateProtNormCompositeFromFiles",
    "buildProtNormTitlePlot", "buildProtNormLabelPlot", "loadProtNormImageAsPlot",
    "runDIAReferenceLimpaNormalisationPassThrough"
)

# Recorded at aa79fe3f (before W3): the sha256 of each definition deparsed without source references.
protNormCoreBodyDigests <- c(
    buildProtNormSkippedRuvResult = "ffcb7b36bb44464f316a128153cdfa907751c53382560291f82778d2aa92790c",
    resolveProtRuvParameters = "25f9253c1c4b9013cb6e2e3b3ae3659c78a61034c7b1179ddec5cf3204c0dfac",
    validateProtNormRuvK = "85dcecdc2ee46797f765ba734d4a62c5e185be2bb4ad5dd469b240eeae1d9002",
    stripProtNormQcPlotOwners = "9e678b9accd43a77d40d7d25995f72736ff8597590c3451a3131162b0c4a3a7c",
    buildProtNormQcPlotProduct = "d55fad6feaaa048a5e87da556b282d6b8b3a87d87d15f186bc2b793be6b4dce1",
    buildProtNormDensityPlot = "4c7d554497d04192405497f345627ea5d5a4a88d03740f67a97d3163f39fb704",
    buildProtNormCorrelationPlot = "ab28205cedb12f6c58867c055a6a309f7abe023d49fef596cdf347836491f843",
    resolveProtNormCorrelationResultFilenames = "55944dc746f87220718ccf901be206cb4db0c5186df5081736a71f766e10a7e6",
    saveProtNormCorrelationResults = "4b3a2391cea3ffa07f61d865eb60a872402a4862ec1ceee9970862c49348a58c",
    saveProtNormExportMetadataFiles = "51b26cb0b588270032a2f22f98350dbfebf324eed5b5ab76745daae45bab28f3",
    buildProtNormExportSummaryContent = "6d9f6dfae03215a14af70506e13000499f519a2338c57414cb109e0461d9f1c9",
    generateProtNormCompositeQcFigure = "53de966907828f2f8b54114e23d8df72509b18ecf400b4b1bcc667d055b8b37e",
    finalizeProtNormWorkflowState = "6348516fc7f8f3adfef0c9250aa6e92a616a0a9d6a5710992b1ed49bb8f93f89",
    buildProtNormManualRuvResult = "f83b5129eee4bae937f4c2462d229c187fa87d93326f25ec12058108ede24595",
    resolveProtNormCompositeFigureInputs = "e23983f95bcc53747f829cb9a58f46c5f54d4d883db9f509b5299516f1eb00a8",
    generateProtNormCompositeFromFiles = "3e1ea6e19c0e47b7c680a36782791d7862593697e3cbb1a4c1d6d9c786bae8c6",
    buildProtNormTitlePlot = "5993ca10f9e4080ef7ec0b14dfb4de7e56628c532ca0a2eda8b726b83441c538",
    buildProtNormLabelPlot = "3f45f763cb05b83ed873e523c33d019800e5719c06c1cbf6b771b98d8fa9bf69",
    loadProtNormImageAsPlot = "6b9882f8594382fdabaf741c05fad43452517a5a37fdd07cad65b2a87e02e7ff",
    # Re-pinned by the GUI audit (P-35, 2026-11-11): pressed again on the tab's own RUV state, the pass-through keeps the
    # input it designated before (was 63aea4d3...); the only change to this definition. Re-pinned by KIT-244 (VAL-246;
    # VAL-220 (1)): pressed again at the correlation result too (was fe852d7a...); value from run 45591340671's dump.
    runDIAReferenceLimpaNormalisationPassThrough = "eb40b0adba04839becde57bdd4f0383dd7416f977399ba5f3cce693321204f46"
)

# Recorded at aa79fe3f (before W3) through the core callers on the fixtures below.
# VAL-410 pass 2: normalization_skip, pass_through and legacy_restore are the runner's values (the laptop recording differs
# by platform drift: the control at the recording commit 9e9f4f9c5, run 47620943110, gives the same three as the head,
# R-C 47616945889 and its repeat 47768459317); the other digests keep their pins until they are named.
protNormCoreOutputDigests <- c(
    normalization_skip = "2d8f687c5f845dd79be00c87da72f42b1119c88997024a3d5704409913860186",
    # Re-frozen for KIT-123 (R2, 2026-11-16): an RUV-III correction keeps each protein's level, so the corrected
    # table of the manual run moved (was 4f46dfed...; its 63 proteins too: the filter after RUV drops the protein now
    # lowest), and with it the correlation on that table (was 14c84122...: its final, the Pearson vector, the PCA
    # data and the published tables). Every other part of the two, and the six other digests, are as recorded;
    # with R1 alone (9e8db5a7) all eight are.
    # Re-recorded early for VAL-444 (KIT-279 history order) and VAL-418 (KIT-280 rule B).
    normalization_manual = "ee7ea9a5a67b9165e3b07f948e09243055d0b7f791ad7086c835ccd26e1b3881",
    # Re-recorded early for VAL-418 (KIT-280 rule B, missing-value filter).
    correlation = "8eb10d8f2513147f7b5429866b08a5865a74d775e08fac0a3bb24aa7eff651e8",
    pass_through = "a1e15409d43ccd43509d25e5d25a2f48c9e99be1abbe208d25d924d34cfc53fa",
    legacy_restore = "79679191afcc5b1fe9a0d8bd84c611b8cfc94aa241abc2e93c89860adf817916",
    summary_archive = "cb4e0787fc2fb873b79f7c8858e6ac8671948894b85310e72583f1bed5289e41",
    # Re-recorded early for VAL-319 (KIT-190 RUV control selection).
    lipid_ruv = "1cfd7586c748f4976e4f5c3b4fdd85324152293f8e892e6db334b7b29e5ac08f",
    # Re-recorded early for VAL-319 (KIT-190 RUV control selection).
    metab_ruv = "f7593cff12d12ed9030c998bba6ed4062b730df7e763003a28a676061883606a"
)

# MULTISCHOLAR_KIT105_W3_DUMP=1 prints each digest (how the values above were recorded).
protNormCoreExpectDigest <- function(key, value, pinned = protNormCoreOutputDigests) {
    found <- digest::digest(value, algo = "sha256")
    if (nzchar(Sys.getenv("MULTISCHOLAR_KIT105_W3_DUMP"))) {
        cat(sprintf("\nKIT105W3 %s = \"%s\"\n", key, found))
        parts <- rapply(value, function(x) digest::digest(x, algo = "sha256"), how = "unlist")
        cat(sprintf("PART %s %s %s\n", key, names(parts), substr(parts, 1, 12)), sep = "")
    }
    expect_identical(found, pinned[[key]], info = key)
}

protNormCoreSourceFile <- function(name) {
    ns <- asNamespace("MultiScholaR")
    if (!exists(name, envir = ns, inherits = FALSE)) return(NA_character_)
    file <- utils::getSrcFilename(get(name, envir = ns, inherits = FALSE))
    if (length(file)) file else NA_character_
}

protNormCoreDefinitionDigest <- function(name) {
    digest::digest(deparse(utils::removeSource(get(name, envir = asNamespace("MultiScholaR")))), algo = "sha256")
}

# Counts the calls made by name to namespace functions while `code` runs.
protNormCoreCountCalls <- function(names, code) {
    calls <- stats::setNames(as.list(integer(length(names))), names)
    counters <- lapply(names, function(name) {
        original <- get(name, envir = asNamespace("MultiScholaR"))
        function(...) {
            calls[[name]] <<- calls[[name]] + 1L
            original(...)
        }
    })
    names(counters) <- names
    value <- rlang::inject(testthat::with_mocked_bindings(code, !!!counters, .package = "MultiScholaR"))
    list(value = value, calls = unlist(calls))
}

# Files under `root` (relative names), with the md5 of each text table; images, PDFs and RDS files by name only.
protNormCoreFiles <- function(root) {
    files <- sort(list.files(root, recursive = TRUE))
    files <- files[!grepl("preflight", files, fixed = TRUE)]
    tables <- files[grepl("[.](tsv|txt)$", files)]
    list(files = files, tables = stats::setNames(unname(tools::md5sum(file.path(root, tables))), tables))
}

protNormCoreWithoutPlots <- function(value) {
    value[!vapply(value, function(x) inherits(x, c("gg", "ggplot", "grob", "gtable")), logical(1))]
}

protNormCoreSettings <- function(ruv_mode) {
    list(norm_method = "quantile", ruv_mode = ruv_mode, auto_percentage_min = NULL, auto_percentage_max = NULL,
        separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1,
        color_variable = "group", shape_variable = NULL)
}

# A saved state's science (its slots without `args`) in place of its entity id, which is local to the store.
protNormCoreState <- function(manager, reference) {
    if (is.null(reference)) return(NULL)
    withWorkflowStateScope(manager, function() {
        object <- resolveDIAStateValue(manager$.context, reference)$data
        if (!isS4(object)) object <- rebuildDIACheckpointObject(manager$.context, object, TRUE, list())
        slots <- setdiff(methods::slotNames(object), "args")
        lapply(stats::setNames(nm = slots), function(slot) methods::slot(object, slot))
    })
}

protNormCoreNormState <- function(norm, manager) {
    table <- if (!is.null(norm$ruv_optimization_table)) materializeDIATable(manager$.context, norm$ruv_optimization_table)
    list(
        normalized = protNormCoreState(manager, norm$normalized_protein_obj),
        final = protNormCoreState(manager, norm$ruv_normalized_obj),
        input = protNormCoreState(manager, norm$normalization_input_reference), best_k = norm$best_k,
        controls = norm$control_genes_index, ruv = protNormCoreWithoutPlots(norm$ruv_optimization_result),
        table = table, complete = norm$normalization_complete,
        ruv_complete = norm$ruv_complete, text = norm$filtering_summary_text,
        filtering_plot = class(norm$post_norm_filtering_plot), qc_paths = norm$qc_plot_paths,
        state = manager$current_state, history = unlist(manager$state_history)
    )
}

test_that("back-references #10 to #22, their callees and the pass-through are defined in the proteomics norm core", {
    if (is.null(utils::getSrcref(runDIAReferenceNormalization))) {
        testthat::skip("source references are kept under load_all only")
    }
    found <- vapply(protNormCoreMoved, protNormCoreSourceFile, character(1))
    expect_identical(found, stats::setNames(rep("utils_workflow_dia_norm.R", length(protNormCoreMoved)), protNormCoreMoved))
    # The module keeps its adapters and readers in its own files.
    expect_identical(protNormCoreSourceFile("resolveProtNormRuvParameters"), "mod_prot_norm_ruv_helpers.R")
    expect_identical(protNormCoreSourceFile("runProtNormNormalizationWorkflow"), "mod_prot_norm_workflow_helpers.R")
})

test_that("the moved definitions are the module files' definitions, in the namespace and not exported", {
    ns <- asNamespace("MultiScholaR")
    for (name in protNormCoreMoved) {
        expect_identical(environment(get(name, envir = ns, inherits = FALSE)), ns, info = name)
    }
    found <- vapply(protNormCoreMoved, protNormCoreDefinitionDigest, character(1))
    if (nzchar(Sys.getenv("MULTISCHOLAR_KIT105_W3_DUMP"))) {
        cat("\n", sprintf("    %s = \"%s\",\n", names(found), found), sep = "")
    }
    expect_identical(found, protNormCoreBodyDigests[protNormCoreMoved])
    expect_false(any(protNormCoreMoved %in% getNamespaceExports("MultiScholaR")))
})

test_that("the normalisation action and the correlation action give the recorded output through the moved functions", {
    fixture <- protNormCoreOwner()
    workflow <- fixture$workflow
    manager <- fixture$manager
    norm <- new.env(parent = emptyenv())
    aesthetics <- function() list(color_var = "group", shape_var = NULL)
    post <- function(reference) invisible(NULL)
    run <- function(mode) {
        protNormCoreCountCalls(c("buildProtNormSkippedRuvResult", "resolveProtRuvParameters", "stripProtNormQcPlotOwners",
            "generateProtNormCompositeQcFigure", "resolveProtNormCompositeFigureInputs",
            "generateProtNormCompositeFromFiles", "finalizeProtNormWorkflowState"),
            protNormCoreQuiet(runDIAReferenceNormalization(protNormCoreSettings(mode), workflow, norm, fixture$paths,
                "proteomics", "core", post, post, function() "group")))
    }

    skipped <- run("skip")
    expect_true(skipped$value)
    # resolveProtNormCompositeFigureInputs is called twice since 40a7ae4b0 (KIT-259 third pass, VAL-307): once to draw the
    # combined figure and once by writeProtNormCompositePlaceholders, which lists the replaced panels beside it.
    expect_identical(skipped$calls, c(buildProtNormSkippedRuvResult = 1L, resolveProtRuvParameters = 0L,
        stripProtNormQcPlotOwners = 0L, generateProtNormCompositeQcFigure = 1L, resolveProtNormCompositeFigureInputs = 2L,
        generateProtNormCompositeFromFiles = 1L, finalizeProtNormWorkflowState = 1L))
    protNormCoreExpectDigest("normalization_skip", list(protNormCoreNormState(norm, manager),
        protNormCoreFiles(fixture$root)))

    manual <- run("manual")
    expect_true(manual$value)
    expect_identical(manual$calls[c("buildProtNormSkippedRuvResult", "resolveProtRuvParameters",
        "generateProtNormCompositeQcFigure", "finalizeProtNormWorkflowState")],
        c(buildProtNormSkippedRuvResult = 0L, resolveProtRuvParameters = 1L, generateProtNormCompositeQcFigure = 1L,
            finalizeProtNormWorkflowState = 1L))
    expect_true(inherits(norm$ruv_optimization_result$best_cancor_plot, "grob"))
    protNormCoreExpectDigest("normalization_manual", list(protNormCoreNormState(norm, manager),
        protNormCoreFiles(fixture$root)))

    correlation <- protNormCoreCountCalls(c("buildProtNormQcPlotProduct", "buildProtNormDensityPlot",
        "buildProtNormCorrelationPlot", "stripProtNormQcPlotOwners", "resolveProtNormCorrelationResultFilenames"),
        protNormCoreQuiet(runDIAReferenceCorrelation(workflow, norm, fixture$paths, 0.5, FALSE, "proteomics", "core",
            function() "group", aesthetics)))
    expect_true(isSavedWorkflowReference(correlation$value))
    expect_identical(correlation$calls[c("buildProtNormQcPlotProduct", "stripProtNormQcPlotOwners",
        "resolveProtNormCorrelationResultFilenames")],
        # The owner stripper is counted with its recursive call (it recurses by name), as recorded before the move.
        c(buildProtNormQcPlotProduct = 1L, stripProtNormQcPlotOwners = 2L, resolveProtNormCorrelationResultFilenames = 1L))
    expect_identical(norm$final_qc_plot$plot_env, rlang::base_env())
    protNormCoreExpectDigest("correlation", list(
        final = protNormCoreState(manager, correlation$value),
        vector = hydrateSavedWorkflowEntity(manager$.context$store, norm$correlation_vector)$value,
        threshold = norm$correlation_threshold, state = manager$current_state,
        plot_data = as.data.frame(norm$final_qc_plot$data), title = norm$final_qc_plot$labels$title,
        filtering_plot = class(norm$final_filtering_plot), files = protNormCoreFiles(fixture$root)))
})

test_that("the DIA_LIMPA pass-through designates the current state as the correlation input, as recorded", {
    fixture <- protNormCoreOwner()
    norm <- new.env(parent = emptyenv())
    seen <- NULL
    value <- protNormCoreQuiet(runDIAReferenceLimpaNormalisationPassThrough(protNormCoreSettings("covariates"),
        fixture$workflow, norm, function(reference) seen <<- reference))
    expect_true(value)
    current <- getDIAStateReference(fixture$manager)
    expect_identical(seen$entity_id, current$entity_id)
    for (field in c("normalization_input_reference", "normalized_protein_obj", "ruv_normalized_obj")) {
        expect_identical(norm[[field]]$entity_id, current$entity_id, info = field)
    }
    protNormCoreExpectDigest("pass_through", list(protNormCoreState(fixture$manager, current),
        mget(c("ruv_optimization_result", "best_k", "control_genes_index", "normalization_complete",
            "filtering_summary_text"), envir = norm),
        fixture$manager$current_state))
})

test_that("the legacy restore writes the recorded correlation table and metadata files through the moved functions", {
    root <- withr::local_tempdir()
    original <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    value <- list(current_s4_object = original, ruv_applied = FALSE, qc_params = list(min = 1),
        accession_cleanup_results = list(cleaned = 2L), limpa_parameters = list(quantification = "dpcquant"),
        mixed_species_analysis = list(enabled = FALSE))
    captured <- NULL
    restored <- protNormCoreCountCalls(c("saveProtNormCorrelationResults", "resolveProtNormCorrelationResultFilenames",
        "saveProtNormExportMetadataFiles"),
        testthat::with_mocked_bindings(
            protNormCoreQuiet(restoreDIANativeLegacyArtifacts(value, NULL, NULL, root)),
            restoreDIANativeGuiFiles = function(request, paths, ...) {
                captured <<- vapply(request$dependencies, function(entry) entry$destination, character(1))
                invisible(TRUE)
            }))
    expect_identical(restored$calls, c(saveProtNormCorrelationResults = 1L,
        resolveProtNormCorrelationResultFilenames = 1L, saveProtNormExportMetadataFiles = 1L))
    contents <- lapply(stats::setNames(nm = list.files(file.path(root, "legacy-source"))),
        function(file) readRDS(file.path(root, "legacy-source", file)))
    protNormCoreExpectDigest("legacy_restore", list(destinations = captured, metadata = contents,
        table = unname(tools::md5sum(list.files(file.path(root, "legacy-protein-qc"), full.names = TRUE)))))
})

test_that("the summary archive writes the recorded metadata files and summary text through the moved functions", {
    source_dir <- withr::local_tempdir()
    metadata <- list(final_protein_count = 120L, final_sample_count = 12L,
        contrasts_tbl = data.frame(friendly_names = c("B_vs_A", "C_vs_A")), normalization_method = "cyclicloess",
        ruv_mode = "automatic", ruv_k = 2L, correlation_threshold = 0.5, workflow_type = "DIA",
        report_template = "default", qc_params = list(min = 1), ruv_optimization_result = list(best_k = 2L))
    manager <- new.env(parent = emptyenv())
    manager$.context <- list(owned_export = list(metadata_reference = list(entity_id = "metadata"),
        generation = "earlier", extra_references = list()), head = list(entity_id = "current"))
    manager$current_state <- "correlation_filtered"
    manager$state_history <- list("protein_replicate_filtered", "ruv_corrected", "correlation_filtered")
    # the window holds the export's comparisons: the refresh records those the window holds
    workflow <- list(state_manager = manager, da_ui_params = list(q = 0.05), contrasts_tbl = metadata$contrasts_tbl)
    stamp <- as.POSIXct("2026-11-08 12:00:00", tz = "UTC")
    archived <- protNormCoreCountCalls(c("saveProtNormExportMetadataFiles", "buildProtNormExportSummaryContent"),
        testthat::with_mocked_bindings(
            protNormCoreQuiet(refreshDIANativeSummaryArchive(workflow, source_dir)),
            assertDIAExportReady = function(...) invisible(TRUE),
            resolveDIAStateValue = function(context, reference) metadata,
            collectDIANativeGuiFiles = function(...) list(),
            runDIANativeSessionExport = function(manager, metadata, source_dir, extra_references, dependencies,
                prepare_outputs) {
                metadata$export_timestamp <- stamp
                prepare_outputs(metadata, list(archive_name = "filtered_session_data_core.zip"))
                list(status = "complete", state = metadata$r6_current_state_name)
            }))
    expect_identical(archived$calls, c(saveProtNormExportMetadataFiles = 1L, buildProtNormExportSummaryContent = 1L))
    expect_identical(archived$value$state, "correlation_filtered")
    # The project's identity file holds a new value each time: it must be there, and is not part of the pin.
    expect_true(file.exists(file.path(source_dir, "session_project_id.txt")))
    files <- sort(setdiff(list.files(source_dir), "session_project_id.txt"))
    protNormCoreExpectDigest("summary_archive", list(files = files,
        rds = lapply(stats::setNames(nm = files[grepl("[.]RDS$", files)]), function(file) readRDS(file.path(source_dir, file))),
        summary = readLines(file.path(source_dir, "filtered_session_summary.txt"))))
})

# The lipid/metab RUV declaration strips the RUV plots' owners with the moved function (omicsRuvOperation,
# utils_workflow_omics_declarations.R:295); its corrected state and the saved optimisation are as recorded.
protNormCoreOmicsRuv <- function(omic) {
    root <- withr::local_tempdir(.local_envir = parent.frame())
    fixture <- if (omic == "lipid") lipidDeclarationsOwner(root) else metabDeclarationsOwner(root)
    owner <- fixture$owner
    withr::defer(closeDIAStateAdapter(owner), envir = parent.frame())
    config <- fixture$workflow$config_list
    counted <- protNormCoreQuiet(if (omic == "lipid") {
        runLipidReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE)
        runLipidReferenceDuplicateResolution(owner, config, hydrate = FALSE)
        commitLipidReferenceStoreStep(owner, "lipid_qc_finalize", "lipid_qc_complete", config, "QC processing complete - ready for normalization")
        runLipidReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE)
        runLipidReferenceLog2(owner, 1, config, hydrate = FALSE)
        runLipidReferenceBetweenSampleNormalisation(owner, "cyclicloess", config, hydrate = FALSE)
        protNormCoreCountCalls("stripProtNormQcPlotOwners",
            runLipidReferenceRuv(owner, lipidDeclarationsRuvParameters(), config, hydrate = FALSE))
    } else {
        runMetabReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE)
        runMetabReferenceDuplicateResolution(owner, config, hydrate = FALSE)
        commitWorkflowOmicsStoreStep(owner, "metab_qc_finalize", "metab_qc_complete", config, "QC processing complete - ready for normalization")
        runMetabReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE)
        runMetabReferenceLog2(owner, 1, config, hydrate = FALSE)
        runMetabReferenceBetweenSampleNormalisation(owner, "cyclicloess", config, hydrate = FALSE)
        protNormCoreCountCalls("stripProtNormQcPlotOwners",
            runMetabReferenceRuv(owner, metabDeclarationsRuvParameters(), config, hydrate = FALSE))
    })
    ruv <- counted$value
    plots <- 0L
    optimisation <- lapply(ruv$optimisation, function(result) lapply(result, function(field) {
        if (!inherits(field, c("gg", "ggplot"))) return(field)
        plots <<- plots + 1L
        expect_identical(field$plot_env, rlang::base_env())
        list(data = as.data.frame(field$data), labels = field$labels)
    }))
    expect_true(plots > 0L)
    expect_identical(counted$calls[["stripProtNormQcPlotOwners"]], plots)
    list(state = owner$current_state, final = protNormCoreState(owner, ruv$value$final),
        values = ruv$value[c("best_k", "control_count", "percentage")], optimisation = optimisation)
}

test_that("the lipid and metab RUV declaration give the recorded result through the moved owner stripper", {
    skip_if_not(workflowOwnerCapable())
    protNormCoreExpectDigest("lipid_ruv", protNormCoreOmicsRuv("lipid"))
    protNormCoreExpectDigest("metab_ruv", protNormCoreOmicsRuv("metab"))
})

# ------------------------------------------------------------------------------------------------
# KIT-111 W1 (a): the three normalisation-tab runners (runDIAReferenceNormalization, runDIAReferenceCorrelation,
# runDIAReferenceRuvCovariates) and the DIA_LIMPA pass-through, in process at core level, captured on the start
# commit (7c7c599e) before the split (W2) and the dispatch (W3), and frozen from two byte-identical dumps made in
# separate processes (docs/qa/workflow-execution/kit/kit-111/w1/test-first.txt). They pass before and after; W2 and
# W3 compare the worker path with these values. Per case, after each click: the committed states (their science,
# their args' limpa and RUV covariates entries, config, description, previous state and product names), the head's
# history and current state, the head's products fingerprinted by type, the step provenance and the analysis
# record's steps (store-local ids, times and builds masked), the completed outputs, the published files,
# protNormCoreNormState, every norm_data field, the workflow's RUV result without plots and its other fields, the
# runner's value or refusal, the callbacks' inputs and the call counts of the halves' callees.
# MULTISCHOLAR_KIT111_W1_DUMP=<file> appends each case's capture as R code (how the frozen values were made).
# ------------------------------------------------------------------------------------------------

protNormW1Callees <- c("assertDIAExportReady", "runSavedOperation", "commitDIAReferenceState", "saveDIADisplayTable",
    "publishDIAActionOutputs", "readDIAProteinProgress", "updateProteinFiltering", "writeDIADesignTable",
    "resolveDIAReferenceQcPlot", "resolveProtNormCorrelationResultFilenames", "generateProtNormCompositeQcFigure",
    "finalizeProtNormWorkflowState")

#' A saved checkpoint's science: protNormCoreState's slots, with the limpa and RUV covariates entries of its args.
protNormW1State <- function(manager, reference) {
    withWorkflowStateScope(manager, function() {
        object <- resolveDIAStateValue(manager$.context, reference)$data
        if (!isS4(object)) object <- rebuildDIACheckpointObject(manager$.context, object, TRUE, list())
        slots <- setdiff(methods::slotNames(object), "args")
        list(slots = lapply(stats::setNames(nm = slots), function(slot) methods::slot(object, slot)),
            args = object@args[intersect(c("limpa_dpc_quant_results", "ruvCovariates"), names(object@args))])
    })
}

#' A value without store-local ids: a checkpoint by its science, a table by its rows, any other saved entity by its
#' hydrated envelope; plots by class (a ggplot also by its data and title); bookkeeping fields dropped.
protNormW1Canonical <- function(value, manager, root, depth = 0L) {
    if (depth > 32L) return("<depth>")
    if (is.null(value)) return(NULL)
    if (is.function(value) || is.environment(value)) return("<opaque>")
    if (inherits(value, c("gg", "ggplot"))) return(list(.gg = class(value),
        data = protNormW1Sha(as.data.frame(value$data)), title = value$labels$title))
    if (inherits(value, c("grob", "gtable", "htmlwidget", "recordedplot"))) return(paste0("<", class(value)[[1L]], ">"))
    if (isSavedWorkflowReference(value)) {
        if (identical(value$kind, "checkpoint")) return(list(.state = protNormW1Sha(protNormW1State(manager, value))))
        if (identical(value$payload$codec, "parquet_duckdb")) {
            table <- as.data.frame(materializeWorkflowTable(manager$.context, value))
            attr(table, "dia_source_order") <- NULL
            rownames(table) <- NULL
            return(list(.table = protNormW1Sha(table)))
        }
        if (identical(value$kind, "rendered_asset")) return(list(.rendered = value$kind))
        hydrated <- hydrateSavedWorkflowEntity(manager$.context$store, value)
        return(list(.entity = value$kind, value = protNormW1Canonical(hydrated, manager, root, depth + 1L)))
    }
    if (isS4(value)) return(list(.s4 = class(value)[[1L]]))
    if (is.data.frame(value)) {
        value <- as.data.frame(value)
        rownames(value) <- NULL
        return(list(.df = protNormW1Sha(protNormW1Mask(as.list(value), root)), dim = dim(value)))
    }
    if (is.list(value)) {
        keep <- !(names(value) %||% rep("", length(value))) %in% c("timestamp", "mtime", "dependencies",
            "product_dependencies", "owned_components", "component_dependencies", "committed_at")
        return(lapply(value[keep], protNormW1Canonical, manager = manager, root = root, depth = depth + 1L))
    }
    protNormW1Mask(value, root)
}

#' The head's products (and its output products), each by its type and a fingerprint of its canonical value; a
#' rendered asset by its kind only.
protNormW1Products <- function(manager, root) {
    snapshot <- manager$.context$snapshot
    one <- function(reference, prefix) {
        if (identical(reference$kind, "rendered_asset")) return(paste0(prefix, "rendered_asset"))
        canonical <- protNormW1Canonical(reference, manager, root)
        type <- canonical$value$product_type
        if (!is.character(type)) type <- reference$kind
        paste0(prefix, type, ":", substr(protNormW1Sha(canonical), 1L, 16L))
    }
    sort(c(vapply(unname(snapshot$products), one, "", prefix = ""),
        vapply(unname(snapshot$output_products), one, "", prefix = "output/")))
}

#' One committed state's record: its science, config, description, previous state and product names.
protNormW1Record <- function(manager, reference, root) {
    record <- readDIAStateMetadata(manager, reference)
    list(state = protNormW1State(manager, reference), config = protNormW1Canonical(record$config, manager, root),
        description = record$description, previous = record$previous_state,
        products = sort(names(record$data$products)))
}

#' The step provenance without its times, builds and commits.
protNormW1Provenance <- function(snapshot, root) {
    protNormW1Mask(lapply(snapshot$step_provenance, function(entry) entry[setdiff(names(entry),
        c("committed_at", "build", "source_commit"))]), root)
}

#' The analysis record's steps without ids, times and software, each product by its kind and type.
protNormW1RecordSteps <- function(manager, root) {
    steps <- tryCatch(buildWorkflowAnalysisRecord(manager)$steps, error = function(e) paste("error:", conditionMessage(e)))
    if (is.character(steps)) return(steps)
    protNormW1Mask(lapply(steps, function(step) {
        step$products <- lapply(step$products, function(product) product[c("kind", "product_type")])
        step[setdiff(names(step), c("committed_at", "result_entity_id", "input_entity_ids", "software"))]
    }), root)
}

#' Run one click with the halves' callees counted; a refusal is returned as its message.
protNormW1Run <- function(code) {
    calls <- stats::setNames(integer(length(protNormW1Callees)), protNormW1Callees)
    counters <- lapply(protNormW1Callees, function(name) {
        original <- get(name, envir = asNamespace("MultiScholaR"))
        function(...) {
            calls[[name]] <<- calls[[name]] + 1L
            original(...)
        }
    })
    names(counters) <- protNormW1Callees
    outcome <- rlang::inject(testthat::with_mocked_bindings(
        tryCatch(list(value = protNormCoreQuiet(code)), error = function(e) list(error = conditionMessage(e))),
        !!!counters, .package = "MultiScholaR"))
    c(outcome, list(calls = calls))
}

#' The capture after one click (see the section's header).
protNormW1Capture <- function(fixture, norm, run, seen) {
    force(run)
    manager <- fixture$manager
    root <- fixture$root
    # The head as an action scope reads it (the context's copy outside a scope can lag the last commit).
    snapshot <- withWorkflowStateScope(manager, function() manager$.context$snapshot)
    history <- as.character(unlist(snapshot$state_history))
    committed <- setdiff(history, "initial")
    # The workflow's fields but its owners and its state_update_trigger (a time).
    workflow <- mget(setdiff(sort(ls(fixture$workflow)), c("state_manager", "design_matrix", "config_list",
        "state_update_trigger")), envir = fixture$workflow)
    value <- if (isSavedWorkflowReference(run$value)) protNormW1Canonical(run$value, manager, root) else run$value
    list(
        current = manager$current_state,
        history = as.character(unlist(manager$state_history)),
        head_current = snapshot$current_state,
        head_history = history,
        states = vapply(stats::setNames(nm = committed), function(state)
            protNormW1Sha(protNormW1Record(manager, snapshot$states[[state]], root)), ""),
        outputs = lapply(stats::setNames(nm = committed), function(state)
            unlist(snapshot$completed_outputs[[snapshot$states[[state]]$entity_id]])),
        products = protNormW1Products(manager, root),
        provenance = protNormW1Sha(protNormW1Provenance(snapshot, root)),
        record = protNormW1Sha(protNormW1RecordSteps(manager, root)),
        files = protNormW1Sha(protNormCoreFiles(root)),
        norm_state = protNormW1Sha(protNormW1Mask(protNormCoreNormState(norm, manager), root)),
        norm_fields = vapply(mget(sort(ls(norm)), envir = norm), function(field)
            substr(protNormW1Sha(protNormW1Canonical(field, manager, root)), 1L, 16L), ""),
        ruv_result = protNormW1Sha(protNormW1Mask(protNormCoreWithoutPlots(fixture$workflow$ruv_optimization_result), root)),
        workflow = protNormW1Sha(protNormW1Canonical(workflow, manager, root)),
        value = protNormW1Sha(value),
        error = if (is.null(run$error)) NA_character_ else protNormW1Mask(run$error, root),
        calls = run$calls,
        callbacks = seen)
}

protNormW1DumpPath <- function() {
    path <- Sys.getenv("MULTISCHOLAR_KIT111_W1_DUMP")
    if (nzchar(path)) path else NULL
}

#' Compare one case with its frozen value; under the dump switch, append it as R code first.
protNormW1Expect <- function(case, capture) {
    path <- protNormW1DumpPath()
    if (!is.null(path)) {
        fields <- vapply(names(capture), function(field) paste0("        ", field, " = ", paste(deparse(capture[[field]],
            width.cutoff = 100L, control = c("keepNA", "keepInteger", "niceNames", "showAttributes")),
            collapse = "\n            ")), "")
        cat(sprintf("    %s = list(\n%s),\n", case, paste(fields, collapse = ",\n")), file = path, append = TRUE)
    }
    frozen <- protNormW1Frozen()[[case]]
    expect_false(is.null(frozen), info = case)
    for (field in union(names(frozen), names(capture))) {
        expect_identical(capture[[field]], frozen[[field]], info = paste(case, field))
    }
}

#' The tab's clicks on one owner, each captured as protNormW1Capture describes. The callbacks record the science
#' (12 characters of its digest) of the reference each receives.
protNormW1Clicks <- function(fixture) {
    norm <- new.env(parent = emptyenv())
    seen <- character()
    manager <- fixture$manager
    callback <- function(kind) function(reference) {
        seen <<- c(seen, paste0(kind, ":", substr(protNormW1Sha(protNormW1State(manager, reference)), 1L, 12L)))
        invisible(NULL)
    }
    capture <- function(run) {
        out <- protNormW1Capture(fixture, norm, run, seen)
        seen <<- character()
        out
    }
    aesthetics <- function() list(color_var = "group", shape_var = NULL)
    list(
        norm = norm,
        normalization = function(mode, ...) {
            settings <- utils::modifyList(protNormCoreSettings(mode), list(...))
            capture(protNormW1Run(runDIAReferenceNormalization(settings, fixture$workflow, norm, fixture$paths,
                "proteomics", "core", callback("post"), callback("ruv"), function() "group")))
        },
        correlation = function(threshold, skipped = FALSE) {
            capture(protNormW1Run(runDIAReferenceCorrelation(fixture$workflow, norm, fixture$paths, threshold, skipped,
                "proteomics", "core", if (skipped) function() NULL else function() "group", aesthetics)))
        },
        pass_through = function() {
            capture(protNormW1Run(runDIAReferenceLimpaNormalisationPassThrough(protNormCoreSettings("covariates"),
                fixture$workflow, norm, callback("post"))))
        },
        ruv_covariates = function(mode) {
            capture(protNormW1Run(runDIAReferenceRuvCovariates(list(ruv_mode = mode, color_variable = "group",
                shape_variable = NULL), fixture$workflow, norm, fixture$paths, "proteomics", "core", callback("ruv"),
                function() "group")))
        })
}

# The frozen values: two dumps on the start commit in separate processes, byte-identical (cmp), pasted from the first.
# KIT-123 (R2), re-frozen 2026-11-16 from two byte-identical dumps: an RUV-III correction keeps each protein's level
# and the RUV covariates W come from the controls centred on their means. Moved, in the ten cases from the first RUV
# run on (DIA: the manual run, the three correlation clicks, the refusal and the retry; DIA_LIMPA: the RUV click and
# its repeat in both modes): the RUV state (`ruv_corrected`, `ruv_covariates`) and what is computed from it or names
# it (DIA: `correlation_filtered`, the Pearson products and the PCA; the RUV product, the published files, the
# tab's fields that hold these states, `norm_state`, `workflow`, `value` and the RUV callback). Identical to the
# start commit's: the six cases before an RUV run, every state before the RUV step, the provenance, the record,
# `ruv_result` (the sweep: k, percentage, controls, scores), the outputs, the errors and the calls. With R1 alone
# (9e8db5a7) the dump is byte-identical to the values before.
protNormW1Frozen <- function() list(
    dia_normalization_skip = list(
        current = "normalized",
        history = c("initial", "protein_replicate_filtered", "normalized"),
        head_current = "normalized",
        head_history = c("initial", "protein_replicate_filtered", "normalized"),
        states = c(protein_replicate_filtered = "75df02d3ae2fa8651d61b084b4c12e6a356597b13115541b941510bf00806d4e", normalized = "87f9eba78ad3cf1d3961f3c9dbaa34f6fb1880e450c5e7018abe2c6fdfd68692"
            ),
        outputs = list(protein_replicate_filtered = NULL, normalized = c(normalization = TRUE)),
        products = "dia-normalization-ruv:fc952b8790c07658",
        provenance = "86b04f401db07f351e53751dde17e630c636a489c9c1cccc67aacdbf0f28b078",
        record = "08ea1b7f6f4b867263c73d07dc0ac22110c93a1cbc1ff176ee7465beef522949",
        files = "10f5f602bae9c8e28239b40f613dfa3179733b587f2c1cb5ce7299a8f2c9e868",
        norm_state = "096614f4ed545413830974c164aa785692cffac4e307b3092e11ea05c033ff54",
        norm_fields = c(QC_composite_figure = "71557d1c8bac9bbe", best_k = "3fe0774c75a5f7ec", control_genes_index = "3fe0774c75a5f7ec", 
            filtering_summary_text = "50a51d93a3616a34", normalization_complete = "21dd4c7bf548536a", normalization_input_reference = "aae61198a018d0a7", 
            normalized_protein_obj = "3ea964fe2023dddb", post_norm_filtering_plot = "71557d1c8bac9bbe", publication_paths = "71557d1c8bac9bbe", 
            qc_plot_paths = "28df520b992b4a4b", ruv_complete = "21dd4c7bf548536a", ruv_design_result = "7738a40299c7adf3", 
            ruv_normalized_obj = "3ea964fe2023dddb", ruv_optimization_result = "21d2cfada7829073", ruv_optimization_table = "71557d1c8bac9bbe"
            ),
        ruv_result = "21d2cfada7829073d467cb158e5062c42c6507f5639f35da2b03362d6efb4581",
        workflow = "fbea021eb73497238620c200d02c93de5ed4ab1caa7a29be69dd1f7604357566",
        value = "21dd4c7bf548536a0a6a9811519c53a3223f1a4f0357aa5382dd8a49aad258b6",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 1L, commitDIAReferenceState = 1L, saveDIADisplayTable = 1L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 0L, updateProteinFiltering = 0L, writeDIADesignTable = 1L, 
            resolveDIAReferenceQcPlot = 0L, resolveProtNormCorrelationResultFilenames = 0L, generateProtNormCompositeQcFigure = 1L, 
            finalizeProtNormWorkflowState = 1L),
        callbacks = "post:32d9093cb75d"),
    dia_normalization_skip_repeat = list(
        current = "normalized",
        history = c("initial", "protein_replicate_filtered", "normalized"),
        head_current = "normalized",
        head_history = c("initial", "protein_replicate_filtered", "normalized"),
        states = c(protein_replicate_filtered = "75df02d3ae2fa8651d61b084b4c12e6a356597b13115541b941510bf00806d4e", normalized = "87f9eba78ad3cf1d3961f3c9dbaa34f6fb1880e450c5e7018abe2c6fdfd68692"
            ),
        outputs = list(protein_replicate_filtered = NULL, normalized = c(normalization = TRUE)),
        products = "dia-normalization-ruv:fc952b8790c07658",
        provenance = "86b04f401db07f351e53751dde17e630c636a489c9c1cccc67aacdbf0f28b078",
        record = "08ea1b7f6f4b867263c73d07dc0ac22110c93a1cbc1ff176ee7465beef522949",
        files = "10f5f602bae9c8e28239b40f613dfa3179733b587f2c1cb5ce7299a8f2c9e868",
        norm_state = "096614f4ed545413830974c164aa785692cffac4e307b3092e11ea05c033ff54",
        norm_fields = c(QC_composite_figure = "71557d1c8bac9bbe", best_k = "3fe0774c75a5f7ec", control_genes_index = "3fe0774c75a5f7ec", 
            filtering_summary_text = "50a51d93a3616a34", normalization_complete = "21dd4c7bf548536a", normalization_input_reference = "aae61198a018d0a7", 
            normalized_protein_obj = "3ea964fe2023dddb", post_norm_filtering_plot = "71557d1c8bac9bbe", publication_paths = "71557d1c8bac9bbe", 
            qc_plot_paths = "28df520b992b4a4b", ruv_complete = "21dd4c7bf548536a", ruv_design_result = "7738a40299c7adf3", 
            ruv_normalized_obj = "3ea964fe2023dddb", ruv_optimization_result = "21d2cfada7829073", ruv_optimization_table = "71557d1c8bac9bbe"
            ),
        ruv_result = "21d2cfada7829073d467cb158e5062c42c6507f5639f35da2b03362d6efb4581",
        workflow = "fbea021eb73497238620c200d02c93de5ed4ab1caa7a29be69dd1f7604357566",
        value = "21dd4c7bf548536a0a6a9811519c53a3223f1a4f0357aa5382dd8a49aad258b6",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 1L, commitDIAReferenceState = 0L, saveDIADisplayTable = 1L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 0L, updateProteinFiltering = 0L, writeDIADesignTable = 0L, 
            resolveDIAReferenceQcPlot = 0L, resolveProtNormCorrelationResultFilenames = 0L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 1L),
        callbacks = character(0)),
    dia_normalization_manual = list(
        current = "ruv_corrected",
        history = c("initial", "protein_replicate_filtered", "ruv_corrected"),
        head_current = "ruv_corrected",
        head_history = c("initial", "protein_replicate_filtered", "ruv_corrected"),
        states = c(protein_replicate_filtered = "75df02d3ae2fa8651d61b084b4c12e6a356597b13115541b941510bf00806d4e", ruv_corrected = "8cd8f009aeac250af55fa7a924f415ac8dff7b74d2a105b3794f970c93da0c62"
            ),
        outputs = list(protein_replicate_filtered = NULL, ruv_corrected = c(normalization = TRUE)),
        products = c("dia-normalization-ruv:8c3f42b55ff6d1aa", "dia-normalization-ruv:fc952b8790c07658", "output/dia-protein-filtering-counts:67049a631f7b624a"
            ),
        provenance = "cf2cb1b9368e9e1427a92641f9b20c18365f9d521a98719e7f11ede70ec7c178",
        record = "1d2189d3a3b54c46c248af3a10ed1671312ba3d9feb0e383debebe451640f84a",
        files = "25c82c19abbd083fc8dfea532ce38b6f0a80eaadc861d6c905ae4846b2695fbc",
        norm_state = "d9ebf07136c073b2458efae4c53fdfdc9bbb7852ffec31d5b28bc64956bc660a",
        norm_fields = c(QC_composite_figure = "71557d1c8bac9bbe", best_k = "60235a10c1ff424d", control_genes_index = "f1eb628a13bb1aeb", 
            filtering_summary_text = "efd6cfe6dd32f7fd", normalization_complete = "21dd4c7bf548536a", normalization_input_reference = "aae61198a018d0a7", 
            normalized_protein_obj = "3ea964fe2023dddb", post_norm_filtering_plot = "1cc1786a46386211", publication_paths = "71557d1c8bac9bbe", 
            qc_plot_paths = "28df520b992b4a4b", ruv_complete = "21dd4c7bf548536a", ruv_design_result = "7738a40299c7adf3", 
            ruv_normalized_obj = "88e9e75faf09655c", ruv_optimization_result = "ffc12bf635e5c112", ruv_optimization_table = "c7841b609b82546d"
            ),
        ruv_result = "330ecfe26fe03dbb4a4374188c4a208ecb7e13b46ed8772d2884d547a88b28ad",
        workflow = "bc00c56fe39966c8cd7b0c8402a466de313806cede8eebd9b0891c80c917bfd7",
        value = "21dd4c7bf548536a0a6a9811519c53a3223f1a4f0357aa5382dd8a49aad258b6",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 1L, commitDIAReferenceState = 1L, saveDIADisplayTable = 1L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 1L, updateProteinFiltering = 1L, writeDIADesignTable = 1L, 
            resolveDIAReferenceQcPlot = 0L, resolveProtNormCorrelationResultFilenames = 0L, generateProtNormCompositeQcFigure = 1L, 
            finalizeProtNormWorkflowState = 1L),
        callbacks = c("post:32d9093cb75d", "ruv:369f503e08bb")),
    dia_correlation_apply = list(
        current = "correlation_filtered",
        history = c("initial", "protein_replicate_filtered", "ruv_corrected", "correlation_filtered"),
        head_current = "correlation_filtered",
        head_history = c("initial", "protein_replicate_filtered", "ruv_corrected", "correlation_filtered"),
        states = c(protein_replicate_filtered = "75df02d3ae2fa8651d61b084b4c12e6a356597b13115541b941510bf00806d4e", ruv_corrected = "8cd8f009aeac250af55fa7a924f415ac8dff7b74d2a105b3794f970c93da0c62", 
            correlation_filtered = "93e9a7cb74255da90f89f7a6d52d3b2304a16e9b4ca2aed044afa2f5c1750e17"),
        outputs = list(protein_replicate_filtered = NULL, ruv_corrected = c(normalization = TRUE), correlation_filtered = c(correlation = TRUE)),
        products = c("dia-normalization-ruv:8c3f42b55ff6d1aa", "dia-normalization-ruv:fc952b8790c07658", "dia-pearson-pairs:f799ed9bf1c1ca2f", 
            "dia-pearson-selection:2afcec0c6ec69cfb", "dia_normalization_pca:536cb8e35a51ac92", "output/dia-protein-filtering-counts:67049a631f7b624a"
            ),
        provenance = "e94acdccd90cb5fa68999c6a63c253770199b9f4fbbd68b01ad7fa6101beef29",
        record = "bb3475edd381a4ba29d39d5d56b92008fd7fdbb0c7ab3bbf2eded4b5117f793d",
        files = "a4a45a6e373f4c00c01d0badb3fc9c5381e2173a266439330c15168d3adba38d",
        norm_state = "2fa01f5cb8a88ece0b8bb2ad0d78a4183eb363f1f73ec3edcc7d9e31ef64cb5c",
        norm_fields = c(QC_composite_figure = "71557d1c8bac9bbe", best_k = "60235a10c1ff424d", control_genes_index = "f1eb628a13bb1aeb", 
            correlation_filtered_obj = "88e9e75faf09655c", correlation_threshold = "acf06dd9ce0cc864", correlation_vector = "f799ed9bf1c1ca2f", 
            filtering_summary_text = "efd6cfe6dd32f7fd", final_filtering_plot = "1cc1786a46386211", final_qc_plot = "852cf1b272c6ca73", 
            normalization_complete = "21dd4c7bf548536a", normalization_input_reference = "aae61198a018d0a7", normalized_protein_obj = "3ea964fe2023dddb", 
            post_norm_filtering_plot = "1cc1786a46386211", publication_paths = "71557d1c8bac9bbe", qc_plot_paths = "28df520b992b4a4b", 
            ruv_complete = "21dd4c7bf548536a", ruv_design_result = "7738a40299c7adf3", ruv_normalized_obj = "88e9e75faf09655c", 
            ruv_optimization_result = "ffc12bf635e5c112", ruv_optimization_table = "c7841b609b82546d"),
        ruv_result = "330ecfe26fe03dbb4a4374188c4a208ecb7e13b46ed8772d2884d547a88b28ad",
        workflow = "bc00c56fe39966c8cd7b0c8402a466de313806cede8eebd9b0891c80c917bfd7",
        value = "88e9e75faf09655c28c9ce3cf69a7af22eea5c4a50f03144cfd60886b73c91ef",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 2L, commitDIAReferenceState = 1L, saveDIADisplayTable = 0L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 1L, updateProteinFiltering = 1L, writeDIADesignTable = 1L, 
            resolveDIAReferenceQcPlot = 1L, resolveProtNormCorrelationResultFilenames = 1L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = character(0)),
    dia_correlation_reapply = list(
        current = "correlation_filtered",
        history = c("initial", "protein_replicate_filtered", "ruv_corrected", "correlation_filtered"),
        head_current = "correlation_filtered",
        head_history = c("initial", "protein_replicate_filtered", "ruv_corrected", "correlation_filtered"),
        states = c(protein_replicate_filtered = "75df02d3ae2fa8651d61b084b4c12e6a356597b13115541b941510bf00806d4e", ruv_corrected = "8cd8f009aeac250af55fa7a924f415ac8dff7b74d2a105b3794f970c93da0c62", 
            correlation_filtered = "7fce2e7047901cf66858c2d8adecadfc326f90987656730ba2e43cb00a34a5df"),
        outputs = list(protein_replicate_filtered = NULL, ruv_corrected = c(normalization = TRUE), correlation_filtered = c(correlation = TRUE)),
        products = c("dia-normalization-ruv:8c3f42b55ff6d1aa", "dia-normalization-ruv:fc952b8790c07658", "dia-pearson-pairs:f799ed9bf1c1ca2f", 
            "dia-pearson-selection:2afcec0c6ec69cfb", "dia-pearson-selection:2afcec0c6ec69cfb", "dia_normalization_pca:536cb8e35a51ac92", 
            "dia_normalization_pca:536cb8e35a51ac92", "output/dia-protein-filtering-counts:67049a631f7b624a"),
        provenance = "2636655667eaea1a3b604682da981dff2087b1f5df5ea30575c7d876141e96fe",
        record = "fdb327ac0bd22106f66f4cd4646db770d513bea6a6161603a61936f5ea4d82fc",
        files = "a4a45a6e373f4c00c01d0badb3fc9c5381e2173a266439330c15168d3adba38d",
        norm_state = "2fa01f5cb8a88ece0b8bb2ad0d78a4183eb363f1f73ec3edcc7d9e31ef64cb5c",
        norm_fields = c(QC_composite_figure = "71557d1c8bac9bbe", best_k = "60235a10c1ff424d", control_genes_index = "f1eb628a13bb1aeb", 
            correlation_filtered_obj = "88e9e75faf09655c", correlation_threshold = "29a39c60c37c4f96", correlation_vector = "f799ed9bf1c1ca2f", 
            filtering_summary_text = "efd6cfe6dd32f7fd", final_filtering_plot = "1cc1786a46386211", final_qc_plot = "852cf1b272c6ca73", 
            normalization_complete = "21dd4c7bf548536a", normalization_input_reference = "aae61198a018d0a7", normalized_protein_obj = "3ea964fe2023dddb", 
            post_norm_filtering_plot = "1cc1786a46386211", publication_paths = "71557d1c8bac9bbe", qc_plot_paths = "28df520b992b4a4b", 
            ruv_complete = "21dd4c7bf548536a", ruv_design_result = "7738a40299c7adf3", ruv_normalized_obj = "88e9e75faf09655c", 
            ruv_optimization_result = "ffc12bf635e5c112", ruv_optimization_table = "c7841b609b82546d"),
        ruv_result = "330ecfe26fe03dbb4a4374188c4a208ecb7e13b46ed8772d2884d547a88b28ad",
        workflow = "bc00c56fe39966c8cd7b0c8402a466de313806cede8eebd9b0891c80c917bfd7",
        value = "88e9e75faf09655c28c9ce3cf69a7af22eea5c4a50f03144cfd60886b73c91ef",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 2L, commitDIAReferenceState = 1L, saveDIADisplayTable = 0L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 1L, updateProteinFiltering = 1L, writeDIADesignTable = 1L, 
            resolveDIAReferenceQcPlot = 1L, resolveProtNormCorrelationResultFilenames = 1L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = character(0)),
    dia_correlation_skip = list(
        current = "correlation_filtered",
        history = c("initial", "protein_replicate_filtered", "ruv_corrected", "correlation_filtered"),
        head_current = "correlation_filtered",
        head_history = c("initial", "protein_replicate_filtered", "ruv_corrected", "correlation_filtered"),
        states = c(protein_replicate_filtered = "75df02d3ae2fa8651d61b084b4c12e6a356597b13115541b941510bf00806d4e", ruv_corrected = "8cd8f009aeac250af55fa7a924f415ac8dff7b74d2a105b3794f970c93da0c62", 
            correlation_filtered = "33bc203143d188ee2f6513cab6c6d54c7c95f440d43fe9879dd9d7892738e686"),
        outputs = list(protein_replicate_filtered = NULL, ruv_corrected = c(normalization = TRUE), correlation_filtered = c(correlation = TRUE)),
        products = c("dia-normalization-ruv:8c3f42b55ff6d1aa", "dia-normalization-ruv:fc952b8790c07658", "dia-pearson-pairs:f799ed9bf1c1ca2f", 
            "dia-pearson-selection:2afcec0c6ec69cfb", "dia-pearson-selection:2afcec0c6ec69cfb", "dia_normalization_pca:536cb8e35a51ac92", 
            "dia_normalization_pca:536cb8e35a51ac92", "dia_normalization_pca:536cb8e35a51ac92", "output/dia-protein-filtering-counts:67049a631f7b624a"
            ),
        provenance = "daffaf4fa5c9ee53a2a137525f906f69af010bc13f8b740d20df43efdd6644c8",
        record = "e2876809cf229c349cace36e718977408c8074db0164d41eef9600461f60b4fe",
        files = "a4a45a6e373f4c00c01d0badb3fc9c5381e2173a266439330c15168d3adba38d",
        norm_state = "2fa01f5cb8a88ece0b8bb2ad0d78a4183eb363f1f73ec3edcc7d9e31ef64cb5c",
        norm_fields = c(QC_composite_figure = "71557d1c8bac9bbe", best_k = "60235a10c1ff424d", control_genes_index = "f1eb628a13bb1aeb", 
            correlation_filtered_obj = "88e9e75faf09655c", correlation_threshold = "a991209291aaafd6", correlation_vector = "f799ed9bf1c1ca2f", 
            filtering_summary_text = "efd6cfe6dd32f7fd", final_filtering_plot = "1cc1786a46386211", final_qc_plot = "0b3380d8d340ae8a", 
            normalization_complete = "21dd4c7bf548536a", normalization_input_reference = "aae61198a018d0a7", normalized_protein_obj = "3ea964fe2023dddb", 
            post_norm_filtering_plot = "1cc1786a46386211", publication_paths = "71557d1c8bac9bbe", qc_plot_paths = "28df520b992b4a4b", 
            ruv_complete = "21dd4c7bf548536a", ruv_design_result = "7738a40299c7adf3", ruv_normalized_obj = "88e9e75faf09655c", 
            ruv_optimization_result = "ffc12bf635e5c112", ruv_optimization_table = "c7841b609b82546d"),
        ruv_result = "330ecfe26fe03dbb4a4374188c4a208ecb7e13b46ed8772d2884d547a88b28ad",
        workflow = "bc00c56fe39966c8cd7b0c8402a466de313806cede8eebd9b0891c80c917bfd7",
        value = "88e9e75faf09655c28c9ce3cf69a7af22eea5c4a50f03144cfd60886b73c91ef",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 0L, commitDIAReferenceState = 1L, saveDIADisplayTable = 0L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 1L, updateProteinFiltering = 1L, writeDIADesignTable = 1L, 
            resolveDIAReferenceQcPlot = 1L, resolveProtNormCorrelationResultFilenames = 1L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = character(0)),
    dia_normalization_refused = list(
        current = "correlation_filtered",
        history = c("initial", "protein_replicate_filtered", "ruv_corrected", "correlation_filtered"),
        head_current = "correlation_filtered",
        head_history = c("initial", "protein_replicate_filtered", "ruv_corrected", "correlation_filtered"),
        states = c(protein_replicate_filtered = "75df02d3ae2fa8651d61b084b4c12e6a356597b13115541b941510bf00806d4e", ruv_corrected = "8cd8f009aeac250af55fa7a924f415ac8dff7b74d2a105b3794f970c93da0c62", 
            correlation_filtered = "33bc203143d188ee2f6513cab6c6d54c7c95f440d43fe9879dd9d7892738e686"),
        outputs = list(protein_replicate_filtered = NULL, ruv_corrected = c(normalization = TRUE), correlation_filtered = c(correlation = TRUE)),
        products = c("dia-normalization-ruv:8c3f42b55ff6d1aa", "dia-normalization-ruv:fc952b8790c07658", "dia-pearson-pairs:f799ed9bf1c1ca2f", 
            "dia-pearson-selection:2afcec0c6ec69cfb", "dia-pearson-selection:2afcec0c6ec69cfb", "dia_normalization_pca:536cb8e35a51ac92", 
            "dia_normalization_pca:536cb8e35a51ac92", "dia_normalization_pca:536cb8e35a51ac92", "output/dia-protein-filtering-counts:67049a631f7b624a"
            ),
        provenance = "daffaf4fa5c9ee53a2a137525f906f69af010bc13f8b740d20df43efdd6644c8",
        record = "e2876809cf229c349cace36e718977408c8074db0164d41eef9600461f60b4fe",
        files = "53f7545ddb87f3c3d40d4d9ffb1abfc1145c8bd4de7e2c0c0c60ca7f59b8c9da",
        norm_state = "2fa01f5cb8a88ece0b8bb2ad0d78a4183eb363f1f73ec3edcc7d9e31ef64cb5c",
        norm_fields = c(QC_composite_figure = "71557d1c8bac9bbe", best_k = "60235a10c1ff424d", control_genes_index = "f1eb628a13bb1aeb", 
            correlation_filtered_obj = "88e9e75faf09655c", correlation_threshold = "a991209291aaafd6", correlation_vector = "f799ed9bf1c1ca2f", 
            filtering_summary_text = "efd6cfe6dd32f7fd", final_filtering_plot = "1cc1786a46386211", final_qc_plot = "0b3380d8d340ae8a", 
            normalization_complete = "21dd4c7bf548536a", normalization_input_reference = "aae61198a018d0a7", normalized_protein_obj = "3ea964fe2023dddb", 
            post_norm_filtering_plot = "1cc1786a46386211", publication_paths = "71557d1c8bac9bbe", qc_plot_paths = "28df520b992b4a4b", 
            ruv_complete = "21dd4c7bf548536a", ruv_design_result = "7738a40299c7adf3", ruv_normalized_obj = "88e9e75faf09655c", 
            ruv_optimization_result = "ffc12bf635e5c112", ruv_optimization_table = "c7841b609b82546d"),
        ruv_result = "330ecfe26fe03dbb4a4374188c4a208ecb7e13b46ed8772d2884d547a88b28ad",
        workflow = "bc00c56fe39966c8cd7b0c8402a466de313806cede8eebd9b0891c80c917bfd7",
        value = "71557d1c8bac9bbe3cbec8d00bb223a2f372279827064095447e569fbf5a760a",
        error = "RUV-III cannot estimate 50 factors from 32 control proteins observed in every sample\ni choose a smaller k or a larger control set, filter for completeness first, or run normalisation without RUV",
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 1L, commitDIAReferenceState = 0L, saveDIADisplayTable = 0L, 
            publishDIAActionOutputs = 0L, readDIAProteinProgress = 0L, updateProteinFiltering = 0L, writeDIADesignTable = 0L, 
            resolveDIAReferenceQcPlot = 0L, resolveProtNormCorrelationResultFilenames = 0L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = character(0)),
    dia_normalization_retry = list(
        current = "ruv_corrected",
        history = c("initial", "protein_replicate_filtered", "ruv_corrected"),
        head_current = "ruv_corrected",
        head_history = c("initial", "protein_replicate_filtered", "ruv_corrected"),
        states = c(protein_replicate_filtered = "75df02d3ae2fa8651d61b084b4c12e6a356597b13115541b941510bf00806d4e", ruv_corrected = "3d12874c3fe1249489fc04786ab2d401edfa09c44ac33c31a30791d8b3a5662e"
            ),
        outputs = list(protein_replicate_filtered = NULL, ruv_corrected = c(normalization = TRUE)),
        products = c("dia-normalization-ruv:8c3f42b55ff6d1aa", "dia-normalization-ruv:fc952b8790c07658", "dia-pearson-pairs:f799ed9bf1c1ca2f", 
            "dia-pearson-selection:2afcec0c6ec69cfb", "dia-pearson-selection:2afcec0c6ec69cfb", "dia_normalization_pca:536cb8e35a51ac92", 
            "dia_normalization_pca:536cb8e35a51ac92", "dia_normalization_pca:536cb8e35a51ac92", "output/dia-protein-filtering-counts:67049a631f7b624a"
            ),
        provenance = "cf2cb1b9368e9e1427a92641f9b20c18365f9d521a98719e7f11ede70ec7c178",
        record = "1d2189d3a3b54c46c248af3a10ed1671312ba3d9feb0e383debebe451640f84a",
        files = "b51063f46facf6f649e1e3449d0d4571b7071450987753c36da1808089f0dcda",
        norm_state = "d9ebf07136c073b2458efae4c53fdfdc9bbb7852ffec31d5b28bc64956bc660a",
        norm_fields = c(QC_composite_figure = "71557d1c8bac9bbe", best_k = "60235a10c1ff424d", control_genes_index = "f1eb628a13bb1aeb", 
            correlation_filtered_obj = "88e9e75faf09655c", correlation_threshold = "a991209291aaafd6", correlation_vector = "f799ed9bf1c1ca2f", 
            filtering_summary_text = "efd6cfe6dd32f7fd", final_filtering_plot = "1cc1786a46386211", final_qc_plot = "0b3380d8d340ae8a", 
            normalization_complete = "21dd4c7bf548536a", normalization_input_reference = "aae61198a018d0a7", normalized_protein_obj = "3ea964fe2023dddb", 
            post_norm_filtering_plot = "1cc1786a46386211", publication_paths = "71557d1c8bac9bbe", qc_plot_paths = "28df520b992b4a4b", 
            ruv_complete = "21dd4c7bf548536a", ruv_design_result = "7738a40299c7adf3", ruv_normalized_obj = "88e9e75faf09655c", 
            ruv_optimization_result = "ffc12bf635e5c112", ruv_optimization_table = "c7841b609b82546d"),
        ruv_result = "330ecfe26fe03dbb4a4374188c4a208ecb7e13b46ed8772d2884d547a88b28ad",
        workflow = "bc00c56fe39966c8cd7b0c8402a466de313806cede8eebd9b0891c80c917bfd7",
        value = "21dd4c7bf548536a0a6a9811519c53a3223f1a4f0357aa5382dd8a49aad258b6",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 1L, commitDIAReferenceState = 1L, saveDIADisplayTable = 1L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 1L, updateProteinFiltering = 1L, writeDIADesignTable = 1L, 
            resolveDIAReferenceQcPlot = 0L, resolveProtNormCorrelationResultFilenames = 0L, generateProtNormCompositeQcFigure = 1L, 
            finalizeProtNormWorkflowState = 1L),
        callbacks = c("post:32d9093cb75d", "ruv:369f503e08bb")),
    limpa_covariates_pass_through = list(
        current = "peptide_count_filtered",
        history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered"),
        head_current = "peptide_count_filtered",
        head_history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered"),
        states = c(protein_dpc_quant = "7f774966f9b8ffacf475ba7891ccace8317c4899b631964940b5191c9f6f28a0", protein_normalised = "bf54acc5aaa0c3c60b59a8158d607c8425ed3e843592c3922af401d1a059c1dc", 
            peptide_count_filtered = "9f730430388d1f7e8abe6b44796c9807b6328c92196e7bd1996023fb9642eaba"),
        outputs = list(protein_dpc_quant = NULL, protein_normalised = NULL, peptide_count_filtered = NULL),
        products = c("output/dia-protein-filtering-counts:67049a631f7b624a", "output/dia-protein-qc-output:1f3642b2b42d7210", 
            "output/dia-protein-qc-output:6883101007be978c"),
        provenance = "b735d98157cc15fc39d183d25e744262d612b0f19d994ce5b073da963f5b60be",
        record = "6d3d46d9c054af2bb3b2f07469d89981e294f90d4f84a5d713938372b89e86d2",
        files = "8ab794fecc83e91d92f2fee89cd8fdc808bd44a3e8c693472e90be9cbf830156",
        norm_state = "85e051deb5857a7f6aa2be4d4495cf018551e8efc690b29e821afb4268e4755d",
        norm_fields = c(best_k = "3fe0774c75a5f7ec", control_genes_index = "3fe0774c75a5f7ec", filtering_summary_text = "214c4b3f57481a18", 
            normalization_complete = "21dd4c7bf548536a", normalization_input_reference = "960c976c397095b0", normalized_protein_obj = "960c976c397095b0", 
            ruv_normalized_obj = "960c976c397095b0", ruv_optimization_result = "71557d1c8bac9bbe"),
        ruv_result = "71557d1c8bac9bbe3cbec8d00bb223a2f372279827064095447e569fbf5a760a",
        workflow = "31f37cefd94f75f4f1e164b03125e1825178d30df82fc99a89aa16b7ba947e3a",
        value = "21dd4c7bf548536a0a6a9811519c53a3223f1a4f0357aa5382dd8a49aad258b6",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 0L, commitDIAReferenceState = 0L, saveDIADisplayTable = 0L, 
            publishDIAActionOutputs = 0L, readDIAProteinProgress = 0L, updateProteinFiltering = 0L, writeDIADesignTable = 0L, 
            resolveDIAReferenceQcPlot = 0L, resolveProtNormCorrelationResultFilenames = 0L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = "post:09d6f2e44b60"),
    limpa_covariates_correlation = list(
        current = "correlation_filtered",
        history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered"
            ),
        head_current = "correlation_filtered",
        head_history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered"
            ),
        states = c(protein_dpc_quant = "7f774966f9b8ffacf475ba7891ccace8317c4899b631964940b5191c9f6f28a0", protein_normalised = "bf54acc5aaa0c3c60b59a8158d607c8425ed3e843592c3922af401d1a059c1dc", 
            peptide_count_filtered = "9f730430388d1f7e8abe6b44796c9807b6328c92196e7bd1996023fb9642eaba", correlation_filtered = "e75186467e391762a2ee73bfed566b4405992a3cb1a5b223e5b0be610745ad87"
            ),
        outputs = list(protein_dpc_quant = NULL, protein_normalised = NULL, peptide_count_filtered = NULL, correlation_filtered = c(correlation = TRUE)),
        products = c("dia-pearson-pairs:395f760e43d30337", "dia-pearson-selection:fbc056253acf7cde", "dia_normalization_pca:359508e88e75c5f5", 
            "output/dia-protein-filtering-counts:67049a631f7b624a", "output/dia-protein-qc-output:1f3642b2b42d7210", 
            "output/dia-protein-qc-output:6883101007be978c"),
        provenance = "9201164d5d72b3fe7f7ee72607a2e03edc64d9eb2a7d6c94b87505b9bd14cc62",
        record = "181955afdf5b3fc2465446465437e447f422ace7d0f85293e0d5a1e0fb446ff3",
        files = "fe6b0c95b1e900d4a3b3f58922f002a0885c6e0a9da17ae7dca1f9b0b6679d8f",
        norm_state = "81be6174aff4cbff21a995d9d312510260f360985bd371044f5ff1c101574d93",
        norm_fields = c(best_k = "3fe0774c75a5f7ec", control_genes_index = "3fe0774c75a5f7ec", correlation_filtered_obj = "960c976c397095b0", 
            correlation_threshold = "acf06dd9ce0cc864", correlation_vector = "395f760e43d30337", filtering_summary_text = "214c4b3f57481a18", 
            final_filtering_plot = "1cc1786a46386211", final_qc_plot = "1117845348765162", normalization_complete = "21dd4c7bf548536a", 
            normalization_input_reference = "960c976c397095b0", normalized_protein_obj = "960c976c397095b0", ruv_normalized_obj = "960c976c397095b0", 
            ruv_optimization_result = "71557d1c8bac9bbe"),
        ruv_result = "71557d1c8bac9bbe3cbec8d00bb223a2f372279827064095447e569fbf5a760a",
        workflow = "31f37cefd94f75f4f1e164b03125e1825178d30df82fc99a89aa16b7ba947e3a",
        value = "960c976c397095b0bf12e14905af0ecf9f4d8f18dae66ff8183fbc7fdd0651ca",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 2L, commitDIAReferenceState = 1L, saveDIADisplayTable = 0L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 1L, updateProteinFiltering = 1L, writeDIADesignTable = 1L, 
            resolveDIAReferenceQcPlot = 1L, resolveProtNormCorrelationResultFilenames = 1L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = character(0)),
    limpa_covariates_ruv = list(
        current = "ruv_covariates",
        history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered", 
            "ruv_covariates"),
        head_current = "ruv_covariates",
        head_history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered", 
            "ruv_covariates"),
        states = c(protein_dpc_quant = "7f774966f9b8ffacf475ba7891ccace8317c4899b631964940b5191c9f6f28a0", protein_normalised = "bf54acc5aaa0c3c60b59a8158d607c8425ed3e843592c3922af401d1a059c1dc", 
            peptide_count_filtered = "9f730430388d1f7e8abe6b44796c9807b6328c92196e7bd1996023fb9642eaba", correlation_filtered = "e75186467e391762a2ee73bfed566b4405992a3cb1a5b223e5b0be610745ad87", 
            ruv_covariates = "9bf16ad10a68800f6516a2e32ce92fa896f103c65163a1940450b06a4e3aef2e"),
        outputs = list(protein_dpc_quant = NULL, protein_normalised = NULL, peptide_count_filtered = NULL, correlation_filtered = c(correlation = TRUE), 
                ruv_covariates = c("ruv-covariates" = TRUE)),
        products = c("dia-pearson-pairs:395f760e43d30337", "dia-pearson-selection:fbc056253acf7cde", "dia-ruv-covariates:72bbdf43a8627fbd", 
            "dia_normalization_pca:359508e88e75c5f5", "output/dia-protein-filtering-counts:67049a631f7b624a", "output/dia-protein-qc-output:1f3642b2b42d7210", 
            "output/dia-protein-qc-output:6883101007be978c"),
        provenance = "6e837d3f32936d322b3dd4ad1c760ed4787fe604d95a9756e548c62de8cf673e",
        record = "c17e2e54cb3e8c297bf339be2953f61e96cd285782d860d98a1532971f309ab4",
        files = "35acb94d26273f7c3e8398892b27b25675aefe52c35c6d0e4008b4829e3fe514",
        norm_state = "7b1e1aa58f0d468ae0529ef6d12d8feef363e9528106ead79e201ea5cb01fd03",
        norm_fields = c(best_k = "a7b8541c0f557ee0", control_genes_index = "1c497b478576b300", correlation_filtered_obj = "bf340ee5648557ff", 
            correlation_threshold = "acf06dd9ce0cc864", correlation_vector = "395f760e43d30337", filtering_summary_text = "214c4b3f57481a18", 
            final_filtering_plot = "1cc1786a46386211", final_qc_plot = "1117845348765162", normalization_complete = "21dd4c7bf548536a", 
            normalization_input_reference = "960c976c397095b0", normalized_protein_obj = "960c976c397095b0", publication_paths = "71557d1c8bac9bbe", 
            ruv_covariates_complete = "21dd4c7bf548536a", ruv_covariates_input_reference = "960c976c397095b0", ruv_design_result = "7738a40299c7adf3", 
            ruv_normalized_obj = "bf340ee5648557ff", ruv_optimization_result = "6c385ab56cdf1a34", ruv_optimization_table = "bebd4fabf233ec61"
            ),
        ruv_result = "92e59f147817e7a1fca6794959da5e8de0835a28f40476469271b45b4b7c36b2",
        workflow = "03f43b8909e6a09cd8c73ab5edc28936d47f2e7e7fefcf2012725fd4b99136e6",
        value = "bf340ee5648557ff4b208a240234f62267c2008801b27eb845543d0b58940677",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 1L, commitDIAReferenceState = 1L, saveDIADisplayTable = 1L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 0L, updateProteinFiltering = 0L, writeDIADesignTable = 2L, 
            resolveDIAReferenceQcPlot = 0L, resolveProtNormCorrelationResultFilenames = 0L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = "ruv:4a2a4f15dd7c"),
    limpa_covariates_ruv_repeat = list(
        current = "ruv_covariates",
        history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered", 
            "ruv_covariates"),
        head_current = "ruv_covariates",
        head_history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered", 
            "ruv_covariates"),
        states = c(protein_dpc_quant = "7f774966f9b8ffacf475ba7891ccace8317c4899b631964940b5191c9f6f28a0", protein_normalised = "bf54acc5aaa0c3c60b59a8158d607c8425ed3e843592c3922af401d1a059c1dc", 
            peptide_count_filtered = "9f730430388d1f7e8abe6b44796c9807b6328c92196e7bd1996023fb9642eaba", correlation_filtered = "e75186467e391762a2ee73bfed566b4405992a3cb1a5b223e5b0be610745ad87", 
            ruv_covariates = "9bf16ad10a68800f6516a2e32ce92fa896f103c65163a1940450b06a4e3aef2e"),
        outputs = list(protein_dpc_quant = NULL, protein_normalised = NULL, peptide_count_filtered = NULL, correlation_filtered = c(correlation = TRUE), 
                ruv_covariates = c("ruv-covariates" = TRUE)),
        products = c("dia-pearson-pairs:395f760e43d30337", "dia-pearson-selection:fbc056253acf7cde", "dia-ruv-covariates:72bbdf43a8627fbd", 
            "dia_normalization_pca:359508e88e75c5f5", "output/dia-protein-filtering-counts:67049a631f7b624a", "output/dia-protein-qc-output:1f3642b2b42d7210", 
            "output/dia-protein-qc-output:6883101007be978c"),
        provenance = "6e837d3f32936d322b3dd4ad1c760ed4787fe604d95a9756e548c62de8cf673e",
        record = "c17e2e54cb3e8c297bf339be2953f61e96cd285782d860d98a1532971f309ab4",
        files = "35acb94d26273f7c3e8398892b27b25675aefe52c35c6d0e4008b4829e3fe514",
        norm_state = "7b1e1aa58f0d468ae0529ef6d12d8feef363e9528106ead79e201ea5cb01fd03",
        norm_fields = c(best_k = "a7b8541c0f557ee0", control_genes_index = "1c497b478576b300", correlation_filtered_obj = "bf340ee5648557ff", 
            correlation_threshold = "acf06dd9ce0cc864", correlation_vector = "395f760e43d30337", filtering_summary_text = "214c4b3f57481a18", 
            final_filtering_plot = "1cc1786a46386211", final_qc_plot = "1117845348765162", normalization_complete = "21dd4c7bf548536a", 
            normalization_input_reference = "960c976c397095b0", normalized_protein_obj = "960c976c397095b0", publication_paths = "71557d1c8bac9bbe", 
            ruv_covariates_complete = "21dd4c7bf548536a", ruv_covariates_input_reference = "960c976c397095b0", ruv_design_result = "7738a40299c7adf3", 
            ruv_normalized_obj = "bf340ee5648557ff", ruv_optimization_result = "6c385ab56cdf1a34", ruv_optimization_table = "bebd4fabf233ec61"
            ),
        ruv_result = "92e59f147817e7a1fca6794959da5e8de0835a28f40476469271b45b4b7c36b2",
        workflow = "03f43b8909e6a09cd8c73ab5edc28936d47f2e7e7fefcf2012725fd4b99136e6",
        value = "bf340ee5648557ff4b208a240234f62267c2008801b27eb845543d0b58940677",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 1L, commitDIAReferenceState = 0L, saveDIADisplayTable = 1L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 0L, updateProteinFiltering = 0L, writeDIADesignTable = 0L, 
            resolveDIAReferenceQcPlot = 0L, resolveProtNormCorrelationResultFilenames = 0L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = character(0)),
    limpa_correction_pass_through = list(
        current = "peptide_count_filtered",
        history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered"),
        head_current = "peptide_count_filtered",
        head_history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered"),
        states = c(protein_dpc_quant = "7f774966f9b8ffacf475ba7891ccace8317c4899b631964940b5191c9f6f28a0", protein_normalised = "bf54acc5aaa0c3c60b59a8158d607c8425ed3e843592c3922af401d1a059c1dc", 
            peptide_count_filtered = "9f730430388d1f7e8abe6b44796c9807b6328c92196e7bd1996023fb9642eaba"),
        outputs = list(protein_dpc_quant = NULL, protein_normalised = NULL, peptide_count_filtered = NULL),
        products = c("output/dia-protein-filtering-counts:67049a631f7b624a", "output/dia-protein-qc-output:1f3642b2b42d7210", 
            "output/dia-protein-qc-output:6883101007be978c"),
        provenance = "b735d98157cc15fc39d183d25e744262d612b0f19d994ce5b073da963f5b60be",
        record = "6d3d46d9c054af2bb3b2f07469d89981e294f90d4f84a5d713938372b89e86d2",
        files = "8ab794fecc83e91d92f2fee89cd8fdc808bd44a3e8c693472e90be9cbf830156",
        norm_state = "85e051deb5857a7f6aa2be4d4495cf018551e8efc690b29e821afb4268e4755d",
        norm_fields = c(best_k = "3fe0774c75a5f7ec", control_genes_index = "3fe0774c75a5f7ec", filtering_summary_text = "214c4b3f57481a18", 
            normalization_complete = "21dd4c7bf548536a", normalization_input_reference = "960c976c397095b0", normalized_protein_obj = "960c976c397095b0", 
            ruv_normalized_obj = "960c976c397095b0", ruv_optimization_result = "71557d1c8bac9bbe"),
        ruv_result = "71557d1c8bac9bbe3cbec8d00bb223a2f372279827064095447e569fbf5a760a",
        workflow = "31f37cefd94f75f4f1e164b03125e1825178d30df82fc99a89aa16b7ba947e3a",
        value = "21dd4c7bf548536a0a6a9811519c53a3223f1a4f0357aa5382dd8a49aad258b6",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 0L, commitDIAReferenceState = 0L, saveDIADisplayTable = 0L, 
            publishDIAActionOutputs = 0L, readDIAProteinProgress = 0L, updateProteinFiltering = 0L, writeDIADesignTable = 0L, 
            resolveDIAReferenceQcPlot = 0L, resolveProtNormCorrelationResultFilenames = 0L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = "post:09d6f2e44b60"),
    limpa_correction_correlation = list(
        current = "correlation_filtered",
        history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered"
            ),
        head_current = "correlation_filtered",
        head_history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered"
            ),
        states = c(protein_dpc_quant = "7f774966f9b8ffacf475ba7891ccace8317c4899b631964940b5191c9f6f28a0", protein_normalised = "bf54acc5aaa0c3c60b59a8158d607c8425ed3e843592c3922af401d1a059c1dc", 
            peptide_count_filtered = "9f730430388d1f7e8abe6b44796c9807b6328c92196e7bd1996023fb9642eaba", correlation_filtered = "e75186467e391762a2ee73bfed566b4405992a3cb1a5b223e5b0be610745ad87"
            ),
        outputs = list(protein_dpc_quant = NULL, protein_normalised = NULL, peptide_count_filtered = NULL, correlation_filtered = c(correlation = TRUE)),
        products = c("dia-pearson-pairs:395f760e43d30337", "dia-pearson-selection:fbc056253acf7cde", "dia_normalization_pca:359508e88e75c5f5", 
            "output/dia-protein-filtering-counts:67049a631f7b624a", "output/dia-protein-qc-output:1f3642b2b42d7210", 
            "output/dia-protein-qc-output:6883101007be978c"),
        provenance = "9201164d5d72b3fe7f7ee72607a2e03edc64d9eb2a7d6c94b87505b9bd14cc62",
        record = "181955afdf5b3fc2465446465437e447f422ace7d0f85293e0d5a1e0fb446ff3",
        files = "fe6b0c95b1e900d4a3b3f58922f002a0885c6e0a9da17ae7dca1f9b0b6679d8f",
        norm_state = "81be6174aff4cbff21a995d9d312510260f360985bd371044f5ff1c101574d93",
        norm_fields = c(best_k = "3fe0774c75a5f7ec", control_genes_index = "3fe0774c75a5f7ec", correlation_filtered_obj = "960c976c397095b0", 
            correlation_threshold = "acf06dd9ce0cc864", correlation_vector = "395f760e43d30337", filtering_summary_text = "214c4b3f57481a18", 
            final_filtering_plot = "1cc1786a46386211", final_qc_plot = "1117845348765162", normalization_complete = "21dd4c7bf548536a", 
            normalization_input_reference = "960c976c397095b0", normalized_protein_obj = "960c976c397095b0", ruv_normalized_obj = "960c976c397095b0", 
            ruv_optimization_result = "71557d1c8bac9bbe"),
        ruv_result = "71557d1c8bac9bbe3cbec8d00bb223a2f372279827064095447e569fbf5a760a",
        workflow = "31f37cefd94f75f4f1e164b03125e1825178d30df82fc99a89aa16b7ba947e3a",
        value = "960c976c397095b0bf12e14905af0ecf9f4d8f18dae66ff8183fbc7fdd0651ca",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 2L, commitDIAReferenceState = 1L, saveDIADisplayTable = 0L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 1L, updateProteinFiltering = 1L, writeDIADesignTable = 1L, 
            resolveDIAReferenceQcPlot = 1L, resolveProtNormCorrelationResultFilenames = 1L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = character(0)),
    limpa_correction_ruv = list(
        current = "ruv_corrected",
        history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered", 
            "ruv_corrected"),
        head_current = "ruv_corrected",
        head_history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered", 
            "ruv_corrected"),
        states = c(protein_dpc_quant = "7f774966f9b8ffacf475ba7891ccace8317c4899b631964940b5191c9f6f28a0", protein_normalised = "bf54acc5aaa0c3c60b59a8158d607c8425ed3e843592c3922af401d1a059c1dc", 
            peptide_count_filtered = "9f730430388d1f7e8abe6b44796c9807b6328c92196e7bd1996023fb9642eaba", correlation_filtered = "e75186467e391762a2ee73bfed566b4405992a3cb1a5b223e5b0be610745ad87", 
            ruv_corrected = "dd0fe8235f6c4c64870c7e0d8f66d8e9baf6846f7e959312378813021b6af983"),
        outputs = list(protein_dpc_quant = NULL, protein_normalised = NULL, peptide_count_filtered = NULL, correlation_filtered = c(correlation = TRUE), 
                ruv_corrected = c("ruv-covariates" = TRUE)),
        products = c("dia-pearson-pairs:395f760e43d30337", "dia-pearson-selection:fbc056253acf7cde", "dia-ruv-covariates:fb755bc1316dbf70", 
            "dia_normalization_pca:359508e88e75c5f5", "output/dia-protein-filtering-counts:67049a631f7b624a", "output/dia-protein-qc-output:1f3642b2b42d7210", 
            "output/dia-protein-qc-output:6883101007be978c"),
        provenance = "835c1768cd7a38f8c071d32316a61c2b513c62bcb83862af160830e4b52d8f84",
        record = "0652d9da5c515292078296ba1705e4dbea65d0e25b31bbf01391129fc8081805",
        files = "35acb94d26273f7c3e8398892b27b25675aefe52c35c6d0e4008b4829e3fe514",
        norm_state = "173036de0666333fab4e4f304e62a9d7d3a20a074481cf6086ced1d803002484",
        norm_fields = c(best_k = "a7b8541c0f557ee0", control_genes_index = "1c497b478576b300", correlation_filtered_obj = "f4802c60a4990536", 
            correlation_threshold = "acf06dd9ce0cc864", correlation_vector = "395f760e43d30337", filtering_summary_text = "214c4b3f57481a18", 
            final_filtering_plot = "1cc1786a46386211", final_qc_plot = "1117845348765162", normalization_complete = "21dd4c7bf548536a", 
            normalization_input_reference = "960c976c397095b0", normalized_protein_obj = "960c976c397095b0", publication_paths = "71557d1c8bac9bbe", 
            ruv_covariates_complete = "21dd4c7bf548536a", ruv_covariates_input_reference = "960c976c397095b0", ruv_design_result = "89c275930a5ca01c", 
            ruv_normalized_obj = "f4802c60a4990536", ruv_optimization_result = "fc48d75d402cbaa3", ruv_optimization_table = "bebd4fabf233ec61"
            ),
        ruv_result = "3513470f89326f81bacb03dbacf0942b02e47e5c6ed0e0fbe251382cbccce302",
        workflow = "178cd0c1a1bd7936ef2e1c397f450f370bccb15b726fe515f4bd1ff8a877a065",
        value = "f4802c60a4990536130dbefe116d8afe44ccdf820a12381319744e6eb3318b5d",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 1L, commitDIAReferenceState = 1L, saveDIADisplayTable = 1L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 0L, updateProteinFiltering = 0L, writeDIADesignTable = 2L, 
            resolveDIAReferenceQcPlot = 0L, resolveProtNormCorrelationResultFilenames = 0L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = "ruv:4a2a4f15dd7c"),
    limpa_correction_ruv_repeat = list(
        current = "ruv_corrected",
        history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered", 
            "ruv_corrected"),
        head_current = "ruv_corrected",
        head_history = c("initial", "protein_dpc_quant", "protein_normalised", "peptide_count_filtered", "correlation_filtered", 
            "ruv_corrected"),
        states = c(protein_dpc_quant = "7f774966f9b8ffacf475ba7891ccace8317c4899b631964940b5191c9f6f28a0", protein_normalised = "bf54acc5aaa0c3c60b59a8158d607c8425ed3e843592c3922af401d1a059c1dc", 
            peptide_count_filtered = "9f730430388d1f7e8abe6b44796c9807b6328c92196e7bd1996023fb9642eaba", correlation_filtered = "e75186467e391762a2ee73bfed566b4405992a3cb1a5b223e5b0be610745ad87", 
            ruv_corrected = "dd0fe8235f6c4c64870c7e0d8f66d8e9baf6846f7e959312378813021b6af983"),
        outputs = list(protein_dpc_quant = NULL, protein_normalised = NULL, peptide_count_filtered = NULL, correlation_filtered = c(correlation = TRUE), 
                ruv_corrected = c("ruv-covariates" = TRUE)),
        products = c("dia-pearson-pairs:395f760e43d30337", "dia-pearson-selection:fbc056253acf7cde", "dia-ruv-covariates:fb755bc1316dbf70", 
            "dia_normalization_pca:359508e88e75c5f5", "output/dia-protein-filtering-counts:67049a631f7b624a", "output/dia-protein-qc-output:1f3642b2b42d7210", 
            "output/dia-protein-qc-output:6883101007be978c"),
        provenance = "835c1768cd7a38f8c071d32316a61c2b513c62bcb83862af160830e4b52d8f84",
        record = "0652d9da5c515292078296ba1705e4dbea65d0e25b31bbf01391129fc8081805",
        files = "35acb94d26273f7c3e8398892b27b25675aefe52c35c6d0e4008b4829e3fe514",
        norm_state = "173036de0666333fab4e4f304e62a9d7d3a20a074481cf6086ced1d803002484",
        norm_fields = c(best_k = "a7b8541c0f557ee0", control_genes_index = "1c497b478576b300", correlation_filtered_obj = "f4802c60a4990536", 
            correlation_threshold = "acf06dd9ce0cc864", correlation_vector = "395f760e43d30337", filtering_summary_text = "214c4b3f57481a18", 
            final_filtering_plot = "1cc1786a46386211", final_qc_plot = "1117845348765162", normalization_complete = "21dd4c7bf548536a", 
            normalization_input_reference = "960c976c397095b0", normalized_protein_obj = "960c976c397095b0", publication_paths = "71557d1c8bac9bbe", 
            ruv_covariates_complete = "21dd4c7bf548536a", ruv_covariates_input_reference = "960c976c397095b0", ruv_design_result = "89c275930a5ca01c", 
            ruv_normalized_obj = "f4802c60a4990536", ruv_optimization_result = "fc48d75d402cbaa3", ruv_optimization_table = "bebd4fabf233ec61"
            ),
        ruv_result = "3513470f89326f81bacb03dbacf0942b02e47e5c6ed0e0fbe251382cbccce302",
        workflow = "178cd0c1a1bd7936ef2e1c397f450f370bccb15b726fe515f4bd1ff8a877a065",
        value = "f4802c60a4990536130dbefe116d8afe44ccdf820a12381319744e6eb3318b5d",
        error = NA_character_,
        calls = c(assertDIAExportReady = 1L, runSavedOperation = 1L, commitDIAReferenceState = 0L, saveDIADisplayTable = 1L, 
            publishDIAActionOutputs = 1L, readDIAProteinProgress = 0L, updateProteinFiltering = 0L, writeDIADesignTable = 0L, 
            resolveDIAReferenceQcPlot = 0L, resolveProtNormCorrelationResultFilenames = 0L, generateProtNormCompositeQcFigure = 0L, 
            finalizeProtNormWorkflowState = 0L),
        callbacks = character(0))
)

test_that("KIT-111 W1 (a): the DIA normalisation and correlation clicks give the recorded states, products, provenance, files and display", {
    fixture <- protNormCoreOwner()
    clicks <- protNormW1Clicks(fixture)
    protNormW1Expect("dia_normalization_skip", clicks$normalization("skip"))
    # The same click again: the saved product is reused and nothing is committed.
    protNormW1Expect("dia_normalization_skip_repeat", clicks$normalization("skip"))
    protNormW1Expect("dia_normalization_manual", clicks$normalization("manual"))
    protNormW1Expect("dia_correlation_apply", clicks$correlation(0.5))
    # Re-applied at another threshold: the source is the normalisation's final, not the head.
    protNormW1Expect("dia_correlation_reapply", clicks$correlation(0.7))
    protNormW1Expect("dia_correlation_skip", clicks$correlation(0, skipped = TRUE))
    # A refusal (manual k above what the data allow), then a valid run on the same owner.
    protNormW1Expect("dia_normalization_refused", clicks$normalization("manual", ruv_k = 50))
    protNormW1Expect("dia_normalization_retry", clicks$normalization("manual"))
})

test_that("KIT-111 W1 (a): the DIA_LIMPA pass-through, correlation and RUV covariates in both modes give the recorded values", {
    skip_if_not_installed("limpa")
    skip_if_not_installed("mixOmics")
    for (mode in c("covariates", "correction")) {
        fixture <- protNormW1LimpaOwner()
        clicks <- protNormW1Clicks(fixture)
        protNormW1Expect(paste0("limpa_", mode, "_pass_through"), clicks$pass_through())
        protNormW1Expect(paste0("limpa_", mode, "_correlation"), clicks$correlation(0.5))
        protNormW1Expect(paste0("limpa_", mode, "_ruv"), clicks$ruv_covariates(mode))
        # The same click again. GUI audit P-35 (F111-02): its source is the step's recorded input (the correlation
        # result), not the committed RUV state, so the saved product is reused and nothing is committed (re-frozen).
        protNormW1Expect(paste0("limpa_", mode, "_ruv_repeat"), clicks$ruv_covariates(mode))
    }
})

# ------------------------------------------------------------------------------------------------
# KIT-111 W2: the split runners on the managed worker, at core level. Each W1 (a) click runs here as the managed tab
# runs it: the gate and the request in the controller, the declaration through the worker's entry point
# (`workflowWorkerMain`) on the request's named input, the controller's acceptance and completion, then the
# publication half on the delivered product. The DIA_LIMPA pass-through and the skipped correlation stay in process on
# both paths. The captures must equal W1 (a)'s frozen values; the halves' call counts differ by design (the worker runs
# the compute half and the completion commits) and are not compared.
# ------------------------------------------------------------------------------------------------

#' The managed normalisation click: the gate and the request in the controller, the worker, the publication half.
protNormW2Normalization <- function(fixture, dispatch, norm, settings, post_qc, ruv_qc) {
    manager <- fixture$manager
    request <- withDIAStateScope(manager, function() {
        assertDIAExportReady(manager, allow_action = "normalization")
        diaNormalizationRequest(manager, settings, norm, "group")
    })
    # KIT-257 (AUDIT-KIT-257-impl I03): as dispatchProtNormNormalization's actions start (where the function exists).
    if (exists("removeProtNormOwnFiles", mode = "function")) removeProtNormOwnFiles(fixture$paths, "normalization")
    state <- if (identical(settings$ruv_mode, "skip")) "normalized" else "ruv_corrected"
    result <- dispatch("normalization-ruv", request$parameters, request$source, state)
    withDIAStateScope(manager, function() publishDIAReferenceNormalization(manager, settings, result[c("value", "reference")],
        fixture$workflow, norm, fixture$paths, "proteomics", "core", post_qc, ruv_qc))
}

#' The managed correlation click: the pairs, then the selection on them, each on the normalisation's final.
protNormW2Correlation <- function(fixture, dispatch, norm, threshold, aesthetics) {
    manager <- fixture$manager
    source <- withDIAStateScope(manager, function() {
        assertDIAExportReady(manager, allow_action = "correlation")
        source <- diaCorrelationSource(manager, norm)
        # KIT-257 (AUDIT-KIT-257-impl I03): as dispatchProtNormCorrelation's first action (where the function exists).
        if (exists("removeProtNormOwnFiles", mode = "function")) removeProtNormOwnFiles(fixture$paths, "correlation")
        readDIAStateMetadata(manager, source)
        source
    })
    pairs <- dispatch("pearson-pairs", diaPearsonPairsParameters("group"), source)
    selection <- dispatch("pearson-selection", list(pairs = pairs$reference$entity_id, threshold = threshold), source,
        "correlation_filtered")
    withDIAStateScope(manager, function() publishDIAReferenceCorrelation(manager, list(pairs = pairs$reference,
        final = selection$value), fixture$workflow, norm, fixture$paths, threshold, FALSE, "proteomics", "core", aesthetics))
}

#' The managed RUV covariates click (DIA_LIMPA).
protNormW2RuvCovariates <- function(fixture, dispatch, norm, mode, ruv_qc) {
    manager <- fixture$manager
    request <- withDIAStateScope(manager, function() {
        assertDIAExportReady(manager, allow_action = "ruv-covariates")
        list(source = diaRuvCovariatesSource(manager, norm),
            parameters = resolveDIARuvCovariatesParameters(fixture$workflow$config_list, "group", mode))
    })
    result <- dispatch("protein_ruv_covariates", request$parameters, request$source,
        if (identical(mode, "correction")) "ruv_corrected" else "ruv_covariates")
    withDIAStateScope(manager, function() publishDIAReferenceRuvCovariates(manager, list(ruv_mode = mode,
        color_variable = "group", shape_variable = NULL), result[c("value", "reference")], fixture$workflow, norm,
        fixture$paths, ruv_qc))
}

#' The tab's clicks on one owner through the worker, each captured as protNormW1Capture describes. The dispatch
#' context names the state with a placeholder config and description, which the handler's commit description replaces.
#' `results()` lists each worker value (its operation, size, names, commit description and input).
protNormW2Clicks <- function(fixture) {
    norm <- new.env(parent = emptyenv())
    seen <- character()
    results <- list()
    manager <- fixture$manager
    controller <- omicsWorkerController(list(owner = manager))
    callback <- function(kind) function(reference) {
        seen <<- c(seen, paste0(kind, ":", substr(protNormW1Sha(protNormW1State(manager, reference)), 1L, 12L)))
        invisible(NULL)
    }
    capture <- function(run) {
        out <- protNormW1Capture(fixture, norm, run, seen)
        seen <<- character()
        out
    }
    dispatch <- function(operation, parameters, input, state_name = NULL) {
        context <- if (!is.null(state_name)) list(state_name = state_name, config = list(), description = "dispatch")
        out <- protNormW2Dispatch(fixture, controller, operation, parameters, input, context)
        results[[length(results) + 1L]] <<- list(operation = operation, bytes = as.numeric(object.size(out$result)),
            names = names(out$result), commit = out$result$commit, input = input$entity_id)
        out
    }
    aesthetics <- function() list(color_var = "group", shape_var = NULL)
    list(norm = norm, results = function() results,
        normalization = function(mode, ...) {
            settings <- utils::modifyList(protNormCoreSettings(mode), list(...))
            capture(protNormW1Run(protNormW2Normalization(fixture, dispatch, norm, settings, callback("post"), callback("ruv"))))
        },
        correlation = function(threshold, skipped = FALSE) {
            capture(protNormW1Run(if (skipped) runDIAReferenceCorrelation(fixture$workflow, norm, fixture$paths, threshold,
                TRUE, "proteomics", "core", function() NULL, aesthetics) else
                protNormW2Correlation(fixture, dispatch, norm, threshold, aesthetics)))
        },
        pass_through = function() {
            capture(protNormW1Run(runDIAReferenceLimpaNormalisationPassThrough(protNormCoreSettings("covariates"),
                fixture$workflow, norm, callback("post"))))
        },
        ruv_covariates = function(mode) capture(protNormW1Run(protNormW2RuvCovariates(fixture, dispatch, norm, mode, callback("ruv")))))
}

#' Compare one managed case with W1 (a)'s frozen in-process value, every field but the halves' call counts.
protNormW2Expect <- function(case, capture) {
    frozen <- protNormW1Frozen()[[case]]
    expect_false(is.null(frozen), info = case)
    for (field in setdiff(union(names(frozen), names(capture)), "calls")) {
        expect_identical(capture[[field]], frozen[[field]], info = paste("worker", case, field))
    }
}

protNormW2Mocks <- function(env = parent.frame()) {
    testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        finishWorkflowExecutionJob = function(owner, status) { owner$job <- NULL; list(status = status) },
        .package = "MultiScholaR", .env = env)
}

test_that("KIT-111 W2 (W1 (b)): the DIA normalisation and correlation clicks through the worker give W1 (a)'s values", {
    skip_if_not(workflowOwnerCapable())
    protNormW2Mocks()
    fixture <- protNormCoreOwner()
    clicks <- protNormW2Clicks(fixture)
    protNormW2Expect("dia_normalization_skip", clicks$normalization("skip"))
    # A repeated click: the worker's hit carries a NULL commit description and the completion commits nothing.
    protNormW2Expect("dia_normalization_skip_repeat", clicks$normalization("skip"))
    protNormW2Expect("dia_normalization_manual", clicks$normalization("manual"))
    protNormW2Expect("dia_correlation_apply", clicks$correlation(0.5))
    # R6: the pairs' provenance stays pending until the selection commits, and is recorded before it.
    provenance <- withDIAStateScope(fixture$manager, function() fixture$manager$.context$snapshot$step_provenance$correlation_filtered)
    expect_identical(provenance$operation, "pearson-selection")
    expect_identical(lapply(provenance$preceded_by, `[[`, "operation"), list("pearson-pairs"))
    expect_identical(provenance$preceded_by[[1L]]$values, list(group = "group", tech_rep_remove_regex = "pool"))
    # The re-run names its source (the normalisation's final), which is not the head.
    protNormW2Expect("dia_correlation_reapply", clicks$correlation(0.7))
    protNormW2Expect("dia_correlation_skip", clicks$correlation(0, skipped = TRUE))
    protNormW2Expect("dia_normalization_refused", clicks$normalization("manual", ruv_k = 50))
    protNormW2Expect("dia_normalization_retry", clicks$normalization("manual"))
    results <- clicks$results()
    expect_identical(vapply(results, `[[`, "", "operation"), c("normalization-ruv", "normalization-ruv", "normalization-ruv",
        "pearson-pairs", "pearson-selection", "pearson-pairs", "pearson-selection", "normalization-ruv"))
    expect_null(results[[2L]]$commit)
    expect_true("commit" %in% results[[2L]]$names)
    expect_identical(results[[1L]]$commit$description, "Post-normalization complete: RUV-III skipped by user")
    # The reapply's input is the normalisation's final, as the first apply's was; neither is the head.
    expect_identical(results[[6L]]$input, results[[4L]]$input)
    # R4: the values cross the boundary as references and the commit description.
    expect_true(all(vapply(results, `[[`, 0, "bytes") < 8388608))
})

test_that("KIT-111 W2 (W1 (b)): the DIA_LIMPA correlation and RUV covariates through the worker give W1 (a)'s values", {
    skip_if_not(workflowOwnerCapable())
    skip_if_not_installed("limpa")
    skip_if_not_installed("mixOmics")
    protNormW2Mocks()
    for (mode in c("covariates", "correction")) {
        fixture <- protNormW1LimpaOwner()
        clicks <- protNormW2Clicks(fixture)
        protNormW2Expect(paste0("limpa_", mode, "_pass_through"), clicks$pass_through())
        protNormW2Expect(paste0("limpa_", mode, "_correlation"), clicks$correlation(0.5))
        protNormW2Expect(paste0("limpa_", mode, "_ruv"), clicks$ruv_covariates(mode))
        # GUI audit P-35 (F111-02), on both paths: the repeat's source is the step's recorded input, a hit that commits nothing.
        protNormW2Expect(paste0("limpa_", mode, "_ruv_repeat"), clicks$ruv_covariates(mode))
        covariates <- Filter(function(result) identical(result$operation, "protein_ruv_covariates"), clicks$results())
        expect_length(covariates, 2L)
        expect_identical(covariates[[2L]]$input, covariates[[1L]]$input, info = mode)
        expect_null(covariates[[2L]]$commit, info = mode)
        # R4, on the covariates case: under the worker value's 8 MiB.
        expect_true(all(vapply(covariates, `[[`, 0, "bytes") < 8388608), info = mode)
        expect_identical(covariates[[1L]]$commit$state_name, if (identical(mode, "correction")) "ruv_corrected" else "ruv_covariates")
    }
})

test_that("KIT-111 W2: a DIA worker value whose commit description is NULL commits nothing; one that carries it replaces the context's (extension 1)", {
    skip_if_not(workflowOwnerCapable())
    protNormW2Mocks()
    fixture <- protNormCoreOwner()
    manager <- fixture$manager
    clicks <- protNormW2Clicks(fixture)
    clicks$normalization("skip")
    record <- readDIAStateMetadata(manager)
    expect_identical(record$description, "Post-normalization complete: RUV-III skipped by user")
    expect_identical(record$config$ruv_applied, FALSE)
    head <- withDIAStateScope(manager, function() manager$.context$snapshot$states$normalized)
    counted <- protNormCoreCountCalls("commitWorkflowReferenceState", clicks$normalization("skip"))
    expect_identical(counted$calls[["commitWorkflowReferenceState"]], 0L)
    expect_identical(withDIAStateScope(manager, function() manager$.context$snapshot$states$normalized), head)
    expect_identical(as.character(unlist(manager$state_history)), c("initial", "protein_replicate_filtered", "normalized"))
    # The completion's own rule: a NULL commit takes the product-only branch whatever the context names.
    entry <- workflowActionSpec("normalization-ruv")
    value <- list(checkpoint = record$data, reference = record$data$products$normalization_science, commit = NULL)
    counted <- protNormCoreCountCalls("commitWorkflowReferenceState", withDIAStateScope(manager, function()
        completeWorkflowOmicsAction(manager, entry, value, list(state_name = "normalized", config = list(), description = "x"))))
    expect_null(counted$value)
    expect_identical(counted$calls[["commitWorkflowReferenceState"]], 0L)
})

test_that("KIT-111 W2 (R7): a managed publication that fails is completed by the repeated click, a hit that commits nothing", {
    skip_if_not(workflowOwnerCapable())
    protNormW2Mocks()
    fixture <- protNormCoreOwner()
    clicks <- protNormW2Clicks(fixture)
    failed <- testthat::with_mocked_bindings(clicks$normalization("skip"),
        generateProtNormCompositeQcFigure = function(...) stop("forced publication failure"), .package = "MultiScholaR")
    expect_identical(failed$error, "forced publication failure")
    expect_identical(failed$head_history, c("initial", "protein_replicate_filtered", "normalized"))
    protNormW2Expect("dia_normalization_skip", clicks$normalization("skip"))
    results <- clicks$results()
    expect_length(results, 2L)
    expect_null(results[[2L]]$commit)
})

test_that("KIT-111 W2: a managed action names its input; without one its input is the head (extension 2)", {
    fixture <- protNormCoreOwner()
    manager <- fixture$manager
    protNormCoreQuiet(runDIAReferenceNormalization(protNormCoreSettings("skip"), fixture$workflow, new.env(), fixture$paths,
        "proteomics", "core", function(reference) NULL, function(reference) NULL, function() "group"))
    source <- getDIAStateReference(manager, "protein_replicate_filtered")
    head <- getDIAStateReference(manager)
    expect_false(identical(source$entity_id, head$entity_id))
    seen <- list()
    testthat::local_mocked_bindings(
        workflowSessionApplication = function(session) list(),
        beginWorkflowGUIAction = function(application, manager, operation, publication) list2env(list(id = operation, closed = FALSE)),
        finishWorkflowGUIAction = function(reservation, status, ...) { reservation$closed <- TRUE; list() },
        newWorkflowExecutionController = function(manager, application) list(manager = manager),
        runWorkflowAction = function(operation, input_references, parameters, owner, reservation, completion_context = NULL) {
            seen[[length(seen) + 1L]] <<- list(operation = operation, input = input_references$state$entity_id)
            paste0("worker-", length(seen))
        },
        pollWorkflowAction = function(owner) list(status = "running"),
        .package = "MultiScholaR")
    shiny::testServer(function(input, output, session) {
        session$userData$runner <- installWorkflowOmicsActions(session, fixture$workflow, "proteomics", "core", fixture$paths)
    }, {
        runner <- session$userData$runner
        pairs <- list(group = "group", tech_rep_remove_regex = "pool")
        runner$run(list(list(operation = "pearson-pairs", parameters = pairs, input = source, deliver = function(result) NULL)))
        runner$step$cancel("test")
        runner$run(list(list(operation = "pearson-pairs", parameters = pairs, deliver = function(result) NULL)))
        runner$step$cancel("test")
    })
    expect_identical(seen, list(list(operation = "pearson-pairs", input = source$entity_id),
        list(operation = "pearson-pairs", input = head$entity_id)))
})

test_that("KIT-111 W2: the DIA adaptor's norm entries name registered omics operations and existing functions (D4)", {
    norm <- proteomicsDiaBinding$norm
    expect_false(is.null(norm))
    operations <- c(norm$run$operation, norm$correlation$pairs, norm$correlation$selection, norm$ruv_covariates$operation)
    expect_identical(operations, c("normalization-ruv", "pearson-pairs", "pearson-selection", "protein_ruv_covariates"))
    for (operation in operations) {
        entry <- workflowActionSpec(operation)
        expect_identical(entry$compute, "omics", info = operation)
        expect_true(exists(entry$handler %||% "", envir = asNamespace("MultiScholaR"), mode = "function"), info = operation)
    }
    calls <- c(run = "runDIAReferenceNormalization", run_publish = "publishDIAReferenceNormalization",
        pass_through = "runDIAReferenceLimpaNormalisationPassThrough", correlation = "runDIAReferenceCorrelation",
        correlation_publish = "publishDIAReferenceCorrelation", ruv_covariates = "runDIAReferenceRuvCovariates",
        ruv_covariates_publish = "publishDIAReferenceRuvCovariates")
    entries <- list(run = norm$run$in_process, run_publish = norm$run$publish, pass_through = norm$pass_through,
        correlation = norm$correlation$in_process, correlation_publish = norm$correlation$publish,
        ruv_covariates = norm$ruv_covariates$in_process, ruv_covariates_publish = norm$ruv_covariates$publish)
    for (name in names(calls)) {
        expect_true(is.function(entries[[name]]), info = name)
        if (!is.function(entries[[name]])) next
        expect_identical(as.character(body(entries[[name]])[[1L]]), calls[[name]], info = name)
        expect_true(exists(calls[[name]], envir = asNamespace("MultiScholaR"), mode = "function"), info = name)
    }
    # KIT-122: the figures entry names its registered operation (a publication on the omics role: no declaration, a
    # named input) and the core's functions.
    figures <- workflowActionSpec(norm$figures$operation)
    expect_identical(figures[c("name", "compute", "handler", "completion", "publication", "omic_type")], list(
        name = "normalization-qc-figures", compute = "omics", handler = "computeWorkflowDiaQcFiguresAction", completion = "omics",
        publication = "omics", omic_type = "proteomics"))
    expect_null(figures$declaration)
    expect_true(isTRUE(figures$named_input))
    expect_true(exists(figures$handler, envir = asNamespace("MultiScholaR"), mode = "function"))
    expect_identical(as.character(body(norm$figures$parameters)[[1L]]), "diaQcFiguresParameters")
    expect_identical(as.character(body(norm$figures$accept)[[1L]]), "indexWorkflowHeadProducts")
    expect_identical(norm$figures$parameters(list(color_var = "group", shape_var = NULL)),
        list(color_variable = "group", shape_variable = NULL, figures = "stage"))
    expect_identical(names(diaQcStageFigureSizes), c("pca", "rle", "density", "correlation"))
    # The configuration stays valid. KIT-120: proteomics has joined the shared normalisation frame (D5 kept it out, with
    # `norm` NULL); its actions are still this adaptor's entries, called by proteomics' own server on the frame.
    expect_identical(omicGuiConfig("proteomics")$norm$server, "protNormFrameServer")
    expect_false(any(c("run", "correlation") %in% names(omicGuiConfig("proteomics")$norm)))
})

# ------------------------------------------------------------------------------------------------
# KIT-111 W3: the tab through its public entry point (`mod_prot_norm_server`) in testServer. Unmanaged, the session has
# no runner and the tab runs in process (today's path). Managed, the shell installs the omics runner and the tab
# dispatches through it under `omicsManagedChainMocks`, with `runWorkflowAction` running each request on its named input
# through the worker's entry point (`protNormW2Dispatch`), as the real one does since F111-03. MCI-008's module fixture is
# an in-memory manager, which the managed step refuses ("the managed worker needs the on-disk state owner"), so the tab
# runs on W1's owners with W1 (a)'s settings. Captured after each click: the history, the committed states as W1 (a)
# records them, the head's products, the provenance, the record's steps, the files, the tab's fields, the bus, the
# summary texts and the notices; managed, each action's operation and input.
# ------------------------------------------------------------------------------------------------

#' The capture after one click (see the section's header). `head_id` is local to the store.
protNormW3Capture <- function(fixture, norm, output, log, actions) {
    manager <- fixture$manager
    root <- fixture$root
    snapshot <- withWorkflowStateScope(manager, function() manager$.context$snapshot)
    history <- as.character(unlist(snapshot$state_history))
    committed <- setdiff(history, "initial")
    fields <- shiny::isolate(shiny::reactiveValuesToList(norm))
    # GUI audit A111-08 (F111-05): the RUV covariates' publication left its QC paths in the staging directory, named by
    # store-local ids, and this capture masked them to the staged role. The paths are now the published ones on both
    # paths, kept here (`qc_paths`) with the root masked.
    workflow <- mget(setdiff(sort(ls(fixture$workflow)), c("state_manager", "design_matrix", "config_list",
        "state_update_trigger")), envir = fixture$workflow)
    text <- function(name) tryCatch(protNormW1Mask(output[[name]], root), error = function(e) NA_character_)
    list(
        current = manager$current_state,
        history = as.character(unlist(manager$state_history)),
        head_current = snapshot$current_state,
        head_history = history,
        states = vapply(stats::setNames(nm = committed), function(state)
            protNormW1Sha(protNormW1Record(manager, snapshot$states[[state]], root)), ""),
        products = protNormW1Products(manager, root),
        provenance = protNormW1Sha(protNormW1Provenance(snapshot, root)),
        record = protNormW1Sha(protNormW1RecordSteps(manager, root)),
        files = protNormCoreFiles(root),
        norm = vapply(fields[sort(names(fields))], function(field)
            substr(protNormW1Sha(protNormW1Canonical(field, manager, root)), 1L, 16L), ""),
        workflow = protNormW1Sha(protNormW1Canonical(workflow, manager, root)),
        qc_paths = protNormW1Mask(unlist(fields$qc_plot_paths), root),
        # KIT-116 (A111-05): the audit fields the masks above drop, compared managed against unmanaged: the bus's
        # `config_list` (the RUV audit trail) and every committed state's whole `@args`.
        config_list = protNormW1Sha(protNormW1Canonical(fixture$workflow$config_list, manager, root)),
        args = vapply(stats::setNames(nm = committed), function(state) protNormW1Sha(protNormW1Canonical(
            protNormW3Args(manager, snapshot$states[[state]]), manager, root)), ""),
        outputs = c(correlation = text("correlation_filter_summary"), ruv_covariates = text("ruv_covariates_summary")),
        notes = log$notes,
        head_id = snapshot$states[[snapshot$current_state]]$entity_id,
        actions = actions)
}

#' A committed state's whole `@args` (KIT-116, A111-05); a state that is not an S4 object gives NULL.
protNormW3Args <- function(manager, reference) {
    withWorkflowStateScope(manager, function() {
        object <- resolveDIAStateValue(manager$.context, reference)$data
        if (!isS4(object)) object <- rebuildDIACheckpointObject(manager$.context, object, TRUE, list())
        if (isS4(object) && "args" %in% methods::slotNames(object)) object@args else NULL
    })
}

#' Drive the tab through `steps` (named `function(session)`), capturing after each; managed under the runner.
protNormW3Drive <- function(fixture, steps, managed, probe = new.env()) {
    log <- new.env(parent = emptyenv())
    protNormW3Notices(log, fixture$root)
    if (managed) protNormW3Managed(fixture, probe)
    acc <- new.env(parent = emptyenv())
    acc$captures <- list()
    protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
        workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics",
        experiment_label = "core"), {
        norm <- session$getReturned()
        for (case in names(steps)) {
            seen <- length(probe$actions)
            log$notes <- character()
            steps[[case]](session)
            session$flushReact()
            acc$captures[[case]] <- protNormW3Capture(fixture, norm, output, log,
                probe$actions[seq_along(probe$actions) > seen])
        }
    })))
    acc$captures
}

#' W1 (a)'s DIA clicks as the tab's buttons.
protNormW3DiaSteps <- function() {
    click <- protNormW3Clicker()
    list(
        dia_normalization_skip = do.call(click, c(list("run_normalization"), protNormW3Inputs("skip"))),
        dia_normalization_skip_repeat = click("run_normalization"),
        dia_normalization_manual = click("run_normalization", ruv_mode = "manual"),
        dia_correlation_apply = click("apply_correlation_filter"),
        dia_correlation_reapply = click("apply_correlation_filter", min_pearson_correlation_threshold = 0.7),
        dia_correlation_skip = click("skip_correlation_filter"),
        dia_normalization_refused = click("run_normalization", ruv_k = 50),
        dia_normalization_retry = click("run_normalization", ruv_k = 1))
}

#' W1 (a)'s DIA_LIMPA clicks in one RUV mode as the tab's buttons.
protNormW3LimpaSteps <- function(mode) {
    click <- protNormW3Clicker()
    stats::setNames(list(do.call(click, c(list("run_normalization"), protNormW3Inputs(mode))),
        click("apply_correlation_filter"), click("apply_ruv_covariates"), click("apply_ruv_covariates")),
        paste0("limpa_", mode, c("_pass_through", "_correlation", "_ruv", "_ruv_repeat")))
}

#' The fields of a module capture that W1 (a)'s core capture also records and the tab's own work does not change.
protNormW3W1Fields <- c("current", "history", "head_current", "head_history", "states")

protNormW3ExpectW1 <- function(captures, label) {
    for (case in names(captures)) {
        frozen <- protNormW1Frozen()[[case]]
        expect_false(is.null(frozen), info = case)
        for (field in protNormW3W1Fields) {
            expect_identical(captures[[case]][[field]], frozen[[field]], info = paste(label, case, field))
        }
    }
}

#' The notices without the runner's own (its working notice, and its error before the tab's). GUI audit A111-03: an
#' error notice is compared by its first line, which holds the reason (it was cut at the first colon, before the
#' reason): a worker's own error reaches the tab as the kernel's condition, as in process. The lines after the first are
#' the condition's hints, which the worker's handoff carries (`conditionMessage`) and the in-process notice (`$message`)
#' does not.
protNormW3TabNotes <- function(notes) {
    notes <- notes[!grepl("^\\[(default NULL|error 15)\\] (Applying|Error applying) proteomics step", notes)]
    sub("(?s)^(\\[error [0-9]+\\] [^\n]*)\n.*$", "\\1", notes, perl = TRUE)
}

#' Managed against unmanaged: every field but the store-local head id and the actions; the notices without the runner's.
protNormW3ExpectSame <- function(managed, unmanaged) {
    expect_identical(names(managed), names(unmanaged))
    for (case in names(unmanaged)) {
        for (field in setdiff(names(unmanaged[[case]]), c("notes", "head_id", "actions", "norm"))) {
            expect_identical(managed[[case]][[field]], unmanaged[[case]][[field]], info = paste("managed", case, field))
        }
        expect_identical(names(managed[[case]]$norm), names(unmanaged[[case]]$norm), info = paste("managed", case, "norm"))
        for (field in names(unmanaged[[case]]$norm)) {
            expect_identical(managed[[case]]$norm[[field]], unmanaged[[case]]$norm[[field]], info = paste("managed", case, "norm", field))
        }
        expect_identical(protNormW3TabNotes(managed[[case]]$notes), protNormW3TabNotes(unmanaged[[case]]$notes),
            info = paste("managed", case, "notes"))
    }
}

#' The unmanaged drive on a fresh owner, once per key in the file (the managed blocks compare with it).
protNormW3Unmanaged <- local({
    cache <- list()
    function(key, owner, steps) {
        if (is.null(cache[[key]])) {
            drive <- function() protNormW3Drive(owner(environment()), steps, managed = FALSE)
            cache[[key]] <<- drive()
        }
        cache[[key]]
    }
})

test_that("KIT-111 W3: unmanaged, the tab's run, apply, skip and refusal give W1 (a)'s states and today's notices", {
    captures <- protNormW3Unmanaged("dia", protNormCoreOwner, protNormW3DiaSteps())
    protNormW3ExpectW1(captures, "unmanaged")
    expect_identical(captures$dia_normalization_skip$notes, paste("[message 10]", buildProtNormCompletionNotification("skip")))
    expect_identical(captures$dia_normalization_manual$notes, paste("[message 10]", buildProtNormCompletionNotification("manual")))
    expect_identical(captures$dia_correlation_apply$notes,
        "[message 5] Correlation filtering completed! Ready for differential expression analysis.")
    expect_identical(captures$dia_correlation_skip$notes,
        "[message 5] Correlation filtering skipped! Ready for differential expression analysis.")
    expect_length(captures$dia_normalization_refused$notes, 1L)
    expect_match(captures$dia_normalization_refused$notes, "^\\[error 10\\] Error in normalization: ")
    for (case in names(captures)) expect_length(captures[[case]]$actions, 0L)
})

test_that("KIT-111 W3: managed, the tab's run, apply and refusal run on the worker on their named inputs and equal the unmanaged tab", {
    skip_if_not(workflowOwnerCapable())
    unmanaged <- protNormW3Unmanaged("dia", protNormCoreOwner, protNormW3DiaSteps())
    fixture <- protNormCoreOwner()
    probe <- new.env()
    managed <- protNormW3Drive(fixture, protNormW3DiaSteps(), managed = TRUE, probe = probe)
    protNormW3ExpectW1(managed, "managed")
    # KIT-122 (composite): managed, the head also roots the composite QC figure's three files of each normalisation
    # run, rendered assets the worker saved (unmanaged, the figure is built in the application and nothing is saved):
    # three after the skipped run, six from the manual run on. They are counted here and set aside; every other
    # product, and every other field, is compared as before.
    composite_files <- c(3L, 3L, 6L, 6L, 6L, 6L, 6L, 6L)
    for (i in seq_along(managed)) {
        assets <- which(managed[[i]]$products == "rendered_asset")
        expect_identical(length(assets) - sum(unmanaged[[i]]$products == "rendered_asset"), composite_files[[i]],
            info = names(managed)[[i]])
        managed[[i]]$products <- managed[[i]]$products[-utils::tail(assets, composite_files[[i]])]
    }
    protNormW3ExpectSame(managed, unmanaged)
    # KIT-116 (A111-05): the audit fields compared above are not empty on either side.
    empty <- c(list = protNormW1Sha(protNormW1Canonical(list(), fixture$manager, fixture$root)),
        null = protNormW1Sha(protNormW1Canonical(NULL, fixture$manager, fixture$root)))
    for (case in names(managed)) {
        expect_false(managed[[case]]$config_list %in% empty, info = case)
        expect_true(length(managed[[case]]$args) > 0L && !any(managed[[case]]$args %in% empty), info = case)
    }
    operations <- lapply(managed, function(capture) vapply(capture$actions, `[[`, "", "operation"))
    # KIT-122 (re-frozen: the operations and the working notices only): each step's QC figures are a worker action
    # after its science and before its publication (`normalization-qc-figures`: the normalised state's, and the
    # final's unless RUV is skipped; the selection's PCA). The refused run fails before its figures.
    # KIT-122 (composite; re-frozen: the operations and the working notices only): a normalisation's last figures
    # action builds its composite QC figure, after the stage figures and before the publication.
    figures <- "normalization-qc-figures"
    expect_identical(operations, list(dia_normalization_skip = c("normalization-ruv", figures, figures),
        dia_normalization_skip_repeat = c("normalization-ruv", figures, figures),
        dia_normalization_manual = c("normalization-ruv", figures, figures, figures),
        dia_correlation_apply = c("pearson-pairs", "pearson-selection", figures),
        dia_correlation_reapply = c("pearson-pairs", "pearson-selection", figures), dia_correlation_skip = character(),
        dia_normalization_refused = "normalization-ruv", dia_normalization_retry = c("normalization-ruv", figures, figures, figures)))
    # The completion texts are today's, after the runner's working notices (one per action).
    working <- "[default NULL] Applying proteomics step ..."
    expect_identical(managed$dia_normalization_skip$notes, c(working, working, working, paste("[message 10]", buildProtNormCompletionNotification("skip"))))
    expect_identical(managed$dia_normalization_manual$notes, c(working, working, working, working, paste("[message 10]", buildProtNormCompletionNotification("manual"))))
    expect_identical(managed$dia_correlation_apply$notes, c(working, working, working,
        "[message 5] Correlation filtering completed! Ready for differential expression analysis."))
    # The worker's failure: the runner's error, then the tab's; nothing committed (W1 (a)'s states, above); the retry completes.
    refused <- managed$dia_normalization_refused$notes
    expect_length(refused, 3L)
    expect_match(refused[[2L]], "^\\[error 15\\] Error applying proteomics step: ")
    expect_match(refused[[3L]], "^\\[error 10\\] Error in normalization: ")
    # Each action's input: the normalisation's recorded source; the normalisation's final for the pairs and the selection,
    # on the reapply too, when the head is correlation_filtered.
    # KIT-122: the figures' actions are set aside here (their inputs are the states the step produced, below).
    science <- function(capture) Filter(function(action) !identical(action$operation, figures), capture$actions)
    inputs <- lapply(managed, function(capture) vapply(science(capture), `[[`, "", "input"))
    states <- withDIAStateScope(fixture$manager, function() fixture$manager$.context$snapshot$states)
    expect_identical(unique(unlist(inputs[grep("^dia_normalization", names(inputs))])), states$protein_replicate_filtered$entity_id)
    expect_identical(unique(inputs$dia_correlation_apply), inputs$dia_correlation_reapply[[1L]])
    expect_identical(unique(inputs$dia_correlation_reapply), inputs$dia_correlation_apply[[1L]])
    expect_false(identical(inputs$dia_correlation_reapply[[1L]], managed$dia_correlation_apply$head_id))
    # The repeated click is a hit whose commit description is NULL.
    runs <- Filter(function(value) identical(value$operation, "normalization-ruv"), probe$values)
    expect_identical(vapply(runs[1:2], function(value) is.null(value$commit), NA), c(FALSE, TRUE))
    # KIT-122: a figures action's input is a state its step produced, never the step's source: after the manual run, the
    # normalised state and the final; after the selection, its checkpoint (the correlation's input was that final).
    drawn <- lapply(managed, function(capture) vapply(setdiff(capture$actions, science(capture)), `[[`, "", "input"))
    expect_length(unique(drawn$dia_normalization_manual), 2L)
    expect_false(any(unlist(drawn) %in% states$protein_replicate_filtered$entity_id))
    expect_identical(drawn$dia_normalization_manual[[2L]], inputs$dia_correlation_apply[[1L]])
    expect_false(identical(drawn$dia_correlation_apply, inputs$dia_correlation_apply[[1L]]))
})

test_that("KIT-111 W3: the DIA_LIMPA RUV covariates, unmanaged and managed, give W1 (a)'s states, the summary and the inputs", {
    skip_if_not_installed("limpa")
    skip_if_not_installed("mixOmics")
    for (mode in c("covariates", "correction")) {
        unmanaged <- protNormW3Unmanaged(mode, protNormW1LimpaOwner, protNormW3LimpaSteps(mode))
        protNormW3ExpectW1(unmanaged, "unmanaged")
        state <- if (identical(mode, "correction")) "ruv_corrected" else "ruv_covariates"
        summary <- unmanaged[[paste0("limpa_", mode, "_ruv")]]$outputs[["ruv_covariates"]]
        expect_true(endsWith(summary, paste0("State saved as: '", state, "'")), info = mode)
        # GUI audit A111-08 (F111-05): after the covariates the tab's QC images are the published files.
        published <- function(capture) {
            expect_true(length(capture$qc_paths) > 0L, info = mode)
            expect_true(all(startsWith(capture$qc_paths, "<root>/results/proteomics/protein_qc/")), info = mode)
        }
        published(unmanaged[[paste0("limpa_", mode, "_ruv")]])
        if (!workflowOwnerCapable()) next
        fixture <- protNormW1LimpaOwner()
        managed <- protNormW3Drive(fixture, protNormW3LimpaSteps(mode), managed = TRUE)
        protNormW3ExpectW1(managed, "managed")
        # KIT-266 (declared edit): managed, the head also roots the combined QC figure's three files, rendered assets the worker
        # saved (unmanaged, the figure is built in the application and nothing is saved): three from the pass-through on,
        # six from the RUV step on (a second layout), the repeat finding them saved. Counted here and set aside; every other
        # product, and every other field, is compared as before.
        composite_files <- c(3L, 3L, 6L, 6L)
        for (i in seq_along(managed)) {
            assets <- which(managed[[i]]$products == "rendered_asset")
            expect_identical(length(assets) - sum(unmanaged[[i]]$products == "rendered_asset"), composite_files[[i]],
                info = paste(mode, names(managed)[[i]]))
            managed[[i]]$products <- managed[[i]]$products[-utils::tail(assets, composite_files[[i]])]
        }
        protNormW3ExpectSame(managed, unmanaged)
        published(managed[[paste0("limpa_", mode, "_ruv")]])
        actions <- lapply(managed, `[[`, "actions")
        # KIT-122 (re-frozen: the operations only): each step's QC figures are a worker action, the pass-through's too.
        figures <- "normalization-qc-figures"
        # KIT-266 (declared edit): the pass-through's actions are the pre figures, the source's figures and the combined
        # figure; the RUV step's, after its stage figures, the combined figure (a first correlation builds none).
        expect_identical(unname(lapply(actions, function(list) vapply(list, `[[`, "", "operation"))), list(rep(figures, 3L),
            c("pearson-pairs", "pearson-selection", figures), c("protein_ruv_covariates", figures, figures),
            c("protein_ruv_covariates", figures, figures)), info = mode)
        # The covariates' input is the tab's correlation result (the selection's checkpoint, as in process). GUI audit
        # P-35 (F111-02): the repeat's is the same recorded input, not the committed RUV state, and the head stays.
        expect_identical(actions[[4L]][[1L]]$input, actions[[3L]][[1L]]$input, info = mode)
        expect_false(identical(actions[[4L]][[1L]]$input, managed[[3L]]$head_id), info = mode)
        expect_identical(managed[[4L]]$head_id, managed[[3L]]$head_id, info = mode)
    }
})

test_that("KIT-111 W3 (R5): a click while the tab's action runs is refused; a click the application refuses commits nothing", {
    skip_if_not(workflowOwnerCapable())
    fixture <- protNormCoreOwner()
    probe <- new.env()
    probe$hold <- TRUE
    log <- new.env(parent = emptyenv())
    protNormW3Notices(log, fixture$root)
    protNormW3Managed(fixture, probe)
    done <- paste("[message 10]", buildProtNormCompletionNotification("skip"))
    protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
        workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics",
        experiment_label = "core"), {
        do.call(session$setInputs, protNormW3Inputs("skip"))
        session$setInputs(run_normalization = 1)
        session$setInputs(run_normalization = 2)
        # The second click is refused and said once (it used to wait): one action reserved, nothing delivered.
        expect_identical(probe$operations, "normalization-ruv")
        expect_identical(log$notes, c("[default NULL] Applying proteomics step ...",
            "[warning NULL] This step is already running. Its result will appear when it has finished."))
        probe$hold <- FALSE
        session$elapse(100)
        session$flushReact()
        expect_identical(probe$operations, c("normalization-ruv", "normalization-qc-figures", "normalization-qc-figures"))
        expect_identical(sum(log$notes == done), 1L)
        expect_identical(as.character(unlist(fixture$manager$state_history)), c("initial", "protein_replicate_filtered", "normalized"))
        # Another heavy action holds the application: the click is refused with that notice and the tab's error.
        log$notes <- character()
        testthat::with_mocked_bindings({
            session$setInputs(ruv_mode = "manual")
            session$setInputs(run_normalization = 3)
        }, beginWorkflowGUIAction = function(application, manager, operation, publication)
            cli::cli_abort("another heavy action is active", class = "workflow_execution_busy"), .package = "MultiScholaR")
        refused <- "Another step is still running, so nothing was done. Press the button again when it has finished."
        expect_identical(log$notes, c(paste("[error NULL]", refused), paste("[error 10] Error in normalization:", refused)))
        expect_identical(fixture$manager$current_state, "normalized")
        expect_length(probe$actions, 3L)
    })))
})

# ------------------------------------------------------------------------------------------------
# GUI audit R2 (2026-11-11), A111-01: a click queued behind the tab's running action resolves its source when it starts,
# as the in-process tab does (there the click is handled after the run).
# ------------------------------------------------------------------------------------------------

#' The managed tab driven by `drive(session, norm, log, output)` under the chain mocks; `probe$hold` keeps the action
#' running.
protNormAuditManaged <- function(fixture, probe, drive) {
    log <- new.env(parent = emptyenv())
    protNormW3Notices(log, fixture$root)
    protNormW3Managed(fixture, probe)
    protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
        workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics",
        experiment_label = "core"), drive(session, session$getReturned(), log, output))))
    invisible(log)
}

test_that("GUI audit A111-01: a correlation click made during a normalisation re-run is refused, then runs on its final", {
    skip_if_not(workflowOwnerCapable())
    fixture <- protNormCoreOwner()
    probe <- new.env()
    protNormAuditManaged(fixture, probe, function(session, norm, log, output) {
        do.call(session$setInputs, protNormW3Inputs("skip"))
        session$setInputs(run_normalization = 1)
        session$flushReact()
        session$setInputs(apply_correlation_filter = 1)
        session$flushReact()
        previous <- shiny::isolate(norm$ruv_normalized_obj)$entity_id
        # KIT-122 (re-frozen: the actions' positions and operations only): each step's QC figures are a worker action.
        # KIT-122 (composite; re-frozen: the actions' positions and operations only): a normalisation's last figures
        # action builds its composite QC figure, so the pairs are the fourth action, and the re-run's the eleventh.
        figures <- "normalization-qc-figures"
        expect_identical(probe$actions[[4L]]$operation, "pearson-pairs")
        expect_identical(probe$actions[[4L]]$input, previous)
        # The re-run is in flight when the correlation button is pressed.
        probe$hold <- TRUE
        session$setInputs(ruv_mode = "manual")
        session$setInputs(run_normalization = 2)
        # A press that saves is refused while a saving step runs: it is not queued behind the re-run.
        log$notes <- character()
        session$setInputs(apply_correlation_filter = 2)
        expect_length(probe$actions, 7L)
        expect_true(any(grepl("is still running, so nothing was done", log$notes, fixed = TRUE)))
        probe$hold <- FALSE
        for (i in 1:3) {
            session$elapse(100)
            session$flushReact()
        }
        expect_length(probe$actions, 10L)
        session$setInputs(apply_correlation_filter = 3)
        session$flushReact()
        final <- shiny::isolate(norm$ruv_normalized_obj)$entity_id
        expect_false(identical(final, previous))
        expect_identical(vapply(probe$actions, `[[`, "", "operation"), c("normalization-ruv", figures, figures, "pearson-pairs",
            "pearson-selection", figures, "normalization-ruv", figures, figures, figures, "pearson-pairs", "pearson-selection",
            figures))
        expect_identical(vapply(probe$actions[11:12], `[[`, "", "input"), c(final, final))
        expect_identical(withWorkflowStateScope(fixture$manager, function() fixture$manager$.context$snapshot$current_state),
            "correlation_filtered")
    })
})

test_that("GUI audit A111-01: RUV covariates pressed during a correlation re-apply are refused, then run on its result (DIA_LIMPA)", {
    skip_if_not(workflowOwnerCapable())
    skip_if_not_installed("limpa")
    skip_if_not_installed("mixOmics")
    # In process the five clicks run one after the other; the second covariates run on the second correlation result.
    click <- protNormW3Clicker()
    unmanaged <- protNormW3Drive(protNormW1LimpaOwner(), list(
        pass_through = do.call(click, c(list("run_normalization"), protNormW3Inputs("covariates"))),
        correlation = click("apply_correlation_filter"), ruv = click("apply_ruv_covariates"),
        correlation_again = click("apply_correlation_filter"), ruv_again = click("apply_ruv_covariates")), managed = FALSE)
    fixture <- protNormW1LimpaOwner()
    probe <- new.env()
    protNormAuditManaged(fixture, probe, function(session, norm, log, output) {
        do.call(session$setInputs, protNormW3Inputs("covariates"))
        session$setInputs(run_normalization = 1)
        session$flushReact()
        session$setInputs(apply_correlation_filter = 1)
        session$flushReact()
        session$setInputs(apply_ruv_covariates = 1)
        session$flushReact()
        previous <- shiny::isolate(norm$correlation_filtered_obj)$entity_id
        # The correlation re-apply is in flight when the covariates button is pressed.
        probe$hold <- TRUE
        session$setInputs(apply_correlation_filter = 2)
        # A press that saves is refused while a saving step runs: it is not queued behind the re-apply.
        log$notes <- character()
        session$setInputs(apply_ruv_covariates = 2)
        expect_true(any(grepl("is still running, so nothing was done", log$notes, fixed = TRUE)))
        # KIT-122 (re-frozen: the actions' positions and operations only): each step's QC figures are a worker action.
        figures <- "normalization-qc-figures"
        # KIT-266 (declared edit): the pass-through's three actions (the pre figures, the source's, the combined figure)
        # and the RUV step's combined figure; the re-apply's combined figure runs from its own chain before the next
        # covariates press, whose own follows its stage figures: 10 at the hold, 16 in all.
        expect_length(probe$actions, 10L)
        probe$hold <- FALSE
        for (i in 1:3) {
            session$elapse(100)
            session$flushReact()
        }
        expect_length(probe$actions, 13L)
        session$setInputs(apply_ruv_covariates = 3)
        session$flushReact()
        expect_identical(vapply(probe$actions, `[[`, "", "operation"), c(figures, figures, figures, "pearson-pairs",
            "pearson-selection", figures, "protein_ruv_covariates", figures, figures, "pearson-pairs", "pearson-selection",
            figures, figures, "protein_ruv_covariates", figures, figures))
        expect_false(identical(probe$actions[[14L]]$input, previous))
        managed <- protNormW3Capture(fixture, norm, output, log, list())
        for (field in c("history", "head_history", "states")) {
            expect_identical(managed[[field]], unmanaged$ruv_again[[field]], info = field)
        }
    })
})

# ------------------------------------------------------------------------------------------------
# GUI audit R2, A111-03: a worker's own error reaches the tab's notice (the service layer is mocked; the handoff file is
# the one `workflowWorkerMain` writes on a failure).
# ------------------------------------------------------------------------------------------------

test_that("GUI audit A111-03: the poll keeps a failed worker's own error with the receipt", {
    directory <- withr::local_tempdir()
    owner <- new.env()
    owner$job <- list2env(list(stage = "running", monitor_borrowed = FALSE, monitor_unit = "monitor", worker_unit = "worker",
        paths = list(request_dir = directory), error = NULL))
    owner$application <- list(config = list(root = directory, policy = list(monitor_interval = 0.01)))
    owner$manager <- list(.context = list(store = NULL))
    testthat::local_mocked_bindings(
        workflowExecutionStoreValid = function(store) TRUE,
        workflowServiceProperties = function(unit) if (identical(unit, "monitor")) list(available = TRUE, SubState = "running") else
            list(available = TRUE, SubState = "failed", Result = "exit-code"),
        finishWorkflowExecutionJob = function(owner, status) list(status = status, error = owner$job$error),
        .package = "MultiScholaR")
    # A worker that ended without a handoff has no reason to give.
    expect_identical(pollWorkflowAction(owner), list(status = "worker_failed", error = NULL))
    saveRDS(list(schema = 1L, status = "failed", token = list(), error = "No valid percentage found"),
        file.path(directory, "worker-result.rds"))
    expect_identical(pollWorkflowAction(owner), list(status = "worker_failed", error = "No valid percentage found"))
})

test_that("GUI audit A111-03: a managed worker failure shows the worker's reason in the step's and the tab's notices", {
    skip_if_not(workflowOwnerCapable())
    fixture <- protNormCoreOwner()
    working <- "[default NULL] Applying proteomics step ..."
    protNormAuditManaged(fixture, new.env(), function(session, norm, log, output) {
        do.call(session$setInputs, protNormW3Inputs("manual"))
        click <- function(n, receipt) testthat::with_mocked_bindings({
            log$notes <- character()
            session$setInputs(run_normalization = n)
            session$flushReact()
        }, runWorkflowAction = function(...) "wfx-not-run", pollWorkflowAction = function(owner) receipt, .package = "MultiScholaR")
        click(1, list(status = "worker_failed", error = "No valid percentage found"))
        expect_identical(log$notes, c(working, "[error 15] Error applying proteomics step: No valid percentage found",
            "[error 10] Error in normalization: No valid percentage found"))
        # KIT-252: a failure that is not the worker's own error is told in plain words (draft WP-1, the memory limit).
        click(2, list(status = "memory_guard", error = NULL))
        memory_limit <- paste("the step needed more memory than the application allows for one step (at most 16 GB, less",
            "when the computer has less free memory), so it was stopped before it finished. Its result was not saved.",
            "Closing other programs may help; if it stops again, this data set is too large for this step on this computer.")
        expect_identical(log$notes, c(working, paste("[error 15] Error applying proteomics step:", memory_limit),
            paste("[error 10] Error in normalization:", memory_limit)))
        expect_identical(fixture$manager$current_state, "protein_replicate_filtered")
    })
})

# ------------------------------------------------------------------------------------------------
# GUI audit R2, P-35 (F111-02): the RUV covariates step records its input once, so a mode switch starts from the
# correlation result as the first click did. The switched run must give the state the frozen first click of that mode
# gives (`value`: the accepted state's science), in process and through the worker.
# ------------------------------------------------------------------------------------------------

test_that("GUI audit P-35: covariates then correction (and back) each run on the correlation result, in process and through the worker", {
    skip_if_not_installed("limpa")
    skip_if_not_installed("mixOmics")
    frozen <- protNormW1Frozen()
    for (path in c("in process", if (workflowOwnerCapable()) "worker")) {
        if (identical(path, "worker")) protNormW2Mocks()
        fixture <- protNormW1LimpaOwner()
        clicks <- if (identical(path, "worker")) protNormW2Clicks(fixture) else protNormW1Clicks(fixture)
        clicks$pass_through()
        clicks$correlation(0.5)
        first <- clicks$ruv_covariates("covariates")
        expect_identical(first$value, frozen$limpa_covariates_ruv$value, info = path)
        switched <- clicks$ruv_covariates("correction")
        expect_identical(switched$error, NA_character_, info = path)
        expect_identical(switched$current, "ruv_corrected", info = path)
        expect_identical(switched$value, frozen$limpa_correction_ruv$value, info = path)
        # The analysis record still builds with both RUV states in the history.
        expect_true(is.list(protNormW1RecordSteps(fixture$manager, fixture$root)), info = path)
        back <- clicks$ruv_covariates("covariates")
        expect_identical(back$current, "ruv_covariates", info = path)
        expect_identical(back$value, frozen$limpa_covariates_ruv$value, info = path)
    }
})

# ------------------------------------------------------------------------------------------------
# GUI audit R2, P-35 (second route): after the RUV covariates the tab's `ruv_normalized_obj` is the committed RUV state,
# and the correlation read its source there. A correlation re-apply (directly, or after pressing the normalisation
# pass-through again) then filtered the RUV state, and the covariates that followed compounded. Both now start from the
# normalisation's final, so the repeated correlation and covariates give the frozen first-run values (`value`: the
# result's science), in process and through the worker.
# ------------------------------------------------------------------------------------------------

test_that("GUI audit P-35: a correlation re-apply after the RUV covariates, directly or after the pass-through, starts from the normalisation's final", {
    skip_if_not_installed("limpa")
    skip_if_not_installed("mixOmics")
    frozen <- protNormW1Frozen()
    for (path in c("in process", if (workflowOwnerCapable()) "worker")) {
        if (identical(path, "worker")) protNormW2Mocks()
        for (mode in c("covariates", "correction")) {
            info <- paste(path, mode)
            correlation <- frozen[[paste0("limpa_", mode, "_correlation")]]$value
            ruv <- frozen[[paste0("limpa_", mode, "_ruv")]]$value
            fixture <- protNormW1LimpaOwner()
            clicks <- if (identical(path, "worker")) protNormW2Clicks(fixture) else protNormW1Clicks(fixture)
            clicks$pass_through()
            expect_identical(clicks$correlation(0.5)$value, correlation, info = info)
            expect_identical(clicks$ruv_covariates(mode)$value, ruv, info = info)
            # The correlation again, then the covariates.
            again <- clicks$correlation(0.5)
            expect_identical(again$error, NA_character_, info = info)
            expect_identical(again$value, correlation, info = info)
            expect_identical(clicks$ruv_covariates(mode)$value, ruv, info = info)
            # The pass-through again on the RUV head, then the correlation and the covariates.
            expect_identical(clicks$pass_through()$error, NA_character_, info = info)
            expect_identical(clicks$correlation(0.5)$value, correlation, info = info)
            expect_identical(clicks$ruv_covariates(mode)$value, ruv, info = info)
            if (identical(path, "worker")) {
                inputs <- vapply(Filter(function(result) identical(result$operation, "pearson-pairs"), clicks$results()), `[[`, "", "input")
                expect_length(inputs, 3L)
                expect_length(unique(inputs), 1L)
            }
        }
    }
})

# ------------------------------------------------------------------------------------------------
# KIT-122 (audit F2): the tab's RUV summary names the mode and the grouping of the run that produced the result it
# shows, read from that run's saved product. They were the tab's inputs as first read, so a second run in another mode
# kept the first run's name.
# ------------------------------------------------------------------------------------------------

test_that("KIT-122 (audit F2): after a second RUV run in another mode the tab's RUV summary names that run (fails before)", {
    skip_if_not_installed("limpa")
    skip_if_not_installed("mixOmics")
    fixture <- protNormW1LimpaOwner()
    log <- new.env(parent = emptyenv())
    protNormW3Notices(log, fixture$root)
    protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
        workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics",
        experiment_label = "core"), {
        click <- protNormW3Clicker()
        do.call(click, c(list("run_normalization"), protNormW3Inputs("covariates")))(session)
        click("apply_correlation_filter")(session)
        click("apply_ruv_covariates")(session)
        session$flushReact()
        expect_match(output$ruv_optimization_summary, "RUV-III Covariates (negative-control sweep):", fixed = TRUE)
        expect_match(output$ruv_optimization_summary, "RUV grouping variable: group", fixed = TRUE)
        click("apply_ruv_covariates", ruv_mode = "correction")(session)
        session$flushReact()
        expect_identical(fixture$manager$current_state, "ruv_corrected")
        expect_match(output$ruv_optimization_summary, "RUV-III Correction (negative-control sweep):", fixed = TRUE)
        # The inputs alone do not rename the run the summary describes.
        session$setInputs(ruv_mode = "covariates")
        session$flushReact()
        expect_match(output$ruv_optimization_summary, "RUV-III Correction (negative-control sweep):", fixed = TRUE)
    })))
})
