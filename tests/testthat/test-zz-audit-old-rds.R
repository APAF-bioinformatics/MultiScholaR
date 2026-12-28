# Audit of 1141f8a4 only, not for merging: which matrix an integration input holds after a saved session is loaded.
# Synthetic data. Every comparison is printed (AURDS lines) and judged here, not by the branch's own tests.
auRdsHelpers <- function(files, env = parent.frame()) for (file in files) for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
}
auRdsHelpers("test-ux-fix2-later-old-rds-input.R")

auRdsSame <- function(x, y) {
    if (is.null(x) || is.null(y)) return("absent")
    x <- as.data.frame(x); y <- as.data.frame(y)
    if (!setequal(x[[1]], y[[1]]) || !setequal(names(x), names(y))) {
        return(sprintf("other shape %dx%d against %dx%d", nrow(x), ncol(x) - 1L, nrow(y), ncol(y) - 1L))
    }
    a <- as.matrix(x[-1L]); b <- as.matrix(y[match(x[[1]], y[[1]]), names(x)[-1L]])
    if (!identical(unname(is.na(a)), unname(is.na(b)))) return("other missing cells")
    d <- max(abs(a - b), na.rm = TRUE)
    if (d == 0) "SAME" else sprintf("differs, up to %.3g", d)
}
#' One line per data set, and TRUE when the matrix after the load is the uncorrected one the analysis wrote.
auRdsJudge <- function(label, made, after) {
    ok <- TRUE
    for (view in names(made$views)) {
        m <- made$views[[view]]; a <- after$views[[view]]
        same <- auRdsSame(a$matrix, m$matrix)
        cat(sprintf("\nAURDS | %s | %s | runs %d, missing cells %d | matrix vs made matrix: %s | matrix vs made CORRECTED: %s | corrected vs made corrected: %s | correction named: %s\n",
            label, view, ncol(a$matrix) - 1L, sum(is.na(a$matrix)), same, auRdsSame(a$matrix, m$corrected_matrix),
            auRdsSame(a$corrected_matrix, m$corrected_matrix), !is.null(after$manifest$correction)))
        ok <- ok && identical(same, "SAME")
    }
    ok
}
auRdsTry <- function(label, made, save) {
    after <- tryCatch(save(), error = function(e) e)
    if (inherits(after, "error")) {
        cat(sprintf("\nAURDS | %s | REFUSED: %s\n", label, gsub("\n", " ", cli::ansi_strip(conditionMessage(after)))))
        return(NA)
    }
    auRdsJudge(label, made, after)
}

#' laterRdsRun of the branch, with the object changed first and the state's object changed before it is saved.
auRdsRun <- function(omic, ruv, change = identity, strip = identity, env = parent.frame(), threshold = 0.5, ...) {
    owner_name <- if (identical(omic, "lipidomics")) "lipidDeclarationsOwner" else "metabDeclarationsOwner"
    object_name <- sub("Owner$", "Object", owner_name)
    original <- get(owner_name)
    changed <- function(root) original(root, change(get(object_name)()))
    run <- laterRdsRun
    scope <- new.env(parent = environment(laterRdsRun))
    assign(owner_name, changed, envir = scope)
    filter_name <- if (identical(omic, "lipidomics")) "runLipidReferenceCorrelation" else "runMetabReferenceCorrelation"
    filter <- get(filter_name)
    # the owner, the grouping, then the threshold
    assign(filter_name, function(owner, grouping, ignored, ...) filter(owner, grouping, threshold, ...), envir = scope)
    environment(run) <- scope
    run(omic, ruv, env = env, strip = strip, ...)
}
#' One sample made unlike its group in the named data sets, so that the correlation filter takes it out there.
auRdsScramble <- function(omic, assays, run = 1L) function(object) {
    slot <- if (identical(omic, "lipidomics")) "lipid_data" else "metabolite_data"
    data <- methods::slot(object, slot)
    set.seed(7)
    for (assay in assays) {
        sample <- as.character(object@design_matrix[[object@sample_id]])[[run]]
        data[[assay]][[sample]] <- 2^stats::runif(nrow(data[[assay]]), 8, 22)
    }
    methods::slot(object, slot) <- data
    object
}

for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    test_that(paste("a sample taken out in one data set, and in both:", omic), {
        withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
        object <- get(if (identical(omic, "lipidomics")) "lipidDeclarationsObject" else "metabDeclarationsObject")()
        assays <- names(methods::slot(object, if (identical(omic, "lipidomics")) "lipid_data" else "metabolite_data"))
        for (threshold in c(0.9, 0.95, 0.98, 0.99, 0.995)) {
            label <- paste(omic, "filter threshold", threshold)
            run <- tryCatch(auRdsRun(omic, laterRdsDesign("groups_all_features"), auRdsScramble(omic, assays[[length(assays)]]),
                threshold = threshold), error = function(e) e)
            if (inherits(run, "error")) {
                cat(sprintf("\nAURDS | %s | the analysis itself stopped: %s\n", label, cli::ansi_strip(conditionMessage(run))))
                next
            }
            expect_true(auRdsTry(label, run$made, run$save))
        }
    })
    test_that(paste("a session of the approach of earlier versions (no declared design):", omic), {
        parameters <- if (identical(omic, "lipidomics")) lipidDeclarationsRuvParameters() else metabDeclarationsRuvParameters()
        seen <- NULL
        run <- auRdsRun(omic, parameters, strip = function(object) {
            seen <<- names(object@args)
            object
        })
        cat("\nAURDS | ", omic, " earlier approach | args of the saved object: ", paste(seen, collapse = ", "), "\n", sep = "")
        result <- auRdsTry(paste(omic, "earlier approach"), run$made, run$save)
        # refused (NA) or right; a corrected matrix written as the uncorrected one is the fault
        expect_false(identical(result, FALSE))
    })
    test_that(paste("the same as v0.9.0 leaves it, without ruv_correction_applied:", omic), {
        parameters <- if (identical(omic, "lipidomics")) lipidDeclarationsRuvParameters() else metabDeclarationsRuvParameters()
        run <- auRdsRun(omic, parameters, strip = function(object) {
            object@args$ruv_correction_applied <- NULL
            object
        })
        result <- auRdsTry(paste(omic, "earlier approach, v0.9.0 fields"), run$made, run$save)
        expect_false(identical(result, FALSE))
    })
    test_that(paste("a declared design saved before the correlation filter:", omic), {
        withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
        run <- auRdsRun(omic, laterRdsDesign("groups_all_features"),
            state = paste0(if (identical(omic, "lipidomics")) "lipid" else "metab", "_ruv_corrected"))
        result <- auRdsTry(paste(omic, "declared design, state _ruv_corrected"), run$made, run$save)
        expect_false(identical(result, FALSE))
    })
    test_that(paste("no RUV by today's Skip is still written:", omic), {
        run <- auRdsRun(omic, laterRdsDesign("none"))
        expect_true(auRdsTry(paste(omic, "no RUV"), run$made, run$save))
    })
    test_that(paste("one data set's uncorrected values missing:", omic), {
        withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
        run <- auRdsRun(omic, laterRdsDesign("groups_all_features"), strip = function(object) {
            object@args$ruv_uncorrected_assays <- object@args$ruv_uncorrected_assays[1L]
            object
        })
        result <- auRdsTry(paste(omic, "one data set without uncorrected values"), run$made, run$save)
        expect_false(identical(result, FALSE))
    })
})

# ---- proteomics ----
auRdsProt <- local({
    e <- new.env(parent = environment(laterRdsRun))
    auRdsHelpers(c("test-workflow-integration-input.R", "test-ux-fix-export.R", "test-ux-fix-export-audit.R",
        "test-workflow-native-session.R"), e)
    e
})
auRdsQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

test_that("proteomics: an .rds session made after RUV-III-C", {
    withr::local_options(multischolar.dia_native_sessions = TRUE)
    root <- withr::local_tempdir()
    dir.create(file.path(root, "store"))
    manager <- auRdsProt$integrationProteinOwner(file.path(root, "store"), "DIA")
    withr::defer(closeDIAStateAdapter(manager))
    protein <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    manager$saveState("protein_replicate_filtered", protein, list(), "source")
    parameters <- list(norm_method = "quantile", ruv_mode = "manual", auto_percentage_min = NULL, auto_percentage_max = NULL,
        separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1,
        grouping = "group")
    auRdsQuiet(withDIAStateScope(manager, function() {
        run <- computeDIAReferenceNormalization(manager, getDIAStateReference(manager), parameters)
        commit <- diaNormalizationCommit(manager, parameters, run)
        commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
    }))
    made <- readIntegrationInputWithMatrices(auRdsQuiet(auRdsProt$integrationSummarySave(manager, file.path(root, "made")))$dir)
    corrected <- withDIAStateScope(manager, function() readDIAExecutionComponents(manager, getDIAStateReference(manager)))
    corrected@args$ruv_number_k <- 1
    memory <- WorkflowState$new(audit_enabled = FALSE)
    memory$saveState("protein_replicate_filtered", protein, list(), "source")
    memory$saveState("ruv_corrected", corrected, list(norm_method = "quantile", ruv_mode = "manual", ruv_k = 1), "ruv")
    memory$saveState("correlation_filtered", corrected, list(min_pearson_correlation_threshold = 0.5), "correlation")
    keep <- list("whole history" = names(memory$states), "without the RUV state" = c("protein_replicate_filtered", "correlation_filtered"),
        "the last state only" = "correlation_filtered")
    for (case in names(keep)) {
        states <- memory$states[keep[[case]]]
        value <- list(r6_complete_states = states, r6_state_history = as.list(names(states)),
            r6_current_state_name = "correlation_filtered", current_s4_object = corrected, correlation_filtered_s4 = corrected,
            contrasts_tbl = data.frame(contrasts = "grouptreated-groupcontrol"), design_matrix = as.data.frame(corrected@design_matrix),
            config_list = list(), export_timestamp = Sys.time(), normalization_method = "quantile", ruv_mode = "manual",
            ruv_applied = TRUE, ruv_k = 1, correlation_threshold = 0.5, workflow_type = "DIA", use_limpa = FALSE,
            limpa_applied = FALSE, data_format = "diann", final_protein_count = nrow(corrected@protein_quant_table),
            final_sample_count = ncol(corrected@protein_quant_table) - 1L)
        paths <- auRdsProt$makeDIANativeGuiPaths(withr::local_tempdir())
        workflow <- new.env(parent = emptyenv())
        workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
        expect_true(isTRUE(as.logical(auRdsQuiet(ingestDIANativeLegacySession(value, workflow,
            auRdsProt$makeDIANativeFixtureSession(), paths$source_dir, paths)))))
        loaded <- workflow$state_manager
        out <- file.path(root, gsub(" ", "-", case))
        result <- auRdsTry(paste("proteomics .rds,", case), made, function() {
            saved <- auRdsQuiet(auRdsProt$integrationSummarySave(loaded, out))
            if (!file.exists(file.path(saved$dir, "integration_input.json"))) stop("no input written; shown: ", paste(saved$shown, collapse = " / "))
            readIntegrationInputWithMatrices(saved$dir)
        })
        expect_false(identical(result, FALSE), info = case)
        closeDIAStateAdapter(loaded)
    }
})

test_that("proteomics: the session archive made after RUV-III-C, loaded into an empty project", {
    auRdsProt$uxfShiny()
    fixture <- auRdsProt$uxfOwner()
    norm <- new.env(parent = emptyenv())
    auRdsProt$uxfSettings <- utils::modifyList(auRdsProt$uxfSettings, list(ruv_mode = "manual", ruv_percentage = 50, ruv_k = 1))
    auRdsProt$uxaNormaliseWith(fixture, norm, "quantile")
    cat("\nAURDS | proteomics archive | history:", paste(unlist(diaStateHistory(fixture$manager)), collapse = ", "), "\n")
    root <- withr::local_tempdir()
    made <- readIntegrationInputWithMatrices(auRdsQuiet(auRdsProt$integrationSummarySave(fixture$manager, file.path(root, "made")))$dir)
    expect_true(made$views$proteomics$corrected)
    writeLines("Study Parameters", file.path(fixture$paths$source_dir, "study_parameters.txt"))
    auRdsProt$uxaExport(fixture, norm)
    archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)[[1L]]
    paths <- auRdsProt$makeDIANativeGuiPaths(withr::local_tempdir())
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    auRdsQuiet(adoptDIANativeSession(openDIANativeSession(archive, paths$source_dir), workflow, session, paths$source_dir, paths))
    withr::defer(closeDIAStateAdapter(workflow$state_manager))
    expect_true(auRdsTry("proteomics archive", made, function() readIntegrationInputWithMatrices(
        auRdsQuiet(auRdsProt$integrationSummarySave(workflow$state_manager, file.path(root, "loaded")))$dir)))
})

# ---- transcriptomics (its only session file is the archive) ----
test_that("transcriptomics: the session archive made after RUVs, loaded into an empty project", {
    trx <- new.env(parent = environment(laterRdsRun))
    auRdsHelpers(c("test-ux-fix-trx-session.R", "test-integration-input-transcriptomics.R"), trx)
    trx$trxSessionSkip()
    root <- withr::local_tempdir()
    dir.create(file.path(root, "corpus"))
    design <- trx$trxSessionCorpus(file.path(root, "corpus"))
    exported <- auRdsQuiet(trx$trxSessionNormalised(file.path(root, "a"), file.path(root, "corpus"), design, TRUE))
    save <- function(fixture, name) {
        auRdsQuiet(runTrxReferenceRuviiiExport(fixture$owner, "group"))
        readIntegrationInputWithMatrices(trx$integrationTrxSave(fixture, file.path(root, name))$dir)
    }
    auRdsQuiet(trx$trxSessionExport(exported))
    made <- save(exported, "made")
    expect_true(made$views$transcriptomics$corrected)
    empty <- trx$trxSessionEmptyProject(file.path(root, "empty"))
    archive <- list.files(exported$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)[[1L]]
    loaded <- auRdsQuiet(shiny::isolate(loadTrxDaSession(empty$session, empty$workflow, empty$tab, empty$paths, chosen = archive)))
    expect_identical(loaded$status, "success", info = loaded$message)
    owner <- empty$workflow$state_manager
    expect_true(auRdsTry("transcriptomics archive", made, function() save(list(owner = owner, workflow = empty$workflow), "loaded")))
})
