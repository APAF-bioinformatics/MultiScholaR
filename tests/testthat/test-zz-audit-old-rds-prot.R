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
    # a plain object, as an old session file holds: no part of it points into this project's store
    plain <- protein
    plain@protein_quant_table <- as.data.frame(corrected@protein_quant_table, stringsAsFactors = FALSE)
    plain@args$ruv_number_k <- 1
    plain@args$ruv_correction_applied <- list(k = 1L, grouping = "group")
    corrected <- plain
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

