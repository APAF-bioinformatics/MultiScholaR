# The property, over short sequences of actions: the analysis record lists exactly the steps that made the table in use,
# in order, with the settings each press used and the rows it left, and never says that steps are no longer recorded.
# The list is kept here, beside the app: an action that commits a table adds what was done to what made its input, and
# the rows are counted from the committed table.
# The suite runs named sequences and a drawn sample. MSR_LINE_PROPERTY_DEPTH=<n> (with MSR_LINE_PROPERTY_OMIC) runs
# every sequence of up to n actions, each from the head its prefix left.
library(testthat)

propertyEnv <- new.env(parent = globalenv())
for (file in c("test-ux-fix2-record-line.R", "test-ux-fix2-record-undo.R")) {
    for (expression in parse(testthat::test_path(file))) {
        if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression, propertyEnv)
    }
}
list2env(mget(c("lineQuiet", "lineReset", "lineUndo"), envir = propertyEnv), environment())

propertyHead <- function(owner) getWorkflowStateReference(owner)$entity_id

# The rows of the table a state holds, counted from the table itself.
propertyRows <- function(owner, state) withWorkflowStateScope(owner, function() {
    object <- owner$getState(state)
    if (methods::is(object, "TranscriptomicsAssayData")) return(nrow(trxAssayInputs(object)$counts))
    assays <- methods::slot(object, if (methods::is(object, "LipidomicsAssayData")) "lipid_data" else "metabolite_data")
    sum(vapply(assays, nrow, integer(1)))
})

# One press: the state it saved, the settings the test chose, the rows it left.
propertyEntry <- function(owner, settings = list()) {
    list(state = owner$current_state, settings = settings, rows = propertyRows(owner, owner$current_state))
}

# `made[[table]]`: the presses that made the table, oldest first; `start`: the table a Reset would bring back.
# The transcriptomics project has run the expression filter and Finalize QC when it is handed over: each of its three
# tables is known, so that Undo to one of them has an answer.
propertyModel <- function(owner) {
    if (!identical(owner$current_state, "trx_qc_complete")) {
        return(list(made = stats::setNames(list(list(propertyEntry(owner))), propertyHead(owner)), start = NULL))
    }
    states <- c("trx_raw_data_s4", "trx_expression_filtered", "trx_qc_complete")
    entries <- lapply(states, function(state) list(state = state, settings = list(), rows = propertyRows(owner, state)))
    ids <- vapply(states, function(state) getWorkflowStateReference(owner, state)$entity_id, "")
    list(made = stats::setNames(lapply(seq_along(states), function(i) entries[seq_len(i)]), ids), start = NULL)
}

propertyDecode <- function(step, name) {
    hit <- Filter(function(parameter) identical(parameter$name, name), step$parameters)
    if (length(hit)) decodeWorkflowRecordValue(hit[[1L]]$value)
}

propertyCheck <- function(owner, model, done) {
    info <- paste(done, collapse = " ")
    record <- buildWorkflowAnalysisRecord(owner)
    steps <- Filter(function(step) !identical(step$state, "initial"), record$steps)
    expected <- model$made[[propertyHead(owner)]]
    expect_identical(vapply(steps, function(step) step$state, ""), vapply(expected, function(e) e$state, ""), info = info)
    expect_identical(vapply(steps, function(step) as.integer(step$dimensions$rows), 1L),
        vapply(expected, function(e) as.integer(e$rows), 1L), info = info)
    for (i in seq_len(min(length(steps), length(expected)))) {
        for (name in names(expected[[i]]$settings)) {
            expect_equal(propertyDecode(steps[[i]], name), expected[[i]]$settings[[name]],
                info = paste(info, "step", i, name))
        }
    }
    expect_null(record$quality_control_note, info = info)
    expect_false(workflowLineUnknown(owner), info = info)
}

# A project at its saved design.
propertyProject <- function(omic, env = parent.frame()) {
    if (identical(omic, "transcriptomics")) {
        project <- module_ci_trx_project(module_ci_trx_corpus(), env = env)
        object <- withWorkflowStateScope(project$owner, function() project$owner$getState("trx_raw_data_s4"))
        return(c(project, list(omic = omic, prefix = "trx", data = omicNormReactiveState(), object = object)))
    }
    lipid <- identical(omic, "lipidomics")
    fixture <- (if (lipid) lipidDeclarationsOwner else metabDeclarationsOwner)(withr::local_tempdir(.local_envir = env))
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    c(fixture, list(omic = omic, prefix = if (lipid) "lipid" else "metab"))
}

# One action of the lipidomics or metabolomics pages: the model after it, or NULL where the page would not offer it.
propertyOmicAct <- function(project, model, action) {
    owner <- project$owner
    config <- project$workflow$config_list
    prefix <- project$prefix
    lipid <- identical(project$omic, "lipidomics")
    name <- if (lipid) "Lipid" else "Metab"
    settings <- if (lipid) "lipids" else "metabolites"
    step <- function(what, ...) get(sprintf("run%sReference%s", name, what))(owner, ...)
    at <- sub(paste0("^", prefix, "_"), "", owner$current_state)
    commit <- function(expr, values = list()) {
        input <- propertyHead(owner)
        lineQuiet(expr)
        model$made[[propertyHead(owner)]] <<- c(model$made[[input]], list(propertyEntry(owner, values)))
        TRUE
    }
    filter <- function(percentile) commit(step("IntensityFilter", percentile, 0.5, config, hydrate = FALSE),
        stats::setNames(list(percentile, 0.5),
            paste0(settings, c("_intensity_cutoff_percentile", "_proportion_of_samples_below_cutoff"))))
    store <- function(operation, state) commit(commitWorkflowOmicsStoreStep(owner, paste0(prefix, "_", operation),
        paste0(prefix, "_", state), config, state))
    before_run <- c("raw_data_s4", "intensity_filtered", "duplicates_resolved", "qc_complete", "reset")
    normalised <- c("normalized", "ruv_corrected")
    ruv <- function(k) if (identical(at, "normalized")) commit(step("Ruv", list(ruv_design = "groups_all_features",
        ruv_grouping_variable = "group", ruv_k = k, ruv_k_rule = "user", ruv_k_seed = 1L), config, hydrate = FALSE),
        list(ruv_k = k))
    done <- switch(action,
        I = if (at %in% before_run) filter(1),
        J = if (at %in% before_run) filter(5),
        D = if (at %in% before_run) commit(step("DuplicateResolution", config, hydrate = FALSE)),
        F = if (at %in% before_run) store("qc_finalize", "qc_complete"),
        N = if (at %in% before_run) {
            model$start <- getWorkflowStateReference(owner)
            commit(step("ItsdNormalisation", "median", NULL, config, hydrate = FALSE))
            commit(step("Log2", 1, config, hydrate = FALSE))
            # Refused while duplicates are unresolved: the run stops here, its first two steps kept.
            tryCatch(commit(step("BetweenSampleNormalisation", "cyclicloess", config, hydrate = FALSE)),
                omics_normalisation_failed = function(error) TRUE)
        },
        R = ruv(1L),
        Q = ruv(2L),
        C = if (at %in% normalised) commit(step("Correlation", "group", 0.5, config, hydrate = FALSE)),
        S = if (at %in% normalised) store("norm_complete", "norm_complete"),
        A = if (at %in% c("correlation_filtered", "norm_complete")) {
            input <- propertyHead(owner)
            lineQuiet(step("DaAnalysis", getWorkflowStateReference(owner), list(formula_string = "~ 0 + group",
                da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), project$workflow$contrasts_tbl))
            model$made[[propertyHead(owner)]] <- model$made[[input]]
            TRUE
        },
        Z = if (!is.null(model$start) && !omicNormResetHasNothing(owner, model$start) &&
            omicNormResetStartHeld(owner, model$start)) {
            project$start <- model$start
            lineQuiet(lineReset(project))
            model$made[[propertyHead(owner)]] <- model$made[[model$start$entity_id]]
            TRUE
        },
        U = if (!is.null(lineUndo(owner, project$omic))) TRUE,
        X = {
            state <- paste0(prefix, "_raw_data_s4")
            lineQuiet({
                recordWorkflowOmicsDesignProvenance(omicGuiConfig(project$omic)$binding$binding, owner, project$object)
                owner$saveState(state, project$object, config, "Design saved again")
                cutOmicsDesignHistory(owner, state)
            })
            model$made[[propertyHead(owner)]] <- list(propertyEntry(owner))
            model$start <- NULL
            TRUE
        })
    if (!is.null(done)) model
}

# Transcriptomics' steps: the expression filter, Duplicate Genes, Finalize QC, a normalisation run, Reset, Undo, a design save.
propertyTrxAct <- function(project, model, action) {
    owner <- project$owner
    data <- project$data
    at <- owner$current_state
    input <- propertyHead(owner)
    add <- function(from) {
        model$made[[propertyHead(owner)]] <<- c(model$made[[from]], list(propertyEntry(owner)))
        TRUE
    }
    before_run <- c("trx_raw_data_s4", "trx_expression_filtered", "trx_duplicates_resolved", "trx_qc_complete", "trx_reset")
    done <- switch(action,
        E = if (at %in% before_run) {
            lineQuiet(runTrxReferenceExpressionFilter(owner, list()))
            add(input)
        },
        D = if (at %in% before_run) {
            lineQuiet(runWorkflowOmicsReferenceStep(owner,
                omicsDuplicateResolutionStep(transcriptomicsDeclarationBinding), list()))
            add(input)
        },
        F = if (at %in% before_run) {
            lineQuiet(commitWorkflowOmicsStoreStep(owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC complete"))
            add(input)
        },
        T = if (!identical(at, "trx_ruvs")) {
            propertyEnv$borrowed$k264Run(project, data, propertyEnv$borrowed$k264Design, propertyEnv$borrowed$k264Start())
            if (identical(owner$current_state, "trx_ruvs")) {
                model$start <- shiny::isolate(data$post_filter_obj)
                add(model$start$entity_id)
            }
        },
        Z = if (!identical(at, "trx_reset") && !is.null(shiny::isolate(data$post_filter_obj)) &&
            omicNormResetStartHeld(owner, shiny::isolate(data$post_filter_obj))) {
            start <- shiny::isolate(data$post_filter_obj)$entity_id
            kit172Quiet(shiny::isolate(resetTrxNormalisation(owner, data, project$workflow$config_list,
                function(...) NULL, function(...) NULL, function(...) NULL)))
            model$made[[propertyHead(owner)]] <- model$made[[start]]
            TRUE
        },
        U = if (!is.null(lineUndo(owner, "transcriptomics"))) TRUE,
        X = {
            lineQuiet({
                recordTrxDesignProvenance(owner, project$object)
                owner$saveState("trx_raw_data_s4", project$object, list(), "Design saved again")
                cutOmicsDesignHistory(owner, "trx_raw_data_s4")
            })
            shiny::isolate(data$post_filter_obj <- NULL)
            model$made[[propertyHead(owner)]] <- list(propertyEntry(owner))
            model$start <- NULL
            TRUE
        })
    if (!is.null(done)) model
}

propertyActFor <- function(omic) if (identical(omic, "transcriptomics")) propertyTrxAct else propertyOmicAct

propertyRun <- function(omic, actions) {
    project <- propertyProject(omic)
    model <- propertyModel(project$owner)
    done <- character()
    for (action in actions) {
        acted <- propertyActFor(omic)(project, model, action)
        if (is.null(acted)) next
        model <- acted
        done <- c(done, action)
        propertyCheck(project$owner, model, done)
    }
}

# Every sequence of up to `depth` actions, depth first: each branch starts from the head its prefix left.
propertyTree <- function(project, model, alphabet, depth, done, seen) {
    # The model is read before the first action changes the head.
    force(model)
    for (action in alphabet) {
        saved <- project$owner$.context$snapshot
        start <- if (!is.null(project$data)) shiny::isolate(project$data$post_filter_obj)
        acted <- propertyActFor(project$omic)(project, model, action)
        if (!is.null(acted)) {
            seen$count <- seen$count + 1L
            propertyCheck(project$owner, acted, c(done, action))
            if (length(done) + 1L < depth) propertyTree(project, acted, alphabet, depth, c(done, action), seen)
        }
        publishWorkflowStateHead(project$owner$.context, saved)
        if (!is.null(project$data)) shiny::isolate(project$data$post_filter_obj <- start)
    }
}

propertyAlphabets <- list(lipidomics = c("I", "J", "D", "F", "N", "R", "Q", "C", "S", "Z", "U", "X"),
    metabolomics = c("I", "J", "D", "F", "N", "R", "Q", "C", "S", "Z", "U", "X"),
    transcriptomics = c("E", "D", "F", "T", "Z", "U", "X"))

propertySequences <- function(letters_drawn, drawn, length_drawn) {
    withr::with_seed(20261227L, lapply(seq_len(drawn), function(i) sample(letters_drawn, length_drawn, replace = TRUE)))
}

# Named: a second run with other settings, two Resets, a repeated step, a reused result, a design saved again, and a
# step pressed again and undone without a Reset (duplicates, intensity filter, duplicates, intensity filter, Undo).
propertyNamed <- list(
    lipidomics = c("D I D F N R C A Z D F D F N S A", "I J D D F F N Q C Z N R C Z N S", "D F N R S A Z I D I N S U U U N C",
        "I F N R C U U Z D F N S A X D F N C A", "D F N C Z F N C U U U U U N S", "D I D I U N C A", "D I D I U F N S A",
        "D F D U N C A", "D I D I D D I U F N S A"),
    metabolomics = c("D I D F N R C A Z D F D F N S A", "I J D D F F N Q C Z N R C Z N S", "D F N R S A Z I D I N S U U U N C",
        "D I D I U N C A", "D I D I U F N S A",
        "D F D U N C A", "D I D I D D I U F N S A"),
    transcriptomics = c("T Z E F E F T", "E E F T Z F T U U T", "T Z E F U U T X E F T",
        "D F D U T", "E F D F T Z D T U"))

propertyDepth <- suppressWarnings(as.integer(Sys.getenv("MSR_LINE_PROPERTY_DEPTH")))
propertyOmic <- Sys.getenv("MSR_LINE_PROPERTY_OMIC")

for (omic in names(propertyAlphabets)) {
    test_that(sprintf("%s: the record lists exactly the steps that made the table, with their settings and rows", omic), {
        skip_if_not(workflowOwnerCapable())
        if (identical(omic, "transcriptomics")) skip_if_not_installed("edgeR")
        if (!is.na(propertyDepth)) {
            skip_if_not(identical(omic, propertyOmic))
            project <- propertyProject(omic)
            seen <- new.env()
            seen$count <- 0L
            propertyTree(project, propertyModel(project$owner), propertyAlphabets[[omic]], propertyDepth, character(), seen)
            cat(sprintf("LINE PROPERTY %s depth %d: %d actions checked\n", omic, propertyDepth, seen$count))
            expect_gt(seen$count, 0L)
        } else {
            drawn <- if (identical(omic, "transcriptomics")) propertySequences(propertyAlphabets[[omic]], 12L, 14L) else
                propertySequences(c(propertyAlphabets[[omic]], "A"), 12L, 30L)
            for (actions in c(strsplit(propertyNamed[[omic]], " "), drawn)) propertyRun(omic, actions)
        }
    })
}

# Orders only a script can press (the pages return to the run's result first): the record lists as many correlation
# selections as made the table, and the replay's "applied more than once" is said exactly when there are two.
for (omic in c("lipidomics", "metabolomics")) {
    test_that(sprintf("%s: the replay's correlation statement follows the presses that made the table", omic), {
        skip_if_not(workflowOwnerCapable())
        orders <- list("hi lo" = 2L, "hi S S lo" = 2L, "hi R lo" = 2L, "hi S R lo" = 2L, "hi R S lo" = 2L, "S hi S" = 1L,
            "hi S" = 1L, "hi" = 1L)
        for (order in names(orders)) {
            project <- propertyProject(omic)
            model <- propertyModel(project$owner)
            model <- propertyOmicAct(project, model, "N")
            prefix <- project$prefix
            name <- if (identical(omic, "lipidomics")) "Lipid" else "Metab"
            step <- function(what, ...) get(sprintf("run%sReference%s", name, what))(project$owner, ...)
            config <- project$workflow$config_list
            for (action in strsplit(order, " ")[[1L]]) lineQuiet(switch(action,
                hi = step("Correlation", "group", 0.5, config, hydrate = FALSE),
                lo = step("Correlation", "group", 0.3, config, hydrate = FALSE),
                S = commitWorkflowOmicsStoreStep(project$owner, paste0(prefix, "_norm_complete"),
                    paste0(prefix, "_norm_complete"), config, "Correlation filtering skipped"),
                R = step("Ruv", list(ruv_design = "groups_all_features", ruv_grouping_variable = "group", ruv_k = 1L,
                    ruv_k_rule = "user", ruv_k_seed = 1L), config, hydrate = FALSE)))
            record <- buildWorkflowAnalysisRecord(project$owner)
            selections <- sum(vapply(record$steps, function(step) identical(step$operation,
                paste0(prefix, "_pearson_selection")), logical(1)))
            expect_identical(selections, orders[[order]], info = order)
            statement <- workflowReplayCorrelationStatement(record, project$owner)
            expect_identical(any(grepl("applied more than once", statement, fixed = TRUE)), orders[[order]] > 1L, info = order)
        }
    })
}

# By value: the replay of each stacked order gives the table that was analysed. Two presses of the filter are said,
# without a warning, since the replay does what was run.
kitEnv <- new.env(parent = environment())
for (expression in parse(testthat::test_path("test-kit254-omics-correlation-skip.R"))) {
    if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression, kitEnv)
}

for (class in c("lipid", "metab")) {
    for (order in c("hi lo", "hi S lo", "hi S S lo", "hi R lo", "hi S R lo", "hi R S lo", "S hi S")) {
        test_that(sprintf("%s: the replay of %s gives the analysed table by value", class, order), {
            skip_if_not(workflowOwnerCapable())
            root <- withr::local_tempdir()
            run <- kitEnv$kit254Ran(file.path(root, "run"), class)
            fx <- run$fx
            owner <- kitEnv$kit254Owner(fx)
            config <- fx$workflow$config_list
            state <- paste0(fx$prefix, "_norm_complete")
            for (step in strsplit(order, " ")[[1L]]) kit172Quiet(switch(step,
                S = commitWorkflowOmicsStoreStep(owner, state, state, config, "Correlation filtering skipped"),
                R = runWorkflowOmicsReferenceRuv(fx$binding, owner, list(ruv_design = "groups_all_features",
                    ruv_grouping_variable = "group", ruv_k = 1L, ruv_k_rule = "user", ruv_k_seed = 1L), config),
                runWorkflowOmicsReferenceCorrelation(fx$binding, owner, "group", kitEnv$kit254T[[class]][[step]], config)))
            analysed <- kitEnv$kit254Tables(fx$binding, owner)
            out <- kitEnv$kit254Replay(fx, file.path(root, "replay"))
            expect_null(out$error)
            expect_identical(out$tables, analysed)
            twice <- grepl("lo", order, fixed = TRUE)
            statement <- out$value$correlation_statement
            expect_identical(isTRUE(grepl("applied more than once", statement, fixed = TRUE)), twice)
            if (twice) expect_length(out$warned, 0L)
        })
    }
}
