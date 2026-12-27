# The property, on sequences of actions rather than named routes (drawn actions the pages would refuse are not taken): the analysis record never lists a step that did not make
# the table in use, and Save, Copy and Report refuse a completed run exactly when a normalisation step that made it is
# not listed. What made each table is kept here, beside the app: an action that commits a table adds it to what made its
# input. This is a sample; a left-out quality-control step is a known limit and is not refused.
library(testthat)

propertyEnv <- new.env(parent = globalenv())
for (file in c("test-ux-fix2-record-line.R", "test-ux-fix2-record-undo.R")) {
    for (expression in parse(testthat::test_path(file))) {
        if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression, propertyEnv)
    }
}
list2env(mget(c("lineQuiet", "lineReset", "lineUndo"), envir = propertyEnv), environment())

propertyHead <- function(owner) getWorkflowStateReference(owner)$entity_id

# The model: `made[[table]]`, the tables that made it (itself included), and `same[[table]]`, the table it re-saves.
propertyModel <- function(owner) {
    model <- new.env()
    model$made <- list()
    model$same <- list()
    model$norm <- character()
    model$state <- list()
    # The state names saved since the design: a step pressed in this project.
    model$pressed <- character()
    # The project may open with steps already done: they all made its table.
    history <- setdiff(as.character(unlist(owner$getHistory())), "initial")
    model$made[[propertyHead(owner)]] <- vapply(history, function(name) getWorkflowStateReference(owner, name)$entity_id, "",
        USE.NAMES = FALSE)
    for (name in history) model$state[[getWorkflowStateReference(owner, name)$entity_id]] <- name
    model$pressed <- history
    model
}
# `state[[table]]`, the state name it was saved under: the step a report would speak of.
propertyAdd <- function(model, table, input, state) {
    model$made[[table]] <- c(model$made[[input]], table)
    model$state[[table]] <- state
    model$pressed <- union(model$pressed, state)
}
propertyName <- function(model, table) model$same[[table]] %||% table

# The quality-control steps that change values, as the test knows them.
propertySteps <- function(owner) {
    if (grepl("^trx_", owner$current_state)) {
        return(c("trx_expression_filtered", "trx_duplicates_resolved", "trx_samples_removed"))
    }
    paste0(sub("_.*$", "", owner$current_state), c("_intensity_filtered", "_duplicates_resolved", "_samples_removed"))
}

# What a report would say of each step: `applied` TRUE, FALSE or NA (not recorded).
propertySaid <- function(owner) {
    folder <- withr::local_tempdir()
    writeWorkflowAnalysisRecord(owner, file.path(folder, "analysis_record.json"))
    facts <- reportStepFacts(folder)
    stats::setNames(vapply(propertySteps(owner), function(step) reportStep(facts, step)$applied, logical(1)),
        propertySteps(owner))
}

propertyCheck <- function(owner, model, done) {
    head <- propertyHead(owner)
    steps <- Filter(function(step) !identical(step$state, "initial"), buildWorkflowAnalysisRecord(owner)$steps)
    listed <- vapply(steps, function(step) propertyName(model, step$result_entity_id), "")
    made <- vapply(model$made[[head]], function(table) propertyName(model, table), "")
    undone <- vapply(steps, function(step) step$state, "")[!listed %in% made]
    expect_identical(undone, character(), info = paste(done, collapse = " "))
    # A step that made the table is said applied or not recorded, with the sentence; one never pressed is said not
    # applied. A step pressed and truly undone may read not recorded where the line stops early.
    record <- buildWorkflowAnalysisRecord(owner)
    said <- propertySaid(owner)
    used <- unlist(model$state[model$made[[head]]])
    info <- paste(done, collapse = " ")
    for (step in names(said)) {
        if (step %in% used) expect_false(isFALSE(said[[step]]), info = paste(info, step))
        if (!step %in% model$pressed) expect_false(said[[step]] %in% c(TRUE, NA), info = paste(info, step))
    }
    note <- record$quality_control_note
    if (anyNA(said)) expect_identical(note, reportEarlierStepsNote(), info = info) else expect_null(note, info = info)
    if (!grepl("_(correlation_filtered|norm_complete|ruvs)$", owner$current_state)) return(invisible())
    missing <- setdiff(vapply(intersect(model$made[[head]], model$norm), function(table) propertyName(model, table), ""),
        listed)
    expect_identical(workflowLineUnknown(owner), length(missing) > 0L, info = paste(done, collapse = " "))
}

# A project at its saved design.
propertyProject <- function(omic, env = parent.frame()) {
    lipid <- identical(omic, "lipidomics")
    fixture <- (if (lipid) lipidDeclarationsOwner else metabDeclarationsOwner)(withr::local_tempdir(.local_envir = env))
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    c(fixture, list(omic = omic, prefix = if (lipid) "lipid" else "metab"))
}

# Whether the page refuses a feature filter already in the history (VAL-1261), asked of the app's own rule. Only the
# intensity and expression filters are refused; "Resolve Duplicates" can be pressed again. A Reset keeps the filters in
# the history, so it does not open them again.
propertyRefused <- function(owner, omic, state_name) {
    testthat::local_mocked_bindings(showNotification = function(...) NULL, .package = "shiny")
    omicQcFilterAlreadyDone(omicGuiConfig(omic)$binding$binding, owner, state_name)
}

# One action of the lipidomics or metabolomics pages, or nothing where the page would not offer it (FALSE). `app = FALSE`
# calls a step the page refuses, for the named cases below.
propertyAct <- function(project, model, action, app = TRUE) {
    owner <- project$owner
    config <- project$workflow$config_list
    prefix <- project$prefix
    name <- if (identical(project$omic, "lipidomics")) "Lipid" else "Metab"
    step <- function(what, ...) get(sprintf("run%sReference%s", name, what))(owner, ...)
    at <- sub(paste0("^", prefix, "_"), "", owner$current_state)
    commit <- function(expr, normalisation = FALSE) {
        input <- propertyHead(owner)
        lineQuiet(expr)
        propertyAdd(model, propertyHead(owner), input, owner$current_state)
        if (normalisation) model$norm <- c(model$norm, propertyHead(owner))
    }
    store <- function(operation, state) commitWorkflowOmicsStoreStep(owner, paste0(prefix, "_", operation),
        paste0(prefix, "_", state), config, state)
    before_run <- c("raw_data_s4", "intensity_filtered", "duplicates_resolved", "samples_removed", "qc_complete",
        "reset")
    normalised <- c("normalized", "ruv_corrected")
    filter <- c(I = "intensity_filtered")
    if (app && action %in% names(filter) && at %in% before_run &&
        propertyRefused(owner, project$omic, paste0(prefix, "_", filter[[action]]))) return(FALSE)
    switch(action,
        I = if (at %in% before_run) commit(step("IntensityFilter", 1, 0.5, config, hydrate = FALSE)) else return(FALSE),
        D = if (at %in% before_run) commit(step("DuplicateResolution", config, hydrate = FALSE)) else return(FALSE),
        F = if (at %in% before_run) commit(store("qc_finalize", "qc_complete")) else return(FALSE),
        N = if (at %in% before_run) {
            model$start <- getWorkflowStateReference(owner)
            commit(step("ItsdNormalisation", "median", NULL, config, hydrate = FALSE), TRUE)
            commit(step("Log2", 1, config, hydrate = FALSE), TRUE)
            # Refused while duplicates are unresolved: the run stops here, its first two steps kept.
            tryCatch(commit(step("BetweenSampleNormalisation", "cyclicloess", config, hydrate = FALSE), TRUE),
                omics_normalisation_failed = function(error) NULL)
        } else return(FALSE),
        R = if (identical(at, "normalized")) commit(step("Ruv", list(ruv_design = "groups_all_features",
            ruv_grouping_variable = "group", ruv_k = 1L, ruv_k_rule = "user", ruv_k_seed = 1L), config,
            hydrate = FALSE), TRUE) else return(FALSE),
        C = if (at %in% normalised) commit(step("Correlation", "group", 0.5, config, hydrate = FALSE), TRUE) else return(FALSE),
        M = if (at %in% before_run) {
            sample <- project$object@design_matrix[[project$object@sample_id]][[1L]]
            commit(runWorkflowOmicsReferenceSampleRemoval(omicGuiConfig(project$omic)$binding$binding, owner,
                sample, config))
        } else return(FALSE),
        S = if (at %in% normalised) commit(store("norm_complete", "norm_complete")) else return(FALSE),
        A = if (at %in% c("correlation_filtered", "norm_complete")) {
            input <- propertyHead(owner)
            lineQuiet(step("DaAnalysis", getWorkflowStateReference(owner), list(formula_string = "~ 0 + group",
                da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), project$workflow$contrasts_tbl))
            saved <- propertyHead(owner)
            model$made[[saved]] <- model$made[[input]]
            model$same[[saved]] <- propertyName(model, input)
        } else return(FALSE),
        Z = {
            if (is.null(model$start) || omicNormResetHasNothing(owner, model$start) ||
                !omicNormResetStartHeld(owner, model$start)) return(FALSE)
            project$start <- model$start
            lineQuiet(lineReset(project))
            model$made[[propertyHead(owner)]] <- model$made[[model$start$entity_id]]
        },
        U = if (is.null(lineUndo(owner, project$omic))) return(FALSE),
        X = {
            state <- paste0(prefix, "_raw_data_s4")
            lineQuiet({
                recordWorkflowOmicsDesignProvenance(omicGuiConfig(project$omic)$binding$binding, owner, project$object)
                owner$saveState(state, project$object, config, "Design saved again")
                cutOmicsDesignHistory(owner, state)
            })
            model$made[[propertyHead(owner)]] <- propertyHead(owner)
            model$state[[propertyHead(owner)]] <- state
            model$pressed <- state
            model$start <- NULL
        })
    TRUE
}

# Named mixtures, then drawn ones (the seed is fixed): an action is drawn until the page offers it.
propertySequences <- function(letters_drawn, drawn, length_drawn) {
    withr::with_seed(20261227L, lapply(seq_len(drawn), function(i) sample(letters_drawn, length_drawn, replace = TRUE)))
}
propertySplit <- function(sequences) lapply(sequences, function(text) strsplit(text, " ")[[1L]])

lipidSequences <- c(propertySplit(c("I D F N R C A Z D F D F N S A", "D F N R S A Z I D I N S U U U N C",
    "I F N R C U U Z D F N S A X D F N C A",
    "F N C A Z N S U U U U U U")),
    propertySequences(c("I", "D", "F", "N", "R", "C", "S", "A", "Z", "U", "X"), 3L, 40L))

for (omic in c("lipidomics", "metabolomics")) {
    test_that(sprintf("%s: no sequence of actions records a step that did not make the table", omic), {
        skip_if_not(workflowOwnerCapable())
        for (actions in lipidSequences) {
            project <- propertyProject(omic)
            model <- propertyModel(project$owner)
            done <- character()
            for (action in actions) {
                if (!propertyAct(project, model, action)) next
                done <- c(done, action)
                propertyCheck(project$owner, model, done)
                if (length(done) >= 14L) break
            }
        }
    })
}

# KNOWN limit until a table's own steps are stored with it: a step pressed again and then "Undo last step", with no Reset,
# leaves the first press out of the record, which then says that steps are no longer recorded. Turns red when it is listed.
# "Resolve Duplicates" can be pressed again on the page. The pages now refuse a second intensity filter (VAL-1261), so
# the cases with I call the steps directly; projects made before have them.
for (omic in c("lipidomics", "metabolomics")) {
    for (case in list(list(actions = "D F D U", left_out = "duplicates_resolved"),
        list(actions = "D I D I U", left_out = "intensity_filtered"),
        list(actions = "D F D U N C", left_out = "duplicates_resolved"),
        list(actions = "D I D I D D I U", left_out = "intensity_filtered"))) {
        test_that(sprintf("KNOWN %s: after %s the first press is not recorded, and the record says so", omic, case$actions), {
            skip_if_not(workflowOwnerCapable())
            project <- propertyProject(omic)
            model <- propertyModel(project$owner)
            app <- !grepl("I", case$actions, fixed = TRUE)
            for (action in propertySplit(case$actions)[[1L]]) expect_true(propertyAct(project, model, action, app = app),
                info = action)
            record <- buildWorkflowAnalysisRecord(project$owner)
            states <- vapply(record$steps, function(step) step$state, "")
            expect_false(paste0(project$prefix, "_", case$left_out) %in% states, info = paste(states, collapse = " "))
            expect_identical(record$quality_control_note, reportEarlierStepsNote())
            expect_false(workflowLineUnknown(project$owner))
        })
    }
}

# Transcriptomics' own steps: the expression filter, Duplicate Genes, Finalize QC, a normalisation run, Reset, Undo and a design save.
trxSequences <- c(propertySplit(c("T Z E F E F T", "T Z F E F T U U T", "T Z E F U U T X E F T", "D F D U T",
    "E F D F T Z D T U", "D F D U F T", "E D F D U F", "F D F", "D F F", "D U F", "E D M F T")),
    propertySequences(c("E", "D", "F", "T", "Z", "U", "X"), 2L, 30L))

# One action of the transcriptomics pages, or nothing where the page would not offer it (FALSE).
trxAct <- function(project, data, model, object, action) {
    owner <- project$owner
    borrowed <- propertyEnv$borrowed
    at <- owner$current_state
    input <- propertyHead(owner)
    if (action == "E" && propertyRefused(owner, "transcriptomics", "trx_expression_filtered")) return(FALSE)
    isTRUE(switch(action,
        M = , E = , D = , F = if (at %in% c("trx_raw_data_s4", "trx_expression_filtered", "trx_duplicates_resolved",
            "trx_samples_removed", "trx_qc_complete", "trx_reset")) {
            lineQuiet(switch(action,
                E = runTrxReferenceExpressionFilter(owner, list()),
                D = runWorkflowOmicsReferenceStep(owner,
                    omicsDuplicateResolutionStep(transcriptomicsDeclarationBinding), list()),
                M = runWorkflowOmicsReferenceSampleRemoval(transcriptomicsDeclarationBinding, owner,
                    object@design_matrix[[object@sample_id]][[1L]], list()),
                F = commitWorkflowOmicsStoreStep(owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC complete")))
            propertyAdd(model, propertyHead(owner), input, owner$current_state)
            TRUE
        },
        T = if (!identical(at, "trx_ruvs")) {
            borrowed$k264Run(project, data, borrowed$k264Design, borrowed$k264Start())
            start <- shiny::isolate(data$post_filter_obj)$entity_id
            propertyAdd(model, propertyHead(owner), start, owner$current_state)
            model$norm <- c(model$norm, propertyHead(owner))
            TRUE
        },
        Z = if (!is.null(shiny::isolate(data$post_filter_obj)) && !identical(at, "trx_reset") &&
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
                recordTrxDesignProvenance(owner, object)
                owner$saveState("trx_raw_data_s4", object, list(), "Design saved again")
                cutOmicsDesignHistory(owner, "trx_raw_data_s4")
            })
            model$made[[propertyHead(owner)]] <- propertyHead(owner)
            model$state[[propertyHead(owner)]] <- "trx_raw_data_s4"
            model$pressed <- "trx_raw_data_s4"
            shiny::isolate(data$post_filter_obj <- NULL)
            TRUE
        }))
}

trxProject <- function(env = parent.frame()) {
    project <- module_ci_trx_project(module_ci_trx_corpus(), env = env)
    project$object <- withWorkflowStateScope(project$owner, function() project$owner$getState("trx_raw_data_s4"))
    project
}

test_that("transcriptomics: no sequence of actions records a step that did not make the table", {
    skip_if_not_installed("edgeR")
    for (actions in trxSequences) {
        project <- trxProject()
        data <- omicNormReactiveState()
        model <- propertyModel(project$owner)
        done <- character()
        for (action in actions) {
            if (!trxAct(project, data, model, project$object, action)) next
            done <- c(done, action)
            propertyCheck(project$owner, model, done)
            if (length(done) >= 10L) break
        }
    }
})

# What a report says after named presses: TRUE applied, FALSE not applied, NA not recorded (with the sentence).
reportCases <- list(
    list(actions = "D F D U F", said = c(intensity = FALSE, duplicates = NA)),
    list(actions = "F D F", said = c(intensity = FALSE, duplicates = TRUE)),
    list(actions = "D F F", said = c(intensity = FALSE, duplicates = TRUE)),
    list(actions = "D U F", said = c(intensity = FALSE, duplicates = FALSE)),
    list(actions = "I D M F", said = c(intensity = TRUE, duplicates = TRUE)))

reportCaseCheck <- function(owner, said, info) {
    record <- buildWorkflowAnalysisRecord(owner)
    found <- propertySaid(owner)
    expect_identical(unname(found[1:2]), unname(said), info = info)
    if (anyNA(said)) expect_identical(record$quality_control_note, reportEarlierStepsNote(), info = info) else
        expect_null(record$quality_control_note, info = info)
}

# `rows` FALSE: the design is saved again on the resolved table, so "Resolve Duplicates" removes no row.
for (omic in c("lipidomics", "metabolomics")) {
    for (rows in c(TRUE, FALSE)) {
        for (case in reportCases[if (rows) seq_along(reportCases) else 1:2]) {
            test_that(sprintf("%s, duplicate rows %s: what a report says after %s", omic, rows, case$actions), {
                skip_if_not(workflowOwnerCapable())
                project <- propertyProject(omic)
                model <- propertyModel(project$owner)
                if (!rows) {
                    expect_true(propertyAct(project, model, "D"))
                    project$object <- withWorkflowStateScope(project$owner,
                        function() project$owner$getState(paste0(project$prefix, "_duplicates_resolved")))
                    expect_true(propertyAct(project, model, "X"))
                }
                done <- character()
                for (action in propertySplit(case$actions)[[1L]]) {
                    expect_true(propertyAct(project, model, action), info = action)
                    done <- c(done, action)
                    propertyCheck(project$owner, model, done)
                }
                reportCaseCheck(project$owner, case$said, case$actions)
            })
        }
    }
}

for (rows in c(TRUE, FALSE)) {
    for (case in list(list(actions = "D F D U F", said = c(expression = FALSE, duplicates = NA)),
        list(actions = "F D F", said = c(expression = FALSE, duplicates = TRUE)),
        list(actions = "D F F", said = c(expression = FALSE, duplicates = TRUE)),
        list(actions = "D U F", said = c(expression = FALSE, duplicates = FALSE)),
        list(actions = "E D M F", said = c(expression = TRUE, duplicates = TRUE)),
        list(actions = "E D F D U F", said = c(expression = TRUE, duplicates = NA)))[if (rows) 1:6 else 1:2]) {
        test_that(sprintf("transcriptomics, duplicate rows %s: what a report says after %s", rows, case$actions), {
            skip_if_not_installed("edgeR")
            project <- trxProject()
            data <- omicNormReactiveState()
            model <- propertyModel(project$owner)
            object <- project$object
            done <- character()
            if (!rows) {
                expect_true(trxAct(project, data, model, object, "D"))
                object <- withWorkflowStateScope(project$owner,
                    function() project$owner$getState("trx_duplicates_resolved"))
                expect_true(trxAct(project, data, model, object, "X"))
            }
            # The project opens with the expression filter and Finalize QC done: a design save starts again.
            expect_true(trxAct(project, data, model, object, "X"))
            for (action in propertySplit(case$actions)[[1L]]) {
                expect_true(trxAct(project, data, model, object, action), info = action)
                done <- c(done, action)
                propertyCheck(project$owner, model, done)
            }
            reportCaseCheck(project$owner, case$said, case$actions)
        })
    }
}
