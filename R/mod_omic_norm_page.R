# The Normalisation page of every omic on the shared page parts (utils_page_frame.R): the action bar, the result card,
# what each button's grey state says, what the shell's next line reads and, before Apply, what the correlation filter
# would remove. One owner per button: nothing else disables or enables these buttons. ALL WORDING IS A PROPOSAL.

# ------------------------------------------------------------------------------------------------
# The page parts.
# ------------------------------------------------------------------------------------------------

#' The words of the page's run button, as they were in the settings column.
#' @noRd
omicNormRunLabel <- function(norm) norm$panels$actions$run_label %||% "Run Normalisation Pipeline"

#' The action bar: Compute RUV-III Covariates (proteomics), Apply and Skip, Run and the session export, with the ids and
#' test ids they had before. The server shows the buttons of the step and moves the filled style.
#' @noRd
omicNormActionBar <- function(ns, norm) {
    testId <- function(tag, key) if (key %in% names(norm$testids)) testid(tag, norm$testids[[key]]) else tag
    button <- function(id, label, ...) shiny::actionButton(ns(id), label, class = "btn-default", ...)
    filter <- "correlation_filter" %in% norm$plot_tabs
    buttons <- Filter(Negate(is.null), list(
        if (!is.null(norm$server)) button("apply_ruv_covariates", "Compute RUV-III Covariates", icon = shiny::icon("play")),
        if (filter) button("apply_correlation_filter", "Apply Correlation Filter", icon = shiny::icon("play")),
        if (filter) button("skip_correlation_filter", "Skip the correlation filter (keep all samples)",
            icon = shiny::icon("forward"), style = "white-space: normal;"),
        if ("actions" %in% names(norm$panels)) testId(button("run_normalization", omicNormRunLabel(norm),
            icon = shiny::icon("play")), "run"),
        if ("export" %in% names(norm$panels)) testId(button(norm$panels$export$button,
            norm$panels$export$label %||% "Export Normalised Data", icon = shiny::icon("download")), "export")))
    if (!length(buttons)) return(NULL)
    omicActionBarUi(ns, others = buttons, slots = TRUE)
}

#' The result card above the figures: what was done, the samples the correlation filter removed, where the session file
#' is and the next step in words.
#' @noRd
omicNormResultCard <- function(ns, norm) {
    shiny::div(id = ns("result_card"), class = "omic-card", `data-testid` = "omic-result-card",
        shiny::uiOutput(ns("norm_card")),
        shiny::uiOutput(ns("correlation_removed_samples")),
        shiny::uiOutput(ns("session_saved")),
        if (is.null(norm$server)) shiny::uiOutput(ns("norm_next_step")) else shiny::uiOutput(ns("next_step")))
}

#' The correlation filter's threshold and its explanation, shown once there is a table to filter.
#' @noRd
omicNormFilterSettings <- function(ns, norm) {
    if (!"correlation_filter" %in% norm$plot_tabs) return(NULL)
    slot <- norm$correlation_slot
    shiny::div(id = ns("filter_step"), style = "display: none;",
        shiny::h4("Correlation filter"),
        # G3-10: proteomics (`slot`) words the two help texts for its route on the server.
        if (is.null(slot)) shiny::helpText(omicNormCorrelationHelp(NULL)$filter,
            "With several assays, a sample below it in one assay loses its values in that assay only, and a sample left",
            "without any value is removed.")
            else shiny::uiOutput(ns("correlation_help")),
        omicSliderWithNumber(shiny::sliderInput(ns("min_pearson_correlation_threshold"), "Min. Pearson Correlation Threshold:",
            min = 0.0, max = 1.0, value = omicNormCorrelationThresholdDefault(), step = 0.05, width = "100%")),
        if (is.null(slot)) shiny::helpText("Skip keeps every sample. Then open the differential analysis tab.")
            else shiny::uiOutput(ns("correlation_skip_help")),
        shiny::hr())
}

#' Where the session file is, kept on the page after the notification has gone.
#' @noRd
omicNormSessionSavedText <- function(path, omic) {
    sprintf(paste("Session saved: %s. To continue later, open this project and press 'Load Filtered Session' on the",
        "Differential %s tab."), path, if (identical(omic, "transcriptomics")) "expression" else "abundance")
}

# ------------------------------------------------------------------------------------------------
# The card's numbers, from what each step stored. A line whose numbers are not known is left out.
# ------------------------------------------------------------------------------------------------

#' Features and samples of a saved table, or NULL when it cannot be read.
#' @noRd
omicNormTableSize <- function(manager, omic, reference) {
    if (!inherits(manager, "DIAStateAdapter") || !isSavedWorkflowReference(reference)) return(NULL)
    tryCatch({
        if (identical(omic, "proteomics")) {
            data <- readDIAStateMetadata(manager, reference)$data
            samples <- setdiff(as.character(unlist(data$dimensions$columns)), data$slots$protein_id_column)
            list(features = as.integer(data$dimensions$rows), samples = length(samples))
        } else {
            binding <- omicsDeclarationBindings()[[omic]]
            shell <- readWorkflowOmicsShell(binding, manager, reference, measures = "features")
            list(features = as.integer(omicQcFeatureTotal(shell, binding)), samples = nrow(shell@design_matrix))
        }
    }, error = function(error) NULL)
}

#' The between-sample method the normalisation recorded, or NULL.
#' @noRd
omicNormRecordedMethod <- function(manager, omic) {
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    tryCatch({
        method <- if (identical(omic, "proteomics") && identical(manager$workflow_type, "DIA_LIMPA")) {
            # "none" also stands for "not recorded" here, so it is not said.
            setdiff(diaLimpaNormMethod(manager), "none")
        } else {
            state <- if (identical(omic, "proteomics")) {
                # a run with the RUV step saves its table as `ruv_corrected`: the newer of the two is the run's
                Find(function(name) name %in% c("normalized", "ruv_corrected"),
                    rev(as.character(unlist(manager$.context$snapshot$state_history))))
            } else paste0(omicsDeclarationBindings()[[omic]]$prefix, "_normalized")
            values <- manager$.context$snapshot$step_provenance[[state]]$values
            values$normalisation_method %||% values$norm_method
        }
        if (is.character(method) && length(method) == 1L && !is.na(method) && nzchar(method)) method
    }, error = function(error) NULL)
}

#' Whether the correlation filter's last step was Skip, from the state history; NA where it cannot be read. The omics
#' other than proteomics have a `correlation_filtered` state only after Apply (Skip returns to the run's result first);
#' proteomics has one after both, and Skip's says so.
#' @noRd
omicNormFilterWasSkipped <- function(manager, omic) {
    if (!inherits(manager, "DIAStateAdapter")) return(NA)
    tryCatch({
        history <- diaStateHistory(manager)
        if (!identical(omic, "proteomics")) {
            !paste0(omicsDeclarationBindings()[[omic]]$prefix, "_correlation_filtered") %in% history
        } else if ("correlation_filtered" %in% history) {
            isTRUE(readDIAStateMetadata(manager, getDIAStateReference(manager, "correlation_filtered"))$config$skipped)
        } else NA
    }, error = function(error) NA)
}

#' What the run did: the table's size and the method, then the unwanted variation removed.
#' @return A character vector, empty when nothing is known.
#' @noRd
omicNormRunFacts <- function(workflowData, normData, omic) {
    manager <- shiny::isolate(workflowData$state_manager)
    noun <- if (identical(omic, "proteomics")) "protein" else if (identical(omic, "transcriptomics")) "gene" else
        omicsDeclarationBindings()[[omic]]$feature_noun
    size <- omicNormTableSize(manager, omic, if (identical(omic, "proteomics"))
        normData$ruv_normalized_obj %||% normData$normalized_protein_obj else normData$post_norm_obj)
    method <- omicNormRecordedMethod(manager, omic)
    words <- if (!is.null(method)) switch(method, cyclicloess = "normalised with Cyclic Loess",
        quantile = "normalised with Quantile", none = "with no between-sample normalisation", tmm = "normalised with TMM")
    first <- if (!is.null(size)) sprintf("%d %ss in %d samples%s.", size$features, noun, size$samples,
        if (is.null(words)) "" else paste0(", ", words))
    c(first, if (!omicNormRuvOutOfDate(manager, omic)) omicNormRuvFacts(normData, omic))
}

#' On DIA with limpa the factors belong to the table only while it is the RUV step's own state: after Reset, a filter
#' applied again, a quality control change or a new import, an earlier run's sentence is not this table's.
#' @noRd
omicNormRuvOutOfDate <- function(manager, omic) {
    identical(omic, "proteomics") && identical(tryCatch(manager$workflow_type, error = function(e) NULL), "DIA_LIMPA") &&
        !isTRUE(tryCatch(manager$current_state, error = function(e) NULL) %in% c("ruv_covariates", "ruv_corrected"))
}

#' The entity of the current table, or NULL where it cannot be read.
#' @noRd
omicNormHeadId <- function(manager) {
    tryCatch(getWorkflowStateReference(manager)$entity_id, error = function(e) NULL)
}

#' The sentence on unwanted variation: the factors removed, or that the run's count was 0 (DRAFT wording, VAL-41).
#' NULL where RUV was not run, failed or its count is not known.
#' @noRd
omicNormRuvFacts <- function(normData, omic) {
    factors <- function(k) sprintf("%d factor%s", as.integer(k), if (k == 1) "" else "s")
    known <- function(k) is.numeric(k) && length(k) == 1L && !is.na(k) && k > 0
    zero <- omicNormRuvZeroAssays(normData$ruv_design_result %||% normData$ruv_record_result)
    nothing <- "Unwanted variation (RUV): no factor was found, so nothing was removed."
    if (identical(omic, "proteomics")) {
        k <- normData$best_k
        controls <- normData$control_genes_index
        if (!known(k)) return(if (length(zero)) nothing)
        return(sprintf("Unwanted variation (RUV): %s%s.", factors(k), if (length(controls) && sum(controls, na.rm = TRUE) > 0)
            sprintf(" estimated from %d control proteins", sum(controls, na.rm = TRUE)) else ""))
    }
    results <- normData$ruv_optimization_results
    k <- Filter(known, lapply(results, function(result) if (is.list(result)) result$best_k))
    zero <- setdiff(zero, names(k))
    if (!length(k)) {
        assays <- (normData$ruv_design_result %||% normData$ruv_record_result)$assays
        if (!length(zero)) return(NULL)
        if (length(zero) == length(assays)) return(nothing)
    }
    each <- vapply(k, factors, "")
    removed <- if (length(each) == 1L && !length(zero)) each else if (length(each)) paste(sprintf("%s in %s", each, names(k)), collapse = ", ")
    sprintf("Unwanted variation (RUV): %s.", paste(c(removed, sprintf("in %s: no factor found", zero)), collapse = ", "))
}

#' The assays of a run's RUV result whose estimated factor count was 0, so nothing was removed from them. A skipped RUV
#' step, the batch designs, a typed number of factors and a count that is not recorded are not such a result.
#' @param result `omicNormRuvDesignResult`'s value, or NULL.
#' @return Assay names (`"all"` for proteomics and transcriptomics), possibly empty.
#' @noRd
omicNormRuvZeroAssays <- function(result) {
    if (is.null(result) || isTRUE(result$design %in% c("none", RUV_BATCH_DESIGNS)) || identical(result$k_rule, "user")) {
        return(character())
    }
    names(Filter(function(assay) isFALSE(assay$applied) && identical(as.integer(unlist(assay$k_estimate)), 0L),
        result$assays))
}

#' The correlation filter's line: skipped, or applied with its threshold and the samples before and after.
#' @noRd
omicNormFilterFact <- function(workflowData, normData, omic, skipped) {
    if (skipped) return("Correlation filter: skipped, every sample kept.")
    threshold <- if (identical(omic, "proteomics")) normData$correlation_threshold else
        normData$ruv_run_inputs$min_pearson_correlation_threshold
    manager <- shiny::isolate(workflowData$state_manager)
    before <- omicNormTableSize(manager, omic, if (identical(omic, "proteomics"))
        normData$ruv_normalized_obj %||% normData$normalized_protein_obj else normData$ruv_corrected_obj %||% normData$post_norm_obj)
    after <- omicNormTableSize(manager, omic, normData$correlation_filtered_obj)
    paste0("Correlation filter: applied", if (is.numeric(threshold) && length(threshold) == 1L) paste(" at", format(threshold)),
        ".", if (!is.null(before) && !is.null(after)) sprintf(" %d samples before, %d after.", before$samples, after$samples))
}

# ------------------------------------------------------------------------------------------------
# What the correlation filter would remove, before Apply.
# ------------------------------------------------------------------------------------------------

#' Each tested sample's best correlation with another sample of its group, which is what the filter judges: it stays when
#' one of its pairs reaches the threshold. Only samples in a counted pair are here; one whose pairs have no computable
#' correlation gets -Inf (no threshold keeps it).
#' @param pairs `pearsonCorForSamplePairs()`'s table.
#' @param sample_column The sample id column; the pairs' columns are `<name>.x` and `<name>.y`.
#' @param skip Samples whose pairs the filter does not count.
#' @return A named numeric vector.
#' @noRd
omicsBestCorrelation <- function(pairs, sample_column, skip = character()) {
    columns <- paste0(sample_column, c(".x", ".y"))
    if (is.null(pairs) || !all(c(columns, "pearson_correlation") %in% names(pairs))) return(numeric())
    x <- as.character(pairs[[columns[[1L]]]])
    y <- as.character(pairs[[columns[[2L]]]])
    counted <- !(x %in% skip | y %in% skip)
    x <- x[counted]
    y <- y[counted]
    r <- pairs$pearson_correlation[counted]
    samples <- unique(c(x, y))
    vapply(stats::setNames(samples, samples), function(sample) {
        values <- r[(x == sample | y == sample) & is.finite(r)]
        if (length(values)) max(values) else -Inf
    }, numeric(1))
}

#' What the filter judges in one table: its samples, those that hold a value, and the tested samples' best correlations.
#' Proteomics keeps every sample that is in no pair; lipidomics and metabolomics also drop a sample without any value
#' and do not count its pairs (`omicsCorrelationFilterWithinAssay()`).
#' @param object The table's object. @param pairs The pairs of its tables. @param omic The omic.
#' @return A list of `list(samples, valued, best)`, one per assay, named by assay.
#' @noRd
omicsFilterPreviewAssays <- function(object, pairs, omic) {
    if (identical(omic, "proteomics")) {
        samples <- setdiff(names(object@protein_quant_table), object@protein_id_column)
        return(list(list(samples = samples, valued = samples, best = omicsBestCorrelation(pairs, object@sample_id))))
    }
    binding <- omicsDeclarationBindings()[[omic]]
    assays <- methods::slot(object, binding$data_slot)
    # The assays are matched to the tables as `omicsCorrelationFilterWithinAssay()` matches them.
    by_name <- !is.null(names(pairs)) && all(nzchar(names(pairs))) && !is.null(names(assays))
    design <- as.character(object@design_matrix[[object@sample_id]])
    stats::setNames(lapply(seq_along(assays), function(i) {
        table <- if (by_name) pairs[[names(assays)[[i]]]] else if (i <= length(pairs)) pairs[[i]]
        here <- intersect(design, colnames(assays[[i]]))
        valued <- here[vapply(here, function(s) any(is.finite(assays[[i]][[s]])), logical(1))]
        list(samples = here, valued = valued, best = omicsBestCorrelation(table, object@sample_id, skip = setdiff(here, valued)))
    }), names(assays) %||% rep("", length(assays)))
}

#' The preview of a saved table, from the filter's own pairs: the same kernel, grouping and table as Apply. Nothing is
#' saved and nothing is recorded.
#' @param source The saved table the filter would read.
#' @param group The grouping variable of the filter.
#' @return `list(assays = <omicsFilterPreviewAssays()>)`.
#' @noRd
omicsFilterPreview <- function(manager, omic, source, group) {
    if (identical(omic, "proteomics")) {
        operation <- diaPearsonPairsOperation()
        object <- readDIAExecutionComponents(manager, source, fields = operation$fields)
        pairs <- operation$kernel(object, diaPearsonPairsParameters(group), NULL)
    } else {
        binding <- omicsDeclarationBindings()[[omic]]
        object <- readWorkflowOmicsState(binding, manager, source)
        pairs <- omicsPearsonPairsOperation(binding)$kernel(object, list(correlation_group = group), NULL)
    }
    list(assays = omicsFilterPreviewAssays(object, pairs, omic))
}

#' What a threshold would do: a sample is removed when no table holds it with a value after the samples that fail there
#' are taken out.
#' @return `list(removed, partly, samples, all, highest, lowest, lowest_sample, lowest_assay)`, or NULL with no table.
#'   `highest` and `lowest` are NA when no sample is tested.
#' @noRd
omicsFilterEffect <- function(preview, threshold) {
    assays <- preview$assays
    if (!length(assays) || length(threshold) != 1L || is.na(threshold)) return(NULL)
    samples <- unique(unlist(lapply(assays, `[[`, "samples"), use.names = FALSE))
    if (!length(samples)) return(NULL)
    below <- lapply(assays, function(a) names(a$best)[a$best < threshold])
    kept <- unlist(Map(function(a, low) setdiff(a$valued, low), assays, below), use.names = FALSE)
    removed <- setdiff(samples, kept)
    labels <- names(assays) %||% rep("", length(assays))
    partly <- unlist(Map(function(low, label) {
        here <- setdiff(low, removed)
        if (length(here)) sprintf("%s (%s)", here, label)
    }, below, labels), use.names = FALSE)
    every <- unlist(unname(lapply(assays, `[[`, "best")))
    if (!length(every)) every <- c(`none` = NA_real_)
    lowest <- which.min(every)
    lowest <- if (length(lowest)) lowest else 1L
    tested <- lengths(lapply(assays, `[[`, "best"))
    list(removed = removed, partly = as.character(partly), samples = length(samples), all = !length(setdiff(samples, removed)),
        highest = max(every), lowest = every[[lowest]], lowest_sample = if (sum(tested)) names(every)[[lowest]] else NA_character_,
        lowest_assay = if (length(assays) > 1L && sum(tested)) rep(labels, tested)[[lowest]] else "")
}

#' The sentences beside Apply and Skip.
#' @noRd
omicsFilterEffectText <- function(effect, threshold) {
    if (is.null(effect)) return(NULL)
    if (effect$all) {
        keeps <- floor(effect$highest * 20) / 20
        return(sprintf("At %s every sample would be removed, so Apply would change nothing. %s", format(threshold),
            if (is.finite(keeps) && keeps >= 0) sprintf("A threshold of %s or lower keeps samples.", format(keeps))
            else "No threshold keeps a sample; use Skip."))
    }
    n <- length(effect$removed)
    paste(c(
        if (!n) sprintf("At %s no sample would be removed.", format(threshold)) else sprintf(
            "At %s: %s would be removed (%d of %d).", format(threshold), paste(effect$removed, collapse = ", "), n,
            effect$samples),
        if (length(effect$partly)) sprintf("Would lose its values in one table: %s.", paste(effect$partly, collapse = ", ")),
        if (is.finite(effect$lowest)) sprintf("Lowest in your data: %s (%s%s, its best correlation within its group).",
            format(floor(effect$lowest * 1000) / 1000), effect$lowest_sample,
            if (nzchar(effect$lowest_assay)) paste0(" in ", effect$lowest_assay) else "")
        else if (!is.na(effect$lowest_sample)) sprintf("No correlation could be computed for %s.", effect$lowest_sample)
        else "No sample has another of its group to compare with."), collapse = " ")
}

#' The preview of the table the filter would read now, or NULL while it is not there. On a managed session the worker
#' computes it as a picture (it saves nothing and no press waits for it); a failure only leaves the sentence out.
#' @noRd
registerOmicNormFilterPreview <- function(input, session, workflowData, normData, omic) {
    held <- new.env(parent = emptyenv())
    source <- shiny::reactive({
        if (!isTRUE(normData$normalization_complete) || isTRUE(normData$correlation_filtering_complete)) return(NULL)
        # The table is not the run's last one before the run has ended.
        if (omicNormRunGoing(workflowOmicsManagedActions(omic))) return(NULL)
        workflowData$state_update_trigger
        manager <- workflowData$state_manager
        if (!inherits(manager, "DIAStateAdapter")) return(NULL)
        tryCatch(if (identical(omic, "proteomics")) {
            withDIAStateScope(manager, function() diaCorrelationSource(manager, shiny::isolate(shiny::reactiveValuesToList(normData))))
        } else normData$ruv_corrected_obj %||% normData$post_norm_obj, error = function(error) NULL)
    })
    # A preview that fails is only not shown: an error let through here would end the session.
    shiny::reactive(tryCatch({
        table <- source()
        if (!isSavedWorkflowReference(table)) return(NULL)
        group <- getProtNormRuvGroupingVariable(input$ruv_grouping_variable)
        key <- paste0("filter-preview-", digest::digest(list(table$entity_id, group), algo = "sha256"))
        manager <- workflowData$state_manager
        runner <- workflowOmicsManagedActions(omic)
        value <- if (is.null(runner)) {
            held[[key]] %||% (held[[key]] <- tryCatch(withWorkflowStateScope(manager, function()
                omicsFilterPreview(manager, omic, table, group)), error = function(error) list(message = conditionMessage(error))))
        } else {
            application <- workflowSessionApplication(session)
            # Another module's action holds the application: the runner cannot queue behind it, so ask again shortly.
            if (!is.null(application$active) && is.null(shiny::isolate(runner$step$active()))) {
                shiny::invalidateLater(500, session)
                NULL
            } else workflowOmicsDisplay(runner, key, omicsFilterPreviewOperation(omic), list(state = table, group = group))
        }
        if (is.null(value$message)) value
    }, error = function(error) NULL))
}

#' The bar where the page holds only a loaded table, on which the filter cannot run (DRAFT wording).
#' @noRd
omicNormNoFilterText <- function() {
    # why, and the way on, are the sentences of the buttons that are off
    "No correlation filter step can be done here."
}

#' Whether a Normalisation run is going on the omic's runner (its press to the end of its last step).
#' @noRd
omicNormRunGoing <- function(runner) is.function(runner$sequence) && isTRUE(runner$sequence())

#' The registered name of an omic's preview action.
#' @noRd
omicsFilterPreviewOperation <- function(omic) {
    paste0(if (identical(omic, "proteomics")) "normalization" else omicsDeclarationBindings()[[omic]]$prefix, "_filter_preview")
}

# ------------------------------------------------------------------------------------------------
# The server.
# ------------------------------------------------------------------------------------------------

#' The operation of a runner's active step; empty when the step does not name one.
#' @noRd
omicNormStepOperation <- function(action) if (is.list(action)) action$operation %||% "" else ""

#' An output that never gets a value keeps a turning circle, so each starts empty; the handlers replace these at their
#' press. Proteomics' own server registers after this, so what it shows from the start is kept.
#' @noRd
registerOmicNormStartValues <- function(output, proteomics) {
    output$correlation_removed_samples <- shiny::renderUI(NULL)
    if (proteomics) {
        output$final_qc_heading <- shiny::renderText("")
        output$correlation_filter_summary <- shiny::renderText("")
        output$ruv_covariates_summary <- shiny::renderText("")
    } else output$norm_method_note <- shiny::renderUI(NULL)
}

#' The page's bar, button owners, card and what the shell's next line reads. Registered after the omic's own server, so
#' that the omic's runner is installed.
#' @param norm The omic's `norm` group.
#' @noRd
registerOmicNormPage <- function(input, output, session, workflowData, normData, omic, norm,
                                 toggle = shinyjs::toggleState, show = shinyjs::toggle, mark = shinyjs::toggleClass) {
    has_filter <- "correlation_filter" %in% norm$plot_tabs
    run_label <- omicNormRunLabel(norm)
    proteomics <- identical(omic, "proteomics")
    limpa <- shiny::reactive({
        workflowData$state_update_trigger
        proteomics && identical(tryCatch(workflowData$state_manager$workflow_type, error = function(error) NULL), "DIA_LIMPA")
    })
    normalised <- shiny::reactive(isTRUE(normData$normalization_complete))
    filtered <- shiny::reactive(isTRUE(normData$correlation_filtering_complete))
    # A run did not finish and the earlier result went with it (`omicNormForgetLostResult`).
    unfinished <- shiny::reactive(isTRUE(normData$run_unfinished))
    # ... and why, where the last run gave a reason: the reason says what to do, so nothing is added to it.
    unfinished_text <- shiny::reactive({
        reason <- normData$run_reason
        if (length(reason) && nzchar(reason)) paste("The last run did not finish. Reason:", reason)
    })
    failed <- shiny::reactive(isTRUE(workflowData$ruv_run_failed))
    # The stopped run asked for RUV, but something else failed (`omicsRuvRunStopped`).
    other_cause <- shiny::reactive(failed() && !limpa() && isFALSE(normData$ruv_run_cause))
    owed <- shiny::reactive({
        workflowData$ruv_correction_selected
        workflowData$state_update_trigger
        limpa() && normalised() && (failed() || protNormRuvPendingForDa(workflowData))
    })
    # The step of this omic that holds Run, a step of it that is not the filter's preview, and a step of any tab that a
    # saving press would have to wait for.
    active_step <- shiny::reactive({
        runner <- workflowOmicsManagedActions(omic)
        action <- if (!is.null(runner) && is.function(runner$step$active)) runner$step$active()
        if (!is.null(action)) omicNormStepOperation(action)
    })
    own_step <- shiny::reactive({
        operation <- active_step()
        if (!is.null(operation) && !grepl("filter[-_]preview$", operation)) operation
    })
    # From the press of Run to the end of its last step, whatever the steps are called.
    run_going <- shiny::reactive(omicNormRunGoing(workflowOmicsManagedActions(omic)))
    busy <- shiny::reactive({
        running <- workflowSessionRunningStep(session)
        if (!is.null(running) && !workflowManagedQuietStale(running$operation %||% "")) "A step is still running."
    })
    running <- shiny::reactive(run_going() || (!is.null(own_step()) && !workflowManagedQuietStale(own_step()) &&
        grepl("normali[sz]|_log2$|_itsd|tmm|_ruvs?$|pearson|ruv_covariates", own_step())))
    # Lipids, metabolites and RNA with only a loaded table: Run and Apply are off and say why, before they are pressed.
    loaded_only <- shiny::reactive({
        workflowData$state_update_trigger
        workflowData$tab_status
        if (proteomics || !normalised()) return(NULL)
        tryCatch(omicNormLoadedOnly(omicGuiConfig(omic)$binding$binding, workflowData$state_manager, normData),
            error = function(error) NULL)
    })
    # ... and then no filter step can be done either: nothing of the page asks for one.
    no_filter <- shiny::reactive(has_filter && !filtered() && !is.null(loaded_only()))
    preview <- if (has_filter) registerOmicNormFilterPreview(input, session, workflowData, normData, omic) else
        shiny::reactive(NULL)
    effect <- shiny::reactive(omicsFilterEffect(preview(), input$min_pearson_correlation_threshold))
    # Apply is the filled button only with the warning before a whole group is removed.
    fill_apply <- exists("omicsCorrelationGroupModal", mode = "function")

    # Proteomics asks the table itself: any protein table can be normalised (S-8), the steps left out are named. The
    # other omics end Quality control with a required step.
    qc_table <- shiny::reactive({
        workflowData$state_update_trigger
        workflowData$tab_status
        if (proteomics) protNormQcTable(workflowData$state_manager) else list(ready = NA, missing = character())
    })
    qc_done <- shiny::reactive({
        workflowData$state_update_trigger
        ready <- qc_table()$ready
        if (!is.na(ready)) return(ready)
        status <- workflowData$tab_status$quality_control
        is.null(status) || identical(status, "complete")
    })
    main <- shiny::reactive({
        if (running() || (!normalised() && !qc_done())) return("")
        if (!normalised() || (failed() && !limpa())) return("run_normalization")
        if (has_filter && !filtered()) return(if (fill_apply && is.null(loaded_only())) "apply_correlation_filter" else "")
        if (owed()) return("apply_ruv_covariates")
        ""
    })
    state <- shiny::reactive({
        if (running()) return("running")
        if (failed() && (!limpa() || filtered())) return("refused")
        if (!normalised()) return(if (qc_done()) "ready" else "not_ready")
        if (no_filter()) return("done")
        if (has_filter && !filtered()) return(if (isTRUE(effect()$all)) "empty" else "filter")
        if (owed()) "ruv" else "done"
    })

    buttons <- list(
        run_normalization = list(label = run_label, reason = function() {
            if (!is.null(active_step()) || !is.null(busy())) "A step is still running." else
                if (!normalised() && !qc_done()) "Quality control is not finished." else loaded_only()
        }),
        # Apply, Skip and Compute are not shown before the run, and a button that is not shown gives no reason.
        apply_correlation_filter = list(label = "Apply Correlation Filter",
            reason = function() if (normalised()) busy() %||% loaded_only()),
        skip_correlation_filter = list(label = "Skip the correlation filter",
            reason = function() if (normalised()) busy() %||% loaded_only()),
        apply_ruv_covariates = list(label = "Compute RUV-III Covariates", reason = function() {
            if (!normalised() || !limpa()) NULL else if (!is.null(own_step())) "A step is still running."
            else if (!filtered()) "Apply or skip the correlation filter first." else busy()
        }))
    if (!has_filter) buttons[c("apply_correlation_filter", "skip_correlation_filter")] <- NULL
    if (!proteomics) buttons$apply_ruv_covariates <- NULL
    if (!"actions" %in% names(norm$panels)) buttons$run_normalization <- NULL
    if ("export" %in% names(norm$panels)) buttons[[norm$panels$export$button]] <- list(
        label = norm$panels$export$label %||% "Export Normalised Data",
        # Proteomics exports the correlation-filtered table; the other omics export from the normalised one.
        reason = function() {
            if (run_going()) "A step is still running." else if (!normalised()) "Run the normalisation first."
            else if (proteomics && !filtered()) "Apply or skip the correlation filter first."
        })
    # One call per button, each with its own values: a loop's variable would be read late, when the last one holds it.
    off <- lapply(stats::setNames(nm = names(buttons)), function(button) {
        force(button)
        registerOmicAction(session, button, buttons[[button]]$reason, buttons[[button]]$label, output, toggle)
    })
    # The sentence of a button while it is off: the bar then says neither Ready nor what to press.
    said <- function(button) if (!is.null(off[[button]])) off[[button]]()
    if ("actions" %in% names(norm$panels)) {
        registerOmicAction(session, "reset_normalization", function() {
            if (!normalised() && !isTRUE(normData$ruv_run_stopped) && is.null(normData$post_filter_obj)) {
                "Nothing to reset: the normalisation has not been run."
            }
        }, "Reset to Pre-Normalisation", output, toggle)
    }

    shiny::observe({
        # Read so that the state is sent again once the buttons are drawn: a message sent before that is lost.
        for (button in names(buttons)) input[[button]]
        on <- normalised()
        if (has_filter) {
            show(id = "apply_correlation_filter-slot", condition = on)
            show(id = "skip_correlation_filter-slot", condition = on)
            show(id = "filter_step", condition = on)
        }
        if (proteomics) show(id = "apply_ruv_covariates-slot", condition = on && limpa())
        for (button in names(buttons)) mark(id = paste0(button, "-slot"), class = "omic-main",
            condition = identical(main(), button))
        mark(id = "result_card", class = "omic-card-refused", condition = failed())
    })
    # After a finished run the button says that pressing it runs again.
    if (!identical(omic, "transcriptomics") && "actions" %in% names(norm$panels)) shiny::observe({
        shiny::updateActionButton(session, "run_normalization",
            label = paste0(run_label, if (normalised()) " again"), icon = shiny::icon("play"))
    })

    # G4-12: a finished run opens on the PCA.
    shiny::observeEvent(normData$normalization_complete, {
        if (isTRUE(normData$normalization_complete)) shiny::updateTabsetPanel(session, "norm_qc_tabs", selected = "PCA")
    }, ignoreInit = TRUE)
    # The session line names a file made from the table as it was: it goes at any press that changes the table, and when
    # the normalisation is gone (Reset, Undo, a new import).
    forget <- function() if (length(shiny::isolate(normData$session_saved))) normData$session_saved <- NULL
    lapply(c("run_normalization", "apply_correlation_filter", "skip_correlation_filter", "apply_ruv_covariates",
        "reset_normalization"), function(button) shiny::observeEvent(input[[button]], forget()))
    # "Undone" only where a press of Reset took the normalisation away: the press is remembered until the flush it
    # arrived in has ended, which is when the reset has run or done nothing.
    undone <- shiny::reactiveVal(FALSE)
    reset <- new.env(parent = emptyenv())
    reset$pressed <- FALSE
    shiny::observeEvent(input$reset_normalization, {
        reset$pressed <- TRUE
        normData$run_unfinished <- FALSE
        session$onFlushed(function() reset$pressed <- FALSE, once = TRUE)
    })
    shiny::observeEvent(normData$normalization_complete, {
        if (isTRUE(normData$normalization_complete)) {
            undone(FALSE)
            normData$run_unfinished <- FALSE
        } else {
            if (reset$pressed) undone(TRUE)
            forget()
        }
    })
    # A loaded session replaces the data: nothing of the run before it is left to say.
    shiny::observeEvent(list(workflowData$design_session_loaded, workflowData$native_session_restored,
        workflowData$session_norm_tab, workflowData$omics_session_loaded), {
        # Proteomics clears its own marker at its load.
        if (!proteomics) workflowData$ruv_run_failed <- FALSE
        normData$run_unfinished <- FALSE
        normData$run_reason <- NULL
    }, ignoreInit = TRUE)
    # The double protein IDs belong to the table the run read: once quality control changes it, the message goes.
    table_id <- shiny::reactive({
        workflowData$state_update_trigger
        workflowData$tab_status
        omicNormHeadId(workflowData$state_manager)
    })
    refused_on <- NULL
    shiny::observeEvent(normData$run_reason, refused_on <<- shiny::isolate(table_id()), ignoreNULL = FALSE)
    shiny::observeEvent(table_id(), if (proteomics && any(grepl(protNormDuplicateIdText(), normData$run_reason, fixed = TRUE)) &&
            !identical(table_id(), refused_on)) {
        normData$run_reason <- NULL
        normData$run_unfinished <- FALSE
    }, ignoreNULL = FALSE)
    # A new file or an earlier step undone: nothing of this page's Reset is left to say.
    shiny::observe(if (!qc_done()) {
        undone(FALSE)
        normData$run_unfinished <- FALSE
        normData$run_reason <- NULL
    })

    # The state history says whether the last filter step was Skip; where it cannot be read, the omics other than
    # proteomics keep the table itself at Skip, and proteomics records no threshold, or 0.
    skipped <- shiny::reactive({
        if (!filtered()) return(FALSE)
        workflowData$state_update_trigger
        said <- omicNormFilterWasSkipped(workflowData$state_manager, omic)
        if (!is.na(said)) said else if (proteomics) !isTRUE(normData$correlation_threshold > 0) else
            identical(normData$correlation_filtered_obj, normData$ruv_corrected_obj %||% normData$post_norm_obj)
    })
    steps <- shiny::reactive(if (limpa() && (owed() || isTRUE(workflowData$ruv_correction_selected))) 3L else 2L)

    output$bar_status <- shiny::renderUI({
        now <- state()
        threshold <- input$min_pearson_correlation_threshold
        switch(now,
            running = omicBarStatusUi("running", "Other buttons are paused until it has finished."),
            refused = omicBarStatusUi("refused", if (other_cause()) omicNormNotFinishedText(normData$run_reason) else paste(c(
                "The correction for unwanted variation was not applied.",
                if (!limpa() && length(normData$run_reason)) paste("Reason:", normData$run_reason)), collapse = " ")),
            not_ready = omicBarStatusUi("not_ready", "Quality control is not finished.", off = said("run_normalization")),
            ready = omicBarStatusUi("ready", paste(c(if (unfinished()) unfinished_text() %||%
                "The last run did not finish. Run it again." else "Not run yet.",
                # while a step runs, the list of steps is not settled
                if (is.null(said("run_normalization"))) protNormNotAppliedText(qc_table()$missing)), collapse = " "),
                off = said("run_normalization")),
            # That the filter or the factors are owed stays said while their button is off.
            filter = {
                held <- !is.null(said("apply_correlation_filter"))
                omicBarStatusUi(if (held) "not_ready" else "ready",
                    paste(c("The correlation filter is neither applied nor skipped yet.",
                        omicsFilterEffectText(effect(), threshold)), collapse = " "),
                    if (!held) sprintf("Step 1 of %d done", steps()))
            },
            empty = omicBarStatusUi("attention", omicsFilterEffectText(effect(), threshold)),
            ruv = {
                held <- !is.null(said("apply_ruv_covariates"))
                omicBarStatusUi(if (held) "not_ready" else "ready", "The RUV factors are not computed yet.",
                    if (!held) "Step 2 of 3 done")
            },
            done = omicBarStatusUi("done", if (!has_filter) NULL else if (no_filter()) omicNormNoFilterText() else if (skipped())
                "Correlation filter skipped: every sample is kept." else "Correlation filter applied."))
    })

    output$norm_card <- shiny::renderUI({
        head <- function(headline, ...) shiny::tagList(shiny::tags$h3(headline),
            lapply(Filter(Negate(is.null), list(...)), shiny::tags$p))
        # The table is normalised before the run ends, and before it is normalised the run is already going.
        if (running()) return(head(if (run_going()) "Normalisation is running" else "A step is running",
            "The result appears here when it has finished."))
        if (other_cause()) return(head("No result yet", omicNormNotFinishedText(normData$run_reason),
            "The plots appear below after the normalisation."))
        if (failed()) return(head("Not done: the correction for unwanted variation (RUV) could not be applied",
            paste0("Nothing was saved for it. Change the RUV settings or choose no removal, then ",
                if (limpa() && normalised()) "press Compute RUV-III Covariates" else "run again", ". ",
                if (!limpa() && length(normData$run_reason)) paste("Reason:", normData$run_reason) else
                    "The reason is in the log.")))
        if (!normalised()) {
            can_run <- qc_done() && is.null(said("run_normalization"))
            plots <- "The plots appear below after the normalisation."
            left_out <- if (can_run) protNormNotAppliedText(qc_table()$missing)
            if (unfinished()) return(head("No result yet",
                unfinished_text() %||% paste(c("The last run did not finish.", if (can_run) "Run it again."),
                    collapse = " "), left_out, plots))
            return(head(if (undone()) paste0("Undone.", if (can_run)
                sprintf(" Press %s to run this step again.", run_label)) else "No result yet",
                left_out, paste0(plots, if (can_run) sprintf(" Press %s.", run_label))))
        }
        facts <- c(omicNormRunFacts(workflowData, normData, omic), if (!has_filter) NULL else if (no_filter())
            "Correlation filter: not applied." else if (!filtered())
            "Correlation filter: neither applied nor skipped yet." else
            omicNormFilterFact(workflowData, normData, omic, skipped()))
        if (length(qc_table()$missing)) facts <- c(facts, sprintf("Not applied in this analysis: %s.",
            paste(qc_table()$missing, collapse = ", ")))
        do.call(head, c(list("Normalisation done"), as.list(facts)))
    })
    output$session_saved <- shiny::renderUI({
        if (length(normData$session_saved)) shiny::tags$p(omicNormSessionSavedText(normData$session_saved, omic))
    })

    shiny::observe({
        now <- state()
        value <- list(state = switch(now, empty = "refused", now), button = run_label)
        if (no_filter()) value$loaded <- TRUE
        if (identical(now, "refused") && !limpa() && !other_cause()) value$variant <- "ruv"
        if (identical(now, "empty")) {
            keeps <- floor(effect()$highest * 20) / 20
            value$variant <- "empty"
            value$threshold <- if (is.finite(keeps) && keeps >= 0) keeps else NA_real_
        }
        setOmicPageState(workflowData, "normalization", value)
    })
    invisible(NULL)
}
