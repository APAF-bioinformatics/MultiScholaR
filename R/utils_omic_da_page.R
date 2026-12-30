# The Differential abundance / expression page's action bar and result card, on the shared page parts
# (utils_page_frame.R). One owner per button: nothing else disables or enables these three. ALL WORDING IS A PROPOSAL.

# The number boxes of the tab: the usual range under each, and only what the analysis or its table cannot use is refused.
#' @noRd
omicDaBoxSpecs <- function(da) {
    list(da_q_val_thresh = da$threshold, treat_lfc_cutoff = da$lfc,
        heatmap_top_n = if ("heatmap" %in% names(da$tabs)) list(label = da$nouns[["top_n"]], value = 50, min = 10, max = 500),
        table_max_rows = list(label = if (is.null(da$plugins)) "Max Rows:" else "Rows per page:",
            value = da$views$table$max_rows, min = 100, max = 10000))
}

#' Why a number box cannot be used, or NULL. Proteomics' table and heat map are read from the saved result, which takes a
#' threshold from 0 to 1, a cutoff of 0 or more and from 1 to 10000 heat map rows.
#' @param proteomics TRUE on the proteomics tab.
#' @noRd
omicDaBoxProblem <- function(name, value, proteomics) {
    if (is.null(value)) return(NULL)
    switch(name,
        da_q_val_thresh = if (proteomics) omicNumberProblem(value, at_least = 0, at_most = 1),
        treat_lfc_cutoff = omicNumberProblem(value, at_least = if (proteomics) 0),
        heatmap_top_n = if (proteomics) omicNumberProblem(value, at_least = 1, at_most = 10000, whole = TRUE) else
            omicNumberProblem(value, whole = TRUE, empty_ok = TRUE),
        # proteomics' table takes an emptied box as 25 rows and clamps the rest
        table_max_rows = if (!proteomics) omicNumberProblem(value, at_least = 0, empty_ok = TRUE))
}

#' Why Run cannot use the two boxes it reads, or NULL. Transcriptomics' run reads neither an empty nor a negative box as
#' an error, so nothing is refused there.
#' @noRd
omicDaRunBoxProblem <- function(input, da, binding) {
    if (identical(binding$omic_type, "transcriptomics")) return(NULL)
    for (name in c("da_q_val_thresh", "treat_lfc_cutoff")) {
        problem <- omicDaBoxProblem(name, input[[name]], is.null(binding))
        if (!is.null(problem)) return(paste0(sub(":$", "", omicDaBoxSpecs(da)[[name]]$label), ": ", problem))
    }
    NULL
}

#' The line under each number box.
#' @noRd
registerOmicDaBoxLines <- function(output, input, da, binding) {
    proteomics <- is.null(binding)
    refuses <- !identical(binding$omic_type, "transcriptomics")
    specs <- Filter(Negate(is.null), omicDaBoxSpecs(da))
    lapply(names(specs), function(name) {
        spec <- specs[[name]]
        output[[paste0(name, "_line")]] <- shiny::renderUI({
            value <- input[[name]]
            if (is.null(value)) return(NULL)
            problem <- if (refuses) omicDaBoxProblem(name, value, proteomics)
            if (!is.null(problem)) return(shiny::tags$span(class = "help-block text-danger", problem))
            shiny::helpText(omicNumberHint(value, spec$min, spec$max, spec$value))
        })
    })
}

#' Why Run cannot be pressed, as sentences, or NULL. Proteomics (`binding` NULL): the loaded table and the steps that
#' stop a run. The other omics: the running step (a quiet picture of the same omic does not count), then what the press
#' itself would refuse.
#' @noRd
omicDaRunReason <- function(session, tab, workflowData, da, binding, input = NULL) {
    workflowData$state_update_trigger
    workflowData$tab_status
    if (is.null(binding)) {
        blocker <- omicDaPluginRunBlocker(workflowData)
        if (!is.null(blocker)) return(blocker)
        # the next line names the one step that is missing; the reason here names none
        if (is.null(tab$current_s4_object)) return("No normalised data is loaded yet.")
        # one reason: without a saved comparison nothing else is checked, as in the other omics (29 Dec 2026)
        if (!is.null(workflowData) && !NROW(workflowData$contrasts_tbl)) return(protDaNoComparisonText())
        return(omicDaPluginDesignRefusal(workflowData, input$formula_string) %||% omicDaRunBoxProblem(input, da, NULL))
    }
    busy <- workflowDaBusyText(omicDaHoldingStep(session, binding$omic_type))
    if (!is.null(busy)) return(busy)
    data <- tryCatch(omicDaRunData(tab, workflowData, da, binding), error = function(error) {
        logger::log_warn(sprintf("   The DA tab could not read the head state: %s", conditionMessage(error)))
        list(refusal = "no_data")
    })
    if (identical(data$refusal, "no_samples")) return(omicDaNoSamplesText(omicDaTestedStateName(tab, workflowData, data)))
    if (identical(data$refusal, "not_normalised")) return(omicNormGuardTexts()$da)
    if (!is.null(data$refusal)) {
        if (identical(data$refusal, "filter_pending") || omicDaFilterPending(workflowData, binding)) {
            return(da$texts[["status_waiting"]])
        }
        return(omicDaNoSourceText(workflowData, da$source))
    }
    contrasts <- workflowData$contrasts_tbl
    if (is.null(contrasts) || nrow(contrasts) == 0) return(da$texts[["contrasts_none"]])
    refusal <- omicDaRunCheck(workflowData, da, binding, data$current, contrasts, input)$refusal
    if (!is.null(refusal)) return(paste0(sub("[. ]+$", "", refusal), "."))
    omicDaRunBoxProblem(input, da, binding)
}

#' A reason without the status panel's "[NOT READY]" label and line breaks.
#' @noRd
omicDaReasonWords <- function(text) {
    if (!is.null(text)) trimws(gsub("[[:space:]]+", " ", sub("^\\s*\\[[A-Z ]+\\]", "", paste(text, collapse = " "))))
}

#' The page's state: `running` (this analysis), `refused` (the last run, on unchanged data), `unsaved` (the last run's
#' results are not on disk: never `done`), `done`, `not_ready` or `ready`.
#' @noRd
omicDaPageState <- function(tab, workflowData, reason) {
    if (identical(reason, workflowBusyTexts()$da)) return("running")
    refusal <- daRunState(tab)$refusal
    if (!is.null(refusal)) {
        workflowData$state_update_trigger
        # results that still hold stay "Done": the refusal is then a sentence of its own on the card
        if (identical(daRunSignature(workflowData), refusal$signature) && !isTRUE(tab$analysis_complete)) {
            return("refused")
        }
    }
    if (!is.null(daRunState(tab)$unsaved)) return("unsaved")
    if (isTRUE(tab$analysis_complete)) return("done")
    if (!is.null(reason)) "not_ready" else "ready"
}

#' What the page says it is in: `omicDaPageState()`, and for results of earlier data `variant = "outdated"`, with
#' `ready` only where Run can be pressed (`reason` is NULL).
#' @return `list(state, variant)`, without `variant` when there is none.
#' @noRd
omicDaShownState <- function(tab, workflowData, reason) {
    state <- omicDaPageState(tab, workflowData, reason)
    if (state == "unsaved") return(list(state = "refused", variant = "unsaved"))
    # a loaded session is what Run would test: the correlation filter of the project is not owed (C1)
    if (state %in% c("done", "ready", "not_ready") && omicDaOutdated(workflowData)) {
        return(list(state = if (is.null(reason)) "ready" else "not_ready", variant = "outdated"))
    }
    list(state = state)
}

#' Why differential results are out of date, for the card and the load message.
#' @noRd
omicDaOutdatedReason <- function() {
    "a normalisation, filter or RUV step was applied again, or the data changed, after this analysis"
}

#' Whether the state owner's stored differential results are of earlier data; read reactively, it follows the bus.
#' @noRd
omicDaOutdated <- function(workflowData) {
    workflowData$state_update_trigger
    workflowData$tab_status
    identical(workflowDaResultStatus(shiny::isolate(workflowData$state_manager)), "stale")
}

#' The status under "Details" of results of earlier data: no "Analysis Complete".
#' @noRd
omicDaOutdatedStatus <- function(status, workflowData) {
    if (is.null(workflowData) || !omicDaOutdated(workflowData)) return(status)
    sub("(\\[OK\\] )?Analysis [Cc]omplete\\.?", "Out of date: results of the earlier run", status)
}

#' The FDR threshold the card names for the results on the tab.
#' @noRd
omicDaShownQ <- function(tab, input) {
    results <- tab$da_results_list
    results$da_q_val_thresh %||% results$parameters$q_value %||% daRunState(tab)$shown$q %||% input$da_q_val_thresh
}

#' The card's count line of a saved result, which holds no counts of its own. Reading them the first time stores the
#' selection and publishes a state head, which moves the state bus: never call this while an output renders.
#' @return The line for the comparison shown, or NULL.
#' @noRd
omicDaSavedCounts <- function(tab, input) {
    results <- tab$da_results_list
    contrast <- input$table_contrast
    if (is.null(results) || !is.null(results$significant_counts)) return(NULL)
    q <- omicDaShownQ(tab, input)
    if (length(contrast) != 1L || !nzchar(contrast) || length(q) != 1L) return(NULL)
    lfc <- results$parameters$lfc %||% input$treat_lfc_cutoff
    found <- tryCatch(strsplit(diaDaSummaryStatsView(results, contrast, q, lfc %||% 0), "\n")[[1L]],
        error = function(error) NULL)
    shown <- grep("^(Total|Significant|Up-regulated|Down-regulated)", found, value = TRUE)
    if (length(shown)) paste0(contrast, ": ", paste(shown, collapse = "; "))
}

#' What was done, with the numbers, and the settings used. The counts of a proteomics run are those of the comparison
#' chosen at the results table (the numbers under Summary Statistics); the other omics' are each assay's.
#' @return `list(headline, settings)`.
#' @noRd
omicDaCardText <- function(state, tab, workflowData, da, input, counted = omicDaSavedCounts(tab, input)) {
    term <- omicDaTerm(da, TRUE)
    results <- tab$da_results_list
    if (state == "running") return(list(headline = paste0("Running ", tolower(term), ". Please wait...")))
    if (state == "unsaved") {
        refusal <- daRunState(tab)$refusal
        return(list(headline = "Results not saved", settings = paste(c(daRunState(tab)$unsaved,
            if (!is.null(results)) if (is.null(da$plugins)) "The results below are on this page only." else
                "The results below are from the earlier run.",
            if (!is.null(refusal) && identical(daRunSignature(workflowData), refusal$signature)) {
                paste0("The last run was not done: ", sub("[. ]+$", "", refusal$reason), ".")
            }), collapse = " ")))
    }
    if (state == "refused") {
        return(list(headline = "Not done", settings = paste0(
            sub("[. ]+$", "", daRunState(tab)$refusal$reason), ".",
            if (!is.null(results)) " The results below are from the earlier run.")))
    }
    refusal <- daRunState(tab)$refusal
    refused <- if (!is.null(refusal) && identical(daRunSignature(workflowData), refusal$signature)) {
        paste0("The last run was not done: ", sub("[. ]+$", "", refusal$reason), ".")
    }
    if (omicDaOutdated(workflowData)) {
        # the press is named only where Run can be pressed: "not_ready" has its own next step
        return(list(headline = "Out of date", settings = paste(c(paste0("Out of date: ", omicDaOutdatedReason(), "."),
            if (state %in% c("done", "ready")) paste0("Press '", omicDaRunLabel(da), "' again."),
            if (!is.null(results)) "The results below are from the earlier run.", refused), collapse = " ")))
    }
    if (is.null(results)) return(list(headline = "No result yet"))
    q <- omicDaShownQ(tab, input)
    lfc <- results$parameters$lfc %||% input$treat_lfc_cutoff
    formula <- daRunState(tab)$shown$formula
    settings <- paste(c(if (length(q) == 1L) paste("FDR threshold", format(q)),
        if (length(lfc) == 1L) paste("fold-change cutoff", format(lfc)),
        if (length(formula) == 1L) paste("formula", formula)), collapse = "; ")
    counts <- results$significant_counts
    lines <- if (!is.null(counts)) {
        sprintf("%s: %d up, %d down", names(counts), vapply(counts, \(x) as.integer(x$up), 1L),
            vapply(counts, \(x) as.integer(x$down), 1L))
    } else {
        counted
    }
    list(headline = paste(c(paste0(term, " finished"), lines), collapse = ". "),
        settings = paste(c(if (nzchar(settings)) paste0("Settings: ", settings, "."),
            if (!is.null(refused)) paste(refused, "These results are from the run before it."),
            omicDaComparisonsChangedText(tab, workflowData, da)), collapse = " "))
}

#' Said when the design's comparisons are no longer those the results on the tab were made from, else NULL. Proteomics'
#' saved result holds its own; the other omics' are those of the run of this session.
#' @noRd
omicDaComparisonsChangedText <- function(tab, workflowData, da) {
    results <- tab$da_results_list
    saved <- isDIAResultManifest(results)
    made <- if (saved) {
        c(results$contrasts$friendly_names, vapply(results$not_estimable, \(one) as.character(one$comparison), ""))
    } else {
        daRunState(tab)$shown$comparisons
    }
    present <- workflowData$contrasts_tbl
    # a design saved without comparisons had every pair tested, and still has none
    if (!length(made) || saved && isTRUE(results$comparisons_generated) && !NROW(present)) return(NULL)
    present <- if (!NROW(present)) character() else if (saved) {
        normaliseProtDaContrastsTable(present)$friendly_names
    } else {
        as.character(present$contrasts)
    }
    if (setequal(made, present)) return(NULL)
    sprintf(paste("The comparisons were changed on the Design step after this analysis. These results are of the",
        "comparisons tested then; '%s' uses the new ones."), omicDaRunLabel(da))
}

#' The line of the differential page where batch is left out of the model because it is entered for some samples only.
#' With batch in the formula nothing is said here: the run is then refused, which the page says itself.
#' @param missing The samples without a batch. @param formula The formula box's text; NULL without a box.
#' @return The sentence, or NULL.
#' @noRd
omicDaBatchGapText <- function(missing, formula = NULL) {
    if (!length(missing)) return(NULL)
    used <- if (length(formula) == 1L) tryCatch(all.vars(stats::as.formula(formula)), error = function(e) character(0))
    if ("batch" %in% used) return(NULL)
    # DRAFT wording for the owner.
    sprintf("Batch is not in the model: %s %s no batch.", omicsDesignNameList(missing, 10L),
        if (length(missing) == 1L) "has" else "have")
}

#' The page's bar, button owners and card head, and what the shell's next line reads (`setOmicPageState()`).
#' @param binding The omic's binding, or NULL for proteomics.
#' @noRd
registerOmicDaPage <- function(session, output, input, tab, workflowData, da, binding,
                               toggle = shinyjs::toggleState) {
    term <- tolower(omicDaTerm(da, TRUE))
    registerOmicDaBoxLines(output, input, da, binding)
    run <- registerOmicAction(session, "run_da_analysis",
        function() omicDaReasonWords(omicDaRunReason(session, tab, workflowData, da, binding, input)),
        omicDaRunLabel(da), output, toggle)
    registerOmicAction(session, "download_da_results",
        function() if (is.null(tab$da_results_list)) sprintf("Run the %s first.", term),
        "Download All Results", output, toggle)
    if (!is.null(da$plugins) || "load_session" %in% names(da$testids)) {
        registerOmicAction(session, "load_filtered_session",
            function() omicDaReasonWords(workflowDaBusyText(workflowSessionRunningStep(session))),
            "Load Filtered Session", output, toggle)
    }
    page <- shiny::reactive({
        reason <- tryCatch(omicDaReasonWords(omicDaRunReason(session, tab, workflowData, da, binding, input)),
            shiny.silent.error = function(condition) NULL, error = function(condition) conditionMessage(condition))
        c(omicDaShownState(tab, workflowData, reason),
            list(button = omicDaRunLabel(da), loaded = !is.null(binding) && !is.null(tab$current_state_name)))
    })
    key <- if (is.null(binding)) "differential_expression" else "differential_analysis"
    shiny::observe(setOmicPageState(workflowData, key, page()))
    # after a finished run the filled button is the next line's, and this one says that it repeats the run
    shiny::observe({
        label <- paste0(omicDaRunLabel(da), if (identical(page()$state, "done") || identical(page()$variant, "outdated")) " again")
        shiny::updateActionButton(session, "run_da_analysis", label = label, icon = shiny::icon("play"))
    })
    # no result, no empty plot controls
    shiny::observe(shinyjs::toggle(id = "da_result_tabs", condition = !is.null(tab$da_results_list)))
    output$bar_status <- shiny::renderUI({
        state <- page()$state
        if (identical(page()$variant, "unsaved")) return(omicBarStatusUi(state, "The reason is below.", word = "Not saved"))
        if (identical(page()$variant, "outdated")) return(omicBarStatusUi("attention", "The reason is below.", word = "Out of date"))
        omicBarStatusUi(state, switch(state, done = "The results are below.",
            running = "Other buttons are paused until it has finished.",
            refused = "The reason is below.", ready = "Check the settings, then press Run.", NULL))
    })
    # read outside the card: the read may write (`omicDaSavedCounts()`), and a card invalidated while it renders
    # breaks the browser's progress state. Ahead of the outputs, so the card renders once, with the counts.
    counted <- shiny::reactiveVal(NULL)
    shiny::observe({
        workflowData$state_update_trigger
        counted(omicDaSavedCounts(tab, input))
    }, priority = 1)
    output$da_card <- shiny::renderUI({
        state <- if (identical(page()$variant, "unsaved")) "unsaved" else page()$state
        words <- omicDaCardText(state, tab, workflowData, da, input, counted = counted())
        workflowData$state_update_trigger
        gap <- omicDaBatchGapText(omicsHeadBatchGap(workflowData$state_manager), input$formula_string)
        shiny::tagList(shiny::tags$h3(words$headline),
            if (length(words$settings)) shiny::tags$p(words$settings), if (!is.null(gap)) shiny::tags$p(gap))
    })
    # the status text is read where "Details" is closed too
    tryCatch(shiny::outputOptions(output, "da_status", suspendWhenHidden = FALSE), error = function(error) NULL)
    invisible(run)
}
