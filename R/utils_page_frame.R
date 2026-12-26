# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# The shared parts of the page layout (where am I, step list, next line, action bar, result card, number box). No page
# calls them yet. ALL WORDING HERE IS A PROPOSAL FOR THE OWNER.

# ------------------------------------------------------------------------------------------------
# The step list.
# ------------------------------------------------------------------------------------------------

#' The word each step state carries, so that no state is told by colour alone.
#' @noRd
omicStepWords <- function() {
    c(done = "Done", now = "Do this now", wait = "Not ready yet", optional = "Optional")
}

#' The state of each step, from the saved tab statuses only, so that it goes back when they do (undo, new import).
#' The first step that is neither complete nor optional is the one to do now.
#' @param tabs The shell's tabs (`omicGuiConfig()$shell$tabs`).
#' @param tab_status Named list of statuses; "complete" is done, anything else is not.
#' @param optional Status keys of the steps that may be left out.
#' @return A data frame: `key`, `value`, `name`, `state` (`done`, `now`, `wait`, `optional`) and `word`.
#' @noRd
omicStepStates <- function(tabs, tab_status, optional = NULL) {
    keys <- vapply(tabs, `[[`, character(1), "status_key")
    done <- vapply(keys, \(key) identical(tab_status[[key]], "complete"), logical(1), USE.NAMES = FALSE)
    state <- ifelse(done, "done", ifelse(keys %in% optional, "optional", "wait"))
    open <- which(state == "wait")
    if (length(open)) state[[open[[1L]]]] <- "now"
    data.frame(key = keys, value = vapply(tabs, `[[`, character(1), "value"),
        name = trimws(vapply(tabs, `[[`, character(1), "title")), state = state,
        word = unname(omicStepWords()[state]))
}

# ------------------------------------------------------------------------------------------------
# The next line.
# ------------------------------------------------------------------------------------------------

#' The names of the pages as the next line writes them.
#' @noRd
omicPageNames <- function(omic) {
    c(setup_import = "Import", design_matrix = "Design", quality_control = "Quality control",
        normalization = "Normalisation",
        differential = if (identical(omic, "transcriptomics")) "Differential expression" else "Differential abundance",
        enrichment_analysis = "Enrichment", session_summary = "Summary and report", integration_import = "Import",
        integration_alignment = "Sample matching", integration_model = "Model", integration_results = "Results",
        integration_enrichment = "Enrichment", integration_record = "Record",
        integration_coregulation = "Co- and anti-regulation")
}

#' The one text table of the next line: `<page>.<state>[.<variant>]` = the sentence and, when the user acts on another
#' page, that page. `{name}` is filled in by `omicNextStep()`.
#' @noRd
omicNextStepTexts <- function() {
    say <- function(text, go = NULL) list(text = text, go = go)
    list(
        running = say("Please wait. The result appears on this page."),
        running.bar = say("Running {step}. Started {started}. Other buttons are paused until it has finished."),
        early = say("Next: go to {page}. This page opens after it."),

        home.not_ready = say("Next: choose what you want to analyse."),
        home.ready = say("Next: press Start Analysis."),
        home.done = say("Next: open {omic_name} in the menu on the left."),
        home.refused = say("Next: choose a folder you may write to."),

        setup_import.not_ready = say("Next: choose your {files}, then press {button}."),
        setup_import.ready = say("Next: check the format and the columns, then press {button}."),
        setup_import.done = say("Next: open Design and give every sample a group.", "design_matrix"),
        setup_import.refused = say("Next: choose {file}, then press {button}."),

        design_matrix.not_ready = say("Next: go to Import and import your data.", "setup_import"),
        design_matrix.incomplete = say("Next: give {samples} a group."),
        design_matrix.ready = say("Next: check the table, then press {button}."),
        design_matrix.done = say("Next: open Quality control and work from left to right.", "quality_control"),
        design_matrix.refused = say("Next: close {file}, then press {button} again."),

        applet.not_ready = say("Next: give every run a group."),
        applet.ready = say("Next: press Save Design."),
        applet.done = say("Design saved. You can close this tab."),
        applet.refused = say("Next: close {file}, then press Save Design again."),

        quality_control.not_ready = say("Next: go to Design, give every sample a group and save.", "design_matrix"),
        quality_control.ready = say("Next: check the settings of step {n}, {name}, then press {button}."),
        quality_control.ready.first_wide = say(paste("Next: check the settings, then press {button}. To go on without a",
            "filter, open Finish quality control.")),
        quality_control.ready.trx = say(paste("Next: resolve duplicate genes (only if an ID occurs twice), then apply",
            "the Expression Filter.")),
        quality_control.done = say("Next: open step {n}, {name}."),
        quality_control.done.trx = say("Next: open Finish quality control."),
        quality_control.done.last = say("Next: open Normalisation.", "normalization"),
        quality_control.refused = say("Next: correct '{box}', then press {button}."),
        quality_control.refused.again = say("Next: open step {n}, {name}. To change this filter, press Undo first."),

        normalization.not_ready = say("Next: go to Quality control and finish its steps.", "quality_control"),
        normalization.ready = say("Next, step 1 of {of}: check the method, then press {button}."),
        normalization.ready.trx = say("Next: check the settings, then press {button}."),
        normalization.filter = say("Next, step 2 of {of}: look at the PCA, then apply or skip the correlation filter."),
        normalization.ruv = say("Next, step 3 of 3: press Compute RUV-III Covariates."),
        normalization.done = say("Next: open Differential abundance.", "differential"),
        normalization.done.trx = say("Next: look at the PCA and RLE plots, then open Differential expression.",
            "differential"),
        normalization.refused = say("Next, step 2 of {of}: press Skip (or Apply) again."),
        normalization.refused.ruv = say("Next: change the RUV settings or choose no removal, then run again."),

        differential.not_ready = say("Next: go to Normalisation and apply or skip the correlation filter.",
            "normalization"),
        differential.not_ready.run = say("Next: go to Normalisation and run it.", "normalization"),
        differential.off.filter = say(paste("The correlation filter on Normalisation is neither applied nor skipped yet.",
            "If you pressed Skip, that press was not carried out.")),
        differential.ready = say("Next: check the settings, then press {button}."),
        differential.done = say("Next: open Summary and report.", "session_summary"),
        differential.done.proteomics = say("Next: open Summary and report. Enrichment is optional.", "session_summary"),
        differential.refused = say("Next: {remedy}, then press {button}."),

        enrichment_analysis.not_ready = say("Next: go to Differential abundance and run it.", "differential"),
        enrichment_analysis.ready = say(paste("Next (optional): check the organism, then press {button}. Or open Summary",
            "and report.")),
        enrichment_analysis.done = say("Next: open Summary and report.", "session_summary"),
        enrichment_analysis.refused = say("Next: {remedy}, then press {button}."),

        session_summary.not_ready = say(paste("Next: go to Differential abundance and run it. Without it the report has",
            "no differential results."), "differential"),
        session_summary.ready = say("Next, step 1 of 3: press Save analysis settings."),
        session_summary.collect = say("Next, step 2 of 3: press Collect results."),
        session_summary.report = say("Next, step 3 of 3: press Generate report."),
        session_summary.done = say("Finished. To combine this analysis with another omic, open Integration."),
        session_summary.refused = say("Next, step {n} of 3: close {file}, then press {button} again."),

        integration_import.not_ready = say(paste("Next: finish at least two omics and press Save analysis settings on",
            "their Summary pages.")),
        integration_import.ready = say("Next: check the list, then press Import selected data."),
        integration_import.done = say("Next: open Sample matching and check the sample table.", "integration_alignment"),
        integration_import.refused = say("Next: go to {omic_name} and {action}."),

        integration_alignment.not_ready = say("Next: go to Import.", "integration_import"),
        integration_alignment.ready = say("Next: check the pairs, then press Confirm this sample table."),
        integration_alignment.done = say("Next: open Model and press Train the model.", "integration_model"),
        integration_alignment.refused = say("Next: correct {sample}, then confirm again."),

        integration_model.not_ready = say("Next: go to Sample matching and confirm the table.", "integration_alignment"),
        integration_model.ready = say("Next: press Train the model. The standard settings are filled in."),
        integration_model.done = say("Next: open Results.", "integration_results"),
        integration_model.refused = say("Next: {remedy}, then train again."),

        integration_results.not_ready = say("Next: go to Model and train it.", "integration_model"),
        integration_results.ready = say(paste("Next: look at the summary box, then press Save tables and figures to the",
            "project.")),
        integration_results.done = say("Next: open Record. Enrichment is optional.", "integration_record"),
        integration_results.refused = say("Next: free {file}, then save again."),

        integration_enrichment.not_ready = say("Next: go to Model.", "integration_model"),
        integration_enrichment.not_ready.pathways = say("Next: download the pathway tables."),
        integration_enrichment.ready = say("Next: press Run the enrichment."),
        integration_enrichment.done = say("Next: open Record.", "integration_record"),
        integration_enrichment.refused = say("Next: {remedy}."),

        integration_record.not_ready = say("Next: go to Results and save the tables.", "integration_results"),
        integration_record.ready = say("Next: press Save the record and the report."),
        integration_record.done = say("The integration is finished. The report is in {folder}."),
        integration_record.refused = say("Next: free {file}, then save again."),

        integration_coregulation.not_ready = say("Next: run the differential analysis of {omic_name}."),
        integration_coregulation.ready = say("Next: choose the comparison, then press Apply."),
        integration_coregulation.done = say("Look at the table, or choose another comparison."),
        integration_coregulation.refused = say("Next: run the differential analysis of {omic_name}.")
    )
}

#' What a `{name}` says when the page does not give it.
#' @noRd
omicNextStepDefaults <- function(omic, page, state) {
    button <- switch(page, setup_import = "Import data", design_matrix = "Save design",
        quality_control = "Apply Filter", normalization = "Run normalisation", differential = "Run",
        enrichment_analysis = "Run enrichment",
        session_summary = "Collect results", "the button")
    files <- switch(omic, proteomics = "search results file and FASTA file", transcriptomics = "count table",
        "peak table")
    list(button = button, files = files, file = if (page == "setup_import") "the right file" else "the file",
        samples = "every sample", box = "the marked box", omic_name = "the omic", action = "do what is missing",
        sample = "the marked sample", folder = "the project folder", step = "this step", started = "just now",
        remedy = switch(page, differential = "change the model formula, the batches or the test",
            enrichment_analysis = "correct what the message names", integration_model = "change the named setting",
            integration_enrichment = "do what the message says", "correct what the message names"))
}

#' Fills `{name}` in one pass, so that braces inside a filled-in value (a file name) are left as they are.
#' @noRd
omicFillText <- function(text, values) {
    found <- gregexpr("\\{[a-z_]+\\}", text)
    regmatches(text, found) <- list(vapply(regmatches(text, found)[[1L]], \(token) {
        paste(as.character(values[[substr(token, 2L, nchar(token) - 1L)]] %||% token), collapse = ", ")
    }, character(1)))
    text
}

#' The quality-control sub-steps of a route, in the order of their tabs.
#' @noRd
omicQcSubStepTitles <- function(omic, route = NULL) {
    config <- omicGuiConfig(omic)
    route <- route %||% config$shell$routes[[1L]]
    unlist(lapply(omicQcRouteGroups(config$qc, route), \(group) lapply(group$tabs, `[[`, "title")), use.names = FALSE)
}

#' The table's entry for a quality-control page: which sentence, and which sub-step it speaks of.
#' @noRd
omicQcNextStep <- function(omic, route, state, facts) {
    titles <- omicQcSubStepTitles(omic, route)
    at <- match(facts$step %||% titles[[1L]], titles)
    if (is.na(at)) cli::cli_abort("{.val {facts$step}} is not a quality-control step.", class = "omic_page_frame_input")
    wide <- omic %in% c("lipidomics", "metabolomics")
    key <- paste0("quality_control.", state)
    target <- at
    if (state == "ready" && wide && at == 1L) key <- "quality_control.ready.first_wide"
    if (state == "ready" && omic == "transcriptomics" && at <= 2L) key <- "quality_control.ready.trx"
    if (state == "done") {
        if (at == length(titles)) {
            key <- "quality_control.done.last"
        } else if (omic == "transcriptomics" && at > 1L) {
            key <- "quality_control.done.trx"
            target <- length(titles)
        } else {
            target <- at + 1L
        }
    }
    if (state == "refused" && identical(facts$refused, "again")) {
        key <- "quality_control.refused.again"
        target <- min(at + 1L, length(titles))
    }
    list(key = key, values = list(n = target, name = titles[[target]]),
        step = if (state %in% c("ready", "done", "refused")) titles[[target]], elsewhere = target != at)
}

#' The next line: what the user does now, and where.
#' @param omic `proteomics`, `lipidomics`, `metabolomics`, `transcriptomics` or `integration`.
#' @param route The proteomics route, or NULL.
#' @param facts A list from the saved state: `page` (a status key, `home` or `applet`), `state` (`not_ready`, `ready`,
#'   `running`, `done`, `refused`; `incomplete` on Design; `filter`, `ruv` on Normalisation; `collect`, `report` on
#'   Summary), and optionally `tab_status`, `step` (the open quality-control tab), `ruv` (limpa with RUV chosen),
#'   `normalised` (FALSE: the normalisation has not run), `refused` (`again` or `ruv`), `pathways` (FALSE when the
#'   tables are missing) and any `{name}` of the text table.
#' @return A list: `text`; `bar` (running only); `page` (status key of the page to act on); `tab` (its tab value);
#'   `step` (the quality-control tab); `button` (the label of the "go to" button, or NULL when the action is here).
#' @noRd
omicNextStep <- function(omic, route = NULL, facts) {
    page <- facts$page
    state <- facts$state
    key_page <- if (page %in% c("differential_expression", "differential_analysis")) "differential" else page
    texts <- omicNextStepTexts()
    values <- omicNextStepDefaults(omic, key_page, state)
    values$of <- if (isTRUE(facts$ruv) && identical(route, "DIA_LIMPA")) 3L else 2L
    values$n <- if (key_page == "session_summary") 2L
    step <- NULL
    elsewhere <- FALSE
    if (state == "running") {
        key <- "running"
    } else if (key_page == "quality_control" && state != "not_ready") {
        qc <- omicQcNextStep(omic, route, state, facts)
        key <- qc$key
        step <- qc$step
        elsewhere <- state %in% c("done", "refused") && qc$elsewhere
        values[names(qc$values)] <- qc$values
    } else {
        key <- paste0(key_page, ".", state)
        variant <- if (omic == "transcriptomics" && key %in% c("normalization.ready", "normalization.done")) "trx" else
            if (key == "differential.done" && omic == "proteomics") "proteomics" else
            if (key == "normalization.refused" && identical(facts$refused, "ruv")) "ruv" else
            if (key == "differential.not_ready" && (omic == "transcriptomics" || isFALSE(facts$normalised))) "run" else
            if (key == "integration_enrichment.not_ready" && isFALSE(facts$pathways)) "pathways"
        key <- paste(c(key, variant), collapse = ".")
    }
    entry <- texts[[key]]
    if (is.null(entry)) cli::cli_abort("No next line for {.val {key}}.", class = "omic_page_frame_input")
    values[names(facts)] <- facts
    text <- omicFillText(entry$text, values)
    go <- entry$go
    bar <- if (state == "running") omicFillText(texts$running.bar$text, values)

    tabs <- if (!page %in% c("home", "applet")) omicPageTabs(omic)
    status_keys <- vapply(tabs, `[[`, character(1), "status_key")
    if (identical(go, "differential")) {
        go <- intersect(c("differential_expression", "differential_analysis"), status_keys)[[1L]]
    }
    pageName <- function(key) {
        omicPageNames(omic)[[if (key %in% c("differential_expression", "differential_analysis")) "differential" else key]]
    }
    # A page opened before its turn names the step where the work stands.
    if (state == "not_ready" && !is.null(facts$tab_status) && !is.null(go)) {
        states <- omicStepStates(tabs, facts$tab_status, omicPageOptional(omic))
        work <- which(states$state == "now")
        if (length(work) && work < match(page, states$key) && states$key[[work]] != go) {
            go <- states$key[[work]]
            text <- omicFillText(texts$early$text, list(page = pageName(go)))
        }
    }
    button <- if (!is.null(go) && go != page) {
        paste(if (state %in% c("done", "ready")) "Open" else "Go to", pageName(go))
    } else if (elsewhere) {
        sprintf("Open step %d: %s", values$n, step)
    }
    target <- go %||% page
    list(text = text, bar = bar, page = target,
        tab = if (target %in% status_keys) tabs[[match(target, status_keys)]]$value, step = step, button = button)
}

#' The tabs of an omic's or the integration shell.
#' @noRd
omicPageTabs <- function(omic) {
    if (identical(omic, "integration")) integrationGuiConfig()$shell$tabs else omicGuiConfig(omic)$shell$tabs
}

#' The steps that may be left out (`mod_integration.R` names integration's two itself).
#' @noRd
omicPageOptional <- function(omic) {
    if (identical(omic, "integration")) return(c("integration_enrichment", "integration_coregulation"))
    omicGuiConfig(omic)$shell$chain_rules$optional
}

# ------------------------------------------------------------------------------------------------
# The page frame, the action bar and the result card.
# ------------------------------------------------------------------------------------------------

#' Where the user is, and the next line with its "go to" button (`<id>-next_go`). The step states travel as the
#' `data-steps` attribute, for the page script to write into the tabs; pages are never locked.
#' @param ns The shell's namespace function.
#' @param where A list: `omic` (omic and route, in words), `experiment`, `folder`.
#' @param next_step `omicNextStep()`'s value.
#' @param states `omicStepStates()`'s value.
#' @noRd
omicPageFrameUi <- function(ns, where, next_step, states) {
    shiny::div(class = "omic-frame", `data-steps` = as.character(jsonlite::toJSON(states)),
        shiny::div(class = "omic-where",
            shiny::tags$strong(where$omic),
            shiny::tags$span(paste("Experiment:", where$experiment)),
            shiny::tags$span(class = "omic-path", paste("Saved in:", where$folder)),
            shiny::tags$button(type = "button", class = "omic-copy", `data-path` = where$folder,
                onclick = "navigator.clipboard.writeText(this.getAttribute('data-path'))", "Copy path")),
        testid(shiny::div(class = "omic-next",
            shiny::tags$p(shiny::tags$strong(next_step$text)),
            if (!is.null(next_step$button)) shiny::actionButton(ns("next_go"), next_step$button)), "omic-next"))
}

#' The action bar around a page's own buttons. The buttons are passed as they are (ids and test ids unchanged). Only
#' `main` is filled; `main = NULL` leaves every button outlined. Beside them: `<id>-bar_status`
#' (`omicBarStatusUi()`) and, for each button, the sentence of `registerOmicAction()`.
#' @param ns The page's namespace function.
#' @param main The button of the thing to do next, or NULL.
#' @param others A list of at most two further buttons.
#' @param filled FALSE when the next line holds the filled button.
#' @noRd
omicActionBarUi <- function(ns, main = NULL, others = list(), filled = TRUE) {
    if (length(others) > (if (is.null(main)) 3L else 2L)) {
        cli::cli_abort("An action bar holds at most three buttons.", class = "omic_page_frame_input")
    }
    buttons <- c(if (!is.null(main)) list(main), others)
    ids <- unlist(lapply(buttons, \(button) button$attribs$id))
    testid(shiny::div(class = "omic-bar", role = "group", `aria-label` = "Actions of this step",
        if (!is.null(main)) shiny::tags$span(class = if (filled) "omic-main", main),
        others,
        shiny::div(class = "omic-status", role = "status", shiny::uiOutput(ns("bar_status"), inline = TRUE),
            lapply(ids, \(id) shiny::textOutput(paste0(id, "_why"), inline = TRUE)))), "omic-action-bar")
}

#' The bar's one word and the sentence on what the app did.
#' @param state `not_ready`, `ready`, `running`, `done`, `refused` or `undone`.
#' @noRd
omicBarStatusUi <- function(state, text = NULL) {
    word <- c(not_ready = "Not ready", ready = "Ready", running = "Running", done = "Done", refused = "Not done",
        undone = "Undone")[[state]]
    shiny::tagList(shiny::tags$span(class = paste("omic-tag", paste0("omic-tag-", state)), word),
        shiny::tags$span(text))
}

#' One reason gives both the grey state of a button and the sentence that says why, so the two cannot differ.
#' @param session The page's module session.
#' @param button The button's input id in the module.
#' @param reason `function()` read reactively: NULL when the button works, else why it does not, as a sentence.
#' @param label The button's words, which begin the sentence.
#' @param output The module's `output`.
#' @param toggle `shinyjs::toggleState`'s contract.
#' @return The reactive sentence (NULL while the button works).
#' @noRd
registerOmicAction <- function(session, button, reason, label, output, toggle = shinyjs::toggleState) {
    sentence <- shiny::reactive({
        # A `req()` inside the reason means "cannot tell": the button stays on and its handler still checks.
        why <- tryCatch(reason(), shiny.silent.error = \(condition) NULL)
        if (length(why) != 1L || is.na(why) || !nzchar(trimws(why))) return(NULL)
        sprintf("%s is off. %s", label, why)
    })
    output[[paste0(button, "_why")]] <- shiny::renderText(sentence())
    shiny::observe({
        # Read so that the state is sent again once the button is drawn: a message sent before that is lost.
        session$input[[button]]
        toggle(id = button, condition = is.null(sentence()))
    })
    sentence
}

#' The result card.
#' @param state `none` (before a run), `running`, `done` or `refused`.
#' @param headline What was done or not done, with the numbers.
#' @param settings One line naming the settings used.
#' @param body Tables and figures; for `refused`, why, what to do and whether anything changed.
#' @param details Shown closed: times, files, today's text output.
#' @noRd
omicResultCard <- function(state = c("none", "running", "done", "refused"), headline = NULL, settings = NULL,
                           body = NULL, details = NULL) {
    state <- match.arg(state)
    headline <- headline %||% switch(state, none = "No result yet", running = "Running",
        cli::cli_abort("A {state} card needs a headline.", class = "omic_page_frame_input"))
    testid(shiny::div(class = paste("omic-card", paste0("omic-card-", state)),
        shiny::tags$h3(headline),
        if (!is.null(settings)) shiny::tags$p(settings),
        body,
        if (!is.null(details)) shiny::tags$details(shiny::tags$summary("Details"), details)), "omic-result-card")
}

# ------------------------------------------------------------------------------------------------
# The number box.
# ------------------------------------------------------------------------------------------------

#' What is wrong with a number box's entry, in words to show under it.
#' @param value The input's value.
#' @param min,max The box's limits; NULL or NA for none.
#' @param whole TRUE when only whole numbers are allowed.
#' @param usual The usual value, or NULL.
#' @return NULL, or the sentence.
#' @noRd
omicNumberProblem <- function(value, min = NULL, max = NULL, whole = FALSE, usual = NULL) {
    number <- if (length(value) == 1L) suppressWarnings(as.numeric(value)) else NA_real_
    given <- function(limit) length(limit) == 1L && !is.na(limit)
    if (is.finite(number) && (!given(min) || number >= min) && (!given(max) || number <= max) &&
        (!whole || number == round(number))) {
        return(NULL)
    }
    words <- function(x) format(x, scientific = FALSE, big.mark = ",", trim = TRUE, digits = 15)
    range <- if (given(min) && given(max)) sprintf(" from %s to %s", words(min), words(max)) else
        if (given(min)) sprintf(" of at least %s", words(min)) else
        if (given(max)) sprintf(" of at most %s", words(max)) else ""
    entered <- if (!length(value) || is.na(value[[1L]]) || !nzchar(trimws(value[[1L]]))) "nothing" else
        if (is.finite(number)) words(number) else as.character(value[[1L]])
    sprintf("Enter a %snumber%s%s. You entered: %s.", if (whole) "whole " else "", range,
        if (given(usual)) sprintf(" (usual value %s)", words(usual)) else "", entered)
}

# ------------------------------------------------------------------------------------------------
# The style rules.
# ------------------------------------------------------------------------------------------------

#' The rules of the shared page parts, in both themes, with the colours of `appAccessibilityCss()`. The `.btn.btn`
#' selectors outrank that file's button colours, which would otherwise put white text on an outlined button.
#' @noRd
pageFrameCss <- function() {
    "
  .omic-where { display: flex; flex-wrap: wrap; gap: 2px 20px; align-items: center; margin-bottom: 8px; }
  .omic-path { overflow-wrap: anywhere; }
  .omic-copy { background: transparent; color: inherit; border: 1px solid #767e88; border-radius: 3px; padding: 1px 8px; }
  .omic-next { display: flex; flex-wrap: wrap; gap: 6px 12px; align-items: center; margin: 8px 0 12px; padding: 8px 12px;
    border-left: 5px solid #1f6fa8; background: #fff; }
  .omic-next p { margin: 0; flex: 1 1 320px; }
  .omic-bar { position: sticky; top: 0; z-index: 5; display: flex; flex-wrap: wrap; gap: 8px 10px; align-items: center;
    background: #fff; border: 1px solid #767e88; border-radius: 4px; padding: 8px 12px; margin: 10px 0 14px; }
  @media (max-height: 520px) { .omic-bar { position: static; } }
  .omic-bar .btn.btn { background: transparent; color: inherit !important; border: 1px solid #767e88; white-space: normal; }
  .omic-bar .omic-main .btn.btn, .omic-next .btn.btn { background: #1f6fa8; border-color: #1f6fa8; color: #fff !important;
    font-weight: 700; }
  .omic-bar .btn.btn:disabled, .omic-bar .btn.btn.disabled, .omic-bar .omic-main .btn.btn:disabled,
  .omic-bar .omic-main .btn.btn.disabled { background: #e3e6ea; color: #4a5057 !important; border: 1px dashed #767e88;
    font-weight: 400; opacity: 1; }
  .omic-status { flex: 1 1 380px; }
  .omic-status > * { margin-right: 8px; }
  .omic-tag { display: inline-block; border-radius: 3px; padding: 1px 8px; font-weight: 700; color: #fff; }
  .omic-tag-not_ready { background: #8a5a00; }
  .omic-tag-ready { background: #1f6fa8; }
  .omic-tag-running { background: #17657d; }
  .omic-tag-done { background: #1e7b45; }
  .omic-tag-refused { background: #b33a2b; }
  .omic-tag-undone { background: #555c66; }
  .omic-card { border: 1px solid #767e88; border-left-width: 6px; border-radius: 4px; padding: 12px 14px; min-width: 0;
    overflow-x: auto; }
  .omic-card-done { border-left-color: #1e7b45; }
  .omic-card-refused { border-left-color: #b33a2b; }
  .omic-card-running { border-left-color: #17657d; }
  body.dark-mode .omic-next, body.dark-mode .omic-bar { background: #16213e; color: #e4e4e4; }
  body.dark-mode .omic-bar .btn.btn:disabled, body.dark-mode .omic-bar .btn.btn.disabled,
  body.dark-mode .omic-bar .omic-main .btn.btn:disabled, body.dark-mode .omic-bar .omic-main .btn.btn.disabled {
    background: #2d3a57; color: #c9d3e0 !important; }
  "
}
