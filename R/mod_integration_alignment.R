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

# KIT-139: the integration workflow's Sample Matching tab. The cross-omic sample table the model layer builds
# (`integrationAlignViews`, through `integrationAlignmentPreview`) on the imported data sets: one row per biological
# sample matched by the biological-sample column each omic saved, which data sets measure it, a sample missing from a
# data set kept as missing (D4); what happens to technical replicates (INT-2) and internal standards (INT-3) stated as
# facts with counts from the parameters as resolved (never set here); the refusals in words. Matching works only
# through the user's confirmation of this table (KIT-060 D5): the confirmed table is saved as the integration design
# and kept on the bus with the parameters and manifests it was confirmed on, for the Model tab (KIT-140).
# KIT-063 item A: the match can be edited outside the app. The tab offers the current match as a file (one row per run:
# omic, run, the name its omic saved, the biological sample), takes the edited file back (a file input; no grid
# editor), shows the result before confirmation, and the confirmed parameters carry the match to the Model tab. A
# recorded divergence from conventions/R-shiny.md ("shinyFiles for file selection"): the edited table is a browser
# upload of a file the user just downloaded, which `fileInput` is for; the app's test mode uses it too.

#' The Sample Matching tab's UI.
#' @param id Module id.
#' @noRd
mod_integration_alignment_ui <- function(id) {
    ns <- shiny::NS(id)
    texts <- integrationGuiTexts()
    layout <- integrationLayoutTexts()
    shiny::tagList(
        shiny::h3(texts[["align_heading"]]),
        shiny::p(texts[["align_intro"]]),
        omicActionBarUi(ns, main = testid(shiny::actionButton(ns("confirm"), texts[["confirm_button"]], class = "btn-primary",
            icon = shiny::icon("check")), "integration-alignment-confirm"),
            others = list(testid(shiny::downloadButton(ns("match_download"), texts[["match_download"]]),
                "integration-alignment-match-download"))),
        integrationPageUi(shiny::tagList(
            testid(shiny::uiOutput(ns("alignment_status"), role = "status"), "integration-alignment-status"),
            shiny::tags$details(id = ns("correct"), shiny::tags$summary(layout[["align_correct"]]),
                shiny::h4(texts[["match_heading"]]),
                shiny::p(texts[["match_intro"]]),
                testid(shiny::fileInput(ns("match_upload"), texts[["match_upload"]],
                    accept = c(".tsv", ".txt", "text/tab-separated-values")), "integration-alignment-match-upload"),
                testid(shiny::actionButton(ns("match_clear"), texts[["match_clear"]], icon = shiny::icon("undo")),
                    "integration-alignment-match-clear")),
            testid(shiny::uiOutput(ns("match_status"), role = "status"), "integration-alignment-match-status"),
            shiny::tags$details(shiny::tags$summary(layout[["align_rules_summary"]]),
                testid(shiny::uiOutput(ns("facts")), "integration-alignment-facts"))),
            integrationCardUi(ns,
                testid(shiny::uiOutput(ns("confirm_status"), role = "status"), "integration-alignment-confirmed"),
                shiny::h4(texts[["sample_table_heading"]]),
                shiny::p(texts[["align_pairing"]]),
                testid(shiny::uiOutput(ns("pairing")), "integration-alignment-pairing"),
                shiny::uiOutput(ns("unpaired_heading")),
                testid(shiny::tableOutput(ns("unpaired")), "integration-alignment-unpaired"),
                testid(shiny::div(DT::DTOutput(ns("sample_table"))), "integration-alignment-samples"),
                shiny::h4(texts[["view_table_heading"]]),
                testid(shiny::div(DT::DTOutput(ns("view_table"))), "integration-alignment-views"))))
}

#' The Sample Matching tab's server (KIT-139).
#' @param id Module id.
#' @param workflow_data The integration bus (`state_manager`, `integration_import`, `integration_alignment`).
#' @param paths `project_dirs$integration` (`multiomic_inputs_dir`, else `results_dir`).
#' @param texts `integrationGuiTexts()`.
#' @return The preview (or its refusal), as a reactive.
#' @noRd
mod_integration_alignment_server <- function(id, workflow_data, paths, texts = integrationGuiTexts()) {
    shiny::moduleServer(id, function(input, output, session) {
        layout <- integrationLayoutTexts()
        confirm_error <- shiny::reactiveVal(NULL)
        # KIT-063 item A: the uploaded match table (NULL: the names as saved) and a refused upload's words.
        match_table <- shiny::reactiveVal(NULL)
        match_error <- shiny::reactiveVal(NULL)
        preview <- shiny::reactive({
            summary <- workflow_data$integration_import
            manager <- workflow_data$state_manager
            if (is.null(summary) || is.null(manager)) return(NULL)
            # KIT-149 (audit ENG-05): the data sets are read in row pages from the store, never whole.
            tryCatch(integrationAlignmentPreview(integrationImportedObject(manager, INTEGRATION_PREVIEW_FIELDS), summary$views,
                match_table(), manager = manager),
                integration_refused = function(error) {
                    structure(list(refusal = integrationAlignmentRefusal(error, summary$views, texts),
                        detail = conditionMessage(error),
                        no_shared = inherits(error, "integration_no_shared_samples")),
                        class = "integration_alignment_refused")
                },
                # UX review G2-11: any other failure is said on the tab; the session is kept.
                error = function(error) {
                    structure(list(refusal = sprintf(texts[["align_refused"]], texts[["refusal_other"]]),
                        detail = conditionMessage(error)), class = "integration_alignment_refused")
                })
        })
        usable <- function(value) !is.null(value) && !inherits(value, "integration_alignment_refused")
        # A new import is matched again: a confirmation, and an uploaded match, are for the import they were made on.
        shiny::observeEvent(workflow_data$integration_import, {
            workflow_data$integration_alignment <- NULL
            integrationMarkStaleModel(workflow_data)
            confirm_error(NULL)
            match_table(NULL)
            match_error(NULL)
            guessed(character())
        }, ignoreInit = TRUE)

        output$alignment_status <- shiny::renderUI({
            value <- preview()
            if (is.null(value)) return(shiny::div(class = "alert alert-info", texts[["align_not_imported"]]))
            if (!usable(value)) return(integrationRefusalUi(value$refusal, value$detail, texts = texts))
            keys <- lapply(seq_len(nrow(value$keys)), function(i) {
                omic <- tools::toTitleCase(value$keys$omic[[i]])
                shiny::tags$li(if (identical(value$keys$column[[i]], "tech_rep_group")) {
                    sprintf(layout[["align_key_group"]], omic, as.character(value$aligned$samples$biological_sample[[1L]]))
                } else {
                    sprintf(texts[["align_key"]], omic, value$keys$column[[i]])
                })
            })
            shiny::tagList(shiny::h4(texts[["align_key_heading"]]), do.call(shiny::tags$ul, keys),
                shiny::p(texts[["align_caution"]]),
                if (isTRUE(value$few_samples)) shiny::div(class = "alert alert-warning",
                    sprintf(texts[["few_samples"]], value$aligned$shared_samples, INTEGRATION_FEW_SAMPLES)))
        })
        output$facts <- shiny::renderUI({
            value <- preview()
            if (!usable(value)) return(NULL)
            shiny::tagList(shiny::h4(texts[["align_rules_heading"]]),
                do.call(shiny::tags$ul, lapply(integrationAlignmentFacts(value, texts), shiny::tags$li)),
                shiny::p(shiny::em(texts[["align_provisional"]])))
        })
        guessed <- shiny::reactiveVal(character())
        output$pairing <- shiny::renderUI({
            value <- preview()
            if (!usable(value)) return(NULL)
            integrationPairingWarningsUi(value, texts)
        })
        output$view_table <- DT::renderDT({
            value <- preview()
            shiny::req(usable(value))
            DT::datatable(integrationAlignmentViewTable(value, texts), rownames = FALSE, selection = "none",
                options = list(dom = "t", paging = FALSE, ordering = FALSE))
        })
        output$sample_table <- DT::renderDT({
            value <- preview()
            shiny::req(usable(value))
            DT::datatable(integrationAlignmentSampleTable(value, texts), rownames = FALSE, selection = "none",
                options = list(pageLength = 25))
        })

        # KIT-063 item A: the current match as a file, one row per run of every imported omic.
        output$match_download <- shiny::downloadHandler(filename = "integration_sample_match.tsv", content = function(file) {
            manager <- shiny::isolate(workflow_data$state_manager)
            shiny::req(manager)
            value <- shiny::isolate(preview())
            current <- if (usable(value)) value$parameters$sample_match_table
            utils::write.table(integrationSampleMatchTemplate(integrationImportedObject(manager, "inputs"), current), file, sep = "\t",
                quote = FALSE, row.names = FALSE, na = "")
        })
        shiny::observeEvent(input$match_upload, {
            if (workflowPressRefused(session)) return(invisible(NULL))
            match_error(NULL)
            upload <- input$match_upload
            manager <- workflow_data$state_manager
            if (is.null(manager) || is.null(workflow_data$integration_import)) {
                match_error(list(sentence = texts[["align_not_imported"]], detail = NULL))
                return()
            }
            table <- tryCatch({
                table <- integrationReadSampleMatch(upload$datapath[[1L]])
                integrationResolveSampleMatch(integrationImportedObject(manager, "inputs"), table)
                table
            }, integration_refused = function(error) {
                match_error(integrationRefusalText(error, texts))
                NULL
            }, error = function(error) {
                match_error(integrationRefusalText(error, texts))
                NULL
            })
            if (is.null(table)) return()
            guessed(integrationGuessedNames(upload$datapath[[1L]], table))
            match_table(table)
            # A confirmation made on another match is no longer the table the model would use.
            workflow_data$integration_alignment <- NULL
        })
        shiny::observeEvent(input$match_clear, {
            if (workflowPressRefused(session)) return(invisible(NULL))
            match_error(NULL)
            if (!is.null(match_table())) workflow_data$integration_alignment <- NULL
            match_table(NULL)
            guessed(character())
        })
        output$match_status <- shiny::renderUI({
            error <- match_error()
            refused <- if (!is.null(error)) integrationRefusalUi(sprintf(texts[["match_refused"]], error$sentence),
                error$detail, texts = texts)
            value <- preview()
            if (is.null(match_table()) || !usable(value) || is.null(value$match)) return(refused)
            names <- guessed()
            if (length(names) > INTEGRATION_PAIRING_LISTED) {
                names <- c(names[seq_len(INTEGRATION_PAIRING_LISTED)],
                    sprintf(texts[["pairing_more"]], length(names) - INTEGRATION_PAIRING_LISTED))
            }
            shiny::tagList(refused, shiny::div(class = "alert alert-info", shiny::p(texts[["match_active"]]),
                do.call(shiny::tags$ul, lapply(integrationSampleMatchFacts(value$match$report, texts), shiny::tags$li))),
                if (length(names)) shiny::div(class = "alert alert-warning",
                    sprintf(texts[["match_guessed"]], paste(names, collapse = ", "))),
                if (is.null(workflow_data$integration_alignment)) shiny::div(class = "alert alert-warning",
                    sprintf(texts[["match_unconfirmed"]], texts[["confirm_button"]])))
        })

        output$confirm_status <- shiny::renderUI({
            error <- confirm_error()
            if (!is.null(error)) return(integrationRefusalUi(error$text, error$detail, texts = texts))
            confirmed <- workflow_data$integration_alignment
            if (is.null(confirmed)) return(shiny::p(texts[["not_confirmed"]]))
            shiny::div(class = "alert alert-success", sprintf(texts[["confirmed"]],
                integrationTimeText(confirmed$confirmed_at), confirmed$file))
        })

        shiny::observeEvent(input$confirm, {
            if (workflowPressRefused(session)) return(invisible(NULL))
            confirm_error(NULL)
            summary <- workflow_data$integration_import
            manager <- workflow_data$state_manager
            if (is.null(summary) || is.null(manager)) {
                confirm_error(list(text = texts[["align_not_imported"]]))
                return()
            }
            # Matched again at the confirmation, so that a data set changed on disk since the tab drew is refused.
            value <- tryCatch(integrationAlignmentPreview(integrationImportedObject(manager, INTEGRATION_PREVIEW_FIELDS),
                summary$views, match_table(), manager = manager),
                integration_refused = function(error) list(text = integrationAlignmentRefusal(error, summary$views, texts),
                    detail = conditionMessage(error)),
                error = function(error) list(text = sprintf(texts[["align_refused"]], texts[["refusal_other"]]),
                    detail = conditionMessage(error)))
            if (!is.null(value[["text", exact = TRUE]])) {
                confirm_error(value)
                return()
            }
            dir <- paths$multiomic_inputs_dir %||% file.path(paths$results_dir, "multiomic_inputs")
            # UX review G2-11: a file that cannot be written (open in another program) is said; nothing is confirmed.
            confirmed <- tryCatch({
                files <- integrationSaveConfirmed(value$aligned$samples, value$parameters$sample_match_table, dir)
                confirmed <- list(samples = value$aligned$samples,
                    view_summary = value$aligned$view_summary, parameters = value$parameters,
                    manifests = summary$manifests, file = files$design, confirmed_at = Sys.time())
                # KIT-063 item A: the match the model will use is saved beside the design.
                confirmed$sample_match_file <- files$sample_match
                confirmed
            }, integration_file_not_saved = function(error) {
                confirm_error(list(text = sprintf(texts[["design_not_saved"]], error$file, texts[["confirm_button"]]),
                    detail = conditionMessage(error)))
                NULL
            })
            if (is.null(confirmed)) return()
            workflow_data$integration_alignment <- confirmed
            integrationMarkStaleModel(workflow_data)
            tab_status <- workflow_data$tab_status
            tab_status$integration_alignment <- "complete"
            workflow_data$tab_status <- tab_status
        })

        # The page: the samples without a partner side by side, names that differ only in capitals next to each other.
        by_name <- function(x) order(tolower(gsub("[^[:alnum:]]+", "", x)))
        unpaired <- shiny::reactive({
            value <- preview()
            if (!usable(value)) return(NULL)
            table <- integrationAlignmentSampleTable(value, texts)
            table <- table[value$aligned$samples$views_present < length(value$views), , drop = FALSE]
            if (!nrow(table)) return(NULL)
            table[by_name(table[[1L]]), , drop = FALSE]
        })
        # Where no name is shared at all, the names each omic saved, so that the difference can be seen.
        saved_names <- shiny::reactive({
            value <- preview()
            if (!inherits(value, "integration_alignment_refused") || !isTRUE(value$no_shared)) return(NULL)
            tryCatch({
                table <- integrationSampleMatchTemplate(integrationImportedObject(workflow_data$state_manager, "inputs"), NULL)
                utils::head(table[by_name(table$biological_sample), , drop = FALSE], 30L)
            }, error = function(error) NULL)
        })
        output$unpaired_heading <- shiny::renderUI({
            if (!is.null(unpaired())) return(shiny::h5(layout[["align_unpaired"]]))
            if (!is.null(saved_names())) shiny::h5(layout[["align_no_shared"]])
        })
        output$unpaired <- shiny::renderTable(unpaired() %||% saved_names(), rownames = FALSE)
        mismatch <- shiny::reactive({
            value <- preview()
            if (!usable(value)) return(FALSE)
            checks <- integrationPairingChecks(value, texts)
            length(checks$spelled) > 0L || length(checks$run_names) > 0L
        })
        shiny::observeEvent(saved_names(), {
            shinyjs::runjs(sprintf("var d = document.getElementById('%s'); if (d) d.open = true;", session$ns("correct")))
        })
        shiny::outputOptions(output, "match_status", suspendWhenHidden = FALSE)
        shiny::outputOptions(output, "facts", suspendWhenHidden = FALSE)
        step_off <- registerOmicAction(session, "confirm", function() {
            busy <- integrationBusyReason(session)
            if (!is.null(busy)) return(busy)
            value <- preview()
            if (is.null(value)) return(texts[["align_not_imported"]])
            if (!usable(value)) value$refusal
        }, texts[["confirm_button"]], output)
        registerOmicAction(session, "match_download", function() {
            if (is.null(workflow_data$integration_import)) texts[["align_not_imported"]]
        }, texts[["match_download"]], output)
        page <- shiny::reactive({
            value <- preview()
            confirmed <- !is.null(workflow_data$integration_alignment)
            none <- inherits(value, "integration_alignment_refused") && isTRUE(value$no_shared)
            # An input that cannot be matched leaves Confirm off: the line must not ask for it.
            input_refused <- !none && inherits(value, "integration_alignment_refused")
            state <- if (none) "ready" else if (input_refused) "refused" else if (!usable(value)) "not_ready" else
                if (confirmed) "done" else "ready"
            list(state = state, button = texts[["confirm_button"]], variant = if (none) "mismatch_none" else
                if (input_refused) "input" else if (state == "ready" && mismatch()) "mismatch")
        })
        bar <- shiny::reactive({
            now <- page()
            if (!is.null(confirm_error()) || isTRUE(now$variant %in% c("mismatch_none", "input"))) {
                return(list(state = "refused", text = layout[["bar_refused"]]))
            }
            if (identical(now$variant, "mismatch")) return(list(state = "attention", text = layout[["align_bar_mismatch"]]))
            list(off = step_off(), state = now$state, text = switch(now$state, done = layout[["align_bar_done"]],
                ready = layout[["align_bar_ready"]]))
        })
        head <- shiny::reactive({
            value <- preview()
            if (!usable(value)) return(layout[["align_head_none"]])
            sprintf(layout[["align_head"]], nrow(value$aligned$samples), as.integer(value$aligned$shared_samples))
        })
        integrationRegisterPage(output, workflow_data, "integration_alignment", page, bar, head)
        preview
    })
}
