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

# KIT-138: the integration workflow's Import tab. No upload: the tab scans the project's integration folder
# (`<project>/integration/<omic>/`, KIT-060 D1) for the inputs the omics saved at their Summary tab, lists what it found
# per omic and per data set with the correction for unwanted variation each names, lists what cannot be used with the
# contract reader's message, and commits the selected omics through `importIntegrationInputs` (KIT-062).

#' The Import tab's UI.
#' @param id Module id.
#' @noRd
mod_integration_import_ui <- function(id) {
    ns <- shiny::NS(id)
    texts <- integrationGuiTexts()
    shiny::tagList(
        shiny::h3(texts[["import_heading"]]),
        shiny::p(texts[["import_intro"]]),
        # UX review G1-37: the button is off from the press until the app is idle again, so that a second press during an
        # import does nothing.
        omicActionBarUi(ns, main = testid(shiny::actionButton(ns("import"), texts[["import_button"]], class = "btn-primary",
            icon = shiny::icon("file-import"), onclick = integrationImportOffScript(ns("import"))), "integration-import-commit"),
            others = list(testid(shiny::actionButton(ns("rescan"), texts[["import_rescan"]], icon = shiny::icon("sync")),
                "integration-import-rescan"))),
        integrationPageUi(shiny::uiOutput(ns("view_choice")), integrationCardUi(ns,
            shiny::uiOutput(ns("scan_summary")),
            shiny::h4(texts[["omics_heading"]]),
            testid(shiny::div(DT::DTOutput(ns("omics_table"))), "integration-import-omics"),
            if (integrationCoregulationViewEnabled()) shiny::helpText(integrationLayoutTexts()[["import_da_note"]]),
            shiny::uiOutput(ns("not_ready")),
            shiny::h4(texts[["views_heading"]]),
            testid(shiny::div(DT::DTOutput(ns("views_table"))), "integration-import-views"),
            shiny::uiOutput(ns("changed"), role = "status"),
            shiny::uiOutput(ns("import_status"), role = "status"))))
}

#' The script that turns the Import button off from a press until the app is idle again (UX review G1-37; audit N2: also
#' from the press that accepts a second import).
#' @param id The Import button's id.
#' @noRd
integrationImportOffScript <- function(id) {
    sprintf(paste("var b = document.getElementById('%s'); setTimeout(function() { b.disabled = true;",
        "$(document).one('shiny:idle', function() { b.disabled = false; }); }, 0);"), id)
}

#' The Import tab's server (KIT-138).
#' @param id Module id.
#' @param workflow_data The integration bus.
#' @param paths `project_dirs$integration` (`integration_dir`, `source_dir`).
#' @param texts `integrationGuiTexts()`.
#' @param newOwner Opens the integration store under the project's integration scripts folder (a test may pass its own).
#' @param shown NULL, or a reactive that is TRUE while the tab is on screen (UX review G3-32; NULL: what the browser says of
#'   the tab's first text, so the folder is searched again each time the page is opened).
#' @return The scan, as a reactive.
#' @noRd
mod_integration_import_server <- function(id, workflow_data, paths, texts = integrationGuiTexts(),
    newOwner = integrationSessionOwner, shown = NULL) {
    shiny::moduleServer(id, function(input, output, session) {
        status <- shiny::reactiveVal(NULL)
        imported <- shiny::reactive({
            summary <- workflow_data$integration_import
            if (is.null(summary)) NULL else summary$manifests
        })
        # UX review G3-32: an omic saved since the last search is found when the page is opened again.
        if (is.null(shown)) {
            hidden <- paste0("output_", session$ns("scan_summary"), "_hidden")
            shown <- shiny::reactive(isFALSE(session$clientData[[hidden]]))
        }
        opened <- shiny::reactiveVal(0L)
        shiny::observeEvent(shown(), if (isTRUE(shown())) opened(shiny::isolate(opened()) + 1L))
        searched_at <- NULL
        scan <- shiny::eventReactive(list(input$rescan, imported(), opened()), {
            searched_at <<- Sys.time()
            integrationScanProject(paths$integration_dir, imported(), texts)
        }, ignoreNULL = FALSE)
        shiny::observe(workflow_data$integration_scan <- scan())

        output$scan_summary <- shiny::renderUI({
            found <- scan()
            ready <- sum(found$omics$status == "ready")
            text <- if (nrow(found$omics)) sprintf(texts[["import_found"]], ready, nrow(found$omics) - ready) else
                texts[["import_none"]]
            shiny::tagList(shiny::p(sprintf(texts[["import_folder"]], found$dir),
                sprintf(texts[["import_searched"]], format(searched_at, "%H:%M"))), shiny::p(text))
        })
        output$omics_table <- DT::renderDT({
            DT::datatable(integrationScanDisplay(scan(), texts), rownames = FALSE, selection = "none",
                options = list(dom = "t", paging = FALSE, ordering = FALSE))
        })
        output$not_ready <- shiny::renderUI({
            omics <- scan()$omics
            rows <- omics[omics$status %in% c("not_saved", "refused", "changed"), , drop = FALSE]
            if (!nrow(rows)) return(NULL)
            items <- lapply(seq_len(nrow(rows)), function(i) {
                omic <- tools::toTitleCase(rows$omic[[i]])
                if (!identical(rows$status[[i]], "refused")) {
                    return(shiny::tags$li(sprintf(texts[["refused_reason"]], omic, rows$reason[[i]])))
                }
                # KIT-140: the contract reader's refusal (`integration_input_invalid`) in plain words; its message apart.
                shiny::tags$li(sprintf(texts[["refused_reason"]], omic, texts[["refusal_input_invalid"]]),
                    shiny::tags$details(shiny::tags$summary(texts[["technical_detail"]]), shiny::tags$code(rows$reason[[i]])))
            })
            testid(shiny::div(class = "alert alert-warning", shiny::strong(texts[["refused_heading"]]),
                do.call(shiny::tags$ul, items)), "integration-import-not-ready")
        })
        output$views_table <- DT::renderDT({
            views <- scan()$views
            table <- data.frame(views$view, tools::toTitleCase(views$omic), views$features, views$runs,
                views$biological_samples, views$groups, stringsAsFactors = FALSE)
            names(table) <- unname(texts[c("col_view", "col_omic", "col_features", "col_runs", "col_biological_samples",
                "col_groups")])
            DT::datatable(table, rownames = FALSE, selection = "none",
                options = list(dom = "t", paging = FALSE, ordering = FALSE))
        })
        # The list is drawn with every data set ticked except those the user removed, so a new search keeps the ticks
        # and ticks what is new, however soon it comes. Only a tick the browser reports as gone counts as removed: the
        # server's own drawing is not waited for, and a list the browser has not yet shown removes nothing.
        removed <- NULL
        drawn <- character()
        ticked <- NULL
        shiny::observeEvent(input$views, {
            removed <<- union(setdiff(removed, input$views), intersect(setdiff(ticked, input$views), drawn))
            ticked <<- input$views
        }, ignoreNULL = FALSE, ignoreInit = TRUE, priority = 1)
        output$view_choice <- shiny::renderUI({
            views <- integrationScanReadyViews(scan())
            if (!nrow(views)) return(NULL)
            labels <- sprintf(texts[["view_choice_item"]], views$view, tools::toTitleCase(views$omic),
                as.integer(views$features),
                unname(INTEGRATION_GUI_NOUNS[views$omic]), as.integer(views$biological_samples))
            if (is.null(removed)) {
                saved <- shiny::isolate(workflow_data$integration_import$views)
                removed <<- if (is.null(saved)) character() else setdiff(views$view, saved)
            }
            drawn <<- views$view
            testid(shiny::checkboxGroupInput(session$ns("views"), texts[["view_choice_label"]],
                choiceNames = labels, choiceValues = views$view, selected = setdiff(views$view, removed)),
                "integration-import-choice")
        })
        output$import_status <- shiny::renderUI({
            message <- status()
            if (is.null(message)) return(NULL)
            testid(integrationRefusalUi(message$text, message$detail,
                class = paste("alert", if (identical(message$type, "ok")) "alert-success" else "alert-danger"), texts = texts),
                "integration-import-status")
        })

        commit <- function() {
            # Each import is committed on a new integration store: an import is a new integration, and a failed one
            # leaves the previous import and its store as they were.
            manager <- NULL
            result <- tryCatch({
                request <- integrationImportRequest(scan(), input$views %||% character(), texts)
                manager <- tryCatch(newOwner(paths), error = function(error) {
                    integrationRefuse(sprintf(texts[["store_unavailable"]], conditionMessage(error)),
                        c("integration_store_unavailable", "integration_gui_refusal"))
                })
                shiny::withProgress(message = integrationLayoutTexts()[["import_working"]], value = 0.5,
                    integrationCommitImport(manager, request))
            }, error = function(error) error)
            if (inherits(result, "error")) {
                if (!is.null(manager)) closeWorkflowStateOwner(manager)
                # The tab's own refusals are sentences already; the import's are its class's plain sentence, prefixed,
                # with the check's message as the detail (KIT-140).
                refusal <- integrationRefusalText(result, texts)
                text <- if (is.null(refusal$detail)) refusal$sentence else sprintf(texts[["import_refused"]], refusal$sentence)
                status(list(type = "error", text = text, detail = refusal$detail))
                return()
            }
            previous <- shiny::isolate(workflow_data$state_manager)
            workflow_data$state_manager <- manager
            if (!is.null(previous)) closeWorkflowStateOwner(previous)
            workflow_data$integration_import <- result
            workflow_data$tab_status <- integrationImportStatus(shiny::isolate(workflow_data$tab_status))
            status(list(type = "ok", text = sprintf(texts[["import_done"]], length(result$omics), length(result$views),
                result$runs, result$biological_samples)))
        }
        # UX review G1-37: what a new import would remove.
        at_stake <- function() !is.null(workflow_data$integration_alignment) || !is.null(workflow_data$integration_model)
        shiny::observeEvent(input$import, {
            if (workflowPressRefused(session)) return(invisible(NULL))
            if (!at_stake()) return(commit())
            text <- texts[[if (is.null(workflow_data$integration_model)) "import_again_text_table" else "import_again_text"]]
            shiny::showModal(shiny::modalDialog(title = texts[["import_again_title"]], shiny::p(text),
                footer = shiny::tagList(shiny::actionButton(session$ns("import_again"), texts[["import_again_yes"]],
                    class = "btn-danger", onclick = integrationImportOffScript(session$ns("import"))), shiny::modalButton(texts[["import_again_no"]])), easyClose = FALSE))
        })
        shiny::observeEvent(input$import_again, {
            if (workflowPressRefused(session)) return(invisible(NULL))
            shiny::removeModal()
            # A second press of the same question finds nothing left to remove.
            if (at_stake()) commit()
        })
        # The page: what the press itself refuses keeps the button off, and says why.
        layout <- integrationLayoutTexts()
        step_off <- registerOmicAction(session, "import", function() {
            busy <- integrationBusyReason(session)
            if (!is.null(busy)) return(busy)
            found <- scan()
            ready <- sum(found$omics$status %in% c("ready", "changed"))
            if (ready < 2L) return(sprintf(layout[["import_off_omics"]], ready))
            tryCatch({
                integrationImportRequest(found, input$views %||% character(), texts)
                NULL
            }, integration_gui_refusal = function(error) conditionMessage(error))
        }, texts[["import_button"]], output)
        registerOmicAction(session, "rescan", function() NULL, texts[["import_rescan"]], output)
        # The ticks differ from what was imported (G3-13); only once the list has been drawn.
        changed <- shiny::reactive({
            held <- workflow_data$integration_import
            chosen <- input$views
            !is.null(held) && length(drawn) > 0L && !setequal(chosen %||% character(), held$views)
        })
        output$changed <- shiny::renderUI({
            if (!changed()) return(NULL)
            shiny::div(class = "alert alert-warning", sprintf(layout[["import_changed"]],
                length(workflow_data$integration_import$views), texts[["import_button"]]))
        })
        refused <- shiny::reactive(identical(status()$type, "error"))
        # An imported omic saved again since: the import is no longer of what the omics hold.
        saved_again <- shiny::reactive(!is.null(workflow_data$integration_import) && any(scan()$omics$status == "changed"))
        page <- shiny::reactive({
            found <- scan()
            usable <- found$omics$status %in% c("ready", "changed")
            ready <- sum(usable)
            others <- found$omics$omic[!usable]
            done <- !is.null(workflow_data$integration_import) && !changed() && !saved_again()
            state <- if (done) "done" else if (ready >= 2L) "ready" else "not_ready"
            one <- state == "not_ready" && ready == 1L && length(others) > 0L
            list(state = state, button = texts[["import_button"]], variant = if (one) "one",
                omic_name = if (one) tools::toTitleCase(others[[1L]]))
        })
        bar <- shiny::reactive({
            state <- page()$state
            if (refused()) return(list(state = "refused", text = layout[["bar_refused"]]))
            list(off = step_off(), state = state, text = if (state == "done") layout[["import_bar_done"]] else
                if (saved_again()) layout[["import_bar_saved_again"]] else
                if (changed()) layout[["import_bar_changed"]] else if (state == "ready") layout[["import_bar_ready"]])
        })
        head <- shiny::reactive({
            held <- workflow_data$integration_import
            ready <- sum(scan()$omics$status %in% c("ready", "changed"))
            if (!is.null(held)) return(sprintf(layout[["import_head_done"]], length(held$omics), length(held$views),
                as.integer(held$biological_samples)))
            if (refused()) return(layout[["import_head_refused"]])
            if (ready >= 2L) sprintf(layout[["import_head_ready"]], ready) else layout[["import_head_none"]]
        })
        integrationRegisterPage(output, workflow_data, "integration_import", page, bar, head)
        scan
    })
}

#' The tab statuses after a committed import: the import complete, the tab after it open and every later tab closed
#' (each later step is for the import it was made on; the shell's chain opens them again in order).
#' @param status The bus's `tab_status`.
#' @return The statuses.
#' @noRd
integrationImportStatus <- function(status) {
    keys <- names(status)
    at <- match("integration_import", keys)
    status[["integration_import"]] <- "complete"
    later <- keys[seq_along(keys) > at]
    if (length(later)) {
        status[[later[[1L]]]] <- "pending"
        for (key in later[-1L]) status[[key]] <- "disabled"
    }
    status
}

#' Open the integration store for an app session (KIT-138): a fresh folder under the project's integration scripts
#' folder, as the omics' session owners are opened (`createWorkflowSessionOwner`).
#' @param paths `project_dirs$integration`.
#' @return The store (`newIntegrationStateOwner`).
#' @noRd
integrationSessionOwner <- function(paths) {
    if (!is.character(paths$source_dir) || length(paths$source_dir) != 1L || !dir.exists(paths$source_dir)) {
        cli::cli_abort("the project has no integration scripts folder", class = "saved_entity_scope")
    }
    if (!workflowOwnerCapable()) {
        cli::cli_abort("the qs2, DuckDB and Arrow packages are needed", class = "saved_entity_unsupported")
    }
    root <- tempfile(".integration-native-", tmpdir = normalizePath(paths$source_dir, winslash = "/", mustWork = TRUE))
    newIntegrationStateOwner(root, "integration")
}
