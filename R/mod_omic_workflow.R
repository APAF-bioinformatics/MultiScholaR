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

# KIT-102 W4: the shared app shell of proteomics, lipidomics, metabolomics and transcriptomics, configured by
# `omicGuiConfig(<omic>)$shell` (utils_omic_gui_config.R). The public `mod_<omic>_ui/server` functions are thin wrappers
# over it. Every DOM id, test id, tabset id, tab value, module id and status key comes from the configuration and is
# today's; the markup is byte-identical to the four shells it replaces. Recorded divergence from conventions/R-shiny.md:
# the fluidRow and pill-tabset layout and the per-omic tab modules are kept (the byte-identical contract), under the
# existing-code rule of conventions/R.md.

# ------------------------------------------------------------------------------------------------
# The shell.
# ------------------------------------------------------------------------------------------------

#' The shared workflow shell's UI: the header (none for proteomics), the stepper, the extras' panels and the tabset.
#' @param id Module id (`<omic>_workflow` in the app).
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @noRd
mod_omic_workflow_ui <- function(id, config) {
    validateOmicGuiConfig(config)
    shell <- config$shell
    ns <- shiny::NS(id)
    # an extra's parts are named by the status key of the tab they belong to
    extras <- unlist(lapply(shell$extras, function(extra) omicGuiFunction(omicGuiComponent(extra)$ui)(ns)),
        recursive = FALSE)
    panels <- lapply(shell$tabs, function(tab) {
        omicWorkflowTabPanel(tab, style = shell$tab_style, ns = ns, more = extras[[tab$status_key]])
    })
    # the step list first, the next line under it, then the page
    tabset <- testid(do.call(shiny::tabsetPanel, c(list(id = ns(shell$tabset_id), type = "pills",
        header = shiny::uiOutput(ns("next_line"))), panels)), paste0(shell$testid, "-workflow-tabs"))
    # the omic's name is for screen readers only: the line under it says the same to the eye
    heading <- if (!is.null(shell$header_icon)) shiny::h2(class = "sr-only", paste(shell$label, "Workflow"))
    shiny::tagList(shiny::fluidRow(shiny::column(12, heading, shiny::uiOutput(ns("workflow_progress")), tabset)))
}

#' One workflow tab: its component's UI under the tab's test id. `icon_argument` (proteomics) gives the icon as
#' `tabPanel`'s argument and a line break; `icon_in_title` puts it in the title.
#' @noRd
omicWorkflowTabPanel <- function(tab, style, ns, more = NULL) {
    body <- shiny::div(`data-testid` = tab$testid, omicGuiComponentUi(tab$component, ns(tab$module_id)), more)
    if (identical(style, "icon_argument")) {
        return(shiny::tabPanel(tab$title, value = tab$value, icon = shiny::icon(tab$icon), shiny::br(), body))
    }
    shiny::tabPanel(title = shiny::tagList(shiny::icon(tab$icon), tab$title), value = tab$value, body)
}

#' The shared workflow shell's server: the bus and its registration, the session's state owner, the omics runner,
#' the extras, the tab servers in tab order, `active_tab`, the stepper and the status chain.
#' @param id Module id.
#' @param project_dirs Project directories by omic (`setupDirectories()`).
#' @param omic_type The omic, the key of `project_dirs`.
#' @param experiment_label The experiment label.
#' @param volumes Kept for the wrappers' signature; the tabs get `volumes = NULL`, as today.
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @return The bus, or NULL when `project_dirs` has no entry for `omic_type`.
#' @noRd
mod_omic_workflow_server <- function(id, project_dirs, omic_type, experiment_label, volumes = NULL, config) {
    validateOmicGuiConfig(config)
    # The module function's frame holds only the names the pre-KIT-102 shells held (workflow_data, experiment_paths,
    # qc_trigger, selected_tab): `testServer` evaluates a caller's expression with this frame and its parent as a data
    # mask, so any other local would shadow the caller's own variables (the entry-point suite's `steps`, for one).
    shiny::moduleServer(id, function(input, output, session) {
        workflow_data <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(config$shell))
        # The bus owns the session's progress trackers and payloads (KIT-013, KIT-030); helpers find it here.
        if (identical(config$shell$bus_registration, "userData")) {
            session$userData$workflow_data <- workflow_data
        } else {
            registerWorkflowOmicsBus(session, omic_type, workflow_data)
        }
        if (!omic_type %in% names(project_dirs)) {
            logger::log_error(paste("No directory information found for", omic_type))
            return()
        }
        experiment_paths <- project_dirs[[omic_type]]
        qc_trigger <- shiny::reactiveVal(NULL)
        selected_tab <- shiny::reactive(input[[config$shell$tabset_id]])
        startOmicWorkflow(input, output, session, config, list(workflow_data = workflow_data,
            project_dirs = project_dirs, experiment_paths = experiment_paths, omic_type = omic_type,
            experiment_label = experiment_label, qc_trigger = qc_trigger, selected_tab = selected_tab))
        workflow_data
    })
}

#' The shell's start, after the bus: the session's state owner (KIT-048, KIT-070), the omics runner under a managed
#' application (KIT-078; proteomics' owner is the DIA alias with its default omic and runs its managed steps per tab),
#' the extras, `active_tab` (for collect_state_digest), the tab servers in tab order, the stepper and the chain.
#' @param context The shell's values the components take: `workflow_data`, `project_dirs`, `experiment_paths`,
#'   `omic_type`, `experiment_label`, `qc_trigger` and `selected_tab`.
#' @noRd
startOmicWorkflow <- function(input, output, session, config, context) {
    shell <- config$shell
    workflow_data <- context$workflow_data
    if (identical(config$binding$runner, "omics_actions")) {
        workflow_data$state_manager <- config$binding$owner(workflow_data, context$experiment_paths, session,
            omic_type = context$omic_type)
        installWorkflowOmicsActions(session, workflow_data, context$omic_type, context$experiment_label,
            context$experiment_paths)
    } else {
        workflow_data$state_manager <- config$binding$owner(workflow_data, context$experiment_paths, session)
    }
    for (extra in shell$extras) omicGuiFunction(omicGuiComponent(extra)$server)(input, output, session, context)
    workflow_data$active_tab <- context$selected_tab
    for (tab in shell$tabs) omicGuiComponentServer(tab$component, tab$module_id, context)
    registerOmicWorkflowFrame(input, output, session, config, context)
    installOmicWorkflowChain(workflow_data, shell)
    invisible(NULL)
}

#' Where the user is, the next line and the step states the page script writes into the tabs (the circles of the former
#' stepper are gone: the tabs are the step list, and every one of them opens). The "go to" button selects its tab.
#' @noRd
registerOmicWorkflowFrame <- function(input, output, session, config, context) {
    shell <- config$shell
    omic <- context$omic_type
    workflow_data <- context$workflow_data
    frame <- shiny::reactive(omicWorkflowFrameValues(omic, context$experiment_label, context$experiment_paths,
        workflow_data, input[[shell$tabset_id]], shell))
    output$workflow_progress <- shiny::renderUI({
        value <- frame()
        omicPageFrameUi(session$ns, value$where, NULL, value$states)
    })
    output$next_line <- shiny::renderUI(omicNextLineUi(session$ns, frame()$next_step))
    shiny::observeEvent(input$next_go, {
        step <- frame()$next_step$step
        # a button that names a step inside the page: the page's module selects that tab
        if (!is.null(step)) workflow_data$omic_page_go <- list(step = step, n = input$next_go)
        tab <- frame()$next_step$tab
        if (!is.null(tab)) shiny::updateTabsetPanel(session, shell$tabset_id, selected = tab)
    })
    invisible(NULL)
}

#' Hands a page's state to the shell, for the next line: what the page alone knows (`state` and `button`, and as
#' needed `variant`, `step`, a `{name}` of the text table such as `samples`, or `loaded`). Call it from an observer.
#' @param workflowData The workflow bus.
#' @param key The page's status key.
#' @param value A list of those facts; a NULL entry is left out.
#' @noRd
setOmicPageState <- function(workflowData, key, value) {
    pages <- shiny::isolate(workflowData$page_states)
    if (!identical(pages[[key]], value)) {
        pages[[key]] <- value
        workflowData$page_states <- pages
    }
    invisible(value)
}

#' The frame's values. The next line is complete on the pages built on the shared parts (their state comes in
#' `workflowData$page_states`, see `setOmicPageState()`); on the other pages it only says where the work is, when it is not on the open page. Facts
#' that cannot be read leave the line out; they never stop the page.
#' @return `list(where, next_step, states)`.
#' @noRd
omicWorkflowFrameValues <- function(omic, experiment_label, experiment_paths, workflowData, selected, shell) {
    status <- workflowData$tab_status
    name <- paste0(toupper(substring(omic, 1L, 1L)), substring(omic, 2L))
    route <- tryCatch(workflowData$state_manager$workflow_type, error = function(error) NULL)
    # the route is named once the data are in, and only where it says more than the omic does
    named <- identical(status[[shell$tabs[[1L]]$status_key]], "complete") && length(route) == 1L && nzchar(route) &&
        !identical(toupper(route), toupper(omic))
    where <- list(omic = paste(c(name, if (named) gsub("_", " with ", route)), collapse = ", "), experiment = experiment_label, folder = experiment_paths$results_dir %||% experiment_paths$source_dir)
    facts <- tryCatch(omicSavedFacts(workflowData), error = function(error) {
        logger::log_debug(paste("The next line's facts could not be read:", conditionMessage(error)))
        NULL
    })
    if (is.null(facts)) return(list(where = where))
    pages <- workflowData$page_states
    differential <- pages[["differential_expression"]] %||% pages[["differential_analysis"]]
    if (omicEarlierReport(workflowData, facts$tab_status, experiment_paths)) {
        if (identical(facts$tab_status[["session_summary"]], "complete")) facts$tab_status[["session_summary"]] <- "pending"
        facts$report_earlier <- TRUE
    }
    if (isTRUE(differential$loaded) || isTRUE(pages$normalization$loaded)) {
        # a loaded session is what Run would test: nothing of the project's own table is owed (C1)
        facts$filter_open <- FALSE
        facts$normalised <- TRUE
    }
    keys <- vapply(shell$tabs, `[[`, character(1), "status_key")
    values <- vapply(shell$tabs, `[[`, character(1), "value")
    open <- keys[[max(1L, match(selected %||% values[[1L]], values), na.rm = TRUE)]]
    page <- pages[[open]]
    # On the Import page, a choice not yet imported: step list and next line both point here. Display only.
    if (identical(open, "setup_import") && isTRUE(pages$setup_import_changed)) {
        facts$outdated <- union(facts$outdated, "setup_import")
    }
    # While a Normalisation run goes its step is not done, though the run has already saved a normalised table.
    listed <- if (omicNormRunGoing(workflowOmicsManagedActions(omic))) utils::modifyList(facts, list(normalised = FALSE)) else facts
    states <- tryCatch(omicFactStates(omic, listed, shell$tabs), error = function(error) NULL)
    next_step <- tryCatch(omicWorkflowNextLine(omic, route, open, facts, states, page),
        error = function(error) omicNextLineFailed(conditionMessage(error)))
    # a page that says its own state always has a line
    if (!is.null(page) && !length(next_step$text)) next_step <- omicNextLineFailed("the line is empty")
    list(where = where, next_step = next_step, states = states)
}

#' A next line that could not be made. For a user it is logged and the line stays empty. In the tests
#' (`MULTISCHOLAR_STRICT_NEXT_LINE`, set by helper-ux-layout-next-line.R) it is an error outside a running app, and in
#' the app it is printed and shown, so that a browser journey fails on it.
#' @param why What went wrong.
#' @return NULL for a user; in a tested app a line that says so.
#' @noRd
omicNextLineFailed <- function(why) {
    said <- paste("The next line could not be made:", why)
    logger::log_warn(logger::skip_formatter(said))
    if (!nzchar(Sys.getenv("MULTISCHOLAR_STRICT_NEXT_LINE"))) return(NULL)
    session <- shiny::getDefaultReactiveDomain()
    if (is.null(session) || inherits(session, "MockShinySession")) rlang::abort(said, class = "omic_next_line_failed")
    message(said)
    list(text = said)
}

#' The next line for the open page.
#' @noRd
omicWorkflowNextLine <- function(omic, route, open, facts, states, page) {
    summary_page <- identical(open, "session_summary")
    earlier <- isTRUE(facts$report_earlier) && (summary_page || identical(omicWorkStep(omic, states), "session_summary"))
    if (earlier && summary_page && identical(page$state, "done")) page$state <- "ready"
    line <- omicWorkflowStepLine(omic, route, open, facts, states, page)
    # the differential page says this in its result card (`omicDaComparisonsChangedText()`), so only Design says it here
    if (isTRUE(facts$comparisons_changed) && identical(open, "design_matrix")) {
        line$text <- paste(paste("The comparisons on Design have changed since the analysis was run; its results are for",
            "the comparisons it tested."), line$text)
    }
    if (!earlier) return(line)
    said <- paste("A report from an earlier session is in the folder. Generate it again if the analysis has changed",
        "since.")
    line$text <- paste(c(said, line$text), collapse = " ")
    line
}

#' The line about the step the work stands at, without what the whole analysis has to add to it.
#' @noRd
omicWorkflowStepLine <- function(omic, route, open, facts, states, page) {
    # the frame's own fact: the sentence table does not know it
    facts$report_earlier <- facts$comparisons_changed <- NULL
    keys <- states$key
    if (!is.null(page)) {
        own <- Filter(Negate(is.null), page[setdiff(names(page), "loaded")])
        return(omicNextStep(omic, route, c(facts, list(page = open), own)))
    }
    work <- omicWorkStep(omic, states)
    if (!length(work) || identical(work, open)) return(NULL)
    later <- match(open, keys) > match(work, keys)
    if (!later && !identical(states$state[[match(open, keys)]], "done")) return(NULL)
    names <- omicPageNames(omic)
    name <- names[[if (work %in% c("differential_expression", "differential_analysis")) "differential" else work]]
    text <- omicFillText(omicNextStepTexts()[[if (later) "early" else "later"]]$text, list(page = name))
    list(text = text, tab = states$value[[match(work, keys)]], button = paste(if (later) "Go to" else "Open", name))
}

#' The initial bus: the configured fields in their order, `tab_status` in its place with the first tab `pending` and
#' the others `disabled`.
#' @noRd
omicWorkflowInitialBus <- function(shell) {
    keys <- vapply(shell$tabs, `[[`, character(1), "status_key")
    status <- stats::setNames(as.list(rep("disabled", length(keys))), keys)
    status[[1L]] <- "pending"
    bus <- shell$bus
    bus["tab_status"] <- list(status)
    bus
}

#' The stepper's steps (`render_workflow_stepper`), one per tab; a tab named in `optional` is marked so (A33).
#' @noRd
omicWorkflowSteps <- function(tabs, optional = NULL) {
    lapply(tabs, function(tab) {
        step <- list(name = tab$step_name, key = tab$status_key, icon = tab$step_icon)
        if (tab$status_key %in% optional) step$optional <- TRUE
        step
    })
}

#' The status chain, one observer per link in tab order: when a tab completes, the next opens. The import opens the
#' step after it itself (`completeOmicImport`), so the chain starts at the second tab. With `chain_rules$qc_bypass`,
#' a route in it marks the QC tab complete and opens the tab after it instead. No shell sets `chain_rules$qc_bypass`
#' since KIT-180 (VAL-26: label-free and TMT go through the protein-level QC); the branch is kept for the
#' configuration contract.
#' @noRd
installOmicWorkflowChain <- function(workflow_data, shell) {
    keys <- vapply(shell$tabs, `[[`, character(1), "status_key")
    bypass_routes <- shell$chain_rules$qc_bypass
    optional_keys <- shell$chain_rules$optional
    for (i in seq_along(keys)[-c(1L, length(keys))]) local({
        done <- keys[[i]]
        next_key <- keys[[i + 1L]]
        after <- if (i + 2L <= length(keys)) keys[[i + 2L]] else NULL
        skippable <- next_key %in% optional_keys
        bypassable <- !is.null(bypass_routes) && identical(next_key, "quality_control")
        shiny::observeEvent(workflow_data$tab_status[[done]], {
            status <- workflow_data$tab_status
            bypass <- FALSE
            if (bypassable && identical(status[[done]], "complete")) {
                workflow_type <- shiny::isolate(workflow_data$state_manager$workflow_type)
                bypass <- workflow_type %in% bypass_routes
                if (bypass) logger::log_info(sprintf("%s workflow detected, bypassing QC tab.", workflow_type))
            }
            updated <- advanceOmicWorkflowStatus(status, done, next_key, after, bypass, skippable)
            if (!identical(updated, status)) workflow_data$tab_status <- updated
        }, ignoreNULL = TRUE)
    })
    invisible(NULL)
}

#' One link of the chain: when `done` is complete, a disabled `next_key` becomes pending; with `bypass`, an incomplete
#' `next_key` becomes complete and a disabled `after` pending (mod_proteomics.R's TMT/LFQ rule before KIT-102; no shell
#' sets it since KIT-180, VAL-26). With `skippable`, a finished `done` opens `after` as well (the optional step between).
#' @return The statuses, changed or not.
#' @noRd
advanceOmicWorkflowStatus <- function(status, done, next_key, after = NULL, bypass = FALSE, skippable = FALSE) {
    if (!identical(status[[done]], "complete")) return(status)
    if (!bypass) {
        if (identical(status[[next_key]], "disabled")) status[[next_key]] <- "pending"
        # A33: a step that may be skipped does not hold back the one after it.
        if (skippable && !is.null(after) && identical(status[[after]], "disabled")) status[[after]] <- "pending"
        return(status)
    }
    if (!identical(status[[next_key]], "complete")) {
        status[[next_key]] <- "complete"
        if (!is.null(after) && identical(status[[after]], "disabled")) status[[after]] <- "pending"
    }
    status
}

# ------------------------------------------------------------------------------------------------
# The component registry.
# ------------------------------------------------------------------------------------------------

#' A GUI component by id: today's public tab module (`ui`, `server`: function names, looked up when the UI is built or
#' the server starts, so a test's namespace stub replaces them), how the shell calls its server (`call`) and the
#' configuration it is given (`config`, trx's). An extra (`peptide_checkpoint`) has `ui(ns)` and `server(input, output, session,
#' context)` only.
#' @param id A component id, as `shell$tabs[[i]]$component` or `shell$extras` name it.
#' @noRd
omicGuiComponent <- function(id) {
    components <- omicGuiComponents()
    if (!is.character(id) || length(id) != 1L || !id %in% names(components)) {
        cli::cli_abort("{.val {id}} is not a GUI component.", class = "omic_gui_config_invalid")
    }
    components[[id]]
}

#' The registry. Lipid and metab call their own tab modules (the pre-KIT-102 mod_lipidomics.R:207-263, the same lines
#' in mod_metabolomics.R); trx calls the shared modules under its configuration, its normalisation without
#' `selected_tab` (mod_transcriptomics.R:258-264; KIT-109: no longer the lipid modules under a profile); proteomics its
#' own (mod_proteomics.R:328-374). A component with `config` (an omic and the configuration group its module takes,
#' NULL for the whole configuration) is given that configuration as `config`.
#' @noRd
omicGuiComponents <- function() {
    component <- function(module, call, config = NULL) {
        list(ui = paste0("mod_", module, "_ui"), server = paste0("mod_", module, "_server"), call = call,
            config = config)
    }
    feature <- function(prefix, module = prefix, omic = NULL) {
        calls <- c(import = "import", design = "design", qc = "qc", norm = if (is.null(omic)) "tab_selected" else "tab",
            da = "tab", summary = "summary")
        groups <- list(norm = "norm", da = "da", summary = "summary")
        stats::setNames(lapply(names(calls), function(tab) {
            config <- if (!is.null(omic)) list(omic = omic, group = groups[[tab]])
            component(paste0(module, "_", tab), calls[[tab]], config)
        }), paste0(prefix, "_", names(calls)))
    }
    prot <- list(prot_import = component("prot_import", "import"), prot_design = component("prot_design", "design"),
        prot_qc = component("prot_qc", "qc_named"), prot_norm = component("prot_norm", "tab_selected_positional"),
        prot_da = component("prot_da", "tab_selected_positional"),
        prot_enrich = component("prot_enrich", "tab_selected_positional"),
        prot_summary = component("prot_summary", "summary"))
    extras <- list(peptide_checkpoint = list(ui = "protPeptideCheckpointUi", server = "protPeptideCheckpointServer"))
    c(feature("lipid"), feature("metab"), feature("trx", "omic", omic = "transcriptomics"), prot, extras)
}

#' A component's UI under its module id.
#' @noRd
omicGuiComponentUi <- function(id, module_id) {
    component <- omicGuiComponent(id)
    ui <- omicGuiFunction(component$ui)
    if (is.null(component$config)) ui(module_id) else ui(module_id, omicGuiComponentConfig(component$config))
}

#' A component's configuration: the omic's, or its named group.
#' @noRd
omicGuiComponentConfig <- function(spec) {
    config <- omicGuiConfig(spec$omic)
    if (is.null(spec$group)) config else config[[spec$group]]
}

#' A component's server under its module id, with the arguments its call names.
#' @noRd
omicGuiComponentServer <- function(id, module_id, context) {
    component <- omicGuiComponent(id)
    server <- omicGuiFunction(component$server)
    if (!is.null(component$config)) {
        return(callOmicGuiComponent(component$call, server, module_id, context,
            config = omicGuiComponentConfig(component$config)))
    }
    callOmicGuiComponent(component$call, server, module_id, context)
}

#' The tab servers' argument shapes, as the pre-KIT-102 shells passed them; `...` is trx's `config`.
#' @noRd
callOmicGuiComponent <- function(call, server, module_id, context, ...) {
    data <- context$workflow_data
    paths <- context$experiment_paths
    omic <- context$omic_type
    label <- context$experiment_label
    switch(call,
        import = server(module_id, data, paths, volumes = NULL, ...),
        design = server(module_id, data, paths, volumes = NULL, qc_trigger = context$qc_trigger, ...),
        qc = server(module_id, data, paths, omic, label, context$qc_trigger, ...),
        qc_named = server(module_id, data, paths, omic, label, qc_trigger = context$qc_trigger, ...),
        tab = server(module_id, data, paths, omic, label, ...),
        tab_selected = server(module_id, data, paths, omic, label, selected_tab = context$selected_tab, ...),
        tab_selected_positional = server(module_id, data, paths, omic, label, context$selected_tab, ...),
        summary = server(module_id, context$project_dirs, omic, label, data, ...),
        cli::cli_abort("{.val {call}} is not a component call.", class = "omic_gui_config_invalid"))
}

#' A GUI function by name, looked up in the package namespace when it is called; a function is returned as it is.
#' @noRd
omicGuiFunction <- function(name) {
    if (is.function(name)) return(name)
    get(name, mode = "function")
}
