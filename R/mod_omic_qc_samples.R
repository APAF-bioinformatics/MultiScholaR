# KIT-341 (VAL-834): the shared sample quality sub-tab of the transcriptomics, metabolomics and lipidomics QC tabs.
# The measures and the outlier flag are in func_omics_sample_qc.R. The tab marks possible outliers and removes nothing
# by itself: the user chooses the samples and presses the button. The removal is the declared step
# `<prefix>_sample_removal`, so it is recorded, replays and is reverted by the shared Revert (previous state).
# All user-facing wording in this file is DRAFT for the owner.

#' The sample quality sub-tab's UI.
#' @param id Module id (`samples`).
#' @param config An omic GUI configuration.
#' @noRd
mod_omic_qc_samples_ui <- function(id, config) {
    ns <- shiny::NS(id)
    shiny::tabPanel(omicQcTabTitle(config, "omic_qc_samples"),
        omicActionBarUi(ns, main = shiny::actionButton(ns("check_samples"), "Check Samples", class = "btn-info"),
            others = list(shiny::actionButton(ns("remove_samples"), "Remove Selected Samples", class = "btn-danger"),
                shiny::actionButton(ns("revert_samples"), "Revert", class = "btn-warning")), slots = TRUE),
        shiny::fluidRow(
        shiny::column(4, shiny::wellPanel(
            shiny::h4("Sample Quality"),
            shiny::p("Check how each sample compares with the others: how much was measured in it, and how closely its values follow",
                "those of the other samples."),
            shiny::tags$details(shiny::tags$summary("Details"), shiny::helpText("A sample is flagged when its median correlation with the other samples is below the lower fence",
                "(first quartile minus 1.5 times the interquartile range) of all samples' median correlations. A flag is only a hint:",
                "nothing is removed unless you choose it. At least 4 samples are needed for the flag.",
                if (identical(config$binding$binding$omic_type, "transcriptomics"))
                    paste("The correlation is calculated on log2 counts per million of the genes that have a count in at least one sample.")
                else paste("The correlation is calculated on log2 values, separately for each assay; a sample is flagged if it is an outlier",
                    "in any assay, and the assay is named."))),
            shiny::hr(),
            shiny::selectizeInput(ns("samples_to_remove"), "Samples to remove (optional)", choices = NULL, multiple = TRUE,
                width = "100%"),
            shiny::helpText("The chosen samples are removed from the data and from the design for all later steps. Revert",
                "takes back your last step. Removals made one straight after another come back together."),
            shiny::uiOutput(ns("group_warning")))),
        shiny::column(8, omicQcCardUi(ns,
            shiny::uiOutput(ns("flag_notice")),
            DT::DTOutput(ns("sample_table")),
            shiny::br(),
            shiny::div(id = ns("heatmap_box"), style = "display: none;", shinyjqui::jqui_resizable(
                shiny::plotOutput(ns("sample_heatmap"), height = "600px", width = "100%"))),
            details = shiny::verbatimTextOutput(ns("sample_results"))))))
}

#' The sample quality sub-tab's server.
#' @inheritParams mod_omic_qc_intensity_server
#' @noRd
mod_omic_qc_samples_server <- function(id, workflow_data, omic_type, experiment_label, config) {
    shiny::moduleServer(id, function(input, output, session) {
        registerOmicQcSamples(input, output, session, workflow_data, omic_type, config)
    })
}

#' The notice above the table: the flagged samples and the cutoff, or why there is no flag. With several assays the
#' cutoff is per assay and each flagged sample names the assays it is flagged in.
#' @param outliers `omicsSampleQcFlags()`.
#' @noRd
omicQcSamplesFlagText <- function(outliers) {
    fence <- outliers$fence
    if (all(is.na(fence))) return("The outlier flag needs at least 4 samples with a correlation; none is flagged.")
    several <- length(fence) > 1L
    # G3-26: a correlation is never below -1, so such a cutoff can flag nothing.
    unreachable <- !is.na(fence) & fence < -1
    where <- if (several) sprintf(" (%s)", paste(names(fence)[unreachable], collapse = ", ")) else ""
    notice <- if (any(unreachable)) paste0("No sample can be flagged here: the samples differ too much from each other for this check",
        where, ". Look at the table and the heatmap yourself.")
    if (all(unreachable[!is.na(fence)]) && !length(outliers$flagged)) return(notice)
    shown <- format(round(fence, 3), nsmall = 3)
    cutoff <- if (several) paste(sprintf("%s %s", names(fence), shown), collapse = "; ") else shown
    if (!length(outliers$flagged)) return(paste(c(sprintf("No sample is flagged (cutoff: median correlation %s).", cutoff),
        notice), collapse = " "))
    named <- vapply(outliers$flagged, function(sample) if (several) sprintf("%s (in %s)", sample,
        paste(outliers$flagged_assays[[sample]], collapse = ", ")) else sample, "")
    paste(c(sprintf("Flagged as possible outliers: %s (median correlation below %s). This is only a flag; nothing is removed unless you choose it.",
        paste(named, collapse = ", "), cutoff), notice), collapse = " ")
}

#' What the removal would leave a group with, said before it: groups that would keep fewer than two biological samples,
#' whose comparisons are then not tested. A warning, never a refusal (S-19).
#' @param design The design. @param sample_id,group_id Its columns. @param chosen The samples to remove.
#' @return Sentences, or none.
#' @noRd
omicQcSamplesGroupWarning <- function(design, sample_id, group_id, chosen) {
    if (!length(chosen) || !all(c(sample_id, group_id) %in% names(design))) return(character())
    design <- as.data.frame(design)
    design$group <- as.character(design[[group_id]])
    named <- !is.na(design$group) & nzchar(design$group)
    out <- design[[sample_id]] %in% chosen
    had <- daGroupSizes(design)
    has <- daGroupSizes(design[!out, , drop = FALSE])
    sentences <- lapply(unique(design$group[named & out]), function(group) {
        if (!any(named & !out & design$group == group)) {
            return(sprintf("Group %s will have no samples left. Comparisons with this group will not be tested.", group))
        }
        left <- if (group %in% names(has)) has[[group]] else 0L
        # a design with no replication at all is not a comparison's matter (`daOneSampleGroups`)
        if (left >= 2L || !any(had >= 2L)) return(NULL)
        sprintf("Group %s will have %s biological sample. Comparisons with this group will not be tested.", group,
            if (left) "1" else "no")
    })
    sentences <- as.character(unlist(sentences))
    if (length(sentences) && any(had >= 2L) && all(has < 2L)) {
        sentences <- c(sentences, "No group will keep two biological samples, so no comparison can be tested.")
    }
    sentences
}

#' The words of the removal button with `chosen` samples chosen.
#' @noRd
omicQcRemoveLabel <- function(chosen) {
    if (!chosen) "Remove Selected Samples" else sprintf("Remove %d sample%s", chosen, if (chosen == 1L) "" else "s")
}

#' The removal's result text.
#' @noRd
omicQcSamplesResultText <- function(removed, remaining) {
    sprintf("Samples removed: %d (%s)\nSamples remaining: %d", length(removed), paste(removed, collapse = ", "), length(remaining))
}

#' The sample quality sub-tab inside its module session: Check (the measures read from the head for this action only),
#' the removal of the chosen samples through the core's QC action, Revert, the table and the heat map.
#' @noRd
registerOmicQcSamples <- function(input, output, session, workflow_data, omic_type, config) {
    output$sample_results <- shiny::renderText("")
    omicQcKeepHidden(output, "sample_results")
    binding <- config$binding$binding
    working <- "omic_samples_removing"
    shown <- shiny::reactiveVal(NULL)
    removed <- shiny::reactiveVal(NULL) # the removal made in this session
    undone <- registerOmicQcUndone(workflow_data, "samples")
    title <- omicQcTabTitle(config, "omic_qc_samples")
    history <- omicQcHistory(session, workflow_data, omic_type)
    done <- shiny::reactive(paste0(binding$prefix, "_samples_removed") %in% history())
    running <- shiny::reactive(identical(omicQcBusyReason(session, "sample", binding$prefix), "This step is already running."))
    record <- omicQcFailureRecorder(session, workflow_data, omic_type, title)
    failure <- shiny::reactive(omicQcFailureOf(omicQcShared(session, omic_type, "failed")(), title, history()))
    reason <- function() omicQcBusyReason(session, "sample", binding$prefix) %||% omicQcHeadReason(workflow_data, config)
    check_off <- registerOmicAction(session, "check_samples", reason, "Check Samples", output)
    registerOmicAction(session, "remove_samples", function()
        reason() %||% if (!length(input$samples_to_remove)) "Choose at least one sample to remove." else {
            # a removal the step would always refuse is said before the press
            meta <- tryCatch(omicQcHeadMetadata(workflow_data, config), error = function(e) NULL)
            if (!is.null(meta)) omicsSampleRemovalRefusal(binding$omic_type, meta$design_matrix, meta$slots$sample_id,
                meta$slots$group_id, input$samples_to_remove)
        }, "Remove Selected Samples", output)
    shiny::observe({
        chosen <- length(input$samples_to_remove)
        shinyjs::toggleClass(id = "check_samples-slot", class = "omic-main", condition = is.null(shown()))
        shinyjs::toggleClass(id = "remove_samples-slot", class = "omic-main", condition = chosen > 0L)
        shiny::updateActionButton(session, "remove_samples", label = omicQcRemoveLabel(chosen))
    })
    shiny::observe(shinyjs::toggle(id = "heatmap_box", condition = !is.null(shown())))
    output$group_warning <- shiny::renderUI({
        chosen <- input$samples_to_remove
        shiny::req(length(chosen))
        meta <- tryCatch(omicQcHeadMetadata(workflow_data, config), error = function(e) NULL)
        warnings <- omicQcSamplesGroupWarning(meta$design_matrix, meta$slots$sample_id, meta$slots$group_id, chosen)
        if (length(warnings)) shiny::div(class = "alert alert-warning", lapply(warnings, shiny::p))
    })
    output$bar_status <- shiny::renderUI(omicQcBarStatus(title, running(), done(),
        "An optional check. Nothing is removed unless you choose it.", !is.null(workflow_data$state_manager),
        !is.null(failure()), check_off()))
    output$card <- shiny::renderUI({
        if (running()) return(omicQcCardHead("Removing the chosen samples. Please wait..."))
        if (!is.null(failure())) return(omicQcFailedHead(title, failure()))
        if (done()) {
            made <- removed()
            return(omicQcCardHead(if (is.null(made)) "Samples removed" else sprintf("Samples removed: %d, %d kept",
                length(made$removed), length(made$remaining)),
                c(if (!is.null(made)) paste0("Removed by your choice: ", paste(made$removed, collapse = ", "), "."),
                    if (is.null(made$all)) "Revert takes this removal back." else
                        sprintf("One press of Revert brings back: %s.", paste(made$all, collapse = ", ")))))
        }
        line <- omicQcUndone(undone(), history())
        if (!is.null(line)) {
            samples <- tryCatch(nrow(omicQcHeadMetadata(workflow_data, config)$design_matrix), error = function(e) NULL)
            return(omicQcCardHead(paste0("Undone.", if (length(samples)) sprintf(" The table now has %d samples.", samples)),
                line))
        }
        omicQcCardHead(if (is.null(shown())) "No result yet" else "Samples checked, none removed",
            if (is.null(shown())) "Press Check Samples above.")
    })

    refresh <- function() {
        tryCatch({
            omicQcHeadMetadata(workflow_data, config)
            # The check runs before normalisation: on a normalised (log-transformed) head it would log the data again.
            assertOmicQcHeadNotNormalised(binding, workflow_data$state_manager)
            object <- readWorkflowOmicsState(binding, workflow_data$state_manager)
            shiny::req(object)
            summary <- omicsSampleQcSummary(binding, object)
            rm(object)
            shown(summary)
            shiny::updateSelectizeInput(session, "samples_to_remove", choices = summary$table$Sample, selected = character())
            # the check went through: a removal refused earlier is no longer what the page speaks of
            if (identical(shiny::isolate(omicQcShared(session, omic_type, "failed")())$title, title)) record(NULL)
        }, error = function(e) {
            message <- paste("Error checking the samples:", e$message)
            logger::log_error(message)
            shiny::showNotification(message, type = "error", duration = 15)
        })
        invisible(NULL)
    }

    check_after_start <- qcClickAfterStart(input, "check_samples")
    shiny::observeEvent(input$check_samples, {
        if (!check_after_start()) return(invisible(NULL))
        shiny::req(workflow_data$state_manager)
        refresh()
    })

    remove_after_start <- qcClickAfterStart(input, "remove_samples")
    shiny::observeEvent(input$remove_samples, {
        if (!remove_after_start()) return(invisible(NULL))
        if (workflowPressRefused(session, own = "remove_samples")) return(invisible(NULL))
        shiny::req(workflow_data$state_manager)
        chosen <- input$samples_to_remove
        if (!length(chosen)) {
            shiny::showNotification("Choose at least one sample to remove.", type = "warning")
            return(invisible(NULL))
        }
        shiny::showNotification("Removing the chosen samples...", id = working, duration = NULL)
        record(NULL)
        # one Revert takes this removal back together with the ones made straight before it, and with no other
        head <- utils::tail(shiny::isolate(history()), 1L)
        tryCatch({
            omicQcHeadMetadata(workflow_data, config)
            assertOmicQcHeadNotNormalised(binding, workflow_data$state_manager)
            head <- shiny::isolate(omicQcHeadMetadata(workflow_data, config))
            deliver <- function(result, figure) {
                output$sample_results <- shiny::renderText(omicQcSamplesResultText(result$value$removed, result$value$remaining))
                after_removal <- identical(head, paste0(binding$prefix, "_samples_removed"))
                earlier <- if (after_removal) shiny::isolate(removed())$all
                # NULL: an earlier removal comes back too, but this session does not know its names
                removed(list(removed = result$value$removed, remaining = result$value$remaining,
                    all = if (!after_removal || !is.null(earlier)) union(earlier, result$value$removed)))
                logger::log_info(paste("Removed samples:", paste(result$value$removed, collapse = ", ")))
                shiny::removeNotification(working)
                shiny::showNotification(sprintf("%d sample(s) removed", length(result$value$removed)), type = "message")
                refresh()
            }
            runWorkflowOmicsQcAction(binding, workflow_data, omicsSampleRemovalStep(binding, chosen), deliver,
                function(arguments) NULL,
                failed = function(error) {
                    record(conditionMessage(error))
                    omicQcManagedFailed(error, working, "Error removing samples:")
                })
        }, error = function(e) {
            record(conditionMessage(e))
            message <- paste("Error removing samples:", conditionMessage(e))
            logger::log_error(message)
            shiny::showNotification(message, type = "error", duration = 15)
            shiny::removeNotification(working)
        })
    })

    registerOmicQcRevertObserver(input, output, "revert_samples", workflow_data, "sample_results", function() {
        shown(NULL)
        removed(NULL)
    }, "Reverted sample removal to")
    dropOmicQcOnRestart(workflow_data, output, "samples", list(shown, removed), "sample_results") # G3-01, G1-07

    output$flag_notice <- shiny::renderUI({
        shiny::req(shown())
        shiny::div(class = if (length(shown()$outliers$flagged)) "alert alert-warning" else "alert alert-info",
            omicQcSamplesFlagText(shown()$outliers))
    })
    output$sample_table <- DT::renderDT({
        shiny::req(shown())
        table <- DT::datatable(shown()$table, rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE), class = "compact stripe")
        flagged <- unique(shown()$table$Flagged[nzchar(shown()$table$Flagged)])
        if (!length(flagged)) return(table)
        # G4-02: dark text on the yellow row in both themes; the cell says "Check".
        DT::formatStyle(table, "Flagged", target = "row", backgroundColor = DT::styleEqual(flagged, rep("#fff3cd", length(flagged))),
            color = DT::styleEqual(flagged, rep("#1a1a1a", length(flagged))))
    })
    output$sample_heatmap <- shiny::renderPlot(alt = "Heatmap of the correlation between samples.", {
        shiny::req(shown())
        print(omicsSampleQcHeatmap(shown()$correlation, shown()$groups))
    })
    invisible(NULL)
}
