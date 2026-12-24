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

# VAL-1254 (owner's P-1): the transcriptomics session export and load. The file is the native session archive the
# proteomics export writes (`runDIANativeSessionExport`, `openDIANativeSession`): the whole owner (every state, product,
# record entry and the RUV factors), the tab's bus values and the project files of the steps done so far. No format is
# added. The buttons stand where lipidomics and metabolomics have theirs: the export on the Normalization tab, the load
# on the differential tab.

#' The bus values a transcriptomics session saves and puts back.
#' @noRd
trxSessionBusFields <- function() {
    c("contrasts_tbl", "contrasts", "design_matrix", "config_list", "column_mapping", "data_format", "data_type",
        "ruv_control_list", "design_formula_saved", "da_ui_params", "processing_log", "organism_name", "taxon_id")
}

#' The project folders whose files travel with a session, named by their folder in the archive.
#' @noRd
trxSessionRoots <- function(paths) {
    roots <- list(source = paths$source_dir, gene_qc = paths$gene_qc_dir, publication_graphs = paths$publication_graphs_dir,
        da = paths$da_output_dir)
    roots[!vapply(roots, is.null, logical(1))]
}

#' The files of the steps done so far: the imported and design files at the top of the source folder, the QC and
#' publication figures and, after a differential analysis, its tables. The session files themselves and the two files the
#' Summary writes anew from the loaded state (`study_parameters.txt`, `analysis_record.json`) are left out.
#' @param manager The session's state owner.
#' @param paths The omic's project folders.
#' @return Named `list(source, destination)` specifications, as `runDIANativeSessionExport`'s `dependencies`.
#' @noRd
collectTrxSessionFiles <- function(manager, paths) {
    specs <- resolveDIANativeDependencies(manager)
    roots <- trxSessionRoots(paths)
    if (is.null(manager$.context$snapshot$da_results)) roots$da <- NULL
    for (area in names(roots)) {
        files <- list.files(roots[[area]], recursive = !identical(area, "source"), include.dirs = FALSE)
        files <- files[!dir.exists(file.path(roots[[area]], files))]
        if (identical(area, "source")) {
            files <- files[!grepl("^(filtered_session|export_complete_|native_export_complete_)", files) &
                !files %in% c("study_parameters.txt", "analysis_record.json")]
        }
        for (name in files) {
            specs[[sprintf("gui_%05d", length(specs) + 1L)]] <- list(source = file.path(roots[[area]], name),
                destination = paste(area, name, sep = "/"))
        }
    }
    specs
}

#' Keep a bus table (a data frame, a saved reference or a named list of either) under the owner.
#' @noRd
saveTrxSessionTable <- function(value, label, manager) {
    if (is.null(value) || isSavedWorkflowReference(value) || is.data.frame(value)) {
        return(saveDIAOwnedValue(value, label, manager))
    }
    stats::setNames(lapply(names(value), function(name) saveTrxSessionTable(value[[name]], paste0(label, "-", name), manager)),
        names(value))
}

#' The summary text beside the archive, as the lipidomics and metabolomics exports write one.
#' @noRd
trxSessionSummaryText <- function(metadata, archive_name) {
    contrasts <- metadata$bus$contrasts_tbl
    sprintf(paste("Transcriptomics Normalized Session Data Export Summary",
        "===================================================", "", "Export Timestamp: %s", "Session File: %s",
        "Samples in the design: %d", "", "Contrasts:", "%s", "",
        "This data is ready for differential expression analysis.",
        "Use 'Load Filtered Session' on the Differential Expression tab to open it.", "", sep = "\n"),
        format(metadata$export_timestamp, "%Y-%m-%d %H:%M:%S"), archive_name, NROW(metadata$bus$design_matrix),
        if (!is.null(contrasts) && nrow(contrasts)) {
            paste(contrasts$friendly_names %||% contrasts$contrasts, collapse = "\n")
        } else "None defined")
}

#' Set the application's "this work was exported" signal (the desktop window's `markSessionExported`), where the
#' application has it.
#' @noRd
markTrxSessionExported <- function(workflowData, session = shiny::getDefaultReactiveDomain()) {
    mark <- get0("markSessionExported", mode = "function")
    if (!is.null(mark)) mark(workflowData, session = session)
    invisible(NULL)
}

#' What the Normalization tab shows of its last run and only the tab holds: the control-gene search's result and what
#' the run did with the design. A figure is kept as its drawn form, which carries no live objects.
#' @noRd
trxSessionNormTab <- function(normData) {
    drawn <- function(plot) if (inherits(plot, "ggplot")) ggplot2::ggplotGrob(stripProtNormQcPlotOwners(plot)) else plot
    grid <- lapply(shiny::isolate(normData$ruv_optimization_results), function(result) {
        result$cancor_plot <- drawn(result$cancor_plot)
        result
    })
    design <- shiny::isolate(normData$ruv_design_result)
    if (!is.null(design$separation_plot)) design$separation_plot <- drawn(design$separation_plot)
    list(ruv_optimization_results = grid, ruv_design_result = design)
}

#' A kept figure as the tab's renderers draw it.
#' @noRd
trxSessionPlot <- function(plot) if (inherits(plot, "grob")) cowplot::ggdraw() + cowplot::draw_grob(plot) else plot

#' Export the transcriptomics session (the `norm$export$handler`; the tab has checked that the head is the last
#' normalisation's).
#' @return The publication receipt, or FALSE, invisibly.
#' @noRd
exportTrxNormSession <- function(input, workflowData, experimentPaths, experimentLabel, normData, addLog, config,
    notify = shiny::showNotification) {
    report_failure <- function(e) {
        message <- cli::ansi_strip(conditionMessage(e))
        logger::log_error(logger::skip_formatter(paste("*** ERROR in session export:", message, "***")))
        addLog(paste("Export error:", message))
        notify(paste("Export error:", message), type = "error", duration = 10)
        invisible(FALSE)
    }
    tryCatch({
        manager <- workflowData$state_manager
        runner <- workflowOmicsManagedActions("transcriptomics")
        if (!is.null(runner) && !is.null(shiny::isolate(runner$step$active()))) {
            stop("A step is still running. Press 'Export Normalized Data' again when it has finished.", call. = FALSE)
        }
        source_dir <- omicNormExportDir(experimentPaths)
        result <- withWorkflowStateScope(manager, function() {
            bus <- shiny::isolate(stats::setNames(lapply(trxSessionBusFields(), function(field) workflowData[[field]]),
                trxSessionBusFields()))
            references <- list()
            for (field in c("data_tbl", "data_cln")) {
                value <- shiny::isolate(workflowData[[field]])
                if (!is.null(value)) references[[field]] <- saveTrxSessionTable(value, field, manager)
            }
            metadata <- list(omic_type = "transcriptomics", experiment_label = experimentLabel, export_timestamp = Sys.time(),
                config_list = bus$config_list, bus = bus[names(bus) != "config_list"], norm_tab = trxSessionNormTab(normData))
            runDIANativeSessionExport(manager, metadata, source_dir, extra_references = references,
                dependencies = collectTrxSessionFiles(manager, experimentPaths),
                prepare_outputs = function(metadata, request) {
                    writeLines(trxSessionSummaryText(metadata, request$archive_name),
                        file.path(source_dir, "filtered_session_summary.txt"))
                })
        })
        path <- result$publication$archive_path
        markTrxSessionExported(workflowData)
        addLog(paste("Exported comprehensive session data to:", path))
        notify(sprintf("Session data exported successfully!\nSaved as: %s\nSee summary file for details.", basename(path)),
            type = "message", duration = 10)
        invisible(result$publication)
    }, error = report_failure)
}

#' Put the Normalization tab back as the run left it (`norm$export$restore`, on a loaded session): it can be exported
#' again, and Reset returns to the table the run started from.
#' @noRd
restoreTrxNormTabState <- function(workflowData, normData, config) {
    manager <- shiny::isolate(workflowData$state_manager)
    binding <- config$binding$binding
    history <- as.character(unlist(manager$getHistory()))
    if (!"trx_ruvs" %in% history) return(invisible(FALSE))
    before <- rev(history[seq_len(match("trx_ruvs", history) - 1L)])
    start <- Find(function(state) !omicNormalisedLineage(binding, manager, getWorkflowStateReference(manager, state)), before)
    normData$post_filter_obj <- if (!is.null(start)) getWorkflowStateReference(manager, start)
    normData$ruv_corrected_obj <- getWorkflowStateReference(manager, "trx_ruvs")
    normData$normalization_complete <- TRUE
    normData$ruv_complete <- TRUE
    held <- shiny::isolate(workflowData$trx_session_norm_tab)
    normData$ruv_optimization_results <- lapply(held$ruv_optimization_results %||% list(), function(result) {
        result$cancor_plot <- trxSessionPlot(result$cancor_plot)
        result
    })
    design <- held$ruv_design_result
    if (!is.null(design$separation_plot)) design$separation_plot <- trxSessionPlot(design$separation_plot)
    normData$ruv_design_result <- design
    normData$plot_refresh_trigger <- shiny::isolate(normData$plot_refresh_trigger %||% 0) + 1
    invisible(TRUE)
}

#' The sentences a refused session is answered with (DRAFT wording for the owner).
#' @noRd
trxSessionRefusalTexts <- function() {
    list(
        none = paste("No exported session was found in this project folder. Press 'Export Normalized Data' on the",
            "Normalization tab first, or choose a saved session file (ending .msdia.tar) above."),
        damaged = paste("This is not a complete MultiScholaR session file, so it was not loaded. The open project is",
            "unchanged. Choose another file ending .msdia.tar, or export the session again."),
        other = paste("This session file was saved from %s, not from transcriptomics, so it was not loaded. The open",
            "project is unchanged. Choose a transcriptomics session file."),
        busy = "A step is still running. Press 'Load Filtered Session' again when it has finished.")
}

#' Open an archive into a private folder of the project, or refuse it in a plain sentence. Nothing of a refused file stays
#' in the project.
#' @noRd
openTrxSessionArchive <- function(archive, source_dir) {
    staged <- function() list.files(source_dir, pattern = "^[.]dia-native-import-", all.files = TRUE, full.names = TRUE)
    before <- staged()
    refuse <- function(text) {
        unlink(setdiff(staged(), before), recursive = TRUE)
        rlang::abort(text, class = "trx_session_refused")
    }
    imported <- tryCatch(openDIANativeSession(archive, source_dir), error = function(error) {
        logger::log_error(logger::skip_formatter(paste("The session file was refused:", conditionMessage(error))))
        refuse(trxSessionRefusalTexts()$damaged)
    })
    workflow <- imported$manager$.context$store$identity$workflow_id
    if (!identical(workflow, "TRANSCRIPTOMICS")) {
        closeDIAStateAdapter(imported$manager)
        refuse(sprintf(trxSessionRefusalTexts()$other,
            if (tolower(workflow) %in% omicsWorkflowTypes()) tolower(workflow) else "proteomics"))
    }
    imported
}

#' Copy the session's files into the project. A file already there with other content is moved, not overwritten, into
#' `replaced_by_session_load_<time>/` of the source folder. On a failure the project is put back.
#' @param imported `openTrxSessionArchive`'s value.
#' @param paths The omic's project folders.
#' @return `list(moved, folder)`, the files set aside and their folder.
#' @noRd
restoreTrxSessionFiles <- function(imported, paths) {
    roots <- trxSessionRoots(paths)
    if (is.null(roots$source)) cli::cli_abort("the project has no source folder", class = "saved_entity_scope")
    folder <- file.path(roots$source, paste0("replaced_by_session_load_", format(Sys.time(), "%Y%m%d_%H%M%S")))
    created <- character()
    moved <- list()
    completed <- FALSE
    on.exit(if (!completed) {
        unlink(created)
        for (entry in moved) file.rename(entry$aside, entry$target)
    }, add = TRUE)
    for (dependency in imported$dependencies) {
        parts <- strsplit(dependency$destination, "/", fixed = TRUE)[[1L]]
        relative <- paste(parts[-1L], collapse = "/")
        if (!parts[[1L]] %in% names(roots)) next
        checkSavedEntityPath(imported$manager$.context$store, relative)
        target <- file.path(roots[[parts[[1L]]]], relative)
        if (file.exists(target)) {
            if (identical(describeDIANativeFile(target), describeDIANativeFile(dependency$path))) next
            aside <- file.path(folder, parts[[1L]], relative)
            dir.create(dirname(aside), recursive = TRUE, showWarnings = FALSE)
            if (!file.rename(target, aside)) cli::cli_abort("cannot set aside {.file {target}}", class = "saved_entity_write")
            moved[[length(moved) + 1L]] <- list(target = target, aside = aside)
        }
        dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
        created <- c(created, target)
        if (!file.copy(dependency$path, target, overwrite = FALSE)) {
            cli::cli_abort("cannot write {.file {target}}", class = "saved_entity_write")
        }
    }
    completed <- TRUE
    list(moved = length(moved), folder = folder)
}

#' Replace the tab's owner with the session's and put the bus back.
#' @return `restoreTrxSessionFiles`' value and the session's metadata.
#' @noRd
adoptTrxSession <- function(imported, workflowData, session, paths) {
    manager <- imported$manager
    adopted <- FALSE
    on.exit(if (!adopted) {
        extracted <- dirname(manager$.context$store$directory)
        closeDIAStateAdapter(manager)
        removeDIAReplacedSessionFolder(extracted, NULL, paths)
    }, add = TRUE)
    metadata <- resolveDIAStateValue(manager$.context, manager$.context$native_metadata_reference)
    restored <- restoreTrxSessionFiles(imported, paths)
    manager$.context$experiment_paths <- paths
    previous <- shiny::isolate(workflowData$state_manager)
    replaced_root <- if (inherits(previous, "DIAStateAdapter")) dirname(previous$.context$store$directory)
    # G2-06: tables the replaced owner held would point into a closed store; they are released with it.
    for (field in c("data_tbl", "data_cln", "ruv_normalised_for_da_analysis_obj")) {
        if (isSavedWorkflowReference(shiny::isolate(workflowData[[field]]))) workflowData[[field]] <- NULL
    }
    if (inherits(previous, "DIAStateAdapter")) closeDIAStateAdapter(previous)
    workflowData$state_manager <- attachDIAStateSession(manager, session, workflowData, omic_type = "transcriptomics")
    for (field in names(metadata$bus)) workflowData[[field]] <- metadata$bus[[field]]
    workflowData$config_list <- metadata$config_list
    for (field in names(imported$extra_references)) workflowData[[field]] <- imported$extra_references[[field]]
    adopted <- TRUE
    if (!is.null(replaced_root)) {
        removeDIAReplacedSessionFolder(replaced_root, dirname(manager$.context$store$directory), paths)
    }
    status <- shiny::isolate(workflowData$tab_status)
    if (!is.null(status)) {
        status[c("setup_import", "design_matrix", "quality_control", "normalization")] <- "complete"
        status[["differential_analysis"]] <- "pending"
        workflowData$tab_status <- status
    }
    workflowData$trx_session_norm_tab <- metadata$norm_tab
    workflowData$native_session_restored <- Sys.time()
    workflowData$state_update_trigger <- Sys.time()
    c(restored, list(metadata = metadata))
}

#' The differential tab's load (`da$session_load$handler`), answering as `loadWorkflowOmicsDaSession` does.
#' @param chosen The session file the user chose, or NULL for the project's latest export.
#' @param reading `function()` called once the file is found.
#' @return `status` ("missing", "error" or "success"), `message`, `contrast_choices`.
#' @noRd
loadTrxDaSession <- function(session, workflowData, tab, experimentPaths, chosen = NULL, reading = function() NULL) {
    tryCatch({
        runner <- workflowOmicsManagedActions("transcriptomics")
        if (!is.null(runner) && !is.null(shiny::isolate(runner$step$active()))) {
            return(list(status = "missing", message = trxSessionRefusalTexts()$busy))
        }
        source_dir <- experimentPaths$source_dir
        pointer <- if (!is.null(source_dir)) file.path(source_dir, "filtered_session_latest.json")
        if (is.null(source_dir) || !dir.exists(source_dir) || is.null(chosen) && !file.exists(pointer)) {
            return(list(status = "missing", message = trxSessionRefusalTexts()$none))
        }
        reading()
        archive <- chosen %||% tryCatch(readDIANativeLatestPath(pointer),
            error = function(error) rlang::abort(trxSessionRefusalTexts()$damaged, class = "trx_session_refused"))
        loaded <- adoptTrxSession(openTrxSessionArchive(archive, source_dir), workflowData, session, experimentPaths)
        tab$da_results_list <- NULL
        tab$analysis_complete <- FALSE
        tab$current_state_name <- NULL
        contrasts <- loaded$metadata$bus$contrasts_tbl
        tab$contrasts_available <- contrasts
        message <- sprintf("Session of %s loaded. Next: press 'Run Differential Expression'.",
            format(loaded$metadata$export_timestamp, "%Y-%m-%d %H:%M"))
        if (loaded$moved > 0L) {
            message <- paste(message, sprintf(paste("%d file(s) in this project differed from the session's and were",
                "moved to %s."), loaded$moved, loaded$folder))
        }
        markTrxSessionExported(workflowData, session) # the loaded work is the file's
        list(status = "success", message = message,
            contrast_choices = if (!is.null(contrasts) && nrow(contrasts)) contrasts$friendly_names %||% contrasts$contrasts)
    }, error = function(error) {
        message <- cli::ansi_strip(conditionMessage(error))
        logger::log_error(logger::skip_formatter(paste("Error loading session:", message)))
        list(status = "error", message = if (inherits(error, "trx_session_refused")) message else
            paste("The session could not be loaded, and the open project is unchanged. Reason:", message))
    })
}

#' The chooser of a saved session file on the differential tab (as proteomics').
#' @noRd
trxDaSessionChooser <- function(ns) {
    chooser <- if (requireNamespace("shinyFiles", quietly = TRUE) && !is_test_mode()) {
        shiny::tagList(shinyFiles::shinyFilesButton(ns("session_archive"), "Choose saved session (optional)",
            "Choose a saved session", multiple = FALSE), chooserPathInput(ns, "session_archive_typed"))
    } else {
        shiny::fileInput(ns("session_archive_standard"), "Saved session (optional):", accept = ".tar")
    }
    shiny::tagList(chooser, shiny::helpText("Without a choice, the last session exported in this project is loaded."))
}

#' Register the chooser and give the function that reads it at the Load click: `list(ok, path)`, `ok` FALSE when the
#' typed text was refused (KIT-380).
#' @noRd
registerTrxDaSessionChooser <- function(input, session) {
    typed <- NULL
    if (requireNamespace("shinyFiles", quietly = TRUE) && !is_test_mode()) {
        shinyFiles::shinyFileChoose(input, "session_archive", roots = chooserDefaultVolumes, session = session,
            filetypes = "tar")
        typed <- registerChooserFilePath(input, session, "session_archive", "session_archive_typed",
            chooserDefaultVolumes, "tar")
    }
    function() {
        if (!is.null(typed)) {
            if (!isTRUE(typed$sync())) return(list(ok = FALSE))
            return(list(ok = TRUE, path = typed$path()))
        }
        list(ok = TRUE, path = input$session_archive_standard$datapath)
    }
}
