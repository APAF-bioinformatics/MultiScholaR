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

#' The file that says which project a folder is (VAL-1254, B-rule): written beside the session files at the first export,
#' so that a copied or moved project folder is still its own.
#' @noRd
TRX_SESSION_PROJECT_FILE <- "session_project_id.txt"

#' The files the app itself writes at the top of the source folder. Nothing else a user keeps there travels with a session.
#' @noRd
trxSessionSourcePattern <- function() {
    paste0("^(design_matrix[.]tab|contrast_strings[.]tab|contrasts(_tbl)?[.]tab|data_cln(_[^/]*)?[.]tab|config[.]ini|",
        "assay_manifest[.]txt|column_mapping[.]json|manifest[.]json|transcriptomics_import_summary[.]tsv|",
        "ruv_control_list[.]txt|study_parameters[.]txt|analysis_record[.]json|filtered_session_summary[.]txt)$")
}

#' Whether a file of a session could run as code: hidden files and folders (`.Rprofile`), R and R Markdown sources (the
#' report template is one) and the files that change how a report is rendered. Such files neither travel in a session nor
#' are written from one, whatever wrote the archive.
#' @param relative A path relative to a project folder, with `/`.
#' @return `TRUE` or `FALSE`.
#' @noRd
isSessionCodeFile <- function(relative) {
    parts <- strsplit(relative, "/", fixed = TRUE)[[1L]]
    any(startsWith(parts, ".")) ||
        grepl("[.](r|rmd|qmd|rnw|rprofile|lua)$|^_(output|site|bookdown)[.]ya?ml$|^rprofile[.]site$", parts[[length(parts)]],
            ignore.case = TRUE)
}

#' The files of a project folder that belong to the analysis, relative to each folder: the files the app writes in the
#' source folder, and the figures and tables of the other folders.
#' @param roots Named folders, as `trxSessionRoots`.
#' @return Character, `<area>/<relative path>`, named by the full path.
#' @noRd
trxSessionFolderFiles <- function(roots) {
    found <- character()
    for (area in names(roots)) {
        source <- identical(area, "source")
        files <- list.files(roots[[area]], recursive = !source, include.dirs = FALSE)
        files <- files[!dir.exists(file.path(roots[[area]], files))]
        if (source) files <- files[grepl(trxSessionSourcePattern(), files)]
        files <- files[!vapply(files, isSessionCodeFile, logical(1))]
        if (length(files)) {
            found <- c(found, stats::setNames(paste(area, files, sep = "/"), file.path(roots[[area]], files)))
        }
    }
    found
}

#' The files of the steps done so far: the imported and design files the app writes in the source folder, the QC and
#' publication figures and, after a differential analysis, its tables. The session files themselves and the files written
#' anew from the loaded state (`study_parameters.txt`, `analysis_record.json`, the export summary) are left out.
#' @param manager The session's state owner.
#' @param paths The omic's project folders.
#' @return Named `list(source, destination)` specifications, as `runDIANativeSessionExport`'s `dependencies`.
#' @noRd
collectTrxSessionFiles <- function(manager, paths) {
    specs <- resolveDIANativeDependencies(manager)
    roots <- trxSessionRoots(paths)
    if (is.null(manager$.context$snapshot$da_results)) roots$da <- NULL
    files <- trxSessionFolderFiles(roots)
    files <- files[!files %in% paste0("source/", c("study_parameters.txt", "analysis_record.json",
        "filtered_session_summary.txt"))]
    for (path in names(files)) {
        specs[[sprintf("gui_%05d", length(specs) + 1L)]] <- list(source = path, destination = files[[path]])
    }
    specs
}

#' Refuse an export before anything is recorded for it when a file of the analysis cannot travel: a name a session cannot
#' hold, or a file that cannot be read.
#' @noRd
checkTrxSessionExportFiles <- function(specs) {
    for (spec in specs) {
        if (!is.character(spec$source) || !file.exists(spec$source)) next
        problem <- if (grepl("[\\\\:]", spec$destination)) {
            "its name contains ':' or '\\', which a session file cannot hold. Rename it"
        } else if (file.access(spec$source, mode = 4L) != 0L) {
            "it cannot be read. Check the file's permissions"
        }
        if (!is.null(problem)) {
            rlang::abort(sprintf("The session was not saved. The file %s cannot be saved because %s, then press %s again.",
                spec$source, problem, "'Export Normalized Data'"), class = "trx_session_export_refused")
        }
    }
    invisible(TRUE)
}

#' The project's recorded identity, or NULL.
#' @noRd
readTrxSessionProject <- function(source_dir) {
    path <- file.path(source_dir, TRX_SESSION_PROJECT_FILE)
    if (!file.exists(path)) return(NULL)
    value <- readLines(path, n = 1L, warn = FALSE)
    if (length(value) && grepl("^[a-f0-9]{64}$", value)) value
}

#' The project's identity, recorded now when it has none.
#' @noRd
ensureTrxSessionProject <- function(source_dir) {
    identity <- readTrxSessionProject(source_dir)
    if (is.null(identity)) {
        identity <- digest::digest(list(Sys.time(), Sys.getpid(), tempfile(), source_dir), algo = "sha256")
        writeLines(identity, file.path(source_dir, TRX_SESSION_PROJECT_FILE))
    }
    identity
}

#' Whether the project folder holds a report template that differs from the app's: it does not travel with a session.
#' @noRd
trxSessionEditedTemplate <- function(source_dir) {
    templates <- list.files(source_dir, pattern = "[.]rmd$", ignore.case = TRUE, full.names = TRUE)
    app <- system.file("reports", "transcriptomics", package = "MultiScholaR")
    any(vapply(templates, function(path) {
        shipped <- file.path(app, basename(path))
        !file.exists(shipped) || !identical(unname(tools::md5sum(path)), unname(tools::md5sum(shipped)))
    }, logical(1)))
}

#' Drop the request of an export that did not finish, so that it blocks no later step and the export can be pressed again.
#' @noRd
discardTrxSessionExport <- function(manager, source_dir) {
    request <- manager$.context$export_pending
    if (is.null(request)) return(invisible(FALSE))
    unlink(file.path(source_dir, ".workflow-export", request$request_id), recursive = TRUE)
    manager$.context$export_pending <- NULL
    invisible(TRUE)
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
    state <- if (isTRUE(metadata$da_run)) "The differential expression analysis had been run when this was saved." else
        "This data is ready for differential expression analysis."
    sprintf(paste("Transcriptomics Normalized Session Data Export Summary",
        "===================================================", "", "Export Timestamp: %s", "Session File: %s",
        "Samples in the design: %d", "", "Contrasts:", "%s", "",
        "%s",
        "Use 'Load Filtered Session' on the Differential Expression tab to open it.",
        "The copy of the files as they were imported (the import_sources folder) does not travel with the session.", "",
        sep = "\n"),
        format(metadata$export_timestamp, "%Y-%m-%d %H:%M:%S"), archive_name, NROW(metadata$bus$design_matrix),
        if (!is.null(contrasts) && nrow(contrasts)) {
            paste(contrasts$friendly_names %||% contrasts$contrasts, collapse = "\n")
        } else "None defined", state)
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
    # A figure a load has put back is kept as the form it was saved in, so a loaded tab is exported again unchanged.
    drawn <- function(plot) {
        kept <- attr(plot, "session_grob", exact = TRUE)
        if (!is.null(kept)) return(kept)
        if (inherits(plot, "ggplot")) ggplot2::ggplotGrob(stripProtNormQcPlotOwners(plot)) else plot
    }
    grid <- lapply(shiny::isolate(normData$ruv_optimization_results), function(result) {
        result$cancor_plot <- drawn(result$cancor_plot)
        result
    })
    design <- shiny::isolate(normData$ruv_design_result)
    if (!is.null(design$separation_plot)) design$separation_plot <- drawn(design$separation_plot)
    list(ruv_optimization_results = grid, ruv_design_result = design,
        ruv_inputs = shiny::isolate(normData$ruv_run_inputs))
}

#' A kept figure as the tab's renderers draw it.
#' @noRd
trxSessionPlot <- function(plot) {
    if (!inherits(plot, "grob")) return(plot)
    figure <- cowplot::ggdraw() + cowplot::draw_grob(plot)
    attr(figure, "session_grob") <- plot
    figure
}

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
    manager <- workflowData$state_manager
    source_dir <- NULL
    tryCatch({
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
            files <- collectTrxSessionFiles(manager, experimentPaths)
            checkTrxSessionExportFiles(files)
            metadata <- list(omic_type = "transcriptomics", experiment_label = experimentLabel, export_timestamp = Sys.time(),
                config_list = bus$config_list, bus = bus[names(bus) != "config_list"], norm_tab = trxSessionNormTab(normData),
                project_identity = ensureTrxSessionProject(source_dir), edited_template = trxSessionEditedTemplate(source_dir),
                da_run = !is.null(manager$.context$snapshot$da_results))
            runDIANativeSessionExport(manager, metadata, source_dir, extra_references = references,
                dependencies = files,
                prepare_outputs = function(metadata, request) {
                    writeLines(trxSessionSummaryText(metadata, request$archive_name),
                        file.path(source_dir, "filtered_session_summary.txt"))
                })
        })
        path <- result$publication$archive_path
        manager$.context$trx_saved_generation <- manager$.context$head$entity_id
        markTrxSessionExported(workflowData)
        addLog(paste("Session saved to:", path))
        notify(sprintf("Session saved.\nFile: %s\nSee filtered_session_summary.txt for details.", basename(path)),
            type = "message", duration = 10)
        invisible(result$publication)
    }, error = function(e) {
        if (!is.null(source_dir) && !is.null(manager)) discardTrxSessionExport(manager, source_dir)
        report_failure(e)
    })
}

#' Put the Normalization tab back as the run left it (`norm$export$restore`, on a loaded session): it can be exported
#' again, and Reset returns to the table the run started from.
#' @noRd
restoreTrxNormTabState <- function(workflowData, normData, config) {
    manager <- shiny::isolate(workflowData$state_manager)
    binding <- config$binding$binding
    held <- shiny::isolate(workflowData$trx_session_norm_tab)
    # The options of the run go back on the tab (`registerOmicNormRuvDesign`), so that a second run is the same run.
    normData$ruv_run_inputs <- held$ruv_inputs
    if (length(held$ruv_inputs)) normData$ruv_restore <- list(values = held$ruv_inputs, at = Sys.time())
    history <- as.character(unlist(manager$getHistory()))
    if (!"trx_ruvs" %in% history) return(invisible(FALSE))
    before <- rev(history[seq_len(match("trx_ruvs", history) - 1L)])
    start <- Find(function(state) !omicNormalisedLineage(binding, manager, getWorkflowStateReference(manager, state)), before)
    normData$post_filter_obj <- if (!is.null(start)) getWorkflowStateReference(manager, start)
    normData$ruv_corrected_obj <- getWorkflowStateReference(manager, "trx_ruvs")
    normData$normalization_complete <- TRUE
    normData$ruv_complete <- TRUE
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
        busy = "A step is still running. Press 'Load Filtered Session' again when it has finished.",
        path = "There is no file at %s, so nothing was loaded. Check the path, or choose another file.",
        newer = paste("This session file was saved by a newer version of MultiScholaR, so it was not loaded. The open project is",
            "unchanged. Update MultiScholaR, then load the file again."),
        write = paste("The session was not loaded because a file could not be written. The open project is unchanged.",
            "Check the free disk space and the permissions of the project folder, then press 'Load Filtered Session' again."),
        different = paste("This session was saved from another analysis, and this project already holds a different one, so",
            "it was not loaded and nothing was changed. Press 'Start another project' (or open an empty project), then load",
            "the session there."),
        linked = paste("A folder or file inside this project is a link to another place (%s), so the session was not loaded",
            "and nothing was changed. Replace the link with an ordinary folder or file, or load into another project."))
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
    if (file.access(source_dir, mode = 2L) != 0L) refuse(trxSessionRefusalTexts()$write)
    imported <- tryCatch(openDIANativeSession(archive, source_dir), error = function(error) {
        reason <- conditionMessage(error)
        logger::log_error(logger::skip_formatter(paste("The session file was refused:", reason)))
        newer <- any(vapply(setdiff(staged(), before), function(directory) {
            schema <- tryCatch(jsonlite::read_json(file.path(directory, "manifest.json"))$schema, error = function(e) NULL)
            isTRUE(suppressWarnings(as.integer(sub("^multischolar[.]dia_native_session[.]v", "", schema %||% ""))) > 3L)
        }, logical(1)))
        # A cut file and a full disk both stop the unpacking; what the unpacking reported tells them apart.
        logs <- list.files(setdiff(staged(), before), pattern = "[.]log$", full.names = TRUE)
        full <- any(grepl("no space left|permission denied|read-only file system|disk quota",
            c(reason, unlist(lapply(logs, readLines, warn = FALSE))), ignore.case = TRUE))
        refuse(trxSessionRefusalTexts()[[if (newer) "newer" else if (full) "write" else "damaged"]])
    })
    workflow <- imported$manager$.context$store$identity$workflow_id
    if (!identical(workflow, "TRANSCRIPTOMICS")) {
        closeDIAStateAdapter(imported$manager)
        refuse(sprintf(trxSessionRefusalTexts()$other,
            if (tolower(workflow) %in% omicsWorkflowTypes()) tolower(workflow) else "proteomics"))
    }
    imported
}

#' The session's files by the place they go to in this project. Files that could run as code are left out, also when an
#' older or crafted archive lists them.
#' @return A list of `list(source, target, root)`, by target.
#' @noRd
trxSessionTargets <- function(imported, roots) {
    targets <- list()
    for (dependency in imported$dependencies) {
        parts <- strsplit(dependency$destination, "/", fixed = TRUE)[[1L]]
        relative <- paste(parts[-1L], collapse = "/")
        if (!parts[[1L]] %in% names(roots) || !nzchar(relative)) next
        checkSavedEntityPath(imported$manager$.context$store, relative)
        if (isSessionCodeFile(relative)) {
            logger::log_warn(logger::skip_formatter(paste("Not written from the session file:", dependency$destination)))
            next
        }
        target <- file.path(roots[[parts[[1L]]]], relative)
        targets[[target]] <- list(source = dependency$path, target = target, root = roots[[parts[[1L]]]])
    }
    targets
}

#' Refuse a project with a link where a session would write or set aside a file, as proteomics' restore does.
#' @noRd
checkTrxSessionLinks <- function(roots, targets) {
    refuse <- function(path) rlang::abort(sprintf(trxSessionRefusalTexts()$linked, path), class = "trx_session_refused")
    for (root in roots[dir.exists(unlist(roots))]) {
        entries <- list.files(root, recursive = TRUE, include.dirs = TRUE, all.files = TRUE, no.. = TRUE, full.names = TRUE)
        link <- Sys.readlink(entries)
        linked <- entries[!is.na(link) & nzchar(link)]
        if (length(linked)) refuse(linked[[1L]])
    }
    for (entry in targets) {
        link <- Sys.readlink(entry$target)
        if (!is.na(link) && nzchar(link)) refuse(entry$target)
    }
    invisible(TRUE)
}

#' The files of this project's analysis that are not the session's: other content, or not in the session at all. The files
#' written anew from the state (study parameters, record, export summary) are listed apart: they are set aside with a
#' replaced analysis but do not by themselves make the project differ.
#' @return `list(different, derived)`, full paths.
#' @noRd
trxSessionProjectFiles <- function(roots, targets) {
    files <- trxSessionFolderFiles(roots)
    same <- vapply(names(files), function(path) {
        !is.null(targets[[path]]) && identical(describeDIANativeFile(path), describeDIANativeFile(targets[[path]]$source))
    }, logical(1))
    derived <- files %in% paste0("source/", c("study_parameters.txt", "analysis_record.json", "filtered_session_summary.txt"))
    list(different = names(files)[!same & !derived], derived = names(files)[!same & derived])
}

#' What may happen to this project: `"load"` (empty, or its own with nothing to lose), `"confirm"` (its own, with files
#' that differ or work that was not exported) or `"different"` (another analysis: nothing is changed).
#' @noRd
trxSessionLoadRule <- function(imported, metadata, workflowData, paths) {
    roots <- trxSessionRoots(paths)
    targets <- trxSessionTargets(imported, roots)
    checkTrxSessionLinks(roots, targets)
    found <- trxSessionProjectFiles(roots, targets)
    manager <- shiny::isolate(workflowData$state_manager)
    # A new owner's history holds "initial" only: it has no work yet.
    history <- if (inherits(manager, "DIAStateAdapter")) setdiff(unlist(manager$getHistory()), "initial")
    all_files <- trxSessionFolderFiles(roots)
    empty <- !length(history) && !any(!all_files %in% "source/config.ini")
    if (empty) return("load")
    own <- readTrxSessionProject(paths$source_dir)
    if (is.null(own) || !identical(own, metadata$project_identity)) return("different")
    unsaved <- length(history) > 0L && !identical(manager$.context$trx_saved_generation, manager$.context$head$entity_id)
    if (unsaved || length(found$different)) "confirm" else "load"
}

#' A new folder for the files a load replaces; an earlier one is never written into.
#' @noRd
newTrxSessionReplacedFolder <- function(source_dir) {
    stem <- file.path(source_dir, paste0("replaced_by_session_load_", format(Sys.time(), "%Y%m%d_%H%M%S")))
    folder <- stem
    n <- 1L
    while (file.exists(folder)) {
        n <- n + 1L
        folder <- paste0(stem, "_", n)
    }
    folder
}

#' Copy the session's files into the project. With `replace`, the files of the project's analysis that the session does not
#' hold byte for byte (tables, figures, summaries) are moved first into `replaced_by_session_load_<time>/` of the source
#' folder, complete and never overwritten. On a failure the project is put back.
#' @param imported `openTrxSessionArchive`'s value.
#' @param paths The omic's project folders.
#' @return `list(moved, folder, rollback)`; `rollback()` puts the project back.
#' @noRd
restoreTrxSessionFiles <- function(imported, paths, replace = FALSE) {
    roots <- trxSessionRoots(paths)
    if (is.null(roots$source)) cli::cli_abort("the project has no source folder", class = "saved_entity_scope")
    targets <- trxSessionTargets(imported, roots)
    checkTrxSessionLinks(roots, targets)
    folder <- newTrxSessionReplacedFolder(roots$source)
    created <- character()
    moved <- list()
    rollback <- function() {
        unlink(created)
        for (entry in moved) file.rename(entry$aside, entry$target)
        if (!length(list.files(folder, recursive = TRUE, all.files = TRUE))) unlink(folder, recursive = TRUE)
        invisible(NULL)
    }
    completed <- FALSE
    on.exit(if (!completed) rollback(), add = TRUE)
    set_aside <- function(target, relative) {
        aside <- file.path(folder, relative)
        dir.create(dirname(aside), recursive = TRUE, showWarnings = FALSE)
        if (!suppressWarnings(file.rename(target, aside))) {
            cli::cli_abort("cannot set aside {.file {target}}", class = "saved_entity_write")
        }
        moved[[length(moved) + 1L]] <<- list(target = target, aside = aside)
    }
    if (replace) {
        files <- trxSessionFolderFiles(roots)
        found <- trxSessionProjectFiles(roots, targets)
        for (path in c(found$different, found$derived)) set_aside(path, files[[path]])
        # The copies the Summary and the integration made of the replaced results.
        for (path in list.files(paths$results_summary_dir %||% character(), recursive = TRUE, full.names = TRUE)) {
            set_aside(path, file.path("results_summary", substring(path, nchar(paths$results_summary_dir) + 2L)))
        }
        for (path in list.files(paths$integration_dir %||% character(), pattern = "^transcriptomics_", full.names = TRUE)) {
            set_aside(path, file.path("integration", basename(path)))
        }
    }
    for (entry in targets) {
        expected <- describeDIANativeFile(entry$source)
        if (file.exists(entry$target)) {
            if (identical(describeDIANativeFile(entry$target), expected)) next
            set_aside(entry$target, file.path("other", substring(entry$target, nchar(entry$root) + 2L)))
        }
        dir.create(dirname(entry$target), recursive = TRUE, showWarnings = FALSE)
        created <- c(created, entry$target)
        # A full disk can leave a file cut short or empty while `file.copy` reports success: each copy is compared.
        if (!suppressWarnings(file.copy(entry$source, entry$target, overwrite = FALSE)) ||
            !identical(describeDIANativeFile(entry$target), expected)) {
            cli::cli_abort("cannot write {.file {entry$target}}", class = "saved_entity_write")
        }
    }
    completed <- TRUE
    list(moved = length(moved), folder = folder, rollback = rollback)
}

#' The settings the differential tab had when the saved analysis was run, by input id; empty without a saved run.
#' @noRd
trxSessionDaSettings <- function(manager) {
    reference <- manager$.context$snapshot$da_results
    if (is.null(reference)) return(list())
    parameters <- resolveDIAStateValue(manager$.context, reference)$parameters
    settings <- list(da_test = daReplayTest(parameters$da_test), da_q_val_thresh = parameters$qvalue,
        treat_lfc_cutoff = parameters$lfc, da_significance_method = daSignificanceMethod(parameters$significance_method),
        formula_string = parameters$formula)
    Filter(Negate(is.null), settings)
}

#' The sentences of the load message that name what was put back.
#' @noRd
trxSessionRestoredText <- function(settings, ruv_inputs) {
    text <- character()
    if (length(settings$da_test)) {
        text <- c(text, sprintf("The test is set as in the saved analysis: %s (significance threshold %s).",
            daTestLabel(settings$da_test), format(settings$da_q_val_thresh)))
    }
    design <- ruv_inputs$ruv_design
    if (length(design)) {
        table <- omicGuiRuvTableTrx()
        option <- Find(function(option) identical(option$id, design), table$options)
        label <- option$label %||% design
        number <- if (!length(option$k_rules)) "" else if (identical(ruv_inputs$ruv_k_rule, "user")) {
            sprintf(", number of factors %s", format(ruv_inputs$ruv_k_user))
        } else ", number of factors chosen by the same rule"
        text <- c(text, sprintf("The unwanted-variation (RUV) option is set as in the saved run: '%s'%s.", label, number))
    }
    paste(text, collapse = " ")
}

#' Replace the tab's owner with the session's and put the bus back. The open owner is closed only when everything has
#' worked; otherwise the bus and the files are as they were.
#' @return `restoreTrxSessionFiles`' value and the session's metadata and settings.
#' @noRd
adoptTrxSession <- function(imported, workflowData, session, paths, replace = FALSE) {
    manager <- imported$manager
    adopted <- FALSE
    restored <- NULL
    held <- list()
    owners <- session$userData$workflow_omics_owners
    on.exit(if (!adopted) {
        for (field in names(held)) workflowData[[field]] <- held[[field]]
        session$userData$workflow_omics_owners <- owners
        if (!is.null(restored)) restored$rollback()
        extracted <- dirname(manager$.context$store$directory)
        closeDIAStateAdapter(manager)
        removeDIAReplacedSessionFolder(extracted, NULL, paths)
    }, add = TRUE)
    metadata <- resolveDIAStateValue(manager$.context, manager$.context$native_metadata_reference)
    settings <- trxSessionDaSettings(manager)
    restored <- restoreTrxSessionFiles(imported, paths, replace)
    manager$.context$experiment_paths <- paths
    previous <- shiny::isolate(workflowData$state_manager)
    fields <- unique(c("state_manager", "data_tbl", "data_cln", "ruv_normalised_for_da_analysis_obj", "config_list",
        names(metadata$bus), names(imported$extra_references)))
    held <- stats::setNames(lapply(fields, function(field) shiny::isolate(workflowData[[field]])), fields)
    replaced_root <- if (inherits(previous, "DIAStateAdapter")) dirname(previous$.context$store$directory)
    # G2-06: tables the replaced owner held would point into a closed store; they are released with it.
    for (field in c("data_tbl", "data_cln", "ruv_normalised_for_da_analysis_obj")) {
        if (isSavedWorkflowReference(held[[field]])) workflowData[[field]] <- NULL
    }
    workflowData$state_manager <- attachDIAStateSession(manager, session, workflowData, omic_type = "transcriptomics")
    for (field in names(metadata$bus)) workflowData[[field]] <- metadata$bus[[field]]
    workflowData$config_list <- metadata$config_list
    for (field in names(imported$extra_references)) workflowData[[field]] <- imported$extra_references[[field]]
    if (!is.null(metadata$project_identity)) {
        writeLines(metadata$project_identity, file.path(paths$source_dir, TRX_SESSION_PROJECT_FILE))
    }
    adopted <- TRUE
    manager$.context$trx_saved_generation <- manager$.context$head$entity_id
    if (inherits(previous, "DIAStateAdapter")) closeDIAStateAdapter(previous)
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
    workflowData$session_da_test <- settings$da_test
    workflowData$native_session_restored <- Sys.time()
    workflowData$state_update_trigger <- Sys.time()
    c(restored, list(metadata = metadata, settings = settings))
}

#' The differential tab's load (`da$session_load$handler`), answering as `loadWorkflowOmicsDaSession` does.
#' @param chosen The session file the user chose, or NULL for the project's latest export.
#' @param reading `function()` called once the file is found.
#' @param replace `TRUE` once the user has agreed that the project's files are replaced.
#' @return `status` ("missing", "error", "confirm" or "success"), `message`, `contrast_choices`.
#' @noRd
loadTrxDaSession <- function(session, workflowData, tab, experimentPaths, chosen = NULL, reading = function() NULL,
    replace = FALSE) {
    tryCatch({
        runner <- workflowOmicsManagedActions("transcriptomics")
        if (!is.null(runner) && !is.null(shiny::isolate(runner$step$active()))) {
            return(list(status = "missing", message = trxSessionRefusalTexts()$busy))
        }
        source_dir <- experimentPaths$source_dir
        if (!is.null(chosen) && !file.exists(chosen)) {
            return(list(status = "missing", message = sprintf(trxSessionRefusalTexts()$path, chosen)))
        }
        pointer <- if (!is.null(source_dir)) file.path(source_dir, "filtered_session_latest.json")
        if (is.null(source_dir) || !dir.exists(source_dir) || is.null(chosen) && !file.exists(pointer)) {
            return(list(status = "missing", message = trxSessionRefusalTexts()$none))
        }
        reading()
        archive <- chosen %||% tryCatch(readDIANativeLatestPath(pointer),
            error = function(error) rlang::abort(trxSessionRefusalTexts()$damaged, class = "trx_session_refused"))
        imported <- openTrxSessionArchive(archive, source_dir)
        keep <- FALSE
        on.exit(if (!keep) {
            extracted <- dirname(imported$manager$.context$store$directory)
            closeDIAStateAdapter(imported$manager)
            removeDIAReplacedSessionFolder(extracted, NULL, experimentPaths)
        }, add = TRUE)
        metadata <- resolveDIAStateValue(imported$manager$.context, imported$manager$.context$native_metadata_reference)
        rule <- trxSessionLoadRule(imported, metadata, workflowData, experimentPaths)
        if (identical(rule, "different")) {
            rlang::abort(trxSessionRefusalTexts()$different, class = "trx_session_refused")
        }
        if (identical(rule, "confirm") && !replace) {
            return(list(status = "confirm", message = sprintf(paste("This project holds files or work that differ from the",
                "session saved %s. Loading it moves those files, with their results and summaries, into a folder named",
                "replaced_by_session_load in %s. Work that was not exported is lost. Load it?"),
                format(metadata$export_timestamp, "%Y-%m-%d %H:%M"), source_dir)))
        }
        keep <- TRUE # `adoptTrxSession` owns it from here
        loaded <- adoptTrxSession(imported, workflowData, session, experimentPaths, replace = identical(rule, "confirm"))
        tab$da_results_list <- NULL
        tab$analysis_complete <- FALSE
        tab$current_state_name <- NULL
        contrasts <- loaded$metadata$bus$contrasts_tbl
        tab$contrasts_available <- contrasts
        for (id in names(loaded$settings)) session$sendInputMessage(id, list(value = loaded$settings[[id]]))
        message <- paste(c(sprintf("Session of %s loaded. Next: press 'Run Differential Expression'.",
                format(loaded$metadata$export_timestamp, "%Y-%m-%d %H:%M")),
            trxSessionRestoredText(loaded$settings, loaded$metadata$norm_tab$ruv_inputs),
            if (loaded$moved > 0L) sprintf("%d %s moved out of this project to %s.", loaded$moved,
                if (loaded$moved == 1L) "file was" else "files were", loaded$folder),
            if (isTRUE(loaded$metadata$edited_template)) paste("The report template edited in the project this session came",
                "from does not travel with a session; a report here uses this project's template, or else the app's.")),
            collapse = " ")
        markTrxSessionExported(workflowData, session) # the loaded work is the file's
        list(status = "success", message = trimws(gsub(" +", " ", message)),
            contrast_choices = if (!is.null(contrasts) && nrow(contrasts)) contrasts$friendly_names %||% contrasts$contrasts)
    }, error = function(error) {
        message <- cli::ansi_strip(conditionMessage(error))
        logger::log_error(logger::skip_formatter(paste("Error loading session:", message)))
        list(status = "error", message = if (inherits(error, "trx_session_refused")) message else
            if (inherits(error, "saved_entity_write")) trxSessionRefusalTexts()$write else
                paste("The session could not be loaded, and the open project is unchanged. Reason:", message))
    })
}

#' Ask before a load sets files of the project aside, and load on agreement.
#' @param load `function()` loading with the agreement.
#' @noRd
askOmicDaSessionReplace <- function(session, message, load) {
    previous <- session$userData$session_replace_observer
    if (!is.null(previous)) previous$destroy()
    session$userData$session_replace_observer <- shiny::observeEvent(session$input$confirm_replace_session, {
        shiny::removeModal()
        load()
    }, ignoreInit = TRUE, once = TRUE)
    shiny::showModal(shiny::modalDialog(title = "Replace this project's files?", shiny::tags$p(message),
        footer = shiny::tagList(shiny::modalButton("Cancel"),
            shiny::actionButton(session$ns("confirm_replace_session"), "Load and replace", class = "btn-primary")),
        easyClose = FALSE))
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
