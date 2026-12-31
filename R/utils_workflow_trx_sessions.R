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

# VAL-1254 (owner's P-1): the transcriptomics session export and load, and the same archive for lipidomics and
# metabolomics, which write it beside their `.rds` files. The file is the native session archive the
# proteomics export writes (`runDIANativeSessionExport`, `openDIANativeSession`): the whole owner (every state, product,
# record entry and the RUV factors), the tab's bus values and the project files of the steps done so far. No format is
# added. The buttons stand where lipidomics and metabolomics have theirs: the export on the Normalization tab, the load
# on the differential tab.

#' The bus values a session saves and puts back.
#' @noRd
trxSessionBusFields <- function(omic_type = "transcriptomics") {
    c("contrasts_tbl", "contrasts", "design_matrix", "config_list", "column_mapping", "data_format", "data_type",
        "ruv_control_list", "design_renames", "design_formula_saved", "da_ui_params", "processing_log", "organism_name", "taxon_id",
        switch(omic_type, lipidomics = c("qc_params", "lipid_counts"), metabolomics = c("qc_params", "metabolite_counts")))
}

#' The project folders whose files travel with a session, named by their folder in the archive.
#' @noRd
trxSessionRoots <- function(paths) {
    roots <- list(source = paths$source_dir, gene_qc = paths$gene_qc_dir, lipid_qc = paths$lipid_qc_dir,
        metabolite_qc = paths$metabolite_qc_dir, publication_graphs = paths$publication_graphs_dir, da = paths$da_output_dir)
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
        "assay_manifest[.]txt|column_mapping[.]json|manifest[.]json|(transcriptomics|lipidomics|metabolomics)_import_summary[.]tsv|",
        "((lipid|metab)_)?(ruv_optimization_results|itsd_selections|qc_params)[.]RDS|",
        "ruv_control_list[.]txt|study_parameters[.]txt|analysis_record[.]json|filtered_session_summary[.]txt)$")
}

#' Whether a file of a session could run as code: hidden files and folders (`.Rprofile`), R and R Markdown sources (the
#' report template is one) and the files that change how a report is rendered. Such files neither travel in a session nor
#' are written from one, whatever wrote the archive.
#' @param relative A path relative to a project folder, with `/`.
#' @return `TRUE` or `FALSE`.
#' @noRd
isSessionCodeFile <- function(relative) {
    # the one hidden file a session holds: the figure's note (`DIA_CORRELATION_FIGURE_NOTE`), data only
    if (identical(relative, ".correlation_figure.json")) return(FALSE)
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
        problem <- if (nchar(spec$destination, type = "bytes") > 256L) {
            "its name is too long for a session file. Shorten it"
        } else if (grepl("[\\\\:]", spec$destination)) {
            "its name contains ':' or '\\', which a session file cannot hold. Rename it"
        } else if (file.access(spec$source, mode = 4L) != 0L) {
            "it cannot be read. Check the file's permissions"
        }
        if (!is.null(problem)) {
            rlang::abort(sprintf("The session was not saved. The file %s cannot be saved because %s, then press %s again.",
                spec$source, problem, "'Export Normalised Data'"), class = "trx_session_export_refused")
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

#' The design and data tables of an analysis, as one hash: what tells the analysis a project took from another project's
#' session from one imported into it since.
#' @param files The tables' paths, named by file name.
#' @return The hash, or NULL without such a table.
#' @noRd
omicsSessionAnalysisKey <- function(files) {
    files <- files[grepl("^(design_matrix|data_cln[^/]*)[.]tab$", names(files))]
    if (!length(files) || !all(file.exists(files))) return(NULL)
    files <- files[order(names(files))]
    digest::digest(list(names(files), unname(tools::md5sum(files))), algo = "sha256")
}

#' Whether the second line of the project file (the project another analysis was loaded from, and that analysis) covers
#' this session: the same project, and the same analysis both in the session and still in this project.
#' @param design For a session that carries no design or data table (proteomics): the session's design record
#'   (`protSessionDesignRecord`). It stands in for the tables only while the project folder holds none either.
#' @noRd
omicsSessionLoadedFrom <- function(source_dir, identity, targets, design = NULL) {
    path <- file.path(source_dir, TRX_SESSION_PROJECT_FILE)
    if (!file.exists(path) || is.null(identity)) return(FALSE)
    lines <- readLines(path, n = 2L, warn = FALSE)
    if (length(lines) < 2L) return(FALSE)
    here <- list.files(source_dir, full.names = TRUE)
    here <- omicsSessionAnalysisKey(stats::setNames(here, basename(here)))
    in_source <- Filter(function(entry) identical(entry$area, "source"), targets)
    held <- vapply(in_source, function(entry) entry$source, "")
    held <- omicsSessionAnalysisKey(stats::setNames(held, basename(vapply(in_source, function(entry) entry$target, ""))))
    # A session without design tables (proteomics) is told by its design record, with what the project holds since.
    if (is.null(held) && !is.null(design)) here <- held <- omicsSessionLoadedKey(here, design)
    !is.null(here) && identical(here, held) &&
        lines[[2L]] %in% paste(identity, c(here, if (!is.null(design)) omicsSessionLoadedKey(here, design)))
}

#' The analysis as the project file's second line names it: the tables' hash and, for proteomics, the design record.
#' @noRd
omicsSessionLoadedKey <- function(key, design) {
    record <- if (!is.null(design)) paste0("design:", design)
    if (is.null(record) || !is.null(key) && endsWith(key, record)) return(key)
    paste(c(key, record), collapse = " ")
}

#' Record what a load brought: the project keeps its own identity; a session of another project adds that project's and
#' the analysis on a second line.
#' @noRd
recordOmicsSessionLoaded <- function(source_dir, identity, design = NULL) {
    own <- ensureTrxSessionProject(source_dir)
    here <- list.files(source_dir, full.names = TRUE)
    key <- omicsSessionAnalysisKey(stats::setNames(here, basename(here)))
    key <- omicsSessionLoadedKey(key, design)
    writeLines(c(own, if (!identical(own, identity) && !is.null(key)) paste(identity, key)),
        file.path(source_dir, TRX_SESSION_PROJECT_FILE))
}

#' Whether the project folder holds a report template that differs from the app's: it does not travel with a session.
#' @noRd
trxSessionEditedTemplate <- function(source_dir, omic_type = "transcriptomics") {
    templates <- list.files(source_dir, pattern = "[.]rmd$", ignore.case = TRUE, full.names = TRUE)
    app <- system.file("reports", omic_type, package = "MultiScholaR")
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
    unlink(path.expand(as.character(file.path(source_dir, ".workflow-export", request$request_id))), recursive = TRUE, expand = FALSE)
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
    sprintf(paste("Transcriptomics Normalised Session Data Export Summary",
        "===================================================", "", "Export Timestamp: %s", "Session File: %s",
        "Samples in the design: %d", "", "Contrasts:", "%s", "",
        "%s",
        "Use 'Load Filtered Session' on the Differential expression tab to open it.",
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
    values <- c("assay_names", "itsd_selections", "correlation_results", "normalization_complete", "ruv_complete",
        "correlation_filtering_complete", "pre_norm_qc_generated")
    c(list(ruv_optimization_results = grid, ruv_design_result = design, ruv_inputs = shiny::isolate(normData$ruv_run_inputs)),
        shiny::isolate(stats::setNames(lapply(values, function(field) normData[[field]]), values)),
        # What an `.rds` recorded and the tab does not show (selections, the applied design): a loaded tab exports it again.
        if (!is.null(shiny::isolate(normData$rds_record))) list(rds_record = shiny::isolate(normData$rds_record)))
}

#' A kept figure as the tab's renderers draw it. It is made without unevaluated arguments, which the `.rds` export of
#' lipidomics and metabolomics refuses to write.
#' @noRd
trxSessionPlot <- function(plot) {
    if (!inherits(plot, "grob")) return(plot)
    figure <- ggplot2::ggplot() + ggplot2::annotation_custom(plot) + ggplot2::theme_void()
    figure$plot_env <- rlang::base_env()
    attr(figure, "session_grob") <- plot
    figure
}

#' Write the session archive: the owner, the bus values, the tab's references and the project files.
#' @param norm_tab What only the Normalization tab holds (`trxSessionNormTab`).
#' @param references Named saved references the tab holds, put back into the tab on load.
#' @param prepare_outputs `runDIANativeSessionExport`'s callback, or NULL.
#' @return `runDIANativeSessionExport`'s value.
#' @noRd
writeOmicsSessionArchive <- function(omic_type, workflowData, experimentPaths, experimentLabel, source_dir, norm_tab,
    references = list(), prepare_outputs = NULL) {
    manager <- workflowData$state_manager
    withWorkflowStateScope(manager, function() {
        fields <- trxSessionBusFields(omic_type)
        bus <- shiny::isolate(stats::setNames(lapply(fields, function(field) workflowData[[field]]), fields))
        for (field in c("data_tbl", "data_cln")) {
            value <- shiny::isolate(workflowData[[field]])
            if (!is.null(value)) references[[field]] <- saveTrxSessionTable(value, field, manager)
        }
        files <- collectTrxSessionFiles(manager, experimentPaths)
        checkTrxSessionExportFiles(files)
        metadata <- list(omic_type = omic_type, experiment_label = experimentLabel, export_timestamp = Sys.time(),
            config_list = bus$config_list, bus = bus[names(bus) != "config_list"], norm_tab = norm_tab,
            tab_status = shiny::isolate(workflowData$tab_status), project_identity = ensureTrxSessionProject(source_dir),
            project_name = omicsSessionProjectFolder(source_dir),
            edited_template = trxSessionEditedTemplate(source_dir, omic_type), da_run = !is.null(manager$.context$snapshot$da_results))
        # The project's files, carried in the archive, did not hold this design: a load says so.
        if (omicsDesignFilesAreBehind(manager)) metadata$design_files_behind <- TRUE
        result <- runDIANativeSessionExport(manager, metadata, source_dir, extra_references = references,
            dependencies = files, prepare_outputs = prepare_outputs)
        manager$.context$trx_saved_generation <- manager$.context$head$entity_id
        # What "Load Filtered Session" compares with: while all of it stands, this file is what is open.
        manager$.context$session_export_mark <- list(archive = basename(result$publication$archive_path),
            sha256 = digest::digest(file = result$publication$archive_path, algo = "sha256"),
            content = omicsSessionOpenContent(manager, bus), da = trxSessionDaSettings(manager, omic_type),
            project = omicsSessionProjectState(experimentPaths))
        result
    })
}

#' The table, design, formula and comparisons a session holds, as the load compares them.
#' @param bus `design_matrix`, `contrasts_tbl` and `config_list`.
#' @noRd
omicsSessionOpenContent <- function(manager, bus) {
    formula <- bus$config_list[["deAnalysisParameters"]][["formula_string"]]
    list(table = getWorkflowStateReference(manager)$entity_id,
        design = omicsDesignCanonicalTable(bus$design_matrix),
        formula = gsub("[[:space:]]", "", paste(formula, collapse = "")),
        comparisons = diaNativeComparisons(bus$contrasts_tbl$contrasts))
}

#' The project files a load would replace, as they stand: a checksum per file, and the lines of `config.ini`. The text
#' files the app writes again from the state are left out, as `trxSessionProjectFiles` counts them apart.
#' @noRd
omicsSessionProjectState <- function(paths) {
    files <- trxSessionFolderFiles(trxSessionRoots(paths))
    files <- files[!files %in% paste0("source/", c("study_parameters.txt", "analysis_record.json",
        "filtered_session_summary.txt"))]
    config <- names(files)[files == "source/config.ini"]
    list(files = stats::setNames(unname(tools::md5sum(as.character(names(files)))), unname(files)),
        config = if (length(config)) readLines(config[[1L]], warn = FALSE))
}

#' Whether the project files are still the ones the export wrote. `config.ini` may differ by what the app itself writes
#' there (the time a formula was saved, settings brought up to the window's own): a formula or setting the window does not
#' hold is a change.
#' @param mark `omicsSessionProjectState` at the export.
#' @noRd
omicsSessionProjectUnchanged <- function(mark, paths, configList) {
    now <- omicsSessionProjectState(paths)$files
    if (is.null(mark) || !all(names(mark$files) %in% names(now))) return(FALSE)
    # A file added since is not one the load replaces.
    changed <- names(mark$files)[now[names(mark$files)] != mark$files]
    if (!length(changed)) return(TRUE)
    if (!identical(changed, "source/config.ini")) return(FALSE)
    exported <- tempfile(fileext = ".ini")
    on.exit(unlink(path.expand(as.character(exported)), expand = FALSE))
    writeLines(mark$config, exported)
    current <- file.path(paths$source_dir, "config.ini")
    formula <- function(config) gsub("[[:space:]]", "", paste(config[["deAnalysisParameters"]][["formula_string"]],
        collapse = ""))
    diaNativeFormulaOnlyChange(exported, current, configList, timed = FALSE) &&
        formula(ini::read.ini(current)) %in% c(formula(ini::read.ini(exported)), formula(configList))
}

#' Whether the chosen file (none: the project's latest session) is this window's own latest export with nothing changed
#' since: the table, the design, the formula, the comparisons and the project files a load would replace.
#' @param paths The omic's project folders.
#' @param legacy_file The omic's latest `.rds`, or NULL.
#' @noRd
omicsSessionFileIsOpen <- function(workflowData, path, paths, legacy_file = NULL) {
    manager <- shiny::isolate(workflowData$state_manager)
    mark <- if (inherits(manager, "DIAStateAdapter")) manager$.context$session_export_mark
    directory <- omicsDaSessionDir(paths)
    if (is.null(mark) || is.null(directory)) return(FALSE)
    tryCatch({
        latest <- file.path(directory, "filtered_session_latest.json")
        if (!file.exists(latest) || !identical(omicsSessionDefaultFile(directory, legacy_file), latest) ||
            !identical(jsonlite::read_json(latest)$archive, mark$archive)) return(FALSE)
        if (!is.null(path) && !identical(path, latest)) {
            if (!digest::digest(file = path, algo = "sha256") %in% c(mark$sha256, mark$legacy_sha256)) return(FALSE)
        }
        bus <- shiny::isolate(list(design_matrix = workflowData$design_matrix,
            contrasts_tbl = workflowData$contrasts_tbl, config_list = workflowData$config_list))
        # A differential analysis run again with other settings than the exported one is not what the file holds.
        identical(withWorkflowStateScope(manager, function() omicsSessionOpenContent(manager, bus)), mark$content) &&
            (!length(mark$da) || identical(withWorkflowStateScope(manager, function()
                trxSessionDaSettings(manager, manager$.context$omic_type %||% "transcriptomics")), mark$da)) &&
            omicsSessionProjectUnchanged(mark$project, paths, bus$config_list)
    }, error = function(error) {
        logger::log_warn(logger::skip_formatter(paste("The open session could not be compared:",
            cli::ansi_strip(conditionMessage(error)))))
        FALSE
    })
}

#' The tab's references a lipidomics or metabolomics session keeps, so a loaded session can filter, reset and export
#' as the run could.
#' @noRd
omicsSessionNormReferences <- function() c("post_filter_obj", "post_norm_obj", "ruv_corrected_obj", "correlation_filtered_obj")

#' The file that pairs a lipidomics or metabolomics archive with the `.rds` written by the same export.
#' @noRd
omicsSessionPairFile <- function(directory, legacy_file) {
    file.path(directory, paste0(sub("filtered_session_data_latest[.]rds$", "", legacy_file), "filtered_session_archive_pair.json"))
}

#' The session file a load reads when none is chosen. Lipidomics and metabolomics take the archive only while the
#' latest `.rds` is the one written with it: an earlier MultiScholaR writes a newer `.rds` and no archive.
#' @param legacy_file The omic's latest `.rds` name, or NULL (transcriptomics).
#' @noRd
omicsSessionDefaultFile <- function(directory, legacy_file = NULL) {
    pointer <- file.path(directory, "filtered_session_latest.json")
    if (is.null(legacy_file)) return(pointer)
    legacy <- file.path(directory, legacy_file)
    paired <- tryCatch({
        pair <- jsonlite::read_json(omicsSessionPairFile(directory, legacy_file))
        identical(pair$archive, jsonlite::read_json(pointer)$archive) &&
            (!file.exists(legacy) || identical(pair$rds_sha256, digest::digest(file = legacy, algo = "sha256")))
    }, error = function(error) FALSE, warning = function(warning) FALSE)
    if (paired) pointer else legacy
}

#' Lipidomics and metabolomics: the archive of the analysis whose `.rds` was just written. The `.rds` publication stays
#' the owner's export, so what reads it is unchanged; a failure here leaves the `.rds` files and the analysis usable.
#' @param legacy_file The latest `.rds` of this export.
#' @return TRUE when the archive was written, else FALSE (notified), invisibly.
#' @noRd
exportOmicsSessionArchive <- function(omic_type, workflowData, normData, experimentPaths, experimentLabel, legacy_file,
    addLog, notify = shiny::showNotification) {
    manager <- workflowData$state_manager
    context <- manager$.context
    rds_export <- context$owned_export
    source_dir <- dirname(legacy_file)
    on.exit({
        context$owned_export <- rds_export
        discardTrxSessionExport(manager, source_dir)
    })
    tryCatch({
        references <- Filter(isSavedWorkflowReference, shiny::isolate(stats::setNames(
            lapply(omicsSessionNormReferences(), function(field) normData[[field]]), omicsSessionNormReferences())))
        if (length(references)) names(references) <- paste0("norm_", names(references))
        result <- writeOmicsSessionArchive(omic_type, workflowData, experimentPaths, experimentLabel, source_dir,
            trxSessionNormTab(normData), references)
        jsonlite::write_json(list(archive = basename(result$publication$archive_path),
            rds_sha256 = digest::digest(file = legacy_file, algo = "sha256")),
            omicsSessionPairFile(source_dir, basename(legacy_file)), auto_unbox = TRUE)
        context$session_export_mark$legacy_sha256 <- digest::digest(file = legacy_file, algo = "sha256")
        context$session_export_mark$project <- omicsSessionProjectState(experimentPaths)
        addLog(paste("Exported the complete session to:", result$publication$archive_path))
        invisible(TRUE)
    }, error = function(error) {
        message <- cli::ansi_strip(conditionMessage(error))
        logger::log_error(logger::skip_formatter(paste("*** ERROR in session export:", message, "***")))
        addLog(paste("Export error:", message))
        notify(paste("The .rds session files were saved, but the complete session file (ending .msdia.tar) was not, so",
            "a session loaded from this export will not keep the earlier steps in its record. Press 'Export Normalised",
            "Data' again. Reason:", message), type = "error", duration = NULL)
        invisible(FALSE)
    })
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
            stop("A step is still running. Press 'Export Normalised Data' again when it has finished.", call. = FALSE)
        }
        source_dir <- omicNormExportDir(experimentPaths)
        result <- writeOmicsSessionArchive("transcriptomics", workflowData, experimentPaths, experimentLabel, source_dir,
            trxSessionNormTab(normData), prepare_outputs = function(metadata, request) {
                writeLines(trxSessionSummaryText(metadata, request$archive_name),
                    file.path(source_dir, "filtered_session_summary.txt"))
            })
        path <- result$publication$archive_path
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

#' The supplied control list a session load put on the bus goes (a list typed since stays). A design-folder import does
#' this before it writes the design, so that the loaded list is not written with it.
#' @noRd
dropSessionControlList <- function(workflowData) {
    listed <- shiny::isolate(workflowData$session_control_list)
    if (length(listed) && identical(shiny::isolate(workflowData$ruv_control_list), listed)) workflowData$ruv_control_list <- NULL
    workflowData$session_control_list <- NULL
    invisible(workflowData)
}

#' At a new import, what a session load filled in belongs to other data: the supplied control list the load put on the
#' bus goes, and `new_data_at` tells each tab to put its filled options back to the page's defaults. Called only once
#' the import is complete: the tabs reset what they hold as soon as they are told, which an import that then fails or
#' is cancelled cannot take back.
#' @noRd
endSessionFilledOptions <- function(workflowData) {
    dropSessionControlList(workflowData)
    workflowData$session_norm_tab <- NULL
    workflowData$session_da_test <- NULL
    workflowData$new_data_at <- Sys.time()
    # The notice that an imported folder's data were taken is no longer about the data held.
    if (!is.null(shiny::getDefaultReactiveDomain())) shiny::removeNotification("design_folder_data")
    invisible(workflowData)
}

#' Run `then` for each new value of `at()`, once every change the browser had made by then has reached the server: a
#' choice made while an import was running arrives after the import's own code has run. The browser is asked to answer,
#' and it answers after what it sent before.
#' @param input,session The module's.
#' @param at A function giving the trigger, read reactively.
#' @param id An input id of its own.
#' @noRd
onBrowserCaughtUp <- function(input, session, at, id, then) {
    shiny::observeEvent(at(), shinyjs::runjs(sprintf("Shiny.setInputValue('%s', Math.random(), {priority: 'event'});",
        session$ns(id))))
    shiny::observeEvent(input[[id]], then())
}

#' Forget that a session load filled an input once it shows another value, so that one changed away and back to the
#' loaded value counts as the user's.
#' @param input The module's.
#' @param store The tab's reactive values, holding `session_filled`.
#' @noRd
trackSessionFilled <- function(input, store) {
    shown <- new.env(parent = emptyenv())
    shiny::observe({
        filled <- store$session_filled
        if (!length(filled)) return(rm(list = ls(shown), envir = shown))
        changed <- Filter(function(id) {
            same <- identical(as.character(input[[id]]), as.character(filled[[id]]))
            if (same) assign(id, filled[[id]], envir = shown)
            !same && identical(shown[[id]], filled[[id]])
        }, names(filled))
        if (!length(changed)) return(invisible(NULL))
        rm(list = changed, envir = shown)
        store$session_filled <- filled[setdiff(names(filled), changed)]
    })
}

#' Put each input a session load filled back to the page's default, unless it has since been changed by hand.
#' @param input The module's.
#' @param filled The values the load sent, named by input id.
#' @noRd
resetSessionFilledInputs <- function(input, filled) {
    for (id in names(filled)) {
        if (identical(as.character(shiny::isolate(input[[id]])), as.character(filled[[id]]))) shinyjs::reset(id)
    }
    invisible(NULL)
}

#' Put the Normalization tab back as the run left it (`norm$export$restore`, on a loaded session): it can be exported
#' again, and Reset returns to the table the run started from.
#' @noRd
restoreTrxNormTabState <- function(workflowData, normData, config) {
    manager <- shiny::isolate(workflowData$state_manager)
    binding <- config$binding$binding
    held <- shiny::isolate(workflowData$session_norm_tab)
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

#' Whether the lipid or metabolite correlation filter of the current table was skipped: Skip commits
#' `<prefix>_norm_complete`, and an Apply after it takes that state out of the history.
#' @param manager The session owner.
#' @param prefix The omic binding's state prefix.
#' @return TRUE or FALSE.
#' @noRd
omicsCorrelationWasSkipped <- function(manager, prefix) {
    paste0(prefix, "_norm_complete") %in% as.character(unlist(manager$getHistory()))
}

#' Lipidomics' and metabolomics' `norm$export$restore`: the Normalization tab's values as the run left them. A session
#' without them (an `.rds` from an earlier version) leaves the tab as it is.
#' @noRd
restoreOmicsNormTabState <- function(workflowData, normData, config) {
    held <- shiny::isolate(workflowData$session_norm_tab)
    if (is.null(held)) return(invisible(FALSE))
    # The options of the run go back on the tab (`registerOmicNormRuvDesign`), so that a second run is the same run.
    normData$ruv_run_inputs <- held$ruv_inputs
    # After a skipped filter the slider is not put back: what was saved with it was never applied. The history says which.
    values <- held$ruv_inputs
    if (!is.null(values$min_pearson_correlation_threshold) &&
        omicsCorrelationWasSkipped(shiny::isolate(workflowData$state_manager), config$binding$binding$prefix)) {
        values$min_pearson_correlation_threshold <- omicNormCorrelationThresholdDefault()
    }
    if (length(values)) normData$ruv_restore <- list(values = values, at = Sys.time())
    for (field in omicsSessionNormReferences()) normData[[field]] <- held$references[[field]]
    for (field in setdiff(names(held), c("references", "ruv_optimization_results", "ruv_design_result", "ruv_inputs"))) {
        normData[[field]] <- held[[field]]
    }
    # The internal standards the run selected, for the table this session fills (`omicNormItsdTables`).
    normData$itsd_restore <- list(manager = shiny::isolate(workflowData$state_manager), selections = held$itsd_selections)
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

#' What a loaded session says (DRAFT wording for the owner).
#' @param saved When the session was exported, or NULL.
#' @param normalised Whether the Normalization tab was finished.
#' @param project For a session saved in another project, that project's name (`""` when the file records none).
#' @noRd
omicsSessionLoadedText <- function(omic_type, saved, normalised = TRUE, project = NULL) {
    run <- if (identical(omic_type, "transcriptomics")) "Run differential expression" else "Run differential abundance"
    when <- if (inherits(saved, "POSIXt")) format(saved, "%Y-%m-%d %H:%M")
    from <- if (!is.null(project) && !is.null(when)) sprintf("Session of %s, saved %s, loaded.",
        if (nzchar(project)) sprintf("project '%s'", project) else "another project", when)
    paste(from %||% if (!is.null(when)) sprintf("Session of %s loaded.", when) else "Session loaded.", if (normalised) sprintf("Next: press '%s'.", run) else
        "Next: apply or skip the correlation filter on the Normalisation tab.")
}

#' The step bar after a load: the steps the session holds are ticked and the differential step waits.
#' @param saved_status The exporting session's `tab_status`, or NULL.
#' @noRd
tickOmicsSessionSteps <- function(workflowData, saved_status = NULL) {
    # A loaded session replaces the analysis: a stopped RUV run is not its own.
    workflowData$ruv_run_failed <- FALSE
    workflowData$omics_session_loaded <- Sys.time()
    status <- shiny::isolate(workflowData$tab_status)
    if (is.null(status)) return(invisible(NULL))
    for (step in c("setup_import", "design_matrix", "quality_control", "normalization")) {
        status[[step]] <- if (identical(saved_status$normalization, "pending") && step == "normalization") "pending" else "complete"
    }
    status[["differential_analysis"]] <- "pending"
    workflowData$tab_status <- status
    invisible(status)
}

#' The sentences a refused session is answered with (DRAFT wording for the owner).
#' @noRd
trxSessionRefusalTexts <- function(omic_type = "transcriptomics") {
    endings <- if (identical(omic_type, "transcriptomics")) ".msdia.tar)" else ".msdia.tar or .rds)"
    bare <- sub(")$", "", endings)
    list(
        none = paste0("No exported session was found in this project folder. Press 'Export Normalised Data' on the ",
            "Normalisation tab first, or choose a saved session file above (ending ", bare, ")."),
        damaged = paste("The session file could not be read as a complete MultiScholaR session, so it was not loaded. The",
            "open project is unchanged. Check the free disk space. Then choose another file ending", bare,
            "or export the session again."),
        empty = paste("This saved file holds no data table of an analysis, so it was not loaded. The open project is",
            "unchanged. Choose another saved session file."),
        other = paste0("This session file was saved from %s, not from ", omic_type, ", so it was not loaded. The open ",
            "project is unchanged. Choose a ", omic_type, " session file."),
        busy = "A step is still running. Press 'Load Filtered Session' again when it has finished.",
        path = "There is no file at %s, so nothing was loaded. Check the path, or choose another file.",
        newer = paste("This session file was saved by a newer version of MultiScholaR, so it was not loaded. The open project is",
            "unchanged. Update MultiScholaR, then load the file again."),
        write = paste("The session was not loaded because a file could not be written. The open project is unchanged.",
            "Check the free disk space and the permissions of the project folder, then press 'Load Filtered Session' again."),
        different = paste("This session was saved from another analysis, and this project already holds a different one, so",
            "it was not loaded and nothing was changed. Press 'Start another project' (or open an empty project), then load",
            "the session there."),
        foreign = paste("This saved file does not hold a %s analysis, so it was not loaded. The open project is unchanged.",
            "Choose another saved session file."),
        unknown = paste("This file records %s. MultiScholaR cannot tell whether it is this analysis, and this project",
            "already holds one, so it was not loaded and nothing was changed. To open it, press 'Start another project'",
            "(or open an empty project) and load it there."),
        linked = paste("A folder or file inside this project is a link to another place (%s), so the session was not loaded",
            "and nothing was changed. Replace the link with an ordinary folder or file, or load into another project."))
}

#' What a failure to write reports (a full disk, a folder without write permission).
#' @noRd
OMICS_SESSION_WRITE_FAILURE <- paste0("no space left|permission denied|read-only file system|disk quota|disk full|write error|",
    "wrote only|cannot write|error writing")

#' Whether a failed load stopped because a file could not be written.
#' @noRd
isOmicsSessionWriteFailure <- function(error) {
    inherits(error, "saved_entity_write") || grepl(OMICS_SESSION_WRITE_FAILURE, conditionMessage(error), ignore.case = TRUE)
}

#' Whether the folder has too little room left to unpack a file of this size.
#' @noRd
isOmicsSessionDiskShort <- function(directory, bytes) {
    free <- tryCatch(ps::ps_disk_usage(directory)$available[[1L]], error = function(e) NA_real_)
    isTRUE(free < bytes + 1e6)
}

#' Open an archive into a private folder of the project, or refuse it in a plain sentence. Nothing of a refused file stays
#' in the project.
#' @param texts The refusals: `write`, `newer` and `damaged`.
#' @param other `function(workflow)`: the refusal of an archive of another kind, or NULL to take it.
#' @noRd
openRefusableSessionArchive <- function(archive, source_dir, texts, other = function(workflow) NULL) {
    staged <- function() list.files(source_dir, pattern = "^[.]dia-native-import-", all.files = TRUE, full.names = TRUE)
    before <- staged()
    refuse <- function(text) {
        unlink(path.expand(as.character(setdiff(staged(), before))), recursive = TRUE, expand = FALSE)
        rlang::abort(text, class = "trx_session_refused")
    }
    if (file.access(source_dir, mode = 2L) != 0L) refuse(texts$write)
    imported <- tryCatch(openDIANativeSession(archive, source_dir), error = function(error) {
        reason <- conditionMessage(error)
        logger::log_error(logger::skip_formatter(paste("The session file was refused:", reason)))
        newer <- any(vapply(setdiff(staged(), before), function(directory) {
            schema <- tryCatch(jsonlite::read_json(file.path(directory, "manifest.json"))$schema, error = function(e) NULL)
            isTRUE(suppressWarnings(as.integer(sub("^multischolar[.]dia_native_session[.]v", "", schema %||% ""))) > 3L)
        }, logical(1)))
        # A cut file and a full disk both stop the unpacking; what the unpacking reported tells them apart.
        logs <- list.files(setdiff(staged(), before), pattern = "[.]log$", full.names = TRUE)
        full <- any(grepl(OMICS_SESSION_WRITE_FAILURE, c(reason, unlist(lapply(logs, readLines, warn = FALSE))), ignore.case = TRUE))
        # On a full disk the unpacking's own report can be lost too, so the room left is looked at before the clean-up.
        full <- full || isOmicsSessionDiskShort(source_dir, max(0, file.size(archive), na.rm = TRUE))
        refuse(texts[[if (newer) "newer" else if (full) "write" else "damaged"]])
    })
    text <- other(imported$manager$.context$store$identity$workflow_id)
    if (!is.null(text)) {
        closeDIAStateAdapter(imported$manager)
        refuse(text)
    }
    imported
}

#' @rdname openRefusableSessionArchive
#' @noRd
openTrxSessionArchive <- function(archive, source_dir, omic_type = "transcriptomics") {
    texts <- trxSessionRefusalTexts(omic_type)
    openRefusableSessionArchive(archive, source_dir, texts, function(workflow) if (!identical(workflow, toupper(omic_type)))
        sprintf(texts$other, if (tolower(workflow) %in% omicsWorkflowTypes()) tolower(workflow) else "proteomics"))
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
        targets[[target]] <- list(source = dependency$path, target = target, root = roots[[parts[[1L]]]], area = parts[[1L]])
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
trxSessionProjectFiles <- function(roots, targets, settings = NULL) {
    files <- trxSessionFolderFiles(roots)
    same <- vapply(names(files), function(path) {
        !is.null(targets[[path]]) && (identical(describeDIANativeFile(path), describeDIANativeFile(targets[[path]]$source)) ||
            omicsSessionToleratedChange(targets[[path]]$source, path, settings))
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
    found <- trxSessionProjectFiles(roots, targets, metadata$config_list)
    manager <- shiny::isolate(workflowData$state_manager)
    # A new owner's history holds "initial" only: it has no work yet.
    history <- if (inherits(manager, "DIAStateAdapter")) setdiff(unlist(manager$getHistory()), "initial")
    all_files <- trxSessionFolderFiles(roots)
    empty <- !length(history) && !any(!all_files %in% "source/config.ini")
    if (empty) return("load")
    own <- readTrxSessionProject(paths$source_dir)
    if (is.null(own) || !identical(own, metadata$project_identity) &&
        !omicsSessionLoadedFrom(paths$source_dir, metadata$project_identity, targets)) return("different")
    unsaved <- length(history) > 0L && !identical(manager$.context$trx_saved_generation, manager$.context$head$entity_id)
    if (unsaved || length(found$different)) "confirm" else "load"
}

#' A new folder for the files a load replaces (or, with another `prefix`, for files set aside for another reason); an
#' earlier one is never written into.
#' @noRd
newTrxSessionReplacedFolder <- function(source_dir, prefix = "replaced_by_session_load_") {
    stem <- file.path(source_dir, paste0(prefix, format(Sys.time(), "%Y%m%d_%H%M%S")))
    folder <- stem
    n <- 1L
    while (file.exists(folder)) {
        n <- n + 1L
        folder <- paste0(stem, "_", n)
    }
    folder
}

#' What a project holds of an analysis outside the folders that travel with a session, and Copy or the report still read:
#' the results summary, the integration inputs, the enrichment figures and the filtering figures of the run folder
#' written after `saved`.
#' @return Character, `<area>/<relative path>`, named by the full path.
#' @noRd
omicsSessionOutsideFiles <- function(paths, omic_type, saved) {
    under <- function(directory, area) {
        if (!length(directory)) return(character())
        files <- list.files(directory, recursive = TRUE, all.files = TRUE)
        stats::setNames(sprintf("%s/%s", area, files), file.path(directory, files))
    }
    grids <- if (length(paths$time_dir)) list.files(paths$time_dir, pattern = "_combined_plots[.](png|pdf)$", full.names = TRUE)
    grids <- as.character(grids)[file.mtime(as.character(grids)) > saved]
    integration <- under(paths$integration_dir, "integration")
    c(under(paths$results_summary_dir, "results_summary"), under(paths$pathway_dir, "enrichment"),
        integration[grepl(sprintf("^integration/%s(_|/)", omic_type), integration)],
        stats::setNames(sprintf("run/%s", basename(grids)), grids))
}

#' The files a load of an `.rds` sets aside. It holds no files, so every differential analysis result, publication figure
#' and copy made of them goes, and of the quality control and filtering figures and the source tables those written after
#' the file was saved.
#' @noRd
omicsRdsReplacedFiles <- function(paths, omic_type, saved) {
    files <- trxSessionFolderFiles(trxSessionRoots(paths))
    area <- sub("/.*", "", files)
    written <- file.mtime(as.character(names(files)))
    figures <- area %in% c("gene_qc", "lipid_qc", "metabolite_qc") | startsWith(as.character(files), "publication_graphs/filtering_qc/")
    # The tables of an import made after the save (another analysis's). The export writes its own summaries moments after
    # the file, so a minute's margin; the configuration stays, the report reads it.
    later <- area == "source" & basename(as.character(names(files))) != "config.ini" & written > saved + 60
    c(files[area == "da" | area == "publication_graphs" & !figures | figures & written > saved | later],
        omicsSessionOutsideFiles(paths, omic_type, saved))
}

#' Move files into a new folder for replaced files; all or none.
#' @param files `<area>/<relative path>`, named by the full path.
#' @param prefix The new folder's name before its date and time.
#' @return `list(folder, rollback)`.
#' @noRd
setAsideOmicsSessionFiles <- function(files, source_dir, prefix = "replaced_by_session_load_") {
    # A figure of the run folder is listed twice where that folder is also one of the session's: it moves once.
    files <- files[!duplicated(normalizePath(as.character(names(files)), winslash = "/", mustWork = FALSE))]
    folder <- newTrxSessionReplacedFolder(source_dir, prefix)
    moved <- character()
    rollback <- function() {
        for (path in moved) file.rename(file.path(folder, files[[path]]), path)
        if (!length(list.files(folder, recursive = TRUE, all.files = TRUE))) unlink(path.expand(as.character(folder)), recursive = TRUE, expand = FALSE)
        invisible(NULL)
    }
    completed <- FALSE
    on.exit(if (!completed) rollback(), add = TRUE)
    for (path in names(files)) {
        aside <- file.path(folder, files[[path]])
        if (!dir.exists(dirname(aside)) && !dir.create(dirname(aside), recursive = TRUE, showWarnings = FALSE)) {
            cli::cli_abort("the folder {.file {source_dir}} cannot be written",
                class = c("workflow_set_aside_folder", "saved_entity_write"))
        }
        if (!suppressWarnings(file.rename(path, aside))) {
            # a folder that cannot be written is not a file another program holds
            if (file.access(dirname(path), 2L) != 0L) cli::cli_abort("the folder {.file {dirname(path)}} cannot be written",
                class = c("workflow_set_aside_folder", "saved_entity_write"))
            cli::cli_abort("cannot set aside {.file {path}}", class = c("workflow_set_aside_file", "saved_entity_write"))
        }
        moved <- c(moved, path)
    }
    completed <- TRUE
    list(folder = folder, rollback = rollback)
}

#' Copy the session's files into the project. With `replace`, the files of the project's analysis that the session does not
#' hold byte for byte (tables, figures, summaries) are moved first into `replaced_by_session_load_<time>/` of the source
#' folder, complete and never overwritten. On a failure the project is put back.
#' @param imported `openTrxSessionArchive`'s value.
#' @param paths The omic's project folders.
#' @return `list(moved, folder, rollback)`; `rollback()` puts the project back.
#' @noRd
restoreTrxSessionFiles <- function(imported, paths, replace = FALSE, omic_type = "transcriptomics", saved = Sys.time(),
    settings = NULL) {
    roots <- trxSessionRoots(paths)
    if (is.null(roots$source)) cli::cli_abort("the project has no source folder", class = "saved_entity_scope")
    targets <- trxSessionTargets(imported, roots)
    checkTrxSessionLinks(roots, targets)
    folder <- newTrxSessionReplacedFolder(roots$source)
    created <- character()
    moved <- list()
    rollback <- function() {
        unlink(path.expand(as.character(created)), expand = FALSE)
        for (entry in moved) file.rename(entry$aside, entry$target)
        if (!length(list.files(folder, recursive = TRUE, all.files = TRUE))) unlink(path.expand(as.character(folder)), recursive = TRUE, expand = FALSE)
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
        found <- trxSessionProjectFiles(roots, targets, settings)
        # And the copies the Summary and the integration made of the replaced results, and the figures Copy takes
        # elsewhere. A file in both lists moves once.
        aside <- c(files[c(found$different, found$derived)], omicsSessionOutsideFiles(paths, omic_type, saved))
        # no file at all has no names: `as.character` keeps that a list of none
        aside <- aside[!duplicated(normalizePath(as.character(names(aside)), winslash = "/", mustWork = FALSE))]
        for (path in names(aside)) set_aside(path, aside[[path]])
    }
    for (entry in targets) {
        expected <- describeDIANativeFile(entry$source)
        if (file.exists(entry$target)) {
            if (identical(describeDIANativeFile(entry$target), expected) ||
                omicsSessionToleratedChange(entry$source, entry$target, settings)) next
            set_aside(entry$target, file.path(entry$area, substring(entry$target, nchar(entry$root) + 2L)))
        }
        dir.create(dirname(entry$target), recursive = TRUE, showWarnings = FALSE)
        created <- c(created, entry$target)
        # A full disk can leave a file cut short or empty while `file.copy` reports success: each copy is compared.
        if (!suppressWarnings(file.copy(entry$source, entry$target, overwrite = FALSE)) ||
            !identical(describeDIANativeFile(entry$target), expected)) {
            cli::cli_abort("cannot write {.file {entry$target}}", class = "saved_entity_write")
        }
    }
    # What the integration would still read of a replaced analysis: the omic's files in `integration/` and its input folder.
    if (!replace && length(moved) && length(paths$integration_dir)) {
        files <- c(list.files(paths$integration_dir, pattern = paste0("^", omic_type, "_")),
            file.path(omic_type, list.files(file.path(paths$integration_dir, omic_type), recursive = TRUE)))
        files <- files[file.exists(file.path(paths$integration_dir, files)) &
            !dir.exists(file.path(paths$integration_dir, files))]
        for (relative in files) set_aside(file.path(paths$integration_dir, relative), file.path("integration", relative))
    }
    completed <- TRUE
    list(moved = length(moved), folder = folder, rollback = rollback)
}

#' The settings the differential tab had when the saved analysis was run, by input id; empty without a saved run.
#' @noRd
trxSessionDaSettings <- function(manager, omic_type = "transcriptomics") {
    reference <- manager$.context$snapshot$da_results
    if (is.null(reference)) return(list())
    parameters <- resolveDIAStateValue(manager$.context, reference)$parameters
    # Only transcriptomics offers a choice of test; a record that names none used the edgeR test.
    settings <- list(da_test = if (identical(omic_type, "transcriptomics")) daReplayTest(parameters$da_test),
        da_q_val_thresh = parameters$qvalue,
        treat_lfc_cutoff = parameters$lfc, da_significance_method = daSignificanceMethod(parameters$significance_method),
        formula_string = parameters$formula)
    Filter(Negate(is.null), settings)
}

#' The sentences of the load message that name what was put back.
#' @noRd
trxSessionRestoredText <- function(settings, ruv_inputs, omic_type = "transcriptomics") {
    text <- character()
    cutoff <- if (length(settings$treat_lfc_cutoff)) sprintf(", %s %s", if (identical(omic_type, "transcriptomics"))
        "fold-change line" else "log fold-change cutoff", format(settings$treat_lfc_cutoff)) else ""
    if (length(settings$da_test)) {
        text <- c(text, sprintf("The test is set as in the saved analysis: %s (significance threshold %s%s).",
            daTestLabel(settings$da_test), format(settings$da_q_val_thresh), cutoff))
    } else if (length(settings$da_q_val_thresh)) {
        text <- c(text, sprintf("The thresholds are set as in the saved analysis: significance threshold %s%s.",
            format(settings$da_q_val_thresh), cutoff))
    }
    design <- ruv_inputs$ruv_design
    if (length(design)) {
        table <- omicNormRuvRunTable(omic_type)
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
adoptTrxSession <- function(imported, workflowData, session, paths, replace = FALSE, omic_type = "transcriptomics") {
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
    settings <- trxSessionDaSettings(manager, omic_type)
    other_project <- !identical(readTrxSessionProject(paths$source_dir), metadata$project_identity)
    restored <- restoreTrxSessionFiles(imported, paths, replace, omic_type, metadata$export_timestamp %||% Sys.time(),
        metadata$config_list)
    manager$.context$experiment_paths <- paths
    previous <- shiny::isolate(workflowData$state_manager)
    fields <- unique(c("state_manager", "data_tbl", "data_cln", "ruv_normalised_for_da_analysis_obj", "config_list",
        "design_renames",
        "da_analysis_results_list", names(metadata$bus), names(imported$extra_references)))
    held <- stats::setNames(lapply(fields, function(field) shiny::isolate(workflowData[[field]])), fields)
    replaced_root <- if (inherits(previous, "DIAStateAdapter")) dirname(previous$.context$store$directory)
    # G2-06: tables the replaced owner held would point into a closed store; they are released with it.
    for (field in c("data_tbl", "data_cln", "ruv_normalised_for_da_analysis_obj")) {
        if (isSavedWorkflowReference(held[[field]])) workflowData[[field]] <- NULL
    }
    workflowData$state_manager <- attachDIAStateSession(manager, session, workflowData, omic_type = omic_type)
    for (field in names(metadata$bus)) workflowData[[field]] <- metadata$bus[[field]]
    # A session that records no renames is unknown: its design is then not laid on other data by name.
    if (!is.null(metadata$bus$design_matrix) && is.null(metadata$bus$design_renames)) {
        workflowData$design_renames <- list(renames = stats::setNames(character(0), character(0)), from_original = FALSE)
    }
    workflowData$config_list <- metadata$config_list
    norm <- grepl("^norm_", names(imported$extra_references))
    for (field in names(imported$extra_references)[!norm]) workflowData[[field]] <- imported$extra_references[[field]]
    norm_tab <- metadata$norm_tab
    norm_tab$references <- stats::setNames(imported$extra_references[norm], sub("^norm_", "", names(imported$extra_references)[norm]))
    if (!is.null(metadata$project_identity)) recordOmicsSessionLoaded(paths$source_dir, metadata$project_identity)
    adopted <- TRUE
    manager$.context$trx_saved_generation <- manager$.context$head$entity_id
    if (inherits(previous, "DIAStateAdapter")) closeDIAStateAdapter(previous)
    if (!is.null(replaced_root)) {
        removeDIAReplacedSessionFolder(replaced_root, dirname(manager$.context$store$directory), paths)
    }
    tickOmicsSessionSteps(workflowData, if (!identical(omic_type, "transcriptomics")) metadata$tab_status)
    # What was saved for the replaced analysis is gone with it.
    status <- shiny::isolate(workflowData$tab_status)
    if ((replace || restored$moved > 0L) && !is.null(status$session_summary)) {
        status$session_summary <- "pending"
        workflowData$tab_status <- status
    }
    workflowData$session_norm_tab <- norm_tab
    workflowData$session_da_test <- settings$da_test
    # The differential results on the bus are of the analysis the load replaced; a load of these omics brings none.
    workflowData$da_analysis_results_list <- NULL
    workflowData$native_session_restored <- Sys.time()
    workflowData$state_update_trigger <- Sys.time()
    dropOmicsOtherFolderNotice()
    c(restored, list(metadata = metadata, settings = settings, other_project = other_project))
}

#' The name of the project a session folder belongs to (a project's session files are in `<project>/scripts/<omic>`).
#' @noRd
omicsSessionProjectFolder <- function(source_dir) {
    basename(dirname(dirname(normalizePath(source_dir, winslash = "/", mustWork = FALSE))))
}

#' Where the results summary files of a project come from, said after a load has moved files aside: the differential
#' analysis writes none of them, with or without a load (DRAFT wording for the owner).
#' @noRd
omicsSessionSummaryFilesText <- function(omic_type) {
    paste0("Running the differential analysis does not write the integration file or analysis_record.json: the Session ",
        "Summary tab writes them when you press 'Save Workflow Arguments'",
        if (identical(omic_type, "transcriptomics")) " (the integration file needs 'Run RUVIII Export' there first)." else ".")
}

#' The differential tab's load (`da$session_load$handler`), answering as `loadWorkflowOmicsDaSession` does.
#' @param chosen The session file the user chose, or NULL for the project's latest export.
#' @param reading `function()` called once the file is found.
#' @param replace `TRUE` once the user has agreed that the project's files are replaced.
#' @return `status` ("missing", "error", "confirm" or "success"), `message`, `contrast_choices`.
#' @noRd
loadTrxDaSession <- function(session, workflowData, tab, experimentPaths, chosen = NULL, reading = function() NULL,
    replace = FALSE, omic_type = "transcriptomics", ask = NULL) {
    tryCatch({
        runner <- workflowOmicsManagedActions(omic_type)
        if (!is.null(runner) && !is.null(shiny::isolate(runner$step$active()))) {
            return(list(status = "missing", message = trxSessionRefusalTexts()$busy, plain = TRUE))
        }
        source_dir <- experimentPaths$source_dir
        if (!is.null(chosen) && !file.exists(chosen)) {
            return(list(status = "missing", message = sprintf(trxSessionRefusalTexts()$path, chosen), plain = TRUE))
        }
        pointer <- if (!is.null(source_dir)) file.path(source_dir, "filtered_session_latest.json")
        if (is.null(source_dir) || !dir.exists(source_dir) || is.null(chosen) && !file.exists(pointer)) {
            return(list(status = "missing", message = trxSessionRefusalTexts()$none, plain = TRUE))
        }
        reading()
        archive <- chosen %||% tryCatch(readDIANativeLatestPath(pointer),
            error = function(error) rlang::abort(trxSessionRefusalTexts(omic_type)$damaged, class = "trx_session_refused"))
        imported <- openTrxSessionArchive(archive, source_dir, omic_type)
        keep <- FALSE
        on.exit(if (!keep) {
            extracted <- dirname(imported$manager$.context$store$directory)
            closeDIAStateAdapter(imported$manager)
            removeDIAReplacedSessionFolder(extracted, NULL, experimentPaths)
        }, add = TRUE)
        metadata <- resolveDIAStateValue(imported$manager$.context, imported$manager$.context$native_metadata_reference)
        comparisons <- omicsSessionComparisonsText(omicsProjectComparisons(source_dir),
            metadata$bus$contrasts_tbl$contrasts) # read before a file moves
        rule <- trxSessionLoadRule(imported, metadata, workflowData, experimentPaths)
        if (identical(rule, "different")) {
            rlang::abort(trxSessionRefusalTexts()$different, class = "trx_session_refused")
        }
        if (identical(rule, "confirm") && !replace) {
            return(list(status = "confirm", message = paste(c(sprintf(paste("This project holds files or work that differ",
                "from the session saved %s. Loading it moves those files, with their results and summaries, into a folder",
                "named replaced_by_session_load in %s. Work that was not exported is lost."),
                format(metadata$export_timestamp, "%Y-%m-%d %H:%M"), source_dir), comparisons$ask, "Load it?"),
                collapse = " ")))
        }
        # The tab's own question, where nothing is moved (`registerOmicDaSessionLoad`).
        if (!replace && !is.null(ask) && isTRUE(ask())) return(list(status = "asked"))
        record_limits <- omicsDaRecordLimits(source_dir) # read before a file moves
        keep <- TRUE # `adoptTrxSession` owns it from here
        loaded <- adoptTrxSession(imported, workflowData, session, experimentPaths, replace = identical(rule, "confirm"),
            omic_type = omic_type)
        tab$da_results_list <- NULL
        tab$analysis_complete <- FALSE
        tab$current_state_name <- NULL
        contrasts <- loaded$metadata$bus$contrasts_tbl
        tab$contrasts_available <- contrasts
        # Lipidomics and metabolomics have a formula box: what it takes is decided below, not by the run that was saved.
        if (!identical(omic_type, "transcriptomics")) loaded$settings$formula_string <- NULL
        for (id in names(loaded$settings)) session$sendInputMessage(id, list(value = loaded$settings[[id]]))
        earlier <- shiny::isolate(tab$session_filled)
        filled <- loaded$settings[setdiff(names(loaded$settings), "da_test")]
        # A session saved without a differential analysis: the limits it records, else the defaults and one line.
        if (is.null(filled$da_q_val_thresh)) {
            filled <- c(filled, omicsDaApplyLoadedLimits(tryCatch(session$input, error = function(error) NULL),
                session, earlier,
                omicsDaSessionLimits(loaded$metadata$bus), record_limits,
                lfcName = if (identical(omic_type, "transcriptomics")) "fold-change line" else "fold-change cutoff",
                formula = if (!identical(omic_type, "transcriptomics"))
                    list(shown = loaded$metadata$bus$config_list$deAnalysisParameters$formula_string),
                method_box = !identical(omic_type, "transcriptomics")))
        } else if (!identical(omic_type, "transcriptomics") && isTRUE(tryCatch({
            context <- shiny::isolate(workflowData$state_manager)$.context
            is.null(resolveDIAStateValue(context, context$snapshot$da_results)$parameters$significance_method)
        }, error = function(error) FALSE))) {
            sayOmicsDaNotRecorded(omicsDaMethodNotRecordedText(record_limits))
        }
        tab$session_filled <- filled
        message <- paste(c(omicsSessionLoadedText(omic_type, loaded$metadata$export_timestamp,
                identical(omic_type, "transcriptomics") || !identical(loaded$metadata$tab_status$normalization, "pending"),
                if (loaded$other_project) loaded$metadata$project_name %||% ""),
            trxSessionRestoredText(loaded$settings, loaded$metadata$norm_tab$ruv_inputs, omic_type),
            if (loaded$moved > 0L) sprintf("%d %s moved aside into %s.", loaded$moved,
                if (loaded$moved == 1L) "file was" else "files were", loaded$folder),
            if (!is.null(comparisons)) comparisons$done(if (loaded$moved > 0L) loaded$folder),
            if (loaded$moved > 0L) omicsSessionSummaryFilesText(omic_type),
            if (isTRUE(loaded$metadata$edited_template)) paste("The report template edited in the project this session came",
                "from does not travel with a session; a report here uses this project's template, or else the app's.")),
            collapse = " ")
        markTrxSessionExported(workflowData, session) # the loaded work is the file's
        out <- list(status = "success", message = trimws(gsub(" +", " ", message)),
            design_renames = loaded$metadata$bus$design_renames,
            contrast_choices = if (!is.null(contrasts) && nrow(contrasts)) contrasts$friendly_names %||% contrasts$contrasts)
        # Lipidomics and metabolomics: the tab's state name, assays and formula, as their `.rds` load sets them.
        if (!identical(omic_type, "transcriptomics")) {
            manager <- shiny::isolate(workflowData$state_manager)
            tab$current_state_name <- manager$current_state
            assay_names <- loaded$metadata$norm_tab$assay_names
            if (!is.null(assay_names)) {
                tab$assays_available <- assay_names
                out$assay_choices <- c("Combined", assay_names)
                out$table_assay_choices <- c("All", assay_names)
            }
            args <- withWorkflowStateScope(manager, function() readWorkflowStateMetadata(manager,
                getWorkflowStateReference(manager))$data$slots$args)
            reopened <- reopenOmicsArchiveFormula(workflowData, loaded$metadata, args, source_dir)
            out$ask_formula <- reopened$choice
            out$formula_note <- reopened$note
            out$results_not_shown <- reopened$results_not_shown
            if (omicsDesignScalarString(reopened$formula)) {
                tab$formula_from_s4 <- reopened$formula
                out$formula <- reopened$formula
            }
            markTrxSessionExported(workflowData, session)
        }
        # once the design and formula are in place: said when the files the archive brought do not hold them
        sayOmicsSessionDesignBehind(workflowData, loaded$metadata, source_dir)
        out
    }, error = function(error) {
        message <- cli::ansi_strip(conditionMessage(error))
        logger::log_error(logger::skip_formatter(paste("Error loading session:", message)))
        list(status = "error", plain = TRUE, message = if (inherits(error, "trx_session_refused")) message else
            if (inherits(error, "saved_entity_write")) trxSessionRefusalTexts()$write else
                paste("The session could not be loaded, and the open project is unchanged. Reason:", message))
    })
}

#' The formula a loaded lipidomics or metabolomics archive takes, by the rule every load follows: the one last analysed
#' or last saved, whichever is later (`reopenedDaFormula`). The bus takes it. Stored results fitted with another formula
#' are taken out of the opened state, as in proteomics.
#' @return `list(formula, choice, note, results_not_shown)`; the last two are sentences, or NULL.
#' @noRd
reopenOmicsArchiveFormula <- function(workflowData, metadata, args, sourceDir) {
    manager <- shiny::isolate(workflowData$state_manager)
    context <- manager$.context
    results <- if (!is.null(context$snapshot$da_results)) resolveDIAStateValue(context, context$snapshot$da_results)
    object <- args$daAnalysisParameters$formula_string
    saved <- metadata$config_list$deAnalysisParameters$formula_string %||% object %||% results$parameters$formula
    reopened <- reopenedDaFormula(saved, metadata$export_timestamp, sourceDir)
    out <- list(formula = reopened$formula, choice = reopened$choice)
    if (omicsDesignScalarString(reopened$formula)) {
        workflowData$config_list <- setOmicsDesignFormula(shiny::isolate(workflowData$config_list), reopened$formula)
        out$note <- omicsDaFormulaRestoreNote(reopened$formula, saved, object, sourceDir, metadata$export_timestamp)
    }
    squeeze <- function(x) gsub("\\s", "", x %||% "")
    if (!is.null(results) && !identical(squeeze(reopened$formula), squeeze(results$parameters$formula))) {
        withWorkflowStateScope(manager, function() dropDIAStoredDaResults(manager))
        status <- shiny::isolate(workflowData$tab_status)
        status$differential_analysis <- "pending"
        workflowData$tab_status <- status
        context$trx_saved_generation <- context$head$entity_id
        out$results_not_shown <- diaSessionResultsNotShownText()
    }
    out
}

#' Ask before a load sets files of the project aside, and load on agreement.
#' @param load `function()` loading with the agreement.
#' @param replaces Whether files of the project are moved: the dialog names a replacement only then.
#' @noRd
askOmicDaSessionReplace <- function(session, message, load, replaces = TRUE) {
    previous <- session$userData$session_replace_observer
    if (!is.null(previous)) previous$destroy()
    session$userData$session_replace_observer <- shiny::observeEvent(session$input$confirm_replace_session, {
        # A refused press leaves the question open, so this goes only once the press is taken.
        if (workflowPressRefused(session, any_step = TRUE)) return(invisible(NULL))
        session$userData$session_replace_observer$destroy()
        shiny::removeModal()
        load()
    }, ignoreInit = TRUE)
    shiny::showModal(shiny::modalDialog(
        title = if (replaces) "Replace this project's files?" else "Load this session?", shiny::tags$p(message),
        footer = shiny::tagList(shiny::modalButton("Cancel"),
            shiny::actionButton(session$ns("confirm_replace_session"), if (replaces) "Load and replace" else "Load",
                class = "btn-primary")),
        easyClose = FALSE))
}

#' The chooser of a saved session file on the differential tab (as proteomics').
#' @noRd
trxDaSessionChooser <- function(ns, accept = ".tar") {
    chooser <- if (requireNamespace("shinyFiles", quietly = TRUE) && !is_test_mode()) {
        shiny::tagList(shinyFiles::shinyFilesButton(ns("session_archive"), "Choose saved session (optional)",
            "Choose a saved session", multiple = FALSE), chooserPathInput(ns, "session_archive_typed"))
    } else {
        shiny::fileInput(ns("session_archive_standard"), "Saved session (optional):", accept = accept)
    }
    shiny::tagList(chooser, shiny::helpText("Without a choice, the last session exported in this project is loaded."))
}

#' Register the chooser and give the function that reads it at the Load click: `list(ok, path)`, `ok` FALSE when the
#' typed text was refused (KIT-380).
#' @noRd
registerTrxDaSessionChooser <- function(input, session, filetypes = "tar") {
    typed <- NULL
    if (requireNamespace("shinyFiles", quietly = TRUE) && !is_test_mode()) {
        shinyFiles::shinyFileChoose(input, "session_archive", roots = chooserDefaultVolumes, session = session,
            filetypes = filetypes)
        typed <- registerChooserFilePath(input, session, "session_archive", "session_archive_typed",
            chooserDefaultVolumes, filetypes)
    }
    arrived <- registerSessionUploadGate(input)
    function() {
        if (!is.null(typed)) {
            if (!isTRUE(typed$sync())) return(list(ok = FALSE))
            return(list(ok = TRUE, path = typed$path()))
        }
        if (!arrived()) return(list(ok = FALSE))
        list(ok = TRUE, path = input$session_archive_standard$datapath)
    }
}

#' Lipidomics' and metabolomics' chooser: the archive, or an `.rds` an earlier version wrote.
#' @noRd
omicsDaSessionChooser <- function(ns) trxDaSessionChooser(ns, accept = c(".tar", ".rds"))

#' @noRd
registerOmicsDaSessionChooser <- function(input, session) {
    registerTrxDaSessionChooser(input, session, filetypes = c("tar", "rds", "RDS"))
}
