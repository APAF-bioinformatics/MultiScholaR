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

# KIT-106 D3, D4: the shared DA tab's core for the omics that hold rows (lipidomics, metabolomics, transcriptomics). The
# interactive volcano in process is the binding's `<prefix>_volcano_page`, as the worker makes it; the session load is the
# file, the read, the assay check, the adoption and the restore. Neither shows a notification or updates an input: the
# tab does that with what they return (KIT-105 D9).

#' A volcano widget generator for an in-process session, the sibling of `workflowOmicsVolcanoPageFactory`: the binding's
#' `<prefix>_volcano_page` publication run here (`runWorkflowOmicsPublicationInProcess`), which reads the state in the
#' core and keeps the page as a store asset under its identity, shown in the managed factory's iframe. The tab holds no
#' state, widget or page bytes.
#' @param binding The omic's declaration binding.
#' @param manager The session's state owner.
#' @param experiment_paths The experiment's directories, by role.
#' @return A function with the generator's arguments (`da_results_list` is not read: the page reads the head's manifest)
#'   giving the iframe, or NULL when the widget reported nothing. A failure to draw is raised with the action's message.
#' @noRd
workflowOmicsInProcessVolcanoPageFactory <- function(binding, manager, experiment_paths) {
    function(da_results_list, selected_contrast, selected_assay, da_q_val_thresh) {
        display <- runWorkflowOmicsPublicationInProcess(binding, manager, paste0(binding$prefix, "_volcano_page"),
            list(contrast = selected_contrast, assay = selected_assay, qvalue = as.numeric(da_q_val_thresh)), experiment_paths)
        if (!is.null(display$message)) stop(display$message, call. = FALSE)
        if (is.null(display$page)) return(NULL)
        htmltools::tags$iframe(srcdoc = daVolcanoPageDocument(rawToChar(hydrateSavedWorkflowEntity(manager$.context$store, display$page)$bytes)),
            style = "width:100%;height:820px;border:0;", title = paste("Interactive volcano", selected_contrast))
    }
}

#' Read a saved session file; a file R cannot read is refused in plain words instead of `readRDS`'s "unknown input
#' format".
#' @param path The file.
#' @param refusal The sentence shown.
#' @return The file's object.
#' @noRd
readSavedSessionFile <- function(path, refusal) {
    tryCatch(readRDS(path), error = function(e) {
        logger::log_warn(logger::skip_formatter(paste("Session file not readable:", path, conditionMessage(e))))
        rlang::abort(refusal, class = "saved_session_unreadable")
    })
}

#' The folder the DA tab's session file is read from, or NULL.
#' @noRd
omicsDaSessionDir <- function(experiment_paths) {
    source_dir <- experiment_paths$source_dir
    if (is.null(source_dir) || !dir.exists(source_dir)) source_dir <- experiment_paths$export_dir
    source_dir
}

#' The project a session folder belongs to: a project's session files are written to `<project>/scripts/<omic>`.
#' @noRd
sessionProjectName <- function(source_dir) {
    basename(dirname(dirname(normalizePath(source_dir, winslash = "/", mustWork = FALSE))))
}

#' What a saved session file records about where it came from: the project's name and when it was saved, each NULL when
#' the file does not record it. A native archive is read for its manifest only (an older archive records no project; its
#' manifest's file time is when it was written); the latest-export pointer is followed to its archive.
#' @return `list(project, saved)`, or NULL when the file cannot be read.
#' @noRd
readSessionFileOrigin <- function(path) {
    tryCatch({
        if (grepl("[.]json$", path)) path <- readDIANativeLatestPath(path)
        if (grepl("[.]tar$", path, ignore.case = TRUE)) {
            # Read in R: Windows' tar.exe cannot open a path with letters outside its code page, and R's `untar` reads a
            # large archive to its end.
            manifest <- readDIANativeTarEntriesR(path, member = "manifest.json")
            text <- rawToChar(manifest$bytes)
            Encoding(text) <- "UTF-8"
            origin <- jsonlite::fromJSON(text, simplifyVector = FALSE)$origin
            list(project = origin$project, saved = origin$saved %||% format(manifest$mtime, "%Y-%m-%d %H:%M"))
        } else {
            session_data <- readRDS(path)
            list(project = session_data$experiment_label,
                saved = if (inherits(session_data$export_timestamp, "POSIXt")) format(session_data$export_timestamp, "%Y-%m-%d %H:%M"))
        }
    }, error = function(error) NULL)
}

#' What to tell the user before loading a session file that another project may have written; NULL when the file records
#' the open project, or records none and is in the open project's session folder; a file that cannot be read for the check
#' is asked about too. Every "Load Filtered Session" asks with this text (`daSessionReplaceModal`).
#' @param path The session file about to be loaded.
#' @param open_project The open project's name.
#' @param source_dir The open project's session folder.
#' @noRd
sessionOriginQuestion <- function(path, open_project, source_dir) {
    if (is.null(path) || !length(source_dir) || !file.exists(path)) return(NULL)
    origin <- readSessionFileOrigin(path)
    name <- function(value) if (length(value) == 1L && !is.na(value) && nzchar(value)) as.character(value)
    open_project <- name(open_project)
    brings <- sprintf("Loading it brings its data into the open project%s.",
        if (is.null(open_project)) "" else sprintf(" '%s'", open_project))
    if (is.null(origin)) return(paste("It could not be checked whether this saved data belongs to this project: its",
        "project record could not be read.", brings))
    origin$project <- name(origin$project)
    if (identical(origin$project, open_project) && !is.null(open_project)) return(NULL)
    inside <- startsWith(normalizePath(path, winslash = "/"), paste0(normalizePath(source_dir, winslash = "/", mustWork = FALSE), "/"))
    saved <- if (is.null(origin$saved)) "the file does not record when it was saved" else paste("saved on", origin$saved)
    from <- if (!is.null(origin$project)) sprintf("This saved data records the project name '%s' (%s).", origin$project, saved) else
        if (!inside) sprintf("This saved data does not record which project it came from (%s), and the file is not in the open project's folder.", saved)
    if (is.null(from)) return(NULL)
    paste(from, brings)
}

#' Lipidomics' and metabolomics' load: the session archive, or an `.rds` (chosen, or the latest where no archive was
#' written with it).
#' @param chosen The session file the user chose, or NULL.
#' @noRd
loadOmicsSessionFile <- function(session, binding, workflow_data, tab, experiment_paths, session_load, chosen = NULL,
    reading = function() NULL, replace = FALSE, ask = NULL, open_project = NULL) {
    directory <- omicsDaSessionDir(experiment_paths)
    path <- chosen %||% if (!is.null(directory)) omicsSessionDefaultFile(directory, session_load$file)
    if (is.null(path) || grepl("[.]rds$", path, ignore.case = TRUE)) {
        return(loadWorkflowOmicsDaSession(binding, workflow_data, tab, experiment_paths, session_load, reading = reading,
            path = path, replace = replace, ask = ask, open_project = open_project))
    }
    loadTrxDaSession(session, workflow_data, tab, experiment_paths, chosen = chosen, reading = reading,
        replace = replace, omic_type = binding$omic_type, ask = ask)
}

#' What an `.rds` records of the Normalization tab, as `session_norm_tab`: its run's settings and results. It holds no
#' tables of the earlier steps, so none stays on the tab. The RUV choice is the one declared on the object
#' (`ruvFactorsDeclaration`), else the file's `ruv_mode`; what the file does not hold is exported again as "not
#' recorded" (`from_rds`), never as the value the tab's controls happen to show.
#' @param session_data The file's session list.
#' @param args The session object's `args`.
#' @noRd
omicsRdsNormTab <- function(session_data, args = NULL) {
    held <- function(value) if (length(value) == 1L && !is.na(value) && !identical(value, "not recorded")) value
    declared <- args$ruvFactorsDeclaration
    mode <- held(declared$ruv_design) %||% held(session_data$ruv_mode)
    rule <- held(declared$ruv_k_rule)
    k <- unique(unlist(declared$k))
    inputs <- Filter(Negate(is.null), list(
        norm_method = held(session_data$normalization_method), apply_itsd = held(session_data$itsd_applied),
        itsd_aggregation = held(session_data$itsd_aggregation),
        min_pearson_correlation_threshold = held(session_data$correlation_threshold),
        ruv_grouping_variable = held(declared$ruv_grouping_variable) %||% held(session_data$ruv_grouping_variable),
        log_offset = held(session_data$log_offset) %||% held(args$log_transform_offset),
        ruv_mode = if (isTRUE(mode %in% c("automatic", "manual", "skip"))) mode,
        ruv_design = if (identical(mode, "skip")) "none" else held(declared$ruv_design),
        ruv_k_rule = rule, ruv_k_user = if (identical(rule, "user") && length(k) == 1L) k,
        ruv_k_seed = held(declared$ruv_k_seed), ruv_mode_recorded = mode %||% "not recorded", from_rds = TRUE))
    applied <- names(Filter(function(record) identical(record$status, "ok"), args$ruv_factors %||% list()))
    record <- list(itsd_selections = session_data$itsd_selections,
        ruv_design_applied = session_data$ruv_design_applied %||% if (length(applied))
            stats::setNames(lapply(applied, function(assay) list(k = declared$k[[assay]])), applied))
    fields <- c("itsd_selections", "correlation_results", "assay_names", "normalization_complete", "ruv_complete",
        "correlation_filtering_complete")
    c(list(ruv_optimization_results = session_data$ruv_optimization_results, ruv_design_result = NULL, ruv_inputs = inputs,
        references = list(), rds_record = record), stats::setNames(lapply(fields, function(field) session_data[[field]]), fields))
}

#' The design table and contrasts an `.rds` session holds, checked before anything in the project is moved: the file must
#' be this omic's, its contrasts a table of contrast strings and its design one that describes the object's samples.
#' @return `list(design, contrasts)`, either NULL where the file holds none.
#' @noRd
checkOmicsRdsSession <- function(session_data, binding, texts) {
    refuse <- function(text) rlang::abort(text, class = "trx_session_refused")
    object <- session_data$current_s4_object
    if (!identical(session_data$omic_type, binding$omic_type) || !isS4(object) || !methods::is(object, binding$class)) {
        refuse(sprintf(texts$foreign, binding$omic_type))
    }
    contrasts <- session_data$contrasts_tbl
    if (!is.null(contrasts) && (!is.data.frame(contrasts) || nrow(contrasts) && !is.character(contrasts[["contrasts"]]))) {
        refuse(texts$damaged)
    }
    design <- session_data$design_matrix %||% methods::slot(object, "design_matrix")
    if (is.data.frame(design) && !nrow(design)) design <- NULL
    if (!is.null(design)) {
        samples <- as.character(methods::slot(object, "design_matrix")[[methods::slot(object, "sample_id")]])
        described <- is.data.frame(design) && all(c(methods::slot(object, "sample_id"), methods::slot(object, "group_id")) %in%
            names(design)) && all(samples %in% as.character(design[[methods::slot(object, "sample_id")]]))
        if (!described) refuse(texts$damaged)
    }
    list(design = design, contrasts = if (!is.null(contrasts) && nrow(contrasts)) contrasts)
}

#' The files the differential step's report reads that an `.rds` session can write again from what it holds, as
#' `writeOmicsDesignArtifacts()` writes them: `design_matrix.tab` and `contrast_strings.tab`.
#' @return The staged files' paths, named by file name.
#' @noRd
stageOmicsRdsDesignFiles <- function(checked) {
    staged <- character()
    folder <- tempfile("rds-design-")
    dir.create(folder)
    if (!is.null(checked$design)) {
        staged[["design_matrix.tab"]] <- file.path(folder, "design_matrix.tab")
        utils::write.table(checked$design, staged[["design_matrix.tab"]], sep = "\t", row.names = FALSE, quote = FALSE)
    }
    if (!is.null(checked$contrasts)) {
        staged[["contrast_strings.tab"]] <- file.path(folder, "contrast_strings.tab")
        writeLines(checked$contrasts$contrasts, staged[["contrast_strings.tab"]])
    }
    staged
}

#' Whether a project's design or contrasts file says what the session's does, however it was written (quoting, column
#' order).
#' @noRd
omicsSameDesignFile <- function(existing, staged) {
    read <- function(file) {
        if (identical(basename(staged), "contrast_strings.tab")) {
            lines <- trimws(gsub('"', "", readLines(file, warn = FALSE)))
            return(lines[nzchar(lines)])
        }
        table <- utils::read.delim(file, colClasses = "character", check.names = FALSE)
        as.list(table[sort(names(table))])
    }
    isTRUE(tryCatch(identical(read(existing), read(staged)), error = function(error) FALSE, warning = function(warning) FALSE))
}

#' The comparisons saved in a project, read before a session load moves a file: `character()` for a saved design
#' without comparisons, NULL for a folder that holds neither.
#' @noRd
omicsProjectComparisons <- function(source_dir) {
    if (!length(source_dir)) return(NULL)
    file <- file.path(source_dir, "contrast_strings.tab")
    if (file.exists(file)) return(diaNativeComparisons(gsub('"', "", readLines(file, warn = FALSE))))
    if (file.exists(file.path(source_dir, "design_matrix.tab"))) character()
}

#' What a session load says about the comparisons where the session's are not the project's (DRAFT wording for the
#' owner); NULL where they are the same, where neither has one, or where the project holds no saved design.
#' @param project `omicsProjectComparisons()`.
#' @param contrasts The session's `contrasts_tbl$contrasts`.
#' @return `list(ask, done)`: the sentence of the question before the load, and `function(aside)` giving the sentences of
#'   the message after it. `aside` is the folder the load moved replaced files into, or NULL.
#' @noRd
omicsSessionComparisonsText <- function(project, contrasts) {
    if (is.null(project)) return(NULL)
    held <- diaNativeComparisons(contrasts)
    if (identical(project, held)) return(NULL)
    text <- if (!length(held)) {
        c("The session holds no comparisons, but this project has comparisons saved.", "The session holds no comparisons.")
    } else if (!length(project)) {
        c("No comparison is saved in this project. Loading it brings in the session's comparisons.",
            "No comparison was saved in this project before; the session's comparisons are now in use.")
    } else {
        c(paste("The session holds other comparisons than the ones saved in this project. Loading it puts the",
            "session's comparisons in their place."), "The session's comparisons are now in use.")
    }
    list(ask = text[[1L]], done = function(aside) {
        kept <- if (length(aside)) file.path(aside, "source")
        moved <- length(kept) && file.exists(file.path(kept, "contrast_strings.tab"))
        c(text[[2L]], if (moved) sprintf("The project's earlier contrast_strings.tab was moved to %s.", kept) else
            if (!length(held)) "The comparisons saved in this project are left as they are.")
    })
}

#' The DA tab's session load (lipid's mod_lipid_da_session_helpers.R:1-690 and metab's mod_metab_da_observer_helpers.R
#' :446-639, :760-930 at 2269a45f): the session file in the experiment's source directory (else its export directory),
#' the owner's own export reopened or the file read, the assay check (the configuration's rule and text), a legacy session
#' adopted into a fresh owner on the bus (`ingestWorkflowOmicsLegacySession`), then the restore: the contrasts on the bus
#' and the tab, the assay names, the state name and the formula on the tab.
#' @param binding The omic's binding (`omic_type`, `class`, `data_slot`).
#' @param workflow_data The omic's bus (`state_manager`, `contrasts_tbl`).
#' @param tab The tab's values (`current_state_name`, `contrasts_available`, `assays_available`, `formula_from_s4`).
#' @param experiment_paths The experiment's directories (`source_dir`, `export_dir`).
#' @param session_load The configuration's `da$session_load`: `file`; `assay_rule`, `setequal` or `identical`;
#'   `assay_message`, a format of the session's and the object's assay names; `assay_omic_type`, when the check applies
#'   only to a session of that omic; `assay_check_first`, TRUE to check before the adoption (lipid and metab), so that a
#'   refused session changes nothing, else after the contrasts.
#' @param reading `function()` called once the file is found, before it is read (the tab's loading notification).
#' @return `status`: "missing" (no file or directory; `message` is the tab's text), "error" (the read, the adoption or the
#'   check failed: `message`; what was restored before it is set and its choices returned) or "success". With the
#'   restore: `contrast_choices`, `assay_choices` and `table_assay_choices` (the selectors' choices) and `formula`.
#' @noRd
loadWorkflowOmicsDaSession <- function(binding, workflow_data, tab, experiment_paths, session_load, reading = function() NULL,
    path = NULL, replace = FALSE, ask = NULL, open_project = NULL) {
    source_dir <- omicsDaSessionDir(experiment_paths)
    if (is.null(source_dir) || !dir.exists(source_dir)) {
        return(list(status = "missing", message = "Could not find source directory for session data."))
    }
    path <- path %||% file.path(source_dir, session_load$file)
    if (!file.exists(path)) return(list(status = "missing", message = sprintf("Session file not found: %s", path)))
    reading()
    out <- list(status = "success")
    replaced <- workflow_data$state_manager
    aside <- NULL
    written <- character()
    texts <- trxSessionRefusalTexts(binding$omic_type)
    refuse <- function(text) rlang::abort(text, class = "trx_session_refused")
    tryCatch({
        # KIT-071: the owner's own export reopens the owner (the head's state, no file read); any other file is read.
        session_data <- resolveWorkflowOmicsOwnedSession(workflow_data$state_manager, path)
        if (is.null(session_data)) {
            session_data <- tryCatch(readRDS(path), error = function(error) {
                logger::log_error(logger::skip_formatter(paste("The session file was refused:", conditionMessage(error))))
                refuse(texts$damaged)
            })
        }
        if (!is.list(session_data)) refuse(texts$damaged)
        if (!is.null(session_data$omic_type) && !identical(session_data$omic_type, binding$omic_type)) {
            refuse(sprintf(texts$other, session_data$omic_type))
        }
        if (is.null(session_data$current_s4_object)) refuse(texts$empty)
        logger::log_info(sprintf("   Loaded session from: %s", path))
        object <- session_data$current_s4_object
        assay_names <- session_data$assay_names
        check_assays <- function() {
            if (is.null(assay_names) || !inherits(object, binding$class)) return(invisible(NULL))
            if (!is.null(session_load$assay_omic_type) && !identical(session_data$omic_type, session_load$assay_omic_type)) {
                return(invisible(NULL))
            }
            actual <- names(methods::slot(object, binding$data_slot))
            differs <- if (identical(session_load$assay_rule, "setequal")) {
                length(assay_names) > 0L && !setequal(as.character(assay_names), as.character(actual))
            } else {
                length(actual) > 0L && !identical(as.character(assay_names), actual)
            }
            if (differs) {
                stop(sprintf(session_load$assay_message, paste(assay_names, collapse = ", "), paste(actual, collapse = ", ")),
                    call. = FALSE)
            }
            invisible(NULL)
        }
        if (isTRUE(session_load$assay_check_first)) check_assays()
        owned <- isTRUE(session_data$owned_generation)
        record_limits <- if (!owned) omicsDaRecordLimits(source_dir) # read before a file moves
        files <- character()
        staged <- character()
        comparisons <- omicsSessionComparisonsText(omicsProjectComparisons(source_dir),
            if (is.data.frame(session_data$contrasts_tbl)) session_data$contrasts_tbl$contrasts)
        if (!owned) {
            staged <- stageOmicsRdsDesignFiles(checkOmicsRdsSession(session_data, binding, texts))
            # The file records no project identity: it is this project's own analysis only when it lies in this project's
            # session folder under this project's name; a project that holds no analysis takes any.
            manager <- workflow_data$state_manager
            history <- if (inherits(manager, "DIAStateAdapter")) setdiff(unlist(manager$getHistory()), "initial")
            held <- trxSessionFolderFiles(trxSessionRoots(experiment_paths))
            if (length(history) || any(!held %in% "source/config.ini")) {
                # Inside the project's own session folder the file is accepted with a question, also under another project
                # name (a renamed or copied project); elsewhere nothing says it is this analysis.
                # A file chosen with the file box arrives as a copy elsewhere: the same bytes as a file of the session folder
                # are that file.
                inside <- startsWith(normalizePath(path, winslash = "/"), paste0(normalizePath(source_dir, winslash = "/"), "/")) ||
                    unname(tools::md5sum(path)) %in% unname(tools::md5sum(list.files(source_dir, "[.]rds$", full.names = TRUE)))
                label <- session_data$experiment_label
                renamed <- !is.null(label) && !is.null(open_project) && !identical(as.character(label), as.character(open_project))
                if (!inside) {
                    refuse(sprintf(texts$unknown, if (is.null(label)) "no project name" else
                        sprintf("project '%s'", as.character(label))))
                }
                stamp <- session_data$export_timestamp
                # The time the question names is the one the load message names; files are compared with a minute's grace.
                dated <- inherits(stamp, "POSIXt")
                saved <- min(c(file.mtime(path), if (dated) stamp + 60))
                targets <- file.path(source_dir, names(staged))
                changed <- targets[file.exists(targets) & !dir.exists(targets) & !unlist(Map(omicsSameDesignFile, targets, staged))]
                files <- omicsRdsReplacedFiles(experiment_paths, binding$omic_type, saved)
                files <- c(files, stats::setNames(sprintf("source/%s", basename(changed)), changed)[!changed %in% names(files)])
                unsaved <- length(history) > 0L &&
                    !identical(manager$.context$trx_saved_generation, manager$.context$head$entity_id)
                if ((unsaved || renamed || length(files)) && !replace) {
                    when <- format(if (dated) stamp else saved, "%Y-%m-%d %H:%M")
                    return(list(status = "confirm", replaces = length(files) > 0L, message = paste(c(if (renamed) sprintf(
                        "This file records the project name '%s'; this project is '%s'.", as.character(label),
                        as.character(open_project)), if (length(files)) sprintf(paste("This project holds files that are",
                        "newer than the data saved %s or differ from it. Loading it moves those files into a folder named",
                        "replaced_by_session_load in %s. Work that was not exported is lost."), when, source_dir) else
                        if (unsaved) sprintf(paste("This project holds results or work that are not part of the data saved",
                        "%s. Loading it replaces them, and work that was not exported is lost."), when), comparisons$ask, "Load it?"),
                        collapse = " ")))
                }
            }
        }
        if (!replace && !is.null(ask) && isTRUE(ask())) return(list(status = "asked"))
        if (length(files)) aside <- setAsideOmicsSessionFiles(files, source_dir)
        # The design files the report reads, written before the new state takes the open one's place: a file that cannot
        # be written leaves the project as it was. One that already says the same is left alone.
        for (name in names(staged)) {
            target <- file.path(source_dir, name)
            if (file.exists(target) && !dir.exists(target) && omicsSameDesignFile(target, staged[[name]])) next
            new <- !file.exists(target)
            if (dir.exists(target) || !suppressWarnings(file.copy(staged[[name]], target, overwrite = TRUE))) {
                cli::cli_abort("cannot write {.file {name}}", class = "saved_entity_write")
            }
            if (new) written <- c(written, target)
        }
        if (!is.null(object)) {
            state_name <- session_data$r6_current_state_name %||% "loaded_for_de"
            if (isTRUE(session_data$owned_generation)) {
                # KIT-071: the owner's own export reopens the owner; the head's state is the tab's and nothing is recommitted.
                logger::log_info("   Reopened the session owner at its head")
            } else {
                # KIT-071: a session from an older build adopts into a fresh owner on the bus (provenance `adopted`;
                # KIT-072: a manager that is not an owner is refused).
                if (length(session_data$ruv_control_list) && isS4(session_data$current_s4_object)) {
                    session_data$current_s4_object@args$ruv_loaded_control_list <-
                        trxCanonicalControlIds(session_data$ruv_control_list)
                }
                ingestWorkflowOmicsLegacySession(session_data, workflow_data,
                    workflow_data$state_manager$.context$experiment_paths$source_dir %||% dirname(path), binding$omic_type,
                    state_name = state_name, path = path)
                logger::log_info("   Adopted the legacy session into a fresh state owner")
            }
            tab$current_state_name <- state_name
        }
        if (!owned) workflow_data$ruv_control_list <- NULL
        # Settings of steps this analysis has not run are not the replaced one's.
        if (!owned) for (field in c("da_ui_params", "enrichment_ui_params", "enrichment_organism_filter")) {
            workflow_data[[field]] <- session_data[[field]]
        }
        restoreWorkflowOmicsControlList(workflow_data, session_data)
        # The session is the whole analysis: what an `.rds` records is set, and what it does not record is not taken from
        # the analysis that was open before.
        if (!owned) {
            if (!is.null(session_data$config_list)) workflow_data$config_list <- session_data$config_list
            for (field in intersect(trxSessionBusFields(binding$omic_type), c("qc_params", "lipid_counts",
                    "metabolite_counts", "organism_name", "taxon_id"))) {
                workflow_data[[field]] <- session_data[[field]]
            }
        }
        # The design table too, so the page can say before Run how its number columns will be used.
        design <- tryCatch(session_data$design_matrix %||% if (isS4(object)) object@design_matrix else
            readWorkflowOmicsMetadata(binding, workflow_data$state_manager,
                getWorkflowStateReference(workflow_data$state_manager))$design_matrix, error = function(error) NULL)
        if (is.data.frame(design)) {
            # The rename record is the session's own; a session that carries none counts as unknown.
            workflow_data$design_renames <- session_data$design_renames %||%
                list(renames = stats::setNames(character(0), character(0)), from_original = FALSE)
            workflow_data$design_matrix <- design
        }
        out$design_renames <- session_data$design_renames
        contrasts <- session_data$contrasts_tbl
        if (!is.null(contrasts) && nrow(contrasts) > 0) {
            workflow_data$contrasts_tbl <- contrasts
            tab$contrasts_available <- contrasts
            out$contrast_choices <- if ("friendly_names" %in% colnames(contrasts)) contrasts$friendly_names else contrasts$contrasts
            logger::log_info(sprintf("   Restored %d contrasts", nrow(contrasts)))
        }
        if (!is.null(assay_names)) {
            if (!isTRUE(session_load$assay_check_first)) check_assays()
            tab$assays_available <- assay_names
            out$assay_choices <- c("Combined", assay_names)
            out$table_assay_choices <- c("All", assay_names)
        }
        if (!owned) {
            out$check_limits <- TRUE
            out$limits <- omicsDaSessionLimits(session_data, if (isS4(object)) object@args else session_data$state_metadata$args)
            out$record_limits <- record_limits
            args <- if (isS4(object)) object@args else session_data$state_metadata$args
            out$formula_unrecorded <- is.null(args$daAnalysisUI$formula_string %||% args$daAnalysisParameters$formula_string %||%
                session_data$da_ui_params$formula_string)
        }
        tryCatch({
            # KIT-075: the owner's own export carries the state's reference and its slots (`state_metadata`); a session
            # file from an older build carries the object.
            args <- if (!isS4(object) && !is.null(session_data$state_metadata)) session_data$state_metadata$args else object@args
            # The design saves the formula under `deAnalysisParameters`; `daAnalysisParameters` is kept for older files.
            # The session file's configuration holds the formula in force when it was exported; the object may still hold
            # the first design save's.
            saved <- session_data$config_list$deAnalysisParameters$formula_string %||% args$daAnalysisUI$formula_string %||%
                args$deAnalysisParameters$formula_string %||% args$daAnalysisParameters$formula_string
            reopened <- reopenedDaFormula(saved, session_data$export_timestamp, source_dir)
            out$ask_formula <- reopened$choice
            formula <- reopened$formula
            if (!is.null(formula) && nzchar(formula)) {
                tab$formula_from_s4 <- formula
                out$formula <- formula
            }
        }, error = function(error) logger::log_warn(sprintf("Could not extract formula from S4: %s", conditionMessage(error))))
        # G1-35 (8): the step bar and the notice, as after an archive load. A `.rds` holds the last table only: the design
        # and the tab's values are its own, and nothing of the analysis before stays.
        if (!owned) workflow_data$design_matrix <- session_data$design_matrix %||% workflow_data$design_matrix
        # the owner's own export keeps what its window knows; another file's load wrote the design files from the file
        if (!owned) sayOmicsSessionDesignBehind(workflow_data, session_data, source_dir)
        workflow_data$session_norm_tab <- if (!owned) omicsRdsNormTab(session_data,
            if (isS4(object)) object@args else session_data$state_metadata$args)
        tickOmicsSessionSteps(workflow_data)
        dropOmicsOtherFolderNotice()
        manager <- workflow_data$state_manager
        if (inherits(manager, "DIAStateAdapter")) manager$.context$trx_saved_generation <- manager$.context$head$entity_id
        out$message <- paste(c(omicsSessionLoadedText(binding$omic_type, session_data$export_timestamp),
            if (!is.null(aside)) sprintf("Files that are not part of this data were moved aside into %s.", aside$folder),
            if (!is.null(comparisons)) comparisons$done(aside$folder),
            # an `.rds` without comparisons leaves the window's list where it is
            if (!owned && !NROW(session_data$contrasts_tbl) && NROW(shiny::isolate(workflow_data$contrasts_tbl))) {
                "The comparisons on the page stay in use."
            }), collapse = " ")
        out
    }, error = function(error) {
        if (identical(workflow_data$state_manager, replaced)) {
            unlink(path.expand(as.character(written)), expand = FALSE)
            if (!is.null(aside)) aside$rollback()
        }
        logger::log_error(sprintf("   Error loading session: %s", conditionMessage(error)))
        out$status <- "error"
        out$message <- cli::ansi_strip(conditionMessage(error))
        out$plain <- inherits(error, "trx_session_refused")
        if (!out$plain && isOmicsSessionWriteFailure(error)) {
            out$message <- texts$write
            out$plain <- TRUE
        }
        out$unchanged <- identical(workflow_data$state_manager, replaced)
        out
    })
}

#' The limits a session file records for the differential analysis (FDR threshold, fold-change cutoff and, where it names
#' one, the significance method): the run's own UI block, in the session or in its table. NULL when it records none.
#' @noRd
omicsDaSessionLimits <- function(session_data, args = NULL) {
    for (record in list(session_data$da_ui_params, args$daAnalysisUI)) {
        limits <- list(da_q_val_thresh = record$q_value_threshold, treat_lfc_cutoff = record$log_fold_change_cutoff)
        if (all(lengths(limits) == 1L)) {
            method <- record$significance_method %||% session_data$da_significance_method
            if (length(method) == 1L) limits$da_significance_method <- method
            return(limits)
        }
    }
    NULL
}

#' The limits, and the model formula where it holds one, that the project's own analysis record names; NULL without the
#' limits. They are named to the user, never set.
#' @noRd
omicsDaRecordLimits <- function(sourceDir) {
    path <- if (length(sourceDir) == 1L) file.path(sourceDir, "analysis_record.json") else ""
    if (!file.exists(path)) return(NULL)
    tryCatch({
        parameters <- jsonlite::read_json(path, simplifyVector = FALSE)$analyses$differential_abundance$parameters
        value <- function(name) {
            hit <- Filter(function(parameter) identical(parameter$name, name), parameters)
            if (length(hit)) decodeWorkflowRecordValue(hit[[1L]]$value)
        }
        limits <- list(da_q_val_thresh = value("qvalue"), treat_lfc_cutoff = value("lfc"))
        method <- value("significance_method")
        if (all(lengths(limits) == 1L)) c(limits, list(formula = value("formula"),
            da_significance_method = if (length(method) == 1L) daSignificanceMethod(method)))
    }, error = function(error) NULL)
}

#' Puts a loaded session's limits on the differential analysis page. Where the session records none, what an earlier load
#' filled goes back to the page's default (a value changed by hand stays) and one line says so. The method a session does
#' not record is the app's default, whatever the box held, and the line says so.
#' @param method_box Whether the omic's tab offers a choice of how significance is decided.
#' @param filled What the earlier load filled, by input id.
#' @param limits `omicsDaSessionLimits`. @param recorded `omicsDaRecordLimits`.
#' @param formula NULL where the session records the run's model formula (or the omic has no formula box), else
#'   `list(shown)`: the formula in the box, NULL while the user has still to choose. The line then names the formula too.
#' @return What this load filled.
#' @noRd
omicsDaApplyLoadedLimits <- function(input, session, filled, limits, recorded = NULL, lfcName = "fold-change cutoff",
    defaults = list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), formula = NULL, method_box = TRUE) {
    ids <- c("da_q_val_thresh", "treat_lfc_cutoff", "da_significance_method")
    earlier <- filled[intersect(ids, names(filled))]
    filled <- filled[setdiff(names(filled), ids)]
    if (length(limits)) {
        for (id in setdiff(names(limits), "da_significance_method")) shiny::updateNumericInput(session, id, value = limits[[id]])
        if (method_box) {
            method <- limits$da_significance_method
            shiny::updateSelectInput(session, "da_significance_method", selected = daSignificanceMethod(method))
            if (!length(method)) sayOmicsDaNotRecorded(omicsDaMethodNotRecordedText(recorded))
        }
        return(c(filled, limits))
    }
    shown <- lapply(stats::setNames(nm = names(defaults)), function(id) {
        value <- shiny::isolate(input[[id]])
        if (!length(value) || identical(as.character(value), as.character(earlier[[id]]))) defaults[[id]] else value
    })
    resetSessionFilledInputs(input, earlier)
    if (method_box) shiny::updateSelectInput(session, "da_significance_method", selected = daSignificanceMethod(NULL))
    sayOmicsDaNotRecorded(paste0(omicsDaLimitsNotRecordedText(shown, recorded, lfcName, formula), if (method_box) paste0(
        " Nor does it record how significance is decided: the page shows ", daSignificanceLabel(NULL), ".",
        if (length(recorded$da_significance_method)) sprintf(" The earlier analysis record names %s.",
            daSignificanceLabel(recorded$da_significance_method)))))
    filled
}

#' Says one line about what a session does not record.
#' @noRd
sayOmicsDaNotRecorded <- function(text) {
    # without a window (a load called from a script) there is nobody to tell
    tryCatch(shiny::showNotification(text, type = "warning", duration = NULL),
        error = function(error) logger::log_info(logger::skip_formatter(text)))
}

#' The line for a session whose limits are recorded and whose significance method is not (draft wording).
#' @noRd
omicsDaMethodNotRecordedText <- function(recorded = NULL) {
    paste0("This session does not record how significance is decided in a differential analysis. The page shows ",
        daSignificanceLabel(NULL), "; check it before you press Run.",
        if (length(recorded$da_significance_method)) sprintf(" This project's earlier analysis record names %s.",
            daSignificanceLabel(recorded$da_significance_method)))
}

#' The line for a session that records no limits (draft wording).
#' @noRd
omicsDaLimitsNotRecordedText <- function(shown, recorded = NULL, lfcName = "fold-change cutoff", formula = NULL) {
    box <- if (length(formula$shown) == 1L && nzchar(formula$shown)) sprintf("formula %s, ", formula$shown) else ""
    named <- if (!is.null(formula) && length(recorded$formula) == 1L) sprintf("formula %s, ", recorded$formula) else ""
    paste0(sprintf("This session does not record %sthe FDR threshold or the %s of a differential analysis.",
        if (is.null(formula)) "" else "the model formula, ", lfcName),
        sprintf(" The page shows %sFDR threshold %s and %s %s; check them before you press Run.", box,
            format(shown$da_q_val_thresh), lfcName, format(shown$treat_lfc_cutoff)),
        if (length(recorded)) sprintf(" This project's earlier analysis record names %sFDR threshold %s and %s %s.",
            named, format(recorded$da_q_val_thresh), lfcName, format(recorded$treat_lfc_cutoff)))
}

#' What an archive's own steps record of the differential analysis and the enrichment, for a session file saved without
#' the tabs' settings: study_parameters.txt then states the steps that were run, and nothing else.
#' @noRd
protSessionRecordedStepSettings <- function(manager) {
    out <- list()
    snapshot <- manager$.context$snapshot
    tryCatch({
        if (!is.null(snapshot$da_results)) {
            parameters <- resolveDIAStateValue(manager$.context, snapshot$da_results)$parameters
            out$da_ui_params <- Filter(length, list(q_value_threshold = parameters$qvalue,
                log_fold_change_cutoff = parameters$lfc, formula_string = parameters$formula,
                treat_enabled = if (length(parameters$lfc)) parameters$lfc > 0,
                significance_method = parameters$significance_method))
        }
        steps <- Filter(function(step) identical(step$operation, "enrichment"), buildWorkflowAnalysisRecord(manager)$steps)
        if (length(steps)) {
            parameters <- steps[[length(steps)]]$parameters
            value <- function(name) {
                hit <- Filter(function(parameter) identical(parameter$name, name), parameters)
                if (length(hit)) decodeWorkflowRecordValue(hit[[1L]]$value)
            }
            out$enrichment_ui_params <- Filter(length, list(up_log2fc_cutoff = value("up_cutoff"),
                down_log2fc_cutoff = value("down_cutoff"), q_value_cutoff = value("q_cutoff"),
                organism_selected = value("taxon_id")))
            if (length(value("organism_filter_enabled"))) out$enrichment_organism_filter <-
                Filter(length, list(enabled = value("organism_filter_enabled"), target_taxon_id = value("organism_filter_taxon")))
        }
    }, error = function(error) logger::log_warn(logger::skip_formatter(paste("The session's recorded step settings could not be read:",
        conditionMessage(error)))))
    out
}
