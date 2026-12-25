# What a saved proteomics session is checked against before it is opened beside a project's files.

#' Files a differential analysis or its records write again. A newer one in the project does not stop a session from
#' opening: the project's file is kept. The data, the quality control settings and the design are still compared.
#' @noRd
diaNativeAnalysisOutput <- function(destination) {
    grepl(paste0("^da/|^publication_graphs/(Volcano_Plots|NumSigDaMolecules|Heatmap)/|",
        "^source/(study_parameters[.]txt|analysis_record[.]json)$"), destination)
}

#' The result tables among those files: the ones a loaded session's results must still agree with. Figures and
#' workbooks hold the time they were made, so a repeated run that changes nothing would not match them.
#' @noRd
diaNativeResultOutput <- function(destination) {
    grepl("^(da|publication_graphs/NumSigDaMolecules)/.*[.](tsv|tab|csv)$", destination)
}

#' TRUE when a result table of the project does not hold what the one archived with the session holds.
#' @noRd
diaNativeResultsDiffer <- function(imported, paths) {
    roots <- diaNativeGuiRoots(paths)
    for (dependency in imported$dependencies) {
        if (!diaNativeResultOutput(dependency$destination)) next
        parts <- strsplit(dependency$destination, "/", fixed = TRUE)[[1L]]
        if (!parts[[1L]] %in% names(roots)) next
        target <- file.path(roots[[parts[[1L]]]], paste(parts[-1L], collapse = "/"))
        if (file.exists(target) &&
                !identical(readLines(target, warn = FALSE), readLines(dependency$path, warn = FALSE))) {
            return(TRUE)
        }
    }
    FALSE
}

#' A list of comparisons in the form two are compared in.
#' @noRd
diaNativeComparisons <- function(x) {
    x <- as.character(x)
    sort(unique(gsub("(^|-)group", "\\1", gsub("\\s", "", x[!is.na(x) & nzchar(trimws(x))]))))
}

#' What the project's design folder holds now: a digest of the design table as the app reads it (every column), of the
#' list of comparisons and of the data table. An export records it; a load compares it. NULL where there is no file.
#' @param sourceDir The project's source directory.
#' @return `list(design, contrasts, data, project)`.
#' @noRd
diaProjectInputFingerprint <- function(sourceDir) {
    path <- function(name) {
        file <- file.path(sourceDir, name)
        if (file.exists(file)) file
    }
    design <- path("design_matrix.tab")
    contrasts <- path("contrast_strings.tab")
    data <- path("data_cln.tab")
    list(design = if (!is.null(design)) digest::digest(omicsDesignCanonicalTable(readOmicsDesignTable(design,
            labels = TRUE)), algo = "sha256"),
        contrasts = if (!is.null(contrasts)) digest::digest(diaNativeComparisons(readLines(contrasts, warn = FALSE)),
            algo = "sha256"),
        data = if (!is.null(data)) digest::digest(file = data, algo = "sha256"),
        project = normalizePath(sourceDir, winslash = "/", mustWork = FALSE))
}

#' What to do after a session was refused.
#' @noRd
diaNativeRefusalAdvice <- function() {
    paste("To work in this project: if the Design page is empty, import the project's design folder there (Import",
        "Existing Design). Then run Quality Control and the normalisation again, and export the session again from the",
        "Normalization tab.")
}

#' A project's text table with every value as written, its text in UTF-8.
#' @noRd
diaNativeTextTable <- function(path) {
    table <- utils::read.delim(path, check.names = FALSE, colClasses = "character", quote = "", comment.char = "",
        na.strings = c("", "NA"), encoding = "UTF-8")
    names(table) <- enc2utf8(names(table))
    table[] <- lapply(table, enc2utf8)
    table
}

#' A sentence about a session exported later in this project, or "" when none is known.
#' @param sourceDir The project's source directory.
#' @param exported When the refused session was exported.
#' @noRd
diaNativeLaterSessionText <- function(sourceDir, exported) {
    if (length(exported) != 1L || length(sourceDir) != 1L) return("")
    pattern <- "^filtered_session(_data)?_([0-9]{8}_[0-9]{6}).*[.](msdia[.]tar|rds)$"
    files <- list.files(sourceDir, pattern = pattern)
    times <- as.POSIXct(sub(pattern, "\\2", files), format = "%Y%m%d_%H%M%S")
    later <- !is.na(times) & times > as.POSIXct(exported) + 60
    if (!any(later)) return("")
    sprintf("A later session of this project exists (%s): it may be the one to load. ",
        files[later][[which.max(times[later])]])
}

#' The project must still be the one the session was saved with. A session that recorded a digest of the project's
#' design, data table and comparisons opens only beside the same ones. A session of an earlier version recorded none: it
#' opens unless none of its samples is in this project (`alignDIAEarlierSessionDesign` then deals with a design that
#' differs); the data table is not read.
#' @param view The session's values (`design_matrix`, `project_inputs`).
#' @param sourceDir The project's source directory.
#' @return TRUE invisibly; a `saved_entity_conflict` otherwise.
#' @noRd
assertDIASessionDesignCurrent <- function(view, sourceDir) {
    if (length(sourceDir) != 1L) return(invisible(TRUE))
    designFile <- file.path(sourceDir, "design_matrix.tab")
    project <- if (file.exists(designFile)) diaNativeTextTable(designFile)
    saved <- if (is.data.frame(view$design_matrix)) as.data.frame(view$design_matrix)
    if ("Run" %in% names(project) && "Run" %in% names(saved) &&
            !any(enc2utf8(as.character(saved$Run)) %in% project$Run)) {
        cli::cli_abort(paste("This session belongs to another project (none of its samples is in this project's",
            "design), so it was not opened."), class = "saved_entity_conflict")
    }
    recorded <- view$project_inputs
    if (is.null(recorded)) return(invisible(TRUE))
    current <- diaProjectInputFingerprint(sourceDir)
    differs <- function(name) !is.null(recorded[[name]]) && !is.null(current[[name]]) &&
        !identical(recorded[[name]], current[[name]])
    changed <- c(if (differs("design")) "design", if (differs("data")) "data table",
        if (differs("contrasts")) "list of comparisons")
    if (length(changed)) {
        elsewhere <- !is.null(recorded$project) &&
            !identical(recorded$project, normalizePath(sourceDir, winslash = "/", mustWork = FALSE))
        cli::cli_abort(paste0("The ", paste(changed, collapse = " and the "), " in this project ",
            if (elsewhere) "differs from the one the session was saved with (in another project folder)" else
                "changed after the session was saved", ", so the session was not opened. ", diaNativeRefusalAdvice()),
            class = "saved_entity_conflict")
    }
    invisible(TRUE)
}

#' A session of an earlier version opens with its own design. What is copied and reported reads the project's design and
#' comparison files, so where those differ from the session's they are replaced by the session's, the earlier files
#' kept in the project folder.
#' @param view The session's values (`design_matrix`, `contrasts_tbl`).
#' @param sourceDir The project's source directory.
#' @return The sentences to show (none for a session with a record).
#' @noRd
alignDIAEarlierSessionDesign <- function(view, sourceDir) {
    if (!is.null(view$project_inputs) || length(sourceDir) != 1L || !dir.exists(sourceDir)) return(character())
    notices <- paste("This session was saved by an earlier version of MultiScholaR, so the app cannot tell whether the",
        "data file in the project has been replaced since. If it has, start a new project.")
    if (!is.data.frame(view$design_matrix)) return(notices)
    saved <- as.data.frame(view$design_matrix)
    designFile <- file.path(sourceDir, "design_matrix.tab")
    contrastFile <- file.path(sourceDir, "contrast_strings.tab")
    project <- if (file.exists(designFile)) diaNativeTextTable(designFile)
    named <- character()
    if (!is.null(project) && "Run" %in% names(project) && "Run" %in% names(saved)) {
        runs <- enc2utf8(as.character(saved$Run))
        groups <- function(table, run) enc2utf8(as.character(table$group))[match(run, enc2utf8(as.character(table$Run)))]
        if (!setequal(runs, project$Run)) named <- "sample names"
        both <- intersect(runs, project$Run)
        if ("group" %in% names(saved) && "group" %in% names(project) &&
                !identical(groups(saved, both), groups(project, both))) {
            named <- c(named, "groups")
        }
    }
    written <- withr::local_tempfile(fileext = ".tab")
    utils::write.table(saved, file = written, sep = "\t", row.names = FALSE, quote = FALSE)
    canonical <- function(table) omicsDesignCanonicalTable(table[, setdiff(names(table), "tech_rep_group"),
        drop = FALSE])
    designDiffers <- is.null(project) || !identical(canonical(diaNativeTextTable(written)), canonical(project))
    contrasts <- as.character(view$contrasts_tbl$contrasts)
    contrastsDiffer <- length(contrasts) && (!file.exists(contrastFile) || !identical(
        diaNativeComparisons(readLines(contrastFile, warn = FALSE)), diaNativeComparisons(contrasts)))
    if (!designDiffers && !contrastsDiffer) return(notices)
    replaced <- c(if (designDiffers) designFile, if (contrastsDiffer) contrastFile)
    replaced <- replaced[file.exists(replaced)]
    kept <- NULL
    cannot <- function(reason) {
        cli::cli_abort(paste("The design in the project folder differs from the session's and could not be replaced by",
            "it, so the session was not opened. {reason}"), class = "saved_entity_conflict")
    }
    if (length(replaced)) {
        kept <- file.path(sourceDir, paste0("earlier_design_", format(Sys.time(), "%Y%m%d-%H%M%S")))
        kept <- make.unique(c(list.files(sourceDir, full.names = TRUE), kept), sep = "-")
        kept <- kept[[length(kept)]]
        if (!dir.create(kept) || !all(file.copy(replaced, kept))) {
            unlink(kept, recursive = TRUE)
            cannot(paste("The project folder could not be written: allow writing to it and free some disk space, then",
                "try again. The design files were left as they were."))
        }
    }
    # both files are replaced, or neither
    others <- setdiff(omicsDesignSetNames(sourceDir), c(if (designDiffers) "design_matrix.tab",
        if (contrastsDiffer) "contrast_strings.tab"))
    others <- c(others, if (file.exists(file.path(sourceDir, "config.ini"))) "config.ini")
    tryCatch(replaceOmicsDesignSet(sourceDir, function(folder) {
        if (designDiffers && !file.copy(written, file.path(folder, "design_matrix.tab"))) {
            stop("The design file could not be written; the earlier design files were left as they were.")
        }
        if (contrastsDiffer) writeOmicsDesignContrastsFile(folder, view$contrasts_tbl)
    }, keep = others), error = function(error) {
        if (!is.null(kept)) unlink(kept, recursive = TRUE)
        cannot(conditionMessage(error))
    })
    keptText <- if (!is.null(kept)) sprintf(" The files that were there are kept in its folder '%s'.", basename(kept)) else
        ""
    what <- if (length(named)) paste("differs from the session's design in its", paste(named, collapse = " and ")) else
        "or comparisons differ from the session's"
    newer <- if ("sample names" %in% named) " The project's data file still holds the newer sample names." else ""
    c(notices, paste0("The project's design file ", what, ". The session's design is in use and was written to the",
        " project folder.", newer, keptText, " You can save the design again on the Design page."))
}

#' The analysis step a project file of a session belongs to.
#' @noRd
diaNativeConflictStep <- function(destination) {
    step <- rep("normalisation", length(destination))
    step[grepl("filtering_qc|^protein_qc/|^peptide_qc/|qc_params|accession_cleanup", destination)] <- "Quality Control"
    step[grepl("uniprot_dat_cln|fasta_metadata|aa_seq_tbl|mixed_species", destination)] <- "protein annotation"
    step[grepl("config[.]ini$", destination)] <- "analysis settings (config.ini)"
    unique(step)
}

#' TRUE when two saved annotation tables differ only in when the lookup was made.
#' @noRd
diaNativeSameAnnotation <- function(archived, target) {
    if (!basename(target) %in% c("uniprot_dat_cln.RDS", "fasta_metadata.RDS", "aa_seq_tbl_final.RDS")) return(FALSE)
    read <- function(file) {
        value <- readRDS(file)
        attr(value, "processing_timestamp") <- NULL
        if (is.list(value) && !is.data.frame(value)) value$processing_timestamp <- NULL
        value
    }
    isTRUE(tryCatch(identical(read(archived), read(target)), error = function(e) FALSE))
}

#' Whether the results a session holds were fitted with what the page will show: the model formula, the comparisons and
#' the thresholds.
#' @param results The session's result manifest.
#' @param session_data The session's values.
#' @param formula The formula the box takes, or NULL while the user has still to choose one.
#' @noRd
diaSessionResultsBelong <- function(results, session_data, formula) {
    parameters <- results$parameters
    squeeze <- function(x) gsub("\\s", "", x %||% "")
    if (is.null(formula) || !identical(squeeze(formula), squeeze(parameters$formula))) return(FALSE)
    contrasts <- session_data$contrasts_tbl$contrasts
    if (length(contrasts) && !identical(diaNativeComparisons(results$contrasts$contrasts),
            diaNativeComparisons(contrasts))) {
        return(FALSE)
    }
    ui <- session_data$da_ui_params
    agrees <- function(a, b) is.null(a) || is.null(b) || isTRUE(all.equal(as.numeric(a), as.numeric(b)))
    agrees(ui$q_value_threshold, parameters$qvalue) && agrees(ui$log_fold_change_cutoff, parameters$lfc)
}

#' Take the differential analysis out of an opened session's state: its results are not presented, saved or exported.
#' @noRd
dropDIAStoredDaResults <- function(manager) {
    context <- manager$.context
    snapshot <- context$snapshot
    if (is.null(snapshot$da_results)) return(invisible(FALSE))
    snapshot$da_results <- NULL
    snapshot$enrichment_results <- NULL
    publishDIAStateHead(context, snapshot)
    invisible(TRUE)
}

#' The notice of a session opened without its results.
#' @noRd
diaSessionResultsNotShownText <- function(earlier = FALSE) {
    paste("The session opened without differential analysis results: the project's analysis is not the one saved in the",
        "session (it was run after the session was saved, or its formula, comparisons or thresholds differ).",
        if (isTRUE(earlier)) paste("This session was saved by an earlier version, so running the analysis alone does",
            "not update it. To end this: run Quality Control and the normalisation again, export a new session from the",
            "Normalization tab, run the differential analysis, then press 'Save Workflow Arguments'.") else
            paste("Run the differential analysis",
                "again, then press 'Save Workflow Arguments', before copying the results or generating the report."))
}
