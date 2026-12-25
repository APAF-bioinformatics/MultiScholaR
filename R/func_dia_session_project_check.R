# What a saved proteomics session is checked against before it is opened beside a project's files.

#' Files a differential analysis or its records write again. A newer one in the project does not stop a session from
#' opening: the project's file is kept. The data, the quality control settings and the design are still compared.
#' @noRd
diaNativeAnalysisOutput <- function(destination) {
    grepl(paste0("^da/|^publication_graphs/(Volcano_Plots|NumSigDaMolecules|Heatmap)/|",
        "^source/(study_parameters[.]txt|analysis_record[.]json)$"), destination)
}

#' The analysis results among those files: the ones a loaded session's results must still agree with.
#' @noRd
diaNativeResultOutput <- function(destination) {
    grepl("^da/|^publication_graphs/(Volcano_Plots|NumSigDaMolecules)/", destination)
}

#' TRUE when the project holds a result file that is not the one archived with the session.
#' @noRd
diaNativeResultsDiffer <- function(imported, paths) {
    roots <- diaNativeGuiRoots(paths)
    for (dependency in imported$dependencies) {
        if (!diaNativeResultOutput(dependency$destination)) next
        parts <- strsplit(dependency$destination, "/", fixed = TRUE)[[1L]]
        if (!parts[[1L]] %in% names(roots)) next
        target <- file.path(roots[[parts[[1L]]]], paste(parts[-1L], collapse = "/"))
        if (file.exists(target) && !identical(describeDIANativeFile(target), describeDIANativeFile(dependency$path))) {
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

#' The project's design and data must still be the ones the session was saved with: every design column, the data table
#' and the comparisons. A session that recorded no digest of them (an earlier version's) is compared by content: every
#' design column over its own samples, its data table and its comparisons.
#' @param view The session's values (`design_matrix`, `contrasts_tbl`, `project_inputs`).
#' @param sourceDir The project's source directory.
#' @param data The session's data table (a table or its saved reference), or NULL.
#' @param manager The session owner that holds `data`.
#' @return TRUE invisibly; a `saved_entity_conflict` otherwise.
#' @noRd
assertDIASessionDesignCurrent <- function(view, sourceDir, data = NULL, manager = NULL) {
    if (length(sourceDir) != 1L) return(invisible(TRUE))
    designFile <- file.path(sourceDir, "design_matrix.tab")
    project <- if (file.exists(designFile)) as.data.frame(readOmicsDesignTable(designFile, labels = TRUE))
    saved <- if (is.data.frame(view$design_matrix)) as.data.frame(view$design_matrix)
    samples <- !is.null(project) && !is.null(saved) && "Run" %in% names(project) && "Run" %in% names(saved)
    if (samples && !any(saved$Run %in% project$Run)) {
        cli::cli_abort(paste("This session belongs to another project (none of its samples is in this project's",
            "design), so it was not opened."), class = "saved_entity_conflict")
    }
    recorded <- view$project_inputs
    changed <- character()
    if (!is.null(recorded)) {
        current <- diaProjectInputFingerprint(sourceDir)
        differs <- function(name) !is.null(recorded[[name]]) && !is.null(current[[name]]) &&
            !identical(recorded[[name]], current[[name]])
        changed <- c(if (differs("design")) "design", if (differs("data")) "data table",
            if (differs("contrasts")) "list of comparisons")
    } else {
        if (samples) {
            columns <- union(names(saved), names(project))
            columns <- columns[!grepl("^W[0-9]+$|^tech_rep_group$", columns)]
            text <- function(table) {
                table <- table[match(saved$Run, table$Run), , drop = FALSE]
                values <- lapply(stats::setNames(nm = columns), function(column) if (column %in% names(table))
                    omicsDesignCanonicalText(table[[column]]) else rep(NA_character_, nrow(table)))
                # a column with no value on one side is not there
                values[!vapply(values, function(value) all(is.na(value)), logical(1))]
            }
            if (!all(saved$Run %in% project$Run) || !identical(text(project), text(saved))) changed <- "design"
        }
        dataFile <- file.path(sourceDir, "data_cln.tab")
        if (!is.null(data) && file.exists(dataFile) && !omicsDesignSameData(utils::read.delim(dataFile,
                check.names = FALSE), data, manager)) {
            changed <- c(changed, "data table")
        }
        contrastFile <- file.path(sourceDir, "contrast_strings.tab")
        contrasts <- view$contrasts_tbl$contrasts
        if (file.exists(contrastFile) && length(contrasts) && !identical(diaNativeComparisons(readLines(contrastFile,
                warn = FALSE)), diaNativeComparisons(contrasts))) {
            changed <- c(changed, "list of comparisons")
        }
    }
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
diaSessionResultsNotShownText <- function() {
    paste("The session opened without differential analysis results: the project's analysis is not the one saved in the",
        "session (it was run after the session was saved, or its formula, comparisons or thresholds differ).",
        "Run the differential analysis",
        "again, then press 'Save Workflow Arguments', before copying the results or generating the report.")
}
