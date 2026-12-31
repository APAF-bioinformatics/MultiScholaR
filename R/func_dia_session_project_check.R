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

#' The digest of a list of comparisons as an export records it; NULL for none.
#' @noRd
diaComparisonsDigest <- function(x) {
    compared <- diaNativeComparisons(x)
    if (length(compared)) digest::digest(compared, algo = "sha256")
}

#' The record of comparisons a session file takes when it is remade: that of the project's own file, which a later load
#' compares with (an imported list may name more than the window holds, a pooled group for one). Where the last save
#' could not write the files, the window's list, so that the load refuses rather than pass over the difference.
#' @param context The session owner's context (`design_files_behind`).
#' @param comparisons The window's comparisons.
#' @noRd
diaRecordedComparisons <- function(context, comparisons, sourceDir) {
    if (isTRUE(context$design_files_behind)) return(diaComparisonsDigest(comparisons))
    diaProjectInputFingerprint(sourceDir)$contrasts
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
        contrasts = if (!is.null(contrasts)) diaComparisonsDigest(readLines(contrasts, warn = FALSE)),
        data = if (!is.null(data)) digest::digest(file = data, algo = "sha256"),
        project = normalizePath(sourceDir, winslash = "/", mustWork = FALSE))
}

#' What to do after a session was refused.
#' @noRd
diaNativeRefusalAdvice <- function() {
    paste("To work in this project: if the Design page is empty, import the project's design folder there (Import",
        "Existing Design). Then run Quality Control and the normalisation again, and export the session again from the",
        "Normalisation tab.")
}

#' What to do after a session was refused only for its list of comparisons.
#' @param openHere The window that exported is still open. @param none No comparison is saved in the project.
#' @noRd
diaComparisonsRefusalAdvice <- function(openHere, none) {
    if (openHere) return(paste("Nothing was changed.", if (none)
        protDaNoComparisonText() else
        "The analysis can go on with the comparisons on the Design page."))
    paste("To open it, make a new, empty project and load this session there: on the Differential abundance tab,",
        "choose this session file and press 'Load Filtered Session'. It opens there with the comparisons it was saved",
        "with, so choose any later ones again on that project's Design page. The session files are in this project's",
        "folder scripts/proteomics; their names begin with 'filtered_session'. After changing comparisons, export the",
        "session again on the Normalisation tab before closing.")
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
#' opens beside a project that holds its own design, or none (`diaNativeDesignDifference`); the data table is not read.
#' @param view The session's values (`design_matrix`, `project_inputs`).
#' @param sourceDir The project's source directory.
#' @return TRUE invisibly; a `saved_entity_conflict` otherwise.
#' @noRd
assertDIASessionDesignCurrent <- function(view, sourceDir, openHere = FALSE) {
    if (length(sourceDir) != 1L) return(invisible(TRUE))
    designFile <- file.path(sourceDir, "design_matrix.tab")
    project <- if (file.exists(designFile)) diaNativeTextTable(designFile)
    saved <- if (is.data.frame(view$design_matrix)) as.data.frame(view$design_matrix)
    if (is.null(view$project_inputs)) {
        # an earlier version's session says nothing about the project's data file, which belongs to the project's design:
        # beside another design the session is not opened, and nothing is written
        different <- diaNativeDesignDifference(view, sourceDir)
        if (length(different)) {
            cli::cli_abort(paste0("The design in this project differs from the session's design in its ",
                paste(different, collapse = " and "), ", so the session was not opened and nothing in this project was ",
                "changed. To open it, make a new, empty project and load this session there: on the Differential ",
                "Analysis tab, choose this session file and press 'Load Filtered Session'. The session files are in ",
                "this project's folder scripts/proteomics; their names begin with 'filtered_session'."),
                class = "saved_entity_conflict")
        }
        return(invisible(TRUE))
    }
    if ("Run" %in% names(project) && "Run" %in% names(saved) &&
            !any(enc2utf8(as.character(saved$Run)) %in% project$Run)) {
        cli::cli_abort(paste("This session belongs to another project (none of its samples is in this project's",
            "design), so it was not opened."), class = "saved_entity_conflict")
    }
    recorded <- view$project_inputs
    current <- diaProjectInputFingerprint(sourceDir)
    differs <- function(name) !is.null(recorded[[name]]) && !is.null(current[[name]]) &&
        !identical(recorded[[name]], current[[name]])
    # A project that holds the session's own design or comparisons does not differ from it, however the file was
    # written (a session loaded into a project without these files writes them itself).
    changed <- c(if (differs("design") && !diaNativeHoldsSessionDesign(view, sourceDir)) "design",
        if (differs("data")) "data table",
        if (differs("contrasts") && !diaNativeHoldsSessionComparisons(view, sourceDir) ||
            # saved without comparisons, and the project has some since
            is.null(recorded$contrasts) && !length(view$contrasts_tbl$contrasts) &&
                diaProjectHoldsComparisons(sourceDir) ||
            # every comparison removed since, in the window that exported or in the project the session was saved in;
            # without a saved design (an emptied or another project) the missing file is written
            !is.null(recorded$contrasts) && is.null(current$contrasts) && (openHere || !is.null(current$design) &&
                identical(recorded$project, normalizePath(sourceDir, winslash = "/", mustWork = FALSE))))
            "list of comparisons")
    if (length(changed)) {
        elsewhere <- !is.null(recorded$project) &&
            !identical(recorded$project, normalizePath(sourceDir, winslash = "/", mustWork = FALSE))
        cli::cli_abort(paste0("The ", paste(changed, collapse = " and the "), " in this project ",
            if (elsewhere) "differs from the one the session was saved with (in another project folder)" else
                "changed after the session was saved", ", so the session was not opened. ",
            if (identical(changed, "list of comparisons")) diaComparisonsRefusalAdvice(openHere,
                !diaProjectHoldsComparisons(sourceDir)) else diaNativeRefusalAdvice()),
            class = "saved_entity_conflict")
    }
    invisible(TRUE)
}

#' In plain words, where the project's design differs from the session's; none without a design file, or when only the
#' writing differs (encoding, quotes, the technical-replicate key, the order of rows and columns).
#' @return Words such as "sample names", "groups", "column 'batch'", or `character()`.
#' @noRd
diaNativeDesignDifference <- function(view, sourceDir) {
    file <- file.path(sourceDir, "design_matrix.tab")
    if (!is.data.frame(view$design_matrix) || !file.exists(file) || diaNativeHoldsSessionDesign(view, sourceDir)) {
        return(character())
    }
    designs <- diaNativeComparedDesigns(view, file)
    saved <- designs$saved
    project <- designs$project
    different <- character()
    rows <- NULL
    if ("Run" %in% names(saved) && "Run" %in% names(project)) {
        if (!setequal(saved$Run, project$Run)) different <- "sample names"
        both <- intersect(saved$Run, project$Run)
        rows <- list(saved = match(both, saved$Run), project = match(both, project$Run))
    }
    columns <- setdiff(union(names(saved), names(project)), c("Run", "tech_rep_group"))
    changed <- Filter(function(column) {
        is.null(saved[[column]]) || is.null(project[[column]]) ||
            !is.null(rows) && !identical(saved[[column]][rows$saved], project[[column]][rows$project])
    }, columns)
    others <- setdiff(changed, "group")
    different <- c(different, if ("group" %in% changed) "groups", if (length(others)) {
        paste(if (length(others) > 1L) "columns" else "column", paste0("'", others, "'", collapse = ", "))
    })
    if (length(different)) different else "rows"
}

#' The session's design as the builder writes it to `design_matrix.tab`, in `file`.
#' @noRd
diaNativeWriteSessionDesign <- function(view, file) {
    utils::write.table(as.data.frame(view$design_matrix), file = file, sep = "\t", row.names = FALSE, quote = FALSE)
}

#' A design file in the form it is compared with the session's: without the replicate key the save computes.
#' @noRd
diaNativeCanonicalDesignFile <- function(path) {
    table <- diaNativeTextTable(path)
    bare <- function(x) trimws(sub('^"(.*)"$', "\\1", trimws(x)))
    names(table) <- bare(names(table))
    table[] <- lapply(table, bare)
    omicsDesignCanonicalTable(table[, setdiff(names(table), "tech_rep_group"), drop = FALSE])
}

#' TRUE when the project's design file holds the session's own design.
#' @noRd
diaNativeHoldsSessionDesign <- function(view, sourceDir) {
    file <- file.path(sourceDir, "design_matrix.tab")
    if (!is.data.frame(view$design_matrix) || !file.exists(file)) return(FALSE)
    designs <- diaNativeComparedDesigns(view, file)
    identical(designs$saved, designs$project)
}

#' The session's design and the project's file in the form they are compared in: as text. A session without a record is
#' of an earlier version, and v0.9.2 guessed the column types when it imported a design folder, so its session can hold
#' 1, 1e+05 or FALSE where the file says 1.0, 100000 or F: for it, a column of the file that gives the session's values
#' when read that way holds them. Sample and group names are compared as written ("01" and "1" are two names). A session
#' with a record holds factor and batch labels as text, where "1" and "1.0" are two labels.
#' @return `list(saved, project)`.
#' @noRd
diaNativeComparedDesigns <- function(view, file) {
    written <- withr::local_tempfile(fileext = ".tab")
    diaNativeWriteSessionDesign(view, written)
    saved <- diaNativeCanonicalDesignFile(written)
    project <- diaNativeCanonicalDesignFile(file)
    if (!is.null(view$project_inputs)) return(list(saved = saved, project = project))
    # as v0.9.2 read a design file, written out as the session's design is
    guessed <- withr::local_tempfile(fileext = ".tab")
    read <- tryCatch({
        types <- vroom::cols(Run = vroom::col_character(), .default = vroom::col_guess())
        table <- suppressWarnings(suppressMessages(vroom::vroom(file, col_types = types, altrep = FALSE)))
        diaNativeWriteSessionDesign(list(design_matrix = table), guessed)
        diaNativeCanonicalDesignFile(guessed)
    }, error = function(e) NULL)
    if (!"Run" %in% names(saved) || !"Run" %in% names(project) || nrow(read) %||% -1L != nrow(project)) {
        return(list(saved = saved, project = project))
    }
    both <- intersect(saved$Run, project$Run)
    rows <- match(both, project$Run)
    for (column in setdiff(intersect(names(saved), intersect(names(project), names(read))), c("Run", "group"))) {
        values <- saved[[column]][match(both, saved$Run)]
        # the two readings of the file are in the same order of rows
        if (identical(read[[column]][rows], values)) project[[column]][rows] <- values
    }
    list(saved = saved, project = project)
}

#' TRUE when the project's list of comparisons is the session's.
#' @noRd
diaNativeHoldsSessionComparisons <- function(view, sourceDir) {
    file <- file.path(sourceDir, "contrast_strings.tab")
    contrasts <- as.character(view$contrasts_tbl$contrasts)
    length(contrasts) && file.exists(file) &&
        identical(diaNativeComparisons(readLines(file, warn = FALSE)), diaNativeComparisons(contrasts))
}

#' TRUE when the project's list of comparisons names at least one.
#' @noRd
diaProjectHoldsComparisons <- function(sourceDir) {
    file <- file.path(sourceDir, "contrast_strings.tab")
    file.exists(file) && length(diaNativeComparisons(readLines(file, warn = FALSE))) > 0L
}

#' Write the session's design and/or comparisons into the project: all of them, or none (`replaceOmicsDesignSet`; every
#' other file of the set stays where it is).
#' @noRd
diaNativeWriteSessionFiles <- function(view, sourceDir, design, contrasts) {
    others <- setdiff(omicsDesignSetNames(sourceDir), c(if (design) "design_matrix.tab",
        if (contrasts) "contrast_strings.tab"))
    others <- c(others, if (file.exists(file.path(sourceDir, "config.ini"))) "config.ini")
    replaceOmicsDesignSet(sourceDir, function(folder) {
        if (design) diaNativeWriteSessionDesign(view, file.path(folder, "design_matrix.tab"))
        if (contrasts) writeOmicsDesignContrastsFile(folder, view$contrasts_tbl)
    }, keep = others)
}

#' A project without a design or a list of comparisons (a session loaded into a new project) gets the session's own:
#' the report and the copied results read them. Nothing that is there is replaced.
#' @return The files written (character, possibly empty).
#' @noRd
addDIAMissingSessionDesign <- function(view, sourceDir) {
    if (length(sourceDir) != 1L || !dir.exists(sourceDir) || !is.data.frame(view$design_matrix)) return(character())
    files <- file.path(sourceDir, c("design_matrix.tab", "contrast_strings.tab"))
    design <- !file.exists(files[[1L]])
    contrasts <- !file.exists(files[[2L]]) && length(view$contrasts_tbl$contrasts) > 0L
    if (!design && !contrasts) return(character())
    tryCatch(diaNativeWriteSessionFiles(view, sourceDir, design, contrasts), error = function(error) {
        cli::cli_abort(paste("The session's design could not be written into the project folder, so the session was not",
            "opened. {conditionMessage(error)}"), class = "saved_entity_conflict")
    })
    files[c(design, contrasts)]
}

#' A session of an earlier version opens with its own comparisons: what is copied and reported reads the project's file,
#' so where that differs it is replaced by the session's, the earlier one kept in the project folder. The design is the
#' project's own or was written from the session (`assertDIASessionDesignCurrent`, `addDIAMissingSessionDesign`).
#' @param view The session's values (`contrasts_tbl`, `project_inputs`).
#' @param sourceDir The project's source directory.
#' @return The sentences to show (none for a session with a record).
#' @noRd
alignDIAEarlierSessionDesign <- function(view, sourceDir) {
    if (!is.null(view$project_inputs) || length(sourceDir) != 1L || !dir.exists(sourceDir)) return(character())
    notices <- paste("This session was saved by an earlier version of MultiScholaR, so the app cannot tell whether the",
        "data file in the project has been replaced since. If it has, start a new project.")
    contrastFile <- file.path(sourceDir, "contrast_strings.tab")
    none <- !length(view$contrasts_tbl$contrasts)
    if (!file.exists(contrastFile) || (if (none) !diaProjectHoldsComparisons(sourceDir) else
            diaNativeHoldsSessionComparisons(view, sourceDir))) {
        return(notices)
    }
    kept <- file.path(sourceDir, paste0("earlier_design_", format(Sys.time(), "%Y%m%d-%H%M%S")))
    kept <- make.unique(c(list.files(sourceDir, full.names = TRUE), kept), sep = "-")
    kept <- kept[[length(kept)]]
    cannot <- function(reason) {
        unlink(path.expand(as.character(kept)), recursive = TRUE, expand = FALSE)
        cli::cli_abort(paste("The comparisons in the project folder differ from the session's and could not be replaced",
            "by them, so the session was not opened. {reason}"), class = "saved_entity_conflict")
    }
    if (!dir.create(kept) || !file.copy(contrastFile, kept)) {
        cannot(paste("The project folder could not be written: allow writing to it and free some disk space, then",
            "try again. The list of comparisons was left as it was."))
    }
    tryCatch(diaNativeWriteSessionFiles(view, sourceDir, FALSE, TRUE), error = function(error) {
        cannot(conditionMessage(error))
    })
    now <- if (none) paste("The session has none.", protDaNoComparisonText()) else
        "The session's comparisons are in use and were written to the project folder."
    c(notices, sprintf(paste("The project's comparisons differ from the session's. %s The list that was there is kept",
        "in its folder '%s'. You can save the design again on the Design page."), now, basename(kept)))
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
diaSessionResultsBelong <- function(results, session_data, formula, design = session_data$design_matrix) {
    parameters <- results$parameters
    squeeze <- function(x) gsub("\\s", "", x %||% "")
    if (is.null(formula) || !identical(squeeze(formula), squeeze(parameters$formula))) return(FALSE)
    # a session without comparisons, made before 29 Dec 2026, compared every pair of its design's groups
    contrasts <- session_data$contrasts_tbl$contrasts
    if (!length(contrasts)) contrasts <- diaAllComparisons(design)
    if (length(contrasts) && !identical(diaNativeComparisons(results$contrasts$contrasts),
            diaNativeComparisons(contrasts))) {
        return(FALSE)
    }
    ui <- session_data$da_ui_params
    # Every version that writes results records the limits they were fitted with, so results without them are not
    # taken to agree. The session's own setting may be absent (a session saved again from a window that had loaded it):
    # the boxes then take the limits of the results.
    agrees <- function(set, fitted) !is.null(fitted) &&
        (is.null(set) || isTRUE(all.equal(as.numeric(set), as.numeric(fitted))))
    agrees(ui$q_value_threshold, parameters$qvalue) && agrees(ui$log_fold_change_cutoff, parameters$lfc)
}

#' Every pair of a design's groups, as the analysis compared them before 29 Dec 2026 when no comparison was saved; NULL
#' under two groups.
#' @noRd
diaAllComparisons <- function(design) {
    groups <- setdiff(unique(design$group), omicsExcludedGroups(design))
    if (length(groups) >= 2L) utils::combn(paste0("group", groups), 2L, function(x) paste0(x[1L], "-", x[2L]))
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
            "Normalisation tab, run the differential analysis, then press 'Save Workflow Arguments'.") else
            paste("Run the differential analysis",
                "again, then press 'Save Workflow Arguments', before copying the results or generating the report."))
}
