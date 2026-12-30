# Checks on a design folder that is about to be imported: which omic it was saved from, which columns were inferred
# when it records none, and plain words for a file that cannot be read.

#' The omic (or omics) a design folder with data was saved from, as the folder itself records it: `omic_type` in
#' `manifest.json`; else the id key of its `column_mapping.json` (lipidomics and transcriptomics share one); else
#' `data_cln.tab`, which only proteomics writes. NULL when the folder records none of these.
#' @noRd
omicsDesignFolderOmic <- function(path) {
    readRecord <- function(name) {
        file <- file.path(path, name)
        if (!file.exists(file)) return(NULL)
        tryCatch(jsonlite::read_json(file), error = function(e) NULL)
    }
    recorded <- readRecord("manifest.json")$omic_type
    if (omicsDesignScalarString(recorded)) return(recorded)
    if (!file.exists(file.path(path, "assay_manifest.txt"))) {
        return(if (file.exists(file.path(path, "data_cln.tab"))) "proteomics")
    }
    keys <- names(readRecord("column_mapping.json"))
    if ("metabolite_id_col" %in% keys) return("metabolomics")
    if ("lipid_id_col" %in% keys) return(c("lipidomics", "transcriptomics"))
    NULL
}

#' Whether a design folder with data belongs to the open project's omic. A folder with only a design file is not
#' checked: its design is applied to the open project's own data.
#' @return A list: `refusal` (NULL, or why the folder is not imported) and `note` (NULL, or what could not be checked).
#' @noRd
omicsDesignFolderOmicCheck <- function(path, omic) {
    if (!any(file.exists(file.path(path, c("assay_manifest.txt", "data_cln.tab"))))) return(list())
    found <- omicsDesignFolderOmic(path)
    if (is.null(found)) {
        return(list(note = sprintf(paste("This folder does not record which kind of data it was saved from (an older",
            "folder), so this could not be checked. Make sure it is a %s design."), omic)))
    }
    if (!omic %in% found) {
        return(list(refusal = sprintf(paste("This design folder was saved from %s data and this is a %s project, so",
            "it was not imported and nothing was changed. Open a %s project to import it."),
            paste(found, collapse = " or "), omic, paste(found, collapse = " or "))))
    }
    if (length(found) > 1L) {
        return(list(note = sprintf(paste("This folder does not record whether it was saved from %s data (an older",
            "folder), so this could not be checked. Make sure it is a %s design."),
            paste(found, collapse = " or "), omic)))
    }
    list()
}

#' The `omic_type` entry of a saved design's `manifest.json`; empty when the save does not name its omic.
#' @noRd
omicsDesignOmicEntry <- function(results) {
    if (is.null(results$omic_type)) list() else list(omic_type = results$omic_type)
}

#' The column mapping inferred for a folder without `column_mapping.json` must name the samples and an identifier
#' column that is not a sample. Returns the sentence that shows the user which columns were taken.
#' @noRd
checkInferredOmicsDesignMapping <- function(mapping, assayList, idKey) {
    idColumn <- mapping[[idKey]]
    samples <- mapping$sample_columns
    fail <- function(reason) {
        rlang::abort(paste("This folder has no column_mapping.json and", reason, "Nothing was changed. Save the",
            "design again in MultiScholaR and import that folder."), class = "omics_design_import_failed")
    }
    if (!length(samples)) fail(sprintf("no column of data_cln_%s.tab has the name of a sample in design_matrix.tab.",
        names(assayList)[[1L]]))
    if (is.null(idColumn) || idColumn %in% samples) fail(sprintf(
        "no column of data_cln_%s.tab could be recognised as the identifiers.", names(assayList)[[1L]]))
    annotation <- if (is.null(mapping$annotation_col)) "no annotation column" else
        sprintf("annotation from the column '%s'", mapping$annotation_col)
    sprintf(paste("This folder records no column choices, so they were taken from its tables: identifiers from the",
        "column '%s', %s, and %d sample columns. Check that these are right."), idColumn, annotation,
        length(samples))
}

#' Run `expr`, which reads the file at `path`. An error is logged as R raised it and re-raised in plain words.
#' @noRd
readOmicsDesignFile <- function(path, expr) {
    tryCatch(expr, error = function(e) {
        if (inherits(e, c("omics_design_refused", "omics_design_import_failed", "shiny.silent.error"))) stop(e)
        logger::log_error(gsub("[{}]", "", sprintf("Could not read %s: %s", path, conditionMessage(e))))
        rlang::abort(sprintf(paste("The file %s could not be read. Check that it is complete, or save the design again",
            "in MultiScholaR and import that folder."), basename(path)), class = "omics_design_import_failed",
            parent = NULL)
    })
}

#' The object of an imported design. An error is logged as R raised it and refused in plain words.
#' @noRd
buildImportedOmicsDesignObject <- function(build, label) {
    tryCatch(build(), error = function(e) {
        if (inherits(e, c("omics_design_refused", "shiny.silent.error"))) stop(e)
        logger::log_error(gsub("[{}]", "", sprintf("Building the %s data set: %s", label, conditionMessage(e))))
        omicsDesignRefuse(sprintf(paste("The %s design folder was not imported and nothing was changed: its design",
            "file and data tables do not fit together. Check that every sample in design_matrix.tab is a column of",
            "each data_cln_<assay>.tab listed in assay_manifest.txt, or save the design again in MultiScholaR and",
            "import that folder."), label))
    })
}

#' Say that a saved folder brought its data with it, when the folder is not the open project's own.
#' @param importPath The folder restored.
#' @param sourceDir The project's source folder.
#' @param notify `shiny::showNotification`'s contract.
#' @noRd
noteOmicsDesignOtherFolderData <- function(importPath, sourceDir, notify = shiny::showNotification) {
    if (omicsDesignOwnFolder(importPath, sourceDir)) return(invisible(NULL))
    # DRAFT wording for the owner.
    notify(sprintf(paste("The folder you imported holds a saved data table as well as a design, and it is not this",
        "project's own folder. The data in this project are now the data of that folder: %s"), importPath),
        type = "warning", duration = NULL, id = "design_folder_data")
    held <- shiny::getDefaultReactiveDomain()$userData
    if (is.environment(held)) held$design_folder_notice <- TRUE
    invisible(NULL)
}

#' Take down the notice of `noteOmicsDesignOtherFolderData`, if this session raised it: a loaded session has replaced
#' the data of that folder. Call it only once a load has succeeded.
#' @noRd
dropOmicsOtherFolderNotice <- function() {
    held <- shiny::getDefaultReactiveDomain()$userData
    if (is.environment(held) && isTRUE(held$design_folder_notice)) {
        shiny::removeNotification("design_folder_data")
        held$design_folder_notice <- FALSE
    }
    invisible(NULL)
}

#' Say under the folder box of "Import Existing Design" that no folder is chosen. Nothing else changes.
#' @param session The design module's.
#' @noRd
showOmicsDesignNoFolder <- function(session) {
    clearOmicsDesignNoFolder(session)
    # DRAFT wording for the owner.
    # Put above the line that shows the chosen folder, so that the window is unchanged until it is needed.
    shiny::insertUI(paste0("#", session$ns("import_dir_path")), "beforeBegin", immediate = TRUE, session = session,
        ui = shiny::div(id = session$ns("import_dir_problem"), class = "alert alert-danger", role = "alert",
            paste("No folder is chosen. Choose the folder that holds your design file, then press Import.")))
    invisible(NULL)
}

#' Take that line away again.
#' @noRd
clearOmicsDesignNoFolder <- function(session) {
    shiny::removeUI(paste0("#", session$ns("import_dir_problem")), multiple = TRUE, immediate = TRUE,
        session = session)
    invisible(NULL)
}
