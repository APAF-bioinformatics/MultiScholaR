# What a saved proteomics session is checked against before it is opened beside a project's files.

#' Files a differential analysis or its records write again. A newer one in the project does not stop a session from
#' opening: the project's file is kept. The data, the quality control settings and the design are still compared.
#' @noRd
diaNativeAnalysisOutput <- function(destination) {
    grepl(paste0("^da/|^publication_graphs/(Volcano_Plots|NumSigDaMolecules|Heatmap)/|",
        "^source/(study_parameters[.]txt|analysis_record[.]json)$"), destination)
}

#' The project's design files must still describe the session's design: every sample of the session with the same
#' group, factors, batch and replicate numbers, and the same comparisons. Projects without these files are not judged.
#' @param view The session's values (`design_matrix`, `contrasts_tbl`).
#' @param sourceDir The project's source directory.
#' @return TRUE invisibly; a `saved_entity_conflict` otherwise.
#' @noRd
assertDIASessionDesignCurrent <- function(view, sourceDir) {
    if (length(sourceDir) != 1L) return(invisible(TRUE))
    changed <- function(what) {
        cli::cli_abort(paste("The", what, "in this project changed after the session was saved, so the session was not",
            "opened. Export the session again from the Normalization tab."), class = "saved_entity_conflict")
    }
    designFile <- file.path(sourceDir, "design_matrix.tab")
    if (file.exists(designFile) && is.data.frame(view$design_matrix)) {
        project <- as.data.frame(readOmicsDesignTable(designFile, labels = TRUE))
        saved <- as.data.frame(view$design_matrix)
        columns <- intersect(c("Run", "group", "factor1", "factor2", "factor3", "batch", "replicates"),
            intersect(names(saved), names(project)))
        if (all(c("Run", "group") %in% columns)) {
            text <- function(table) {
                table <- as.data.frame(lapply(table[columns], omicsDesignCanonicalText), stringsAsFactors = FALSE)
                table[order(table$Run), , drop = FALSE]
            }
            here <- text(project[project$Run %in% saved$Run, , drop = FALSE])
            there <- text(saved)
            rownames(here) <- rownames(there) <- NULL
            if (!identical(here, there)) changed("design")
        }
    }
    contrastFile <- file.path(sourceDir, "contrast_strings.tab")
    contrasts <- view$contrasts_tbl$contrasts
    if (file.exists(contrastFile) && length(contrasts)) {
        normal <- function(x) sort(unique(gsub("(^|-)group", "\\1", gsub("\\s", "", x[nzchar(trimws(x))]))))
        if (!identical(normal(readLines(contrastFile, warn = FALSE)), normal(as.character(contrasts)))) {
            changed("list of comparisons")
        }
    }
    invisible(TRUE)
}
