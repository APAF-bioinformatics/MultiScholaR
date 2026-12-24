# ----------------------------------------------------------------------------
# What the reports say about the quality-control steps: read from the analysis record
# ----------------------------------------------------------------------------
# A report sentence that states an action of the analysis is printed only when the record holds the step. Without the
# step it says that the step was not applied, and without a record of the whole history it says that this is not
# recorded. All wording here is DRAFT for the owner.

#' The quality-control steps of the analysis record beside the report.
#' @param source_dir The report's source directory (holds `analysis_record.json`).
#' @return `list(complete, steps)`: `complete` is TRUE when the record's history starts at the import or design step,
#'   so that a missing step is a step that was not applied.
#' @noRd
reportStepFacts <- function(source_dir) {
    path <- if (is.null(source_dir)) "" else file.path(source_dir, "analysis_record.json")
    record <- if (nzchar(path) && file.exists(path)) {
        tryCatch(jsonlite::read_json(path, simplifyVector = FALSE), error = function(e) NULL, warning = function(w) NULL)
    }
    steps <- record$steps %||% list()
    states <- vapply(steps, function(step) as.character(step$state %||% ""), character(1))
    complete <- any(states %in% c("raw_data_s4", "protein_s4_initial") | grepl("(^|_)design_builder$",
        vapply(steps, function(step) as.character(step$operation %||% ""), character(1))))
    list(complete = complete, steps = steps, states = states)
}

#' One step: `applied` TRUE, FALSE (not in a complete history, or recorded as skipped) or NA (not recorded).
#' @noRd
reportStep <- function(facts, state) {
    at <- which(facts$states == state)
    if (!length(at)) return(list(applied = if (isTRUE(facts$complete)) FALSE else NA))
    at <- at[[length(at)]]
    step <- facts$steps[[at]]
    list(applied = !isTRUE(step$outcomes$skipped), step = step,
        previous = if (at > 1L) facts$steps[[at - 1L]])
}

#' A recorded parameter of a step, or NULL.
#' @noRd
reportStepParameter <- function(step, name) {
    hit <- Filter(function(parameter) identical(parameter$name, name), step$step$parameters %||% list())
    if (length(hit)) tryCatch(decodeWorkflowRecordValue(hit[[1L]]$value), error = function(e) NULL)
}

#' A recorded count, or NA.
#' @noRd
reportCount <- function(value) {
    if (is.numeric(value) && length(value) == 1L && !is.na(value)) as.integer(value) else NA_integer_
}

#' The sentence of one step: `applied_text` when it was applied, else that it was not applied or is not recorded.
#' @param name The step as a subject, e.g. "The peptide intensity filter".
#' @param rule_if_unknown Keep the step's description, introduced as the rule of the filter, when it is not recorded
#'   whether the step ran (the protein missing-value filter's rule follows the record's marker).
#' @noRd
reportStepText <- function(facts, state, applied_text, name, rule_if_unknown = FALSE) {
    applied <- reportStep(facts, state)$applied
    if (isTRUE(applied)) return(paste(applied_text, collapse = ""))
    if (isFALSE(applied)) return(paste(name, "was not applied in this analysis."))
    unknown <- paste0("Whether ", tolower(substr(name, 1L, 1L)), substring(name, 2L),
        " was applied is not recorded for this analysis.")
    if (!rule_if_unknown) return(unknown)
    paste(unknown, "The rule of that filter is as follows.", paste(applied_text, collapse = ""))
}

#' The sample quality filter: what it removed, with the counts of the saved filter settings.
#' @param facts `reportStepFacts()`. @param cutoff The minimum number of peptides.
#' @param removed Names of the removed samples. @param removed_count,before,after Their recorded counts, NULL or NA
#'   when not recorded.
#' @noRd
reportSampleFilterText <- function(facts, cutoff, removed = character(), removed_count = NULL, before = NULL,
    after = NULL) {
    name <- "The sample quality filter"
    removed <- as.character(unlist(removed))
    count <- suppressWarnings(as.integer(removed_count %||% NA))[1L]
    if (is.na(count) && length(removed)) count <- length(removed)
    before <- suppressWarnings(as.integer(before %||% NA))[1L]
    after <- suppressWarnings(as.integer(after %||% NA))[1L]
    outcome <- if (is.na(count)) {
        "The number of samples it removed is not recorded."
    } else {
        total <- if (!is.na(before) && !is.na(after)) sprintf("Of %d samples, %d were retained. ", before, after) else ""
        paste0(total, if (count == 0L) "No sample was removed." else paste0(
            sprintf("%d %s removed", count, if (count == 1L) "sample was" else "samples were"),
            if (length(removed)) paste0(": ", paste(removed, collapse = ", ")), "."))
    }
    reportStepText(facts, "sample_filtered", paste0("The sample quality filter excluded samples with fewer than ",
        cutoff, " peptides. ", outcome), name)
}

#' Duplicate removal on the protein table: the rows it merged, from the sizes of this step and the one before.
#' @noRd
reportDuplicateText <- function(facts) {
    step <- reportStep(facts, "duplicates_removed")
    rows <- reportCount(step$step$dimensions$rows)
    before <- reportCount(step$previous$dimensions$rows)
    text <- if (is.na(rows) || is.na(before) || before < rows) {
        "Duplicate Removal was applied to combine rows with the same protein ID."
    } else if (before == rows) {
        sprintf("Duplicate Removal found no protein ID on more than one row, so it removed none (%d proteins).", rows)
    } else {
        sprintf("Duplicate Removal combined rows with the same protein ID: %d rows before, %d after.", before, rows)
    }
    reportStepText(facts, "duplicates_removed", text, "Duplicate Removal")
}

#' The protein replicate filter. The number of groups follows the record's rule: the intensity filter's "Min Groups
#' Required" where the record names that rule, else 2.
#' @noRd
reportProteinReplicateText <- function(facts) {
    intensity <- reportStep(facts, "protein_intensity_filtered")
    groups <- 2L
    if (isTRUE(intensity$applied) && identical(reportStepParameter(intensity, "replicate_filter_groups"),
        "intensity_filter") && !isTRUE(reportStepParameter(intensity, "strict_mode"))) {
        groups <- suppressWarnings(as.integer(reportStepParameter(intensity, "min_groups") %||% 2L))[1L]
    }
    reportStepText(facts, "protein_replicate_filtered", paste0("The protein replicate filter kept the proteins with ",
        "at least two values in each of at least ", groups, if (identical(groups, 1L)) " experimental group" else
            " experimental groups", " and removed the others, to support reproducible quantification."),
        "The protein replicate filter")
}

#' The sample-correlation filter, with the samples it removed where the sizes of the steps give them.
#' @noRd
reportCorrelationText <- function(facts) {
    step <- reportStep(facts, "correlation_filtered")
    threshold <- reportStepParameter(step, "min_pearson_correlation_threshold")
    columns <- reportCount(step$step$dimensions$columns)
    before <- reportCount(step$previous$dimensions$columns)
    removed <- if (is.na(columns) || is.na(before) || before < columns) {
        "The number of samples it removed is not recorded."
    } else if (before == columns) {
        "It removed no sample."
    } else sprintf("It removed %d %s.", before - columns, if (before - columns == 1L) "sample" else "samples")
    reportStepText(facts, "correlation_filtered", paste0("The sample-correlation filter was applied",
        if (length(threshold) == 1L) paste0(" (threshold ", threshold, ")"), ". ", removed),
        "The sample-correlation filter")
}

#' Protein accession cleanup on the protein table (DIA, LFQ, TMT).
#' @param applied_text The sentences for a cleanup that resolved protein groups.
#' @param cleanup_applied The saved "Cleanup Applied" value of the study parameters, NULL when the file has none.
#' @noRd
reportAccessionText <- function(facts, applied_text, cleanup_applied = NULL) {
    value <- tolower(as.character(cleanup_applied %||% ""))[1L]
    record_step <- reportStep(facts, "protein_accession_cleaned")
    step <- record_step$applied
    if (isFALSE(step)) return("Protein accession cleanup was not applied in this analysis.")
    if (value %in% c("true", "yes")) return(applied_text)
    if (value %in% c("false", "no")) return(paste("Protein accession cleanup left the protein identifiers unchanged:",
        "no protein sequence (FASTA) information was available to it."))
    rows <- reportCount(record_step$step$dimensions$rows)
    before <- reportCount(record_step$previous$dimensions$rows)
    if (isTRUE(step) && !is.na(rows) && !is.na(before)) {
        return(sprintf("Protein accession cleanup was run: %d proteins before, %d after.", before, rows))
    }
    "Whether protein accession cleanup changed the protein identifiers is not recorded for this analysis."
}

#' Peptide accession cleanup (DIA with limpa).
#' @noRd
reportPeptideAccessionText <- function(facts) {
    step <- reportStep(facts, "peptide_accession_cleaned")
    applied <- step$step$outcomes$cleanup_applied
    before <- reportCount(step$step$outcomes$protein_groups_before)
    after <- reportCount(step$step$outcomes$protein_groups_after)
    text <- if (isFALSE(applied)) {
        paste("Peptide accession cleanup made no change: no protein sequence (FASTA) information was available to it.")
    } else paste0("One protein accession was chosen per protein group from the FASTA metadata and duplicate peptides of ",
        "a resolved group were aggregated",
        if (!is.na(before) && !is.na(after)) sprintf(" (%d protein groups before, %d after)", before, after), ".")
    reportStepText(facts, "peptide_accession_cleaned", text, "Peptide accession cleanup")
}

#' The peptide count filter on the quantified proteins (DIA with limpa).
#' @noRd
reportPeptideCountText <- function(facts, min_peptides, min_peptidoforms) {
    step <- reportStep(facts, "peptide_count_filtered")
    removed <- reportCount(step$step$outcomes$proteins_removed)
    after <- reportCount(step$step$outcomes$proteins_after)
    reportStepText(facts, "peptide_count_filtered", paste0("Proteins were required to have at least ", min_peptides,
        " unique peptide(s) and ", min_peptidoforms, " peptidoform(s) to be considered for further analysis",
        if (!is.na(removed) && !is.na(after)) sprintf(" (%d proteins removed, %d retained)", removed, after), "."),
        "The peptide count filter")
}

#' The report's enrichment text for lipids and metabolites: this application runs no pathway enrichment for them, so
#' nothing is said about how files in the publication folder were made; the saved result tables, if there are any, are
#' listed by the same block as the proteomics reports.
#' @param tables_dir The publication folder's `Publication_tables`. @param omic_type `lipidomics` or `metabolomics`.
#' @noRd
reportOtherOmicEnrichment <- function(tables_dir, omic_type) {
    noun <- if (identical(omic_type, "lipidomics")) "lipids" else "metabolites"
    workbook <- sprintf("Pathway_enrichment_results_%s.xlsx", omic_type)
    paste("PATHWAY ENRICHMENT ANALYSIS", paste0("The publication folder of this project holds pathway enrichment ",
        "files. MultiScholaR does not run pathway enrichment for ", noun, ", and the analysis record does not hold how ",
        "these files were made, so no method, database or cutoff is stated here."),
        if (any(file.exists(file.path(tables_dir, c(workbook, reportEnrichmentNotSavedName(omic_type))))))
            reportEnrichmentFindings(tables_dir, omic_type = omic_type) else
            sprintf("No term is listed: there is no result table (%s) in the Publication\\_tables folder.", workbook),
        sep = "\n\n")
}

#' The STRING section's statement of its files: what was found, not what a run might have written.
#' @param plots_dir The publication folder's `Enrichment_Plots/string_db`.
#' @noRd
reportStringDbFilesText <- function(plots_dir) {
    files <- list.files(plots_dir %||% "", recursive = TRUE)
    plots <- grep("enrichment_summary_.*[.](png|jpg|jpeg)$", files, value = TRUE, ignore.case = TRUE)
    tables <- grep("[.](tsv|tab|csv)$", files, value = TRUE, ignore.case = TRUE)
    paste(if (length(plots)) "The STRING figures found in the publication folder are shown below." else
        "No STRING summary figure is in the publication folder.",
        if (length(tables)) paste0("Result tables are in Publication_figures/Enrichment_Plots/string_db: ",
            paste(sprintf("'%s'", tables), collapse = ", "), ".") else
            "No STRING result table is in the publication folder.")
}

#' The sequence database (FASTA) sentence. What the metadata was used for is said only when accession cleanup was run.
#' @param format,sequences The study parameters' FASTA format and number of sequences. @param cleanup_applied The
#'   saved "Cleanup Applied" value.
#' @noRd
reportFastaText <- function(facts, format = NULL, sequences = NULL, cleanup_applied = NULL) {
    known <- function(value) length(value) == 1L && !is.na(value) && !as.character(value) %in% c("", "N/A", "NA")
    if (!known(format)) return("The sequence database (FASTA) used for this analysis is not recorded.")
    used <- !isFALSE(reportStep(facts, "protein_accession_cleaned")$applied) &&
        tolower(as.character(cleanup_applied %||% ""))[1L] %in% c("true", "yes")
    if (identical(as.character(format), "standard_uniprot")) {
        return(paste0("Protein identifications were validated against a standard UniProt FASTA database, providing ",
            "comprehensive protein metadata including evidence levels, reviewed status, gene names, and isoform ",
            "information.", if (used) paste0(" This metadata was used to select the highest-quality protein ",
                "identifications during accession cleanup.")))
    }
    paste0("Protein identifications were validated against a ", format, " FASTA database",
        if (known(sequences)) paste0(" containing ", sequences, " sequences"), ". Note that comprehensive UniProt ",
        "metadata (protein evidence levels, reviewed status) was not available for this reference database",
        if (used) ", and accession selection was based primarily on sequence length and alphabetical ordering", ".")
}

#' The sentence that opens the protein quality control of the label-free and TMT reports.
#' @noRd
reportProteinFilterLead <- function(facts) {
    applied <- vapply(c("protein_intensity_filtered", "duplicates_removed", "protein_replicate_filtered"),
        function(state) reportStep(facts, state)$applied %in% TRUE, logical(1))
    if (any(applied)) return(paste("Protein identifications were filtered to ensure high-confidence quantification",
        "and reliable downstream statistical analysis."))
    if (isTRUE(facts$complete)) return("No protein quality filter was applied in this analysis.")
    "The protein quality-control steps applied are not recorded for this analysis."
}
