# ----------------------------------------------------------------------------
# What the reports say about the quality-control steps: read from the analysis record
# ----------------------------------------------------------------------------
# A report sentence that states an action of the analysis is printed only when the record holds the step. Without the
# step it says that the step was not applied, and without a record of the whole history it says that this is not
# recorded. All wording here is DRAFT for the owner.

#' Said once where the record cannot name every step before the analysed table.
#' @noRd
reportEarlierStepsNote <- function() paste("Some earlier quality control steps are no longer recorded because they were",
    "run again or undone.")

#' The quality-control steps of the analysis record beside the report.
#' @param source_dir The report's source directory (holds `analysis_record.json`).
#' @return `list(complete, steps, states, resources, note, unnamed)`: `complete` is TRUE when the record's history starts
#'   at the import or design step, so that a missing step is a step that was not applied; `resources` are the recorded
#'   queries to outside services; `note` is the record's sentence on quality-control steps it cannot name, else NULL;
#'   `unnamed` are the states of those steps (none without the note).
#' @noRd
reportStepFacts <- function(source_dir) {
    path <- if (is.null(source_dir)) "" else file.path(source_dir, "analysis_record.json")
    record <- if (nzchar(path) && file.exists(path)) {
        tryCatch(jsonlite::read_json(path, simplifyVector = FALSE), error = function(e) NULL, warning = function(w) NULL)
    }
    reportRecordFacts(record)
}

#' The facts of an analysis record already in memory (or of none: nothing is recorded).
#' @noRd
reportRecordFacts <- function(record) {
    steps <- record$steps %||% list()
    states <- vapply(steps, function(step) as.character(step$state %||% ""), character(1))
    # `quality_control_unrecorded` is written only for a project that holds its design: every step not in it and not
    # listed was not applied.
    complete <- !is.null(record$quality_control_unrecorded) || any(states %in% c("raw_data_s4", "protein_s4_initial") |
        grepl("(^|_)design_builder$", vapply(steps, function(step) as.character(step$operation %||% ""), character(1))))
    note <- record$quality_control_note
    unnamed <- unlist(record$quality_control_unrecorded)
    list(complete = complete, steps = steps, states = states, resources = record$external_resources %||% list(),
        note = note, unnamed = unnamed)
}

#' One step: `applied` TRUE, FALSE (not in a complete history, or recorded as skipped) or NA (not recorded).
#' @noRd
reportStep <- function(facts, state) {
    at <- which(facts$states == state)
    if (!length(at)) return(list(applied = if (isTRUE(facts$complete) && !state %in% facts$unnamed) FALSE else NA))
    at <- at[[length(at)]]
    step <- facts$steps[[at]]
    list(applied = !isTRUE(step$outcomes$skipped), step = step,
        previous = if (at > 1L) facts$steps[[at - 1L]])
}

#' The sentences of a step that was pressed more than once with no Reset or Undo between: each run in the order done, told
#' from the table it read, with its own settings and rows. One run, or none, is told as `text` says it.
#' @param facts `reportStepFacts()`. @param state The step's state.
#' @param name The step as a subject, e.g. "The intensity filter".
#' @param text `function(facts)`: the step's sentences for the last run in `facts`.
#' @noRd
reportEachRun <- function(facts, state, name, text) {
    at <- which(facts$states == state)
    if (length(at) < 2L) return(text(facts))
    runs <- vapply(seq_along(at), function(i) {
        upto <- facts
        upto$steps <- facts$steps[seq_len(at[[i]])]
        upto$states <- facts$states[seq_len(at[[i]])]
        paste0("Run ", i, ": ", text(upto))
    }, character(1))
    paste(c(sprintf("%s was run %d times; each run is described below, in the order done.", name, length(at)), runs),
        collapse = " ")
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
    # "Duplicate Removal" is the button's name and keeps its capital
    subject <- if (startsWith(name, "Duplicate Removal")) name else
        paste0(tolower(substr(name, 1L, 1L)), substring(name, 2L))
    unknown <- paste("Whether", subject, "was applied is not recorded for this analysis.")
    if (!rule_if_unknown) return(unknown)
    paste(unknown, "The rule of that filter is as follows.", paste(applied_text, collapse = ""))
}

#' A number that was recorded: one finite value.
#' @noRd
reportRecorded <- function(value) {
    length(value) == 1L && !is.list(value) && !is.na(value) && !trimws(as.character(value)) %in% c("", "N/A", "NA",
        "not recorded")
}

#' A recorded value, else the words for a value that was not recorded.
#' @noRd
reportValue <- function(value) if (reportRecorded(value)) as.character(value) else "(not recorded)"

#' "1 protein", "2 proteins".
#' @noRd
reportCounted <- function(n, noun) paste(format(n, scientific = FALSE, trim = TRUE),
    if (isTRUE(n == 1)) noun else paste0(noun, "s"))

#' "1st", "2nd", "11th"; a percentile that is not a whole number takes "th".
#' @noRd
reportOrdinal <- function(value) {
    number <- suppressWarnings(as.numeric(value))[1L]
    suffix <- "th"
    if (!is.na(number) && number == round(number) && !(number %% 100) %in% 11:13) {
        suffix <- switch(as.character(number %% 10), "1" = "st", "2" = "nd", "3" = "rd", "th")
    }
    paste0(value, suffix)
}

#' Sample, file and folder names as text in a report: characters Markdown reads as formatting are escaped.
#' @noRd
reportEscapeMarkdown <- function(x) {
    escaped <- gsub("([\\\\`*_{}<>#|~^$@])", "\\\\\\1", as.character(x), perl = TRUE)
    # square brackets as character references: a backslash before them starts a formula in some outputs
    gsub("]", "&#93;", gsub("[", "&#91;", escaped, fixed = TRUE), fixed = TRUE)
}

#' The samples' names, escaped and listed.
#' @noRd
reportNameList <- function(names) paste(reportEscapeMarkdown(as.character(unlist(names))), collapse = ", ")

#' The peptide intensity filter's rule, from the settings its step recorded (DIA).
#' @noRd
reportPeptideIntensityText <- function(facts) {
    step <- reportStep(facts, "intensity_filtered")
    percentile <- reportStepParameter(step, "peptides_intensity_cutoff_percentile")
    strict <- reportStepParameter(step, "strict_mode")
    runs <- reportStepParameter(step, "min_reps_per_group")
    groups <- reportStepParameter(step, "min_groups")
    threshold <- if (reportRecorded(percentile)) paste0("the ", reportOrdinal(percentile),
        " percentile of all peptide quantities") else "an intensity threshold (the percentile is not recorded)"
    rule <- if (isTRUE(strict)) {
        "A peptide was kept only when it was observed in every run of every group."
    } else if (isFALSE(strict) && reportRecorded(runs) && reportRecorded(groups)) {
        paste0("A peptide was kept when it was observed in at least ", reportCounted(runs, "run"),
            " of a group, in at least ", reportCounted(groups, "group"), "; the other peptides were removed.")
    } else "In how many runs and groups a peptide had to be observed is not recorded."
    reportStepText(facts, "intensity_filtered", paste0("The peptide intensity filter set one threshold for the whole ",
        "table, at ", threshold, ", and counted a peptide quantity as observed when it was at or above it. ", rule),
        "The peptide intensity filter")
}

#' How precursor quantities became peptide quantities (DIA): the sum over the stripped sequence.
#' @noRd
reportPeptideRollupText <- function(facts) {
    applied <- reportStep(facts, "precursor_rollup")$applied
    if (isTRUE(applied)) return(paste("Precursor quantities were summed into one quantity for each peptide sequence,",
        "protein and sample, over all charge states and modified forms; modified forms (peptidoforms) of a sequence",
        "are not kept as separate entries."))
    if (isFALSE(applied)) return("Precursor quantities were not summed into peptide quantities in this analysis.")
    "How precursor quantities were combined into peptide quantities is not recorded for this analysis."
}

#' The protein missing-value filter when it is not recorded whether it ran: its rule, with no cutoff (the saved
#' settings are then the object's defaults, not choices of the project).
#' @noRd
reportProteinFilterUnknownText <- function() paste("Whether the protein missing-value filter was applied is not",
    "recorded for this analysis. The rule of that filter is as follows. Within each experimental group a protein",
    "failed if the share of its values that were missing exceeded the allowed share, and it was retained if the share",
    "of groups in which it failed did not exceed a second allowed share. The two shares, and how low intensities were",
    "counted, are not recorded.")

#' The minimum-evidence filter on proteins: both thresholds, which a protein had to meet together.
#' @noRd
reportMinPeptideText <- function(facts, peptides = NULL, forms = NULL) {
    step <- reportStep(facts, "protein_peptide_filtered")
    peptides <- reportStepParameter(step, "num_peptides_per_protein_thresh") %||% peptides
    forms <- reportStepParameter(step, "num_peptidoforms_per_protein_thresh") %||% forms
    reportStepText(facts, "protein_peptide_filtered", paste0("Proteins were kept when they had at least ",
        reportValue(peptides), " distinct peptide sequence(s) and at least ", reportValue(forms),
        " peptidoform(s), where each modified form of a sequence counts as one peptidoform."),
        "The minimum-peptide filter on proteins")
}

#' The peptide replicate filter (DIA).
#' @noRd
reportPeptideReplicateText <- function(facts) {
    column <- reportStepParameter(reportStep(facts, "replicate_filtered"), "replicate_group_column")
    reportStepText(facts, "replicate_filtered", paste0("The peptide replicate filter kept the peptides observed in at ",
        "least two runs in at least one group", if (reportRecorded(column)) paste0(" (groups given by the design column '",
            reportEscapeMarkdown(column), "')") else
            " (groups given by the design column 'replicates', the start value when the column was not recorded)",
        " and removed the others."), "The peptide replicate filter")
}

#' What the record says the imputation of peptide values from technical replicates did, for every text that says it:
#' "imputed", "none_filled" (it ran and filled no value), "count_not_recorded" (it ran and the record holds no count),
#' "skipped" (not applied: the user's skip, no technical replicates, or a complete history without the step) or
#' "not_recorded".
#' @param facts `reportStepFacts()` or `reportRecordFacts()`.
#' @noRd
reportImputationState <- function(facts) {
    step <- reportStep(facts, "imputed")
    if (is.na(step$applied)) return("not_recorded")
    description <- as.character(step$step$description %||% "")[1L]
    status <- step$step$outcomes$imputation_status
    if (isFALSE(step$applied) || identical(status, "skipped") ||
        grepl(paste0("^(Skipped technical-replicate imputation|Skipped imputation from technical replicates|",
            "Missing value imputation skipped)"), description)) return("skipped")
    count <- reportCount(step$step$outcomes$imputed_rows)
    if (identical(status, "no_op") || isTRUE(count == 0L)) return("none_filled")
    if (is.na(count)) "count_not_recorded" else "imputed"
}

#' Imputation of peptide values from technical replicates (DIA).
#' @noRd
reportImputationText <- function(facts) {
    name <- "Imputation of missing peptide values from technical replicates"
    step <- reportStep(facts, "imputed")
    state <- reportImputationState(facts)
    if (identical(state, "skipped")) return(paste(name, "was not applied in this analysis."))
    share <- suppressWarnings(as.numeric(reportStepParameter(step, "proportion_missing_values") %||% NA))[1L]
    limit <- if (is.na(share)) "a set limit (not recorded)" else paste0(format(100 * share), "%")
    rule <- function(verb, was) paste0("the missing value of a run ", verb, " replaced by the mean of the runs of its ",
        "group that had a value, when the share of the group's runs without one ", was, " at most ", limit, ".")
    text <- switch(state,
        none_filled = paste(name, "was run and filled no value. Its rule:", rule("is", "is")),
        count_not_recorded = paste(name, "was run; the number of values filled is not recorded. Its rule:",
            rule("is", "is")),
        paste("Missing peptide values were imputed within technical-replicate groups:", rule("was", "was"),
            reportCounted(reportCount(step$step$outcomes$imputed_rows), "value"),
            if (isTRUE(reportCount(step$step$outcomes$imputed_rows) == 1L)) "was imputed." else "were imputed."))
    reportStepText(facts, "imputed", text, name)
}

#' The samples a normalisation step removed because they had no value, or "".
#' @noRd
reportNormalisationRemovedText <- function(facts, states, field = "samples_removed") {
    removed <- unlist(lapply(states, function(state) {
        step <- reportStep(facts, state)
        if (isTRUE(step$applied)) step$step$outcomes[[field]]
    }))
    removed <- unique(as.character(removed))
    if (!length(removed)) return("")
    paste0(reportCounted(length(removed), "sample"), " without any value ",
        if (length(removed) == 1L) "was" else "were", " removed at normalisation: ", reportNameList(removed), ".")
}

#' The words for Figure 1's normalised stage. With no recorded method no normalisation is claimed.
#' @noRd
reportNormalisedStageText <- function(method) {
    if (!reportRecorded(as.character(method)[1L])) {
        return("after the between-sample normalisation step (its method is not recorded)")
    }
    if (identical(as.character(method)[1L], "none")) return(paste("after the between-sample normalisation step, at",
        "which no normalisation was applied"))
    "after between-sample normalisation"
}

#' Whether the project holds a differential analysis result: the record's differential analysis block, or a result table
#' of the analysis in its folder (an older project has tables and no record).
#' A readable record decides alone.
#' @param source_dir The omic's source directory. @param paths The omic's project folders. @param omic_type The omic.
#' @return TRUE or FALSE; TRUE when the folders are not known.
#' @noRd
reportHasDa <- function(source_dir, paths, omic_type) {
    if (is.null(source_dir) || is.null(paths$da_output_dir)) return(TRUE)
    path <- file.path(source_dir, "analysis_record.json")
    record <- if (file.exists(path)) tryCatch(jsonlite::read_json(path, simplifyVector = FALSE),
        error = function(e) {
            logger::log_warn(logger::skip_formatter(paste("The analysis record could not be read:", conditionMessage(e))))
            NULL
        })
    if (!is.null(record)) {
        da <- record$analyses$differential_abundance
        # a run in which every comparison was refused or could not be estimated holds no result
        return(!is.null(da) && !(!length(da$results) && (length(da$failures) || length(da$model$not_estimable))))
    }
    workflowSummaryHasDaResults(paths, omic_type)
}

#' The methods text of an unwanted-variation design without the sentences on a differential model and its test.
#' @param text The study parameters' "Methods text". @return The text.
#' @noRd
reportRuvDesignWithoutDa <- function(text) {
    text <- sub(" and included as covariates in the differential model.*?Test: [^.]*[.]", ".", text, perl = TRUE)
    sub(paste0(" ", omicGuiRuvRecordTexts()[["methods_batch_term"]]), "", text, fixed = TRUE)
}

#' What a report says in place of its differential analysis when the project holds none.
#' @param source_dir The omic's source directory, or NULL.
#' @return One paragraph, followed by one for each comparison the record lists as not tested.
#' @noRd
reportNoDaText <- function(source_dir = NULL) {
    text <- paste("No differential analysis result is in this project. To include one, run the",
        "differential analysis, copy the results to the publication directory and generate the report again.")
    path <- if (!is.null(source_dir)) file.path(source_dir, "analysis_record.json")
    da <- if (length(path) && file.exists(path)) tryCatch(jsonlite::read_json(path, simplifyVector = FALSE)$analyses$differential_abundance,
        error = function(e) NULL)
    refused <- vapply(da$model$not_estimable, function(item) {
        sprintf("The comparison %s was not tested: %s.", as.character(item$comparison), as.character(item$reason))
    }, character(1L))
    failed <- unlist(lapply(da$failures, function(item) {
        error <- as.character(unlist(item$error))
        assay <- as.character(unlist(item$assay))
        assay <- if (length(assay) == 1L && !assay %in% c(NA, "", "NA")) sprintf(" (assay %s)", assay) else ""
        ifelse(startsWith(error, "The comparison "), error,
            paste0("The comparison ", paste(unlist(item$contrast), collapse = ", "), assay, " was not tested: ", error))
    }))
    paste(c(text, unique(c(refused, failed))), collapse = "\n\n")
}

#' What is said of the batch-effect checks when the record does not show which were run.
#' @noRd
reportBatchChecksUnknownText <- function() paste("Which batch-effect checks were run is not recorded for this analysis.",
    "This workflow draws principal component analysis (PCA) plots, box plots of the principal component scores,",
    "relative log-expression (RLE) plots and the Pearson correlation between replicate samples within groups.")

#' The samples the DIA protein roll-up left out, from its record; empty when it left none out.
#' @noRd
reportDroppedSamplesText <- function(facts) {
    names <- unlist(reportStep(facts, "protein_s4_created")$step$outcomes$dropped_samples)
    n <- length(names)
    if (!n) return("")
    paste0(if (n == 1L) "One sample" else paste(n, "samples"), " had too few peptides to quantify at the protein ",
        "roll-up and ", if (n == 1L) "was" else "were", " left out of every later step: ", reportNameList(names), ".")
}
#' A share of features used as controls, or that it is not recorded.
#' @noRd
reportShareText <- function(value) if (reportRecorded(value))
    paste0(value, "% (shown rounded to three decimals)") else "which is not recorded"

#' The log2 transformation of a protein table at import, as the design step recorded it (LFQ, TMT).
#' @noRd
reportImportLog2Text <- function(facts) {
    transform <- as.character(reportStepParameter(reportStep(facts, "protein_s4_initial"), "transform") %||% "")[1L]
    if (grepl("^log2\\(x\\); 0 missing$", transform)) {
        return("At import the protein intensities were log2-transformed; a zero was read as a missing value.")
    }
    if (identical(transform, "log2(x + 1)")) {
        return("At import 1 was added to each protein intensity and the result was log2-transformed.")
    }
    "Whether the protein intensities were log2-transformed is not recorded for this analysis."
}

# "N before, M after" from the sizes of a step and the one before it
reportSizeChange <- function(step, noun) {
    rows <- reportCount(step$step$dimensions$rows)
    before <- reportCount(step$previous$dimensions$rows)
    if (is.na(rows) || is.na(before) || before < rows) return("The number removed is not recorded.")
    if (before == rows) return(sprintf("It removed none (%s).", reportCounted(rows, noun)))
    sprintf("Of %s, %d remained.", reportCounted(before, noun), rows)
}

#' The intensity filter of lipids and metabolites, from the settings and rule markers its step recorded.
#' @param prefix `lipid` or `metab`. @param settings The parameters' prefix, `lipids` or `metabolites`.
#' @param noun `lipid` or `metabolite`.
#' @noRd
reportOmicsIntensityText <- function(facts, prefix, settings, noun) {
    reportEachRun(facts, paste0(prefix, "_intensity_filtered"), "The intensity filter",
        function(facts) reportOmicsIntensityRunText(facts, prefix, settings, noun))
}

#' One run of the intensity filter (`reportOmicsIntensityText`).
#' @noRd
reportOmicsIntensityRunText <- function(facts, prefix, settings, noun) {
    state <- paste0(prefix, "_intensity_filtered")
    step <- reportStep(facts, state)
    setting <- function(name) reportStepParameter(step, paste0(settings, "_", name))
    percentile <- setting("intensity_cutoff_percentile")
    share <- suppressWarnings(as.numeric(setting("proportion_of_samples_below_cutoff") %||% NA))[1L]
    share <- if (is.na(share)) "a set share (not recorded)" else paste0(format(100 * share), "%")
    share_rule <- if (identical(reportStepParameter(step, "intensity_filter_share"), "group_aware")) paste0(
        "in at least one experimental group (groups named like pool, QC or blank not counted) fewer than ", share,
        " of the group's samples had a value below the threshold (a missing value does not count as below)") else
        paste0("fewer than ", share, " of all samples had a value below the threshold")
    count_rule <- if (identical(reportStepParameter(step, "intensity_filter_missing"), "group_counts")) paste0(
        ", and it had at least ", reportValue(setting("min_values_per_group")), " value(s), or all of a smaller ",
        "group's, in each of at least ", reportValue(setting("min_groups")), " group(s)") else ""
    reportStepText(facts, state, paste0("The intensity filter set one threshold per assay, at ",
        if (reportRecorded(percentile)) paste0("the ", reportOrdinal(percentile), " percentile of the assay's values")
        else "an intensity percentile (not recorded)", ". A ", noun, " was kept when, ", share_rule, count_rule,
        "; the others were removed. ", reportSizeChange(step, noun)), "The intensity filter")
}

#' Duplicate features resolved (lipids, metabolites, genes).
#' @noRd
reportOmicsDuplicateText <- function(facts, prefix, noun) {
    reportEachRun(facts, paste0(prefix, "_duplicates_resolved"), "The resolution of duplicate rows",
        function(facts) reportOmicsDuplicateRunText(facts, prefix, noun))
}

#' One run of the duplicate resolution (`reportOmicsDuplicateText`).
#' @noRd
reportOmicsDuplicateRunText <- function(facts, prefix, noun) {
    state <- paste0(prefix, "_duplicates_resolved")
    step <- reportStep(facts, state)
    kept <- if (identical(prefix, "trx")) "the row with the highest mean count across the design's samples" else
        if (identical(reportStepParameter(step, "duplicate_resolution_rank"), "measured_then_mean"))
            "the row measured in the most design samples, then the one with the highest average of its measured values"
        else "the row with the highest average of its values"
    reportStepText(facts, state, paste0("Where one ", noun, " identifier was on more than one row, one row was kept: ",
        kept, ". ", reportSizeChange(step, "row")), "The resolution of duplicate rows")
}

#' The expression filter of transcriptomics, with the gene counts its step recorded.
#' @noRd
reportTrxExpressionFilterText <- function(facts) {
    value <- function(x) if (is.null(x) || length(x) == 1L && is.na(x)) "not recorded" else
        if (is.numeric(x)) format(round(x, 4)) else as.character(x)
    reportEachRun(facts, "trx_expression_filtered", "The expression filter", function(facts) {
        outcomes <- reportStep(facts, "trx_expression_filtered")$step$outcomes
        reportStepText(facts, "trx_expression_filtered", paste0("Genes were filtered with edgeR's filterByExpr on the ",
            "TMM-scaled library sizes of the design's groups, and genes with zero variance across the samples were removed (",
            value(outcomes$genes_before), " genes before filtering, ", value(outcomes$genes_after_filter_by_expr),
            " after filterByExpr, ", value(outcomes$genes_after_zero_variance), " retained)."), "The expression filter")
    })
}

#' The sample-correlation filter of lipids and metabolites, with the samples it removed or set to missing.
#' @noRd
reportOmicsCorrelationText <- function(facts, prefix) {
    state <- paste0(prefix, "_correlation_filtered")
    step <- reportStep(facts, state)
    threshold <- reportValue(reportStepParameter(step, "min_pearson_correlation_threshold"))
    within <- identical(reportStepParameter(step, "correlation_exclusion"), "within_assay")
    removed <- as.character(unlist(step$step$outcomes$correlation_removed_from_design))
    per_assay <- step$step$outcomes$correlation_excluded_per_assay
    missing <- vapply(names(per_assay), function(assay) {
        samples <- setdiff(names(per_assay[[assay]]), removed)
        if (length(samples)) paste0("Set to missing in assay ", reportEscapeMarkdown(assay), ": ",
            reportNameList(samples), ".") else ""
    }, character(1))
    outcome <- c(if (length(removed)) paste0(reportCounted(length(removed), "sample"), " ",
        if (length(removed) == 1L) "was" else "were", " removed from the analysis: ", reportNameList(removed), "."),
        missing[nzchar(missing)])
    if (!length(outcome)) outcome <- if (within) "No sample was removed or set to missing." else
        "Which samples it removed is not recorded."
    rule <- if (within) paste0("Within each assay, a sample with no replicate correlation of at least ", threshold,
        " was set to missing in that assay; a sample left without any value was removed.") else
        paste0("Samples with no replicate correlation of at least ", threshold, " were removed.")
    reportStepText(facts, state, paste(c("The sample-correlation filter was applied.", rule, outcome),
        collapse = " "), "The sample-correlation filter")
}

#' The sentence on the volcano plots: the figure it names, and the thresholds the comparisons were judged by.
#' @param treat_state The template's `ReportTreatState()` value. @param criterion Its `ReportFoldChangeCriterion()`.
#' @param plots_dir The publication folder's `Volcano_Plots`, NULL when the report's folders are not known.
#' @noRd
reportVolcanoText <- function(figure, q_noun, q_value, treat_state, criterion, plots_dir, noun) {
    if (!is.null(plots_dir) && !length(list.files(plots_dir, pattern = "[.](png|jpg|jpeg)$", ignore.case = TRUE))) {
        return("No volcano plot is included in this report.")
    }
    fold <- switch(as.character(treat_state$state %||% "unknown"), treat = criterion,
        zero = " and no log fold-change threshold", "")
    paste0("Volcano plots of ", noun, " across all groups are shown in Figure ", figure, ", with a threshold of ",
        q_noun, " < ", reportValue(q_value), fold, ".")
}

#' The STRING section: the version and method only where the record holds a STRING query.
#' @noRd
reportStringDbText <- function(facts, files_text) {
    query <- Filter(function(resource) identical(resource$service, "string-db"), facts$resources)
    record_text <- if (length(query)) {
        query <- query[[length(query)]]
        species <- as.character(query$query_summary %||% "")
        species <- if (grepl("species ", species)) sub(".*species ", "", species) else ""
        paste0("The analysis record holds a query to STRING version ", reportValue(query$release),
            " with the values/ranks enrichment method", if (nzchar(species)) paste0(" (species ", species, ")"),
            ". Which proteins were submitted, how they were ranked, the FDR threshold and the enrichment categories ",
            "are not recorded.")
    } else paste("The STRING version, method, ranking, FDR threshold and enrichment categories used to make these",
        "files are not recorded for this analysis.")
    paste("STRING DB FUNCTIONAL ENRICHMENT ANALYSIS", paste("The publication folder of this project holds STRING",
        "functional enrichment files.", record_text), files_text,
        "Reference: Szklarczyk et al. (2023). Nucleic Acids Research. DOI: 10.1093/nar/gkac1000", sep = "\n\n")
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
    removed <- removed[vapply(removed, reportRecorded, logical(1))] # "NA" or "not recorded" is no sample's name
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
            if (length(removed)) paste0(": ", reportNameList(removed)), "."))
    }
    cutoff <- reportStepParameter(reportStep(facts, "sample_filtered"), "peptides_per_sample_cutoff") %||% cutoff
    reportStepText(facts, "sample_filtered", paste0("The sample quality filter excluded samples with fewer than ",
        if (reportRecorded(cutoff)) paste(cutoff, "peptides") else "a minimum number of peptides (not recorded)", ". ",
        outcome), name)
}

#' Said on the Duplicate Removal card and in the report when the recorded step ran with "max", "min" or "sum" before a
#' sample with no value was kept missing (the step's record holds no `duplicate_removal_missing`); NULL otherwise, and
#' where the method is not known. Conditional wording: the record does not say whether any protein had no value in a
#' sample. "Undo" is named by the step itself, because the Undo button's "back to X" leaves X applied.
#' DRAFT wording for the owner.
#' @param facts `reportStepFacts()` or `reportRecordFacts()`.
#' @noRd
reportDuplicateMissingNote <- function(facts) {
    step <- reportStep(facts, "duplicates_removed")
    if (!isTRUE(step$applied)) return(NULL)
    method <- as.character(reportStepParameter(step, "aggregation_method"))[1L]
    if (!method %in% c("max", "min", "sum") || identical(workflowReplayRule(step$step, "duplicate_removal_missing"),
        workflowReplayRuleMarkers$duplicate_removal_missing$current)) return(NULL)
    paste0("If a protein had no value in a sample, Duplicate Removal with '", method, "' in an earlier version of ",
        "MultiScholaR recorded a value there, which the Protein Replicate Filter counted as measured. To correct this, ",
        "press Undo until Duplicate Removal itself is undone, then run it and every later step again.")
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
        sprintf("Duplicate Removal found no protein ID on more than one row, so it removed none (%s).",
            reportCounted(rows, "protein"))
    } else {
        sprintf("Duplicate Removal combined rows with the same protein ID: %d rows before, %d after.", before, rows)
    }
    reportStepText(facts, "duplicates_removed", paste(c(text, reportDuplicateMissingNote(facts)), collapse = " "),
        "Duplicate Removal")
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

#' Whether the record says the proteomics sample-correlation filter was skipped.
#' @noRd
reportFilterSkipped <- function(source_dir) isFALSE(reportStep(reportStepFacts(source_dir), "correlation_filtered")$applied)

#' A limpa figure text without the words that place a stage before or after a filter that was skipped.
#' @noRd
reportSkippedFilterText <- function(text, source_dir) {
    if (!reportFilterSkipped(source_dir)) return(text)
    gsub("(, before|, applied after| after) the sample-correlation filter", "", text)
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
    } else {
        named <- as.character(unlist(step$step$outcomes$correlation_removed_from_design))
        sprintf("It removed %d %s%s.", before - columns, if (before - columns == 1L) "sample" else "samples",
            if (length(named) == before - columns) paste0(": ", reportNameList(named)) else "")
    }
    reportStepText(facts, "correlation_filtered", paste0("The sample-correlation filter was applied",
        if (length(threshold) == 1L) paste0(" (threshold ", threshold, ")"), ". ", removed),
        "The sample-correlation filter")
}

#' Whether an accession cleanup step changed identifiers: its recorded outcome, else the saved "Cleanup Applied"
#' value, else the step's description; NA when none says.
#' @noRd
reportAccessionApplied <- function(step, cleanup_applied = NULL) {
    outcome <- step$step$outcomes$cleanup_applied
    if (isTRUE(outcome) || isFALSE(outcome)) return(outcome)
    value <- tolower(as.character(cleanup_applied %||% ""))[1L]
    if (value %in% c("true", "yes")) return(TRUE)
    if (value %in% c("false", "no")) return(FALSE)
    description <- as.character(step$step$description %||% "")[1L]
    if (grepl("^Skipped", description)) return(FALSE)
    if (grepl("^Applied", description)) return(TRUE)
    NA
}

#' Protein accession cleanup on the protein table (DIA, LFQ, TMT).
#' @param applied_text The sentences for a cleanup that resolved protein groups.
#' @param cleanup_applied The saved "Cleanup Applied" value of the study parameters, NULL when the file has none.
#' @noRd
reportAccessionAggregatedText <- function(facts, basis, delimiter = NA, method = NA, before = NA, after = NA) {
    step <- reportStep(facts, "protein_accession_cleaned")
    # the record's values first; the settings file only where the record has none
    pick <- function(recorded, file) Find(reportRecorded, list(recorded, file)) %||% NA
    delimiter <- pick(reportStepParameter(step, "delimiter"), delimiter)
    method <- pick(reportStepParameter(step, "aggregation_method"), method)
    paste0("Protein groups containing multiple accessions (",
        if (reportRecorded(delimiter)) paste0("separated by '", reportValue(delimiter), "' delimiters") else
            "their delimiter is not recorded",
        ") were resolved by selecting the best representative protein based on ", basis, ". ",
        if (reportRecorded(method)) paste0("Quantitative values for proteins within the same group were aggregated ",
            "using the '", reportValue(method), "' method") else
            "How the values of proteins within the same group were aggregated is not recorded",
        reportAccessionCounts(pick(step$step$outcomes$protein_groups_before, before),
            pick(step$step$outcomes$protein_groups_after, after)), ".")
}
reportAccessionText <- function(facts, applied_text, cleanup_applied = NULL) {
    record_step <- reportStep(facts, "protein_accession_cleaned")
    if (isFALSE(record_step$applied)) return("Protein accession cleanup was not applied in this analysis.")
    applied <- reportAccessionApplied(record_step, cleanup_applied)
    if (isTRUE(applied)) return(applied_text)
    if (isFALSE(applied)) return(paste("Protein accession cleanup made no change to the protein identifiers: no",
        "protein sequence (FASTA) information was available to it."))
    "Whether protein accession cleanup changed the protein identifiers is not recorded for this analysis."
}

#' The counts clause of an accession cleanup: what was reduced, or that the number did not change.
#' @noRd
reportAccessionCounts <- function(before, after) {
    before <- suppressWarnings(as.integer(before %||% NA))[1L]
    after <- suppressWarnings(as.integer(after %||% NA))[1L]
    if (is.na(before) || is.na(after)) return("")
    if (before == after) return(paste0(". The number of protein groups did not change (", before, ")"))
    paste0(", reducing ", reportCounted(before, "protein group"), " to ",
        reportCounted(after, "unique protein identification"))
}

#' Peptide accession cleanup (DIA with limpa).
#' @noRd
reportPeptideAccessionText <- function(facts) {
    step <- reportStep(facts, "peptide_accession_cleaned")
    applied <- reportAccessionApplied(step)
    before <- reportCount(step$step$outcomes$protein_groups_before)
    after <- reportCount(step$step$outcomes$protein_groups_after)
    text <- if (isFALSE(applied)) {
        paste("Peptide accession cleanup made no change: no protein sequence (FASTA) information was available to it.")
    } else if (isTRUE(applied)) paste0("One protein accession was chosen per protein group from the FASTA metadata ",
        "and duplicate peptides of a resolved group were aggregated",
        if (!is.na(before) && !is.na(after)) sprintf(" (protein groups: %d before, %d after)", before, after), ".") else
        "Whether peptide accession cleanup changed the protein identifiers is not recorded for this analysis."
    reportStepText(facts, "peptide_accession_cleaned", text, "Peptide accession cleanup")
}

#' The peptide count filter on the quantified proteins (DIA with limpa).
#' @noRd
reportPeptideCountText <- function(facts, min_peptides, min_peptidoforms) {
    step <- reportStep(facts, "peptide_count_filtered")
    removed <- reportCount(step$step$outcomes$proteins_removed)
    after <- reportCount(step$step$outcomes$proteins_after)
    reportStepText(facts, "peptide_count_filtered", paste0("Proteins were required to have at least ",
        reportValue(min_peptides), " unique peptide(s) and ", reportValue(min_peptidoforms),
        " peptidoform(s) to be considered for further analysis",
        if (!is.na(removed) && !is.na(after)) sprintf(" (%s removed, %d retained)",
            reportCounted(removed, "protein"), after), "."),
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
            paste(sprintf("'%s'", reportEscapeMarkdown(tables)), collapse = ", "), ".") else
            "No STRING result table is in the publication folder.")
}

#' The sequence database (FASTA) sentence. What the metadata was used for is said only when accession cleanup was run.
#' @param format,sequences The study parameters' FASTA format and number of sequences. @param cleanup_applied The
#'   saved "Cleanup Applied" value.
#' @noRd
reportFastaText <- function(facts, format = NULL, sequences = NULL, cleanup_applied = NULL) {
    known <- function(value) length(value) == 1L && !is.na(value) && !as.character(value) %in% c("", "N/A", "NA")
    if (!known(format)) return("The sequence database (FASTA) used for this analysis is not recorded.")
    step <- reportStep(facts, "protein_accession_cleaned")
    used <- !isFALSE(step$applied) && isTRUE(reportAccessionApplied(step, cleanup_applied))
    size <- if (known(sequences)) paste0(" containing ", sequences, " sequences")
    if (identical(as.character(format), "standard_uniprot")) {
        return(paste0("Protein annotation (evidence levels, reviewed status, gene names and isoform information) was ",
            "read from the headers of the supplied FASTA file, which are in the standard UniProt format",
            if (known(sequences)) paste0("; the file holds ", sequences, " sequences"), ".", if (used)
                " This annotation was used to choose one accession per protein group during accession cleanup."))
    }
    paste0("Protein annotation was taken from the supplied ", format, " FASTA file", size, ". Comprehensive UniProt ",
        "metadata (protein evidence levels, reviewed status) was not available for this reference database.",
        if (used) " Accessions were chosen mainly by sequence length and alphabetical order.")
}

#' The analysis record beside a report.
#' @param source_dir The omic's source directory, or NULL.
#' @return The record, or NULL when there is none that can be read.
#' @noRd
reportReadRecord <- function(source_dir) {
    path <- if (is.null(source_dir)) "" else file.path(source_dir, "analysis_record.json")
    if (!nzchar(path) || !file.exists(path)) return(NULL)
    tryCatch(jsonlite::read_json(path, simplifyVector = FALSE), error = function(e) NULL, warning = function(w) NULL)
}

#' The methods sentence of the run's RUV design. A readable record decides alone, so a sentence an earlier run left in
#' study_parameters.txt is never used; without a record the file's sentence stands.
#' @param source_dir The omic's source directory. @param file_text The sentence study_parameters.txt holds, or NULL.
#' @return The sentence, or NULL when the run had no such design.
#' @noRd
reportRuvDesignMethods <- function(source_dir, file_text = NULL) {
    record <- reportReadRecord(source_dir)
    if (is.null(record)) return(file_text)
    workflowRuvDesignSummary(record)$methods
}

#' The declared RUV design of a record's last RUV step.
#' @param steps The record's steps. @param model The record's differential analysis model, or NULL.
#' @return NULL without a declared design; else `list(design, k)`, `k` the factors (named by assay where there are
#'   assays), 0 where the model tested the normalised matrix.
#' @noRd
reportDeclaredRuv <- function(steps, model = NULL) {
    steps <- Filter(function(step) isTRUE(step$operation %in%
        c("normalization-ruv", "protein_ruv_covariates", "lipid_ruv", "metab_ruv")), steps)
    if (!length(steps)) return(NULL)
    step <- steps[[length(steps)]]
    o <- step$outcomes
    design <- unlist(o$ruv_design)
    if (!length(design)) {
        parameter <- Filter(function(p) identical(p$name, "ruv_design"), step$parameters)
        if (length(parameter)) design <- unlist(tryCatch(decodeWorkflowRecordValue(parameter[[1L]]$value), error = function(e) NULL))
    }
    if (!reportRecorded(design)) return(NULL)
    k <- o[["ruv_k_per_assay"]] %||% o[["best_k"]] %||% o[["k_per_assay"]] %||% o[["ruv_k"]] %||% o[["k"]]
    k <- vapply(as.list(k), function(x) {
        x <- unlist(x)
        if (length(x) == 1L && is.numeric(x)) as.numeric(x) else NA_real_
    }, numeric(1L))
    if (identical(unlist(model$tested_matrix), "normalised")) k <- 0
    c(list(design = as.character(design), k = if (length(k)) k), if (design %in% RUV_BATCH_DESIGNS) list(batch = TRUE))
}

#' The printed model formula with the batch of a batch design, for a record whose formula does not hold it (lipid and
#' metabolite record the formula as typed; their test adds the batch). Text only: nothing recorded changes.
#' @param formula The recorded formula.
#' @param declared The record's declared RUV design, or NULL.
#' @noRd
reportBatchFormula <- function(formula, declared) {
    if (!isTRUE(declared$batch)) return(formula)
    vapply(formula, function(f) if ("batch" %in% all.vars(stats::as.formula(f))) f else paste(f, "+ batch"), "",
        USE.NAMES = FALSE)
}

#' The protein count after RUV-III. A declared design with factors tested the uncorrected values, and is described so;
#' otherwise the sentence of earlier versions.
#' @param count The proteins of the table after RUV.
#' @param tested The proteins the differential analysis tested, or NA.
#' @noRd
reportRuvProteinCountText <- function(declared, count, da_present = TRUE, tested = NA) {
    # The count for the differential analysis is the number tested. With factors in the model the table after RUV is not
    # the tested one, so without that number no count is given.
    if (da_present) {
        if (!is.na(tested)) count <- tested
        else if (!is.null(declared) && reportRuvFactorsInModel(declared)) {
            return(" The uncorrected values were tested, with the factors in the model.")
        }
    }
    remained <- paste0(reportCounted(count, "protein"), " remained")
    for_da <- if (da_present) " for differential abundance analysis." else "."
    if (is.null(declared) || !reportRuvFactorsInModel(declared)) {
        return(paste0(" Following RUV-III batch correction and subsequent missing value cleanup, ", remained, for_da))
    }
    paste0(" After the unwanted factors were estimated with RUV-III and missing values were cleaned up, ", remained, for_da,
        if (da_present) " Their uncorrected values were tested, with the factors in the model.")
}

#' Whether the declared design put RUV factors into the model; TRUE when the number of factors is not recorded.
#' @noRd
reportRuvFactorsInModel <- function(declared) {
    if (is.null(declared) || identical(declared$design, "none")) return(FALSE)
    k <- declared$k
    !(length(k) && !anyNA(k) && all(k == 0))
}

#' The words for the matrix the differential abundance model was fitted to, by what was applied to it.
#' @param declared The record's declared RUV design (`design`, per-assay `k`), or NULL.
#' @param ruv_applied TRUE, FALSE or not recorded.
#' @noRd
reportDaMatrixText <- function(declared, ruv_applied, norm_method, per_assay = FALSE) {
    base <- if (!reportRecorded(norm_method)) "the abundance matrix" else if (identical(as.character(norm_method), "none"))
        "the abundance matrix without between-sample normalisation" else "the normalised abundance matrix"
    if (!is.null(declared)) {
        if (identical(declared$design, "none")) return(paste0("on ", base, ", with no RUV factors (the declared RUV design 'none')"))
        if (!reportRuvFactorsInModel(declared)) return(paste0("on ", base, ", with no RUV factors (",
            if (identical(declared$design, "batch_in_model")) "none were asked for" else "none was estimated under the chosen RUV design",
            if (isTRUE(declared$batch)) "; the batch entered in the design is in the model", ")"))
        k <- declared$k
        k_text <- if (!is.null(names(k)) && !all(is.na(k))) paste0(" (", paste0(names(k), ": ", k, ifelse(k %in% 1, " factor", " factors"), collapse = "; "), ")") else ""
        return(paste0("on the uncorrected abundance matrix, with ", if (per_assay) "each assay's" else "the",
            " RUV factors as covariates in the model", k_text))
    }
    if (isTRUE(as.logical(ruv_applied))) return("using the RUV-III corrected abundance matrix")
    if (isFALSE(as.logical(ruv_applied))) return(paste0("using ", base, ", with no RUV-III correction"))
    paste0("using ", base, " (whether RUV-III correction was applied is not recorded)")
}

#' The source-code fields of study_parameters.txt, only those that hold a value; empty when none does.
#' @noRd
reportGitText <- function(numbers) {
    fields <- c(Branch = "branch", "Source code id" = "commit", "Git Timestamp" = "git_timestamp")
    values <- lapply(fields, function(field) numbers[[field]])
    values <- values[vapply(values, function(value) length(value) == 1L && reportRecorded(value), logical(1))]
    if (!length(values)) return("")
    repository <- numbers$repository
    if (length(repository) == 1L && reportRecorded(repository)) values <- c(list(Repository = repository), values)
    paste0(paste0(names(values), ": ", unlist(values), "  \n", collapse = ""))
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
