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

# KIT-106 D2: the transcriptomics DA tab's core functions, moved unchanged with their names from R/mod_trx_da.R (at
# 2269a45f), which W3 deletes: the model text, the RUVs head's metadata, the contrast entries the binding reads, the static
# volcano and the export's report. The DA tab's configuration names them (`da$model$text`, `da$source$read_metadata`,
# `da$contrast_entries`, `da$contrast_entry`, `da$views$static_volcano$plot`, `da$run$export_report`).

#' The realised formula and model text of the head (metadata only). KIT-186: a head without W columns shows its formula
#' when its record carries the RUVs step's product (design none, or a k of 0); only then is that product read.
#' @noRd
trxDaModelText <- function(workflowData, da_test = NULL) {
    manager <- workflowData$state_manager
    formula <- tryCatch(withWorkflowStateScope(manager, function() {
        realised <- trxRealisedFormula(manager, getWorkflowStateReference(manager))
        if (grepl("W_", realised, fixed = TRUE) || trxDaStateHasRuvsStep(manager, getWorkflowStateReference(manager))) realised
    }), error = function(error) NULL)
    if (is.null(formula)) return("Run the normalisation first; the model is built from its design.")
    terms <- trimws(strsplit(sub("^~ 0 \\+ ", "", formula), "+", fixed = TRUE)[[1L]])
    factors <- sum(grepl("^W_[0-9]+$", terms))
    batch <- setdiff(terms, c("group", terms[grepl("^W_[0-9]+$", terms)]))
    adjusted <- c(if (factors > 0L) sprintf("%d unwanted factor%s", factors, if (factors == 1L) "" else "s"),
        if (length(batch)) "the batch")
    sentence <- paste0("Each gene's counts are compared between groups",
        if (length(adjusted)) paste0(", adjusting for ", paste(adjusted, collapse = " and ")), ".")
    paste(c(sentence, paste("Model:", formula), paste("Test:", trxDaTestText(da_test)),
        "False discovery rate: Benjamini-Hochberg"), collapse = "\n")
}

#' The smaller group of a contrast from which the DA step shows the notice on the default test (KIT-407; provisional, KIT-406
#' part B sets the boundary: a changed boundary is this constant and the text of `trxDaTestNoticeLines`).
#' @noRd
TRX_DA_TEST_NOTICE_MIN_GROUP <- 20L

#' The notice of the DA step, one line per contrast whose smaller group has `TRX_DA_TEST_NOTICE_MIN_GROUP` or more samples,
#' shown only with the default test selected (KIT-407, VAL-925). It names the contrast, is worded on the smaller group of that
#' contrast, and changes nothing. DRAFT WORDING FOR THE OWNER.
#' @param group_sizes Samples per group, named by group.
#' @param entries The contrast entries (`contrasts`, `friendly_names`; `trxContrastsTable`).
#' @param test The selected test.
#' @param boundary The smaller group's size from which the notice is shown.
#' @return A character vector, empty when nothing is shown.
#' @noRd
trxDaTestNoticeLines <- function(group_sizes, entries, test = NULL, boundary = TRX_DA_TEST_NOTICE_MIN_GROUP) {
    if (!identical(daTestMethod(test), daTestMethods()[[1L]]) || !length(group_sizes) || is.null(entries) || !nrow(entries)) return(character())
    lines <- vapply(seq_len(nrow(entries)), function(i) {
        involved <- trxDaContrastGroups(trxParseContrastEntry(entries$contrasts[[i]])$expr, names(group_sizes))
        smaller <- if (length(involved)) min(group_sizes[involved]) else 0L
        if (smaller < boundary) return(NA_character_)
        sprintf(paste("In the comparison \"%s\", both groups have %d or more samples (the smaller has %d). In a check on 100 patients",
            "with shuffled group labels the pre-selected test reported at least one gene in 83 of 100 shuffles, where about 5 are",
            "expected; limma-voom and the Wilcoxon rank-sum test did so in 2 of 100. The false results were concentrated in genes",
            "where one sample holds a large part of the gene's total count. Consider limma-voom for this comparison, or run both",
            "and compare."),
            entries$friendly_names[[i]], as.integer(boundary), as.integer(smaller))
    }, character(1))
    lines[!is.na(lines)]
}

#' The notice's tags for the tab: the lines of `trxDaTestNoticeLines` on the head's design and the tab's contrasts and test.
#' @noRd
trxDaTestNoticeTags <- function(workflowData, test) {
    meta <- trxDaReadMetadata(workflowData)
    contrasts <- workflowData$contrasts_tbl
    if (is.null(meta) || is.null(contrasts) || !nrow(contrasts)) return(NULL)
    sizes <- table(as.character(meta$design_matrix[[meta$slots$group_id]]))
    lines <- trxDaTestNoticeLines(stats::setNames(as.integer(sizes), names(sizes)), trxDaContrastEntries(contrasts), test)
    if (!length(lines)) return(NULL)
    shiny::tags$div(class = "da-test-notice", role = "note", lapply(lines, function(line) shiny::tags$p(line)))
}

#' The test's line of the model text (KIT-407). DRAFT WORDING FOR THE OWNER.
#' @noRd
trxDaTestText <- function(test = NULL) {
    switch(daTestMethod(test), edgeR_QL = "edgeR quasi-likelihood F-test", limma_voom = "limma-voom (moderated t-test)",
        wilcoxon = "Wilcoxon rank-sum test")
}

#' The report's sentence on the test that ran (KIT-407, R-01), from the DA record's `model$model`. The default's sentence is the
#' report's earlier text, byte for byte. DRAFT WORDING FOR THE OWNER (the two other sentences).
#' @param model The record's DA model (`da$model`).
#' @noRd
trxDaReportMethodSentence <- function(model) {
    switch(daTestMethod(model$model),
        limma_voom = paste0("Differential expression was tested with limma-voom: counts were normalised with TMM factors, ",
            "precision weights were estimated with voom, the model was fitted with lmFit, and each contrast was tested ",
            "with a moderated t-test (eBayes, trend = FALSE, robust = FALSE) on that one fit."),
        wilcoxon = paste0("Differential expression was tested with the Wilcoxon rank-sum test on TMM-normalised counts per million ",
            "(normal approximation with tie and continuity corrections); the fold change is the difference of the two groups' ",
            "mean log2 counts per million (prior count 2)."),
        paste0("Differential expression was tested with the edgeR quasi-likelihood F-test: dispersions were estimated with ",
            "estimateDisp (robust = TRUE), the model was fitted with glmQLFit (robust = TRUE), and each contrast was tested ",
            "with glmQLFTest on that one fit."))
}

#' The non-zero coefficients of a contrast expression, named by the groups they involve, or NULL when it cannot be read (KIT-407;
#' KIT-426 keeps the coefficients so that the rank test can check them).
#' @param expression The contrast's expression (`groupB - groupA`). @param groups The design's groups.
#' @noRd
trxDaContrastWeights <- function(expression, groups) {
    tryCatch({
        matrix <- limma::makeContrasts(contrasts = expression, levels = make.names(paste0("group", groups)))
        stats::setNames(matrix[matrix[, 1L] != 0, 1L], groups[matrix[, 1L] != 0])
    }, error = function(error) {
        logger::log_warn(sprintf("   the contrast '%s' could not be read for the test choice: %s", expression, conditionMessage(error)))
        NULL
    })
}

#' The groups a contrast expression involves (those with a non-zero coefficient), or NULL when it cannot be read (KIT-407).
#' @param expression The contrast's expression (`groupB - groupA`). @param groups The design's groups.
#' @noRd
trxDaContrastGroups <- function(expression, groups) {
    weights <- trxDaContrastWeights(expression, groups)
    if (!is.null(weights)) names(weights)
}

#' The model's terms other than the group (an unwanted factor `W_k`, the batch): what the rank test cannot include.
#' @noRd
trxDaAdjustmentTerms <- function(formula) setdiff(all.vars(stats::as.formula(formula)), "group")

#' The reasons the Wilcoxon rank-sum test cannot run each contrast (KIT-407, VAL-936): the contrast does not involve exactly two
#' groups, its two coefficients are not exactly +1 and -1 (KIT-426, R-04: the test reports the difference of the two groups' means,
#' which is the contrast's value only then), a group of the two has fewer than 8 samples, or the model holds adjustment terms
#' (unwanted factors, a batch). One sentence per failing contrast naming each failed condition. DRAFT WORDING FOR THE OWNER.
#' @param group_sizes Samples per group, named by group. @param entries The contrast entries. @param formula The model formula.
#' @return A character vector, empty when every contrast qualifies.
#' @noRd
trxDaRankTestRefusals <- function(group_sizes, entries, formula, boundary = TRX_DA_RANK_MIN_GROUP) {
    adjustment <- trxDaAdjustmentTerms(formula)
    lines <- vapply(seq_len(nrow(entries)), function(i) {
        weights <- trxDaContrastWeights(trxParseContrastEntry(entries$contrasts[[i]])$expr, names(group_sizes))
        involved <- names(weights)
        failed <- c(
            if (length(involved) != 2L) "the comparison does not involve exactly two groups",
            # KIT-426 DRAFT: the reason of the refusal when the two coefficients are not +1 and -1 (WORDING-093 row 463).
            if (length(involved) == 2L && !isTRUE(all.equal(sort(unname(weights)), c(-1, 1)))) {
                "the comparison is not a plain difference between two groups (one group minus another)"
            },
            if (length(involved) == 2L && any(group_sizes[involved] < boundary)) sprintf("fewer than %d samples in a group", as.integer(boundary)),
            if (length(adjustment)) sprintf("adjustment terms in the model (%s)", paste(adjustment, collapse = ", ")))
        if (!length(failed)) return(NA_character_)
        sprintf("The Wilcoxon rank-sum test cannot be used for the comparison \"%s\": %s.", entries$friendly_names[[i]],
            paste(failed, collapse = "; "))
    }, character(1))
    lines[!is.na(lines)]
}

#' The refusal of the rank test before the run starts (KIT-407): when the Wilcoxon rank-sum test is selected and any contrast
#' fails its rules, the run is refused with a classed condition (`da_rank_test_refused`) naming the contrasts, so that a run never
#' mixes tests. Nothing else is checked here.
#' @noRd
trxDaTestRefusal <- function(manager, source, settings, contrasts) {
    if (!identical(daTestMethod(settings$da_test), "wilcoxon")) return(invisible(NULL))
    meta <- readWorkflowOmicsMetadata(transcriptomicsDeclarationBinding, manager, source)
    sizes <- table(as.character(meta$design_matrix[[meta$slots$group_id]]))
    lines <- trxDaRankTestRefusals(stats::setNames(as.integer(sizes), names(sizes)), trxDaContrastEntries(contrasts),
        settings$formula_string)
    if (length(lines)) {
        stop(structure(class = c("da_rank_test_refused", "error", "condition"),
            list(message = paste(lines, collapse = "\n"), call = NULL)))
    }
    invisible(NULL)
}

#' The smallest group the rank test takes (KIT-407, VAL-936).
#' @noRd
TRX_DA_RANK_MIN_GROUP <- 8L

#' Whether a state's record carries the RUVs step's product (`trx_ruvs_science`), which only the normalisation's commit
#' attaches, whatever k (KIT-186). Read from the record's metadata; no matrix is hydrated.
#' @param manager The session's state owner.
#' @param reference The state's saved reference.
#' @return TRUE or FALSE.
#' @noRd
trxDaStateHasRuvsStep <- function(manager, reference) {
    withWorkflowStateScope(manager, function() {
        isSavedWorkflowReference(readWorkflowStateMetadata(manager, reference)$data$products$trx_ruvs_science)
    })
}

#' The head's metadata when it is a normalised state: its design has W columns, or its record carries the RUVs step's
#' product (design none, or a k of 0); NULL otherwise.
#' @noRd
trxDaReadMetadata <- function(workflowData) {
    meta <- tryCatch(readWorkflowOmicsMetadata(transcriptomicsDeclarationBinding, workflowData$state_manager), error = function(error) NULL)
    if (is.null(meta)) return(NULL)
    if (any(startsWith(names(meta$design_matrix), "W_"))) return(meta)
    if (trxDaStateHasRuvsStep(workflowData$state_manager, meta$reference)) meta else NULL
}

#' The contrasts the binding reads: the builder's `name=expression` entries (its `full_format`).
#' @noRd
trxDaContrastEntries <- function(contrastsTbl) {
    entries <- if ("full_format" %in% names(contrastsTbl)) contrastsTbl$full_format else contrastsTbl$contrasts
    trxContrastsTable(as.character(entries))
}

#' The contrast entry of a contrast name (the tab's selectors show names; the results are keyed by entry).
#' @noRd
trxDaContrastEntry <- function(workflowData, name) {
    entries <- trxDaContrastEntries(workflowData$contrasts_tbl)
    hit <- entries$contrasts[entries$friendly_names == name]
    if (length(hit)) hit[[1L]] else name
}

#' The static volcano of one contrast: KIT-093's renderer (the notebook's) at KIT-333: y is -log10 of the raw p-value, the colours and the
#' line follow FDR (BH) <
#' threshold; the +-1 logFC lines are decorative.
#' @noRd
trxDaStaticVolcano <- function(da_results_list, selected_contrast, selected_assay = NULL, da_q_val_thresh = 0.05, lfc_threshold = 1, ...) {
    shiny::req(da_results_list, selected_contrast)
    long <- da_results_list$da_genes_long
    trxVolcano(long[long$comparison == selected_contrast, , drop = FALSE], selected_contrast, fdr_thresh = da_q_val_thresh)$plot
}

#' The worker's DA publication in the words of the tab's report (`success`).
#' @noRd
trxDaExport <- function(export) {
    export$success <- isTRUE(export$saved)
    export
}
