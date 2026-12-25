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

#' The formula the next transcriptomics fit uses, or NULL before the normalisation has made its design.
#' @noRd
trxDaFittedFormula <- function(manager) {
    tryCatch(withWorkflowStateScope(manager, function() {
        realised <- trxRealisedFormula(manager, getWorkflowStateReference(manager))
        if (grepl("W_", realised, fixed = TRUE) || trxDaStateHasRuvsStep(manager, getWorkflowStateReference(manager))) realised
    }), error = function(error) NULL)
}

#' The realised formula and model text of the head (metadata only). KIT-186: a head without W columns shows its formula
#' when its record carries the RUVs step's product (design none, or a k of 0); only then is that product read.
#' @noRd
trxDaModelText <- function(workflowData, da_test = NULL) {
    manager <- workflowData$state_manager
    formula <- trxDaFittedFormula(manager)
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

#' The smaller group of a contrast from which the DA step recommends a test and shows the notice (KIT-407; KIT-426: the one
#' threshold of VAL-958, so that the notice and the pre-selection cannot drift apart; a changed boundary is this constant and the
#' text of the notices).
#' @noRd
TRX_DA_TEST_NOTICE_MIN_GROUP <- 20L

#' The test the DA step recommends and pre-selects for a design (KIT-426, VAL-958). A contrast qualifies when its smaller group (the
#' smallest group among those it involves) has `boundary` or more samples. When every contrast qualifies: the Wilcoxon rank-sum
#' test, unless the rank test would be refused (`trxDaRankTestRefusals`, called here so that the pre-selection can never pick a test
#' the run refuses), then limma-voom. Otherwise, or with no contrasts: the edgeR quasi-likelihood test.
#' @param group_sizes Samples per group, named by group (after technical replicates are summed: the head design's rows).
#' @param entries The contrast entries. @param formula The model formula. @param boundary The smaller group's size that qualifies.
#' @return A list: `test`, `reason` ("few", "mixed", "rank", "adjustment" or "cannot_run") and `contrasts` (a data frame: `name`,
#'   `smaller`, `qualifies`).
#' @noRd
trxDaRecommendedTest <- function(group_sizes, entries, formula, boundary = TRX_DA_TEST_NOTICE_MIN_GROUP) {
    default <- daTestMethods()[[1L]]
    n <- if (is.null(entries)) 0L else nrow(entries)
    smaller <- vapply(seq_len(n), function(i) {
        involved <- trxDaContrastGroups(trxParseContrastEntry(entries$contrasts[[i]])$expr, names(group_sizes))
        if (length(involved)) as.integer(min(group_sizes[involved])) else 0L
    }, integer(1))
    contrasts <- data.frame(name = if (n) as.character(entries$friendly_names) else character(), smaller = smaller,
        qualifies = smaller >= boundary, stringsAsFactors = FALSE)
    result <- function(test, reason) list(test = test, reason = reason, contrasts = contrasts)
    if (!any(contrasts$qualifies)) return(result(default, "few"))
    if (!all(contrasts$qualifies)) return(result(default, "mixed"))
    if (!length(trxDaRankTestRefusals(group_sizes, entries, formula))) return(result("wilcoxon", "rank"))
    result("limma_voom", if (length(trxDaAdjustmentTerms(formula))) "adjustment" else "cannot_run")
}

#' The test named inside a sentence (KIT-426 DRAFT): "the edgeR test", "limma-voom", "the Wilcoxon rank-sum test".
#' @noRd
trxDaTestPhrase <- function(test) switch(daTestMethod(test), edgeR_QL = "the edgeR test", limma_voom = "limma-voom",
    wilcoxon = "the Wilcoxon rank-sum test")

#' The sentences of the notices. DRAFT WORDING FOR THE OWNER (KIT-426; WORDING-093 rows 452 to 464).
#' @noRd
trxDaNoticeSentences <- function(boundary = TRX_DA_TEST_NOTICE_MIN_GROUP) list(
    replicates = paste("This counts each run in your design as a separate biological sample (a different person, animal or culture),",
        "unless you marked runs as technical replicates of one sample. If repeat runs of the same sample are not marked, the count is",
        "too high."),
    li = paste("A 2022 study of large human population data sets (Li and colleagues, Genome Biology 23:79,",
        "doi:10.1186/s13059-022-02648-4) found that edgeR, DESeq2 and limma-voom often reported more such genes than they should,",
        "and recommended the Wilcoxon rank-sum test."),
    check = paste("In a second check we ran, on one study of 100 patients (50 per group) with the group labels shuffled 200 times so",
        "that no gene truly differs, the edgeR test reported at least one gene as different in 175 shuffles, limma-voom in 7 and the",
        "Wilcoxon rank-sum test in 5; up to about 10 are expected by chance."),
    thin = "At 20 samples per group the evidence is thin: one study, one set of shuffles.",
    edger = sprintf("With %d or more samples in each group, the edgeR test can report genes as different when they are not.",
        as.integer(boundary)))

#' The reason line or one-line recommendation shown when the selected test is not the edgeR test, and the notice shown when it is
#' (KIT-426, VAL-958; the table of the ticket). One list: `lines` and the `role` of the tags (a reason line is announced: "status").
#' @param recommended The result of `trxDaRecommendedTest`. @param test The selected test. @param boundary The threshold.
#' @return A list: `lines` (a character vector, empty when nothing is shown) and `role`.
#' @noRd
trxDaNoticeContent <- function(recommended, test, boundary = TRX_DA_TEST_NOTICE_MIN_GROUP) {
    test <- daTestMethod(test)
    said <- trxDaNoticeSentences(boundary)
    contrasts <- recommended$contrasts
    quote_all <- function(x) paste0("\"", x, "\"", collapse = ", ")
    nothing <- list(lines = character(), role = "note")
    if (identical(recommended$reason, "few")) return(nothing)
    if (identical(test, daTestMethods()[[1L]])) {
        if (identical(recommended$reason, "mixed")) {
            hit <- contrasts[contrasts$qualifies, , drop = FALSE]
            listing <- paste0("\"", hit$name, "\" (the smaller has ", hit$smaller, ")", collapse = ", ")
            return(list(role = "note", lines = paste(
                sprintf("Comparisons with %d or more samples in their smaller group: %s. Comparisons with fewer: %s.", as.integer(boundary),
                    listing, quote_all(contrasts$name[!contrasts$qualifies])),
                "One test is used for all comparisons in a run, so the edgeR test stays selected.",
                sprintf("For the comparisons with %d or more samples, the edgeR test can report genes as different when they are not.",
                    as.integer(boundary)),
                said$li, said$check, said$thin, said$replicates)))
        }
        return(list(role = "note", lines = paste(said$edger, said$li, said$check, said$thin,
            sprintf("For this design the app recommends %s.", trxDaTestPhrase(recommended$test)),
            "All tests stay available, and your choice is kept while you work.", said$replicates)))
    }
    if (identical(recommended$reason, "mixed")) {
        return(list(role = "note", lines = paste(sprintf(paste("Some comparisons have fewer than %d samples in their smaller group, so the app",
            "recommends the edgeR test for this design."), as.integer(boundary)), said$replicates)))
    }
    if (!identical(test, recommended$test)) {
        return(list(role = "note", lines = paste(sprintf("For this design the app recommends %s.", trxDaTestPhrase(recommended$test)),
            said$replicates)))
    }
    reason <- switch(recommended$reason,
        rank = paste("We selected the Wilcoxon rank-sum test, as recommended for large studies by Li and colleagues (Genome Biology 2022),",
            sprintf("because every comparison has at least %d samples in its smaller group.", as.integer(boundary)),
            "In a second check we ran, on 100 patients (50 per group) with the group labels shuffled 200 times, the edgeR test reported",
            "at least one gene as different in 175 shuffles and the Wilcoxon rank-sum test in 5; at 20 samples per group the evidence",
            "is thin."),
        adjustment = paste("We selected limma-voom because",
            sprintf("every comparison has at least %d samples in its smaller group", as.integer(boundary)),
            "and your model includes a batch or the unwanted factors from the normalisation, which the Wilcoxon rank-sum test cannot",
            "include. No check of false results was made with these in the model. In a second check we ran, on 100 patients (50 per",
            "group) with the group labels shuffled 200 times and no batch or unwanted factors, the edgeR test reported at least one gene",
            "as different in 175 shuffles and limma-voom in 7; at 20 samples per group the evidence is thin."),
        cannot_run = paste("We selected limma-voom because",
            sprintf("every comparison has at least %d samples in its smaller group,", as.integer(boundary)),
            "and at least one comparison is not a plain difference between two groups, which the Wilcoxon rank-sum test cannot do.",
            "In a second check we ran, on 100 patients (50 per group) with the group labels shuffled 200 times, the edgeR test",
            "reported at least one gene as different in 175 shuffles and limma-voom in 7; at 20 samples per group the evidence is thin."))
    list(role = "status", lines = paste(reason, "You can change it.", said$replicates))
}

#' The notice of the DA step on the edgeR quasi-likelihood test (KIT-407, VAL-925; KIT-426, VAL-958): shown only with that test
#' selected, from the recommendation for the design. For every comparison qualifying: the full notice, ending with the test the
#' app recommends; for some: the mixed notice, naming the comparisons on each side; for none, nothing. DRAFT WORDING FOR THE OWNER.
#' @param group_sizes Samples per group, named by group.
#' @param entries The contrast entries (`contrasts`, `friendly_names`; `trxContrastsTable`).
#' @param test The selected test.
#' @param boundary The smaller group's size from which a comparison qualifies.
#' @param formula The model formula (the default: no adjustment term).
#' @return A character vector, empty when nothing is shown.
#' @noRd
trxDaTestNoticeLines <- function(group_sizes, entries, test = NULL, boundary = TRX_DA_TEST_NOTICE_MIN_GROUP, formula = "~ 0 + group") {
    if (!identical(daTestMethod(test), daTestMethods()[[1L]]) || !length(group_sizes) || is.null(entries) || !nrow(entries)) return(character())
    trxDaNoticeContent(trxDaRecommendedTest(group_sizes, entries, formula, boundary), test, boundary)$lines
}

#' The realised formula of the head (the model the run uses), or NULL when it cannot be read.
#' @noRd
trxDaReadFormula <- function(workflowData) {
    manager <- workflowData$state_manager
    tryCatch(withWorkflowStateScope(manager, function() trxRealisedFormula(manager, getWorkflowStateReference(manager))),
        error = function(error) NULL)
}

#' The recommendation for the head's design and the tab's contrasts (KIT-426), or NULL when no head is normalised or its formula
#' cannot be read: then nothing is recommended and nothing is sent. No contrasts chosen: the edgeR test.
#' @noRd
trxDaRecommendation <- function(workflowData, formula = trxDaReadFormula(workflowData)) {
    meta <- trxDaReadMetadata(workflowData)
    if (is.null(meta) || is.null(formula)) return(NULL)
    contrasts <- workflowData$contrasts_tbl
    tryCatch({
        sizes <- table(as.character(omicsOrdinaryRows(meta$design_matrix)[[meta$slots$group_id]])) # VAL-1257
        trxDaRecommendedTest(stats::setNames(as.integer(sizes), names(sizes)),
            if (!is.null(contrasts) && nrow(contrasts)) trxDaContrastEntries(contrasts, names(sizes)), formula)
    }, error = function(error) {
        logger::log_warn(sprintf("   no test is recommended: %s", conditionMessage(error)))
        NULL
    })
}

#' The notice's tags for the tab: the notice or reason line for the head's design, the tab's contrasts and the selected test (the
#' table of `trxDaNoticeContent`).
#' @noRd
trxDaTestNoticeTags <- function(workflowData, test, formula = trxDaReadFormula(workflowData)) {
    contrasts <- workflowData$contrasts_tbl
    if (is.null(contrasts) || !nrow(contrasts)) return(NULL)
    recommended <- trxDaRecommendation(workflowData, formula)
    if (is.null(recommended)) return(NULL)
    content <- trxDaNoticeContent(recommended, test)
    # G2-29: the usual small study is told why the default is selected.
    if (identical(recommended$reason, "few") && identical(daTestMethod(test), daTestMethods()[[1L]]))
        content <- list(role = "note", lines = paste("The app selected the edgeR test because at least one comparison has fewer than",
            TRX_DA_TEST_NOTICE_MIN_GROUP, "samples in its smaller group. This test suits small studies."))
    if (!length(content$lines)) return(NULL)
    shiny::tags$div(class = "da-test-notice", role = content$role, lapply(content$lines, function(line) shiny::tags$p(line)))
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
        limma_voom = {
            # KIT-445: the sentence follows the record (a record made before names no moderation: eBayes' defaults).
            setting <- if (identical(as.character(unlist(model$voom_moderation)),
                workflowReplayRuleMarkers$voom_moderation$current)) "TRUE" else "FALSE"
            paste0("Differential expression was tested with limma-voom: counts were normalised with TMM factors, ",
                "precision weights were estimated with voom, the model was fitted with lmFit, and each contrast was tested ",
                sprintf("with a moderated t-test (eBayes, trend = %s, robust = %s) on that one fit.", setting, setting))
        },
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
    sizes <- table(as.character(omicsOrdinaryRows(meta$design_matrix)[[meta$slots$group_id]])) # VAL-1257
    lines <- trxDaRankTestRefusals(stats::setNames(as.integer(sizes), names(sizes)), trxDaContrastEntries(contrasts, names(sizes)),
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
trxDaContrastEntries <- function(contrastsTbl, groups = NULL) {
    entries <- if ("full_format" %in% names(contrastsTbl)) contrastsTbl$full_format else contrastsTbl$contrasts
    # A group whose own name starts with "group" looks prefixed: the design's groups say which reading is meant.
    entries <- vapply(as.character(entries), function(entry) {
        head <- if (grepl("=", entry, fixed = TRUE)) sub("=.*$", "=", entry) else ""
        sides <- omicsDesignContrastGroups(sub("^[^=]*=", "", entry), groups)
        if (is.null(sides)) entry else paste0(head, "group", sides[[1L]], "-group", sides[[2L]])
    }, "", USE.NAMES = FALSE)
    # G1-05: a design saved while the formula box took any text holds bare comparisons ("KO-WT"), which the fixed model
    # does not know; they are read as the same groups' coefficients.
    # Only the builder's own unspaced `A-B` is bare; an expression written with spaces, brackets or sums is left as it is.
    entries <- sub("^((?:[^=]*=)?)(?!group)([^-=+*/() ]+)-(?!group)([^-=+*/() ]+)$", "\\1group\\2-group\\3",
        as.character(entries), perl = TRUE)
    trxContrastsTable(entries)
}

#' The contrast entry of a contrast name (the tab's selectors show names; the results are keyed by entry).
#' @noRd
trxDaContrastEntry <- function(workflowData, name) {
    entries <- trxDaContrastEntries(workflowData$contrasts_tbl, workflowData$design_matrix$group)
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
