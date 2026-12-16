# ----------------------------------------------------------------------------
# The significance method of the differential analysis (KIT-325, VAL-714)
# ----------------------------------------------------------------------------
# Benjamini-Hochberg adjusted p-values decide significance by default; Storey's q-value (qvalue package) is the
# option. Both columns are always in the results tables. Transcriptomics (edgeR's BH FDR) has no such choice.

#' The significance methods the differential analysis offers (the first is the default).
#' @noRd
daSignificanceMethods <- function() c("bh", "storey")

#' Normalise a significance method: NULL, NA or an empty value is the default (`"bh"`); an unknown one is refused.
#' @param method One of `daSignificanceMethods()`, or NULL.
#' @return One string.
#' @noRd
daSignificanceMethod <- function(method = NULL) {
  if (is.null(method) || !length(method) || is.na(method[[1L]]) || !nzchar(method[[1L]])) {
    return(daSignificanceMethods()[[1L]])
  }
  method <- tolower(as.character(method[[1L]]))
  if (!method %in% daSignificanceMethods()) {
    cli::cli_abort("the significance method must be one of {.val {daSignificanceMethods()}}, not {.val {method}}",
      class = "da_significance_method_invalid", call = NULL)
  }
  method
}

#' The results-table column that decides significance for a method.
#' @param method One of `daSignificanceMethods()`, or NULL for the default.
#' @param bh_column The Benjamini-Hochberg column's name in the omic's tables (proteomics `fdr_value_bh_adjustment`;
#'   lipidomics and metabolomics `fdr_value_bh`).
#' @return One column name.
#' @noRd
daSignificanceColumn <- function(method = NULL, bh_column = "fdr_value_bh_adjustment") {
  if (identical(daSignificanceMethod(method), "storey")) "fdr_qvalue" else bh_column
}

#' The plain-words name of the method that decided, for labels, notices, the report and the record.
#' DRAFT WORDING FOR THE OWNER.
#' @noRd
daSignificanceLabel <- function(method = NULL) {
  if (identical(daSignificanceMethod(method), "storey")) "Storey q-value" else "Benjamini-Hochberg adjusted p-value"
}

#' A short axis or column label for the deciding value (the volcano axis, the table header).
#' DRAFT WORDING FOR THE OWNER.
#' @noRd
daSignificanceShortLabel <- function(method = NULL) {
  if (identical(daSignificanceMethod(method), "storey")) "q-value (Storey)" else "adjusted p-value (BH)"
}

#' The y-axis label of the faceted proteomics volcano for the deciding column: the long-standing "-log10 q-value" for
#' Storey's column, the adjusted-p-value label otherwise (KIT-325, VAL-714). DRAFT WORDING FOR THE OWNER.
#' @noRd
daVolcanoYLabel <- function(column) {
  if (identical(daSignificanceMethodOfColumn(column), "storey")) "-log10 q-value" else paste("-log10", daSignificanceShortLabel("bh"))
}

#' The method a results list (or a manifest) was run with: `da_significance_method`, else the manifest's
#' `parameters$significance_method`. Results that record none were made before the method was a setting, when Storey's
#' q-value decided, so they read as `"storey"`; every new run records its method.
#' @noRd
daResultsSignificanceMethod <- function(results) {
  recorded <- results[["da_significance_method"]] %||% results[["parameters"]][["significance_method"]]
  if (is.null(recorded)) "storey" else daSignificanceMethod(recorded)
}

#' The selection list of the DA tab's setting: the plain label by method value.
#' DRAFT WORDING FOR THE OWNER.
#' @noRd
daSignificanceChoices <- function() {
  stats::setNames(daSignificanceMethods(), vapply(daSignificanceMethods(), daSignificanceLabel, character(1)))
}

#' The method that a deciding column belongs to (`fdr_qvalue` is Storey's; any other is a Benjamini-Hochberg column).
#' @noRd
daSignificanceMethodOfColumn <- function(column) {
  if (identical(as.character(column), "fdr_qvalue")) "storey" else "bh"
}

#' The column that decided significance in the DA tables an enrichment run reads (KIT-325, VAL-714)
#'
#' The DA tables are read from disk, so the method travels as an attribute of the `da_data` list
#' (`withDaSignificanceColumn`). A list with no attribute is a result made before the choice existed: Storey.
#' @param da_data The `da_data` slot of a `da_results_for_enrichment` object.
#' @return A column name.
#' @noRd
daEnrichmentColumn <- function(da_data) {
    attr(da_data, "significance_column", exact = TRUE) %||% "fdr_qvalue"
}

#' Mark the `da_data` of a `da_results_for_enrichment` object with the deciding column (KIT-325)
#' @noRd
withDaSignificanceColumn <- function(da_results, column) {
    attr(da_results@da_data, "significance_column") <- column
    da_results
}

#' The significance method a recorded DA replays with (KIT-325, VAL-714)
#'
#' A record that names no method was made when Storey's q-value decided, so it replays as Storey; a record that names
#' one replays with it.
#' @param recorded The `significance_method` parameter of the record, or NULL.
#' @return `"bh"` or `"storey"`.
#' @noRd
daReplayMethod <- function(recorded) {
    if (is.null(recorded) || length(recorded) == 0L || is.na(recorded[[1L]])) return("storey")
    daSignificanceMethod(recorded[[1L]])
}

# ----------------------------------------------------------------------------
# The test of the transcriptomics differential analysis (KIT-407, VAL-925)
# ----------------------------------------------------------------------------
# The edgeR quasi-likelihood F-test is the default. limma-voom and the Wilcoxon rank-sum test are offered beside it. The choice is a parameter of the
# transcriptomics DA declaration only (the binding's `test_choice` flag); the other omics have none (VAL-937).

#' The tests the transcriptomics differential analysis offers (the first is the default).
#' @noRd
daTestMethods <- function() c("edgeR_QL", "limma_voom", "wilcoxon")

#' Normalise a test: NULL, NA or an empty value is the default (`"edgeR_QL"`); an unknown one is refused.
#' A record or manifest that names no test was made with the edgeR quasi-likelihood test, so this is also its replay rule
#' (the opposite sense of `daReplayMethod`, which maps a missing method to Storey).
#' @param test One of `daTestMethods()`, or NULL.
#' @return One string.
#' @noRd
daTestMethod <- function(test = NULL) {
  if (is.null(test) || !length(test) || is.na(test[[1L]]) || !nzchar(test[[1L]])) {
    return(daTestMethods()[[1L]])
  }
  test <- as.character(test[[1L]])
  if (!test %in% daTestMethods()) {
    cli::cli_abort("the differential test must be one of {.val {daTestMethods()}}, not {.val {test}}",
      class = "da_test_invalid", call = NULL)
  }
  test
}

#' The test a recorded transcriptomics DA replays with: a record that names none replays as the edgeR quasi-likelihood test.
#' @param recorded The `da_test` parameter of the record, or NULL.
#' @return One of `daTestMethods()`.
#' @noRd
daReplayTest <- function(recorded) daTestMethod(recorded)

#' The plain-words name of a test, for the selector, the model text and the record. DRAFT WORDING FOR THE OWNER.
#' @noRd
daTestLabel <- function(test = NULL) {
  switch(daTestMethod(test), edgeR_QL = "edgeR quasi-likelihood F-test", limma_voom = "limma-voom",
    wilcoxon = "Wilcoxon rank-sum test")
}

#' The selection list of the DA tab's test setting: the plain label by test value. DRAFT WORDING FOR THE OWNER.
#' @noRd
daTestChoices <- function() stats::setNames(daTestMethods(), vapply(daTestMethods(), daTestLabel, character(1)))

#' What each test is, with its assumption and the limits of the check made on it (KIT-362: one cohort of 100 patients,
#' groups only, 100 label permutations per test). DRAFT WORDING FOR THE OWNER.
#' @return A named character vector, one entry per test.
#' @noRd
daTestHelp <- function() {
  # KIT-426 DRAFT (WORDING-093 rows 459 to 461): the help is built with the screen and cannot know the design, so each test says when
  # the app pre-selects it; the figures are those of a first check of 100 shuffles (the notice carries a second check of 200).
  c(edgeR_QL = paste("edgeR quasi-likelihood F-test (pre-selected when a comparison has fewer than 20 samples in its smaller",
      "group). Models the read counts with a negative binomial distribution. Suited to studies with few samples per group. Limit:",
      "when groups are large, one sample with a very large count in a gene can produce a false result for that gene. In a first",
      "check of 100 shuffles, on a study of 100 patients (50 per group) with the group labels shuffled, this test reported at",
      "least one gene in 83 of 100 shuffles; about 5 of 100 are expected."),
    limma_voom = paste("limma-voom (pre-selected when every comparison has 20 or more samples in its smaller group and the model",
      "has a batch or unwanted factors, or a comparison is not a plain difference between two groups). Analyses log2 counts per",
      "million and gives each observation a weight according to how precise it is expected to be. A single extreme count has less",
      "influence. Accepts the same designs as the test above. In the same first check, which used groups only and no adjustment",
      "for batch or unwanted variation, it reported at least one gene in 2 of 100 shuffles. How many true differences it finds on",
      "such data has not been measured here, and no error or detection rate was measured when batch or unwanted-variation terms",
      "are in the model."),
    wilcoxon = paste("Wilcoxon rank-sum test (pre-selected when every comparison has 20 or more samples in its smaller group, every",
      "comparison is a plain difference between two groups, and the model has no batch or unwanted factor). Compares the ranks of",
      "the normalised counts between two groups and assumes nothing about their distribution. Available for a comparison that is",
      "a plain difference between two groups (one group minus another) with at least 8 samples each (in a study with more groups,",
      "for any pair of them) and no adjustment for batch or unwanted variation, because it cannot include them. With few samples",
      "it cannot reach small p-values (with 8 per group the smallest possible p-value is about 0.0009). The fold change shown is",
      "the difference between the two groups' average log2 counts per million. In the first check on shuffled labels (groups only,",
      "no adjustment) it reported at least one gene in 2 of 100 shuffles."))
}
