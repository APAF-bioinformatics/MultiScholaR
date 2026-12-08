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
