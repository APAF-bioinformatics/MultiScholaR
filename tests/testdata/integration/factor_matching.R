# KIT-363 (KIT-349 O1): the one routine that matches trained factors to planted scores, with the threshold as an argument.
# KIT-363 passes 0.95; KIT-366 reuses it with its own threshold. Sourced by tests/testdata/integration/kit349_worker_run.R
# and by the tests; it draws no random number.
#
# Rule: each planted score takes its best trained factor (the largest absolute correlation) and is matched when that
# correlation is at least `threshold`. A trained factor matches at most one planted score: when two planted scores have the
# same best factor, the larger correlation keeps it and the other is not matched (it does not fall back to a second-best
# factor; `conflict` is TRUE for it). The columns of `trained` and the entries of `planted` are paired by sample name.

#' Match planted scores to trained factors from a matrix of absolute correlations.
#' @param r Matrix of absolute correlations, planted scores in rows, trained factors in columns (both named).
#' @param threshold A match needs |r| >= threshold.
#' @return A data frame, one row per planted score: `score`, `best_factor`, `abs_r` (with the best factor), `conflict`
#'   (the best factor went to a score with a larger correlation), `matched`, `factor` (the matched factor, NA otherwise).
matchAbsoluteCorrelations <- function(r, threshold) {
    stopifnot(is.matrix(r), is.numeric(threshold), length(threshold) == 1L, !is.na(threshold))
    r[is.na(r)] <- 0
    best <- apply(r, 1L, which.max)
    best_r <- r[cbind(seq_len(nrow(r)), best)]
    reaches <- best_r >= threshold
    conflict <- logical(nrow(r))
    for (j in unique(best[reaches])) {
        rows <- which(reaches & best == j)
        if (length(rows) > 1L) conflict[rows[-which.max(best_r[rows])]] <- TRUE
    }
    matched <- reaches & !conflict
    data.frame(score = rownames(r), best_factor = colnames(r)[best], abs_r = unname(best_r), conflict = conflict,
        matched = matched, factor = ifelse(matched, colnames(r)[best], NA_character_), stringsAsFactors = FALSE, row.names = NULL)
}

#' Match planted scores to trained factors.
#' @param planted Matrix of planted scores, samples in rows (row names are the sample names), scores in columns (named).
#' @param trained Matrix of trained factor values, samples in rows (row names), factors in columns (named).
#' @param threshold A match needs |r| >= threshold.
#' @return `list(table, r)`: the table of `matchAbsoluteCorrelations` and the matrix of absolute correlations (scores in
#'   rows). Stops when the two matrices share no sample name, so shuffled sample names fail to match rather than correlate by
#'   position.
matchFactorsToScores <- function(planted, trained, threshold) {
    stopifnot(!is.null(rownames(planted)), !is.null(rownames(trained)), !is.null(colnames(planted)), !is.null(colnames(trained)))
    samples <- intersect(rownames(planted), rownames(trained))
    if (length(samples) < 3L) stop("fewer than three sample names are shared by the planted scores and the trained factors")
    r <- abs(stats::cor(planted[samples, , drop = FALSE], trained[samples, , drop = FALSE], use = "pairwise.complete.obs"))
    list(table = matchAbsoluteCorrelations(r, threshold), r = r)
}
