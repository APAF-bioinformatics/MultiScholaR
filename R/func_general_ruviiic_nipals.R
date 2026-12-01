# RUV-III-C with missing values: the unwanted-variation directions are estimated from the NIPALS-filled matrix.
#
# Derived from the R reference implementation of the RUVIIIC package, version 1.0.19 (file R/RUVIII_C_Varying.R,
# function RUVIIIC_Varying_R, SHA-256 6809fe96aa00946c40a7413becd8ba911e70958987c6fb19daac9a103e9314ab), with one
# marked change (KIT-210 candidate C7, KIT-301): the cross-product that gives the directions is formed from
# `imputeNipalsMatrix()` of the runs and features that have a value, in place of the matrix with every missing value
# set to 0. Targets, controls, alpha, W and the corrected values are taken from the observed values as upstream does.
# The code follows the KIT-210 reference (docs/qa/workflow-execution/kit/kit-210/ruviiic-ref210.R, directions = "nipals"),
# including its marked change (2): upstream's `ncol(Msubset) < 2 || nrow(Msubset) < 2 ||` condition is not part of the rule,
# so that a feature observed in one replicate set is corrected as the compiled routine corrects it.
# The compiled routine of the package is still used for every matrix that needs no fill (see `ruvIIICNeedsFill()`).
#
# Copyright (c) 2020 Children's Medical Research Institute
#
# MIT License
#
# Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
# documentation files (the "Software"), to deal in the Software without restriction, including without limitation the
# rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
# permit persons to whom the Software is furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all copies or substantial portions of the
# Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE
# WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
# COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
# OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
#
# Upstream authors: Rohan Shah, Sean Peters, Qing Zhong.

#' Does RUV-III-C need a fill for this matrix?
#'
#' A fill is needed only when `k` is at least 1 and a run or feature that has a value has a missing cell. A matrix whose
#' only missing values are whole runs or whole features, and every `k` below 1, are handled by the compiled routine as
#' before: there the zero-filled and the filled cross-products give the same directions.
#'
#' @param Y Numeric matrix, runs in rows and features in columns, `NA` for missing values.
#' @param k The number of unwanted factors as the caller passes it to the routine.
#' @return `TRUE` or `FALSE`.
#' @noRd
ruvIIICNeedsFill <- function(Y, k) {
  if (is.null(k) || length(k) != 1L || is.na(k) || !is.numeric(k) || k < 1) {
    return(FALSE)
  }
  observed <- !is.na(Y)
  has_value_run <- rowSums(observed) > 0L
  has_value_feature <- colSums(observed) > 0L
  any(!observed[has_value_run, has_value_feature, drop = FALSE])
}

#' RUV-III-C for a matrix with missing values, directions from the NIPALS-filled matrix
#'
#' Only the missing-data algorithm; the caller dispatches to `RUVIIIC::RUVIII_C_Varying()` when
#' `ruvIIICNeedsFill()` is `FALSE`. Per target feature, the runs where it is observed and the potential controls observed
#' on all of those runs are used, as in the compiled routine; a target with fewer than `k` residual dimensions or
#' controls is not corrected. Missing cells, targets not corrected and targets of a failed pattern are `NaN`, as the
#' compiled routine writes them.
#'
#' @param k Number of unwanted factors.
#' @param Y Runs-by-features numeric matrix with `NA` for missing values; row names required.
#' @param M Replicate matrix (runs by replicate sets, no intercept), one row per run of `Y`.
#' @param toCorrect Names of the features to correct.
#' @param potentialControls Names of the features that may serve as controls.
#' @param ncomp Number of NIPALS components of the fill.
#' @return A runs-by-`toCorrect` matrix.
#' @noRd
ruvIIICCorrect <- function(k, Y, M, toCorrect, potentialControls, ncomp) {
  stopifnot(
    is.matrix(Y), is.matrix(M), nrow(M) == nrow(Y), !is.null(rownames(Y)), k >= 1, k < nrow(Y),
    k <= length(potentialControls), !anyDuplicated(potentialControls), all(potentialControls %in% colnames(Y)),
    all(toCorrect %in% colnames(Y))
  )
  missing <- is.na(Y)
  y_zero <- Y
  y_zero[missing] <- 0

  # The fill sees the runs and features that have a value; the cross-product is indexed by run name.
  has_value_run <- rowSums(!missing) > 0L
  has_value_feature <- colSums(!missing) > 0L
  filled <- ruvIIICFillMatrix(Y[has_value_run, has_value_feature, drop = FALSE], ncomp)
  cross <- matrix(0, nrow(Y), nrow(Y), dimnames = list(rownames(Y), rownames(Y)))
  run_index <- which(has_value_run)
  cross[run_index, run_index] <- tcrossprod(filled)

  control_index <- match(potentialControls, colnames(Y))
  target_index <- match(toCorrect, colnames(Y))
  corrected <- matrix(NaN, nrow(Y), length(toCorrect), dimnames = list(rownames(Y), toCorrect))
  observed_targets <- !missing[, target_index, drop = FALSE]
  patterns <- apply(observed_targets, 2L, \(observed) paste(which(observed), collapse = ","))
  failures <- character()
  for (pattern in unique(patterns)) {
    columns <- which(patterns == pattern)
    rows <- which(observed_targets[, columns[[1L]]])
    if (length(rows) == 0L) {
      next
    }
    replicate_sets <- M[rows, , drop = FALSE]
    replicate_sets <- replicate_sets[, colSums(replicate_sets) > 0, drop = FALSE]
    n_rows <- length(rows)
    residual_dimensions <- n_rows - ncol(replicate_sets)
    controls <- control_index[colSums(missing[rows, control_index, drop = FALSE]) == 0L]
    if (min(residual_dimensions, length(controls)) < k) {
      next
    }
    targets <- y_zero[rows, target_index[columns], drop = FALSE]
    control_values <- y_zero[rows, controls, drop = FALSE]
    adjusted <- tryCatch(
      ruvIIICAdjustPattern(k, replicate_sets, residual_dimensions, cross[rows, rows, drop = FALSE], targets, control_values),
      error = \(e) e
    )
    if (inherits(adjusted, "error")) {
      failures <- c(failures, rep(conditionMessage(adjusted), length(columns)))
      next
    }
    corrected[rows, columns] <- adjusted
  }
  if (length(failures) > 0L) {
    cli::cli_warn(
      c(
        "RUV-III-C could not correct {length(failures)} feature{?s}; {?it is/they are} left missing.",
        i = "first error: {failures[[1L]]}"
      ),
      class = "ruv_nipals_pattern_failed"
    )
  }
  corrected
}

#' The corrected values of the targets that share one pattern of observed runs
#'
#' @param k Number of unwanted factors.
#' @param replicate_sets Replicate matrix of the pattern's runs, reduced to the sets that have a run.
#' @param residual_dimensions Runs minus replicate sets.
#' @param cross_rows The cross-product of the filled matrix on the pattern's runs.
#' @param targets Observed values of the targets (runs of the pattern by targets).
#' @param control_values Values of the controls observed on every run of the pattern.
#' @return The corrected values, runs of the pattern by targets.
#' @noRd
ruvIIICAdjustPattern <- function(k, replicate_sets, residual_dimensions, cross_rows, targets, control_values) {
  if (residual_dimensions == k) {
    inverse <- solve(control_values %*% t(control_values))
    return(
      replicate_sets %*% solve(t(replicate_sets) %*% inverse %*% replicate_sets) %*% t(replicate_sets) %*%
        inverse %*% targets
    )
  }
  projection <- diag(1, nrow(replicate_sets)) - replicate_sets %*% solve(t(replicate_sets) %*% replicate_sets) %*%
    t(replicate_sets)
  vectors <- eigen(projection %*% cross_rows %*% t(projection), symmetric = TRUE)$vectors[, seq_len(k), drop = FALSE]
  alpha_controls <- t(vectors) %*% control_values
  weights <- control_values %*% t(alpha_controls) %*% solve(alpha_controls %*% t(alpha_controls))
  targets - weights %*% (t(vectors) %*% targets)
}

#' The NIPALS fill of the runs and features that have a value
#'
#' Stops with the classed error `ruv_nipals_ncomp_too_large` when `ncomp` exceeds the smaller dimension.
#' @param block Numeric matrix, runs in rows and features in columns.
#' @param ncomp Number of NIPALS components.
#' @return `block` with its missing cells filled.
#' @noRd
ruvIIICFillMatrix <- function(block, ncomp) {
  dimensions <- c(samples = nrow(block), features = ncol(block))
  too_small <- names(dimensions)[dimensions < ncomp]
  if (length(too_small) > 0L) {
    cli::cli_abort(
      c(
        paste0(
          "The correction for unwanted variation needs at least {ncomp} samples and {ncomp} measured features when some ",
          "values are missing; this data set has {dimensions[['samples']]} samples and {dimensions[['features']]} measured ",
          "features: too few {too_small}. Use a larger data set, or run without the correction."
        )
      ),
      class = "ruv_nipals_ncomp_too_large"
    )
  }
  imputeNipalsMatrix(block, ncomp = ncomp)
}
