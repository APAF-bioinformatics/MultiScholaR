# ----------------------------------------------------------------------------
# KIT-303: the legacy (subtract-then-test) differential-abundance test on RUV-III-C corrected values
# ----------------------------------------------------------------------------
# RUV-III-C fits k directions out of every corrected feature, so the corrected values have k fewer residual
# dimensions than the test counts and a residual sum of squares that is too small by (d - k) / d, d being the
# feature's residual degrees of freedom. VAL-499 (the owner's choice, from the measured table of KIT-303): the
# legacy test subtracts k from the residual degrees of freedom and rescales sigma by sqrt(d / (d - k)) before
# the empirical-Bayes step ("(a1)"). VAL-500: no adjustment for designs that declare technical replicates (a log
# note). VAL-492: the legacy route is refused when the model's formula has terms outside RUV's replicate sets.
# VAL-490: after runs were removed post-RUV the adjustment is still df - k, with a recorded note (conservative).

#' The RUV-III-C correction an object records as applied (K303I-01)
#'
#' The four `ruvIII_C_Varying` S4 methods (and `omicsRuvCorrectByCause`) write `args$ruv_correction_applied`, by assignment under
#' this fixed key: `k` (one number, or a list by assay, 0 for an assay left uncorrected), `grouping` (the replicate-set variable)
#' and `replicate_structure`. The older keys are not read: `updateParamInObject` writes under the caller's name (an alias such
#' as `ruvIII_C_VaryingFn` gives another key) and the configuration's `[ruvIII_C_Varying]` section holds a default k that no
#' step updates. An object without this key (RUV not run, an older session or a replay) is not adjusted and not refused.
#' @param args The object's `args` list.
#' @param assay An assay name (lipidomics, metabolomics) or NULL.
#' @return A non-negative integer; 0 when no correction is recorded.
#' @noRd
ruvRecordedK <- function(args, assay = NULL) {
  record <- args[["ruv_correction_applied"]]
  if (!is.list(record) || is.null(record$k)) return(0L)
  k <- record$k
  if (is.list(k)) k <- if (!is.null(assay)) k[[assay]] else NULL
  k <- suppressWarnings(as.integer(k))
  if (length(k) != 1L || is.na(k) || k < 0L) 0L else k
}

#' The features RUV-III-C could not correct, as the applied correction recorded them (KIT-308, VAL-525)
#'
#' RUV-III-C leaves a feature uncorrected (every value missing) when it has fewer residual dimensions than k or fewer
#' complete controls than k; the RUV step removes such a row from the table. The step records the ids under
#' `uncorrected_features` (a character vector, or a list by assay for lipidomics and metabolomics), so the legacy test can
#' list them as not tested (VAL-499).
#' @param args The object's `args` list.
#' @param assay An assay name (lipidomics, metabolomics) or NULL.
#' @return A character vector of ids (empty when none is recorded).
#' @noRd
ruvRecordedUncorrected <- function(args, assay = NULL) {
  ids <- args[["ruv_correction_applied"]][["uncorrected_features"]]
  if (is.list(ids)) ids <- if (!is.null(assay)) ids[[assay]] else NULL
  ids <- unique(as.character(ids))
  ids[!is.na(ids) & nzchar(ids)]
}

#' Add the uncorrected features to a test matrix as rows without values (KIT-308, VAL-525)
#'
#' A row with no value in any sample is not tested and is returned as a row without statistics (KIT-196, KIT-200), and
#' with the removed factors it is counted as not tested; the other features are moderated exactly as without it.
#' @param matrix A feature-by-sample matrix.
#' @param ids The uncorrected feature ids.
#' @return `matrix` with one all-missing row per id it does not hold.
#' @noRd
ruvAddUncorrectedRows <- function(matrix, ids) {
  ids <- setdiff(as.character(ids), rownames(matrix))
  if (!length(ids)) return(matrix)
  rbind(matrix, matrix(NA_real_, length(ids), ncol(matrix), dimnames = list(ids, colnames(matrix))))
}

#' The replicate structure the applied correction recorded (R1-03)
#' @param args The object's `args` list.
#' @return `technical_replicates`, `group`, or NA when none is recorded.
#' @noRd
ruvRecordedStructure <- function(args) {
  record <- args[["ruv_correction_applied"]]$replicate_structure
  if (is.character(record) && length(record) == 1L && !is.na(record)) record else NA_character_
}

#' Remove the applied-correction record (R1-05): a peptide-level record must never adjust a protein-level test
#' @param args An `args` list.
#' @return `args` without `ruv_correction_applied`.
#' @noRd
ruvClearCorrectionRecord <- function(args) {
  args[["ruv_correction_applied"]] <- NULL
  args
}

#' The replicate-set variable the applied correction recorded
#' @param args The object's `args` list.
#' @param default Used when none is recorded (the group column).
#' @noRd
ruvRecordedGrouping <- function(args, default) {
  record <- args[["ruv_correction_applied"]]$grouping
  if (is.character(record) && length(record) == 1L && !is.na(record) && nzchar(record)) record else default
}

#' Adjust an uncontrasted limma fit for the factors RUV-III-C removed
#'
#' df.residual becomes d - k and sigma is multiplied by sqrt(d / (d - k)), so that the variance is the corrected
#' residual sum of squares over d - k. A feature with d - k < 1 has nothing left to test: its `Amean` becomes NA,
#' so that the moderation step leaves it out and it is listed as not tested (KIT-200's mechanism), or, with
#' `drop = TRUE`, it is removed from the fit.
#' @param fit An `MArrayLM` from `limma::lmFit`.
#' @param k The number of removed factors.
#' @param drop Remove the untestable features instead of marking them.
#' @return The fit; `ruv_removed_k` and `ruv_not_tested` (feature names) are set on it.
#' @noRd
ruvAdjustFitForRemovedFactors <- function(fit, k, drop = FALSE) {
  k <- as.integer(k)
  if (!is.finite(k) || k < 1L) return(fit)
  d <- fit$df.residual
  bad <- !is.finite(d) | d - k < 1
  ok <- !bad
  fit$sigma[ok] <- fit$sigma[ok] * sqrt(d[ok] / (d[ok] - k))
  fit$df.residual[ok] <- d[ok] - k
  names_bad <- rownames(fit$coefficients)[bad]
  # KIT-331 (VAL-814): when no feature can be tested the fold changes are still reported, with their observed mean
  if (all(bad) && !isTRUE(drop)) fit$ruv_amean_observed <- fit$Amean
  if (isTRUE(drop)) {
    if (any(bad)) fit <- fit[ok, ]
  } else if (any(bad)) {
    fit$sigma[bad] <- NA_real_
    fit$df.residual[bad] <- 0
    fit$Amean[bad] <- NA_real_
  }
  fit$ruv_removed_k <- k
  fit$ruv_not_tested <- names_bad
  fit
}

#' Decide what the legacy test does with the factors RUV-III-C removed
#'
#' The guard of KIT-303: one place for the four conditions under which the adjustment is exact or not.
#' (1) A formula term outside the RUV replicate sets (for example a batch): refused with the class
#' `ruv_legacy_formula_outside_replicate_sets` (VAL-492); (2) runs removed after RUV: the adjustment is df - k
#' anyway, with a note (VAL-490); (3) a design with technical replicates: no adjustment, with a note (VAL-500);
#' (4) otherwise the adjustment applies.
#' @param design The design table (one row per sample).
#' @param formula_string The test's formula.
#' @param k The removed factors the RUV step recorded (0: no RUV step, nothing to decide).
#' @param grouping The recorded replicate-set variable.
#' @param group_id,technical_replicate_id The object's group and technical-replicate columns.
#' @param omic `"proteomics"`, `"limpa"`, `"lipidomics"` or `"metabolomics"`: where the refusal points the user.
#' @param replicate_structure The recorded replicate structure (`technical_replicates` or `group`; NA when not recorded).
#' @return `list(status, k_apply, k_recorded, note)`; `status` is `none`, `applied` or
#'   `technical_replicates_no_adjustment`.
#' @noRd
ruvDaAdjustmentStatus <- function(design, formula_string, k, grouping, group_id, technical_replicate_id,
                                  omic = "proteomics", replicate_structure = NA_character_) {
  k <- as.integer(k %||% 0L)
  if (!is.finite(k) || k < 1L) return(list(status = "none", k_apply = 0L, k_recorded = 0L, note = NA_character_, caveat = NA_character_))
  design <- omicsOrdinaryRows(as.data.frame(design))
  grouping <- if (!is.null(grouping) && grouping %in% colnames(design)) grouping else group_id
  terms <- intersect(all.vars(stats::as.formula(formula_string)), colnames(design))
  # RUV's replicate sets are the biological units only where the applied correction recorded `technical_replicates` (the
  # proteomics method); lipid, metabolite and peptide RUV take the grouping variable, whatever the design declares (R1-03)
  replicate <- tryCatch(resolveProtTechnicalReplicateBlock(design, group_id, technical_replicate_id), error = function(e) NULL)
  technical <- isTRUE(replicate$technical)
  units <- technical && identical(replicate_structure, "technical_replicates")
  sets <- if (units) as.character(replicate$block) else as.character(design[[grouping]])
  outside <- Filter(function(term) {
    if (identical(term, grouping) && !units) return(FALSE)
    counts <- tapply(as.character(design[[term]]), sets, function(x) length(unique(x[!is.na(x)])))
    any(counts > 1L, na.rm = TRUE)
  }, terms)
  if (length(outside)) {
    pointer <- if (omic %in% c("lipidomics", "metabolomics")) {
      "Please run the analysis without RUV, or use the option that puts the unwanted factors into the test itself where it is offered, or take the term out of the model."
    } else {
      "Please use the default option, which puts the unwanted factors into the test itself, or take the term out of the model."
    }
    term_word <- if (length(outside) == 1L) "this term" else "these terms"
    cli::cli_abort(c(
      "This analysis cannot use the remove-then-test option, because the model includes {.val {outside}} besides the groups.",
      i = "The unwanted-variation correction does not take {term_word} into account, so testing the corrected values would give p-values that cannot be trusted.",
      i = pointer), class = "ruv_legacy_formula_outside_replicate_sets")
  }
  if (technical) {
    return(list(status = "technical_replicates_no_adjustment", k_apply = 0L, k_recorded = k,
      note = sprintf("RUV removed %d factor%s; the design declares technical replicates, so the test is not adjusted for them (measured in one simulated design: the unadjusted test is not inflated there, an adjustment would be over-conservative).", k, if (k == 1L) "" else "s"), caveat = NA_character_))
  }
  # VAL-511 item 26 (the owner's words): the first sentence; the second, with the count, is printed where the count is known.
  # The caveat for runs removed after RUV (VAL-490) is recorded, not logged.
  list(status = "applied", k_apply = k, k_recorded = k,
    note = sprintf("The test allows for the %d unwanted factor%s removed from each feature.", k, if (k == 1L) "" else "s"),
    caveat = "If runs were removed after RUV the adjustment is conservative (df - k).")
}

#' The adjustment decision of an exported script entry point (K303I-07, VAL-508)
#'
#' `daAnalysisWrapperFunction` and the lipidomics and metabolomics S4 `differentialAbundanceAnalysisHelper` methods call the
#' unadjusted legacy test directly; they read the object's applied correction as the app's route does and take the same decision.
#' @param theObject The object under test.
#' @param formula_string The test's formula.
#' @param omic `"proteomics"`, `"limpa"`, `"lipidomics"` or `"metabolomics"`.
#' @param assay The assay name for lipidomics and metabolomics.
#' @param limpa TRUE for limpa's correction mode (k from `args$ruvCovariates`).
#' @return The status of `ruvDaAdjustmentStatus`; its note is printed.
#' @noRd
ruvEntryPointAdjustment <- function(theObject, formula_string, omic, assay = NULL, limpa = FALSE) {
  none <- list(status = "none", k_apply = 0L, k_recorded = 0L, note = NA_character_)
  if (isTRUE(limpa)) {
    record <- theObject@args$ruvCovariates
    if (!identical(record$ruv_mode, "correction")) return(none)
    k <- as.integer(record$k %||% 0L)
    grouping <- record$ruv_grouping_variable %||% theObject@group_id
  } else {
    k <- ruvRecordedK(theObject@args, assay)
    grouping <- ruvRecordedGrouping(theObject@args, theObject@group_id)
  }
  structure <- if (isTRUE(limpa)) theObject@args$ruvCovariates$replicate_structure else ruvRecordedStructure(theObject@args)
  status <- ruvDaAdjustmentStatus(theObject@design_matrix, formula_string, k, grouping, theObject@group_id,
    theObject@technical_replicate_id, omic = omic, replicate_structure = structure %||% NA_character_)
  if (!is.na(status$note)) message("   differentialAbundanceAnalysis: ", status$note)
  status$uncorrected <- if (isTRUE(limpa)) character() else ruvRecordedUncorrected(theObject@args, assay)
  status
}
