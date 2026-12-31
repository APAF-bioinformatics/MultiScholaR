# ----------------------------------------------------------------------------
# ebFit
# ----------------------------------------------------------------------------
#' Run the Empircal Bayes Statistics for Differential Expression in the limma package
#' @param design Output from running the function \code{\link{model.matrix}}.
#' @param contr.matrix Output from the function \code{\link{makeContrasts}}.
#' @seealso \code{\link{model.matrix}}
#' @seealso \code{\link{makeContrasts}}
#' @export
#' @param data Runtime inputs used by this function; see the usage section for accepted values.
ebFit <- function(data, design, contr.matrix) {
  fit <- lmFit(data, design)
  fit.c <- contrasts.fit(fit, contrasts = contr.matrix)

  fit.eb <- suppressWarnings(eBayes(fit.c))

  logFC <- fit.eb$coefficients[, 1]
  df.r <- fit.eb$df.residual
  df.0 <- rep(fit.eb$df.prior, dim(data)[1])
  s2.0 <- rep(fit.eb$s2.prior, dim(data)[1])
  s2 <- (fit.eb$sigma)^2
  s2.post <- fit.eb$s2.post
  t.ord <- fit.eb$coefficients[, 1] /
    fit.eb$sigma /
    fit.eb$stdev.unscaled[, 1]
  t.mod <- fit.eb$t[, 1]
  p.ord <- 2 * pt(-abs(t.ord), fit.eb$df.residual)
  raw_pvalue <- fit.eb$p.value[, 1]
  q.ord <- qvalue(p.ord)$q
  fdr_qvalue <- qvalue(raw_pvalue)$q

  return(list(
    table = data.frame(logFC, t.ord, t.mod, p.ord, raw_pvalue, q.ord, fdr_qvalue, df.r, df.0, s2.0, s2, s2.post),
    fit.eb = fit.eb
  ))
}

# ----------------------------------------------------------------------------
# runTest
# ----------------------------------------------------------------------------
## -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
#' Analyse one contrast (e.g. compare a pair of experimental groups) and output the q-values per protein.
#' @param ID List of protein accessions / row names.
#' @param A String representing the name of experimental group A for pairwise comparison of B - A.
#' @param B String representing the name of experimental group B for pairwise comparison of B - A.
#' @param group_A Names of all the columns / samples that are in experimental group A.
#' @param group_B Names of all the columns / samples that are in experimental group B.
#' @param design_matrix A data frame with a column containing the sample ID (as per the sample_id param) and the experimental group (as per the group param). Each row as the sample ID as row name in the data frame.
#' @param formula_string A formula string representing the experimental design. e.g. ("~ 0 + group")
#' @param contrast_variable String representing the contrast variable, which is also used in the formula string. (e.g. "group")
#' @param weights Numeric matrix for adjusting each sample and gene.
#' @return A data frame with the following columns:
#' row.names = the protein accessions
#' comparison A string showing `log(group B) - log(group A)`.
#' meanA     mean of the normalised log abundance value of the gene across samples from experimental group A
#' meanB     mean of the normalised log abundance value of the gene across samples from experimental group B
#' logFC     log fold-change
#' tstats    t-test statistics
#' tmod      moderated t-test statistics
#' pval      t-test p-value
#' raw_pvalue      moderated t-test p-value
#' qval      t-test q-value
#' fdr_qvalue     moderated t-test q-value
#' @export
runTest <- function(ID, A, B, group_A, group_B, design_matrix, formula_string,
                    contrast_variable = "group",
                    weights = NA) {
  ff <- as.formula(formula_string)
  mod_frame <- model.frame(ff, design_matrix)
  design_m <- model.matrix(ff, mod_frame)


  # print("My design matrix")
  # print(design_m)
  # print( paste( "nrow(weights)", nrow(weights), "nrow(design_m)", nrow(design_m)))

  if (!is.null(weights) && !(length(weights) == 1L && is.na(weights))) { # KIT-064 (roar BUG-05): a matrix has no scalar NA
    if (nrow(weights) == nrow(design_m)) {
      design_m <- cbind(design_m, weights)
    } else {
      stop("Stop: nrow(weights) should be equal to nrow(design_m)")
    }
  }

  # print(paste("group_A = ", group_A))
  # print(paste("group_B = ", group_B))

  contr.matrix <- makeOmicsContrasts(
    paste0(group_B, "vs", group_A, "=", contrast_variable, group_B, "-", contrast_variable, group_A),
    colnames(design_m)
  )

  eb_fit_list <- ebFit(cbind(A, B), design_m, contr.matrix = contr.matrix)

  r <- eb_fit_list$table
  fit.eb <- eb_fit_list$fit.eb

  return(list(
    table = data.frame(
      row.names = row.names(r),
      comparison = paste("log(", group_B, ") minus log(", group_A, ")", sep = ""),
      meanA = rowMeans(A),
      meanB = rowMeans(B),
      logFC = r$logFC,
      tstats = r$t.ord,
      tmod = r$t.mod,
      pval = r$p.ord,
      raw_pvalue = r$raw_pvalue,
      qval = r$q.ord,
      fdr_qvalue = r$fdr_qvalue
    ),
    fit.eb = fit.eb
  ))
}

# ----------------------------------------------------------------------------
# runTests
# ----------------------------------------------------------------------------
#' Compare a pair of experimental groups and output the log fold-change and q-values per protein.
#' @param ID List of protein accessions / row names.
#' @param data Data frame containing the log (base 2) protein abundance values where each column represents a sample and each row represents a protein group, and proteins as rows. The data is preferably median-scaled, with missing values imputed, and batch-effects removed.
#' @param test_pairs Input file with a table listing all the pairs of experimental groups to compare. First column represents group A and second column represents group B. Linear model comparisons (e.g. Contrasts) would be group B minus group A.
#' @param sample_columns A vector of column names (e.g. strings) representing samples which would be used in the statistical tests. Each column contains protein abundance values.
#' @param sample_rows_list A list, the name of each element is the sample ID and each element is a vector containing the protein accessions (e.g. row_id) with enough number of values. It is usually the output from [getRowsToKeepList()].
#' @param type_of_grouping A list where each element name is the name of a treatment group and each element is a vector containing the sample IDs within the treatment group. It is usually the output from [getTypeOfGrouping()].
#' @param design_matrix A data frame with a column containing the sample ID (as per the sample_id param) and the experimental group (as per the group param). Each row as the sample ID as row name in the data frame.
#' @param formula_string A formula string representing the experimental design. e.g. ("~ 0 + group")
#' @param contrast_variable String representing the contrast variable, which is also used in the formula string. (e.g. "group")
#' @param weights Numeric matrix for adjusting each sample and gene.
#' @return A list of data frames, the name of each element represents each pairwise comparison. Each data frame has the following columns:
#' row.names = the protein accessions
#' comparison A string showing `log(group B) - log(group A)`.
#' meanA     mean of the normalised log abundance value of the gene across samples from experimental group A
#' meanB     mean of the normalised log abundance value of the gene across samples from experimental group B
#' logFC     log fold-change
#' tstats    t-test statistics
#' tmod      moderated t-test statistics
#' pval      t-test p-value
#' raw_pvalue      moderated t-test p-value
#' qval      t-test q-value
#' fdr_qvalue     moderated t-test q-value
#' @seealso [getRowsToKeepList()]
#' @seealso [getTypeOfGrouping()]
#' @export
runTests <- function(ID, data, test_pairs, sample_columns, sample_rows_list = NA, type_of_grouping, design_matrix, formula_string, contrast_variable = "group", weights = NA) {
  r <- list()
  for (i in seq_len(nrow(test_pairs))) { # KIT-064 (roar BUG-16)
    rows_to_keep <- rownames(data)


    if (length(sample_rows_list) > 0) {
      # KIT-064 (roar BUG-04/05): a scalar guard (the former `!is.na(list)` had the list's length) and the union of the two
      # groups' rows (the former `unique(a, b)` passed the second group as `incomparables`).
      if (!(is.atomic(sample_rows_list) && length(sample_rows_list) == 1L && is.na(sample_rows_list)) &&
        #  Check that sample group exists as names inside sample_rows_list
        length(which(c(test_pairs[i, "A"], test_pairs[i, "B"]) %in% names(sample_rows_list))) > 0) {
        rows_to_keep <- union(
          sample_rows_list[[test_pairs[[i, "A"]]]],
          sample_rows_list[[test_pairs[[i, "B"]]]]
        )
      }
    }

    tmp <- data[rows_to_keep, sample_columns]
    rep <- colnames(tmp)

    # print( paste( test_pairs[i,]$A, test_pairs[i,]$B) )
    A <- tmp[, type_of_grouping[test_pairs[i, ]$A][[1]], drop = FALSE] # KIT-064 (roar BUG-14)
    B <- tmp[, type_of_grouping[test_pairs[i, ]$B][[1]], drop = FALSE]

    subset_weights <- NA

    if (!is.null(weights) && !(length(weights) == 1L && is.na(weights))) { # KIT-064 (roar BUG-05)
      subset_weights <- weights[c(colnames(A), colnames(B)), ]
    }

    # print(colnames(A))
    # print(colnames(B))
    tmp <- unname(cbind(A, B))
    Aname <- paste(test_pairs[i, ]$A, 1:max(1, ncol(A)), sep = "_")
    Bname <- paste(test_pairs[i, ]$B, 1:max(1, ncol(B)), sep = "_")
    colnames(tmp) <- c(Aname, Bname)

    selected_sample_ids <- c(type_of_grouping[test_pairs[i, ]$A][[1]], type_of_grouping[test_pairs[i, ]$B][[1]])
    design_matrix_subset <- design_matrix[selected_sample_ids, , drop = FALSE]

    # print("My design matrix 1")
    # print( selected_sample_ids)
    # print(design_matrix)
    # print( dim(design_matrix))

    group_A <- test_pairs[i, ]$A
    group_B <- test_pairs[i, ]$B

    x <- runTest(ID, A, B, group_A, group_B,
      design_matrix = design_matrix_subset,
      formula_string = formula_string, contrast_variable = contrast_variable,
      weights = subset_weights
    )

    comparison <- paste(group_B, " vs ", group_A, sep = "")

    r[[comparison]] <- list(results = x$table, counts = t(cbind(A, B)), fit.eb = x$fit.eb)
  }
  r
}

# ----------------------------------------------------------------------------
# runTestsContrasts
# ----------------------------------------------------------------------------
#' Run the linear model fitting and statistical tests for a set of contrasts, then adjust with Empirical Bayes function
#' @param data Data frame containing the log (base 2) protein abundance values where each column represents a sample and each row represents a protein group, and proteins as rows. The data is preferably median-scaled, with missing values imputed, and batch-effects removed.
#' @param contrast_strings Input file with a table listing all the experimental contrasts to analyse. It will be in the format required for the function \code{makeContrasts} in the limma package.
#' The contrast string consists of variable that each consist of concatenating the column name (e.g. group) and the string representing the group type (e.g. A) in the design matrix.
#' @param design_matrix A data frame with a column containing the sample ID (as per the sample_id param) and the experimental group (as per the group param). Each row as the sample ID as row name in the data frame.
#' @param formula_string A formula string representing the experimental design. e.g. ("~ 0 + group")
#' Fit the existing uncontrasted limma model and retain its effective provenance.
#' @param data_subset Ordered feature-by-sample matrix.
#' @param design_m Existing model matrix, including historical weight handling.
#' @param design_matrix Original ordered sample metadata.
#' @param samples_in_model Ordered model samples.
#' @param duplicateCorrelationFn,lmFitFn Existing limma operations.
#' @param counterFn Optional operation counter used only by standalone proof.
#' @param messageFn Existing diagnostic sink.
#' @return Explicit uncontrasted fit artifact; never the public moderated fit.eb.
#' @noRd
fitProtDaBaseModel <- function(data_subset, design_m, design_matrix,
    samples_in_model, duplicateCorrelationFn = limma::duplicateCorrelation,
    lmFitFn = limma::lmFit, counterFn = \(operation) invisible(NULL),
    messageFn = message, group_id = "group", technical_replicate_id = "replicates", ruv_removed_k = 0L) {
  # KIT-035: the block comes from the object's declared technical replicate column (the design step sets
  # `tech_rep_group`; the class default is `replicates`), through the rule RUV-III shares. A block spanned by the
  # design is standard lmFit with the reason recorded, never duplicateCorrelation with a zeroed correlation.
  design_subset <- design_matrix[samples_in_model, , drop = FALSE]
  replicate <- resolveProtTechnicalReplicateBlock(design_subset, group_id, technical_replicate_id)
  # KIT-331 (VAL-814, owner: never refuse): every group one biological unit is the no-test result, the replicates never
  # taken as independent samples
  no_replication <- identical(replicate$reason, "spanned_by_design")
  block <- replicate$block
  duplicate_correlation <- NULL
  decision <- NULL
  averaged <- NULL
  # KIT-331 (VAL-814): with no residual degree of freedom the correlation cannot be estimated; the model is fitted
  # without the block and the DA reports the fold changes only.
  unit_no_df <- isTRUE(replicate$technical) && daUnitsHaveNoResidualDf(design_m, block)
  uses_duplicate_correlation <- isTRUE(replicate$technical) && !unit_no_df &&
    nrow(design_m) - qr(design_m)$rank - as.integer(ruv_removed_k %||% 0L) > 0L
  if (uses_duplicate_correlation) {
    messageFn("   runTestsContrasts: Detected technical replicates. Calculating duplicateCorrelation...")
    messageFn(sprintf(
      "   runTestsContrasts: Block defined by %s. %d unique blocks for %d samples.",
      technical_replicate_id, length(unique(block)), length(block)
    ))
    counterFn("duplicateCorrelation")
    duplicate_correlation <- estimateReplicateCorrelation(data_subset, design_m, block, duplicateCorrelationFn)
    # KIT-129 B1: lipidomics' and metabolomics' guard (KIT-128 K128-3); without it lmFit stops on a non-finite
    # correlation with an unclassed error.
    correlation <- duplicate_correlation$consensus.correlation
    if (length(correlation) != 1L || !is.finite(correlation)) {
      rlang::abort(sprintf(paste("the correlation between technical replicates of one biological unit could not be",
        "estimated (limma's duplicateCorrelation gave %s), so the model with technical replicates cannot be fitted"),
        paste(format(correlation), collapse = ", ")), class = "omics_da_block_correlation_failed")
    }
    messageFn(sprintf("   runTestsContrasts: Consensus correlation = %.4f",
      duplicate_correlation$consensus.correlation))
    # KIT-434 (VAL-998, B1): at or below t the replicates are averaged per biological unit and the unit means are fitted
    # (no block, no correlation); the replicates are never treated as independent samples.
    decision <- resolveReplicateCorrelationDecision(correlation)
    if (isTRUE(decision$average)) {
      averaged <- averageReplicatesPerUnit(data_subset, design_m, block)
      messageFn(sprintf("   runTestsContrasts: estimated correlation %.4f is at or below %.2f: %d measurements averaged into %d units; running lmFit on the unit means...",
        correlation, decision$threshold, averaged$n_measurements, averaged$n_units))
      counterFn("lmFit")
      fit <- lmFitFn(averaged$data, design = averaged$design)
      # a model whose units leave no residual degree of freedom is the no-test result (KIT-331, VAL-814)
      if (nrow(averaged$design) - qr(averaged$design)$rank < 1L) unit_no_df <- TRUE
      uses_duplicate_correlation <- FALSE
    } else {
      messageFn("   runTestsContrasts: Running lmFit with duplicateCorrelation...")
      counterFn("lmFit")
      fit <- lmFitFn(data_subset, design = design_m, block = block,
        correlation = duplicate_correlation$consensus.correlation)
    }
  } else {
    messageFn(switch(replicate$reason,
      no_declaration = sprintf("   runTestsContrasts: technical replicate column '%s' not found. Running standard lmFit...", technical_replicate_id),
      spanned_by_design = "   runTestsContrasts: Replicate block is spanned by the design (no technical replicates). Running standard lmFit...",
      missing_values = "   runTestsContrasts: Replicate column has missing values. Running standard lmFit...",
      "   runTestsContrasts: No technical replicates detected (unique blocks). Running standard lmFit..."))
    counterFn("lmFit")
    fit <- lmFitFn(data_subset, design = design_m)
  }
  if (unit_no_df || no_replication) fit$da_no_test <- TRUE # KIT-331: no residual df between the units; nothing is tested
  # KIT-303 (VAL-499): the legacy route's factors removed by RUV-III-C are taken from the residual degrees of freedom and
  # the variance is rescaled (0: nothing is changed)
  if (ruv_removed_k > 0L) {
    fit <- ruvAdjustFitForRemovedFactors(fit, ruv_removed_k)
    if (length(fit$ruv_not_tested)) {
      messageFn(sprintf("   runTestsContrasts: %d proteins were measured in too few samples to be tested after the correction; they are listed as not tested.", length(fit$ruv_not_tested)))
    }
  }
  replicate_averaging <- if (is.null(decision)) NULL else c(replicateAveragingRecord(decision,
    n_units = if (is.null(averaged)) length(unique(block)) else averaged$n_units, n_measurements = length(block)),
    replicateEstimateRecord(duplicate_correlation), list(unit_of_sample = averaged$unit_of_sample))
  list(schema = "prot_da_base_fit_v1", fit = fit,
    sample_ids = if (is.null(averaged)) colnames(data_subset) else colnames(averaged$data), feature_ids = rownames(data_subset),
    design_columns = colnames(design_m), block = block,
    group_id = group_id, technical_replicate_id = technical_replicate_id,
    block_reason = if (is.null(averaged)) replicate$reason else replicateAveragedBlockReason(),
    uses_duplicate_correlation = uses_duplicate_correlation, replicate_averaging = replicate_averaging,
    consensus_correlation = if (is.null(duplicate_correlation)) NA_real_ else
      duplicate_correlation$consensus.correlation)
}

#' Apply the existing contrast, moderation and optional TREAT sequence.
#' @param base_fit_artifact Artifact returned by fitProtDaBaseModel.
#' @param contrast_matrix Existing limma contrast matrix.
#' @param treat_lfc_cutoff Existing TREAT cutoff or NA.
#' @param eBayes_trend,eBayes_robust Existing moderation settings.
#' @param contrastsFitFn,eBayesFn,treatFn Existing limma operations.
#' @param counterFn Optional standalone operation counter.
#' @param messageFn Existing diagnostic sink.
#' @return Explicit contrasted/moderated state and unchanged public fit.eb value.
#' @noRd
applyProtDaContrastModel <- function(base_fit_artifact, contrast_matrix,
    treat_lfc_cutoff = NA, eBayes_trend = FALSE, eBayes_robust = FALSE,
    contrastsFitFn = limma::contrasts.fit, eBayesFn = limma::eBayes,
    treatFn = limma::treat, counterFn = \(operation) invisible(NULL),
    messageFn = message) {
  if (!is.list(base_fit_artifact) ||
      !identical(base_fit_artifact$schema, "prot_da_base_fit_v1") ||
      is.null(base_fit_artifact$fit) || !is.matrix(contrast_matrix)) {
    cli::cli_abort("invalid DA base-fit artifact", class = "saved_entity_invalid")
  }
  messageFn("   runTestsContrasts: Running contrasts.fit...")
  counterFn("contrasts.fit")
  contrasted_fit <- contrastsFitFn(base_fit_artifact$fit, contrasts = contrast_matrix)
  # KIT-200 (as KIT-196): a protein with no value in any analysed sample has no mean (Amean NaN), so limma's
  # empirical-Bayes step cannot use it (the trend covariate; limma 3.68.4 fitFDistUnequalDF1.R:17). It carries no
  # information and is not tested: it leaves the moderation here, so the other proteins are moderated exactly as in data
  # that never held it, and it is returned as a row without statistics in every contrast table. A logical index, so a
  # matrix without row names is handled too (KIT-196 audit I06).
  # KIT-331 (VAL-814): a model with no residual degree of freedom keeps the fold changes and tests nothing.
  no_df <- daFitHasNoResidualDf(base_fit_artifact$fit)
  empty <- if (no_df || is.null(contrasted_fit$Amean)) logical(nrow(contrasted_fit$coefficients)) else is.na(contrasted_fit$Amean)
  if (all(empty)) {
    rlang::abort("no feature has a value in any sample, so nothing can be tested", class = "omics_da_no_observed_features")
  }
  without_values <- character()
  if (any(empty)) {
    # A matrix without row names is named by position first, so topTable labels every row by its input position
    # (KIT-200 audit I05).
    if (is.null(rownames(contrasted_fit$coefficients))) {
      rownames(contrasted_fit$coefficients) <- as.character(seq_along(empty))
    }
    without_values <- rownames(contrasted_fit$coefficients)[empty]
    messageFn(sprintf("   runTestsContrasts: %d protein(s) with no value in any sample, or no residual degree of freedom left after the RUV adjustment, are not tested", sum(empty)))
    contrasted_fit <- contrasted_fit[!empty, ]
  }
  if (no_df) {
    messageFn("   runTestsContrasts: the model has no residual degree of freedom: fold changes are reported and nothing is tested")
    moderated_fit <- daNoTestModeratedFit(contrasted_fit)
  } else {
    messageFn("   runTestsContrasts: Running eBayes...")
    counterFn("eBayes")
    moderated_fit <- eBayesFn(contrasted_fit, trend = eBayes_trend,
      robust = eBayes_robust)
  }
  treat_applied <- !is.na(treat_lfc_cutoff)
  public_fit <- moderated_fit
  if (treat_applied && !no_df) {
    messageFn("   runTestsContrasts: Running treat analysis...")
    counterFn("treat")
    public_fit <- treatFn(moderated_fit, lfc = as.double(treat_lfc_cutoff))
  }
  artifact <- list(schema = "prot_da_contrast_model_v1",
    base_fit_entity = NA_character_, contrast_matrix = contrast_matrix,
    contrasted_fit = contrasted_fit, moderated_fit = moderated_fit,
    public_fit = public_fit, treat_applied = treat_applied,
    treat_lfc_cutoff = treat_lfc_cutoff,
    eBayes_trend = eBayes_trend, eBayes_robust = eBayes_robust)
  # KIT-200: present only when some protein had no value, so an analysis without one is unchanged.
  if (length(without_values)) artifact$features_without_values <- without_values
  # KIT-331: present only when the model leaves no residual degree of freedom.
  if (no_df) artifact$no_test <- TRUE
  artifact
}

#' Append the proteins without values to one contrast table (KIT-200, as KIT-196): one row per id, every column NA and
#' typed as the table's own, the id as row name. Called after the q-values and BH, so the multiple-testing family is the
#' tested proteins only.
#' @param table A contrast result table.
#' @param ids The proteins without values (`features_without_values`).
#' @return `table`, unchanged when `ids` is empty.
#' @noRd
appendProtDaUntestedRows <- function(table, ids) {
  if (!length(ids)) return(table)
  untested <- table[rep(NA_integer_, length(ids)), , drop = FALSE]
  rownames(untested) <- ids
  rbind(table, untested)
}

#' Apply the existing qvalue fallback and BH populations to one full table.
#' @param table Full topTable/topTreat output.
#' @param p_value_name,q_value_name,fdr_value_name Output column names.
#' @param qvalueFn,pAdjustFn Existing adjustment functions.
#' @param counterFn Optional standalone operation counter.
#' @param messageFn Existing diagnostic sink.
#' @return Adjusted table and whether qvalue used its historical fallback.
#' @noRd
adjustProtDaResultTable <- function(table, p_value_name, q_value_name,
    fdr_value_name, qvalueFn = qvalue::qvalue, pAdjustFn = stats::p.adjust,
    counterFn = \(operation) invisible(NULL), messageFn = message) {
  if (!is.data.frame(table) || !"P.Value" %in% names(table)) {
    cli::cli_abort("invalid limma result table", class = "saved_entity_invalid")
  }
  for (name in c(p_value_name, q_value_name, fdr_value_name)) {
    if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name)) {
      cli::cli_abort("invalid differential abundance results column", class = "saved_entity_invalid")
    }
  }
  valid <- which(!is.na(table$P.Value) & is.finite(table$P.Value))
  p_values <- table$P.Value[valid]
  q_values <- rep(NA_real_, nrow(table))
  qvalue_failed <- FALSE
  use_qvalue <- length(p_values) >= 3L && !all(p_values == 0) && !all(p_values == 1)
  if (length(p_values) && use_qvalue) {
    q_values[valid] <- tryCatch({
      counterFn("qvalue")
      qvalueFn(p_values)$q
    }, error = function(error) {
      qvalue_failed <<- TRUE
      messageFn(sprintf("      Warning: qvalue() failed during computation: %s",
        conditionMessage(error)))
      counterFn("p.adjust:qvalue_fallback")
      pAdjustFn(p_values, method = "BH")
    })
  } else if (length(p_values)) {
    qvalue_failed <- TRUE
    counterFn("p.adjust:qvalue_fallback")
    q_values[valid] <- pAdjustFn(p_values, method = "BH")
  }
  fdr_values <- rep(NA_real_, nrow(table))
  if (length(p_values)) {
    counterFn("p.adjust:fdr")
    fdr_values[valid] <- pAdjustFn(p_values, method = "BH")
  }
  table[[q_value_name]] <- q_values
  table[[fdr_value_name]] <- fdr_values
  names(table)[names(table) == "P.Value"] <- p_value_name
  list(table = table, qvalue_failed = qvalue_failed,
    valid_p_value_mask = seq_len(nrow(table)) %in% valid)
}

#' Build full-population contrast result tables from a reusable contrast model.
#' @param contrast_artifact Artifact returned by applyProtDaContrastModel.
#' @param contrast_strings Ordered contrast definitions.
#' @param p_value_name,q_value_name,fdr_value_name Output column names.
#' @param topTableFn,topTreatFn,qvalueFn,pAdjustFn Existing operations.
#' @param counterFn Optional standalone operation counter.
#' @param messageFn Existing diagnostic sink.
#' @return Named full result tables, warnings and finite-p-value masks.
#' @noRd
buildProtDaResultTables <- function(contrast_artifact, contrast_strings,
    p_value_name = "raw_pvalue", q_value_name = "fdr_qvalue",
    fdr_value_name = "fdr_value_bh_adjustment",
    topTableFn = limma::topTable, topTreatFn = limma::topTreat,
    qvalueFn = qvalue::qvalue, pAdjustFn = stats::p.adjust,
    counterFn = \(operation) invisible(NULL), messageFn = message) {
  if (!is.list(contrast_artifact) ||
      !identical(contrast_artifact$schema, "prot_da_contrast_model_v1") ||
      is.null(contrast_artifact$public_fit) || !is.character(contrast_strings) ||
      !length(contrast_strings) || anyNA(contrast_strings)) {
    cli::cli_abort("invalid DA contrast artifact", class = "saved_entity_invalid")
  }
  results <- vector("list", length(contrast_strings))
  warnings <- list()
  masks <- vector("list", length(contrast_strings))
  for (index in seq_along(contrast_strings)) {
    contrast <- contrast_strings[[index]]
    if (isTRUE(contrast_artifact$no_test)) {
      table <- daNoTestTable(contrast_artifact$public_fit, contrast, treat = isTRUE(contrast_artifact$treat_applied))
    } else if (isTRUE(contrast_artifact$treat_applied)) {
      counterFn("topTreat")
      table <- topTreatFn(contrast_artifact$public_fit, coef = contrast, n = Inf)
    } else {
      counterFn("topTable")
      table <- topTableFn(contrast_artifact$public_fit, coef = contrast, number = Inf)
    }
    adjusted <- adjustProtDaResultTable(table, p_value_name, q_value_name,
      fdr_value_name, qvalueFn, pAdjustFn, counterFn, messageFn)
    # KIT-200: the proteins without values, after the adjustment (they are not in the family).
    untested <- contrast_artifact$features_without_values
    results[[index]] <- appendProtDaUntestedRows(adjusted$table, untested)
    masks[[index]] <- c(adjusted$valid_p_value_mask, rep(FALSE, length(untested)))
    if (isTRUE(adjusted$qvalue_failed)) warnings[[contrast]] <- TRUE
  }
  names(results) <- contrast_strings
  names(masks) <- contrast_strings
  built <- list(schema = "prot_da_result_tables_v1", results = results,
    qvalue_warnings = warnings, valid_p_value_masks = masks,
    fit.eb = contrast_artifact$public_fit)
  # KIT-200: present only when some protein had no value in any analysed sample.
  if (length(contrast_artifact$features_without_values)) {
    built$features_without_values <- contrast_artifact$features_without_values
  }
  built
}

#' The features a batch term makes untestable (KIT-314, KIT-314.md section 3.3 "Missing values"): under `~ group + batch` a
#' feature's observed samples can lose estimability where `~ group` keeps it. For each comparison, the contrast must lie in
#' the row space of the feature's observed rows under the model without the batch columns and not under the model with them.
#' Features are grouped by their pattern of observed samples, so each pattern is ranked once.
#' @param data Feature-by-sample matrix, columns in the rows' order of `design_m`.
#' @param design_m The model matrix of the formula with the batch term.
#' @param contrast_matrix `limma::makeContrasts` over the columns of `design_m`.
#' @param batch_columns The columns of `design_m` that belong to the batch term.
#' @return The ids (row names) of the features lost, character(0) when none.
#' @noRd
ruvBatchInestimableFeatures <- function(data, design_m, contrast_matrix, batch_columns) {
  if (!length(batch_columns)) return(character())
  observed <- is.finite(data)
  pattern <- do.call(paste0, as.data.frame(observed * 1L))
  estimable <- function(x, contrasts) {
    base <- qr(x)$rank
    all(vapply(seq_len(ncol(contrasts)), function(j) qr(rbind(x, t(contrasts[, j])))$rank == base, logical(1)))
  }
  group_rows <- !colnames(design_m) %in% batch_columns
  lost <- vapply(unique(pattern), function(key) {
    rows <- observed[match(key, pattern), ]
    with_batch <- design_m[rows, , drop = FALSE]
    without <- design_m[rows, group_rows, drop = FALSE]
    estimable(without, contrast_matrix[group_rows, , drop = FALSE]) && !estimable(with_batch, contrast_matrix)
  }, logical(1))
  rownames(data)[pattern %in% names(lost)[lost]]
}

#' The limma test of the factors-in-the-model design (KIT-126; decisions M29, M30)
#'
#' `runTestsContrasts`'s steps from its own halves (`fitProtDaBaseModel`, `applyProtDaContrastModel`,
#' `buildProtDaResultTables`), with each comparison's standard error exact per protein (`ruvExactContrastsFit`, the
#' exactness round's arm 25): with RUV factors in the model, `limma::contrasts.fit` only approximates it for a protein
#' with missing values. The TREAT step applies the moderation settings the kernel sets (`limma::treat(fit, lfc,
#' trend = eBayes_trend, robust = eBayes_robust)`, the exactness round's arm 26, decision M30); `runTestsContrasts`
#' calls treat() without them. The technical-replicate block and its consensus correlation are the base fit's. The
#' legacy design keeps `runTestsContrasts`.
#' @param data,contrast_strings,design_matrix,formula_string,treat_lfc_cutoff,eBayes_trend,eBayes_robust,group_id,technical_replicate_id
#'   As `runTestsContrasts`.
#' @param exact FALSE forms the comparisons with `limma::contrasts.fit`, as `runTestsContrasts` does (kept so that the
#'   exactness round's arms can be reproduced one change at a time; the test of the new option set's "No RUV", which
#'   has no W in its model, M29).
#' @return `list(results, fit.eb, qvalue_warnings)` as `runTestsContrasts`, with the result tables' extra fields.
#' @noRd
runProtRuvModelContrasts <- function(data, contrast_strings, design_matrix, formula_string, treat_lfc_cutoff = NA,
    eBayes_trend = FALSE, eBayes_robust = FALSE, group_id = "group", technical_replicate_id = "replicates",
    exact = TRUE, batch_column = NULL) {
  formula <- stats::as.formula(formula_string)
  assertOmicsDaDesignValues(design_matrix, formula_string, colnames(data))
  design_matrix <- ruvBatchFactorDesign(asOmicsDesignLabels(design_matrix), batch_column)
  design_m <- stats::model.matrix(formula, stats::model.frame(formula, design_matrix))
  data_subset <- data[, rownames(design_m), drop = FALSE]
  contrast_matrix <- makeOmicsContrasts(contrast_strings, colnames(design_m))
  # KIT-314: a feature whose observed samples lose estimability under the batch term is not tested (its values are left out
  # of the fit, so it is a row without statistics in every table) and is listed with its reason.
  batch_lost <- character()
  if (!is.null(batch_column)) {
    term <- match(batch_column, attr(stats::terms(formula), "term.labels"))
    batch_lost <- ruvBatchInestimableFeatures(data_subset, design_m, contrast_matrix,
      colnames(design_m)[attr(design_m, "assign") %in% term])
    if (length(batch_lost)) data_subset[batch_lost, ] <- NA_real_
  }
  silent <- \(...) invisible(NULL)
  # KIT-129 integration item 2: inside the DA declaration the base fit and the result are saved in the reference store
  # under identities that name this test (the RUV design of the fitted data, the exact or approximate contrast step and
  # the TREAT step's settings), so neither is ever served for today's `runTestsContrasts` or the other way round.
  manager <- getDIAActiveManager()
  stored <- usesDIAReferenceStates(manager) && isTRUE(manager$.context$da_reference_execution)
  method <- paste("ruv-model-test-v1", if (exact) "contrastAsCoef-exact-se" else "contrasts-fit",
    sprintf("treat-trend-%s-robust-%s", eBayes_trend, eBayes_robust), sep = ":")
  base <- if (stored) {
    fitDIAExecutionBaseModel(data_subset, design_m, design_matrix, rownames(design_m), formula_string, NA,
      group_id = group_id, technical_replicate_id = technical_replicate_id, ruv = method)
  } else {
    fitProtDaBaseModel(data_subset, design_m, design_matrix, rownames(design_m), messageFn = silent,
      group_id = group_id, technical_replicate_id = technical_replicate_id)
  }
  identity <- if (stored) newWorkflowDiaResultIdentity(manager$.context$da_base_fit_reference, contrast_strings,
    treat_lfc_cutoff, eBayes_trend, eBayes_robust, paste("full-population-qvalue-BH-v1", method, sep = ":"),
    manager$.context$software)
  if (!is.null(identity)) {
    saved <- resolveWorkflowDiaResult(manager$.context$store, identity)
    if (identical(saved$status, "hit")) return(saved$value$value$public_result)
  }
  # KIT-434 (B1): an averaged fit is at unit level (`base$fit$design` is the unit design), so the exact refit runs on the
  # unit means of the same data, with no block; the fit's own design is the one the contrasts are re-parameterised from.
  averaged <- isTRUE(base$replicate_averaging$replicates_averaged)
  refit_data <- if (averaged) averageReplicateData(data_subset, base$replicate_averaging$unit_of_sample) else data_subset
  if (averaged) {
    # KIT-434 (I434-03): the estimability gates again on the units: a feature that loses a W or a batch coefficient there is not tested
    batch_columns <- if (is.null(batch_column)) character() else
      colnames(base$fit$design)[attr(base$fit$design, "assign") %in% match(batch_column, attr(stats::terms(formula), "term.labels"))]
    gated <- gateAveragedUnitFit(base$fit, refit_data, base$fit$design, batch_columns, contrast_matrix)
    base$fit <- gated$fit
    refit_data <- gated$data
    base$replicate_averaging$unit_not_tested_w <- gated$w
    base$replicate_averaging$unit_not_tested_batch <- gated$batch
  }
  refit <- function(design) {
    if (averaged || !isTRUE(base$uses_duplicate_correlation)) return(limma::lmFit(refit_data, design = design))
    limma::lmFit(data_subset, design = design, block = base$block, correlation = base$consensus_correlation)
  }
  contrastsFitFn <- if (exact) {
    \(fit, contrasts) ruvExactContrastsFit(fit, contrasts, if (averaged) base$fit$design else design_m, refit)
  } else {
    limma::contrasts.fit
  }
  model <- applyProtDaContrastModel(base, contrast_matrix, treat_lfc_cutoff = treat_lfc_cutoff,
    eBayes_trend = eBayes_trend, eBayes_robust = eBayes_robust, contrastsFitFn = contrastsFitFn,
    treatFn = \(fit, lfc) limma::treat(fit, lfc = lfc, trend = eBayes_trend, robust = eBayes_robust), messageFn = silent)
  result <- buildProtDaResultTables(model, contrast_strings, messageFn = silent)
  if (length(batch_lost)) result$features_batch_not_estimable <- batch_lost
  if (!is.null(base$replicate_averaging)) result$replicate_averaging <- replicateAveragingPublic(base$replicate_averaging) # KIT-434: the decision of this fit, for the model record
  if (!is.null(identity)) {
    reference <- saveWorkflowDiaResult(manager$.context$store, list(schema = "prot_da_result_tables_v1",
      results = result$results, public_result = result), basename(tempfile("dia-ruv-model-result-")), identity)
    rootDIAProduct(manager, reference, list(manager$.context$da_base_fit_reference))
  }
  result
}

#' @param p_value_column The name of the raw p-value column (tidyverse style).
#' @param q_value_column The name of the q-value column (tidyverse style).
#' @param fdr_value_column The name of the fdr-value column (tidyverse style).
#' @description Run the linear model fitting and statistical tests for a set of contrasts, then adjust with Empirical Bayes function. A protein with no value in any analysed sample is not tested and is listed (`features_without_values`).
#' A comparison the model cannot estimate (its groups cannot be separated from another term) raises a warning that names it; its table is returned all the same.
#' @return A list containing two elements. $results returns a list of tables containing logFC and q-values. $fit.eb returns the Empiracle Bayes output object. `features_without_values`: present only when the data held proteins with no value in any analysed sample; their ids. Such a protein is a row of every table without statistics (`AveExpr` missing).
#' @export
#' @param weights,treat_lfc_cutoff,eBayes_trend,eBayes_robust Runtime inputs used by this function; see the usage section for accepted values.
#' @param ruv_removed_k The number of factors the RUV-III-C step removed from the corrected values being tested (the legacy route): the residual degrees of freedom are reduced by it and the variance rescaled before the empirical-Bayes step (KIT-303, VAL-499). `0` (the default) changes nothing.
#' @param group_id,technical_replicate_id Column names of the design's group and of the object's declared technical replicate column (KIT-035): the replicate block comes from the declared column, and a block spanned by the design runs standard lmFit with the reason recorded.
#' @details TREAT uses the same trend and robust settings as the moderated test (`eBayes_trend`, `eBayes_robust`; KIT-201).
#'   With both FALSE the TREAT statistics are those of one prior variance without the robust step, as before KIT-201.
runTestsContrasts <- function(data,
                              contrast_strings,
                              design_matrix,
                              formula_string,
                              p_value_column = raw_pvalue,
                              q_value_column = fdr_qvalue,
                              fdr_value_column = fdr_value_bh_adjustment,
                              weights = NA,
                              treat_lfc_cutoff = NA,
                              eBayes_trend = FALSE,
                              eBayes_robust = FALSE,
                              group_id = "group",
                              technical_replicate_id = "replicates",
                              ruv_removed_k = 0L) {
  message(sprintf("   runTestsContrasts: data dims = %d x %d, %d contrasts", nrow(data), ncol(data), length(contrast_strings)))
  message(sprintf("   runTestsContrasts: contrasts = %s", paste(contrast_strings, collapse = ", ")))
  message(sprintf("   runTestsContrasts: treat_lfc_cutoff = %s", treat_lfc_cutoff))

  # Create formula and design matrix
  ff <- as.formula(formula_string)
  assertOmicsDaDesignValues(design_matrix, formula_string, colnames(data))
  design_matrix <- asOmicsDesignLabels(design_matrix)
  mod_frame <- model.frame(ff, design_matrix)
  design_m <- model.matrix(ff, mod_frame)
  message(sprintf("   runTestsContrasts: design_m dims = %d x %d", nrow(design_m), ncol(design_m)))

  # Subset data to match design matrix
  data_subset <- data[, rownames(design_m), drop = FALSE] # KIT-064 (roar BUG-14)
  message(sprintf("   runTestsContrasts: data_subset dims = %d x %d", nrow(data_subset), ncol(data_subset)))

  # Create contrast matrix
  message("   runTestsContrasts: Creating contrast matrix...")
  contr.matrix <- makeOmicsContrasts(contrast_strings, colnames(design_m))
  message(sprintf("   runTestsContrasts: contr.matrix dims = %d x %d", nrow(contr.matrix), ncol(contr.matrix)))
  # VAL-1258: the app leaves such a comparison out before this call; a script gets its table as before, with a warning
  unestimable <- daSplitEstimableContrasts(design_m, contrast_strings, design_matrix, formula_string,
    one_sample = FALSE)$not_estimable
  if (length(unestimable)) {
    warning(paste("The model cannot estimate the comparison(s)",
      paste(vapply(unestimable, function(item) item$comparison, character(1L)), collapse = ", "),
      "under this formula; their fold changes and p-values do not measure them."), call. = FALSE)
  }

  # Check weights
  if (!is.null(weights) && !(length(weights) == 1L && is.na(weights))) { # KIT-064 (roar BUG-05): a matrix has no scalar NA
    message("   runTestsContrasts: Attaching weights...")
    if (nrow(weights) == nrow(design_m)) {
      design_m <- cbind(design_m, weights)
    } else {
      stop("Stop: nrow(weights) should be equal to nrow(design_m)")
    }
  }

  # Run limma analysis
  message("   runTestsContrasts: Running lmFit...")

  # Check for technical replicates
  # Blocking factor should be constructed from replicate ID (biological replicate)
  # But we need to ensure it maps correctly to the samples in the subset
  # The design_matrix here is already subsetted/ordered match mod_frame in model.matrix construction
  # However, we need the original columns (group, replicates) which might be in the 'design_matrix' argument (which is the params data.frame)
  # BUT 'design_matrix' input argument is strictly the data.frame with metadata

  # Ensure we have the metadata for the subsetted samples
  # The samples in data_subset are columns matching rownames(design_m)
  # design_m was created from design_matrix (the metadata dataframe)
  samples_in_model <- rownames(design_m)

  # KIT-303: with factors removed by RUV-III-C (the legacy route) the base fit's identity names the adjustment, so a fit
  # made without it is never served for it
  ruv_removed_k <- as.integer(ruv_removed_k %||% 0L)
  base_fit_artifact <- fitDIAExecutionBaseModel(data_subset, design_m,
    design_matrix, samples_in_model, formula_string, weights,
    group_id = group_id, technical_replicate_id = technical_replicate_id,
    ruv = if (ruv_removed_k > 0L) sprintf("accepted-ruv-component:ruv-df-adjusted-k%d", ruv_removed_k) else "accepted-ruv-component",
    ruv_removed_k = ruv_removed_k)

  # KIT-201 (VAL-127, VAL-131): TREAT takes the moderated test's trend and robust settings, except while a DA made
  # before that change replays (the earlier rule: treat()'s own defaults, one prior variance without the robust step).
  treat_moderated <- workflowTreatModerationCurrent()
  saved_manager <- getDIAActiveManager()
  saved_identity <- NULL
  if (usesDIAReferenceStates(saved_manager) && isTRUE(saved_manager$.context$da_reference_execution)) {
    # The result's identity names the current rule, so a replayed (earlier-rule) result and a new one never share it.
    adjustment <- paste("full-population-qvalue-BH-v1", rlang::as_name(rlang::ensym(p_value_column)),
      rlang::as_name(rlang::ensym(q_value_column)), rlang::as_name(rlang::ensym(fdr_value_column)), sep = ":")
    if (treat_moderated) adjustment <- paste(adjustment, "treat-moderated-v2", sep = ":")
    if (ruv_removed_k > 0L) adjustment <- paste(adjustment, sprintf("ruv-df-adjusted-k%d", ruv_removed_k), sep = ":")
    saved_identity <- newWorkflowDiaResultIdentity(saved_manager$.context$da_base_fit_reference,
      contrast_strings, treat_lfc_cutoff, eBayes_trend, eBayes_robust, adjustment,
      saved_manager$.context$software)
    saved_result <- resolveWorkflowDiaResult(saved_manager$.context$store, saved_identity)
    if (identical(saved_result$status, "hit")) return(saved_result$value$value$public_result)
  }

  contrast_artifact <- applyProtDaContrastModel(base_fit_artifact, contr.matrix,
    treat_lfc_cutoff = treat_lfc_cutoff, eBayes_trend = eBayes_trend,
    eBayes_robust = eBayes_robust, contrastsFitFn = contrasts.fit,
    eBayesFn = eBayes, treatFn = \(fit, lfc) limma::treat(fit, lfc = lfc, trend = treat_moderated && isTRUE(eBayes_trend),
      robust = treat_moderated && isTRUE(eBayes_robust)))
  eb.fit <- contrast_artifact$moderated_fit
  without_values <- contrast_artifact$features_without_values # KIT-200: NULL when every protein has a value

  # Run treat or standard analysis
  t.fit <- contrast_artifact$public_fit
  result_tables <- NA
  if (!is.na(treat_lfc_cutoff)) {
    message(sprintf("   runTestsContrasts: Processing %d contrasts with topTreat...", length(contrast_strings)))
    # Track qvalue failures for user notification
    qvalue_failures <- list()

    result_tables <- purrr::map(
      contrast_strings,
      function(contrast) {
        message(sprintf("      [map] Processing contrast: %s", contrast))
        qvalue_failed <- FALSE

        tryCatch(
          {
            message(sprintf("      About to call topTreat with coef = %s", contrast))
            da_tbl <- topTreat(t.fit, coef = contrast, n = Inf)
            message(sprintf("      [map] topTreat success: %d rows", nrow(da_tbl)))

            message("      Adding qvalue column...")
            # Safe qvalue computation: handle invalid p-values (NA, Inf, NaN)
            valid_p_idx <- which(!is.na(da_tbl$P.Value) & is.finite(da_tbl$P.Value))
            if (length(valid_p_idx) > 0) {
              # Compute q-values only for valid p-values
              valid_p_values <- da_tbl$P.Value[valid_p_idx]

              # Diagnostic: Log p-value distribution statistics
              message(sprintf("      Diagnostic: Valid p-values: %d of %d total", length(valid_p_idx), nrow(da_tbl)))
              message(sprintf("      Diagnostic: P-value range: [%.6f, %.6f]", min(valid_p_values), max(valid_p_values)))
              message(sprintf("      Diagnostic: P-value mean: %.6f, median: %.6f", mean(valid_p_values), median(valid_p_values)))

              # Edge case checks that might cause qvalue() to fail
              all_zeros <- all(valid_p_values == 0)
              all_ones <- all(valid_p_values == 1)
              too_few <- length(valid_p_values) < 3

              if (all_zeros) {
                message("      Warning: All p-values are 0 - qvalue() cannot compute, using p.adjust()")
                use_qvalue <- FALSE
              } else if (all_ones) {
                message("      Warning: All p-values are 1 - qvalue() may fail, using p.adjust()")
                use_qvalue <- FALSE
              } else if (too_few) {
                message(sprintf("      Warning: Too few p-values (%d < 3) for qvalue() estimation, using p.adjust()", length(valid_p_values)))
                use_qvalue <- FALSE
              } else {
                use_qvalue <- TRUE
              }

              q_values_all <- rep(NA_real_, nrow(da_tbl))
              if (use_qvalue) {
                # KIT-249: the handler's value is assigned in this frame (as adjustProtDaResultTable does); assigned
                # inside the handler, the Benjamini-Hochberg fallback went to a local copy and fdr_qvalue stayed NA.
                q_values_all[valid_p_idx] <- tryCatch(
                  {
                    q_values_valid <- qvalue(valid_p_values)$q
                    message("      qvalue() computation successful")
                    q_values_valid
                  },
                  error = function(e) {
                    qvalue_failed <<- TRUE
                    message(sprintf("      Warning: qvalue() failed during computation: %s", e$message))
                    message(sprintf("      Diagnostic: P-value distribution may be problematic for qvalue smoothing algorithm"))
                    message(sprintf("      Diagnostic: Falling back to p.adjust() method='BH' (Benjamini-Hochberg FDR)"))
                    message(sprintf("      Diagnostic: Assigned %d p.adjust() values to q-value column", length(valid_p_idx)))
                    # Fallback to p.adjust if qvalue fails
                    p.adjust(valid_p_values, method = "BH")
                  }
                )
              } else {
                # Use p.adjust directly for edge cases. KIT-064 addendum (roar BUG-21, the reviewer's correction): this
                # branch runs in the contrast function's own frame, where `qvalue_failed` is declared, so a `<<-` here
                # skipped it (the contrast's q-value warning was never recorded and a global leaked); `<-` it is.
                qvalue_failed <- TRUE
                q_values_all[valid_p_idx] <- p.adjust(valid_p_values, method = "BH")
                message("      Using p.adjust() due to edge case detection")
                message(sprintf("      Diagnostic: Assigned %d p.adjust() values to q-value column", length(valid_p_idx)))
              }
            } else {
              # All p-values are invalid, set all q-values to NA
              q_values_all <- rep(NA_real_, nrow(da_tbl))
              message("      Warning: All p-values are invalid (NA, Inf, or NaN), setting q-values to NA")
            }

            # Debug: Verify assignment before mutate
            message(sprintf("      Diagnostic: q_values_all has %d non-NA values before assignment", sum(!is.na(q_values_all))))

            da_tbl <- da_tbl |>
              mutate({{ q_value_column }} := q_values_all)

            # Debug: Verify assignment after mutate
            assigned_col <- da_tbl[[rlang::as_name(rlang::ensym(q_value_column))]]
            message(sprintf("      Diagnostic: Assigned column has %d non-NA values after mutate", sum(!is.na(assigned_col))))
            message("      qvalue column added")

            message("      Adding FDR column...")
            # Use the same safe logic for FDR column - only compute for valid p-values
            fdr_values_all <- rep(NA_real_, nrow(da_tbl))
            if (length(valid_p_idx) > 0) {
              fdr_values_all[valid_p_idx] <- p.adjust(valid_p_values, method = "BH")
            }
            da_tbl <- da_tbl |>
              mutate({{ fdr_value_column }} := fdr_values_all)
            message("      FDR column added")

            message("      Renaming P.Value column...")
            da_tbl <- da_tbl |>
              dplyr::rename({{ p_value_column }} := P.Value)
            message("      P.Value column renamed")

            message(sprintf("   [map] Completed processing contrast: %s", contrast))
            if (qvalue_failed) {
              qvalue_failures[[contrast]] <<- TRUE
            }
            da_tbl <- appendProtDaUntestedRows(da_tbl, without_values) # KIT-200: after q and BH (not in the family)
            return(da_tbl)
          },
          error = function(e) {
            message(sprintf("      [map] ERROR in contrast %s: %s", contrast, e$message))
            message(sprintf("      [map] ERROR call stack: %s", capture.output(traceback())))
            stop(e)
          }
        )
      }
    )
  } else {
    message("   runTestsContrasts: Running standard analysis...")

    message(sprintf("   runTestsContrasts: Processing %d contrasts with topTable...", length(contrast_strings)))
    # Track qvalue failures for user notification
    qvalue_failures <- list()

    result_tables <- purrr::map(
      contrast_strings,
      function(contrast) {
        message(sprintf("      [map] Processing contrast: %s", contrast))
        qvalue_failed <- FALSE

        tryCatch(
          {
            message(sprintf("      About to call topTable with coef = %s", contrast))
            da_tbl <- topTable(t.fit, coef = contrast, number = Inf)
            message(sprintf("      [map] topTable success: %d rows", nrow(da_tbl)))

            message("      Adding qvalue column...")
            # Safe qvalue computation: handle invalid p-values (NA, Inf, NaN)
            valid_p_idx <- which(!is.na(da_tbl$P.Value) & is.finite(da_tbl$P.Value))
            if (length(valid_p_idx) > 0) {
              # Compute q-values only for valid p-values
              valid_p_values <- da_tbl$P.Value[valid_p_idx]

              # Diagnostic: Log p-value distribution statistics
              message(sprintf("      Diagnostic: Valid p-values: %d of %d total", length(valid_p_idx), nrow(da_tbl)))
              message(sprintf("      Diagnostic: P-value range: [%.6f, %.6f]", min(valid_p_values), max(valid_p_values)))
              message(sprintf("      Diagnostic: P-value mean: %.6f, median: %.6f", mean(valid_p_values), median(valid_p_values)))

              # Edge case checks that might cause qvalue() to fail
              all_zeros <- all(valid_p_values == 0)
              all_ones <- all(valid_p_values == 1)
              too_few <- length(valid_p_values) < 3

              if (all_zeros) {
                message("      Warning: All p-values are 0 - qvalue() cannot compute, using p.adjust()")
                use_qvalue <- FALSE
              } else if (all_ones) {
                message("      Warning: All p-values are 1 - qvalue() may fail, using p.adjust()")
                use_qvalue <- FALSE
              } else if (too_few) {
                message(sprintf("      Warning: Too few p-values (%d < 3) for qvalue() estimation, using p.adjust()", length(valid_p_values)))
                use_qvalue <- FALSE
              } else {
                use_qvalue <- TRUE
              }

              q_values_all <- rep(NA_real_, nrow(da_tbl))
              if (use_qvalue) {
                # KIT-249: the handler's value is assigned in this frame (as adjustProtDaResultTable does); assigned
                # inside the handler, the Benjamini-Hochberg fallback went to a local copy and fdr_qvalue stayed NA.
                q_values_all[valid_p_idx] <- tryCatch(
                  {
                    q_values_valid <- qvalue(valid_p_values)$q
                    message("      qvalue() computation successful")
                    q_values_valid
                  },
                  error = function(e) {
                    qvalue_failed <<- TRUE
                    message(sprintf("      Warning: qvalue() failed during computation: %s", e$message))
                    message(sprintf("      Diagnostic: P-value distribution may be problematic for qvalue smoothing algorithm"))
                    message(sprintf("      Diagnostic: Falling back to p.adjust() method='BH' (Benjamini-Hochberg FDR)"))
                    message(sprintf("      Diagnostic: Assigned %d p.adjust() values to q-value column", length(valid_p_idx)))
                    # Fallback to p.adjust if qvalue fails
                    p.adjust(valid_p_values, method = "BH")
                  }
                )
              } else {
                # Use p.adjust directly for edge cases. KIT-064 addendum (roar BUG-21, the reviewer's correction): this
                # branch runs in the contrast function's own frame, where `qvalue_failed` is declared, so a `<<-` here
                # skipped it (the contrast's q-value warning was never recorded and a global leaked); `<-` it is.
                qvalue_failed <- TRUE
                q_values_all[valid_p_idx] <- p.adjust(valid_p_values, method = "BH")
                message("      Using p.adjust() due to edge case detection")
                message(sprintf("      Diagnostic: Assigned %d p.adjust() values to q-value column", length(valid_p_idx)))
              }
            } else {
              # All p-values are invalid, set all q-values to NA
              q_values_all <- rep(NA_real_, nrow(da_tbl))
              message("      Warning: All p-values are invalid (NA, Inf, or NaN), setting q-values to NA")
            }

            # Debug: Verify assignment before mutate
            message(sprintf("      Diagnostic: q_values_all has %d non-NA values before assignment", sum(!is.na(q_values_all))))

            da_tbl <- da_tbl |>
              mutate({{ q_value_column }} := q_values_all)

            # Debug: Verify assignment after mutate
            assigned_col <- da_tbl[[rlang::as_name(rlang::ensym(q_value_column))]]
            message(sprintf("      Diagnostic: Assigned column has %d non-NA values after mutate", sum(!is.na(assigned_col))))
            message("      qvalue column added")

            message("      Adding FDR column...")
            # Use the same safe logic for FDR column - only compute for valid p-values
            fdr_values_all <- rep(NA_real_, nrow(da_tbl))
            if (length(valid_p_idx) > 0) {
              fdr_values_all[valid_p_idx] <- p.adjust(valid_p_values, method = "BH")
            }
            da_tbl <- da_tbl |>
              mutate({{ fdr_value_column }} := fdr_values_all)
            message("      FDR column added")

            message("      Renaming P.Value column...")
            da_tbl <- da_tbl |>
              dplyr::rename({{ p_value_column }} := P.Value)
            message("      P.Value column renamed")

            message(sprintf("   [map] Completed processing contrast: %s", contrast))
            if (qvalue_failed) {
              qvalue_failures[[contrast]] <<- TRUE
            }
            da_tbl <- appendProtDaUntestedRows(da_tbl, without_values) # KIT-200: after q and BH (not in the family)
            return(da_tbl)
          },
          error = function(e) {
            message(sprintf("      [map] ERROR in contrast %s: %s", contrast, e$message))
            message(sprintf("      [map] ERROR call stack: %s", capture.output(traceback())))
            stop(e)
          }
        )
      }
    )
  }

  names(result_tables) <- contrast_strings
  result <- list(results = result_tables, fit.eb = t.fit, qvalue_warnings = qvalue_failures)
  # KIT-200: present only when some protein had no value in any analysed sample, so other results are unchanged.
  if (length(without_values)) result$features_without_values <- without_values
  if (!is.null(base_fit_artifact$replicate_averaging)) result$replicate_averaging <- replicateAveragingPublic(base_fit_artifact$replicate_averaging) # KIT-434
  if (!is.null(saved_identity)) {
    saved_reference <- saveWorkflowDiaResult(saved_manager$.context$store,
      list(schema = "prot_da_result_tables_v1", results = result_tables, public_result = result),
      basename(tempfile("dia-contrasted-fit-")), saved_identity)
    rootDIAProduct(saved_manager, saved_reference, list(saved_manager$.context$da_base_fit_reference))
  }
  return(result)
}
