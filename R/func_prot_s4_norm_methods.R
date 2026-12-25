## ----------------------------------------------------------------------------------------------------------------------------------------------------------------------
resolveProtLimmaNormalizer <- function(functionName, envir = parent.frame()) {
  normalizer <- get0(functionName, envir = envir, mode = "function", inherits = TRUE)
  if (is.function(normalizer)) {
    return(normalizer)
  }
  getExportedValue("limma", functionName)
}

orientProtRuvCorrectedMatrix <- function(correctedMatrix, featureIds, sampleIds) {
  if (!is.matrix(correctedMatrix)) {
    stop("RUV correction returned a non-matrix result.")
  }

  rowNames <- rownames(correctedMatrix)
  colNames <- colnames(correctedMatrix)

  if (!is.null(rowNames) && !is.null(colNames)) {
    if (all(featureIds %in% rowNames) && all(sampleIds %in% colNames)) {
      return(correctedMatrix[featureIds, sampleIds, drop = FALSE])
    }

    if (all(sampleIds %in% rowNames) && all(featureIds %in% colNames)) {
      return(t(correctedMatrix[sampleIds, featureIds, drop = FALSE]))
    }
  }

  if (nrow(correctedMatrix) == length(featureIds) && ncol(correctedMatrix) == length(sampleIds)) {
    rownames(correctedMatrix) <- featureIds
    colnames(correctedMatrix) <- sampleIds
    return(correctedMatrix)
  }

  if (nrow(correctedMatrix) == length(sampleIds) && ncol(correctedMatrix) == length(featureIds)) {
    correctedMatrix <- t(correctedMatrix)
    rownames(correctedMatrix) <- featureIds
    colnames(correctedMatrix) <- sampleIds
    return(correctedMatrix)
  }

  stop("RUV correction returned a matrix with incompatible dimensions.")
}

#' @title Normalise between Arrays
#' @export
#' @param theObject Object of class ProteinQuantitativeData
#' @param normalisation_method Method to use for normalisation. Options are cyclicloess, quantile, scale, none
setMethod(
  f = "normaliseBetweenSamples",
  signature = "ProteinQuantitativeData",
  definition = function(theObject, normalisation_method = NULL) {
    protein_quant_table <- theObject@protein_quant_table
    protein_id_column <- theObject@protein_id_column
    design_matrix <- theObject@design_matrix
    sample_id <- theObject@sample_id

    normalisation_method <- checkParamsObjectFunctionSimplify(
      theObject,
      "normalisation_method",
      "cyclicloess"
    )

    theObject <- updateParamInObject(theObject, "normalisation_method")
    warnOmicsScaleNormalisationNotOffered(normalisation_method) # VAL-1203

    frozen_protein_matrix <- protein_quant_table |>
      column_to_rownames(protein_id_column) |>
      as.matrix()

    frozen_protein_matrix[!is.finite(frozen_protein_matrix)] <- NA

    # KIT-242 Part C (VAL-242 OD-1 (c) by parity; the rule of item 1a): a sample with no value is empty in the only
    # table, so it leaves the table, the DPC EList and the design (cleanDesignMatrix below) before the method runs, with a
    # notice; a failure of the method stops. A record made before replays with the earlier rule
    # (`workflowReplayRuleMarkers$protein_normalisation_fallback`).
    fallback <- workflowReplayRuleMarkers$protein_normalisation_fallback
    current_rule <- !identical(getOption(fallback$option), fallback$earlier)
    removed_samples <- character()
    if (current_rule) {
      removed_samples <- colnames(frozen_protein_matrix)[colSums(!is.na(frozen_protein_matrix)) == 0]
      if (length(removed_samples)) {
        frozen_protein_matrix <- frozen_protein_matrix[, setdiff(colnames(frozen_protein_matrix), removed_samples), drop = FALSE]
        rlang::warn(sprintf(paste("Samples %s have no value in the protein table and were removed from the table, the design",
          "and the quantified EList before between-sample normalisation."), paste(removed_samples, collapse = ", ")),
          class = "omics_normalisation_sample_removed", sample = removed_samples)
      }
    }

    normalised_frozen_protein_matrix <- frozen_protein_matrix

    print(paste0("normalisation_method = ", normalisation_method))

    # KIT-109 (A101-08): one method-to-normaliser lookup for the protein table and, below, the DPC EList. `none` (and
    # any other name) has no normaliser and leaves the matrix as it is.
    normaliser <- switch(normalisation_method,
      cyclicloess = "normalizeCyclicLoess",
      quantile = "normalizeQuantiles",
      scale = "normalizeMedianAbsValues"
    )
    if (!is.null(normaliser)) {
      normalised_frozen_protein_matrix <- if (!current_rule) resolveProtLimmaNormalizer(normaliser)(frozen_protein_matrix) else
        tryCatch(resolveProtLimmaNormalizer(normaliser)(frozen_protein_matrix), error = function(e) {
          abortOmicsNormalisation("protein_quant_table", "normaliser_error", normalisation_method, sprintf(paste("Between-sample",
            "normalisation (%s) failed on the protein table: %s. The step was not completed."), normalisation_method,
            conditionMessage(e)), parent = e)
        })
    }

    normalised_frozen_protein_matrix[!is.finite(normalised_frozen_protein_matrix)] <- NA

    # normalised_frozen_protein_matrix_filt <- as.data.frame( normalised_frozen_protein_matrix ) |>
    #   dplyr::filter( if_all( everything(), \(x) { !is.na(x) } ) ) |>
    #   as.matrix()

    theObject@protein_quant_table <- normalised_frozen_protein_matrix |>
      as.data.frame() |>
      rownames_to_column(protein_id_column)

    # KIT-101 F-23: on the DIA_LIMPA route the DA (dpcDE) fits the DPC quantification's EList, not the protein table,
    # so a chosen method is applied to the EList's E as well, with the same normaliser. The standard errors and
    # observation counts are kept as quantified (as the RUV-III correction mode keeps them). `none` leaves the
    # results untouched.
    limpa_results <- theObject@args$limpa_dpc_quant_results
    # KIT-242 Part C: the samples removed from the table leave the EList too (limma's EList subsetting keeps its matrices
    # aligned), whatever the method.
    if (length(removed_samples) && is.list(limpa_results) && !is.null(limpa_results$quantified_elist)) {
      elist <- limpa_results$quantified_elist
      kept_samples <- setdiff(colnames(elist$E), removed_samples)
      limpa_results$quantified_elist <- if (inherits(elist, "EList")) elist[, kept_samples] else {
        elist$E <- elist$E[, kept_samples, drop = FALSE]
        elist
      }
      theObject@args$limpa_dpc_quant_results <- limpa_results
    }
    if (!identical(normalisation_method, "none") && is.list(limpa_results) &&
        !is.null(limpa_results$quantified_elist)) {
      if (!is.null(normaliser)) {
        elist_matrix <- limpa_results$quantified_elist$E
        elist_matrix[!is.finite(elist_matrix)] <- NA
        normalised_elist_matrix <- resolveProtLimmaNormalizer(normaliser)(elist_matrix)
        normalised_elist_matrix[!is.finite(normalised_elist_matrix)] <- NA
        dimnames(normalised_elist_matrix) <- dimnames(limpa_results$quantified_elist$E)
        limpa_results$quantified_elist$E <- normalised_elist_matrix
        theObject@args$limpa_dpc_quant_results <- limpa_results
      }
    }

    theObject <- cleanDesignMatrix(theObject)

    updated_object <- theObject

    return(updated_object)
  }
)

#' @export
setMethod(
  f = "ruvCancor",
  signature = "ProteinQuantitativeData",
  definition = function(theObject, ctrl = NULL, num_components_to_impute = NULL, ruv_grouping_variable = NULL) {

    protein_quant_table <- theObject@protein_quant_table
    protein_id_column <- theObject@protein_id_column
    design_matrix <- theObject@design_matrix
    group_id <- theObject@group_id
    sample_id <- theObject@sample_id

    ctrl <- checkParamsObjectFunctionSimplify(theObject, "ctrl", NULL)
    num_components_to_impute <- checkParamsObjectFunctionSimplify(theObject, "num_components_to_impute", 2)
    ruv_grouping_variable <- checkParamsObjectFunctionSimplify(theObject, "ruv_grouping_variable", NULL)


    theObject <- updateParamInObject(theObject, "ctrl")
    theObject <- updateParamInObject(theObject, "num_components_to_impute")
    theObject <- updateParamInObject(theObject, "ruv_grouping_variable")

    if (!ruv_grouping_variable %in% colnames(design_matrix)) {
      stop(paste0(
        "The 'ruv_grouping_variable = ",
        ruv_grouping_variable,
        "' is not a column in the design matrix."
      ))
    }

    if (is.na(num_components_to_impute) || num_components_to_impute < 1) {
      stop(paste0("The num_components_to_impute = ", num_components_to_impute, " value is invalid."))
    }

    if (length(ctrl) < 5) {
      stop(paste0("The number of negative control molecules entered is less than 5. Please check the 'ctl' parameter."))
    }

    Y <- prepareRuvCancorInput(theObject, num_components_to_impute)
    ruvCancorFromInput(Y, theObject, ctrl, ruv_grouping_variable)
  }
)

#' The sample-by-protein input of the canonical-correlation plot: the normalised matrix, NIPALS-imputed
#' when it has missing values. It does not depend on the control set, so a percentage sweep prepares it
#' once (KIT-005, user decision 2026-10-10) and `ruvCancor` prepares it for a single call; both paths
#' compute the same matrix.
#' @noRd
prepareRuvCancorInput <- function(theObject, num_components_to_impute) {
  design_matrix <- theObject@design_matrix
  sample_columns <- design_matrix |> dplyr::pull(!!sym(theObject@sample_id))
  normalised_frozen_protein_matrix_filt <- theObject@protein_quant_table |>
    column_to_rownames(theObject@protein_id_column) |>
    as.matrix()
  Y <- t(normalised_frozen_protein_matrix_filt[, sample_columns])
  if (length(which(is.na(normalised_frozen_protein_matrix_filt))) > 0) {
    Y <- imputeNipalsMatrix(t(normalised_frozen_protein_matrix_filt[, sample_columns]),
      ncomp = num_components_to_impute
    )
  }
  Y
}

#' The canonical-correlation plot for one control set on a prepared input (see `prepareRuvCancorInput`).
#' @noRd
ruvCancorFromInput <- function(Y, theObject, ctrl, ruv_grouping_variable) {
  # VAL-1257: the factors are estimated from the ordinary samples (imputation above used every sample).
  ordinary <- omicsDesignSampleRoles(theObject@design_matrix) == "sample"
  cancorplot_r2 <- ruv_cancorplot(Y[ordinary, , drop = FALSE],
    X = dplyr::pull(theObject@design_matrix, !!sym(ruv_grouping_variable))[ordinary],
    ctl = ctrl
  )
  cancorplot_r2
}

## ----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#' @export
setMethod(
  f = "ruvIII_C_Varying",
  signature = "ProteinQuantitativeData",
  definition = function(theObject, ruv_grouping_variable = NULL, ruv_number_k = NULL, ctrl = NULL) {
    protein_quant_table <- theObject@protein_quant_table
    protein_id_column <- theObject@protein_id_column
    design_matrix <- theObject@design_matrix
    group_id <- theObject@group_id
    sample_id <- theObject@sample_id
    replicate_group_column <- theObject@technical_replicate_id


    ruv_grouping_variable <- checkParamsObjectFunctionSimplify(theObject, "ruv_grouping_variable", NULL)
    k <- checkParamsObjectFunctionSimplify(theObject, "ruv_number_k", NULL)
    ctrl <- checkParamsObjectFunctionSimplify(theObject, "ctrl", NULL)
    k <- validateProtNormRuvK(k, "ruv_number_k")

    theObject <- updateParamInObject(theObject, "ruv_grouping_variable")
    theObject <- updateParamInObject(theObject, "ruv_number_k")
    theObject <- updateParamInObject(theObject, "ctrl")

    normalised_frozen_protein_matrix_filt <- protein_quant_table |>
      column_to_rownames(protein_id_column) |>
      as.matrix()

    sample_ids <- design_matrix |>
      dplyr::pull(!!sym(sample_id)) |>
      as.character()

    feature_ids <- rownames(normalised_frozen_protein_matrix_filt)

    Y <- t(normalised_frozen_protein_matrix_filt[, sample_ids, drop = FALSE])
    # RUV-III cannot estimate more factors than it has control proteins observed in every sample; with
    # fewer it returns no finite values and the corrected table would be empty (KIT-005, 2026-10-10).
    complete_controls <- sum(ruvCompleteControlRows(theObject)[which(ctrl)], na.rm = TRUE)
    if (k > complete_controls) {
      cli::cli_abort(c("RUV-III cannot estimate {k} factor{?s} from {complete_controls} control protein{?s} observed in every sample",
        i = "choose a smaller k or a larger control set, filter for completeness first, or run normalisation without RUV"), class = "prot_ruv_insufficient_controls")
    }

    # Replicate sets: technical replicates when the design has them, else the grouping variable.
    replicate_blocks <- resolveProtRuvReplicateBlocks(design_matrix, sample_id, group_id,
      replicate_group_column, ruv_grouping_variable)
    ruv_replicate_structure <- replicate_blocks$structure
    theObject <- updateParamInObject(theObject, "ruv_replicate_structure")
    M <- getRuvIIIReplicateMatrixHelper(
      replicate_blocks$design,
      !!sym(sample_id),
      .ruv_replicate_block
    )

    # KIT-301 (VAL-484): with missing values, the directions come from the NIPALS-filled matrix. The fill uses 5
    # components, the number of the Automatic sweep (`findBestNegCtrlPercentage`, `num_components_to_impute`).
    cln_mat <- if (ruvIIICNeedsFill(Y, k)) {
      ruvIIICCorrect(
        k = k,
        Y = Y,
        M = M,
        toCorrect = colnames(Y),
        potentialControls = names(ctrl[which(ctrl)]),
        ncomp = 5L
      )
    } else {
      RUVIII_C_Varying(
        k = k,
        Y = Y,
        M = M,
        toCorrect = colnames(Y),
        potentialControls = names(ctrl[which(ctrl)])
      )
    }

    cln_mat_4 <- orientProtRuvCorrectedMatrix(
      correctedMatrix = cln_mat,
      featureIds = feature_ids,
      sampleIds = sample_ids
    )
    # KIT-123 R2: the correction keeps each protein's level (`restoreRuvFeatureLevels`).
    cln_mat_4 <- restoreRuvFeatureLevels(cln_mat_4,
      normalised_frozen_protein_matrix_filt[feature_ids, sample_ids, drop = FALSE])
    # KIT-308 (VAL-525): the features RUV-III-C could not correct (every value missing) leave the table here; their ids are
    # kept in the correction record so that the test lists them as not tested.
    uncorrected_features <- rownames(cln_mat_4)[rowSums(is.finite(cln_mat_4)) == 0]
    cln_mat_4 <- cln_mat_4[rowSums(is.finite(cln_mat_4)) > 0, , drop = FALSE]
    cln_mat_4 <- cln_mat_4[, colSums(is.finite(cln_mat_4)) > 0, drop = FALSE]
    if (nrow(cln_mat_4) == 0L || ncol(cln_mat_4) == 0L) {
      cli::cli_abort("RUV-III produced no finite corrected values (k = {k}, {sum(ctrl)} controls)",
        class = "prot_ruv_empty_result")
    }

    ruv_normalised_results_cln <- cln_mat_4 |>
      as.data.frame() |>
      rownames_to_column(protein_id_column)

    theObject@protein_quant_table <- ruv_normalised_results_cln

    # KIT-303 (K303I-01): the correction applied, recorded under a fixed key by assignment (the `updateParamInObject` keys carry
    # the caller's name, and the configuration's [ruvIII_C_Varying] section holds a default, so neither says what was applied)
    theObject@args$ruv_correction_applied <- list(k = as.integer(k), grouping = ruv_grouping_variable,
      replicate_structure = ruv_replicate_structure, uncorrected_features = uncorrected_features)

    theObject <- cleanDesignMatrix(theObject)

    return(theObject)
  }
)
