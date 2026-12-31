# ----------------------------------------------------------------------------
# differentialAbundanceAnalysis
# ----------------------------------------------------------------------------
#' @export
setMethod(
  f = "differentialAbundanceAnalysis",
  signature = "ProteinQuantitativeData",
  definition = function(
    theObject,
    contrasts_tbl = NULL,
    formula_string = NULL,
    group_id = NULL,
    da_q_val_thresh = NULL,
    treat_lfc_cutoff = NULL,
    eBayes_trend = NULL,
    eBayes_robust = NULL,
    args_group_pattern = NULL,
    args_row_id = NULL,
    qvalue_column = NULL,
    raw_pvalue_column = "raw_pvalue"
  ) {
    # IMMEDIATE ERROR CATCH - Check if we even get here
    message("*** ENTERING differentialAbundanceAnalysis METHOD ***")
    message(sprintf("*** METHOD SIGNATURE MATCHED: ProteinQuantitativeData ***"))

    # Try to catch the index error immediately
    tryCatch(
      {
        message("*** Testing parameter access ***")
        if (!is.null(contrasts_tbl)) {
          test <- contrasts_tbl[[1]]
          message("*** Parameter access successful ***")
        }
      },
      error = function(e) {
        message(sprintf("*** IMMEDIATE ERROR: %s ***", e$message))
        message(sprintf("*** ERROR CLASS: %s ***", class(e)))
        stop(e)
      }
    )

    message(sprintf("   differentialAbundanceAnalysis: theObject class = %s", class(theObject)))
    message(sprintf("   differentialAbundanceAnalysis: contrasts_tbl provided = %s", !is.null(contrasts_tbl)))
    if (!is.null(contrasts_tbl)) {
      message(sprintf("   differentialAbundanceAnalysis: contrasts_tbl dims = %d x %d", nrow(contrasts_tbl), ncol(contrasts_tbl)))
      message(sprintf("   differentialAbundanceAnalysis: contrasts_tbl content = %s", paste(contrasts_tbl[[1]], collapse = ", ")))
    }

    # Wrap the helper function call in tryCatch to get better error info
    message("   differentialAbundanceAnalysis: About to call differentialAbundanceAnalysisHelper...")

    results_list <- tryCatch(
      {
        differentialAbundanceAnalysisHelper(theObject,
          contrasts_tbl = contrasts_tbl,
          formula_string = formula_string,
          group_id = group_id,
          da_q_val_thresh = da_q_val_thresh,
          treat_lfc_cutoff = treat_lfc_cutoff,
          eBayes_trend = eBayes_trend,
          eBayes_robust = eBayes_robust,
          args_group_pattern = args_group_pattern,
          args_row_id = args_row_id,
          qvalue_column = qvalue_column,
          raw_pvalue_column = raw_pvalue_column
        )
      },
      error = function(e) {
        # CRITICAL FIX: Use paste() for logger calls in error handlers to avoid interpolation bug
        message(paste("   differentialAbundanceAnalysis ERROR in helper function:", e$message))
        message(paste("   differentialAbundanceAnalysis ERROR call stack:", capture.output(traceback())))
        stop(e)
      }
    )

    message("   differentialAbundanceAnalysis: Helper function completed successfully!")
    return(results_list)
  }
)

# ----------------------------------------------------------------------------
# differentialAbundanceAnalysisHelper
# ----------------------------------------------------------------------------
#' @export
setMethod(
  f = "differentialAbundanceAnalysisHelper",
  signature = "ProteinQuantitativeData",
  definition = function(
    theObject,
    contrasts_tbl = NULL,
    formula_string = NULL,
    group_id = NULL,
    da_q_val_thresh = NULL,
    treat_lfc_cutoff = NULL,
    eBayes_trend = NULL,
    eBayes_robust = NULL,
    args_group_pattern = NULL,
    args_row_id = NULL,
    qvalue_column = NULL,
    raw_pvalue_column = "raw_pvalue"
  ) {

    # IMMEDIATE PARAMETER VALIDATION TO CATCH INDEX ERROR
    message(sprintf("      theObject is NULL: %s", is.null(theObject)))
    message(sprintf("      contrasts_tbl is NULL: %s", is.null(contrasts_tbl)))
    if (!is.null(contrasts_tbl)) {
      message(sprintf("      contrasts_tbl class: %s", class(contrasts_tbl)))
      message(sprintf("      contrasts_tbl type: %s", typeof(contrasts_tbl)))
      message("      contrasts_tbl print:")
      print(contrasts_tbl)
      message("      Trying to access contrasts_tbl[[1]]...")
      tryCatch(
        {
          first_col <- contrasts_tbl[[1]]
          message(sprintf("      SUCCESS: contrasts_tbl[[1]] class: %s", class(first_col)))
          message(sprintf("      SUCCESS: contrasts_tbl[[1]] length: %d", length(first_col)))
          message(sprintf("      SUCCESS: contrasts_tbl[[1]] content: %s", paste(first_col, collapse = ", ")))
        },
        error = function(e) {
          message(sprintf("      ERROR accessing contrasts_tbl[[1]]: %s", e$message))
        }
      )
    }

    # Extract parameters from S4 object with fallbacks
    contrasts_tbl <- checkParamsObjectFunctionSimplify(theObject, "contrasts_tbl", contrasts_tbl)
    formula_string <- checkParamsObjectFunctionSimplify(theObject, "formula_string", "~ 0 + group")
    group_id <- checkParamsObjectFunctionSimplify(theObject, "group_id", "group")
    da_q_val_thresh <- checkParamsObjectFunctionSimplify(theObject, "da_q_val_thresh", 0.05)
    treat_lfc_cutoff <- checkParamsObjectFunctionSimplify(theObject, "treat_lfc_cutoff", 0)
    eBayes_trend <- checkParamsObjectFunctionSimplify(theObject, "eBayes_trend", TRUE)
    eBayes_robust <- checkParamsObjectFunctionSimplify(theObject, "eBayes_robust", TRUE)
    args_group_pattern <- checkParamsObjectFunctionSimplify(theObject, "args_group_pattern", "(\\d+)")
    args_row_id <- checkParamsObjectFunctionSimplify(theObject, "args_row_id", "uniprot_acc")
    # KIT-325 (VAL-714): the column that decides significance. A caller's own `qvalue_column` is kept; otherwise the
    # method the object's DA settings name (Benjamini-Hochberg unless Storey's q-value was chosen).
    qvalue_column <- qvalue_column %||%
      daSignificanceColumn(theObject@args[["deAnalysisParameters"]][["da_significance_method"]])
    da_significance_method <- daSignificanceMethodOfColumn(qvalue_column)

    message(sprintf("   differentialAbundanceAnalysisHelper: formula_string = %s", formula_string))
    message(sprintf("   differentialAbundanceAnalysisHelper: group_id = %s", group_id))
    message(sprintf("   differentialAbundanceAnalysisHelper: da_q_val_thresh = %f", da_q_val_thresh))

    # Handle group names that start with numbers (same pattern as original wrapper)
    design_matrix <- theObject@design_matrix
    group_col <- design_matrix[[group_id]]
    message(sprintf("   differentialAbundanceAnalysisHelper: group_col length = %d", length(group_col)))
    message(sprintf("   differentialAbundanceAnalysisHelper: group_col content = %s", paste(head(group_col, 10), collapse = ", ")))

    # Check if any group names start with numbers and create mapping
    starts_with_number <- grepl("^[0-9]", group_col)
    message(sprintf("   differentialAbundanceAnalysisHelper: any start with number? %s", any(starts_with_number)))

    if (any(starts_with_number)) {

      original_groups <- unique(group_col)
      message(sprintf("   differentialAbundanceAnalysisHelper: original_groups = %s", paste(original_groups, collapse = ", ")))
      message(sprintf("   differentialAbundanceAnalysisHelper: About to process %d original groups with purrr::map_chr", length(original_groups)))

      tryCatch(
        {
          safe_groups <- daSafeGroupNames(original_groups)
          message("   differentialAbundanceAnalysisHelper: safe_groups processing SUCCESS")
        },
        error = function(e) {
          message(sprintf("   differentialAbundanceAnalysisHelper ERROR in safe_groups purrr::map_chr: %s", e$message))
          stop(e)
        }
      )

      group_mapping <- setNames(original_groups, safe_groups)
      original_contrasts <- safe_contrasts <- character() # filled when a comparisons table is renamed
      message("   differentialAbundanceAnalysisHelper: group_mapping created")

      # Update design matrix with safe names
      message("   differentialAbundanceAnalysisHelper: About to update design matrix with purrr::map_chr")
      tryCatch(
        {
          design_matrix[[group_id]] <- safe_groups[match(group_col, original_groups)]
          daAssertSameGroups(group_col, design_matrix[[group_id]])
          message("   differentialAbundanceAnalysisHelper: design matrix update SUCCESS")
        },
        error = function(e) {
          message(sprintf("   differentialAbundanceAnalysisHelper ERROR in design matrix purrr::map_chr: %s", e$message))
          stop(e)
        }
      )

      # Update contrasts table if it exists
      if (!is.null(contrasts_tbl)) {
        message("   differentialAbundanceAnalysisHelper: About to update contrasts table with purrr::map_chr")
        message(sprintf("   differentialAbundanceAnalysisHelper: contrasts_tbl[[1]] = %s", paste(contrasts_tbl[[1]], collapse = ", ")))

        tryCatch(
          {
            original_contrasts <- daContrastStrings(contrasts_tbl)
            contrasts_tbl <- daSafeContrastTable(contrasts_tbl, group_mapping)
            safe_contrasts <- daContrastStrings(contrasts_tbl)
            message("   differentialAbundanceAnalysisHelper: contrasts table update SUCCESS")
          },
          error = function(e) {
            message(sprintf("   differentialAbundanceAnalysisHelper ERROR in contrasts table purrr::map_chr: %s", e$message))
            stop(e)
          }
        )
      }

      theObject@design_matrix <- design_matrix
    }

    # Update object with validated parameters
    theObject <- updateParamInObject(theObject, "contrasts_tbl")
    theObject <- updateParamInObject(theObject, "formula_string")
    theObject <- updateParamInObject(theObject, "group_id")
    theObject <- updateParamInObject(theObject, "da_q_val_thresh")
    theObject <- updateParamInObject(theObject, "treat_lfc_cutoff")
    theObject <- updateParamInObject(theObject, "eBayes_trend")
    theObject <- updateParamInObject(theObject, "eBayes_robust")
    theObject <- updateParamInObject(theObject, "args_group_pattern")
    theObject <- updateParamInObject(theObject, "args_row_id")

    return_list <- list()
    return_list$theObject <- theObject
    return_list$da_significance_method <- da_significance_method # KIT-325: what decided significance in this run


    # Generate QC plots (RLE, PCA, density)
    # the figures carry the user's group names, not the fit's
    named_object <- if (exists("group_mapping")) {
      daRestoreObjectNames(theObject, group_mapping, safe_contrasts, original_contrasts)
    } else theObject
    rle_plot <- plotRle(theObject = named_object, theObject@group_id) +
      theme(axis.text.x = element_text(size = 13)) +
      theme(axis.text.y = element_text(size = 13)) +
      theme(axis.title.x = element_text(size = 12)) +
      theme(axis.title.y = element_text(size = 12)) +
      theme(plot.title = element_text(size = 12)) +
      theme(legend.text = element_text(size = 12)) +
      theme(legend.title = element_text(size = 12)) +
      xlab("Samples")

    return_list$rle_plot <- rle_plot

    pca_plot <- plotPca(named_object,
      grouping_variable = theObject@group_id,
      label_column = "",
      title = "",
      font_size = 8
    ) +
      theme_bw() +
      theme(axis.text.x = element_text(size = 12)) +
      theme(axis.text.y = element_text(size = 12)) +
      theme(axis.title.x = element_text(size = 12)) +
      theme(axis.title.y = element_text(size = 12)) +
      theme(plot.title = element_text(size = 12)) +
      theme(legend.text = element_text(size = 12)) +
      theme(legend.title = element_text(size = 12))

    return_list$pca_plot <- pca_plot

    pca_plot_with_labels <- plotPca(named_object,
      grouping_variable = theObject@group_id,
      label_column = theObject@sample_id,
      title = "",
      font_size = 8
    ) +
      theme_bw() +
      theme(axis.text.x = element_text(size = 12)) +
      theme(axis.text.y = element_text(size = 12)) +
      theme(axis.title.x = element_text(size = 12)) +
      theme(axis.title.y = element_text(size = 12)) +
      theme(plot.title = element_text(size = 12)) +
      theme(legend.text = element_text(size = 12)) +
      theme(legend.title = element_text(size = 12))

    return_list$pca_plot_with_labels <- pca_plot_with_labels

    # Count the number of values
    return_list$plot_num_of_values <- plotNumOfValuesNoLog(theObject@protein_quant_table)


    # Prepare design matrix for limma
    # VAL-1253: pooled and QC samples are in the plots above and not in the model.
    theObject <- omicsModelObject(theObject)

    rownames(theObject@design_matrix) <- theObject@design_matrix |> dplyr::pull(one_of(theObject@sample_id))


    # Run the core limma analysis using existing function
    protein_quant_matrix <- as.matrix(column_to_rownames(theObject@protein_quant_table, theObject@protein_id_column))
    
    # DEBUG: Check if rownames are blank
    if (any(rownames(protein_quant_matrix) == "") || any(is.na(rownames(protein_quant_matrix)))) {
      message("   WARNING DEBUG66: protein_quant_matrix has blank or NA rownames!")
      message(paste("      Sample of rownames:", paste(head(rownames(protein_quant_matrix), 5), collapse = ", ")))
    }
    
    # KIT-221 (VAL-193): the comparisons are read as text from a data frame, one per row of its first column (a tibble
    # and a data frame give the same comparisons; a factor column is read by its labels, not its integer codes, which
    # `topTreat()`/`topTable()` would use as `coef`); anything else is refused.
    if (!is.data.frame(contrasts_tbl)) {
      cli::cli_abort(c("{.arg contrasts_tbl} must be a data frame with one comparison per row in its first column",
        x = "it is {.obj_type_friendly {contrasts_tbl}}"), class = "prot_da_contrasts_invalid", call = NULL)
    }
    contrast_strings_to_use <- as.character(contrasts_tbl[[1]])
    not_estimable <- list() # VAL-1258: comparisons the fitted model cannot estimate are not tested; named with the reason
    message(paste("   differentialAbundanceAnalysisHelper: About to call runTestsContrasts with", length(contrast_strings_to_use), "contrasts"))
    message(paste("   differentialAbundanceAnalysisHelper: protein_quant_matrix dims =", nrow(protein_quant_matrix), "x", ncol(protein_quant_matrix)))

    # KIT-053: the DIA_LIMPA route's DA. An object carrying the quantified EList (the DPC quantification's results,
    # reattached from its owned value) is fitted with limpa's dpcDE on the EList, the design built from the user's
    # formula plus the RUV covariates present in the design (`W1..Wk`, the limpa script's chunk 22), and KIT-035's
    # resolved technical-replicate block passed through (`dpcDE` forwards it to `voomaLmFitWithImputation`, which
    # runs duplicateCorrelation itself). The converter has no TREAT step: `treat_lfc_cutoff` is recorded as not
    # applied on this branch. Every other object takes the limma path exactly as before.
    limpa_results <- theObject@args$limpa_dpc_quant_results
    use_dpc_de <- is.list(limpa_results) && !is.null(limpa_results$quantified_elist) && requireNamespace("limpa", quietly = TRUE)
    # KIT-056: the RUV mode the normalisation step declared on the object (`covariates`, the W terms in the design;
    # `correction`, the matrix and the owned EList already corrected, no W terms); absent on older states and on the
    # limma path, where the W terms alone say.
    ruv_mode_declared <- theObject@args$ruvCovariates$ruv_mode
    da_model <- list(model = "limma", formula_used = formula_string, w_terms = character(), k = 0L,
      ruv_mode = ruv_mode_declared %||% "none",
      treat_applied = isTRUE(is.finite(as.double(treat_lfc_cutoff)) && as.double(treat_lfc_cutoff) > 0),
      treat_lfc_cutoff_requested = as.double(treat_lfc_cutoff))
    if (use_dpc_de) {
      message("   differentialAbundanceAnalysisHelper: quantified EList present; fitting limpa::dpcDE (KIT-053)")
      w_terms <- grep("^W[0-9]+$", names(theObject@design_matrix), value = TRUE)
      ruv_mode <- ruv_mode_declared %||% (if (length(w_terms)) "covariates" else "none")
      if (identical(ruv_mode, "correction") && length(w_terms))
        stop("The quantified matrix was corrected by RUV-III and the design carries W columns; refusing a double correction.", call. = FALSE)
      formula_used <- if (length(w_terms)) paste(formula_string, "+", paste(w_terms, collapse = " + ")) else formula_string
      # KIT-314: a state that declares a batch carries it in the model as a fixed term (the named column, never a W).
      batch_column <- theObject@args$ruvCovariates$ruv_batch_column
      if (!is.null(batch_column)) formula_used <- protRuvBatchModel(theObject, formula_used, batch_column)
      assertOmicsDaDesignValues(theObject@design_matrix, formula_used, colnames(limpa_results$quantified_elist$E),
        theObject@sample_id)
      design_for_dpcde <- model.matrix(as.formula(formula_used),
        ruvBatchFactorDesign(asOmicsDesignLabels(theObject@design_matrix), batch_column))
      samples_in_model <- rownames(design_for_dpcde)
      elist <- limpa_results$quantified_elist
      if (!all(samples_in_model %in% colnames(elist$E))) stop("The quantified EList does not carry every sample of the design.", call. = FALSE)
      elist <- elist[, samples_in_model]
      split <- daSplitEstimableContrasts(design_for_dpcde, contrast_strings_to_use, theObject@design_matrix, formula_used)
      daAbortWhenNoneEstimable(split)
      contrast_strings_to_use <- split$contrasts
      not_estimable <- split$not_estimable
      # KIT-314: a feature whose observed samples lose estimability under the batch is not tested (KIT-314.md 3.3, Missing
      # values): observed is where the DPC quantification counted an observation; it leaves the fit and is listed below.
      batch_lost <- character()
      if (!is.null(batch_column)) {
        counted <- limpa_results$n_observations
        usable <- is.matrix(counted) && all(rownames(elist$E) %in% rownames(counted)) && all(samples_in_model %in% colnames(counted))
        observed <- elist$E
        if (usable) observed[counted[rownames(elist$E), samples_in_model, drop = FALSE] <= 0] <- NA_real_
        batch_lost <- ruvBatchInestimableFeatures(observed, design_for_dpcde,
          dpcDaContrastMatrix(contrast_strings_to_use, design_for_dpcde),
          colnames(design_for_dpcde)[attr(design_for_dpcde, "assign") %in%
            match(batch_column, attr(stats::terms(as.formula(formula_used)), "term.labels"))])
        if (length(batch_lost)) elist <- elist[!rownames(elist$E) %in% batch_lost, ]
      }
      replicate <- resolveProtTechnicalReplicateBlock(theObject@design_matrix[samples_in_model, , drop = FALSE],
        theObject@group_id, theObject@technical_replicate_id)
      no_replication <- identical(replicate$reason, "spanned_by_design") # KIT-331: no test (VAL-814)
      block <- if (isTRUE(replicate$technical)) replicate$block else NULL
      # KIT-129 (audit F4): the fit needs a residual degree of freedom in the model that is fitted (the formula's
      # terms and the RUV factors; the technical-replicate block is a correlation, not a column). The k limit of the
      # RUV step knows the groups only, so a covariate of the formula can leave none.
      # KIT-331 (VAL-814): a model that leaves none is no longer refused: the fold changes are reported and nothing is tested.
      residual_df <- nrow(design_for_dpcde) - qr(design_for_dpcde)$rank
      no_df <- residual_df < 1L || no_replication
      # Decision M28: on a design with declared technical replicates the biological units carry the test; a state of the
      # declared RUV rules (KIT-129 W3) needs a residual degree of freedom between the units. Today's sweep is not checked.
      unit_df <- ruvUnitResidualDf(design_for_dpcde, block)
      # KIT-331 (VAL-814, owner 2026-12-09: never refuse): no residual degree of freedom between the units is the no-test
      # result too; the technical replicates are never treated as independent samples.
      unit_no_df <- !no_df && length(w_terms) > 0L && !is.null(theObject@args$ruvCovariates$ruv_k_rule) &&
        !is.na(unit_df) && unit_df < 1L
      no_df <- no_df || unit_no_df
      dpcDEFn <- limpa::dpcDE
      # With no residual degree of freedom limpa's fit has nothing to estimate the variance from: the weighted least
      # squares fit (the EList carries the DPC weights) gives the fold changes.
      dpc_fit <- if (no_df) limma::lmFit(elist, design_for_dpcde) else dpcDEFn(elist, design_for_dpcde, plot = FALSE, block = block)
      # KIT-434 (VAL-998, B1): the block's consensus correlation of the weighted fit (`fit$correlation`, what limpa used);
      # at or below t the replicates are averaged per biological unit and `dpcDE` is refitted on the unit EList with no
      # block. limpa replaces a non-finite estimate by 0 without notice: an exactly 0 is recorded as not estimable (NA) and
      # decided as 0, so it is averaged, never fitted as independent samples.
      replicate_record <- NULL
      averaged_elist <- NULL
      unit_gate <- list(w = character(), batch = character())
      if (!no_df && !is.null(block) && !is.null(dpc_fit$correlation)) {
        used <- as.numeric(dpc_fit$correlation)
        estimable <- length(used) == 1L && is.finite(used) && used != 0
        decision <- resolveReplicateCorrelationDecision(if (estimable) used else 0)
        unit_of_sample <- stats::setNames(replicateUnitIds(block), samples_in_model)
        if (isTRUE(decision$average)) {
          averaged_elist <- averageReplicateElist(elist, unit_of_sample)
          design_for_dpcde <- averageReplicateDesign(design_for_dpcde, unit_of_sample)
          unit_no_df_limpa <- nrow(design_for_dpcde) - qr(design_for_dpcde)$rank < 1L
          dpc_fit <- if (unit_no_df_limpa) limma::lmFit(averaged_elist, design_for_dpcde) else
            dpcDEFn(averaged_elist, design_for_dpcde, plot = FALSE, block = NULL)
          if (unit_no_df_limpa) { no_df <- TRUE; dpc_fit$da_no_test <- TRUE }
          if (!unit_no_df_limpa) {
            # KIT-434 (I434-03): the W and batch gates again on the units (observed where the units hold a counted observation);
            # a feature lost there leaves the fit and is listed as not tested, like one the batch gate left out on the injections
            unit_observed <- averaged_elist$E
            unit_counts <- averaged_elist$other$n.observations
            if (is.matrix(unit_counts) && identical(dim(unit_counts), dim(unit_observed))) unit_observed[unit_counts <= 0] <- NA_real_
            gated <- gateAveragedUnitFit(dpc_fit, unit_observed, design_for_dpcde,
              if (is.null(batch_column)) character() else colnames(design_for_dpcde)[attr(design_for_dpcde, "assign") %in%
                match(batch_column, attr(stats::terms(as.formula(formula_used)), "term.labels"))],
              dpcDaContrastMatrix(contrast_strings_to_use, design_for_dpcde))
            unit_lost <- c(gated$w, gated$batch)
            if (length(unit_lost)) {
              averaged_elist <- averaged_elist[!rownames(averaged_elist$E) %in% unit_lost, ]
              dpc_fit <- dpcDEFn(averaged_elist, design_for_dpcde, plot = FALSE, block = NULL)
              unit_gate <- gated[c("w", "batch")]
            }
          }
        }
        replicate_record <- replicateAveragingRecord(decision, n_units = length(unique(unit_of_sample)),
          n_measurements = length(unit_of_sample), estimable = estimable)
        if (isTRUE(decision$average)) {
          replicate_record$unit_not_tested_w <- unit_gate$w
          replicate_record$unit_not_tested_batch <- unit_gate$batch
        }
      }
      if (unit_no_df || no_replication) dpc_fit$da_no_test <- TRUE
      # KIT-303 (VAL-501, VAL-492, VAL-500): limpa's correction mode (the EList corrected by RUV-III, no W in the design) is the
      # legacy test on corrected values: the removed factors are taken from the residual degrees of freedom and the variance
      # is rescaled; refused when the formula has terms outside RUV's replicate sets; not adjusted with technical replicates
      limpa_adjustment <- list(status = "none", k_apply = 0L, k_recorded = 0L, note = NA_character_)
      if (identical(ruv_mode, "correction")) {
        limpa_adjustment <- ruvDaAdjustmentStatus(theObject@design_matrix, formula_string,
          as.integer(theObject@args$ruvCovariates$k %||% 0L),
          theObject@args$ruvCovariates$ruv_grouping_variable %||% theObject@group_id,
          theObject@group_id, theObject@technical_replicate_id, omic = "limpa",
          replicate_structure = theObject@args$ruvCovariates$replicate_structure %||% NA_character_)
        limpa_adjustment$not_tested <- character()
        if (limpa_adjustment$k_apply > 0L) {
          dpc_fit <- ruvAdjustFitForRemovedFactors(dpc_fit, limpa_adjustment$k_apply,
            drop = !(nrow(design_for_dpcde) - qr(design_for_dpcde)$rank - limpa_adjustment$k_apply < 1L))
          limpa_adjustment$not_tested <- dpc_fit$ruv_not_tested
          if (length(limpa_adjustment$not_tested)) {
            message(sprintf("   differentialAbundanceAnalysisHelper: %d proteins have too few degrees of freedom left after RUV to be tested; they are listed as not tested.",
              length(limpa_adjustment$not_tested)))
          }
        }
        if (limpa_adjustment$k_recorded > 0L) {
          message("   differentialAbundanceAnalysisHelper: ", limpa_adjustment$note)
          message("   differentialAbundanceAnalysisHelper: WARNING - the correction mode subtracts the unwanted variation and then tests ",
            "the corrected values; even with this adjustment its p-values stay optimistic, more so with few samples. ",
            "The default covariates mode puts the unwanted factors into the test itself and is better.")
        }
      }
      if (length(batch_lost)) limpa_adjustment$not_tested <- union(limpa_adjustment$not_tested, batch_lost)
      if (length(c(unit_gate$w, unit_gate$batch))) limpa_adjustment$not_tested <- union(limpa_adjustment$not_tested, c(unit_gate$w, unit_gate$batch))
      # Decision M29: a state of the declared RUV rules with factors in the model forms each comparison's standard
      # error exactly (dpcDE fits with per-observation weights); today's covariates and no RUV are as before. KIT-320: so
      # does a state that declares the batch alone in the model (`ruv_batch_se`).
      contrasts_results <- if (!no_df && (length(w_terms) > 0L || identical(theObject@args$ruvCovariates[["ruv_batch_se", exact = TRUE]], "exact_per_comparison")) &&
          !is.null(theObject@args$ruvCovariates$ruv_k_rule)) {
        moderateDpcDaContrastFit(ruvExactContrastsFit(dpc_fit, dpcDaContrastMatrix(contrast_strings_to_use, design_for_dpcde),
          design_for_dpcde, \(design) if (!is.null(averaged_elist)) dpcDEFn(averaged_elist, design, plot = FALSE, block = NULL) else
            dpcDEFn(elist, design, plot = FALSE, block = block)), contrast_strings_to_use,
          as.logical(eBayes_trend), as.logical(eBayes_robust))
      } else {
        convertDpcDAToStandardFormat(dpc_fit = dpc_fit, contrast_strings = contrast_strings_to_use,
          design_matrix = design_for_dpcde, eBayes_trend = as.logical(eBayes_trend), eBayes_robust = as.logical(eBayes_robust))
      }
      # The converter names the protein and the comparison as columns; the shared path below adds both from the
      # row names, as it does for the limma tables.
      contrasts_results$results <- lapply(contrasts_results$results, function(table) {
        rownames(table) <- table$uniprot_acc
        table$uniprot_acc <- NULL
        table$comparison <- NULL
        table$log_intensity <- NULL # derived from AveExpr by the significance step, as for the limma tables
        # KIT-309 (C-3, VAL-499): the proteins the correction left without a residual degree of freedom were taken out of the
        # fit (`drop = TRUE`); they are rows without statistics, as on every other legacy route
        appendProtDaUntestedRows(table, setdiff(limpa_adjustment$not_tested, rownames(table)))
      })
      if (length(limpa_adjustment$not_tested)) contrasts_results$features_without_values <- limpa_adjustment$not_tested
      da_model <- list(model = "dpcDE", formula_used = formula_used, w_terms = w_terms, k = length(w_terms), ruv_mode = ruv_mode,
        block_reason = if (isTRUE(replicate_record$replicates_averaged)) replicateAveragedBlockReason() else replicate$reason,
        uses_duplicate_correlation = isTRUE(replicate$technical) && !no_df && !isTRUE(replicate_record$replicates_averaged),
        treat_applied = FALSE, treat_lfc_cutoff_requested = as.double(treat_lfc_cutoff))
      # KIT-434 (I434-01): only a fit with a block carries the record, so a design without replicates keeps its record as before
      if (!is.null(replicate_record)) da_model$replicate_averaging <- replicateAveragingPublic(replicate_record)
      if (length(batch_lost)) da_model$batch_not_estimable <- list(count = length(batch_lost),
        reason = "batch not estimable for this feature", not_tested = batch_lost)
      # KIT-331 (VAL-810): the residual degrees of freedom of this model, itemised; the correction mode's removed factors
      # leave the df as they do in the test (`ruvAdjustFitForRemovedFactors`). A record only: nothing here stops the DA.
      da_model$da_residual_df <- daModelResidualDf(theObject@design_matrix, formula_used, theObject@group_id, batch_column,
        removed_k = limpa_adjustment$k_apply, technical_replicate_id = theObject@technical_replicate_id,
        samples = samples_in_model, replicates_averaged = isTRUE(replicate_record$replicates_averaged))
      da_model <- c(da_model, omicsDesignLabelsRecord(theObject@design_matrix, formula_used))
      # what this route did: no test where the samples (or, with factors and the declared rule, the units) have no df
      if (identical(da_model$da_residual_df$status, "ok")) da_model$da_residual_df$no_test <- no_df ||
        isTRUE(da_model$da_residual_df$residual_df <= 0L)
      if (limpa_adjustment$k_recorded > 0L) {
        limpa_adjustment$not_tested_by_ruv <- limpa_adjustment$not_tested # VAL-531: every one is a protein the correction left no degree of freedom
        da_model$ruv_df_adjustment <- limpa_adjustment[c("status", "k_apply", "k_recorded", "note", "caveat", "not_tested", "not_tested_by_ruv")]
      }
    } else {
    # KIT-126: the classic route's factors-in-the-model design. An object that declares it (`attachProtRuvModelFactors`)
    # is tested on its stored normalised matrix (`args$ruv_uncorrected_quant`), every protein of it, with the design's
    # W columns in the model; the object's own table (the corrected matrix) is not tested and keeps its own cleanup:
    # `no_corrected_intensity` names the proteins tested without a corrected value. Every other object: as before.
    ruv_model <- resolveProtRuvModelInput(theObject, formula_string)
    if (!is.null(ruv_model)) {
      message("   differentialAbundanceAnalysisHelper: RUV factors in the model; testing the normalised matrix (KIT-126)")
      # KIT-129 integration item 2: a new design without factors tests its own table (the normalised matrix).
      protein_quant_matrix <- ruv_model$matrix %||% protein_quant_matrix
      formula_string <- ruv_model$formula_used
      factors <- length(ruv_model$w_terms) > 0L
      da_model <- utils::modifyList(da_model, list(formula_used = ruv_model$formula_used, w_terms = ruv_model$w_terms,
        k = length(ruv_model$w_terms), ruv_mode = if (factors) "covariates" else "none", ruv_k_rule = ruv_model$declaration$ruv_k_rule,
        ruv_controls = ruv_model$declaration$ruv_controls, tested_matrix = if (factors) "uncorrected" else "normalised",
        tested_proteins = nrow(protein_quant_matrix), no_corrected_intensity = ruv_model$no_corrected_intensity,
        ruv_design = ruv_model$declaration$ruv_design, exact_standard_errors = !isFALSE(ruv_model$exact)))
    }
    split <- daSplitEstimableDesign(theObject@design_matrix, formula_string, contrast_strings_to_use,
      ruv_model$declaration$ruv_batch_column)
    daAbortWhenNoneEstimable(split)
    contrast_strings_to_use <- split$contrasts
    not_estimable <- split$not_estimable
    # KIT-303: the legacy route (RUV-III-C corrected values, no W in the model) takes the removed factors from the test's
    # degrees of freedom; refused when the formula has terms outside RUV's replicate sets (VAL-492), not adjusted for
    # technical-replicate designs (VAL-500)
    ruv_adjustment <- if (is.null(ruv_model)) {
      ruvDaAdjustmentStatus(theObject@design_matrix, formula_string, ruvRecordedK(theObject@args),
        ruvRecordedGrouping(theObject@args, theObject@group_id), theObject@group_id, theObject@technical_replicate_id, omic = "proteomics",
        replicate_structure = ruvRecordedStructure(theObject@args))
    } else list(status = "none", k_apply = 0L, k_recorded = 0L, note = NA_character_)
    if (!is.na(ruv_adjustment$note)) message("   differentialAbundanceAnalysisHelper: ", ruv_adjustment$note)
    # Decision M29: the factors-in-the-model design forms each comparison's standard error exactly per protein; the
    # legacy design keeps runTestsContrasts unchanged.
    contrasts_results <- if (!is.null(ruv_model)) {
      runProtRuvModelContrasts(protein_quant_matrix, contrast_strings_to_use, theObject@design_matrix, formula_string,
        treat_lfc_cutoff = as.double(treat_lfc_cutoff), eBayes_trend = as.logical(eBayes_trend),
        eBayes_robust = as.logical(eBayes_robust), group_id = theObject@group_id,
        technical_replicate_id = theObject@technical_replicate_id, exact = !isFALSE(ruv_model$exact),
        batch_column = ruv_model$declaration$ruv_batch_column)
    } else {
      # KIT-308 (VAL-525): the features RUV-III-C could not correct are rows without values: not tested, listed
      runTestsContrasts(ruvAddUncorrectedRows(protein_quant_matrix, ruvRecordedUncorrected(theObject@args)),
        contrast_strings = contrast_strings_to_use,
        design_matrix = theObject@design_matrix,
        group_id = theObject@group_id, technical_replicate_id = theObject@technical_replicate_id, # KIT-035
        formula_string = formula_string,
        weights = NA,
        treat_lfc_cutoff = as.double(treat_lfc_cutoff),
        eBayes_trend = as.logical(eBayes_trend),
        eBayes_robust = as.logical(eBayes_robust),
        ruv_removed_k = ruv_adjustment$k_apply # KIT-303 (VAL-499): 0 unless the legacy RUV-III-C route removed factors
      )
    }
    # KIT-314: the features the batch term made untestable, counted as not tested, with the reason.
    if (length(contrasts_results$features_batch_not_estimable)) {
      da_model$batch_not_estimable <- list(count = length(contrasts_results$features_batch_not_estimable),
        reason = "batch not estimable for this feature", not_tested = contrasts_results$features_batch_not_estimable)
    }
    # KIT-331 (VAL-810): the residual degrees of freedom of the model the classic route fitted (the legacy route's removed
    # factors leave the df, VAL-499), from the same design and formula; a record only.
    da_model$da_residual_df <- daModelResidualDf(theObject@design_matrix, formula_string, theObject@group_id,
      ruv_model$declaration$ruv_batch_column, removed_k = ruv_adjustment$k_apply,
      technical_replicate_id = theObject@technical_replicate_id, samples = colnames(protein_quant_matrix),
      replicates_averaged = isTRUE(contrasts_results$replicate_averaging$replicates_averaged))
    da_model <- c(da_model, omicsDesignLabelsRecord(theObject@design_matrix, formula_string))
    # KIT-434 (B1): the replicate decision of this fit (fields of the record); averaged fits are tested on the units
    if (!is.null(contrasts_results$replicate_averaging)) {
      da_model$replicate_averaging <- contrasts_results$replicate_averaging
      if (isTRUE(contrasts_results$replicate_averaging$replicates_averaged)) da_model$block_reason <- replicateAveragedBlockReason()
      da_model$replicate_estimate_rule <- workflowReplicateEstimateRule(contrasts_results$replicate_averaging) # VAL-1262
    }
    # KIT-201 (D3): the legacy test records the TREAT moderation it ran under (the replay rule marker); the declared
    # designs' and limpa's records carry none (their TREAT already had the settings, or there is no TREAT step).
    if (is.null(ruv_model)) {
      da_model <- c(da_model, workflowTreatModerationRecord())
      if (ruv_adjustment$k_recorded > 0L) {
        # KIT-308 (VAL-525): every protein not tested after the correction (no value, no residual degree of freedom left, or
        # not correctable by RUV-III-C), as limpa's record lists them
        ruv_adjustment$not_tested <- as.character(contrasts_results$features_without_values)
        # KIT-309 (VAL-531): those of them that had a value before RUV, or that RUV removed (not the rows that were empty)
        ruv_adjustment$not_tested_by_ruv <- setdiff(ruv_adjustment$not_tested,
            rownames(protein_quant_matrix)[rowSums(is.finite(protein_quant_matrix)) == 0L])
        da_model$ruv_df_adjustment <- ruv_adjustment[c("status", "k_apply", "k_recorded", "note", "caveat", "not_tested", "not_tested_by_ruv")]
      }
    }
    }

    # the fit used names R can read for groups that start with a digit: everything after it carries the user's own
    if (exists("group_mapping")) {
      contrasts_results <- daRestoreFitNames(contrasts_results, safe_contrasts, original_contrasts)
      not_estimable <- daRestoreNotEstimable(not_estimable, safe_contrasts, original_contrasts, group_mapping)
      theObject <- daRestoreObjectNames(theObject, group_mapping, safe_contrasts, original_contrasts)
      return_list$theObject <- daRestoreObjectNames(return_list$theObject, group_mapping, safe_contrasts, original_contrasts)
    }

    if (length(not_estimable)) {
        da_model$not_estimable <- lapply(not_estimable, `[`, c("comparison", "reason"))
        da_model$estimability <- workflowReplayRuleMarkers$estimability$current
        da_model$one_sample_group <- workflowReplayRuleMarkers$one_sample_group$current
    }

    # The result from runTestsContrasts is a LIST with a 'results'
    # element, which ITSELF is a list of tables, one per comparison (KIT-221: every comparison is kept).

    # Check if the expected structure exists
    if (is.null(contrasts_results) || is.null(contrasts_results$results) || length(contrasts_results$results) == 0) {
      stop("Error: differential abundance analysis function did not return results in the expected format.")
    }

    # Ensure every table is a data frame before proceeding
    if (!all(vapply(contrasts_results$results, is.data.frame, logical(1)))) {
      stop("Error: differential abundance results are not in the expected data frame format.")
    }

    # CRITICAL FIX 3.0: Each 'topTreat' table needs a 'comparison' column added to it,
    # containing the name of its contrast. It also needs the protein IDs from rownames.
    # Map back to original group names in results if needed
    contrast_tables <- purrr::imap(contrasts_results$results, \(table, contrast_name) {
      table <- table |>
        tibble::rownames_to_column(var = args_row_id) |>
        dplyr::mutate(comparison = contrast_name)
      table
    })
    # One comparison: the table itself, as before; several: their row-bind.
    contrasts_results_table <- if (length(contrast_tables) == 1L) contrast_tables[[1L]] else dplyr::bind_rows(contrast_tables)

    return_list$contrasts_results <- contrasts_results
    return_list$contrasts_results_table <- contrasts_results_table
    return_list$da_model <- da_model # KIT-053: the model that ran (limma or dpcDE) and the formula it used

    # Extract qvalue warnings if present
    if (!is.null(contrasts_results$qvalue_warnings) && length(contrasts_results$qvalue_warnings) > 0) {
      return_list$qvalue_warnings <- contrasts_results$qvalue_warnings
    }


    # Prepare data for volcano plots
    # CRITICAL FIX: getSignificantData expects list_of_da_tables to be a list where each element
    # is itself a list of data.frames: here, the one list of the per-comparison tables.
    # CRITICAL FIX 2: Each list element name MUST contain the "=" delimiter because countStatDaGenesHelper
    # expects to split on "=" to separate comparison name from expression. The names are the full contrast
    # formats like "H4_vs_WT=groupH4-groupWT", as `runTestsContrasts` names its tables.
    significant_rows <- getSignificantData(
      list_of_da_tables = list(contrast_tables),
      list_of_descriptions = list("RUV applied"),
      row_id = !!sym(args_row_id),
      p_value_column = !!sym(raw_pvalue_column),
      q_value_column = !!sym(qvalue_column),
      fdr_value_column = fdr_value_bh_adjustment,
      log_q_value_column = lqm,
      log_fc_column = logFC,
      comparison_column = "comparison",
      expression_column = "log_intensity",
      facet_column = analysis_type,
      q_val_thresh = da_q_val_thresh
    ) |>
      dplyr::rename(log2FC = "logFC")

    return_list$significant_rows <- significant_rows

    # Generate volcano plots
    volplot_plot <- plotVolcano(significant_rows,
      log_q_value_column = lqm,
      log_fc_column = log2FC,
      q_val_thresh = da_q_val_thresh,
      formula_string = "analysis_type ~ comparison",
      y_label = daVolcanoYLabel(qvalue_column),
      raw_p_column = raw_pvalue_column, adjusted_column = qvalue_column
    )

    return_list$volplot_plot <- volplot_plot

    # Count significant molecules
    # The same list of the per-comparison tables (one table per comparison, named by its full contrast format).
    # KIT-220 (VAL-191): counted at the analysis's threshold, as the second table below (it took the 0.05 default).
    # KIT-204 (VAL-129 (1)): rows without a p-value are counted as "Not tested", not "Not significant".
    num_sig_da_molecules <- printCountDaGenesTable(
      list_of_da_tables = list(contrast_tables),
      list_of_descriptions = list("RUV applied"),
      formula_string = "analysis_type ~ comparison",
      q_val_thresh = as.double(da_q_val_thresh),
      p_value_column = !!rlang::sym(raw_pvalue_column),
      q_value_column = !!rlang::sym(qvalue_column)
    )

    return_list$num_sig_da_molecules_first_go <- num_sig_da_molecules

    # P-values distribution plot
    pvalhist <- printPValuesDistribution(significant_rows,
      p_value_column = !!sym(raw_pvalue_column),
      formula_string = "analysis_type ~ comparison"
    )

    return_list$pvalhist <- pvalhist


    # Create wide format output
    counts_table_to_use <- theObject@protein_quant_table

    norm_counts <- counts_table_to_use |>
      as.data.frame() |>
      column_to_rownames(args_row_id) |>
      set_colnames(paste0(colnames(counts_table_to_use[-1]), ".log2norm")) |>
      rownames_to_column(args_row_id)

    return_list$norm_counts <- norm_counts

    da_proteins_wide <- significant_rows |>
      dplyr::filter(analysis_type == "RUV applied") |>
      dplyr::select(-lqm, -colour, -analysis_type) |>
      pivot_wider(
        id_cols = c(!!sym(args_row_id)),
        names_from = c(comparison),
        names_sep = ":",
        # KIT-325: both multiple-testing columns are reported, Storey's q-value beside the Benjamini-Hochberg value
        values_from = c(log2FC, dplyr::any_of(unique(c("fdr_qvalue", qvalue_column, "fdr_value_bh_adjustment"))),
          !!sym(raw_pvalue_column))
      ) |>
      left_join(counts_table_to_use, by = join_by(!!sym(args_row_id) == !!sym(theObject@protein_id_column))) |>
      left_join(theObject@protein_id_table, by = join_by(!!sym(args_row_id) == !!sym(theObject@protein_id_column))) |>
      dplyr::arrange(across(matches(paste0("!!sym(", qvalue_column, ")")))) |>
      distinct()

    return_list$da_proteins_wide <- da_proteins_wide

    # Create long format output
    da_proteins_long <- createDaResultsLongFormat(
      lfc_qval_tbl = significant_rows |>
        dplyr::filter(analysis_type == "RUV applied"),
      norm_counts_input_tbl = as.matrix(column_to_rownames(theObject@protein_quant_table, theObject@protein_id_column)),
      raw_counts_input_tbl = as.matrix(column_to_rownames(theObject@protein_quant_table, theObject@protein_id_column)),
      row_id = args_row_id,
      sample_id = theObject@sample_id,
      group_id = group_id,
      group_pattern = args_group_pattern,
      design_matrix_norm = theObject@design_matrix,
      design_matrix_raw = theObject@design_matrix,
      protein_id_table = theObject@protein_id_table
    )

    return_list$da_proteins_long <- da_proteins_long

    # Static volcano plots with gene names
    # KIT-329: the height is -log10 of the raw p-value. An adjusted value (Storey's q-value, or Benjamini-Hochberg)
    # is a running minimum over the ordered p-values, so every protein from the strongest to a far weaker one ends on
    # one value and the plot showed them on a flat ceiling in the order lost (HYE100: 2.97e-12, -log10 = 11.5).
    # Colours and the significant/not significant call still come from the adjusted column.
    static_volcano_plot_data <- da_proteins_long |>
      mutate(lqm = -log10(pmax(!!sym(raw_pvalue_column), .Machine$double.xmin))) |>
      dplyr::mutate(label = case_when(
        !!sym(qvalue_column) < da_q_val_thresh ~ "Significant",
        TRUE ~ "Not sig."
      )) |>
      dplyr::mutate(colour = case_when(
        !!sym(qvalue_column) < da_q_val_thresh ~ "purple",
        TRUE ~ "black"
      )) |>
      dplyr::mutate(colour = factor(colour, levels = c("black", "purple")))

    list_of_volcano_plots <- static_volcano_plot_data %>%
      group_by(comparison) %>%
      nest() %>%
      ungroup() %>%
      mutate(title = paste(comparison)) %>%
      mutate(plot = purrr::map2(data, title, \(x, y) {
        # KIT-329: the p-value that the adjusted threshold corresponds to: the largest raw p-value called significant
        significant_p <- x[[raw_pvalue_column]][!is.na(x[[qvalue_column]]) & x[[qvalue_column]] < da_q_val_thresh]
        p_threshold <- if (length(significant_p)) max(significant_p) else min(x[[raw_pvalue_column]], na.rm = TRUE) / 10
        plotOneVolcanoNoVerticalLines(x, daComparisonTitle(y, daComparisonExpression(x, y)),
          log_q_value_column = lqm,
          log_fc_column = log2FC,
          q_val_thresh = p_threshold,
          y_label = expression(-log[10](italic(p)))
        )
      }))

    return_list$list_of_volcano_plots <- list_of_volcano_plots

    # Additional summary statistics
    # KIT-204: a row without a p-value was not tested; the status is listed only where it occurs.
    num_sig_da_molecules <- significant_rows %>%
      dplyr::mutate(status = case_when(
        is.na(.data[[raw_pvalue_column]]) ~ "Not tested",
        !!sym(qvalue_column) >= da_q_val_thresh ~ "Not significant",
        log2FC >= 0 & !!sym(qvalue_column) < da_q_val_thresh ~ "Significant and Up",
        log2FC < 0 & !!sym(qvalue_column) < da_q_val_thresh ~ "Significant and Down",
        TRUE ~ "Not significant"
      )) %>%
      group_by(comparison, status) %>%
      summarise(counts = n()) %>%
      ungroup()

    return_list$num_sig_da_molecules <- num_sig_da_molecules

    # Create barplots if significant results exist (KIT-204: "Not tested" is neither)
    if (num_sig_da_molecules %>%
      dplyr::filter(!status %in% c("Not significant", "Not tested")) |>
      nrow() > 0) {
      num_sig_da_genes_barplot_only_significant <- num_sig_da_molecules %>%
        dplyr::filter(!status %in% c("Not significant", "Not tested")) %>%
        ggplot(aes(x = status, y = counts)) +
        geom_bar(stat = "identity") +
        geom_text(stat = "identity", aes(label = counts), vjust = -0.5) +
        theme(axis.text.x = element_text(angle = 90)) +
        facet_wrap(~comparison, labeller = ggplot2::as_labeller(daComparisonLabeller(da_proteins_long)))

      return_list$num_sig_da_genes_barplot_only_significant <- num_sig_da_genes_barplot_only_significant

      num_sig_da_genes_barplot_with_not_significant <- num_sig_da_molecules %>%
        ggplot(aes(x = status, y = counts)) +
        geom_bar(stat = "identity") +
        geom_text(stat = "identity", aes(label = counts), vjust = -0.5) +
        theme(axis.text.x = element_text(angle = 90)) +
        facet_wrap(~comparison, labeller = ggplot2::as_labeller(daComparisonLabeller(da_proteins_long)))

      return_list$num_sig_da_genes_barplot_with_not_significant <- num_sig_da_genes_barplot_with_not_significant
    }

    return(return_list)
  }
)

