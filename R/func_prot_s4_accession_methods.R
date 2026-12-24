#' The "sum" of rows of one protein whose values are on the log2 scale: added on the original scale, then logged
#' again. Missing values are left out, and a single measured value is returned as it is.
#' @param x The rows' log2 values for one sample. @param offset The constant added before the log (1 for a table made
#'   as log2(x + 1) by an earlier version, else 0).
#' @noRd
sumLog2Abundance <- function(x, offset = 0) {
  x <- x[!is.na(x)]
  if (length(x) == 1L) return(x)
  result <- log2(sum(2^x - offset) + offset)
  if (length(x) && all(is.finite(x)) && !is.finite(result))
    stop("Accession Cleanup with the method \"sum\" cannot add these values: they are not on the log2 scale. ",
      "Choose \"mean\" or \"median\", or load values on the log2 scale.", call. = FALSE)
  result
}

#' @title Choose Best Protein Accession for ProteinQuantitativeData
#' @name chooseBestProteinAccession,ProteinQuantitativeData-method
#' @export
#' @param theObject The object of class ProteinQuantitativeData
#' @param delim The delimiter used to split the protein accessions
#' @param seqinr_obj The object of class Seqinr::seqinr
#' @param seqinr_accession_column The column in the seqinr object that contains the protein accessions
#' @param replace_zero_with_na Replace zero values with NA
#' @param aggregation_method Method to aggregate protein values: "sum", "mean", or "median" (default: "sum")
#'   The values of a `ProteinQuantitativeData` object are log2 values: "sum" adds them on the original scale and takes
#'   log2 again.
#' @details When the active protein key is rewritten (the key is not kept as a DIA-NN protein group), the method also
#'   records, in the object's `args`, two entries that map the original key of every protein to the accession the
#'   clean-up chose: `protein_accession_key_map` (a character vector of the chosen accession named by the original
#'   key, `NA` where only decoy or contaminant accessions remained) and `protein_accession_key_delim` (the delimiter
#'   used, one string). The workflow's registered accession clean-up removes both entries again unless a supplied
#'   RUV control list was carried through the step; a direct call keeps them.
setMethod(
  f = "chooseBestProteinAccession",
  signature = "ProteinQuantitativeData",
  definition = function(
    theObject, delim = NULL, seqinr_obj = NULL,
    seqinr_accession_column = NULL,
    replace_zero_with_na = NULL,
    aggregation_method = NULL
  ) {
    cat("\n\n+===========================================================================+\n")

    protein_quant_table <- theObject@protein_quant_table
    protein_id_column <- theObject@protein_id_column

    cat(">>> STEP 1: PARAMETER INPUTS (before checkParamsObjectFunctionSimplify) <<<\n")
    cat(sprintf("   Input parameter 'delim' (user provided): %s\n", ifelse(is.null(delim), "NULL", delim)))
    cat(sprintf("   Input parameter 'seqinr_obj' is NULL: %s\n", is.null(seqinr_obj)))
    cat(sprintf("   Input parameter 'seqinr_accession_column': %s\n", ifelse(is.null(seqinr_accession_column), "NULL", seqinr_accession_column)))
    cat(sprintf("   Input parameter 'replace_zero_with_na': %s\n", ifelse(is.null(replace_zero_with_na), "NULL", replace_zero_with_na)))
    cat(sprintf("   Input parameter 'aggregation_method': %s\n", ifelse(is.null(aggregation_method), "NULL", aggregation_method)))
    cat(sprintf("   Protein ID column from S4: %s\n", protein_id_column))
    cat(sprintf("   Protein table dimensions: %d rows x %d cols\n", nrow(protein_quant_table), ncol(protein_quant_table)))
    cat(sprintf("   First 5 Protein IDs: %s\n", paste(head(protein_quant_table[[protein_id_column]], 5), collapse = ", ")))
    cat("\n")

    delim <- checkParamsObjectFunctionSimplify(theObject, "delim", default_value = " |;|:|\\|")
    seqinr_obj <- checkParamsObjectFunctionSimplify(theObject, "seqinr_obj", default_value = NULL)
    seqinr_accession_column <- checkParamsObjectFunctionSimplify(theObject,
      "seqinr_accession_column",
      default_value = NULL
    )
    replace_zero_with_na <- checkParamsObjectFunctionSimplify(theObject,
      "replace_zero_with_na",
      default_value = FALSE
    )
    aggregation_method <- checkParamsObjectFunctionSimplify(theObject,
      "aggregation_method",
      default_value = "sum"
    )

    cat(">>> STEP 2: PARAMETERS AFTER checkParamsObjectFunctionSimplify <<<\n")
    cat(sprintf("   Resolved 'delim': '%s'\n", delim))
    cat(sprintf("   Resolved 'seqinr_obj' is NULL: %s\n", is.null(seqinr_obj)))
    cat(sprintf("   Resolved 'seqinr_accession_column': %s\n", ifelse(is.null(seqinr_accession_column), "NULL", seqinr_accession_column)))
    cat(sprintf("   Resolved 'replace_zero_with_na': %s\n", replace_zero_with_na))
    cat(sprintf("   Resolved 'aggregation_method': %s\n", aggregation_method))
    cat("\n")

    if (!aggregation_method %in% c("sum", "mean", "median")) {
      stop("aggregation_method must be one of: 'sum', 'mean', 'median'")
    }

    # --- Robustly handle list input for seqinr_obj ---
    if (is.list(seqinr_obj) && !is.data.frame(seqinr_obj) && "aa_seq_tbl_final" %in% names(seqinr_obj)) {
      seqinr_obj <- seqinr_obj$aa_seq_tbl_final
    }


    theObject <- updateParamInObject(theObject, "delim")
    theObject <- updateParamInObject(theObject, "seqinr_obj")
    theObject <- updateParamInObject(theObject, "seqinr_accession_column")
    theObject <- updateParamInObject(theObject, "replace_zero_with_na")
    theObject <- updateParamInObject(theObject, "aggregation_method")

    # DIA-NN Protein.Group is an inference identity, not an accession list.
    # Rank the retained Protein.Ids provenance for annotation while preserving
    # the quantitative group key and its protein matrix unchanged.
    if (!identical(protein_id_column, "Protein.Ids") &&
        all(c(protein_id_column, "Protein.Ids") %in% names(theObject@protein_id_table))) {
      accession_provenance <- theObject@protein_id_table |>
        dplyr::select(
          !!sym(protein_id_column),
          Protein.Ids
        ) |>
        dplyr::distinct()

      selected_accessions <- chooseBestProteinAccessionHelper(
        input_tbl = accession_provenance,
        acc_detail_tab = seqinr_obj,
        accessions_column = Protein.Ids,
        row_id_column = seqinr_accession_column,
        group_id = !!sym(protein_id_column),
        delim = delim
      ) |>
        dplyr::select(
          !!sym(protein_id_column),
          !!sym(seqinr_accession_column)
        ) |>
        dplyr::distinct()

      retained_provenance <- theObject@protein_id_table |>
        dplyr::select(-dplyr::any_of(seqinr_accession_column)) |>
        dplyr::left_join(selected_accessions, by = protein_id_column)
      retained_provenance <- retained_provenance[
        c(
          protein_id_column,
          setdiff(names(retained_provenance), protein_id_column)
        )
      ]

      theObject@protein_id_table <- retained_provenance
      if (!is.list(theObject@args)) {
        theObject@args <- list()
      }
      theObject@args$protein_accession_cleanup <- list(
        active_protein_key = protein_id_column,
        accession_source_column = "Protein.Ids",
        selected_accession_column = seqinr_accession_column,
        quantitative_groups_merged = FALSE
      )

      methods::validObject(theObject)
      return(theObject)
    }

    evidence_tbl_cleaned <- protein_quant_table |>
      distinct() |>
      mutate(row_id = row_number() - 1)

    cat(">>> STEP 3: CALLING chooseBestProteinAccessionHelper <<<\n")
    cat(sprintf("   Passing 'delim' to helper: '%s'\n", delim))
    cat(sprintf("   First 5 Protein IDs to process: %s\n", paste(head(evidence_tbl_cleaned[[protein_id_column]], 5), collapse = ", ")))
    cat(sprintf("   Number of rows to process: %d\n", nrow(evidence_tbl_cleaned)))
    cat("\n")

    accession_gene_name_tbl <- chooseBestProteinAccessionHelper(
      input_tbl = evidence_tbl_cleaned,
      acc_detail_tab = seqinr_obj,
      accessions_column = !!sym(protein_id_column),
      row_id_column = seqinr_accession_column,
      group_id = row_id,
      delim = delim
    )

    cat(">>> STEP 4: RETURNED FROM chooseBestProteinAccessionHelper <<<\n")
    cat(sprintf("   Number of rows returned: %d\n", nrow(accession_gene_name_tbl)))
    if (nrow(accession_gene_name_tbl) > 0) {
      cat(sprintf("   First 5 accessions: %s\n", paste(head(accession_gene_name_tbl[[seqinr_accession_column]], 5), collapse = ", ")))
    }
    cat("\n")

    protein_log2_quant_cln <- evidence_tbl_cleaned |>
      left_join(
        accession_gene_name_tbl |>
          dplyr::distinct(row_id, !!sym(as.character(seqinr_accession_column))),
        by = join_by(row_id)
      ) |>
      mutate(!!sym(theObject@protein_id_column) := !!sym(as.character(seqinr_accession_column))) |>
      dplyr::select(-row_id, -!!sym(as.character(seqinr_accession_column)))

    protein_id_table <- evidence_tbl_cleaned |>
      left_join(
        accession_gene_name_tbl |>
          dplyr::distinct(row_id, !!sym(as.character(seqinr_accession_column))),
        by = join_by(row_id)
      ) |>
      distinct(uniprot_acc, !!sym(protein_id_column)) |>
      mutate(!!sym(paste0(protein_id_column, "_list")) := !!sym(protein_id_column)) |>
      mutate(!!sym(protein_id_column) := !!sym("uniprot_acc")) |>
      distinct(!!sym(protein_id_column), !!sym(paste0(protein_id_column, "_list"))) |>
      group_by(!!sym(protein_id_column)) |>
      summarise(!!sym(paste0(protein_id_column, "_list")) := paste(!!sym(paste0(protein_id_column, "_list")), collapse = ";")) |>
      ungroup() |>
      mutate(!!sym(paste0(protein_id_column, "_list")) := purrr::map_chr(
        !!sym(paste0(protein_id_column, "_list")),
        \(x){
          paste(unique(sort(str_split(x, ";")[[1]])), collapse = ";")
        }
      ))

    # G1-15: the table's values are log2 values. A step replayed from an earlier record adds them as they are.
    sum_marker <- workflowReplayRuleMarkers$accession_sum_scale
    sum_logs <- identical(getOption(sum_marker$option), sum_marker$earlier)
    log_offset <- theObject@args$protein_quant_log_offset %||% 0

    summed_data <- protein_log2_quant_cln |>
      mutate(!!sym(protein_id_column) := purrr::map_chr(!!sym(protein_id_column), \(x){
        str_split(x, delim)[[1]][1]
      })) |>
      pivot_longer(
        cols = !matches(protein_id_column),
        names_to = "sample_id",
        values_to = "temporary_values_choose_accession"
      ) |>
      group_by(!!sym(protein_id_column), sample_id) |>
      summarise(
        is_na = sum(is.na(temporary_values_choose_accession)),
        temporary_values_choose_accession = case_when(
          all(is.na(temporary_values_choose_accession)) ~ NA_real_,
          aggregation_method == "sum" ~ if (sum_logs) sum(temporary_values_choose_accession, na.rm = TRUE) else
            sumLog2Abundance(temporary_values_choose_accession, log_offset),
          aggregation_method == "mean" ~ mean(temporary_values_choose_accession, na.rm = TRUE),
          aggregation_method == "median" ~ median(temporary_values_choose_accession, na.rm = TRUE)
        ),
        num_values = n()
      ) |>
      ungroup() |>
      pivot_wider(
        id_cols = !!sym(protein_id_column),
        names_from = sample_id,
        values_from = temporary_values_choose_accession,
        values_fill = NA_real_
      )

    if (replace_zero_with_na == TRUE) {
      summed_data[is.na(summed_data)] <- NA
    }

    cat(">>> STEP 5: CALLING rankProteinAccessionHelper <<<\n")
    cat(sprintf("   Passing 'delim' to helper: '%s'\n", delim))
    cat(sprintf("   Number of protein_id_table rows to rank: %d\n", nrow(protein_id_table)))
    if (nrow(protein_id_table) > 0) {
      list_col_name <- paste0(protein_id_column, "_list")
      cat(sprintf("   First 5 protein ID lists: %s\n", paste(head(protein_id_table[[list_col_name]], 5), collapse = ", ")))
    }
    cat("\n")

    protein_id_table <- rankProteinAccessionHelper(
      input_tbl = protein_id_table,
      acc_detail_tab = seqinr_obj,
      accessions_column = !!sym(paste0(protein_id_column, "_list")),
      row_id_column = seqinr_accession_column,
      group_id = !!sym(protein_id_column),
      delim = delim
    ) |>
      dplyr::rename(!!sym(paste0(protein_id_column, "_list")) := seqinr_accession_column) |>
      dplyr::select(-num_gene_names, -gene_names, -is_unique)

    cat(">>> STEP 6: RETURNED FROM rankProteinAccessionHelper <<<\n")
    cat(sprintf("   Number of rows returned: %d\n", nrow(protein_id_table)))
    cat("\n")

    theObject@protein_id_table <- protein_id_table
    theObject@protein_quant_table <- summed_data[, colnames(protein_quant_table)]
    theObject <- recordProteinAccessionKeyMap(
      theObject, evidence_tbl_cleaned, accession_gene_name_tbl, protein_id_column, seqinr_accession_column, delim
    )

    cat(">>> STEP 7: FINAL OUTPUT <<<\n")
    cat(sprintf("   Final protein_quant_table dimensions: %d rows x %d cols\n", nrow(theObject@protein_quant_table), ncol(theObject@protein_quant_table)))
    cat(sprintf("   Final protein_id_table dimensions: %d rows x %d cols\n", nrow(theObject@protein_id_table), ncol(theObject@protein_id_table)))
    cat(sprintf("   First 5 final Protein IDs: %s\n", paste(head(theObject@protein_quant_table[[protein_id_column]], 5), collapse = ", ")))
    cat("\n")

    return(theObject)
  }
)

#' The clean-up's own key map in the object's `args` (KIT-322): the original key of each protein and the accession the
#' clean-up kept for it (the first accession of the chosen string, as the aggregation takes it), and the delimiter.
#' @param theObject The cleaned object. @param evidence_tbl The distinct input table with its `row_id`.
#' @param accession_tbl The helper's table of chosen accessions by `row_id`. @param key_column The active protein key.
#' @param accession_column The chosen-accession column. @param delim The delimiter used.
#' @return `theObject` with `args$protein_accession_key_map` and `args$protein_accession_key_delim`.
#' @noRd
recordProteinAccessionKeyMap <- function(theObject, evidence_tbl, accession_tbl, key_column, accession_column, delim) {
  chosen <- accession_tbl[[as.character(accession_column)]][match(evidence_tbl$row_id, accession_tbl$row_id)]
  first_accession <- purrr::map_chr(as.character(chosen), \(x) str_split(x, delim)[[1]][1])
  originals <- as.character(evidence_tbl[[key_column]])
  keep <- !duplicated(originals)
  if (!is.list(theObject@args)) theObject@args <- list()
  theObject@args$protein_accession_key_map <- stats::setNames(first_accession[keep], originals[keep])
  theObject@args$protein_accession_key_delim <- delim
  theObject
}

#' @title Choose Best Protein Accession Sum Duplicates
#' @name chooseBestProteinAccessionSumDuplicates,ProteinQuantitativeData-method
#' @export
#' @param theObject,delim,quant_columns_pattern,islogged Runtime inputs used by this function; see the usage section for accepted values.
setMethod(
  f = "chooseBestProteinAccessionSumDuplicates",
  signature = "ProteinQuantitativeData",
  definition = function(theObject, delim = ";", quant_columns_pattern = "\\d+", islogged = TRUE) {
    protein_quant_table <- theObject@protein_quant_table
    protein_id_column <- theObject@protein_id_column

    protein_log2_quant_cln <- protein_quant_table |>
      mutate(!!sym(protein_id_column) := str_split_i(!!sym(protein_id_column), delim, 1)) |>
      group_by(!!sym(protein_id_column)) |>
      summarise(across(
        matches(quant_columns_pattern),
        \(x){
          if (islogged == TRUE) {
            log2(sum(2^x, na.rm = TRUE))
          } else {
            sum(x, na.rm = TRUE)
          }
        }
      )) |>
      ungroup()

    theObject@protein_quant_table <- protein_log2_quant_cln

    theObject
  }
)
