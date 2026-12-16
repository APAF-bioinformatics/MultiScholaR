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

# ============================================================================
# func_metab_import.R
# ============================================================================
# Purpose: Metabolomics data import functions
# 
# This file contains functions for importing metabolomics data from various
# platforms and formats. Functions in this file are used by metabolomics
# import modules and related workflows.
#
# Ownership: public metabolomics import helpers that remain cohesive here.
# Format detection and reader-specific behavior live in func_metab_import_*.
# ============================================================================

#' @title Extract Quantitative Data and Sample Names from Assay Tibble
#' @description Separates annotation columns from quantitative data columns
#'              in a metabolomics assay tibble.
#'
#' @param assay_data A tibble/data.frame representing one metabolomics assay,
#'                   with metabolite annotations and sample intensity columns.
#' @param sample_columns Optional character vector of explicit sample column names.
#'                       When provided, these columns are used directly instead of
#'                       guessing based on numeric type. This is the preferred method
#'                       as MS-DIAL data contains many numeric annotation columns
#'                       (scores, m/z, RT) that are NOT sample data.
#'
#' @return A list containing:
#'         - `quant_data`: A data frame with only the quantitative (sample) columns.
#'         - `sample_names`: A character vector of the sample column names.
#'         - `annotation_data`: A data frame with the non-sample annotation columns.
#'
#' @importFrom dplyr select where
#' @keywords internal
#' @noRd
#' @export 
getMetaboliteQuantData <- function(assay_data, sample_columns = NULL) {
    if (!is.null(sample_columns) && length(sample_columns) > 0) {
        # Use explicit sample columns (preferred - avoids including numeric annotation cols)
        valid_cols <- intersect(sample_columns, colnames(assay_data))
        if (length(valid_cols) == 0) {
            warning("None of the provided sample_columns exist in assay_data. Falling back to numeric detection.")
            quant_cols <- sapply(assay_data, is.numeric)
            quant_data <- assay_data[, quant_cols, drop = FALSE]
            sample_names <- colnames(quant_data)
        } else {
            quant_data <- assay_data[, valid_cols, drop = FALSE]
            sample_names <- valid_cols
        }
    } else {
        # Fallback: guess by numeric type (unreliable for MS-DIAL data with numeric scores)
        quant_cols <- sapply(assay_data, is.numeric)
        quant_data <- assay_data[, quant_cols, drop = FALSE]
        sample_names <- colnames(quant_data)
    }

    # Identify annotation columns (everything NOT in sample_names)
    annotation_data <- assay_data[, setdiff(colnames(assay_data), sample_names), drop = FALSE]

    return(list(
        quant_data = as.data.frame(quant_data)
        , sample_names = sample_names
        , annotation_data = as.data.frame(annotation_data)
    ))
}








# ----------------------------------------------------------------------------
# findMatchingColumn
# ----------------------------------------------------------------------------
#' @title Find Matching Column in Headers (Case-Insensitive)
#' @description Searches for a column name in headers using case-insensitive matching.
#'              Used for auto-populating column mapping inputs.
#'
#' @param headers Character vector of column headers from the data file.
#' @param candidates Character vector of candidate column names to search for.
#'
#' @return The first matching header name (preserving original case), or NULL if no match.
#'
#' @export
# findMetabMatchingColumn <- function(headers, candidates) {
#     # Deprecated in favor of shared findMatchingColumn
#     findMatchingColumn(headers, candidates)
# }


# ----------------------------------------------------------------------------
# importMSDIALData
# ----------------------------------------------------------------------------
#' @title Import MS-DIAL Data (Alias)
#' @description Alias for importMetabMSDIALData for backward compatibility.
#' @keywords internal
#' @noRd
.importMSDIALDataMetabolomicsCompatibility <- function(...) {
    importMetabMSDIALData(...)
}


# ----------------------------------------------------------------------------
# importMSDIALData (Implementation)
# ----------------------------------------------------------------------------
#' @title Import MS-DIAL Data
#' @description Parses MS-DIAL exported data files (height or area matrix).
#'              Handles the wide format with metabolite annotations and sample columns.
#'              A standard MetaboLights MAF table (headers `metabolite_identification` and `database_identifier`) leaves the MAF
#'              annotation columns (for example `mass_to_charge`, `charge`, `retention_time`) out of the samples.
#'
#' @param filepath Path to the MS-DIAL export file (TSV or CSV).
#' @param metabolite_id_column Column to use as metabolite ID (default: auto-detect).
#' @param annotation_column Column containing metabolite annotations (default: auto-detect).
#' @param skip_rows Number of header rows to skip (default: 0).
#'
#' @return A list containing:
#'   - `data`: The imported data frame
#'   - `headers`: Column headers
#'   - `detected_columns`: List of auto-detected column assignments
#'   - `sample_columns`: Character vector of sample column names
#'   - `annotation_columns`: Character vector of annotation column names
#'
#' @importFrom vroom vroom
#' @importFrom logger log_info log_error
#' @export
importMetabMSDIALData <- function(
    filepath
    , metabolite_id_column = NULL
    , annotation_column = NULL
    , skip_rows = 0
) {
    logger::log_info(paste("Starting MS-DIAL import from:", filepath))
    
    # Check file exists
    if (!file.exists(filepath)) {
        stop("File not found: ", filepath)
    }
    
    # Detect delimiter from file extension
    file_ext <- tolower(tools::file_ext(filepath))
    delim <- if (file_ext == "csv") "," else "\t"
    
    # Read data
    data <- tryCatch({
        vroom::vroom(
            filepath
            , delim = delim
            , skip = skip_rows
            , show_col_types = FALSE
        )
    }, error = function(e) {
        stop("Failed to read file: ", e$message)
    })
    
    # KIT-417 (O2): the cells vroom could not parse as numbers, taken before the sparse columns are read again.
    parse_problems <- omicsImportVroomProblems(data)
    data <- recoverSparseNumericColumns(data, filepath, skip_rows)
    headers <- names(data)
    logger::log_info(sprintf("Read %d rows and %d columns", nrow(data), ncol(data)))
    
    # Auto-detect column mappings using defaults
    defaults <- getMetabolomicsColumnDefaults("msdial")
    
    detected_columns <- list(
        metabolite_id = if (!is.null(metabolite_id_column)) {
            metabolite_id_column
        } else {
            findMetabMatchingColumn(headers, defaults$metabolite_id)
        }
        , annotation = if (!is.null(annotation_column)) {
            annotation_column
        } else {
            findMetabMatchingColumn(headers, defaults$annotation)
        }
        , rt = findMetabMatchingColumn(headers, defaults$rt)
        , mz = findMetabMatchingColumn(headers, defaults$mz)
        , adduct = findMetabMatchingColumn(headers, defaults$adduct)
    )
    
    # Identify sample columns (numeric columns not in known annotation columns)
    # These patterns match MS-DIAL annotation columns that should NOT be treated as samples
    known_annotation_patterns <- c(
        # ID and name columns
        "peak id", "alignment id", "^name$", "metabolite name"
        # Scan and RT columns
        , "^scan$", "rt left", "^rt \\(min\\)$", "rt right", "average rt", "reference rt"
        # Mass columns
        , "precursor m/z", "average mz", "reference m/z", "model masses"
        # Intensity metrics (these are per-feature, not per-sample)
        , "^height$", "^area$"
        # Adduct and isotope
        , "^adduct$", "adduct type", "^isotope$"
        # Identification columns
        , "formula", "ontology", "inchikey", "smiles", "^comment$"
        # Annotation tags and matching
        , "annotation tag", "rt matched", "m/z matched", "ms/ms matched"
        , "rt similarity", "m/z similarity"
        # Scoring columns
        , "simple dot product", "weighted dot product", "reverse dot product"
        , "matched peaks", "total score", "s/n", "snratio"
        # Spectral data
        , "ms1 isotopes", "msms spectrum", "ms/ms"
        # Legacy patterns
        , "post curation", "fill", "reference", "peak shape", "spectral"
        , "^row$", "^class$"
    )
    
    sample_columns <- character(0)
    annotation_columns <- character(0)
    unlisted_columns <- character(0)
    
    maf_layout <- isStandardMafLayout(headers)
    for (col in headers) {
        col_lower <- tolower(col)
        is_annotation <- any(sapply(known_annotation_patterns, function(p) grepl(p, col_lower)))
        if (maf_layout && col_lower %in% METABOLIGHTS_MAF_ANNOTATION_COLUMNS) is_annotation <- TRUE
        
        if (!is_annotation && is.numeric(data[[col]])) {
            sample_columns <- c(sample_columns, col)
        } else {
            annotation_columns <- c(annotation_columns, col)
            if (!is_annotation) unlisted_columns <- c(unlisted_columns, col)
        }
    }
    
    logger::log_info(sprintf(
        "Detected %d sample columns and %d annotation columns"
        , length(sample_columns)
        , length(annotation_columns)
    ))
    
    result <- list(
        data = as.data.frame(data)
        , headers = headers
        , detected_columns = detected_columns
        , sample_columns = sample_columns
        , annotation_columns = annotation_columns
        , format = "msdial"
        , is_pattern = defaults$is_pattern
    )
    # KIT-417: reported only when present (the frozen import digests hash this result); sample_columns is unchanged.
    found <- omicsImportTextSampleColumns(data, unlisted_columns)
    if (nrow(found)) result$text_sample_columns <- found
    read_as_missing <- omicsImportTextCellsReadAsMissing(parse_problems, sample_columns)
    if (nrow(read_as_missing)) result$text_cells_read_as_missing <- read_as_missing
    return(result)
}




# ----------------------------------------------------------------------------
# importMetabolightsMafData
# ----------------------------------------------------------------------------
#' @title Import a MetaboLights MAF Table
#' @description Reads a MetaboLights metabolite assignment file (columns `metabolite`, `metabolite_identification`,
#'   `database_identifier`, `chemical_formula`, `smiles`, `inchi`, `is_internal_standard`, then one numeric column per
#'   run). KIT-326: the id and annotation columns and the sample columns are proposed from that layout, and the table's
#'   own `is_internal_standard` column is declared as the internal-standard flag (`is_flag_col`).
#'
#' @param filepath Path to the table.
#' @return As `importMetabMSDIALData`, with `is_flag_col` and `format = "metabolights_maf"`.
#' @noRd
importMetabolightsMafData <- function(filepath) {
    result <- importMetabMSDIALData(filepath)
    headers <- result$headers
    maf <- getMetabolomicsColumnDefaults("metabolights_maf")
    annotation_columns <- headers[tolower(headers) %in% METABOLIGHTS_MAF_ANNOTATION_COLUMNS]
    sample_columns <- headers[!headers %in% annotation_columns &
        vapply(result$data[headers], is.numeric, logical(1))]
    flag <- headers[tolower(headers) == "is_internal_standard"]
    result$detected_columns <- list(
        metabolite_id = headers[match(maf$metabolite_id, tolower(headers))],
        annotation = headers[match(maf$annotation, tolower(headers))],
        rt = NULL, mz = NULL, adduct = NULL)
    result$sample_columns <- sample_columns
    result$annotation_columns <- setdiff(headers, sample_columns)
    # KIT-417: the notices are MAF's own, not the MS-DIAL patterns' of the inner read: columns of the layout's list are
    # annotation, every other column is a run; the cells read as missing are the inner read's, kept for MAF's samples.
    read_as_missing <- result$text_cells_read_as_missing
    result$text_sample_columns <- NULL
    result$text_cells_read_as_missing <- NULL
    found <- omicsImportTextSampleColumns(result$data, setdiff(headers, c(annotation_columns, sample_columns)))
    if (nrow(found)) result$text_sample_columns <- found
    if (NROW(read_as_missing)) read_as_missing <- read_as_missing[read_as_missing$column %in% sample_columns, , drop = FALSE]
    if (NROW(read_as_missing)) result$text_cells_read_as_missing <- read_as_missing
    result$format <- "metabolights_maf"
    result$is_pattern <- NA_character_
    result$is_flag_col <- if (length(flag)) flag[[1L]] else NULL
    result
}
