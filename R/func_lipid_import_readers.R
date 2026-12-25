# ----------------------------------------------------------------------------
# importMSDIALData
# ----------------------------------------------------------------------------
#' @title Import MS-DIAL Data (Alias)
#' @description Alias for importLipidMSDIALData for backward compatibility.
#' @export
#' @param ... Runtime inputs used by this function; see the usage section for accepted values.
importMSDIALData <- function(...) {
    importLipidMSDIALData(...)
}

# ----------------------------------------------------------------------------
# importMSDIALData (Implementation)
# ----------------------------------------------------------------------------
#' @title Import MS-DIAL Data
#' @description Parses MS-DIAL exported data files (height or area matrix).
#'              Handles the wide format with lipid annotations and sample columns.
#'              A standard MetaboLights MAF table (headers `metabolite_identification` and `database_identifier`) leaves the MAF
#'              annotation columns (for example `mass_to_charge`, `charge`, `retention_time`) out of the samples.
#'
#' @param filepath Path to the MS-DIAL export file (TSV or CSV).
#' @param lipid_id_column Column to use as lipid ID (default: auto-detect).
#' @param annotation_column Column containing lipid annotations (default: auto-detect).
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
importLipidMSDIALData <- function(
  filepath,
  lipid_id_column = NULL,
  annotation_column = NULL,
  skip_rows = 0
) {
    logger::log_info(paste("Starting MS-DIAL import from:", filepath))

    # Check file exists
    if (!file.exists(filepath)) {
        stop("File not found: ", filepath)
    }

    read <- readOmicsImportTable(filepath, skip_rows)
    data <- read$data
    # KIT-417 (O2): the cells vroom could not parse as numbers, taken before the sparse columns were read again.
    parse_problems <- read$problems
    headers <- names(data)
    logger::log_info(sprintf("Read %d rows and %d columns", nrow(data), ncol(data)))

    # Auto-detect column mappings using defaults
    defaults <- getLipidomicsColumnDefaults("msdial")

    detected_columns <- list(
        lipid_id = if (!is.null(lipid_id_column)) {
            lipid_id_column
        } else {
            findLipidMatchingColumn(headers, defaults$lipid_id)
        },
        annotation = if (!is.null(annotation_column)) {
            annotation_column
        } else {
            findLipidMatchingColumn(headers, defaults$annotation)
        },
        rt = findLipidMatchingColumn(headers, defaults$rt),
        mz = findLipidMatchingColumn(headers, defaults$mz),
        adduct = findLipidMatchingColumn(headers, defaults$adduct)
    )

    # Identify sample columns: numeric columns that are not known annotation columns (omicsNonSampleColumns).
    maf_layout <- isStandardMafLayout(headers)
    is_annotation <- omicsNonSampleColumns(headers, "msdial") | omicsStatisticColumns(read$preamble, length(headers)) |
        omicsRowNumberColumns(as.data.frame(data)) |
        (maf_layout & tolower(headers) %in% METABOLIGHTS_MAF_ANNOTATION_COLUMNS)
    is_number <- unname(vapply(headers, function(col) is.numeric(data[[col]]), logical(1)))
    sample_columns <- headers[!is_annotation & is_number]
    annotation_columns <- headers[is_annotation | !is_number]
    unlisted_columns <- headers[!is_annotation & !is_number]

    logger::log_info(sprintf(
        "Detected %d sample columns and %d annotation columns",
        length(sample_columns),
        length(annotation_columns)
    ))

    typed <- as.data.frame(data)
    result <- list(
        data = omicsImportIdsAsWritten(typed, filepath,
            setdiff(unlist(detected_columns[c("lipid_id", "annotation")]), sample_columns), skip_rows),
        headers = headers,
        detected_columns = detected_columns,
        sample_columns = sample_columns,
        annotation_columns = annotation_columns,
        format = "msdial",
        is_pattern = defaults$is_pattern
    )
    # KIT-417: reported only when present (the frozen import digests hash this result); sample_columns is unchanged.
    found <- omicsImportTextSampleColumns(data, unlisted_columns, read$decimal)
    if (nrow(found)) result$text_sample_columns <- found
    read_as_missing <- omicsImportTextCellsReadAsMissing(parse_problems, sample_columns)
    if (nrow(read_as_missing)) result$text_cells_read_as_missing <- read_as_missing
    if (nrow(read$number_notes)) result$number_notes <- read$number_notes
    if (length(read$number_marks)) result$number_marks <- read$number_marks
    return(omicsImportKeepAsRead(result, typed))
}

# ----------------------------------------------------------------------------
# importLipidSearchData
# ----------------------------------------------------------------------------
#' @title Import LipidSearch Data
#' @description Parses LipidSearch exported data files (Alignment format).
#'
#' @param filepath Path to the LipidSearch export file (CSV or TSV).
#' @param lipid_id_column Column to use as lipid ID (default: auto-detect).
#' @param annotation_column Column containing lipid annotations (default: auto-detect).
#' @param skip_rows Number of header rows to skip (default: 0).
#'
#' @return A list containing the imported data and metadata.
#'
#' @importFrom vroom vroom
#' @importFrom logger log_info log_error
#' @export
importLipidSearchData <- function(
  filepath,
  lipid_id_column = NULL,
  annotation_column = NULL,
  skip_rows = 0
) {
    logger::log_info(paste("Starting LipidSearch import from:", filepath))

    if (!file.exists(filepath)) {
        stop("File not found: ", filepath)
    }

    read <- readOmicsImportTable(filepath, skip_rows, "lipidsearch")
    data <- read$data
    # KIT-417 (O2): the cells vroom could not parse as numbers, taken before the sparse columns were read again.
    parse_problems <- read$problems
    headers <- names(data)
    logger::log_info(sprintf("Read %d rows and %d columns", nrow(data), ncol(data)))

    # Auto-detect column mappings
    defaults <- getLipidomicsColumnDefaults("lipidsearch")

    detected_columns <- list(
        lipid_id = if (!is.null(lipid_id_column)) {
            lipid_id_column
        } else {
            findMatchingColumn(headers, defaults$lipid_id)
        },
        annotation = if (!is.null(annotation_column)) {
            annotation_column
        } else {
            findMatchingColumn(headers, defaults$annotation)
        },
        rt = findMatchingColumn(headers, defaults$rt),
        mz = findMatchingColumn(headers, defaults$mz),
        adduct = findMatchingColumn(headers, defaults$adduct)
    )

    # Identify sample columns: numeric columns that are not known annotation columns (omicsNonSampleColumns).
    # Note: Keeping Norm columns as potential samples for now, user can exclude in design
    is_metadata <- omicsNonSampleColumns(headers, "lipidsearch") | omicsRowNumberColumns(as.data.frame(data))
    is_number <- unname(vapply(headers, function(col) is.numeric(data[[col]]), logical(1)))
    sample_columns <- headers[!is_metadata & is_number]
    annotation_columns <- headers[is_metadata | !is_number]
    unlisted_columns <- headers[!is_metadata & !is_number]

    logger::log_info(sprintf(
        "Detected %d sample columns and %d annotation columns",
        length(sample_columns),
        length(annotation_columns)
    ))

    typed <- as.data.frame(data)
    result <- list(
        data = omicsImportIdsAsWritten(typed, filepath,
            setdiff(unlist(detected_columns[c("lipid_id", "annotation")]), sample_columns), skip_rows),
        headers = headers,
        detected_columns = detected_columns,
        sample_columns = sample_columns,
        annotation_columns = annotation_columns,
        format = "lipidsearch",
        is_pattern = defaults$is_pattern
    )
    # KIT-417: reported only when present (the frozen import digests hash this result); sample_columns is unchanged.
    found <- omicsImportTextSampleColumns(data, unlisted_columns, read$decimal)
    if (nrow(found)) result$text_sample_columns <- found
    read_as_missing <- omicsImportTextCellsReadAsMissing(parse_problems, sample_columns)
    if (nrow(read_as_missing)) result$text_cells_read_as_missing <- read_as_missing
    if (nrow(read$number_notes)) result$number_notes <- read$number_notes
    if (length(read$number_marks)) result$number_marks <- read$number_marks
    return(omicsImportKeepAsRead(result, typed))
}

