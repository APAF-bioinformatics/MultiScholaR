# KIT-102 W2: the feature-table import core of lipid, metab and trx (scoping I1 to I13). Functions
# over a request and the omic's GUI configuration (`omicGuiConfig()`): the header read, the preview,
# sample and column resolution, the assay-name rules, assembly with the second-assay reader,
# sanitising, the numeric-like conversion, validation, the column mapping, the artifacts and the
# processing log. `importOmicsTables()` runs them in order and returns the payload, or signals a
# classed condition with today's message. The GUI keeps the notifications and the commit to the bus.
# Moved from the lipid import's selection and processing helper files, metab's processing and
# column helper files and the import section of `R/mod_transcriptomics.R` (as at c1041c56; KIT-102
# W5 deleted them); the trx count policy and preview are in `R/func_trx_counts.R`. Recorded divergence from conventions/R.md: the
# per-omic validation messages are held here by omic type (`omicsImportRules()`), as the
# configuration does not carry them yet.

#' The columns the lipid import's "exclude normalised" option drops from the sample columns
#' (`resolveOmicsImportSampleColumns()`; the lipid processing helpers' rule at c1041c56).
#' @noRd
OMICS_IMPORT_NORMALISED_COLUMNS <- "_norm(ali[sz]ed|allized)?$|normalized"

# ------------------------------------------------------------------------------------------------
# Small helpers and the per-omic rules.
# ------------------------------------------------------------------------------------------------

#' Whether a value is one non-empty, non-missing string.
#' @noRd
omicsImportScalarString <- function(value) {
    is.character(value) && length(value) == 1L && !is.na(value) && nzchar(value)
}

#' A value's first element as a string; `""` for NULL or empty.
#' @noRd
omicsImportScalarValue <- function(value) {
    if (is.null(value) || length(value) == 0L) return("")
    as.character(value[[1]])
}

#' Refuse an import with a message, classed `omics_import_invalid` (and any extra classes first).
#' @noRd
omicsImportAbort <- function(message, class = character()) {
    rlang::abort(message, class = c(class, "omics_import_invalid"))
}

#' The per-omic validation rules and messages (each omic's at c1041c56). Lipid and trx run the
#' lipid validation; trx refuses it with its count-policy class and takes every column but the id
#' and name columns as samples (mod_transcriptomics.R:115, :134 at c1041c56). Metab runs its own
#' payload validation. All three now run through `validateOmicsImportTables()`.
#' @param omic_type `lipidomics`, `metabolomics` or `transcriptomics`.
#' @return A list: `messages`, `assay_prefix` (mapping errors and warnings prefixed by the assay),
#'   `unique` (errors and warnings de-duplicated), `numeric_like` (the numeric check is
#'   `omicsImportValuesAreNumericLike`, else `is.numeric`), `samples` (`request` or
#'   `all_but_id`), `refusal_class`, `zero_is_missing` (KIT-118 M3: an intensity of 0 is "not detected").
#' @noRd
omicsImportRules <- function(omic_type) {
    lipid <- list(
        messages = c(no_assays = "No lipidomics assays were assembled",
            unnamed = "All lipidomics assays must have non-empty names",
            duplicate = "Duplicate lipidomics assay names are not allowed",
            no_samples = "No sample columns specified",
            not_data_frame = "Assay '%s' is not a data frame",
            non_numeric = "Assay '%s' has non-numeric sample columns: %s"),
        assay_prefix = TRUE, unique = FALSE, numeric_like = FALSE, samples = "request",
        refusal_class = character(), zero_is_missing = TRUE)
    switch(omic_type,
        lipidomics = lipid,
        # A count of 0 is a measurement: transcriptomics keeps its zeros.
        transcriptomics = utils::modifyList(lipid, list(samples = "all_but_id",
            refusal_class = c("trx_counts_invalid", "trx_error"), zero_is_missing = FALSE)),
        metabolomics = list(
            messages = c(no_assays = "No assay data provided.",
                unnamed = "All assays must have non-empty names.",
                duplicate = "Duplicate assay names are not allowed: %s",
                no_id = "Metabolite ID column is not specified.",
                no_samples = "No sample columns specified.",
                not_data_frame = "Assay '%s' is not a data frame.",
                non_numeric = "Assay '%s' has non-numeric sample column(s): %s"),
            assay_prefix = FALSE, unique = TRUE, numeric_like = TRUE, samples = "request",
            refusal_class = character(), zero_is_missing = TRUE),
        cli::cli_abort("no import rules for omic {.val {omic_type}}.",
            class = "omics_import_invalid"))
}

#' The reader for a format: the configured reader of that name, else the default.
#' @param readers A named list of reader functions with a `default`.
#' @noRd
omicsImportReader <- function(readers, format) {
    key <- tolower(omicsImportScalarValue(format))
    if (nzchar(key) && key %in% names(readers)) readers[[key]] else readers$default
}

# ------------------------------------------------------------------------------------------------
# I1 to I4: headers, preview, sample and column resolution.
# ------------------------------------------------------------------------------------------------

#' I1. A delimited file's header names: the line of column names split on its separator
#' (`omicsImportTextLayout()`; of an Excel workbook, its text copy), with surrounding quotes removed. `character(0)` when the file cannot be read.
#' @param path The file.
#' @noRd
readOmicsImportHeaders <- function(path) {
    tryCatch({
        layout <- omicsImportTextLayout(omicsImportAsText(path))
        gsub('^"|"$', "", strsplit(layout$header, layout$delim %||% "\t", fixed = TRUE)[[1]])
    }, error = \(e) if (inherits(e, "omics_import_unreadable")) stop(e) else character(0))
}

#' I2. The feature-table preview of a first assay: headers, the detected format, the format's reader
#' and the columns it proposes (the lipid and metab previews at c1041c56).
#' @param path The assay file.
#' @param import The omic's `config$import` (`detect`, `readers`, `id_mapping_key`).
#' @return A list: `headers`, `detected_format`, `format_confidence`, `import_result` (the
#'   reader's), `assay_data`, and `updates` with the `id` and `annotation` choices and
#'   selections and the proposed `is_pattern` (NULL when none).
#' @noRd
previewOmicsImport <- function(path, import, format = NULL) {
    omicsImportAsText(path)
    headers <- readOmicsImportHeaders(path)
    if (length(headers) == 0L) omicsImportAbort("Could not read headers from file")
    format_info <- import$detect(headers = headers, filename = basename(path))
    # A format that was not recognised is read by the chosen format's reader (G1-03).
    reader_format <- if (identical(format_info$format, "unknown")) format else format_info$format
    result <- omicsImportReader(import$readers, reader_format)(path)
    # The preview's table is the table as read: a proposed ID column that the user does not choose stays what it was.
    as_read <- attr(result, "ids_as_read")
    if (length(as_read)) {
        result$data[names(as_read)] <- as_read
        attr(result, "ids_as_read") <- NULL
    }
    # KIT-417: a column left out of the samples, or cells read as missing, are logged once here (the readers do not log).
    logOmicsImportTextColumns(result, path)
    # The readers propose the id column as `lipid_id` or `metabolite_id`: the mapping key's stem.
    id_key <- sub("_col$", "", import$id_mapping_key)
    is_pattern <- result$is_pattern
    list(headers = headers, detected_format = format_info$format,
        format_confidence = format_info$confidence, import_result = result,
        assay_data = result$data,
        updates = list(
            id = list(choices = headers, selected = result$detected_columns[[id_key]]),
            annotation = list(choices = c("(None)" = "", headers),
                selected = result$detected_columns$annotation),
            is_pattern = if (!is.null(is_pattern) && !is.na(is_pattern)) is_pattern else NULL))
}

#' I3. The sample columns: for a custom format, the columns matching the pattern (when any match);
#' else the reader's sample columns, or the numeric columns; then, given `exclude_pattern`, those
#' not matching it (the lipid and metab sample-column rules at c1041c56).
#' @param exclude_pattern NULL, or `OMICS_IMPORT_NORMALISED_COLUMNS` for lipid's option.
#' @noRd
resolveOmicsImportSampleColumns <- function(assay_data, vendor_format, pattern = NULL,
                                            import_result = NULL, exclude_pattern = NULL) {
    if (identical(vendor_format, "custom") && !is.null(pattern) && nzchar(pattern)) {
        # A pattern that is not a valid expression matches nothing (G1-28).
        matched <- tryCatch(names(assay_data)[grepl(pattern, names(assay_data), ignore.case = TRUE)],
            error = \(e) character(0), warning = \(w) character(0))
        if (length(matched) > 0) return(matched)
    }
    sample_columns <- if (!is.null(import_result)) {
        import_result$sample_columns
    } else {
        names(assay_data)[vapply(assay_data, is.numeric, logical(1))]
    }
    if (!is.null(exclude_pattern)) {
        excluded <- grepl(exclude_pattern, sample_columns, ignore.case = TRUE)
        sample_columns <- sample_columns[!excluded]
    }
    sample_columns
}

#' I4. The id or annotation column: the selected one, or for a custom format the typed name matched
#' case-insensitively to a header (kept as typed when none matches).
#' @noRd
resolveOmicsImportColumn <- function(headers, vendor_format, selected, custom) {
    if (!identical(vendor_format, "custom")) return(selected)
    if (is.null(custom) || !nzchar(custom)) return(custom)
    index <- match(tolower(custom), tolower(headers))
    if (is.na(index)) custom else headers[[index]]
}

# ------------------------------------------------------------------------------------------------
# I5 to I7: assay names, assembly, sanitising.
# ------------------------------------------------------------------------------------------------

#' Whether the second assay counts: a file and a non-empty name.
#' @noRd
omicsImportSecondAssayCounts <- function(assay2_file, assay2_name) {
    !is.null(assay2_file) && omicsImportScalarString(assay2_name)
}

#' The refusal of a second file without a name (draft wording for the owner).
#' @noRd
OMICS_IMPORT_SECOND_UNNAMED <- paste("You chose a second file but gave it no name. Type a name for it, for example",
    "LCMS_Neg, or remove the file.")

#' I5. The assay-name rule (decision D3, from `config$import$assay_names`). `require_pair` (lipid,
#' trx): a primary name, no path separator, a second name exactly when a second file, two distinct
#' names. `skip_incomplete` (metab): a second assay counts only with a file and a name; the names
#' are non-empty and distinct; the path rule runs in the validation.
#' @return TRUE, invisibly; otherwise an `omics_import_invalid` error with the configured message.
#' @noRd
validateOmicsImportAssayNames <- function(assay1_name, assay2_name, assay2_file, rules) {
    messages <- rules$messages
    assay1_name <- omicsImportScalarValue(assay1_name)
    assay2_name <- omicsImportScalarValue(assay2_name)
    # G1-11: a chosen second file is never left out without a word, in any omic.
    has_file2 <- omicsImportScalarString(omicsImportScalarValue(assay2_file))
    if (has_file2 && !nzchar(assay2_name)) omicsImportAbort(OMICS_IMPORT_SECOND_UNNAMED)
    if (identical(rules$rule, "skip_incomplete")) {
        if (!has_file2 && nzchar(assay2_name)) omicsImportAbort(messages[["pair"]])
        counted <- c(assay1_name,
            if (omicsImportSecondAssayCounts(assay2_file, assay2_name)) assay2_name)
        if (any(!nzchar(counted))) omicsImportAbort(messages[["required"]])
        if (anyDuplicated(counted)) {
            omicsImportAbort(paste0(messages[["duplicate"]],
                paste(unique(counted[duplicated(counted)]), collapse = ", ")))
        }
        return(invisible(TRUE))
    }
    assay2_file <- omicsImportScalarValue(assay2_file)
    has_file <- omicsImportScalarString(assay2_file)
    has_name <- omicsImportScalarString(assay2_name)
    if (!omicsImportScalarString(assay1_name)) omicsImportAbort(messages[["required"]])
    if (any(grepl(rules$path_pattern, c(assay1_name, if (has_name) assay2_name)))) {
        omicsImportAbort(messages[["path"]])
    }
    if (has_file != has_name) omicsImportAbort(messages[["pair"]])
    if (has_file && identical(assay1_name, assay2_name)) omicsImportAbort(messages[["duplicate"]])
    invisible(TRUE)
}

#' I6. The named assay list: the first assay, and the second read by the configured reader for the
#' format (given the id and annotation columns when `second_assay_columns` and the reader takes
#' them).
#' @param import The omic's `config$import`.
#' @param format The format the second assay's reader is chosen by.
#' @noRd
assembleOmicsImportAssays <- function(assay1_name, assay1_data, assay2_file, assay2_name, import,
                                      format, id_col = NULL, annotation_col = NULL, assay2_data = NULL) {
    assays <- list()
    assays[[assay1_name]] <- assay1_data
    if (!isTRUE(import$second_assay) || !omicsImportSecondAssayCounts(assay2_file, assay2_name)) {
        return(assays)
    }
    # The page's own check passes the table it has already read.
    if (!is.null(assay2_data)) {
        assays[[assay2_name]] <- assay2_data
        return(assays)
    }
    reader <- omicsImportReader(import$readers, format)
    args <- list(assay2_file)
    if (isTRUE(import$second_assay_columns)) {
        reader_args <- names(formals(reader))
        if ("lipid_id_column" %in% reader_args) args$lipid_id_column <- id_col
        if ("annotation_column" %in% reader_args) args$annotation_column <- annotation_col
    }
    assays[[assay2_name]] <- do.call(reader, args)$data
    assays
}

#' I7. Sample names made R-safe (`janitor::make_clean_names`) in every assay, when asked.
#' @return A list: `assays`, `sample_columns` and `sanitized`.
#' @noRd
sanitizeOmicsImportSampleNames <- function(assays, sample_columns, sanitize) {
    if (!isTRUE(sanitize)) {
        return(list(assays = assays, sample_columns = sample_columns, sanitized = FALSE))
    }
    cleaned <- janitor::make_clean_names(sample_columns)
    assays <- lapply(assays, \(assay) {
        index <- match(sample_columns, names(assay))
        found <- !is.na(index)
        if (any(found)) names(assay)[index[found]] <- cleaned[found]
        assay
    })
    list(assays = assays, sample_columns = cleaned, sanitized = TRUE)
}

# ------------------------------------------------------------------------------------------------
# I8, I9: the numeric-like rule, the conversion and the validation.
# ------------------------------------------------------------------------------------------------

#' Whether values are numeric-like: numeric and finite or NA; or text (or factor) whose every value,
#' trimmed, is empty, NA or a finite number not written in hexadecimal (metab's rule at c1041c56; KIT-115).
#' @noRd
omicsImportValuesAreNumericLike <- function(values) {
    if (is.numeric(values)) return(all(is.na(values) | is.finite(values)))
    if (is.factor(values)) values <- as.character(values)
    if (!is.character(values)) return(FALSE)
    trimmed <- trimws(values)
    missing_like <- is.na(trimmed) | !nzchar(trimmed)
    coerced <- suppressWarnings(as.numeric(trimmed))
    # KIT-115: `as.numeric` reads hexadecimal text ("0x1A" is 26); a quantity file does not write a number that way.
    hexadecimal <- grepl("^[+-]?0[xX]", trimmed)
    all(missing_like | (!is.na(coerced) & is.finite(coerced) & !hexadecimal))
}

#' KIT-417. The cell rule of `omicsImportValuesAreNumericLike`, per cell: TRUE for a non-empty cell that, trimmed, is a
#' finite number not written in hexadecimal. Empty cells and NA are the file's own missing value and are FALSE here.
#' @param values A vector read from a table.
#' @return A logical vector the length of `values`.
#' @noRd
omicsImportNumberCells <- function(values) {
    trimmed <- trimws(as.character(values))
    coerced <- suppressWarnings(as.numeric(trimmed))
    !is.na(trimmed) & nzchar(trimmed) & !is.na(coerced) & is.finite(coerced) & !grepl("^[+-]?0[xX]", trimmed)
}

#' KIT-417. The candidate columns a vendor reader left out of the sample columns that hold both numbers and other text.
#' A candidate is a column that is not annotation by the format's header rule and was read as text; a column with no
#' number in any cell stays an annotation column and is not reported. Nothing is changed and nothing is logged.
#' @param data The table the reader returned.
#' @param candidate_columns The columns to examine (not annotation by header, not numeric as read).
#' @return A data frame, one row per reported column: `column`, `first_value` (the first non-empty cell that is not a
#'   number), `n_numbers` and `n_text`; zero rows when none.
#' @noRd
omicsImportTextSampleColumns <- function(data, candidate_columns, decimal = ".") {
    rows <- lapply(intersect(candidate_columns, names(data)), function(column) {
        values <- data[[column]]
        if (!is.character(values)) return(NULL)
        trimmed <- trimws(values)
        numbers <- omicsImportNumberCells(if (identical(decimal, ",")) sub(",", ".", trimmed, fixed = TRUE) else trimmed)
        text <- !is.na(trimmed) & nzchar(trimmed) & !numbers
        if (!any(numbers) || !any(text)) return(NULL)
        data.frame(column = column, first_value = trimmed[text][[1L]], n_numbers = sum(numbers), n_text = sum(text),
            stringsAsFactors = FALSE)
    })
    rows <- Filter(Negate(is.null), rows)
    if (!length(rows)) {
        return(data.frame(column = character(), first_value = character(), n_numbers = integer(), n_text = integer(),
            stringsAsFactors = FALSE))
    }
    do.call(rbind, rows)
}

#' KIT-417 (O2). The cells vroom could not parse as numbers in a table it has just read: column name and the value as
#' written. vroom's own "parsing issues" warning is replaced by the notice built from these. A row-length problem (its
#' actual value is "<k> columns") is not a text cell and is dropped. Taken before `recoverSparseNumericColumns`.
#' @param data The table as vroom returned it.
#' @return A data frame with `column` and `actual`; zero rows when the table did not come from vroom or had no problems.
#' @noRd
omicsImportVroomProblems <- function(data) {
    none <- data.frame(column = character(), actual = character(), stringsAsFactors = FALSE)
    if (!identical(typeof(attr(data, "problems")), "externalptr")) return(none)
    problems <- withCallingHandlers(vroom::problems(data), warning = function(w) {
        if (grepl("parsing issues", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
    })
    keep <- !is.na(problems$col) & !grepl("^[0-9]+ columns?$", trimws(problems$actual))
    if (!any(keep)) return(none)
    data.frame(column = names(data)[problems$col[keep]], actual = trimws(problems$actual[keep]),
        stringsAsFactors = FALSE)
}

#' KIT-417 (O2). The cells of the sample columns read as missing because they were text: per column the first value and
#' the count. A problem whose value is a number by the cell rule is dropped (after KIT-410 a recovered column's numbers
#' are imported). The values stay missing as read; nothing is changed.
#' @param problems `omicsImportVroomProblems()` of the table.
#' @param sample_columns The reader's sample columns.
#' @return A data frame: `column`, `first_value`, `count`; zero rows when none.
#' @noRd
omicsImportTextCellsReadAsMissing <- function(problems, sample_columns) {
    problems <- problems[problems$column %in% sample_columns & !omicsImportNumberCells(problems$actual), , drop = FALSE]
    columns <- intersect(sample_columns, problems$column)
    data.frame(column = columns,
        first_value = unname(vapply(columns, function(column) problems$actual[problems$column == column][[1L]], "")),
        count = unname(vapply(columns, function(column) sum(problems$column == column), 1L)),
        stringsAsFactors = FALSE, row.names = NULL)
}

#' KIT-417. DRAFT string for the log, one per column (the owner sets the final wording).
#' @noRd
omicsImportTextSampleLogLines <- function(found, file) {
    sprintf("%s: column '%s' has %d number(s) and %d cell(s) that are not numbers (first: \"%s\"); it was left out of the sample columns.",
        file, found$column, found$n_numbers, found$n_text, found$first_value)
}

#' KIT-417 (O2). DRAFT string for the card and the log, one per sample column; `prefix` names the file.
#' @noRd
omicsImportTextMissingLines <- function(missing, prefix = "") {
    one <- missing$count == 1L
    sprintf("%sSample '%s': %d cell%s %s not a number and %s read as missing (first: \"%s\").", prefix, missing$column,
        missing$count, ifelse(one, "", "s"), ifelse(one, "is", "are"), ifelse(one, "was", "were"), missing$first_value)
}

#' KIT-417. DRAFT strings for the card: one line per column up to `max_lines`, then one "and N more" line.
#' @noRd
omicsImportTextSampleCardLines <- function(found, max_lines = 10L) {
    one_text <- found$n_text == 1L
    numbers <- ifelse(found$n_numbers == 1L, "1 cell is a number", sprintf("%d cells are numbers", found$n_numbers))
    lines <- sprintf("Column '%s' was not imported as a sample: %d of its cells %s not a number (first: \"%s\"); %s. If %s is a sample, correct the file and import it again; otherwise you can ignore this.",
        found$column, found$n_text, ifelse(one_text, "is", "are"), found$first_value, numbers, found$column)
    if (length(lines) <= max_lines) return(lines)
    c(lines[seq_len(max_lines)], sprintf("and %d more column(s) were not imported as samples because some of their cells are not numbers.",
        length(lines) - max_lines))
}

#' KIT-417. The log, once per reported column, where a reader's result is consumed (the readers do not log).
#' @noRd
logOmicsImportTextColumns <- function(result, path) {
    file <- basename(path)
    if (NROW(result$text_sample_columns)) {
        for (line in omicsImportTextSampleLogLines(result$text_sample_columns, file)) logger::log_warn(line)
    }
    if (NROW(result$text_cells_read_as_missing)) {
        for (line in omicsImportTextMissingLines(result$text_cells_read_as_missing, paste0(file, ": "))) logger::log_warn(line)
    }
    invisible(result)
}

#' KIT-410. A table read by vroom whose column the first rows left empty is typed logical, and the numbers in its other
#' rows read as NA. Each logical column is read again from the file as text (`readImportColumnsAsText`, in one read, with
#' the first read's delimiter and `skip`) and becomes double only if every value is empty, NA or a finite number and at
#' least one is a number. A column of numbers and other text is kept as the text re-read; an all-empty column, and a
#' column of logical marks (TRUE/FALSE), stay as they were read (an all-empty column is an annotation, not a sample).
#' Each omic keeps its own missing-value rule: no token is added.
#' @param data The table as vroom returned it.
#' @param path The file it was read from.
#' @param skip The lines the first read skipped.
#' @param what The word for a column in the processing-log line.
#' @param decimal The file's decimal mark.
#' @return `data`, with the recovered columns as doubles (every cell blank, NA or a number, at least one a number) or,
#'   where numbers and other text are mixed, as the text read; all-empty and TRUE/FALSE columns stay as read.
#' @noRd
recoverSparseNumericColumns <- function(data, path, skip = 0L, what = "sample column", decimal = ".") {
    spec <- attr(data, "spec")
    logical_columns <- names(data)[vapply(data, is.logical, logical(1))]
    if (!length(logical_columns) || is.null(spec)) return(data)
    text <- readImportColumnsAsText(path, match(logical_columns, names(data)), spec$delim, nrow(data), skip)
    for (i in seq_along(logical_columns)) {
        trimmed <- trimws(text[[i]])
        if (identical(decimal, ",")) trimmed <- sub(",", ".", trimmed, fixed = TRUE)
        numbers <- !is.na(trimmed) & nzchar(trimmed)
        if (!any(numbers)) next
        if (!omicsImportValuesAreNumericLike(trimmed)) {
            # Numbers and other text: kept as the text re-read, so a later check can report it (KIT-417); a column of
            # logical marks (TRUE/FALSE) stays logical as read.
            if (!all(trimmed[numbers] %in% c("T", "F", "TRUE", "FALSE", "true", "false", "True", "False"))) {
                data[[logical_columns[[i]]]] <- text[[i]]
            }
            next
        }
        data[[logical_columns[[i]]]] <- suppressWarnings(as.numeric(trimmed))
        logger::log_info(sprintf(paste("%s '%s' had no numbers in the rows first sampled; it was read again as text",
            "and %d values were read as numbers."), what, logical_columns[[i]], sum(numbers)))
    }
    data
}

#' I9. The shared parity conversion (KIT-102): each named column that is text or factor and
#' numeric-like is converted with `as.numeric` (empty text becomes NA). Other columns are not
#' touched; the omic's validation refuses them. A table with nothing to convert is returned as is.
#' @param table A data frame.
#' @param columns The column names to consider; absent names are ignored.
#' @return `table`, with the numeric-like text columns as doubles.
#' @noRd
coerceOmicsNumericLikeColumns <- function(table, columns) {
    for (column in intersect(columns, names(table))) {
        values <- table[[column]]
        is_text <- is.character(values) || is.factor(values)
        if (is_text && omicsImportValuesAreNumericLike(values)) {
            table[[column]] <- suppressWarnings(as.numeric(trimws(as.character(values))))
        }
    }
    table
}

#' I8. Validate the assembled assays with the omic's checks and messages (`omicsImportRules()`):
#' the list and its names, the id and sample columns, each assay through the configured mapping
#' validator, and the numeric check of the sample columns. Metab's assay-name path rule runs here.
#' @param validate_mapping `config$import$validate_mapping`, called as (data, id column, samples).
#' @param assay_names `config$import$assay_names`.
#' @return A list: `valid`, `errors`, `warnings` and `summary` (each assay's mapping summary).
#' @noRd
validateOmicsImportTables <- function(assays, id_col, sample_columns, validate_mapping, rules,
                                      assay_names) {
    messages <- rules$messages
    assay_names_seen <- names(assays)
    errors <- character()
    warnings <- character()
    summary <- list()
    if (!is.list(assays) || length(assays) == 0L) errors <- c(errors, messages[["no_assays"]])
    if (is.null(assay_names_seen) || any(!nzchar(assay_names_seen))) {
        errors <- c(errors, messages[["unnamed"]])
    }
    if (anyDuplicated(assay_names_seen) > 0L) {
        repeated <- unique(assay_names_seen[duplicated(assay_names_seen)])
        errors <- c(errors, if (grepl("%s", messages[["duplicate"]], fixed = TRUE)) {
            sprintf(messages[["duplicate"]], paste(repeated, collapse = ", "))
        } else {
            messages[["duplicate"]]
        })
    }
    if (identical(assay_names$rule, "skip_incomplete") &&
        any(grepl(assay_names$path_pattern, assay_names_seen))) {
        errors <- c(errors, assay_names$messages[["path"]])
    }
    if ("no_id" %in% names(messages) && (is.null(id_col) || !nzchar(id_col))) {
        errors <- c(errors, messages[["no_id"]])
    }
    if (is.null(sample_columns) || length(sample_columns) == 0L) {
        errors <- c(errors, messages[["no_samples"]])
    }
    is_numeric <- if (rules$numeric_like) omicsImportValuesAreNumericLike else is.numeric
    for (name in assay_names_seen) {
        assay <- assays[[name]]
        if (!is.data.frame(assay)) {
            errors <- c(errors, sprintf(messages[["not_data_frame"]], name))
            next
        }
        mapping <- validate_mapping(assay, id_col, sample_columns)
        if (rules$assay_prefix) {
            if (!isTRUE(mapping$valid)) {
                errors <- c(errors, sprintf("Assay '%s': %s", name,
                    paste(mapping$errors, collapse = "; ")))
            }
            if (length(mapping$warnings) > 0L) {
                warnings <- c(warnings, sprintf("Assay '%s': %s", name, mapping$warnings))
            }
        } else {
            errors <- c(errors, mapping$errors)
            warnings <- c(warnings, mapping$warnings)
        }
        summary[[name]] <- mapping$summary
        present <- intersect(sample_columns, names(assay))
        non_numeric <- present[!vapply(assay[present], is_numeric, logical(1))]
        if (length(non_numeric) > 0L) {
            errors <- c(errors, sprintf(messages[["non_numeric"]], name,
                paste(non_numeric, collapse = ", ")))
        }
    }
    if (rules$unique) {
        errors <- unique(errors)
        warnings <- unique(warnings)
    }
    list(valid = length(errors) == 0L, errors = errors, warnings = warnings, summary = summary)
}

#' KIT-118 M3 (KIT-114 (e)): in a lipid or metab feature table an intensity of exactly 0 is "not detected", a missing
#' value, not a measurement. Kept as 0 it became log2(0 + 1) = 0 beside values near 2^18, which cost 14 to 49 points of
#' power and distorted fold changes in the measurement (kit-114/outcome.md). A negative intensity is a damaged table.
#' An assay without zeros is returned as it came (no copy).
#' @param assays The validated assays (numeric sample columns).
#' @param sample_columns The sample columns.
#' @return `list(assays, zeros, negative)`: the assays with zeros as NA, and the zero and negative counts by assay
#'   (assays with none are left out).
#' @noRd
omicsImportZerosAsMissing <- function(assays, sample_columns) {
    zeros <- integer()
    negative <- integer()
    for (name in names(assays)) {
        present <- intersect(sample_columns, names(assays[[name]]))
        count <- 0L
        below <- 0L
        for (column in present) {
            values <- assays[[name]][[column]]
            if (!is.numeric(values)) next
            below <- below + sum(values < 0, na.rm = TRUE)
            at <- which(values == 0)
            if (length(at)) {
                count <- count + length(at)
                values[at] <- NA
                assays[[name]][[column]] <- values
            }
        }
        if (count > 0L) zeros[[name]] <- count
        if (below > 0L) negative[[name]] <- below
    }
    list(assays = assays, zeros = zeros, negative = negative)
}

#' KIT-326 (VAL-754): the features with a negative intensity, per assay: the feature id and the number of its negative
#' cells. Only the assays in `names` that hold any.
#' @param assays The validated assays. @param sample_columns The sample columns. @param id_col The id column.
#' @return A named list (by assay) of named integer vectors (feature id -> negative cells).
#' @noRd
omicsImportNegativeFeatures <- function(assays, sample_columns, id_col) {
    found <- lapply(assays, function(assay) {
        present <- intersect(sample_columns, names(assay))
        if (!length(present)) return(integer())
        cells <- rowSums(as.matrix(assay[present]) < 0, na.rm = TRUE)
        rows <- which(cells > 0)
        ids <- if (id_col %in% names(assay)) as.character(assay[[id_col]][rows]) else as.character(rows)
        stats::setNames(as.integer(cells[rows]), ids)
    })
    Filter(length, found)
}

#' KIT-326 (VAL-754): the features named, with their cell counts, for a notice or a refusal: the first ten, then a count.
#' @param features A named integer vector (feature id -> negative cells).
#' @noRd
omicsImportNegativeFeatureText <- function(features) {
    shown <- utils::head(features, 10L)
    text <- paste(sprintf("%s (%d)", names(shown), shown), collapse = ", ")
    if (length(features) > length(shown)) text <- paste0(text, sprintf(", and %d more", length(features) - length(shown)))
    text
}

#' KIT-326 (VAL-754): every negative intensity in the sample columns set to missing.
#' @noRd
omicsImportNegativeToMissing <- function(assays, sample_columns) {
    for (name in names(assays)) {
        for (column in intersect(sample_columns, names(assays[[name]]))) {
            values <- assays[[name]][[column]]
            at <- which(values < 0)
            if (length(at)) {
                values[at] <- NA
                assays[[name]][[column]] <- values
            }
        }
    }
    assays
}

# ------------------------------------------------------------------------------------------------
# I10 to I12: the column mapping, the artifacts and the processing log.
# ------------------------------------------------------------------------------------------------

#' I10. The column mapping, under the omic's id key (`lipid_id_col` for lipid and trx,
#' `metabolite_id_col` for metab).
#' @noRd
buildOmicsImportColumnMapping <- function(id_key, id_col, annotation_col, sample_columns,
                                          is_pattern, is_flag_col = NULL, negative_handling = NULL, is_flag_ids = NULL) {
    mapping <- stats::setNames(list(id_col,
        if (omicsImportScalarString(annotation_col)) annotation_col else NULL,
        sample_columns,
        if (omicsImportScalarString(is_pattern)) is_pattern else NA_character_),
        c(id_key, "annotation_col", "sample_columns", "is_pattern"))
    # KIT-326: the table's own internal-standard flag column, when the import declares one; the negative-intensity handling.
    if (omicsImportScalarString(is_flag_col)) mapping$is_flag_col <- is_flag_col
    if (omicsImportScalarString(negative_handling)) mapping$negative_handling <- negative_handling
    if (omicsImportScalarString(is_flag_col) && length(is_flag_ids)) mapping$is_flag_ids <- is_flag_ids
    mapping
}

#' KIT-326: the ids the table's own internal-standard flag column marks TRUE, per assay (assays without one are left out);
#' resolved at import because the design save keeps only the id, annotation and sample columns.
#' @return A named list of id vectors; empty without a flag column.
#' @noRd
omicsImportFlaggedIds <- function(assays, id_col, is_flag_col) {
    if (!omicsImportScalarString(is_flag_col)) return(list())
    ids <- lapply(assays, function(assay) {
        if (!all(c(is_flag_col, id_col) %in% names(assay))) return(character())
        on <- as.character(assay[[is_flag_col]]) %in% c("TRUE", "true", "T", "1")
        as.character(assay[[id_col]][on])
    })
    Filter(length, ids)
}

#' I11. The import's source artifacts in `experiment_paths$source_dir`: each assay as
#' `data_cln_<assay>.tab`, the manifest, the column mapping, copies of the source files and the
#' omic's summary file (the lipid and metab source artifacts at c1041c56). Where the folder holds a saved design, its
#' tables, manifest and column mapping are left as they are, and the copies and the summary wait in `pending` for the
#' next design save: until then the project's record names the files its saved tables came from.
#' @param source_files A named list of source paths; NULL entries are skipped.
#' @param summary_file `config$import$summary_file`.
#' @return A list: `written`, and `paths` and `source_copies`; or `written = FALSE` with a reason.
#' @noRd
writeOmicsImportArtifacts <- function(assays, column_mapping, experiment_paths, source_files,
                                      summary_file) {
    source_dir <- experiment_paths$source_dir
    if (is.null(source_dir) || !nzchar(source_dir) || !dir.exists(source_dir)) {
        return(list(written = FALSE, reason = "source_dir unavailable"))
    }
    assay_names <- names(assays)
    paths <- list()
    # With a saved design these files are part of it: they are replaced by the next design save, not by an import.
    design_saved <- file.exists(file.path(source_dir, "design_matrix.tab"))
    record_dir <- source_dir
    if (design_saved) {
        record_dir <- tempfile("import-pending-")
        dir.create(record_dir)
    }
    if (!design_saved) {
        for (name in assay_names) {
            path <- file.path(source_dir, paste0("data_cln_", name, ".tab"))
            # a new file: a Save may hold the earlier one set aside by a hard link
            unlink(path.expand(path), expand = FALSE)
            utils::write.table(assays[[name]], file = path, sep = "\t", row.names = FALSE,
                quote = FALSE)
            paths[[paste0("data_cln_", name)]] <- path
        }
        paths$assay_manifest <- file.path(source_dir, "assay_manifest.txt")
        writeLines(assay_names, paths$assay_manifest)
        paths$column_mapping <- file.path(source_dir, "column_mapping.json")
        jsonlite::write_json(column_mapping, paths$column_mapping, auto_unbox = TRUE, pretty = TRUE,
            null = "null")
    }
    copy_dir <- file.path(record_dir, "import_sources")
    dir.create(copy_dir, recursive = TRUE, showWarnings = FALSE)
    copies <- character()
    source_files <- Filter(Negate(is.null), as.list(source_files))
    for (name in names(source_files)) {
        source <- source_files[[name]]
        if (omicsImportScalarString(source) && file.exists(source)) {
            destination <- file.path(copy_dir, paste0(name, "_", basename(source)))
            file.copy(source, destination, overwrite = TRUE)
            copies <- c(copies, destination)
        }
    }
    summary_rows <- data.frame(assay_name = assay_names,
        feature_count = vapply(assays, nrow, integer(1)),
        sample_count = length(column_mapping$sample_columns),
        sample_columns = paste(column_mapping$sample_columns, collapse = ","),
        stringsAsFactors = FALSE)
    paths$import_summary <- file.path(record_dir, summary_file)
    utils::write.table(summary_rows, file = paths$import_summary, sep = "\t", row.names = FALSE,
        quote = FALSE)
    c(list(written = TRUE, paths = paths, source_copies = copies), if (design_saved) list(pending = record_dir))
}

#' I12. The import's processing log, with the feature count per assay under the omic's key
#' (`n_lipids`, `n_metabolites`): the unique ids when the id column is present, else the rows.
#' @noRd
describeOmicsImport <- function(assays, data_format, id_col, sample_columns, count_key,
                                artifacts, timestamp = Sys.time()) {
    counts <- vapply(assays, \(assay) {
        if (id_col %in% names(assay)) length(unique(assay[[id_col]])) else nrow(assay)
    }, integer(1))
    log <- list(timestamp = timestamp, n_assays = length(assays), assay_names = names(assays),
        detected_format = data_format)
    log[[count_key]] <- counts
    c(log, list(n_samples = length(sample_columns), artifacts = artifacts))
}

# ------------------------------------------------------------------------------------------------
# I13: the orchestration.
# ------------------------------------------------------------------------------------------------

#' I13. Import a feature table (lipid, metab, trx): the assay-name rule, assembly, sanitising, the
#' numeric-like conversion of the sample columns, the omic's `check` plugin (trx's count policy),
#' validation, the column mapping, the artifacts and the processing log. Nothing is committed to the
#' workflow: the GUI binds the owner, holds the tables and sets the status.
#' @param request A list: `assay1_name`, `assay1_data`, `assay1_file`, `assay2_file`,
#'   `assay2_name`, `vendor_format`, `detected_format`, `id_col`, `annotation_col`,
#'   `sample_columns` (ignored for trx, whose samples are every column but the id and name),
#'   `sanitize_names`, `is_pattern`, `experiment_paths`; KIT-326: `is_flag_col` (the table's own internal-standard
#'   flag column, or NULL) and `negative_handling` (lipid and metab: `"missing"`, the default, or `"refuse"`).
#' @param config The omic's `omicGuiConfig()`.
#' @return A list: `assays`, `sample_columns`, `data_format`, `column_mapping`, `processing_log`,
#'   `validation`, `artifacts` and `sanitized`; and `zeros_as_missing` when a lipid or metab zero was read as missing. A refusal is an `omics_import_invalid` error (trx:
#'   also `trx_counts_invalid`) with today's message; the check plugin's and readers' errors pass
#'   through unchanged.
#' @noRd
importOmicsTables <- function(request, config) {
    import <- config$import
    rules <- omicsImportRules(config$shell$omic_type)
    id_col <- request$id_col
    annotation_col <- request$annotation_col
    second <- isTRUE(import$second_assay)
    assay2_file <- if (second) request$assay2_file
    assay2_name <- if (second) request$assay2_name
    validateOmicsImportAssayNames(request$assay1_name, assay2_name, assay2_file, import$assay_names)
    custom <- identical(request$vendor_format, "custom")
    reader_format <- if (custom) {
        request$detected_format
    } else if (identical(request$detected_format, "unknown")) {
        request$vendor_format
    } else {
        request$detected_format %||% request$vendor_format
    }
    assays <- assembleOmicsImportAssays(request$assay1_name, request$assay1_data, assay2_file,
        assay2_name, import, reader_format, id_col, annotation_col, request$assay2_data)
    # The chosen identifier and annotation columns keep the text of their file, whatever the choice was at the read,
    # and they are never samples.
    for (i in seq_along(assays)) {
        assays[[i]] <- omicsImportIdsAsWritten(assays[[i]], list(request$assay1_file, assay2_file)[[i]],
            c(id_col, annotation_col))
    }
    if (!is.null(request$sample_columns)) {
        request$sample_columns <- setdiff(request$sample_columns, c(id_col, annotation_col))
    }
    if (identical(rules$samples, "all_but_id")) {
        table <- assays[[1L]]
        # G1-10: without a gene-name column the gene IDs are the names.
        if (!omicsImportScalarString(annotation_col) && omicsImportScalarString(id_col) && id_col %in% names(table)) {
            annotation_col <- make.unique(c(names(table), "GeneName"))[[ncol(table) + 1L]]
            table[[annotation_col]] <- table[[id_col]]
        }
        # The known non-sample columns and the columns unticked on the page are left out of the counts (G1-03).
        others <- setdiff(names(table), c(id_col, annotation_col))
        # A column left out by its name and ticked on the page is a sample after all.
        left_out <- setdiff(union(others[omicsCountNonSample(table, others)],
            intersect(others, request$excluded_columns)), request$included_columns)
        # A table nothing is added to or left out of is passed on as read.
        if (length(left_out)) table <- table[setdiff(names(table), left_out)]
        assays[[1L]] <- table
        sample_columns <- setdiff(others, left_out)
    } else {
        sample_columns <- request$sample_columns
    }
    sanitized <- sanitizeOmicsImportSampleNames(assays, sample_columns, request$sanitize_names)
    sample_columns <- sanitized$sample_columns
    assays <- lapply(sanitized$assays, coerceOmicsNumericLikeColumns, columns = sample_columns)
    assays <- lapply(assays, omicsIdColumnsAsText, columns = c(id_col, annotation_col))
    if (is.function(import$check)) import$check(assays, id_col, annotation_col)
    validation <- validateOmicsImportTables(assays, id_col, sample_columns, import$validate_mapping,
        rules, import$assay_names)
    if (!isTRUE(validation$valid)) {
        suffix <- if (length(rules$refusal_class)) {
            sprintf(" (%s)", rules$refusal_class[[1]])
        } else {
            ""
        }
        omicsImportAbort(paste0(import$refusal_prefix, ": ",
            paste(validation$errors, collapse = "; "), suffix), rules$refusal_class)
    }
    zeros <- NULL
    negative <- NULL
    negative_handling <- NULL
    if (isTRUE(rules$zero_is_missing)) {
        # KIT-326 (VAL-754): "missing" (the default) sets a negative cell to missing and names the features; "refuse" refuses
        # the import and names them.
        negative_handling <- if (is.null(request$negative_handling)) "missing" else {
            if (!is.character(request$negative_handling) || length(request$negative_handling) != 1L ||
                !request$negative_handling %in% c("missing", "refuse")) {
                omicsImportAbort(paste0(import$refusal_prefix, ": negative_handling must be \"missing\" or \"refuse\""), rules$refusal_class)
            }
            request$negative_handling
        }
        missing <- omicsImportZerosAsMissing(assays, sample_columns)
        if (length(missing$negative)) {
            features <- omicsImportNegativeFeatures(assays, sample_columns, id_col)
            if (identical(negative_handling, "refuse")) {
                omicsImportAbort(paste0(import$refusal_prefix, ": ", paste(sprintf(
                    "Assay '%s' has %d negative value(s) in its sample columns; intensities must be zero or positive (features: %s)",
                    names(missing$negative), missing$negative,
                    vapply(names(missing$negative), \(name) omicsImportNegativeFeatureText(features[[name]]), "")),
                    collapse = "; ")), rules$refusal_class)
            }
            missing$assays <- omicsImportNegativeToMissing(missing$assays, sample_columns)
            negative <- list(cells = missing$negative, features = features[names(missing$negative)])
            validation$warnings <- c(validation$warnings, sprintf(
                "Assay '%s': %d negative value(s) set to missing in %d feature(s): %s", names(missing$negative),
                missing$negative, lengths(negative$features),
                vapply(names(missing$negative), \(name) omicsImportNegativeFeatureText(features[[name]]), "")))
        }
        assays <- missing$assays
        zeros <- missing$zeros
        if (length(zeros)) {
            validation$warnings <- c(validation$warnings, sprintf(
                "Assay '%s': %d zero value(s) read as missing (not detected)", names(zeros), zeros))
        }
    }
    data_format <- if (custom) "custom" else request$detected_format
    column_mapping <- buildOmicsImportColumnMapping(import$id_mapping_key, id_col, annotation_col,
        sample_columns, request$is_pattern, request$is_flag_col,
        if (!is.null(request$negative_handling)) negative_handling,
        omicsImportFlaggedIds(assays, id_col, request$is_flag_col))
    source_files <- list(assay1 = request$assay1_file,
        assay2 = if (omicsImportSecondAssayCounts(assay2_file, assay2_name)) assay2_file)
    artifacts <- writeOmicsImportArtifacts(assays, column_mapping, request$experiment_paths,
        source_files, import$summary_file)
    result <- list(assays = assays, sample_columns = sample_columns, data_format = data_format,
        column_mapping = column_mapping,
        processing_log = describeOmicsImport(assays, data_format, id_col, sample_columns,
            import$count_key, artifacts),
        validation = validation, artifacts = artifacts, sanitized = sanitized$sanitized)
    # KIT-118 M3: the zero counts by assay, present only when a zero was read as missing.
    if (length(zeros)) result$zeros_as_missing <- zeros
    # KIT-326: the negative-intensity handling applied (lipid and metab; "missing" when the request names none). The column
    # mapping records it only when the request names one, because the frozen import digests hash the mapping.
    if (!is.null(negative_handling)) result$negative_handling <- negative_handling
    # KIT-326 (VAL-754): the negative cells set to missing, by assay, and the features named; in the processing log too.
    if (length(negative)) {
        result$negative_as_missing <- negative
        result$processing_log$negative_intensities <- c(list(handling = negative_handling), negative)
    }
    # KIT-417: the columns a vendor reader left out of the samples, and the text cells read as missing, present only when
    # the request carries them (the frozen import digests hash the processing log).
    if (NROW(request$text_sample_columns)) result$processing_log$text_sample_columns <- request$text_sample_columns
    if (NROW(request$text_cells_read_as_missing)) {
        result$processing_log$text_cells_read_as_missing <- request$text_cells_read_as_missing
    }
    result
}
