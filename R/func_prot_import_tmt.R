#' KIT-410. readxl types a column from its first 1,000 rows, and a column empty there is logical: a number in a later row
#' is read as TRUE (1) unless it is 0. The abundance columns readxl typed logical are read again as text (those columns
#' only, from the same sheet), so the P-05 rule in `checkProtImportQuantityColumns` converts, counts or refuses them.
#' A failed read, or a row count that differs from the first read's, is an error.
#' @param data The sheet as `readxl::read_excel` returned it.
#' @param path The workbook.
#' @return `data`, with those columns as text.
#' @noRd
readXlsxLogicalAbundanceAsText <- function(data, path) {
  abundance <- names(data)[grepl("^Abundance: |^Abundance\\.", names(data))]
  logical_columns <- abundance[vapply(abundance, function(column) is.logical(data[[column]]), logical(1))]
  if (!length(logical_columns)) return(data)
  # DRAFT wording (KIT-410, WORDING-093 row 427); the owner sets the final text.
  fail <- function(reason) rlang::abort(sprintf("The workbook could not be read a second time to check abundance columns that were empty at the start: %s",
    reason), class = "import_column_reread_failed", call = NULL)
  text <- tryCatch({
    header <- names(readxl::read_excel(path, n_max = 0L))
    col_types <- rep("skip", length(header))
    col_types[match(logical_columns, header)] <- "text"
    readxl::read_excel(path, col_types = col_types)
  }, error = function(e) fail(conditionMessage(e)))
  if (nrow(text) != nrow(data) || !identical(names(text), logical_columns)) {
    fail(sprintf("it returned %d row(s), expected %d", nrow(text), nrow(data)))
  }
  for (column in logical_columns) data[[column]] <- text[[column]]
  data
}

#' A TMT reporter channel name: 126, 127N, 127C, 127D, and the two-letter names of 32 and 35 plex (128ND, 128CD).
#' The two-letter form is not yet confirmed against a real export.
#' @noRd
PD_TMT_CHANNEL <- "[0-9]+([A-Z]D?)?"

#' Which abundance columns of a protein table can be read: `read` (a channel with a sample name), `unnamed` (a channel
#' name without a sample name, which can be kept under the channel name) and `channel` (that name, or NA).
#' @param columns The file's "Abundance: " (or "Abundance.") column names.
#' @noRd
pdTmtColumnStatus <- function(columns) {
  read <- ifelse(grepl("^Abundance: ", columns),
    grepl(paste0("^Abundance: F[0-9]+: ", PD_TMT_CHANNEL, ", .+$"), columns),
    grepl(paste0("^Abundance[.]", PD_TMT_CHANNEL, "(_|$)"), columns))
  pattern <- paste0("^Abundance: (F[0-9]+: )?(", PD_TMT_CHANNEL, "),?[[:space:]]*$")
  unnamed <- !read & grepl(pattern, columns)
  channel <- ifelse(unnamed, sub(pattern, "\\2", columns), NA_character_)
  list(read = as.logical(read), unnamed = as.logical(unnamed), channel = as.character(channel))
}

#' Why a tab- or semicolon-separated protein table with decimal commas cannot be read; NULL when it has none.
#' @param path The text file.
#' @noRd
pdTmtDecimalCommaText <- function(path) {
  if (tolower(tools::file_ext(path)) %in% c("xlsx", "zip")) return(NULL)
  lines <- readLines(path, n = 201L, warn = FALSE)
  if (length(lines) < 2L) return(NULL)
  separator <- if (grepl("\t", lines[[1L]])) "\t" else if (grepl(";", lines[[1L]])) ";" else return(NULL)
  fields <- function(line) gsub("^\"|\"$", "", strsplit(line, separator, fixed = TRUE, useBytes = TRUE)[[1L]])
  header <- fields(lines[[1L]])
  abundance <- which(grepl("^Abundance: |^Abundance[.]", header))
  values <- unlist(lapply(lines[-1L], function(line) fields(line)[abundance]))
  # Exactly three digits after the comma could be a thousands separator.
  decimal <- grep("^-?[0-9]+,([0-9]{1,2}|[0-9]{4,})$", values, value = TRUE, useBytes = TRUE)
  if (!length(decimal)) return(NULL)
  accession <- if (!any(c("Accession", "Master.Protein.Accessions") %in% header)) {
    " The table also has no 'Accession' (or 'Master.Protein.Accessions') column: include it in the export."
  }
  paste0(sprintf(paste0("The quantities in %s are written with a decimal comma (for example %s) and its columns are separated ",
    "by %s. This import reads a decimal point only. Export the table from Proteome Discoverer again with a point as the ",
    "decimal mark (the Windows number format), or replace the decimal commas with points."),
    basename(path), decimal[[1L]], if (separator == ";") "semicolons" else "tabs"), accession)
}

#' The refusal for columns that cannot be told apart: each collision as its heading says it, with the F numbers it is in.
#' `names` are the columns' sample names after the reader's renaming, `plex` their F numbers (NA without one).
#' @noRd
pdTmtDuplicateText <- function(columns, names, plex, limit = 5L) {
  heading <- sub("^Abundance(: (F[0-9]+: )?|[.])", "", columns)
  collisions <- unique(names[duplicated(names)])
  listed <- vapply(utils::head(collisions, limit), function(collision) {
    same <- names == collision
    f <- unique(plex[same])
    if (all(is.na(f))) return(heading[same][[1L]])
    f[is.na(f)] <- "a column without an F number"
    sprintf("%s (%s)", heading[same][[1L]], paste(f, collapse = ", "))
  }, character(1))
  more <- length(collisions) - length(listed)
  paste0("Two or more columns have the same channel and sample name: ", paste(listed, collapse = "; "),
    if (more) sprintf("; and %d more", more), ". If they are the same sample measured several times, combine them in ",
    "Proteome Discoverer and export the table again. If they are different samples, give them different names there.")
}

#' The F numbers that repeat channels and sample names: one with two or more channels whose every channel-and-name pair
#' is also in another F number, and that other one. Plexes with general sample names, fractions and repeat injections
#' look alike here; plexes that share a pool beside their own samples do not.
#' @param columns The file's "Abundance: " (or "Abundance.") column names.
#' @param use Which of them are to be read.
#' @return The F numbers, or `character(0)`.
#' @noRd
pdTmtRepeatedPlexes <- function(columns, use) {
  f <- ifelse(grepl("^Abundance: F[0-9]+:", columns), sub("^Abundance: (F[0-9]+):.*$", "\\1", columns), NA_character_)
  use <- use & !is.na(f)
  pair <- sub(",[[:space:]]*$", "", sub("^Abundance: F[0-9]+: ", "", columns))
  sets <- split(pair[use], f[use])
  repeated <- character(0)
  for (one in names(sets)[lengths(sets) > 1L]) {
    for (other in setdiff(names(sets), one)) {
      if (all(sets[[one]] %in% sets[[other]])) repeated <- c(repeated, one, other)
    }
  }
  intersect(unique(f[use]), repeated)
}

#' How many rows of a column hold a value: a number other than 0 (Proteome Discoverer writes 0 for "not quantified").
#' @noRd
pdTmtRowsWithValues <- function(x) {
  value <- suppressWarnings(as.numeric(as.character(x)))
  sum(!is.na(value) & value != 0)
}

#' The columns of one file that cannot be read as they are, with what the question and the record say about each.
#' @noRd
pdTmtLeftOutRows <- function(file, column, unnamed, values, rows) {
  if (!length(column)) return(list())
  lapply(seq_along(column), function(i) list(file = file, column = column[[i]],
    reason = if (unnamed[[i]]) "no sample name" else "not a heading this version reads as a channel",
    rows_with_values = as.integer(values[[i]]), rows = as.integer(rows)))
}

#' Look for channels a Proteome Discoverer TMT file holds that cannot be read as they are, before anything is imported,
#' so that the user can be asked. NULL when there are none (or the file cannot be looked at: the reader then says why).
#' @param path The selected file (a protein table, a PSMs table, or a zip of them).
#' @return NULL, or `list(columns, unnamed, can_drop, can_keep, single_channel_plexes, repeated_plexes)`.
#' @noRd
inspectPdTmtChannels <- function(path) {
  files <- path
  if (tolower(tools::file_ext(path)) == "zip") {
    directory <- tempfile("tmt-look-")
    on.exit(unlink(path.expand(as.character(directory)), recursive = TRUE, expand = FALSE), add = TRUE)
    utils::unzip(path, exdir = directory)
    files <- selectPdZipMembers(list.files(directory, recursive = TRUE, full.names = TRUE))
  }
  left <- list()
  unnamed_count <- 0L
  readable <- integer(0)
  keepable <- integer(0)
  single <- character(0)
  repeated <- character(0)
  for (file in files) {
    header <- readPdTableHeader(file)
    psm <- !identical(classifyPdTableHeader(header)$kind, "protein")
    if (psm) {
      normalized <- normalizePdHeaderNames(header)
      is_abundance <- grepl("^abundance: ", normalized)
      columns <- header[is_abundance]
      status <- list(read = grepl(PD_PSM_REPORTER_PATTERN, normalized[is_abundance]),
        unnamed = rep(FALSE, length(columns)))
    } else {
      columns <- header[grepl("^Abundance: |^Abundance[.]", header)]
      columns <- columns[!grepl("^Abundance[.](Ratio|Count)", columns)]
      status <- pdTmtColumnStatus(columns)
      # The answer about unnamed channels changes which columns are read: ask if either choice repeats.
      repeated <- union(repeated, union(pdTmtRepeatedPlexes(columns, status$read),
        pdTmtRepeatedPlexes(columns, status$read | status$unnamed)))
    }
    readable <- c(readable, sum(status$read))
    keepable <- c(keepable, sum(status$read | status$unnamed))
    if (all(status$read)) next
    unread <- columns[!status$read]
    if (tolower(tools::file_ext(file)) == "xlsx") {
      table <- readxl::read_excel(file, col_types = "text")
      values <- vapply(unread, function(column) pdTmtRowsWithValues(table[[column]]), numeric(1))
      rows <- nrow(table)
    } else {
      table <- vroom::vroom(file, col_select = dplyr::all_of(unread), show_col_types = FALSE,
        col_types = vroom::cols(.default = "c"), .name_repair = "minimal")
      values <- vapply(seq_along(unread), function(i) pdTmtRowsWithValues(table[[i]]), numeric(1))
      rows <- nrow(table)
    }
    unnamed_count <- unnamed_count + sum(status$unnamed)
    left <- c(left, pdTmtLeftOutRows(basename(file), unread, status$unnamed[!status$read], values, rows))
    if (!psm) {
      f_number <- function(x) ifelse(grepl("^Abundance: F[0-9]+:", x), sub("^Abundance: (F[0-9]+):.*$", "\\1", x), NA)
      all_f <- table(f_number(columns))
      read_f <- f_number(columns[status$read])
      lone <- names(all_f)[all_f > 1L & vapply(names(all_f), function(f) sum(read_f %in% f) == 1L, logical(1))]
      if (length(lone)) single <- c(single, sprintf("Only 1 channel of plex %s (%s) can be read by its sample name.",
        lone, basename(file)))
    }
  }
  # A file of which nothing can be read is refused by the reader: there is nothing to ask about its names.
  if (!length(left) && !length(repeated)) return(NULL)
  list(columns = left, unnamed = unnamed_count, can_drop = all(readable > 0L), can_keep = unnamed_count > 0L &&
    all(keepable > 0L), single_channel_plexes = single, repeated_plexes = repeated)
}

#' Refuse a protein table when an abundance column cannot be read as a channel with a sample name: the message names
#' what was read and what was not.
#' @param columns The file's "Abundance: " (or "Abundance.") column names.
#' @param file The file's name.
#' @noRd
checkPdTmtAbundanceColumns <- function(columns, file) {
  status <- pdTmtColumnStatus(columns)
  read <- status$read
  if (all(read)) return(invisible(columns))
  quoted <- function(x) paste0("'", x, "'", collapse = ", ")
  unnamed <- status$unnamed[!read]
  # A file with no channel in any heading, or headings another program rewrote, needs other advice than a missing name.
  if (!any(read) && !any(unnamed)) {
    channel <- paste0("^Abundance[.: ]+(F[0-9]+[.: ]+)?1(2[6-9]|3[0-5])([NC]D?)?([,._ ]|$)")
    message <- if (all(grepl("^Abundance[.][.]", columns))) {
      sprintf(paste0("The %d 'Abundance' headings in %s have dots where Proteome Discoverer writes ':' and spaces, as ",
        "after the table is saved again from R or another program: %s. Import the table as Proteome Discoverer ",
        "exported it."), length(columns), file, quoted(columns))
    } else if (!any(grepl(channel, columns))) {
      sprintf(paste0("The %d 'Abundance' headings in %s name no TMT channel (126, 127N and so on): %s. This looks like a ",
        "label-free table. This route reads TMT reporter channels only, and the app has no reader for label-free ",
        "Proteome Discoverer tables."), length(columns), file, quoted(columns))
    }
    if (!is.null(message)) rlang::abort(message, class = "prot_import_tmt_unread_channels", call = NULL)
  }
  # A heading the file holds more than once reaches here numbered "...2", "...3".
  bare <- sub("[.][.][.][0-9]+$", "", columns)
  repeated <- unique(bare[!read & bare %in% bare[duplicated(bare)]])
  if (length(repeated)) {
    rlang::abort(sprintf(paste0("%s has the same 'Abundance' heading more than once: %s. Each channel needs its own ",
      "heading. Give every channel its own sample name in Proteome Discoverer and export the table again."), file,
      quoted(repeated)), class = "prot_import_tmt_unread_channels", call = NULL)
  }
  read_text <- if (any(read)) paste0(" Columns that could be read: ", quoted(columns[read]), ".") else ""
  message <- if (all(unnamed)) {
    sprintf(paste0("%d of %d abundance columns in %s have no sample name: %s.%s Enter the sample names in Proteome ",
      "Discoverer and export the table again."), sum(!read), length(columns), file, quoted(columns[!read]), read_text)
  } else {
    sprintf(paste0("%d of %d 'Abundance:' columns in %s could not be read as a TMT channel with a sample name: %s.%s ",
      "A heading like 'Abundance: F1: 127N, Sample name' is expected: give every channel a sample name in Proteome ",
      "Discoverer and export the table again."), sum(!read), length(columns), file, quoted(columns[!read]), read_text)
  }
  rlang::abort(message, class = "prot_import_tmt_unread_channels", call = NULL)
}

# ----------------------------------------------------------------------------
# importProteomeDiscovererTMTData
# ----------------------------------------------------------------------------
#' @title Import Proteome Discoverer TMT Data
#'
#' @description Imports and processes protein-level TMT data from Proteome Discoverer.
#' This function handles reading of .xlsx files, reshaping the data from wide to long format,
#' and returns a standardized list for use in the MultiScholaR workflow.
#'
#' @param filepath Path to the Proteome Discoverer exported .xlsx, .csv, or .tsv file, or a .zip of such files (one per
#'   plex). A peptide-spectrum match (PSM) export (`_PSMs.txt`) is recognised by its columns and combined into protein values
#'   by the declared roll-up (KIT-302).
#' @param psm_rollup Required for a PSM export, refused for a protein export: the confirmed options of the roll-up as a list
#'   `list(q_threshold = 0.01, interference_cut = NULL, mapping = NULL)`. `q_threshold` is the largest Percolator q-value kept
#'   (a number in (0, 1]); `interference_cut` is NULL, 50 or 30 (percent isolation interference); `mapping` is NULL (each
#'   spectrum file is one plex) or a data frame with the columns `spectrum_file` and `plex` that says which spectrum files
#'   belong to one plex. A missing element takes the default.
#' @param unread_channels What to do with abundance columns that cannot be read as a channel with a sample name. NULL (the
#'   default) refuses the file and names them. `"drop"` imports without them. `"keep_unnamed"` keeps a channel that has no
#'   sample name under its channel name (for example 127N) and imports without the others. What was kept or left out is
#'   returned in `import_options`.
#' @param repeated_plexes What to do when every channel-and-name pair of a table is in more than one F number. The
#'   headings cannot tell plexes with general sample names from the same samples measured several times. NULL (the
#'   default) refuses the file; `"different_samples"` reads each F number as a plex. Measurements of the same samples are
#'   not combined here: combine them in Proteome Discoverer and export again.
#'
#' @return A list containing three elements:
#'   \item{data}{A tibble with the processed and reshaped data.}
#'   \item{data_type}{A character string, hardcoded to "protein".}
#'   \item{column_mapping}{A list mapping standard column names to the names in the processed data.}
#'   A PSM import also returns \item{psm_rollup}{The options used and the count of every step (plex, step, n).}
#'
#' @importFrom readxl read_excel
#' @importFrom vroom vroom
#' @importFrom tidyr pivot_longer
#' @importFrom dplyr rename select starts_with
#' @importFrom logger log_info
#' @importFrom purrr map_dfr
#' @importFrom tools file_ext
#' @importFrom dplyr rename_with select mutate everything
#' @importFrom stringr str_extract
#' @export
importProteomeDiscovererTMTData <- function(filepath, psm_rollup = NULL, unread_channels = NULL,
                                            repeated_plexes = NULL) {
  if (!is.null(repeated_plexes)) repeated_plexes <- match.arg(repeated_plexes, "different_samples")
  if (!is.null(unread_channels)) unread_channels <- match.arg(unread_channels, c("drop", "keep_unnamed"))
  log_info(paste("Starting Proteome Discoverer TMT import from:", filepath))
  # Which file or F number each batch came from, for the import page.
  plex_info <- list()
  # What the user's choice kept under a channel name or left out, and F numbers that were not taken as plexes.
  left_out <- list()
  kept_unnamed <- character(0)
  unused_plexes <- list()
  repeats_read <- FALSE
  
  process_single_file <- function(file_path, batch_name = NULL) {
    log_info(sprintf("Reading file: %s", basename(file_path)))
    
    # Read file based on extension
    if (endsWith(file_path, ".xlsx")) {
      if (!requireNamespace("readxl", quietly = TRUE)) {
        stop("The 'readxl' package is required for .xlsx files.", call. = FALSE)
      }
      data <- tryCatch({
        readxl::read_excel(file_path)
      }, error = function(e) {
        message(sprintf("      ERROR reading Excel file: %s", e$message))
        stop("Failed to read Excel file: ", e$message, call. = FALSE)
      })
      data <- readXlsxLogicalAbundanceAsText(data, file_path)
    } else {
      data <- tryCatch({
        vroom::vroom(file_path, show_col_types = FALSE)
      }, error = function(e) {
        message(sprintf("      ERROR reading file: %s", e$message))
        stop("Failed to read file: ", e$message, call. = FALSE)
      })
    }
    
    log_info(sprintf("File contains %d rows and %d columns", nrow(data), ncol(data)))
    
    # Check for a protein accession column. Proteome Discoverer exports vary by
    # table type; peptide exports often use Master.Protein.Accessions.
    protein_col_candidates <- c("Accession", "Master.Protein.Accessions")
    protein_col <- protein_col_candidates[protein_col_candidates %in% names(data)][1]
    if (!is.na(protein_col)) {
      data <- data |> dplyr::rename(Protein.Ids = !!rlang::sym(protein_col))
      # KIT-302 (OQ-6): a protein table has one row for each protein; a repeated id would be left to the design step.
      proteins_listed <- as.character(data$Protein.Ids)
      proteins_listed <- proteins_listed[!is.na(proteins_listed) & nzchar(trimws(proteins_listed))]
      repeated <- unique(proteins_listed[duplicated(proteins_listed)])
      if (length(repeated) > 0L) {
        rlang::abort(sprintf(paste0(
          "This protein table lists %d proteins on more than one row (for example %s on %d rows). A protein table needs ",
          "one row for each protein. If the rows are peptides or peptide-spectrum matches, export the PSMs table from ",
          "Proteome Discoverer and import it as a peptide-spectrum match table."),
          length(repeated), repeated[[1L]], sum(proteins_listed == repeated[[1L]])),
          class = "prot_import_repeated_protein", call = NULL)
      }
    } else {
      # With decimal commas the commas can be taken as the column separator: then the column is there, and unseen.
      comma <- pdTmtDecimalCommaText(file_path)
      if (!is.null(comma)) rlang::abort(comma, class = "prot_import_non_numeric_quantity", call = NULL)
      stop("Required column 'Accession' not found in file: ", basename(file_path),
           " (also checked Master.Protein.Accessions). Available columns: ",
           paste(head(names(data), 10), collapse = ", "), call. = FALSE)
    }
    
    # Count abundance columns before renaming
    abundance_cols_before <- sum(grepl("^Abundance: |^Abundance\\.", names(data)))
    if (abundance_cols_before == 0) {
      stop("No 'Abundance: ' columns found in file: ", basename(file_path),
           " and no 'Abundance.' fallback columns found. This does not appear to be a valid TMT export file.",
           call. = FALSE)
    }
    log_info(sprintf("Found %d abundance columns before renaming", abundance_cols_before))

    abundance_cols_raw <- names(data)[grepl("^Abundance: |^Abundance\\.", names(data))]
    # Ratio and count columns written with dots are not reporter channels.
    abundance_cols_raw <- abundance_cols_raw[!grepl("^Abundance[.](Ratio|Count)", abundance_cols_raw)]
    # The plex of a column is its F number. Plexes are counted over every channel column of the file, so that a channel
    # that is left out does not change what the others are.
    f_number <- function(x) ifelse(grepl("^Abundance: F[0-9]+:", x),
      sub("^Abundance: (F[0-9]+):.*$", "\\1", x), NA_character_)
    all_plex <- f_number(abundance_cols_raw)
    all_plex <- all_plex[!is.na(all_plex)]
    # Every channel column is read, or named: in a refusal, or (by the caller's choice) in the import's record.
    status <- pdTmtColumnStatus(abundance_cols_raw)
    all_columns <- abundance_cols_raw
    keep_unnamed <- rep(FALSE, length(abundance_cols_raw))
    if (!all(status$read)) {
      if (is.null(unread_channels)) checkPdTmtAbundanceColumns(abundance_cols_raw, basename(file_path))
      if (identical(unread_channels, "keep_unnamed")) keep_unnamed <- status$unnamed
      used <- status$read | keep_unnamed
      if (!any(used)) checkPdTmtAbundanceColumns(abundance_cols_raw, basename(file_path))
      dropped <- abundance_cols_raw[!used]
      left_out <<- c(left_out, pdTmtLeftOutRows(basename(file_path), dropped, status$unnamed[!used],
        vapply(dropped, function(column) pdTmtRowsWithValues(data[[column]]), numeric(1)), nrow(data)))
      kept_unnamed <<- c(kept_unnamed, status$channel[keep_unnamed])
      data <- data[, setdiff(names(data), dropped), drop = FALSE]
      abundance_cols_raw <- abundance_cols_raw[used]
      keep_unnamed <- keep_unnamed[used]
    }
    repeated_f <- pdTmtRepeatedPlexes(all_columns, status$read |
      (identical(unread_channels, "keep_unnamed") & status$unnamed))
    normalized_abundance_names <- ifelse(grepl("^Abundance: ", abundance_cols_raw),
      sub(paste0("^Abundance: F[0-9]+: (", PD_TMT_CHANNEL, "), (.+)$"), "\\1_\\3", abundance_cols_raw),
      sub("^Abundance\\.", "", abundance_cols_raw))
    normalized_abundance_names[keep_unnamed] <- pdTmtColumnStatus(abundance_cols_raw)$channel[keep_unnamed]
    column_plex <- f_number(abundance_cols_raw)
    # F numbers are plexes when at least one of them holds two or more channels (a plex may hold a single one). A table
    # that gives every column its own F number names no plexes, and neither does one with columns without an F number.
    several_plexes <- length(unique(all_plex)) > 1L && !anyNA(column_plex) && any(table(all_plex) > 1L)
    if (length(repeated_f)) {
      if (is.null(repeated_plexes)) {
        rlang::abort(sprintf(paste0("%s in %s hold the same channels with the same sample names (every channel of one is ",
          "also in another). The headings cannot tell separate plexes from the same samples measured several times (fractions or repeat injections). If they ",
          "are different samples, read the file with repeated_plexes = \"different_samples\". Otherwise combine them ",
          "in Proteome Discoverer and export the table again."), paste(repeated_f, collapse = ", "),
          basename(file_path)), class = "prot_import_tmt_repeated_names", call = NULL)
      }
      repeats_read <<- TRUE
    }
    if (!several_plexes && length(unique(all_plex)) > 1L) {
      unused_plexes[[length(unused_plexes) + 1L]] <<- list(file = basename(file_path), f_numbers = unique(all_plex),
        unnumbered = anyNA(column_plex))
    }
    # The same channel and sample name in two plexes (a pool, a reference) are two samples: the F number tells them apart.
    # A column without an F number stops the plexes from being entered as the batch, not the samples from being told apart.
    if (length(unique(all_plex)) > 1L && any(table(all_plex) > 1L) && anyDuplicated(normalized_abundance_names) &&
        !anyDuplicated(paste(column_plex, normalized_abundance_names))) {
      normalized_abundance_names <- ifelse(is.na(column_plex), normalized_abundance_names,
        paste(column_plex, normalized_abundance_names, sep = "_"))
    }
    duplicate_abundance_names <- unique(normalized_abundance_names[duplicated(normalized_abundance_names)])
    if (length(duplicate_abundance_names) > 0L) {
      stop(pdTmtDuplicateText(abundance_cols_raw, normalized_abundance_names, column_plex), call. = FALSE)
    }
    
    # Rename columns to be unique BEFORE pivoting
    abundance_cols <- if (is.null(batch_name)) normalized_abundance_names else
      paste(batch_name, normalized_abundance_names, sep = "_")
    names(data)[match(abundance_cols_raw, names(data))] <- abundance_cols
    column_batch <- if (several_plexes) {
      if (is.null(batch_name)) column_plex else paste(batch_name, column_plex, sep = "_")
    } else if (!is.null(batch_name)) rep(batch_name, length(abundance_cols))
    if (!is.null(column_batch)) {
      for (label in unique(column_batch)) {
        in_batch <- column_batch == label
        plex_info[[length(plex_info) + 1L]] <<- list(batch = label, file = basename(file_path),
          plex = if (several_plexes) column_plex[in_batch][[1L]] else NA_character_,
          samples = ifelse(keep_unnamed[in_batch],
            paste(pdTmtColumnStatus(abundance_cols_raw[in_batch])$channel, "(no sample name)"),
            sub(paste0("^Abundance: F[0-9]+: (", PD_TMT_CHANNEL, "), (.+)$"), "\\1 (\\3)",
              sub("^Abundance\\.", "", abundance_cols_raw[in_batch]))))
      }
    }

    message(sprintf("      Found %d abundance columns to pivot: %s", 
                    length(abundance_cols), paste(head(abundance_cols, 5), collapse = ", ")))
    log_info(sprintf("Found %d abundance columns to pivot", length(abundance_cols)))

    # KIT-102 parity: text-numeric abundance columns (Excel cells stored as text) are read as numbers before
    # the pivot, so a mix of text and numeric columns pivots and the F-26 step applies. P-05: missing-value tokens
    # are read as NA with a notice, and other text refuses the import here, naming the column (it was a pivot error
    # for a mix of columns and a silent text column otherwise).
    data <- checkProtImportQuantityColumns(data, abundance_cols, file_path)

    # Pivot the uniquely named columns
    log_info("Pivoting data to long format...")
    long_data <- tryCatch({
      data |>
        tidyr::pivot_longer(
          # FIXED: Use explicit column selection instead of pattern matching
          cols = dplyr::all_of(abundance_cols),
          names_to = "Run",
          values_to = "Abundance"
        )
    }, error = function(e) {
      message(sprintf("      ERROR pivoting data: %s", e$message))
      stop("Failed to pivot data: ", e$message, call. = FALSE)
    })
    
    # KIT-101 F-26: Proteome Discoverer writes 0 for "not quantified"; read it as missing, as the
    # MaxQuant and FragPipe readers do (F-18), instead of a log2 0 after the design checkpoint.
    if (is.numeric(long_data$Abundance)) long_data$Abundance <- dplyr::na_if(long_data$Abundance, 0)

    log_info(sprintf("Pivoted to %d rows", nrow(long_data)))
    
    if (!is.null(column_batch)) {
      long_data$Batch <- column_batch[match(long_data$Run, abundance_cols)]
    }
    
    return(long_data)
  }
  
  # Check if the file is a zip archive
  message(sprintf("   File extension: %s", tools::file_ext(filepath)))
  if (tolower(tools::file_ext(filepath)) == "zip") {
    message(sprintf("   Condition TRUE: File is ZIP archive"))
    log_info("ZIP archive detected. Unzipping and processing batch files.")
    
    temp_dir <- tempfile()
    dir.create(temp_dir)
    # KIT-302: a refusal after the unzip (mixed, incomplete, ambiguous, unused options) leaves no folder behind.
    on.exit(unlink(path.expand(as.character(temp_dir)), recursive = TRUE, expand = FALSE), add = TRUE)
    message(sprintf("   Temp directory: %s", temp_dir))
    
    unzip(filepath, exdir = temp_dir)
    
    files_to_process <- list.files(temp_dir, pattern = "\\.(xlsx|csv|tsv)$", 
                                     full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
    if (length(files_to_process) == 0) {
      # KIT-302: the PSMs export is a .txt file; .txt members are read only when the archive has no other table.
      files_to_process <- list.files(temp_dir, pattern = "\\.txt$",
                                       full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
    }
    message(sprintf("   Found %d files", length(files_to_process)))
    
    if (length(files_to_process) == 0) {
      message(sprintf("   ERROR: No data files found in ZIP"))
      stop("No data files (.xlsx, .csv, .tsv) found in the ZIP archive.")
    }
    
    for (member in files_to_process) protImportCheckUtf8(member)
    
    message(sprintf("   Files found: %s", paste(basename(files_to_process), collapse = ", ")))
    log_info(sprintf("Found %d files in ZIP: %s", length(files_to_process), 
                     paste(basename(files_to_process), collapse = ", ")))
    
    member_kinds <- vapply(files_to_process, pdTableKind, character(1))
    if (length(unique(member_kinds)) > 1L) {
      rlang::abort(paste0("The zip file contains both protein tables (",
        paste(basename(files_to_process)[member_kinds == "protein"], collapse = ", "),
        ") and peptide-spectrum match tables (", paste(basename(files_to_process)[member_kinds == "psm"], collapse = ", "),
        "). Please import one kind at a time."), class = "prot_import_psm_mixed", call = NULL)
    }
    if (identical(unique(member_kinds), "psm")) {
      return(importPdPsmFiles(files_to_process, psm_rollup, unread_channels))
    }
    if (!is.null(psm_rollup)) stopPdPsmRollupUnused()

    # Use purrr::imap to iterate and process files with better error handling
    all_data_list <- tryCatch(purrr::imap(files_to_process, ~{
      # Use the index provided by imap to create a guaranteed unique batch name
      batch_name <- paste0("b", .y) # .y is the index (1, 2, 3...)
      
      message(sprintf("   >>>>>> PROCESSING FILE %d of %d <<<<<<", .y, length(files_to_process)))
      message(sprintf("   File name: %s", basename(.x)))
      message(sprintf("   Batch name: %s", batch_name))
      log_info(paste("Processing file", .y, "of", length(files_to_process), ":", 
                     basename(.x), "as Batch:", batch_name))
      
      result <- tryCatch({
        process_single_file(.x, batch_name = batch_name)
      }, error = function(e) {
        message(sprintf("   !!!!! ERROR IN FILE %d (%s) !!!!!", .y, basename(.x)))
        message(sprintf("   Error message: %s", e$message))
        if (inherits(e, "prot_import_non_numeric_quantity") ||
            any(grepl("^prot_import_(psm_|repeated_protein$)", class(e)))) {
          stopProtImport(paste0("Error processing file ", .y, " (", basename(.x), "): "), e)
        }
        stop("Error processing file ", .y, " (", basename(.x), "): ", e$message, call. = FALSE)
      })
      
      message(sprintf("   >>>>>> FILE %d COMPLETE <<<<<<", .y))
      message(sprintf("   Returned %d rows", nrow(result)))
      return(result)
    }), error = function(e) {
      # KIT-302: purrr wraps an error raised for one file; the repeated-protein refusal keeps its class for the caller.
      cause <- e
      while (!is.null(cause$parent) && !grepl("^prot_import_repeated_protein$", class(cause)[[1L]])) cause <- cause$parent
      if (inherits(cause, "prot_import_repeated_protein")) stop(cause)
      # purrr's wrapper starts its message with "In index"; the refusal for the file is inside it.
      stop(e$parent %||% e)
    })
    
    # Combine all processed data with error handling
    log_info("Combining data from all files...")
    all_data <- tryCatch({
      dplyr::bind_rows(all_data_list)
    }, error = function(e) {
      message(sprintf("   ERROR combining data: %s", e$message))
      stop("Error combining data from multiple files. Files may have incompatible structures: ", 
           e$message, call. = FALSE)
    })
    
    unlink(path.expand(as.character(temp_dir)), recursive = TRUE, expand = FALSE)
    
    final_data <- all_data
    
  } else {
    message(sprintf("   Condition FALSE: File is NOT a ZIP archive"))
    # Process a single non-zip file
    if (identical(pdTableKind(filepath), "psm")) {
      return(importPdPsmFiles(filepath, psm_rollup, unread_channels))
    }
    if (!is.null(psm_rollup)) stopPdPsmRollupUnused()
    final_data <- process_single_file(filepath)
  }
  
  message(sprintf("   Final data rows: %d", nrow(final_data)))
  log_info(sprintf("Total reshaped data rows: %d.", nrow(final_data)))
  
  result <- list(
    data = final_data,
    data_type = "protein",
    column_mapping = list(
      protein_col = "Protein.Ids",
      run_col = "Run",
      quantity_col = "Abundance",
      batch_col = if("Batch" %in% names(final_data)) "Batch" else NULL
    )
  )
  # Only a zip or a table with several plexes has a batch to report.
  if (length(plex_info)) result$tmt_plexes <- plex_info
  if (length(unused_plexes)) result$tmt_unused_plexes <- unused_plexes
  if (length(left_out) || length(kept_unnamed)) {
    result$import_options <- pdTmtChannelRecord(unread_channels, kept_unnamed, left_out)
  }
  # The answer that the repeated names are different samples is kept with the import.
  if (repeats_read) {
    result$import_options <- c(result$import_options %||% list(format = "pd_tmt"),
      list(repeated_plexes_choice = repeated_plexes))
  }
  
  return(result)
}

# ----------------------------------------------------------------------------
# PSM export: roll-up of peptide-spectrum matches into protein values (KIT-302)
# ----------------------------------------------------------------------------
# The rule is KIT-162 section 5.1 (R1 to R11) inside the package; R6 (the study-specific UPS spike-in consistency step)
# is not part of the importer. R2 to R7 run on the structural columns, R8 on the reporter values of the matches left,
# and R9 is `rowsum()` in R over those matches in file order (a double-precision running sum, as the reference script).
PD_PSM_XLSX_MAX_BYTES <- 25 * 1024^2
PD_PSM_STEPS <- c("matches_in", "removed_r2_q_above", "removed_r2_no_q", "removed_r3_rejected", "removed_r4_shared",
    "removed_r5_different_accessions", "removed_r5_same_accession", "removed_r7_interference",
    "removed_r8_channel_missing", "matches_kept", "proteins_out", "matches_per_protein_median",
    "matches_per_protein_min")
PD_PSM_REMOVAL_STEPS <- c("removed_r2_q_above", "removed_r2_no_q", "removed_r3_rejected", "removed_r4_shared",
    "removed_r5_different_accessions", "removed_r5_same_accession", "removed_r7_interference")

#' The size above which a PSM `.xlsx` is refused (a function so that a test can lower it).
#' @noRd
pdPsmXlsxMaxBytes <- function() PD_PSM_XLSX_MAX_BYTES

#' @noRd
stopPdPsmXlsxTooLarge <- function(path) {
    rlang::abort(paste0("This Excel file is larger than 25 MB, which is too large to read as a peptide-spectrum ",
        "match table (", basename(path), "). In Proteome Discoverer, export the PSMs table as tab-separated text ",
        "and import that file instead."), class = "prot_import_psm_xlsx_too_large", call = NULL)
}

#' @noRd
stopPdPsmRollupUnused <- function() {
    rlang::abort(paste0("The roll-up options (psm_rollup) were given but this file is a protein table, which is not ",
        "rolled up. Import it without them."), class = "prot_import_psm_rollup_unused", call = NULL)
}

#' Validate the confirmed roll-up options and fill the defaults. Every refusal is classed and in plain words.
#' @param rollup NULL (refused) or the `psm_rollup` list.
#' @noRd
resolvePdPsmOptions <- function(rollup) {
    if (is.null(rollup)) {
        rlang::abort(paste0("This file is a peptide-spectrum match table. Pass the roll-up options (psm_rollup) to ",
            "confirm how the matches are combined, or import a protein table."),
            class = "prot_import_psm_unconfirmed", call = NULL)
    }
    refuse <- function(text, class = "prot_import_psm_options") rlang::abort(text, class = class, call = NULL)
    if (!is.list(rollup) || is.data.frame(rollup)) refuse("The roll-up options must be given as a list.")
    unknown <- setdiff(names(rollup), c("q_threshold", "interference_cut", "mapping"))
    if (length(unknown)) {
        refuse(paste0("Unknown roll-up option: ", paste(unknown, collapse = ", "),
            ". The options are q_threshold, interference_cut and mapping."))
    }
    q_threshold <- rollup$q_threshold %||% 0.01
    if (!(is.numeric(q_threshold) && length(q_threshold) == 1L && !is.na(q_threshold) && q_threshold > 0 &&
        q_threshold <= 1)) {
        refuse("The confidence cut-off (the largest q-value kept) must be one number above 0 and at most 1.")
    }
    interference_cut <- rollup$interference_cut
    if (!is.null(interference_cut) &&
        !(is.numeric(interference_cut) && length(interference_cut) == 1L && interference_cut %in% c(50, 30))) {
        refuse("The isolation interference cut must be 50 or 30 (per cent), or left out.")
    }
    mapping <- rollup$mapping
    if (!is.null(mapping) && !(is.data.frame(mapping) && all(c("spectrum_file", "plex") %in% names(mapping)))) {
        refuse(paste0("The table that says which spectrum files belong together needs the columns spectrum_file and ",
            "plex."), class = "prot_import_psm_mapping")
    }
    list(q_threshold = q_threshold, interference_cut = interference_cut, mapping = mapping)
}

#' One in-process DuckDB connection with explicit threads and memory (the saved-table codec's precedent). The roll-up's
#' connection may spill to a temporary folder, so that a large file is bounded by the limit and not by the memory; the
#' count connection holds nothing and does not spill.
#' @param spill A folder DuckDB may write temporary files to, or NULL.
#' @noRd
openPdPsmConnection <- function(spill = NULL) {
    config <- if (is.null(spill)) list(temp_directory = "") else list(temp_directory = spill)
    connection <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE, config = config), dbdir = ":memory:")
    DBI::dbExecute(connection, "SET memory_limit = '1GB'")
    DBI::dbExecute(connection, "SET threads = 2")
    connection
}

#' One DuckDB connection for a whole import, with one spill folder (K302I-13): the members of a zip are tables of this
#' connection, so the memory limit is held once and not once for each member.
#' @return A list: `connection` and `close()`.
#' @noRd
openPdPsmSession <- function() {
    spill <- tempfile("psm-spill-")
    dir.create(spill)
    connection <- openPdPsmConnection(spill)
    closed <- FALSE
    list(connection = connection, close = function() {
        if (!closed) {
            DBI::dbDisconnect(connection, shutdown = TRUE)
            unlink(path.expand(as.character(spill)), recursive = TRUE, expand = FALSE)
        }
        closed <<- TRUE
        invisible(NULL)
    })
}

#' The CSV reader call of one PSM text file: every column read as text, quotes removed.
#' @noRd
pdPsmReadCsvSql <- function(connection, path) {
    first <- readLines(path, n = 1L, warn = FALSE)
    delim <- if (grepl("\t", first, fixed = TRUE)) "\t" else ","
    paste0("read_csv(", DBI::dbQuoteString(connection, duckDbLiteralPath(path)), ", delim = ", DBI::dbQuoteString(connection, delim),
        ", quote = '\"', header = true, all_varchar = true, hive_partitioning = false)")
}

#' The number of matches and of distinct spectrum files of one PSM file (aggregate counts only).
#' @return c(matches, spectrum_files); NA for an .xlsx above the size cap.
#' @noRd
countPdPsmFile <- function(path) {
    header <- readPdTableHeader(path)
    column <- header[normalizePdHeaderNames(header) == "spectrum file"][[1L]]
    if (tolower(tools::file_ext(path)) == "xlsx") {
        if (file.size(path) > pdPsmXlsxMaxBytes()) return(c(matches = NA_real_, spectrum_files = NA_real_))
        files <- readxl::read_excel(path, col_types = "text")[[column]]
        return(c(matches = length(files), spectrum_files = length(unique(files))))
    }
    connection <- openPdPsmConnection()
    on.exit(DBI::dbDisconnect(connection, shutdown = TRUE), add = TRUE)
    counts <- DBI::dbGetQuery(connection, paste0("SELECT count(*) AS matches, count(DISTINCT ",
        DBI::dbQuoteIdentifier(connection, column), ") AS spectrum_files FROM ", pdPsmReadCsvSql(connection, path)))
    c(matches = as.numeric(counts$matches), spectrum_files = as.numeric(counts$spectrum_files))
}

#' The record of the user's choice about channels that could not be read, kept with the import.
#' @noRd
pdTmtChannelRecord <- function(choice, kept_unnamed, left_out) {
    list(format = "pd_tmt", unread_channels_choice = choice, channels_kept_without_sample_name = as.list(kept_unnamed),
        channels_left_out = left_out)
}

#' Read one PSM file into DuckDB and apply the roll-up's row rules there (KIT-302, KIT-162 section 5.1, VAL-606 D2).
#'
#' A text file is read by DuckDB, every column as text, with a stored row-order key (`row_number() OVER ()`, which DuckDB
#' documents as turning the original row order into a column when `preserve_insertion_order` is on, its default); an
#' .xlsx file below the size cap is read with readxl and written to the same table. `classify()` then applies R2 to R7
#' in SQL (the Percolator q-value, rejected, one protein only, one identification for each spectrum, the optional
#' isolation interference cut) and returns only the count of each removal for each plex. `fetch()` returns the
#' accessions and reporter text of the matches that are left, one plex at a time, in file order; R applies R8 (the
#' KIT-102 text check and R's own number reading, so that the values are those of the pinned script) and R9 (`rowsum()`)
#' to them. What R holds is one plex of kept matches at a time; the file stays in DuckDB, which spills to disk above its
#' memory limit.
#' @param path The PSM file.
#' @param extra_columns Further columns carried beside the key (the scale harness checks the order with one).
#' @param session The import's connection (`openPdPsmSession()`), shared by the members of a zip; NULL opens one for this
#'   file alone, which `close()` then closes.
#' @param id The member's number, which names its tables in a shared connection.
#' @return A list: `spectrum_files` (distinct, in file order), `channels`, `has_q`, `has_interference`, `classify(plexmap,
#'   options)`, `fetch(plex)`, `fetch_all()`, `extra_by_rn()`, `close()`.
#' @noRd
loadPdPsmTable <- function(path, extra_columns = character(), session = NULL, id = 1L, unread_channels = NULL) {
    header <- readPdTableHeader(path)
    normalized <- normalizePdHeaderNames(header)
    raw <- function(name) if (name %in% normalized) header[[match(name, normalized)]] else NA_character_
    if (!"percolator q-value" %in% normalized && "q-value" %in% normalized) {
        rlang::abort(paste0("This peptide-spectrum match table has a 'q-Value' column but no 'Percolator q-Value' column ",
            "(", basename(path), "). The matches are filtered on the Percolator q-value: export the PSMs table with that column."),
            class = "prot_import_psm_incomplete", call = NULL)
    }
    reporter_index <- which(grepl(PD_PSM_REPORTER_PATTERN, normalized))
    unread <- header[grepl("^abundance: ", normalized) & !grepl(PD_PSM_REPORTER_PATTERN, normalized)]
    if (length(unread) && (is.null(unread_channels) || !length(reporter_index))) {
        rlang::abort(paste0(length(unread), " 'Abundance:' column(s) in ", basename(path), " could not be read as a TMT ",
            "channel: ", paste0("'", unread, "'", collapse = ", "), ". Columns that could be read: ",
            if (length(reporter_index)) paste0("'", header[reporter_index], "'", collapse = ", ") else "none",
            ". A heading like 'Abundance: 127N' is expected. In Proteome Discoverer, export the PSMs table again."),
            class = "prot_import_psm_incomplete", call = NULL)
    }
    reporter_raw <- header[reporter_index]
    channels <- toupper(sub("^abundance: ", "", normalized[reporter_index]))
    wanted <- c(spectrum_file = raw("spectrum file"), first_scan = raw("first scan"), ambiguity = raw("psm ambiguity"),
        n_proteins = raw("# proteins"), accession = raw("protein accessions"), q = raw("percolator q-value"),
        interference = raw("isolation interference [%]"))
    present <- !is.na(wanted)
    reporter_alias <- paste0("a", seq_along(reporter_raw))
    extra_alias <- paste0("x", seq_along(extra_columns))
    owns_session <- is.null(session)
    if (owns_session) session <- openPdPsmSession()
    connection <- session$connection
    psm_table <- paste0("psm_", id)
    plexmap_table <- paste0("plexmap_", id)
    stage_table <- paste0("stage_", id)
    close <- function() {
        if (owns_session) session$close() else {
            try(for (name in c(psm_table, plexmap_table, stage_table))
                DBI::dbExecute(connection, paste0("DROP TABLE IF EXISTS ", name)), silent = TRUE)
        }
        invisible(NULL)
    }
    quote_id <- function(x) as.character(DBI::dbQuoteIdentifier(connection, x))
    refuse_read <- function(e) {
        close()
        text <- conditionMessage(e)
        rlang::abort(paste0("The peptide-spectrum match file (", basename(path), ") could not be read",
            if (grepl("memory", text, ignore.case = TRUE)) " with the memory available" else "", ". ",
            "In Proteome Discoverer, export the PSMs table again as tab-separated text. The reader said: ", text),
            class = "prot_import_psm_read", call = NULL)
    }
    if (tolower(tools::file_ext(path)) == "xlsx") {
        if (file.size(path) > pdPsmXlsxMaxBytes()) {
            close()
            stopPdPsmXlsxTooLarge(path)
        }
        tryCatch({
            frame <- as.data.frame(readxl::read_excel(path, col_types = "text"), stringsAsFactors = FALSE)
            table <- data.frame(rn = seq_len(nrow(frame)), stringsAsFactors = FALSE)
            for (name in names(wanted)) {
                table[[name]] <- if (present[[name]]) as.character(frame[[wanted[[name]]]]) else rep(NA_character_, nrow(frame))
            }
            table$spectrum_file[is.na(table$spectrum_file)] <- ""
            table$accession[is.na(table$accession)] <- ""
            for (j in seq_along(reporter_raw)) table[[reporter_alias[[j]]]] <- as.character(frame[[reporter_raw[[j]]]])
            for (j in seq_along(extra_columns)) table[[extra_alias[[j]]]] <- as.character(frame[[extra_columns[[j]]]])
            DBI::dbWriteTable(connection, psm_table, table)
        }, error = refuse_read)
    } else {
        selected <- c("CAST(row_number() OVER () AS INTEGER) AS rn",
            vapply(names(wanted), function(name) {
                if (!present[[name]]) return(paste0("CAST(NULL AS VARCHAR) AS ", name))
                column <- quote_id(wanted[[name]])
                if (name %in% c("spectrum_file", "accession")) paste0("COALESCE(", column, ", '') AS ", name) else
                    paste0(column, " AS ", name)
            }, character(1)),
            paste0(quote_id(reporter_raw), " AS ", reporter_alias),
            if (length(extra_columns)) paste0(quote_id(extra_columns), " AS ", extra_alias))
        tryCatch(DBI::dbExecute(connection, paste0("CREATE TABLE ", psm_table, " AS SELECT ", paste(selected, collapse = ", "),
            " FROM ", pdPsmReadCsvSql(connection, path))), error = refuse_read)
    }
    spectrum_files <- DBI::dbGetQuery(connection, paste0("SELECT spectrum_file FROM ", psm_table,
        " GROUP BY spectrum_file ORDER BY min(rn)"))[[1L]]
    classify <- function(plexmap, options) {
        DBI::dbWriteTable(connection, plexmap_table, data.frame(spectrum_file = plexmap$spectrum_file,
            plex = as.integer(plexmap$plex), stringsAsFactors = FALSE), temporary = TRUE, overwrite = TRUE)
        has_q <- present[["q"]]
        cut <- if (is.null(options$interference_cut)) "CAST(NULL AS DOUBLE)" else format(options$interference_cut)
        # The threshold goes in as text cast to DOUBLE: 17 significant digits give back the same double (K302I-14).
        threshold <- paste0("CAST('", sprintf("%.17g", options$q_threshold), "' AS DOUBLE)")
        sql <- paste0("
CREATE OR REPLACE TEMPORARY TABLE ", stage_table, " AS
WITH base AS (
  SELECT p.rn, m.plex, p.spectrum_file AS sf, p.first_scan AS fs, p.accession AS acc, p.ambiguity AS amb,
         TRY_CAST(p.q AS DOUBLE) AS q, TRY_CAST(p.interference AS DOUBLE) AS interf, TRY_CAST(p.n_proteins AS INTEGER) AS np
  FROM ", psm_table, " p JOIN ", plexmap_table, " m ON p.spectrum_file = m.spectrum_file),
s1 AS (
  SELECT *, CASE
      WHEN ", tolower(has_q), " AND q IS NOT NULL AND q > ", threshold, " THEN 'removed_r2_q_above'
      WHEN ", tolower(has_q), " AND q IS NULL THEN 'removed_r2_no_q'
      WHEN amb = 'Rejected' THEN 'removed_r3_rejected'
      WHEN NOT (COALESCE(np = 1, FALSE) AND acc <> '' AND strpos(acc, ';') = 0) THEN 'removed_r4_shared'
    END AS reason FROM base),
g AS (SELECT sf, fs, count(*) AS n_psm, count(DISTINCT acc) AS n_acc FROM s1 WHERE reason IS NULL GROUP BY sf, fs),
s2 AS (
  SELECT s1.*, CASE WHEN s1.reason IS NULL AND g.n_psm > 1 AND g.n_acc > 1 THEN 'removed_r5_different_accessions'
                    ELSE s1.reason END AS reason2
  FROM s1 LEFT JOIN g ON s1.sf = g.sf AND s1.fs IS NOT DISTINCT FROM g.fs),
s3 AS (
  SELECT *, CASE WHEN reason2 IS NULL AND row_number() OVER (PARTITION BY sf, fs, reason2 IS NULL ORDER BY rn) > 1
                   THEN 'removed_r5_same_accession' ELSE reason2 END AS reason3
  FROM s2)
SELECT rn, plex, CASE WHEN reason3 IS NULL AND ", cut, " IS NOT NULL AND (interf IS NULL OR interf > ", cut, ")
                      THEN 'removed_r7_interference' ELSE reason3 END AS reason FROM s3")
        tryCatch(DBI::dbExecute(connection, sql), error = refuse_read)
        DBI::dbGetQuery(connection, paste0("SELECT plex, reason, count(*) AS n FROM ", stage_table,
            " GROUP BY plex, reason"))
    }
    fetch <- function(plex) {
        out <- DBI::dbGetQuery(connection, paste0("SELECT p.accession, ", paste0("p.", reporter_alias, collapse = ", "),
            " FROM ", psm_table, " p JOIN ", stage_table, " s ON p.rn = s.rn WHERE s.reason IS NULL AND s.plex = ", as.integer(plex),
            " ORDER BY p.rn"))
        names(out) <- c("accession", reporter_raw)
        out
    }
    # Every row's reporter text, in file order (only the identity harness reads the whole file this way).
    fetch_all <- function() {
        out <- DBI::dbGetQuery(connection, paste0("SELECT ", paste(reporter_alias, collapse = ", "),
            " FROM ", psm_table, " ORDER BY rn"))
        names(out) <- reporter_raw
        out
    }
    extra_by_rn <- function() {
        out <- DBI::dbGetQuery(connection, paste0("SELECT rn, ", paste(extra_alias, collapse = ", "),
            " FROM ", psm_table, " ORDER BY rn"))
        names(out) <- c("rn", extra_columns)
        out
    }
    # The columns left out by the caller's choice, with the number of matches that have a value in each.
    left_out <- if (length(unread)) {
        counted <- if (tolower(tools::file_ext(path)) == "xlsx") {
            frame <- readxl::read_excel(path, col_types = "text")
            c(rows = nrow(frame), vapply(unread, function(column) pdTmtRowsWithValues(frame[[column]]), numeric(1)))
        } else {
            unlist(DBI::dbGetQuery(connection, paste0("SELECT count(*) AS rows, ", paste0(
                "count(*) FILTER (WHERE TRY_CAST(", quote_id(unread), " AS DOUBLE) <> 0) AS v", seq_along(unread),
                collapse = ", "), " FROM ", pdPsmReadCsvSql(connection, path))))
        }
        pdTmtLeftOutRows(basename(path), unread, rep(FALSE, length(unread)), counted[-1L], counted[[1L]])
    } else list()
    list(left_out = left_out, spectrum_files = spectrum_files, channels = channels, has_q = present[["q"]],
        has_interference = present[["interference"]], classify = classify, fetch = fetch, fetch_all = fetch_all, extra_by_rn = extra_by_rn,
        close = close)
}

#' Roll the matches of one or more PSM files up into protein values (KIT-302, KIT-162 section 5.1).
#' @param paths One path per plex file (a single file, or the members of a zip in the importer's order).
#' @param rollup The confirmed options (`resolvePdPsmOptions`).
#' @return The importer's list with the counts in `psm_rollup`.
#' @noRd
importPdPsmFiles <- function(paths, rollup, unread_channels = NULL) {
    options <- resolvePdPsmOptions(rollup)
    log_info(sprintf("Peptide-spectrum match export: %d file(s), rolling matches up into protein values", length(paths)))
    tables <- vector("list", length(paths))
    session <- openPdPsmSession()
    on.exit(session$close(), add = TRUE)
    for (i in seq_along(paths)) tables[[i]] <- loadPdPsmTable(paths[[i]], session = session, id = i,
        unread_channels = unread_channels)
    channels <- tables[[1L]]$channels
    if (!all(vapply(tables, function(table) identical(table$channels, channels), logical(1)))) {
        rlang::abort("The files do not have the same TMT reporter channels, so they cannot be combined.",
            class = "prot_import_psm_incomplete", call = NULL)
    }
    has_q <- vapply(tables, function(table) table$has_q, logical(1))
    if (length(unique(has_q)) > 1L) {
        rlang::abort("Only some of the files have a 'Percolator q-Value' column. Export them all in the same way.",
            class = "prot_import_psm_incomplete", call = NULL)
    }
    has_q <- has_q[[1L]]
    if (!is.null(options$interference_cut) && !all(vapply(tables, function(table) table$has_interference, logical(1)))) {
        rlang::abort(paste0("An isolation interference cut was chosen but the file has no 'Isolation Interference [%]' ",
            "column."), class = "prot_import_psm_incomplete", call = NULL)
    }
    files <- do.call(rbind, lapply(seq_along(tables), function(i) data.frame(member = i,
        spectrum_file = tables[[i]]$spectrum_files, stringsAsFactors = FALSE)))

    # R1: plex assignment. One plex for each spectrum file of each file, unless a mapping table says otherwise.
    mapping <- options$mapping
    if (is.null(mapping)) {
        files$plex <- seq_len(nrow(files))
    } else {
        mapping <- data.frame(spectrum_file = as.character(mapping$spectrum_file), plex = as.character(mapping$plex),
            stringsAsFactors = FALSE)
        if (anyDuplicated(mapping$spectrum_file)) {
            rlang::abort(paste0("The mapping table names the spectrum file '",
                mapping$spectrum_file[anyDuplicated(mapping$spectrum_file)], "' more than once."),
                class = "prot_import_psm_mapping", call = NULL)
        }
        unmapped <- setdiff(unique(files$spectrum_file), mapping$spectrum_file)
        if (length(unmapped)) {
            rlang::abort(paste0("The mapping table does not list the spectrum file '", unmapped[[1L]], "' (",
                length(unmapped), " missing). Every spectrum file in the data needs a plex."),
                class = "prot_import_psm_mapping", call = NULL)
        }
        unknown <- setdiff(mapping$spectrum_file, files$spectrum_file)
        if (length(unknown)) {
            rlang::abort(paste0("The mapping table names the spectrum file '", unknown[[1L]], "', which is not in the ",
                "data. The table may be for another file."), class = "prot_import_psm_mapping", call = NULL)
        }
        files$plex <- match(mapping$plex[match(files$spectrum_file, mapping$spectrum_file)], unique(mapping$plex))
    }
    n_plex <- max(files$plex, 0L)
    labels <- paste0("b", seq_len(n_plex))
    # R2 to R7 run in DuckDB, in each file; what comes back is the count of each removal for each plex.
    tallies <- lapply(seq_along(tables), function(i) {
        in_file <- files[files$member == i, , drop = FALSE]
        tables[[i]]$classify(in_file, options)
    })
    tally <- function(step) {
        out <- numeric(n_plex)
        for (counted in tallies) {
            rows <- if (identical(step, "matches_in")) counted else counted[counted$reason %in% step, , drop = FALSE]
            if (nrow(rows)) {
                add <- tapply(as.numeric(rows$n), rows$plex, sum)
                out[as.integer(names(add))] <- out[as.integer(names(add))] + as.numeric(add)
            }
        }
        out
    }
    removed <- stats::setNames(lapply(PD_PSM_REMOVAL_STEPS, tally), PD_PSM_REMOVAL_STEPS)
    matches_in <- tally("matches_in")

    # R8 and R9, one plex at a time: the matches that are left reach R in file order; every reporter channel must be
    # present and above 0 (the quantity text check of KIT-102 runs first), and the protein value of each channel is the
    # sum of the kept matches (`rowsum()`, in file order, as the pinned script does).
    pieces <- vector("list", n_plex)
    proteins_out <- integer(n_plex)
    kept_n <- numeric(n_plex)
    channel_missing <- numeric(n_plex)
    per_protein <- vector("list", n_plex)
    accessions_out <- character()
    for (k in seq_len(n_plex)) {
        accessions <- character()
        values <- NULL
        for (i in unique(files$member[files$plex == k])) {
            fetched <- tables[[i]]$fetch(k)
            if (!nrow(fetched)) next
            reporter_values <- fetched[, -1L, drop = FALSE]
            numeric_values <- as.matrix(checkProtImportQuantityColumns(reporter_values, names(reporter_values), paths[[i]]))
            accessions <- c(accessions, fetched$accession)
            values <- rbind(values, numeric_values)
        }
        if (is.null(values)) next
        positive <- !is.na(values) & values > 0
        complete <- rowSums(positive) == length(channels)
        channel_missing[[k]] <- sum(!complete)
        kept_n[[k]] <- sum(complete)
        if (!any(complete)) next
        sums <- rowsum(values[complete, , drop = FALSE], accessions[complete])
        proteins_out[[k]] <- nrow(sums)
        per_protein[[k]] <- as.integer(table(accessions[complete]))
        accessions_out <- c(accessions_out, rownames(sums))
        pieces[[k]] <- data.frame(Protein.Ids = rep(rownames(sums), times = length(channels)),
            Run = rep(paste0("b", k, "_", channels), each = nrow(sums)), Abundance = as.vector(sums),
            Batch = paste0("b", k), stringsAsFactors = FALSE)
    }
    long <- if (any(!vapply(pieces, is.null, logical(1)))) do.call(rbind, pieces) else
        data.frame(Protein.Ids = character(), Run = character(), Abundance = numeric(), Batch = character(),
            stringsAsFactors = FALSE)
    stat <- function(values, f) if (length(values)) f(values) else NA_real_
    by_plex <- c(list(matches_in = matches_in), removed, list(removed_r8_channel_missing = channel_missing,
        matches_kept = kept_n, proteins_out = proteins_out,
        matches_per_protein_median = vapply(per_protein, stat, numeric(1), f = stats::median),
        matches_per_protein_min = vapply(per_protein, stat, numeric(1), f = min)))
    all_counts <- unlist(per_protein)
    totals <- vapply(by_plex[c("matches_in", PD_PSM_REMOVAL_STEPS, "removed_r8_channel_missing", "matches_kept")], sum,
        numeric(1))
    totals <- c(totals, proteins_out = length(unique(accessions_out)),
        matches_per_protein_median = stat(all_counts, stats::median), matches_per_protein_min = stat(all_counts, min))
    counts <- data.frame(plex = rep(c(labels, "total"), each = length(PD_PSM_STEPS)),
        step = rep(PD_PSM_STEPS, times = n_plex + 1L),
        n = unlist(lapply(c(seq_len(n_plex), 0L), function(k) vapply(PD_PSM_STEPS, function(step)
            if (k == 0L) as.numeric(totals[[step]]) else as.numeric(by_plex[[step]][[k]]), numeric(1)))),
        stringsAsFactors = FALSE, row.names = NULL)
    plex_info <- if (n_plex > 1L) lapply(seq_len(n_plex), function(k) list(batch = labels[[k]],
        file = paste(unique(files$spectrum_file[files$plex == k]), collapse = ", "), plex = NA_character_,
        samples = channels))
    echoed <- list(q_threshold = options$q_threshold, q_column_present = has_q,
        interference_cut = options$interference_cut %||% NA_real_,
        plex_assignment = if (is.null(mapping)) "one plex for each spectrum file" else "mapping table",
        completeness = "all reporter channels present and above 0", matches_used = "one protein per match, unique only")
    if (!is.null(mapping)) echoed$mapping <- mapping
    result <- list(
        data = dplyr::as_tibble(long),
        data_type = "protein",
        column_mapping = list(protein_col = "Protein.Ids", run_col = "Run", quantity_col = "Abundance",
            batch_col = "Batch"),
        psm_rollup = list(options = echoed, counts = counts)
    )
    result$tmt_plexes <- plex_info
    left_out <- unlist(lapply(tables, function(table) table$left_out), recursive = FALSE)
    if (length(left_out)) result$import_options <- pdTmtChannelRecord(unread_channels, character(0), left_out)
    result
}
