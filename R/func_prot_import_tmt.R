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
importProteomeDiscovererTMTData <- function(filepath, psm_rollup = NULL) {
  log_info(paste("Starting Proteome Discoverer TMT import from:", filepath))
  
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

    normalize_pd_abundance_name <- function(x) {
      ifelse(
        grepl("^Abundance: ", x),
        gsub("Abundance: F[0-9]+: ([0-9]+[A-Z]?), (.+)", "\\1_\\2", x),
        sub("^Abundance\\.", "", x)
      )
    }

    abundance_cols_raw <- names(data)[grepl("^Abundance: |^Abundance\\.", names(data))]
    normalized_abundance_names <- normalize_pd_abundance_name(abundance_cols_raw)
    duplicate_abundance_names <- unique(normalized_abundance_names[duplicated(normalized_abundance_names)])
    if (length(duplicate_abundance_names) > 0L) {
      stop(
        "Duplicate TMT reporter channel/sample names after normalization: ",
        paste(duplicate_abundance_names, collapse = ", "),
        ". Rename colliding abundance columns before import.",
        call. = FALSE
      )
    }
    
    # Rename columns to be unique BEFORE pivoting
    if (!is.null(batch_name)) {
      data <- data |>
        dplyr::rename_with(
          ~ paste(
              batch_name, 
              normalize_pd_abundance_name(.x),
              sep = "_"
            ),
          .cols = tidyselect::matches("^Abundance: |^Abundance\\.")
        )
    } else {
        # Fallback for single file without a batch name
        data <- data |>
        dplyr::rename_with(
          normalize_pd_abundance_name,
          .cols = tidyselect::matches("^Abundance: |^Abundance\\.")
        )
    }

    # Validate abundance columns exist after renaming
    # FIXED: Store the exact column names that were renamed, not a pattern match
    if (!is.null(batch_name)) {
      # Columns should start with batch_name followed by the pattern
      abundance_cols <- names(data)[grepl(paste0("^", batch_name, "_[0-9]+"), names(data))]
    } else {
      # For single files, columns should match the direct gsub pattern
      abundance_cols <- names(data)[grepl("^[0-9]+[A-Z]?(_|$)", names(data))]
    }
    
    if (length(abundance_cols) == 0) {
      message(sprintf("      ERROR: No abundance columns found after renaming"))
      message(sprintf("      Batch name: %s", ifelse(is.null(batch_name), "NULL", batch_name)))
      message(sprintf("      All column names: %s", paste(names(data), collapse = ", ")))
      stop("No abundance columns found after renaming in file: ", basename(file_path), 
           ". The column naming pattern may not match expected TMT format.", call. = FALSE)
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
    
    if (!is.null(batch_name)) {
      long_data$Batch <- batch_name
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
      on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
      return(importPdPsmFiles(files_to_process, psm_rollup))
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
      stop(e)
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
    
    unlink(temp_dir, recursive = TRUE)
    
    final_data <- all_data
    
  } else {
    message(sprintf("   Condition FALSE: File is NOT a ZIP archive"))
    # Process a single non-zip file
    if (identical(pdTableKind(filepath), "psm")) {
      return(importPdPsmFiles(filepath, psm_rollup))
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

#' @noRd
stopPdPsmRollupUnused <- function() {
    rlang::abort(paste0("The roll-up options (psm_rollup) were given but this file is a protein table, which is not ",
        "rolled up. Import it without them."), class = "prot_import_psm_rollup_unused", call = NULL)
}

#' Validate the confirmed roll-up options and fill the defaults.
#' @param rollup NULL (refused) or the `psm_rollup` list.
#' @noRd
resolvePdPsmOptions <- function(rollup) {
    if (is.null(rollup)) {
        rlang::abort(paste0("This file is a peptide-spectrum match table. Pass the roll-up options (psm_rollup) to ",
            "confirm how the matches are combined, or import a protein table."),
            class = "prot_import_psm_unconfirmed", call = NULL)
    }
    checkmate::assert_list(rollup)
    q_threshold <- rollup$q_threshold %||% 0.01
    checkmate::assert_number(q_threshold, lower = 0, upper = 1)
    if (q_threshold <= 0) checkmate::assert_number(q_threshold, lower = 1e-12, upper = 1)
    interference_cut <- rollup$interference_cut
    checkmate::assert_choice(interference_cut, c(50, 30), null.ok = TRUE)
    mapping <- rollup$mapping
    checkmate::assert_data_frame(mapping, null.ok = TRUE)
    if (!is.null(mapping)) checkmate::assert_names(names(mapping), must.include = c("spectrum_file", "plex"))
    list(q_threshold = q_threshold, interference_cut = interference_cut, mapping = mapping)
}

#' @noRd
openPdPsmConnection <- function() {
    connection <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE, config = list(temp_directory = "")),
        dbdir = ":memory:")
    DBI::dbExecute(connection, "SET memory_limit = '1GB'")
    DBI::dbExecute(connection, "SET threads = 2")
    connection
}

#' The CSV reader call of one PSM text file: every column read as text, quotes removed.
#' @noRd
pdPsmReadCsvSql <- function(connection, path) {
    first <- readLines(path, n = 1L, warn = FALSE)
    delim <- if (grepl("\t", first, fixed = TRUE)) "\t" else ","
    paste0("read_csv(", DBI::dbQuoteString(connection, path), ", delim = ", DBI::dbQuoteString(connection, delim),
        ", quote = '\"', header = true, all_varchar = true)")
}

#' The number of matches and of distinct spectrum files of one PSM file (aggregate counts only).
#' @return c(matches, spectrum_files).
#' @noRd
countPdPsmFile <- function(path) {
    header <- readPdTableHeader(path)
    column <- header[normalizePdHeaderNames(header) == "spectrum file"][[1L]]
    if (tolower(tools::file_ext(path)) == "xlsx") {
        if (file.size(path) > PD_PSM_XLSX_MAX_BYTES) return(c(matches = NA_real_, spectrum_files = NA_real_))
        files <- readxl::read_excel(path, col_types = "text")[[column]]
        return(c(matches = length(files), spectrum_files = length(unique(files))))
    }
    connection <- openPdPsmConnection()
    on.exit(DBI::dbDisconnect(connection, shutdown = TRUE), add = TRUE)
    counts <- DBI::dbGetQuery(connection, paste0("SELECT count(*) AS matches, count(DISTINCT ",
        DBI::dbQuoteIdentifier(connection, column), ") AS spectrum_files FROM ", pdPsmReadCsvSql(connection, path)))
    c(matches = as.numeric(counts$matches), spectrum_files = as.numeric(counts$spectrum_files))
}

#' Read the columns the roll-up needs of one PSM file, in file order.
#'
#' A text file is read by DuckDB with a stored row-order key (`row_number() OVER ()`, which DuckDB documents as turning
#' the original row order into a column when `preserve_insertion_order` is on, its default); an .xlsx file below
#' `PD_PSM_XLSX_MAX_BYTES` is read with readxl. Only the structural columns come back at once; the reporter values of the
#' matches that are left are fetched by `fetch()`.
#' @param path The PSM file.
#' @param extra_columns Further columns carried beside the key (the scale harness checks the order with one).
#' @return A list: `structure`, `channels`, `has_q`, `has_interference`, `fetch(rn)`, `close()`, `extra`.
#' @noRd
loadPdPsmTable <- function(path, extra_columns = character()) {
    header <- readPdTableHeader(path)
    normalized <- normalizePdHeaderNames(header)
    raw <- function(name) if (name %in% normalized) header[[match(name, normalized)]] else NA_character_
    if (!"percolator q-value" %in% normalized && "q-value" %in% normalized) {
        rlang::abort(paste0("This peptide-spectrum match table has a 'q-Value' column but no 'Percolator q-Value' column ",
            "(", basename(path), "). The matches are filtered on the Percolator q-value: export the PSMs table with that column."),
            class = "prot_import_psm_incomplete", call = NULL)
    }
    reporter_index <- which(grepl(PD_PSM_REPORTER_PATTERN, normalized))
    reporter_raw <- header[reporter_index]
    channels <- toupper(sub("^abundance: ", "", normalized[reporter_index]))
    wanted <- c(spectrum_file = raw("spectrum file"), first_scan = raw("first scan"), ambiguity = raw("psm ambiguity"),
        n_proteins = raw("# proteins"), accession = raw("protein accessions"), q = raw("percolator q-value"),
        interference = raw("isolation interference [%]"))
    present <- !is.na(wanted)
    structure_columns <- function(frame) {
        pick <- function(name) if (present[[name]]) as.character(frame[[name]]) else rep(NA_character_, nrow(frame))
        accession <- pick("accession")
        accession[is.na(accession)] <- ""
        spectrum_file <- pick("spectrum_file")
        spectrum_file[is.na(spectrum_file)] <- ""
        data.frame(rn = seq_len(nrow(frame)), spectrum_file = spectrum_file, first_scan = pick("first_scan"),
            ambiguity = pick("ambiguity"), n_proteins = suppressWarnings(as.integer(pick("n_proteins"))),
            accession = accession, q = suppressWarnings(as.numeric(pick("q"))),
            interference = suppressWarnings(as.numeric(pick("interference"))), stringsAsFactors = FALSE)
    }
    if (tolower(tools::file_ext(path)) == "xlsx") {
        if (file.size(path) > PD_PSM_XLSX_MAX_BYTES) {
            rlang::abort(paste0("This Excel file is larger than 25 MB, which is too large to read as a peptide-spectrum ",
                "match table (", basename(path), "). In Proteome Discoverer, export the PSMs table as tab-separated text ",
                "and import that file instead."), class = "prot_import_psm_xlsx_too_large", call = NULL)
        }
        frame <- as.data.frame(readxl::read_excel(path, col_types = "text"), stringsAsFactors = FALSE)
        names(frame)[match(wanted[present], names(frame))] <- names(wanted)[present]
        return(list(structure = structure_columns(frame), channels = channels, has_q = present[["q"]],
            has_interference = present[["interference"]],
            fetch = function(rn) {
                out <- frame[rn, reporter_raw, drop = FALSE]
                names(out) <- reporter_raw
                out
            },
            close = function() invisible(NULL), extra = NULL))
    }
    connection <- openPdPsmConnection()
    quote_id <- function(x) as.character(DBI::dbQuoteIdentifier(connection, x))
    reporter_alias <- paste0("a", seq_along(reporter_raw))
    extra_alias <- paste0("x", seq_along(extra_columns))
    selected <- c("CAST(row_number() OVER () AS INTEGER) AS rn",
        paste0(quote_id(wanted[present]), " AS ", names(wanted)[present]),
        paste0(quote_id(reporter_raw), " AS ", reporter_alias),
        if (length(extra_columns)) paste0(quote_id(extra_columns), " AS ", extra_alias))
    closed <- FALSE
    close <- function() {
        if (!closed) DBI::dbDisconnect(connection, shutdown = TRUE)
        closed <<- TRUE
        invisible(NULL)
    }
    tryCatch({
        DBI::dbExecute(connection, paste0("CREATE TABLE psm AS SELECT ", paste(selected, collapse = ", "), " FROM ",
            pdPsmReadCsvSql(connection, path)))
        frame <- DBI::dbGetQuery(connection, paste0("SELECT rn, ", paste(names(wanted)[present], collapse = ", "),
            " FROM psm ORDER BY rn"))
    }, error = function(e) {
        close()
        rlang::abort(paste0("Failed to read file: ", conditionMessage(e)), call = NULL)
    })
    structure <- structure_columns(frame)
    structure$rn <- frame$rn
    extra <- if (length(extra_columns)) {
        stats::setNames(DBI::dbGetQuery(connection, paste0("SELECT ", paste(extra_alias, collapse = ", "),
            " FROM psm ORDER BY rn")), extra_columns)
    }
    list(structure = structure, channels = channels, has_q = present[["q"]], has_interference = present[["interference"]],
        fetch = function(rn) {
            rn <- sort(as.integer(rn))
            DBI::dbWriteTable(connection, "kept", data.frame(rn = rn), temporary = TRUE, overwrite = TRUE)
            out <- DBI::dbGetQuery(connection, paste0("SELECT ", paste0("p.", reporter_alias, collapse = ", "),
                " FROM psm p JOIN kept k ON p.rn = k.rn ORDER BY p.rn"))
            names(out) <- reporter_raw
            out
        }, close = close, extra = extra)
}

#' Roll the matches of one or more PSM files up into protein values (KIT-302, KIT-162 section 5.1).
#' @param paths One path per plex file (a single file, or the members of a zip in the importer's order).
#' @param rollup The confirmed options (`resolvePdPsmOptions`).
#' @return The importer's list with the counts in `psm_rollup`.
#' @noRd
importPdPsmFiles <- function(paths, rollup) {
    options <- resolvePdPsmOptions(rollup)
    log_info(sprintf("Peptide-spectrum match export: %d file(s), rolling matches up into protein values", length(paths)))
    tables <- vector("list", length(paths))
    on.exit(for (table in tables) if (!is.null(table)) table$close(), add = TRUE)
    for (i in seq_along(paths)) tables[[i]] <- loadPdPsmTable(paths[[i]])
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
    s <- do.call(rbind, lapply(seq_along(tables), function(i) cbind(member = i, tables[[i]]$structure)))

    # R1: plex assignment. One plex for each spectrum file of each file, unless a mapping table says otherwise.
    mapping <- options$mapping
    if (is.null(mapping)) {
        plex_key <- paste(s$member, s$spectrum_file, sep = "\r")
        plex <- match(plex_key, unique(plex_key))
    } else {
        mapping <- data.frame(spectrum_file = as.character(mapping$spectrum_file), plex = as.character(mapping$plex),
            stringsAsFactors = FALSE)
        if (anyDuplicated(mapping$spectrum_file)) {
            rlang::abort(paste0("The mapping table names the spectrum file '",
                mapping$spectrum_file[anyDuplicated(mapping$spectrum_file)], "' more than once."),
                class = "prot_import_psm_mapping", call = NULL)
        }
        unmapped <- setdiff(unique(s$spectrum_file), mapping$spectrum_file)
        if (length(unmapped)) {
            rlang::abort(paste0("The mapping table does not list the spectrum file '", unmapped[[1L]], "' (",
                length(unmapped), " missing). Every spectrum file in the data needs a plex."),
                class = "prot_import_psm_mapping", call = NULL)
        }
        unknown <- setdiff(mapping$spectrum_file, s$spectrum_file)
        if (length(unknown)) {
            rlang::abort(paste0("The mapping table names the spectrum file '", unknown[[1L]], "', which is not in the ",
                "data. The table may be for another file."), class = "prot_import_psm_mapping", call = NULL)
        }
        plex <- match(mapping$plex[match(s$spectrum_file, mapping$spectrum_file)], unique(mapping$plex))
    }
    n_plex <- max(plex, 0L)
    labels <- paste0("b", seq_len(n_plex))

    state <- new.env(parent = emptyenv())
    state$alive <- rep(TRUE, nrow(s))
    state$removed <- list()
    drop_rows <- function(name, drop) {
        drop <- drop & state$alive
        state$removed[[name]] <- tabulate(plex[drop], nbins = n_plex)
        state$alive <- state$alive & !drop
    }
    # R2: Percolator q-value at most the threshold (inclusive); a match with no q-value cannot pass a filter on q.
    if (has_q) {
        drop_rows("removed_r2_q_above", !is.na(s$q) & s$q > options$q_threshold)
        drop_rows("removed_r2_no_q", is.na(s$q))
    } else {
        drop_rows("removed_r2_q_above", rep(FALSE, nrow(s)))
        drop_rows("removed_r2_no_q", rep(FALSE, nrow(s)))
    }
    # R3: matches marked Rejected.
    drop_rows("removed_r3_rejected", s$ambiguity %in% "Rejected")
    # R4: one protein only, and a single accession.
    drop_rows("removed_r4_shared", !(s$n_proteins %in% 1L & nzchar(s$accession) & !grepl(";", s$accession, fixed = TRUE)))
    # R5: one identification for each spectrum (file, spectrum file, first scan): different accessions drop all of them,
    # the same accession keeps the first in file order.
    spectrum_key <- paste(s$member, s$spectrum_file, s$first_scan, sep = "\r")
    alive_rows <- which(state$alive)
    key <- match(spectrum_key[alive_rows], unique(spectrum_key[alive_rows]))
    n_psm <- tabulate(key, nbins = max(c(key, 0L)))
    pair <- !duplicated(paste(key, s$accession[alive_rows], sep = "\r"))
    n_accession <- tabulate(key[pair], nbins = max(c(key, 0L)))
    conflict <- rep(FALSE, nrow(s))
    conflict[alive_rows] <- n_psm[key] > 1L & n_accession[key] > 1L
    drop_rows("removed_r5_different_accessions", conflict)
    alive_rows <- which(state$alive)
    key <- match(spectrum_key[alive_rows], unique(spectrum_key[alive_rows]))
    repeated <- rep(FALSE, nrow(s))
    repeated[alive_rows] <- duplicated(key)
    drop_rows("removed_r5_same_accession", repeated)
    # R7: optional isolation interference cut (a match with no value is dropped when a cut is on).
    if (is.null(options$interference_cut)) {
        drop_rows("removed_r7_interference", rep(FALSE, nrow(s)))
    } else {
        drop_rows("removed_r7_interference", is.na(s$interference) | s$interference > options$interference_cut)
    }
    # R8: every reporter channel of the file present and above 0 (the quantity text check of KIT-102 runs first).
    reporters <- matrix(NA_real_, nrow(s), length(channels))
    for (i in seq_along(tables)) {
        rows <- which(state$alive & s$member == i)
        if (!length(rows)) next
        fetched <- tables[[i]]$fetch(s$rn[rows])
        values <- checkProtImportQuantityColumns(fetched, names(fetched), paths[[i]])
        reporters[rows, ] <- as.matrix(values)
    }
    positive <- !is.na(reporters) & reporters > 0
    drop_rows("removed_r8_channel_missing", rowSums(positive) < length(channels))
    kept <- which(state$alive)

    # R9: the protein value of each channel in each plex is the sum of the kept matches, in file order.
    pieces <- vector("list", n_plex)
    proteins_out <- integer(n_plex)
    per_protein <- vector("list", n_plex)
    for (k in seq_len(n_plex)) {
        rows <- kept[plex[kept] == k]
        if (!length(rows)) next
        sums <- rowsum(reporters[rows, , drop = FALSE], s$accession[rows])
        proteins_out[[k]] <- nrow(sums)
        per_protein[[k]] <- as.integer(table(s$accession[rows]))
        pieces[[k]] <- data.frame(Protein.Ids = rep(rownames(sums), times = length(channels)),
            Run = rep(paste0("b", k, "_", channels), each = nrow(sums)), Abundance = as.vector(sums),
            Batch = paste0("b", k), stringsAsFactors = FALSE)
    }
    long <- if (any(!vapply(pieces, is.null, logical(1)))) do.call(rbind, pieces) else
        data.frame(Protein.Ids = character(), Run = character(), Abundance = numeric(), Batch = character(),
            stringsAsFactors = FALSE)
    stat <- function(values, f) if (length(values)) f(values) else NA_real_
    by_plex <- c(list(matches_in = tabulate(plex, nbins = n_plex)), state$removed,
        list(matches_kept = tabulate(plex[kept], nbins = n_plex), proteins_out = proteins_out,
            matches_per_protein_median = vapply(per_protein, stat, numeric(1), f = stats::median),
            matches_per_protein_min = vapply(per_protein, stat, numeric(1), f = min)))
    all_counts <- unlist(per_protein)
    totals <- vapply(by_plex[c("matches_in", names(state$removed), "matches_kept")], sum, numeric(1))
    totals <- c(totals, proteins_out = length(unique(s$accession[kept])),
        matches_per_protein_median = stat(all_counts, stats::median), matches_per_protein_min = stat(all_counts, min))
    counts <- data.frame(plex = rep(c(labels, "total"), each = length(PD_PSM_STEPS)),
        step = rep(PD_PSM_STEPS, times = n_plex + 1L),
        n = unlist(lapply(c(seq_len(n_plex), 0L), function(k) vapply(PD_PSM_STEPS, function(step)
            if (k == 0L) as.numeric(totals[[step]]) else as.numeric(by_plex[[step]][[k]]), numeric(1)))),
        stringsAsFactors = FALSE, row.names = NULL)
    echoed <- list(q_threshold = options$q_threshold, q_column_present = has_q,
        interference_cut = options$interference_cut %||% NA_real_,
        plex_assignment = if (is.null(mapping)) "one plex for each spectrum file" else "mapping table",
        completeness = "all reporter channels present and above 0", matches_used = "one protein per match, unique only")
    if (!is.null(mapping)) echoed$mapping <- mapping
    list(
        data = dplyr::as_tibble(long),
        data_type = "protein",
        column_mapping = list(protein_col = "Protein.Ids", run_col = "Run", quantity_col = "Abundance",
            batch_col = "Batch"),
        psm_rollup = list(options = echoed, counts = counts)
    )
}
