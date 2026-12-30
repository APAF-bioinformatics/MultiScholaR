# ----------------------------------------------------------------------------
# detectProteomicsFormat
# ----------------------------------------------------------------------------
#' Detect Proteomics Data Format
#' 
#' Detects the format of proteomics search results based on headers and filename
#' 
#' @param headers Character vector of column headers
#' @param filename Name of the file
#' @param preview_lines First few lines of the file
#' 
#' @return List with format and confidence score
#' @export
detectProteomicsFormat <- function(headers, filename, preview_lines = NULL) {
  # Convert to lowercase for comparison
  headers_lower <- tolower(headers)
  filename_lower <- tolower(filename)
  
  # DIA-NN detection
  diann_score <- 0
  diann_markers <- c("protein.group", "protein.ids", "protein.names", 
                     "precursor.id", "modified.sequence", "stripped.sequence",
                     "precursor.charge", "q.value", "pg.q.value", "run")
  diann_found <- sum(diann_markers %in% headers_lower)
  diann_score <- diann_found / length(diann_markers)
  if (grepl("\\.parquet$", filename_lower)) diann_score <- diann_score + 0.2
  
  # Spectronaut detection
  spectronaut_score <- 0
  spectronaut_markers <- c("pg.proteingroups", "pg.proteinaccessions", "pg.genes",
                          "eg.precursorid", "eg.modifiedsequence", "fg.charge",
                          "eg.qvalue", "pg.qvalue", "r.filename", "pg.quantity")
  spectronaut_found <- sum(spectronaut_markers %in% headers_lower)
  spectronaut_score <- spectronaut_found / length(spectronaut_markers)
  
  # FragPipe detection
  fragpipe_score <- 0
  
  # Check for key markers (flexible matching)
  has_protein_id <- any(grepl("^protein\\s+id$|^protein\\.id$|^protein_id$", headers_lower))
  has_protein <- "protein" %in% headers_lower
  has_gene <- "gene" %in% headers_lower
  has_description <- any(grepl("description", headers_lower))
  has_spectral_count <- any(grepl("spectral.*count", headers_lower))
  
  # Strong indicator: columns ending with "Intensity" (case-insensitive)
  intensity_cols <- sum(grepl("intensity$", headers_lower))
  has_intensity_cols <- intensity_cols > 0
  
  # Check for MaxLFQ Intensity columns specifically
  has_maxlfq <- any(grepl("maxlfq.*intensity$", headers_lower))
  
  # Count basic markers found
  basic_markers_found <- sum(c(has_protein_id, has_protein, has_gene, has_description, has_spectral_count))
  
  # Weighted scoring similar to TMT detection
  # Basic markers worth 40% (8% each)
  basic_score <- (basic_markers_found / 5) * 0.4
  
  # Intensity columns presence is worth 40% (strong indicator)
  intensity_score <- if (has_intensity_cols) {
    # Bonus if multiple intensity columns (typical of FragPipe)
    min(0.4, 0.3 + (min(intensity_cols, 10) / 10) * 0.1)
  } else {
    0
  }
  
  # MaxLFQ presence is worth 20% (very specific to FragPipe)
  maxlfq_score <- if (has_maxlfq) 0.2 else 0
  
  fragpipe_score <- basic_score + intensity_score + maxlfq_score
  
  # Filename bonus (cap at 1.0)
  if (grepl("fragpipe|msfragger", filename_lower)) {
    fragpipe_score <- min(1.0, fragpipe_score + 0.1)
  }
  
  # MaxQuant detection
  maxquant_score <- 0
  maxquant_markers <- c("proteins", "majority.protein.ids", "protein.names",
                       "gene.names", "peptide.counts", "unique.peptides",
                       "intensity", "lfq.intensity", "ms.ms.count")
  # Genuine MaxQuant output carries spaced names ("Majority protein IDs"); the markers are dotted (KIT-054).
  maxquant_found <- sum(maxquant_markers %in% unique(c(headers_lower, gsub(" ", ".", headers_lower, fixed = TRUE))))
  maxquant_score <- maxquant_found / length(maxquant_markers)
  if (grepl("proteingroups", filename_lower)) maxquant_score <- maxquant_score + 0.3
  
  # PD-TMT detection
  pd_tmt_score <- 0
  pd_tmt_markers <- c("protein fdr confidence", "master", "accession", "exp. q-value", "sum pep score")
  pd_tmt_found <- sum(pd_tmt_markers %in% headers_lower)
  abundance_found <- any(grepl("^abundance:", headers_lower))
  
  # Weighted scoring to prevent exceeding 100%
  # Header markers are worth 60% total (12% each)
  header_score <- (pd_tmt_found / length(pd_tmt_markers)) * 0.6
  # Abundance column presence is worth 40%
  abundance_score <- if (abundance_found) 0.4 else 0
  
  pd_tmt_score <- header_score + abundance_score
  
  # Determine best match
  scores <- c(diann = diann_score, 
              spectronaut = spectronaut_score,
              fragpipe = fragpipe_score,
              maxquant = maxquant_score,
              pd_tmt = pd_tmt_score)
  
  best_format <- names(which.max(scores))
  best_score <- max(scores)
  
  if (best_score < 0.3) {
    best_format <- "unknown"
  }
  
  return(list(
    format = best_format,
    confidence = best_score,
    all_scores = scores
  ))
}

# ----------------------------------------------------------------------------
# getDefaultProteomicsConfig
# ----------------------------------------------------------------------------
#' Get Default Proteomics Configuration
#' 
#' Returns default configuration settings for proteomics analysis
#' 
#' @return List with default configuration parameters
#' @export
getDefaultProteomicsConfig <- function() {
  list(
    generalParameters = list(
      min_peptides_per_protein = 2,
      min_peptides_per_sample = 2,
      q_value_threshold = 0.01,
      intensity_threshold = 0
    ),
    deAnalysisParameters = list(
      formula_string = "~ 0 + group",
      q_value_threshold = 0.05,
      log2_fc_threshold = 1
    ),
    normalizationParameters = list(
      normalisation_method = "cyclicloess"
    ),
    ruvParameters = list(
      percentage_as_neg_ctrl = 33,
      ruv_k = NULL
    )
  )
}

#' Inspect Parquet schema without reading columns or retaining an open file.
#' @param path Parquet file being inspected.
#' @param col_select Existing internal reader callback argument; unused for headers.
#' @return Arrow schema supporting the existing names() header contract.
#' @noRd
readProtImportParquetSchema <- function(path, col_select = NULL) {
  stream <- arrow::ReadableFile$create(path)
  on.exit(stream$close(), add = TRUE)
  reader <- arrow::ParquetFileReader$create(stream)
  reader$GetSchema()
}

readProtImportHeaders <- function(
    filePath
    , unzipList = function(path) unzip(path, list = TRUE)
    , unzipFiles = unzip
    , fileExt = tools::file_ext
    , requireNamespaceFn = requireNamespace
    , readExcel = readxl::read_excel
    , readParquet = readProtImportParquetSchema
    , readLinesFn = readLines
    , tempfileFn = tempfile
    , dirCreate = dir.create
    , unlinkFn = unlink
    , basenameFn = basename
) {
  headers <- NULL
  read_excel_header <- function(path) {
    if (!requireNamespaceFn("readxl", quietly = TRUE)) {
      stop("Package 'readxl' needed for .xlsx files.")
    }
    names(readExcel(path, n_max = 0))
  }
  # The same reading of a first line as the PSM check: quotes and a byte-order mark removed.
  split_header <- function(line) {
    if (!length(line) || is.na(line[[1L]])) return(NULL)
    if (!validUTF8(line[[1L]])) {
      stop(paste("The column names in this file are not UTF-8 text (a letter such as \u00b5 or an accent saved in",
        "another encoding). Save the file again as UTF-8 and choose it."), call. = FALSE)
    }
    parsePdHeaderLine(line[[1L]])
  }

  if (tolower(fileExt(filePath)) == "zip") {
    zip_contents <- unzipList(filePath)
    first_data_file <- selectPdZipMembers(zip_contents$Name)[1]

    if (is.na(first_data_file)) {
      stop("No data files (.xlsx, .tsv, .csv) found inside the ZIP archive.")
    }

    if (tolower(fileExt(first_data_file)) == "xlsx") {
      temp_dir <- tempfileFn()
      dirCreate(temp_dir)
      on.exit(unlinkFn(path.expand(temp_dir), recursive = TRUE, expand = FALSE), add = TRUE)

      unzipFiles(filePath, files = first_data_file, exdir = temp_dir, junkpaths = TRUE)
      headers <- read_excel_header(file.path(temp_dir, basenameFn(first_data_file)))
    } else {
      con <- unz(filePath, first_data_file)
      on.exit(close(con), add = TRUE)
      headers <- split_header(readLinesFn(con, n = 1))
    }
  } else if (grepl("\\.parquet$", filePath, ignore.case = TRUE)) {
    headers <- names(readParquet(filePath, col_select = NULL))
  } else if (grepl("\\.xlsx$", filePath, ignore.case = TRUE)) {
    headers <- read_excel_header(filePath)
  } else {
    headers <- split_header(readLinesFn(filePath, n = 10))
  }

  if (is.null(headers)) {
    stop("Could not read headers from the provided file.")
  }

  headers
}

#' What the reader of a format needs and the file's column names do not give.
#' @param headers The file's column names.
#' @param format A detected format.
#' @return Character vector of what is missing, in plain words; empty when the reader has what it needs.
#' @noRd
protImportMissingColumns <- function(headers, format) {
  has <- function(...) any(c(...) %in% headers)
  absent <- function(columns) sprintf("the column '%s'", columns[!columns %in% headers])
  switch(format,
    "diann" = c(absent(c("Protein.Group", "Stripped.Sequence", "Run")),
      if (!has("Precursor.Normalised", "Precursor.Quantity"))
        "a quantity column ('Precursor.Normalised' or 'Precursor.Quantity')"),
    "spectronaut" = absent(c("PG.ProteinGroups", "PG.Quantity", "R.FileName")),
    "pd_tmt" = c(if (!has("Accession", "Master.Protein.Accessions")) "a protein accession column",
      if (!any(grepl("^Abundance: |^Abundance[.]", headers))) "'Abundance:' columns"),
    "maxquant" = {
      dotted <- normaliseMaxQuantColumnNames(headers)
      c(if (!any(c("Majority.protein.IDs", "Protein.IDs", "Protein.Ids", "Protein ID") %in% dotted))
          "a protein ID column",
        # The reader takes 'Intensity' and 'LFQ intensity' as MaxQuant writes them, with that capital letter.
        if (!any(grepl("^(LFQ[.]intensity|Intensity)[.]", dotted))) "'Intensity' columns (written with a capital I)")
    },
    "fragpipe" = c(if (!any(tolower(headers) %in% c("protein id", "protein.id", "protein_id", "protein")))
        "a protein ID column",
      if (!any(grepl("Intensity$", headers, ignore.case = TRUE))) "'Intensity' columns"),
    character())
}

#' Why the reader would refuse a file that has the columns it needs, for the format card; NULL otherwise.
#' @param filePath The chosen file. @param format The detected format. @param headers Its column names, when read.
#' @noRd
protImportRefusalReason <- function(filePath, format, headers = NULL) {
  tryCatch({
    if (identical(format, "fragpipe") && tolower(tools::file_ext(filePath)) != "zip") {
      column <- headers[tolower(headers) %in% c("protein id", "protein.id", "protein_id", "protein")]
      if (!length(column)) return(NULL)
      ids <- vroom::vroom(filePath, col_select = dplyr::all_of(column[[1L]]), col_types = vroom::cols(.default = "c"),
        show_col_types = FALSE, .name_repair = "minimal")[[1L]]
      return(protImportRepeatedIdsText(ids))
    }
    if (!identical(format, "pd_tmt")) return(NULL)
    comma <- if (!identical(classifyPdTableHeader(readPdTableHeader(filePath))$kind, "psm")) pdTmtDecimalCommaText(filePath)
    if (!is.null(comma)) return(comma)
    channels <- inspectPdTmtChannels(filePath)
    if (!length(channels$columns)) return(NULL)
    if (channels$can_drop || channels$can_keep) {
      return(sprintf("%d channel column(s) cannot be read as they are. 'Process Imported Data' asks what to do with them.",
        length(channels$columns)))
    }
    abundance <- headers[grepl("^Abundance: |^Abundance[.]", headers)]
    abundance <- abundance[!grepl("^Abundance[.](Ratio|Count)", abundance)]
    if (!length(abundance)) return("No abundance column can be read as a TMT channel.")
    tryCatch({
      checkPdTmtAbundanceColumns(abundance, basename(channels$columns[[1L]]$file))
      NULL
    }, error = conditionMessage)
  }, error = function(e) NULL)
}

#' The refusal of a FragPipe table with several rows for one protein ID; NULL when each ID is on one row.
#' @param ids The protein ID column.
#' @noRd
protImportRepeatedIdsText <- function(ids) {
  ids <- as.character(ids)
  ids <- ids[!is.na(ids) & nzchar(trimws(ids))]
  repeated <- unique(ids[duplicated(ids)])
  if (!length(repeated)) return(NULL)
  sprintf(paste0("This looks like a FragPipe peptide table (several rows per protein): %d protein IDs are on more than ",
    "one row, for example %s on %d rows. A protein table also has repeated IDs when several protein tables were ",
    "pasted into one file. Please choose combined_protein.tsv from the same results folder."),
    length(repeated), repeated[[1L]], sum(ids == repeated[[1L]]))
}

#' Read configuration without eager pools only in an owned DIA GUI session.
#' @param file,file_type Existing configuration-reader arguments.
#' @return Unchanged configuration with portable workers for the DIA adapter.
#' @noRd
readProtGuiConfig <- function(file, file_type = "ini") {
  readConfigFile(file = file, file_type = file_type,
    create_workers = is.null(getDIAActiveManager()))
}

loadProtImportConfiguration <- function(
    configPath = NULL
    , experimentPaths
    , readConfig = readConfigFile
    , showNotification = shiny::showNotification
    , logInfo = logger::log_info
    , logError = logger::log_error
    , getDefaultConfig = getDefaultProteomicsConfig
    , fileExists = file.exists
    , fileCopy = file.copy
    , downloadFile = download.file
    , systemFileFn = system.file
) {
  if (!is.null(configPath)) {
    logInfo(paste("Reading configuration from", configPath))
    return(readConfig(file = configPath))
  }

  logInfo("Using default configuration")
  default_config_path <- file.path(experimentPaths$source_dir, "config.ini")

  if (fileExists(default_config_path)) {
    return(readConfig(file = default_config_path))
  }

  logInfo("config.ini not found in project. Retrieving default config.")
  tryCatch({
    pkg_config <- systemFileFn("config", "config.ini", package = "MultiScholaR")

    if (fileExists(pkg_config) && pkg_config != "") {
      logInfo(paste("Found default config.ini in package:", pkg_config))
      fileCopy(pkg_config, default_config_path)
      logInfo(paste("Default config.ini copied to:", default_config_path))
      showNotification("Copied default config.ini to scripts directory.", type = "message")
      readConfig(file = default_config_path)
    } else {
      logInfo("Default config.ini not found in package, downloading from GitHub...")
      default_config_url <- "https://raw.githubusercontent.com/APAF-bioinformatics/MultiScholaR/main/inst/config/config.ini"
      downloadFile(default_config_url, destfile = default_config_path, quiet = TRUE)
      logInfo(paste("Default config.ini downloaded to:", default_config_path))
      showNotification("Downloaded default config.ini to scripts directory.", type = "message")
      readConfig(file = default_config_path)
    }
  }, error = function(e_download) {
    msg <- paste("Failed to retrieve default config.ini:", e_download$message)
    logError(msg)
    showNotification(msg, type = "warning", duration = 10)
    logInfo("Using minimal fallback configuration")
    getDefaultConfig()
  })
}

readProtImportOptionalMapping <- function(
    mappingPath = NULL
    , mappingLabel
    , readMapping = function(path) vroom::vroom(path, show_col_types = FALSE)
    , logInfo = logger::log_info
    , logError = logger::log_error
) {
  if (is.null(mappingPath)) {
    return(NULL)
  }

  logInfo(paste("Reading", mappingLabel, "from", mappingPath))

  tryCatch({
    readMapping(mappingPath)
  }, error = function(e) {
    logError(paste("Failed to read", mappingLabel, "file:", e$message))
    stop("Failed to read ", mappingLabel, " file: ", e$message)
  })
}

loadProtImportOptionalMappings <- function(
    workflowData
    , uniprotPath = NULL
    , uniparcPath = NULL
    , readOptionalMapping = readProtImportOptionalMapping
    , logInfo = logger::log_info
    , logError = logger::log_error
) {
  if (!is.null(uniprotPath)) {
    workflowData$uniprot_mapping <- readOptionalMapping(
      mappingPath = uniprotPath
      , mappingLabel = "UniProt mapping"
      , readMapping = function(path) vroom::vroom(path, show_col_types = FALSE)
      , logInfo = logInfo
      , logError = logError
    )
  }

  if (!is.null(uniparcPath)) {
    workflowData$uniparc_mapping <- readOptionalMapping(
      mappingPath = uniparcPath
      , mappingLabel = "UniParc mapping"
      , readMapping = function(path) vroom::vroom(path, show_col_types = FALSE)
      , logInfo = logInfo
      , logError = logError
    )
  }

  invisible(list(
    uniprotMapping = workflowData$uniprot_mapping
    , uniparcMapping = workflowData$uniparc_mapping
  ))
}

# ----------------------------------------------------------------------------
# Proteome Discoverer table kind: protein export or PSM export (KIT-302)
# ----------------------------------------------------------------------------
PD_PSM_REQUIRED_COLUMNS <- c("Spectrum File", "First Scan", "PSM Ambiguity", "# Proteins", "Protein Accessions")
PD_PSM_MARKER_COLUMNS <- c("Spectrum File", "First Scan", "PSM Ambiguity")
PD_PSM_REPORTER_PATTERN <- "^abundance: [0-9]+([nc]d?|d)?$"

#' Column names as the PSM check compares them: quotes removed, spaces and dots alike, case ignored.
#' @param x Character vector of column names.
#' @noRd
normalizePdHeaderNames <- function(x) {
    tolower(trimws(gsub("[ .]+", " ", gsub("\"", "", x, fixed = TRUE))))
}

#' The column names of a Proteome Discoverer table, read from its first line (text) or first row (.xlsx), with quotes
#' removed. The shared header reader of the format scorer keeps quotes; this one is only for the PSM check.
#' @param path A .xlsx, .csv, .tsv or .txt file.
#' @return Character vector of column names.
#' @noRd
readPdTableHeader <- function(path) {
    if (tolower(tools::file_ext(path)) == "xlsx") {
        return(names(readxl::read_excel(path, n_max = 0L)))
    }
    parsePdHeaderLine(readLines(path, n = 1L, warn = FALSE))
}

#' The column names in the first line of a text table (tab or comma separated, quoted or not, a byte-order mark allowed).
#' @param first The first line.
#' @noRd
parsePdHeaderLine <- function(first) {
    first <- sub("^\uFEFF", "", first)
    delim <- if (grepl("\t", first, fixed = TRUE)) "\t" else ","
    scan(text = first, what = "", sep = delim, quote = "\"", quiet = TRUE, strip.white = TRUE)
}

#' Tell a Proteome Discoverer PSM export from a protein export by its column names (ordered rule of KIT-302 section 3).
#' @param header Column names.
#' @return A list: `kind` is "protein" (none of Spectrum File, First Scan, PSM Ambiguity is present: the protein path
#'   runs as before), "psm", "psm_incomplete" (`missing` names what is absent) or "psm_ambiguous" (a column that
#'   normalises to Accession is also present).
#' @noRd
classifyPdTableHeader <- function(header) {
    normalized <- normalizePdHeaderNames(header)
    if (!any(normalizePdHeaderNames(PD_PSM_MARKER_COLUMNS) %in% normalized)) {
        return(list(kind = "protein", missing = character()))
    }
    missing <- PD_PSM_REQUIRED_COLUMNS[!normalizePdHeaderNames(PD_PSM_REQUIRED_COLUMNS) %in% normalized]
    if (sum(grepl(PD_PSM_REPORTER_PATTERN, normalized)) < 2L) {
        missing <- c(missing, "at least two reporter columns named like 'Abundance: 126'")
    }
    if (length(missing)) {
        return(list(kind = "psm_incomplete", missing = missing))
    }
    if ("accession" %in% normalized) {
        return(list(kind = "psm_ambiguous", missing = character()))
    }
    list(kind = "psm", missing = character())
}

#' The kind of one Proteome Discoverer table file: "psm" or "protein". A PSM-like file that is incomplete or also has an
#' Accession column is refused with a classed error; a file whose header cannot be read is left to the protein path
#' (today's messages).
#' @param path The file.
#' @param label The name shown in a refusal.
#' @noRd
pdTableKind <- function(path, label = basename(path)) {
    header <- tryCatch(readPdTableHeader(path), error = function(e) NULL)
    if (is.null(header)) return("protein")
    info <- classifyPdTableHeader(header)
    if (identical(info$kind, "psm_incomplete")) {
        rlang::abort(paste0("This file looks like a peptide-spectrum match table but these columns are missing: ",
            paste(info$missing, collapse = ", "), " (", label, "). In Proteome Discoverer, export the PSMs table again ",
            "with these columns."), class = "prot_import_psm_incomplete", call = NULL)
    }
    if (identical(info$kind, "psm_ambiguous")) {
        rlang::abort(paste0("This file has the columns of a peptide-spectrum match table and also an 'Accession' column, ",
            "so it cannot be told from a protein table (", label, "). Export either the PSMs table or the proteins ",
            "table from Proteome Discoverer."), class = "prot_import_psm_ambiguous", call = NULL)
    }
    info$kind
}

#' The members of an unzipped Proteome Discoverer archive that are read: the .xlsx, .csv and .tsv members, or, only when
#' there are none, the .txt members (the PSMs export is a .txt file).
#' @param members File names or paths of the archive's members.
#' @noRd
selectPdZipMembers <- function(members) {
    # Entries of a macOS archive (__MACOSX/ and ._ files) are not data: the importer's list.files skips dot files.
    members <- members[!grepl("(^|/)__MACOSX/", members) & !grepl("(^|/)\\.[^/]*$", members)]
    tables <- members[grepl("\\.(xlsx|csv|tsv)$", members, ignore.case = TRUE)]
    if (length(tables)) tables else members[grepl("\\.txt$", members, ignore.case = TRUE)]
}

#' Whether a file the user selected is a Proteome Discoverer PSM export (the GUI's automatic detection), and how large it is.
#' A zip is read with the members the importer would read. Anything else, or a file that cannot be read, is not a PSM
#' export here: the format scorer's own result stands.
#' @param filePath The selected file.
#' @param logInfo Logger.
#' @return NULL, or `list(kind = "psm", n_matches, n_plexes, too_large)` (counts NA when they could not be made; `too_large`
#'   is TRUE for an .xlsx above the size cap, which the import refuses).
#' @noRd
detectProtImportPsmFile <- function(filePath, logInfo = logger::log_info) {
    if (is.null(filePath) || length(filePath) != 1L || is.na(filePath) || !file.exists(filePath)) return(NULL)
    zipped <- tolower(tools::file_ext(filePath)) == "zip"
    directory <- NULL
    on.exit(if (!is.null(directory)) unlink(path.expand(as.character(directory)), recursive = TRUE, expand = FALSE), add = TRUE)
    extract <- function(members) {
        if (is.null(directory)) {
            directory <<- tempfile("psm-detect-")
            dir.create(directory)
        }
        utils::unzip(filePath, files = members, exdir = directory)
        file.path(directory, members)
    }
    kind_of <- function(header) if (is.null(header)) "unreadable" else classifyPdTableHeader(header)$kind
    if (zipped) {
        names_in_zip <- tryCatch(utils::unzip(filePath, list = TRUE)$Name, error = function(e) character())
        chosen <- selectPdZipMembers(names_in_zip)
        if (!length(chosen)) return(NULL)
        # The first line of a text member is read in place; only an .xlsx member needs extracting for its header.
        kinds <- vapply(chosen, function(member) {
            if (tolower(tools::file_ext(member)) == "xlsx") {
                return(kind_of(tryCatch(readPdTableHeader(extract(member)), error = function(e) NULL)))
            }
            connection <- unz(filePath, member)
            on.exit(close(connection), add = TRUE)
            kind_of(tryCatch(parsePdHeaderLine(readLines(connection, n = 1L, warn = FALSE)), error = function(e) NULL))
        }, character(1))
        if (!all(kinds == "psm")) return(NULL)
        paths <- extract(chosen)
    } else {
        paths <- filePath
        kinds <- kind_of(tryCatch(readPdTableHeader(filePath), error = function(e) NULL))
        if (!all(kinds == "psm")) return(NULL)
    }
    counts <- tryCatch(Reduce(`+`, lapply(seq_along(paths), function(i) countPdPsmFile(paths[[i]]))),
        error = function(e) {
            logInfo(paste("PSM counts could not be made:", conditionMessage(e)))
            c(matches = NA_real_, spectrum_files = NA_real_)
        })
    too_large <- any(vapply(paths, function(path) tolower(tools::file_ext(path)) == "xlsx" &&
        file.size(path) > pdPsmXlsxMaxBytes(), logical(1)))
    list(kind = "psm", n_matches = counts[["matches"]], n_plexes = counts[["spectrum_files"]], too_large = too_large)
}
