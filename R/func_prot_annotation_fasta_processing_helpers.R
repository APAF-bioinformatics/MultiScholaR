# ----------------------------------------------------------------------------
# processFastaFile
# ----------------------------------------------------------------------------
## -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
#'@export
# ----------------------------------------------------------------------------
# processFastaFile
# ----------------------------------------------------------------------------
#' @title Process FASTA file and map to UniProt/UniParc
#' @description Parses a FASTA file and maps accessions to UniProt/UniParc search results
#' to create a standardized sequence mapping table.
#' @param fasta_file_path Path to the FASTA file.
#' @param uniprot_search_results UniProt search results data frame (optional).
#' @param uniparc_search_results UniParc search results data frame (optional).
#' @param fasta_meta_file Path to save/load parsed fasta metadata.
#' @param organism_name Name of the organism for metadata.
#' @return Mapping table between accessions and standardized IDs.
#' @export
processFastaFile <- function(fasta_file_path, uniprot_search_results = NULL, uniparc_search_results = NULL, fasta_meta_file, organism_name) {
  requireOptionalPackage("seqinr", "FASTA processing")
  # Properly suppress all vroom messages
  withr::local_options(list(
    vroom.show_col_types = FALSE,
    vroom.show_progress = FALSE
  ))

  startsWith <- function(x, prefix) {
    substr(x, 1, nchar(prefix)) == prefix
  }

  parseFastaFileStandard <- function(fasta_file) {
    message("Reading FASTA file with seqinr...")
    utils::flush.console()

    aa_seqinr <- seqinr::read.fasta(file = fasta_file, seqtype = "AA",
                                    whole.header = TRUE, as.string = TRUE)
    headers <- names(aa_seqinr)
    total_entries <- length(headers)

    message(sprintf("\nProcessing %d FASTA entries...", total_entries))
    utils::flush.console()

    # Create a text progress bar
    pb <- utils::txtProgressBar(min = 0, max = total_entries, style = 3, width = 50)

    parsed_headers <- vector("list", length(headers))

    for(i in seq_along(headers)) {
      header <- headers[i]
      parsed_headers[[i]] <- {
        parts <- strsplit(substr(header, 2, nchar(header)), " ", fixed = TRUE)[[1]]
        id_parts <- strsplit(parts[1], "|", fixed = TRUE)[[1]]

        # Extract protein evidence level
        protein_evidence <- stringr::str_extract(header, "PE=[0-9]") |>
          stringr::str_extract("[0-9]") |>
          as.integer()

        # Determine status based on entry type
        status <- if(startsWith(header, ">sp|")) "reviewed" else "unreviewed"

        # Extract gene name (GN=)
        gene_name <- stringr::str_extract(header, "GN=\\S+") |>
          stringr::str_remove("GN=")

        # For entries without isoforms, set defaults
        is_isoform <- FALSE
        isoform_num <- 0L
        cleaned_acc <- id_parts[2]

        list(
          accession = id_parts[2],
          database_id = id_parts[2],
          cleaned_acc = cleaned_acc,
          gene_name = gene_name,
          protein = paste(parts[-1], collapse = " "),
          attributes = paste(parts[-1], collapse = " "),
          protein_evidence = protein_evidence,
          status = status,
          is_isoform = is_isoform,
          isoform_num = isoform_num,
          annotation_score = NA_real_
        )
      }

      # Update progress bar every 100 entries
      if(i %% 100 == 0 || i == total_entries) {
        utils::setTxtProgressBar(pb, i)
      }
    }

    close(pb)

    message("\nBinding rows and creating final table...")
    utils::flush.console()

    acc_detail_tab <- dplyr::bind_rows(parsed_headers)
    aa_seq_tbl <- acc_detail_tab |>
      dplyr::mutate(
        seq = purrr::map_chr(aa_seqinr, 1),
        seq_length = stringr::str_length(seq),
        description = headers
      )

    return(aa_seq_tbl)
  }

  parseFastaHeader <- function(header) {
    parts <- strsplit(substr(header, 2, nchar(header)), " ", fixed = TRUE)[[1]]
    id_parts <- strsplit(parts[1], "|", fixed = TRUE)[[1]]
    accession <- id_parts[2]
    attributes <- paste(parts[-1], collapse = " ")
    locus_tag <- stringr::str_extract(attributes, "(?<=\\[locus_tag=)[^\\]]+")
    protein <- stringr::str_extract(attributes, "(?<=\\[protein=)[^\\]]+")
    ncbi_refseq <- stringr::str_extract(attributes, "(?<=\\[protein_id=)WP_[^\\]]+")
    list(
      accession = accession,
      protein_id = locus_tag,
      protein = protein,
      ncbi_refseq = ncbi_refseq,
      attributes = attributes,
      annotation_score = NA_real_
    )
  }

  parseFastaFileNonStandard <- function(fasta_file) {
    message("Reading FASTA file with seqinr...")
    utils::flush.console()

    aa_seqinr <- seqinr::read.fasta(file = fasta_file, seqtype = "AA",
                                    whole.header = TRUE, as.string = TRUE)
    headers <- names(aa_seqinr)
    total_entries <- length(headers)

    message(sprintf("\nProcessing %d non-standard FASTA entries...", total_entries))
    utils::flush.console()

    # Create a text progress bar
    pb <- utils::txtProgressBar(min = 0, max = total_entries, style = 3, width = 50)

    parsed_headers <- vector("list", length(headers))

    for(i in seq_along(headers)) {
      header <- headers[i]
      parsed_headers[[i]] <- parseFastaHeader(header)

      # Update progress bar every 100 entries
      if(i %% 100 == 0 || i == total_entries) {
        utils::setTxtProgressBar(pb, i)
      }
    }

    close(pb)

    message("\nBinding rows and creating final table...")
    utils::flush.console()

    acc_detail_tab <- dplyr::bind_rows(parsed_headers)
    aa_seq_tbl <- acc_detail_tab |>
      dplyr::mutate(
        seq = purrr::map_chr(aa_seqinr, 1),
        seq_length = stringr::str_length(seq),
        description = headers
      )

    return(aa_seq_tbl)
  }

  matchAndUpdateDataFrames <- function(aa_seq_tbl, uniprot_search_results, uniparc_search_results, organism_name) {
    message("Matching and updating dataframes...")
    flush.console()

    uniprot_filtered <- uniprot_search_results |>
      # VAL-1263: with no organism name entered the mapping file is used as it is.
      dplyr::filter(!nzchar(organism_name %||% "") | Organism == organism_name) |>
      dplyr::select("ncbi_refseq", "uniprot_id")

    uniparc_prepared <- uniparc_search_results |>
      dplyr::select(ncbi_refseq, uniparc_id = uniprot_id)

    aa_seq_tbl_updated <- aa_seq_tbl |>
      dplyr::left_join(uniprot_filtered, by = "ncbi_refseq") |>
      dplyr::left_join(uniparc_prepared, by = "ncbi_refseq") |>
      dplyr::mutate(database_id = dplyr::coalesce(uniprot_id, uniparc_id)) |>
      dplyr::select(-uniprot_id, -uniparc_id)

    return(aa_seq_tbl_updated)
  }

  message("Reading FASTA file...")
  flush.console()

  suppressMessages({
    fasta_file_raw <- vroom::vroom(fasta_file_path, delim = "\n", col_names = FALSE,
                                  n_max = 1L, progress = FALSE)
  })
  first_line <- fasta_file_raw$X1[1]

  if (startsWith(first_line, ">sp|") || startsWith(first_line, ">tr|")) {
    message("Processing standard UniProt FASTA format...")
    flush.console()
    aa_seq_tbl <- parseFastaFileStandard(fasta_file_path)
    
    # Create metadata for standard UniProt format
    fasta_metadata <- list(
      fasta_format = "standard_uniprot",
      available_columns = colnames(aa_seq_tbl),
      has_protein_evidence = "protein_evidence" %in% colnames(aa_seq_tbl),
      has_gene_names = "gene_name" %in% colnames(aa_seq_tbl),
      has_isoform_info = "is_isoform" %in% colnames(aa_seq_tbl),
      has_status_info = "status" %in% colnames(aa_seq_tbl),
      num_sequences = nrow(aa_seq_tbl),
      processing_timestamp = Sys.time()
    )
    
    message("Saving results...")
    flush.console()
    saveRDS(aa_seq_tbl, fasta_meta_file)
    
    # Return list with data and metadata
    return(list(
      aa_seq_tbl_final = aa_seq_tbl,
      fasta_metadata = fasta_metadata
    ))
  } else {
    message("Processing non-standard FASTA format...")
    flush.console()
    aa_seq_tbl <- parseFastaFileNonStandard(fasta_file_path)

    if (!is.null(uniprot_search_results) && !is.null(uniparc_search_results)) {
      aa_seq_tbl_final <- matchAndUpdateDataFrames(aa_seq_tbl, uniprot_search_results, uniparc_search_results, organism_name)
    } else {
      aa_seq_tbl_final <- aa_seq_tbl |>
        dplyr::mutate(database_id = NA_character_)
    }
    
    # Create metadata for non-standard format
    fasta_metadata <- list(
      fasta_format = "non_standard",
      available_columns = colnames(aa_seq_tbl_final),
      has_protein_evidence = "protein_evidence" %in% colnames(aa_seq_tbl_final),
      has_gene_names = "gene_name" %in% colnames(aa_seq_tbl_final),
      has_isoform_info = "is_isoform" %in% colnames(aa_seq_tbl_final),
      has_status_info = "status" %in% colnames(aa_seq_tbl_final),
      num_sequences = nrow(aa_seq_tbl_final),
      processing_timestamp = Sys.time()
    )

    message("Writing results...")
    flush.console()

    # KIT-045 (carried from KIT-048): the table is saved as the metadata RDS and returned; the former
    # `aa_seq_tbl.tsv` copy in the process's working directory had no reader and is no longer written.
    saveRDS(aa_seq_tbl_final, fasta_meta_file)
    
    # Return list with data and metadata
    return(list(
      aa_seq_tbl_final = aa_seq_tbl_final,
      fasta_metadata = fasta_metadata
    ))
  }
}

# DRAFT wording for the owner.
PROT_IMPORT_FASTA_UNREAD_TEXT <- paste("The FASTA file could not be read, so the import went on without it: gene names",
  "and annotation from the FASTA file are missing. Check that the file is a FASTA file (each entry starts with a line",
  "beginning '>'), then import again.")

processProtImportFastaData <- function(
    workflowData
    , fastaPath
    , organismName
    , experimentPaths = NULL
    , processFasta = processFastaFile
    , saveRds = saveRDS
    , logInfo = logger::log_info
    , logWarn = logger::log_warn
    , dirExists = dir.exists
    , dirCreate = dir.create
    , tempdirFn = tempdir
    , showNotification = shiny::showNotification
) {
  logInfo("Processing FASTA file...")
  # The notice of an earlier file that could not be read says nothing about this one.
  if (!is.null(shiny::getDefaultReactiveDomain())) shiny::removeNotification("fasta_unread")

  uniprot_mapping <- if (!is.null(workflowData$uniprot_mapping)) {
    workflowData$uniprot_mapping
  } else {
    NULL
  }

  uniparc_mapping <- if (!is.null(workflowData$uniparc_mapping)) {
    workflowData$uniparc_mapping
  } else {
    NULL
  }

  logInfo("Checking experiment_paths...")
  if (!is.null(experimentPaths) && !is.null(experimentPaths$results_dir)) {
    fasta_meta_file <- file.path(
      experimentPaths$results_dir,
      "cache",
      "aa_seq_tbl.RDS"
    )
    cache_dir <- file.path(experimentPaths$results_dir, "cache")
  } else {
    logWarn("experiment_paths not properly initialized, using temp directory for cache")
    cache_dir <- file.path(tempdirFn(), "proteomics_cache")
    fasta_meta_file <- file.path(cache_dir, "aa_seq_tbl.RDS")
  }

  if (!dirExists(cache_dir)) {
    dirCreate(cache_dir, recursive = TRUE)
  }

  tryCatch({
    fasta_result <- processFasta(
      fasta_file_path = fastaPath,
      uniprot_search_results = uniprot_mapping,
      uniparc_search_results = uniparc_mapping,
      fasta_meta_file = fasta_meta_file,
      organism_name = organismName
    )

    aa_seq_tbl_final <- fasta_result$aa_seq_tbl_final
    fasta_metadata <- fasta_result$fasta_metadata

    workflowData$aa_seq_tbl_final <- aa_seq_tbl_final
    workflowData$fasta_metadata <- fasta_metadata

    if (!is.null(experimentPaths) && !is.null(experimentPaths$source_dir)) {
      scripts_aa_seq_path <- file.path(experimentPaths$source_dir, "aa_seq_tbl_final.RDS")
      saveRds(aa_seq_tbl_final, scripts_aa_seq_path)
      logInfo(sprintf("Saved aa_seq_tbl_final to scripts directory: %s", scripts_aa_seq_path))

      fasta_metadata_path <- file.path(experimentPaths$source_dir, "fasta_metadata.RDS")
      saveRds(fasta_metadata, fasta_metadata_path)
      logInfo(sprintf("Saved FASTA metadata to scripts directory: %s", fasta_metadata_path))
      logInfo(sprintf("FASTA Format: %s, Sequences: %d", fasta_metadata$fasta_format, fasta_metadata$num_sequences))
    }

    logInfo(sprintf("FASTA file processed successfully. Found %d sequences", nrow(aa_seq_tbl_final)))

    invisible(list(
      success = TRUE,
      cacheDir = cache_dir,
      fastaMetaFile = fasta_meta_file
    ))
  }, error = function(e) {
    logWarn(paste("Error processing FASTA file:", e$message))
    logWarn("Continuing without FASTA processing - protein ID conversion will be skipped")
    # The import goes on, so the page says what is missing (only for a chosen file, and only in the app).
    if (length(fastaPath) && !is.null(shiny::getDefaultReactiveDomain())) {
      showNotification(PROT_IMPORT_FASTA_UNREAD_TEXT, id = "fasta_unread", type = "warning", duration = NULL)
    }
    workflowData$aa_seq_tbl_final <- NULL
    workflowData$fasta_metadata <- NULL

    invisible(list(
      success = FALSE,
      cacheDir = cache_dir,
      fastaMetaFile = fasta_meta_file,
      error = e$message
    ))
  })
}

#' The design import's FASTA processing (KIT-103 W3), without its GUI.
#' @description The cache directory and `processFastaFile` call that `hydrateProtDesignImportedFastaSidecar`
#'   ran inline; its sidecar copies, logging and notifications stay there.
#' @param fastaPath The imported FASTA file.
#' @param resultsDir Experiment results directory, or NULL for the session's temporary cache.
#' @param organismName Organism name passed to `processFastaFile`.
#' @return `processFastaFile`'s result (`aa_seq_tbl_final`, `fasta_metadata`).
#' @noRd
processProtDesignImportedFasta <- function(fastaPath, resultsDir = NULL, organismName = NULL) {
    cacheDir <- if (!is.null(resultsDir)) {
        file.path(resultsDir, "cache")
    } else {
        file.path(tempdir(), "proteomics_cache")
    }

    if (!dir.exists(cacheDir)) {
        dir.create(cacheDir, recursive = TRUE)
    }

    fastaMetaFile <- file.path(cacheDir, "aa_seq_tbl.RDS")
    processFastaFile(
        fasta_file_path = fastaPath,
        uniprot_search_results = NULL,
        uniparc_search_results = NULL,
        fasta_meta_file = fastaMetaFile,
        organism_name = organismName
    )
}
