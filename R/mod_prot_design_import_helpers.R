readProtDesignImportedContrasts <- function(contrastFile, groups = NULL) {
  if (!file.exists(contrastFile)) {
    return(NULL)
  }

  read <- omicsImportedContrastLines(readLines(contrastFile), groups)
  contrastStrings <- read$lines
  if (!length(contrastStrings)) {
    return(NULL)
  }

  cleanStrings <- gsub("^group", "", contrastStrings)
  cleanStrings <- gsub("-group", "-", cleanStrings)
  # KIT-118 (P-09): a dot in a group name is `_`, as the builder writes it.
  friendlyNames <- gsub(".", "_", gsub("-", "_vs_", cleanStrings), fixed = TRUE)

  structure(data.frame(
    contrasts = contrastStrings,
    friendly_names = friendlyNames,
    full_format = paste0(friendlyNames, "=", contrastStrings),
    stringsAsFactors = FALSE
  ), import_note = read$note)
}

hydrateProtDesignImportedUniprotSidecar <- function(workflowData, importPath, sourceDir) {
  uniprotFileImport <- file.path(importPath, "uniprot_dat_cln.RDS")
  uniprotFileScripts <- file.path(sourceDir, "uniprot_dat_cln.RDS")

  if (file.exists(uniprotFileImport)) {
    logger::log_info("Loading uniprot_dat_cln from import directory.")
    uniprotDatCln <- readRDS(uniprotFileImport)
    workflowData$uniprot_dat_cln <- uniprotDatCln

    saveRDS(uniprotDatCln, uniprotFileScripts)
    logger::log_info(sprintf(
      "Copied uniprot_dat_cln to scripts directory (%d annotations).",
      nrow(uniprotDatCln)
    ))

    protDesignImportNote(
      sprintf("Protein annotations loaded for %d proteins (UniProt, and FASTA gene names where UniProt gave none).", nrow(uniprotDatCln)),
      duration = 5
    )
    return(invisible(uniprotDatCln))
  }

  if (file.exists(uniprotFileScripts)) {
    logger::log_info("Loading existing uniprot_dat_cln from scripts directory.")
    uniprotDatCln <- readRDS(uniprotFileScripts)
    workflowData$uniprot_dat_cln <- uniprotDatCln

    protDesignImportNote(
      sprintf("Protein annotations loaded for %d proteins (UniProt, and FASTA gene names where UniProt gave none).", nrow(uniprotDatCln)),
      duration = 5
    )
    return(invisible(uniprotDatCln))
  }

  logger::log_warn("No uniprot_dat_cln found. DE analysis will use accession IDs as gene names.")
  workflowData$uniprot_dat_cln <- NULL

  shiny::showNotification(
    "Warning: No UniProt annotations found. Gene names in differential abundance results will be limited.",
    type = "warning",
    duration = 8
  )

  invisible(NULL)
}

hydrateProtDesignImportedFastaSidecar <- function(
    workflowData,
    importPath,
    sourceDir,
    resultsDir = NULL,
    fastaPath = NULL,
    organismName = NULL
) {
  aaSeqFileImport <- file.path(importPath, "aa_seq_tbl_final.RDS")
  aaSeqFileScripts <- file.path(sourceDir, "aa_seq_tbl_final.RDS")
  fastaMetadataFileImport <- file.path(importPath, "fasta_metadata.RDS")
  fastaMetadataFileScripts <- file.path(sourceDir, "fasta_metadata.RDS")

  # KIT-277 (stage 3): which table this import applies is decided once, by the pure function the record also uses.
  fastaSource <- protDesignFastaSource(workflowData, importPath, sourceDir, fastaPath)$source

  if (identical(fastaSource, "folder_rds")) {
    logger::log_info("Loading aa_seq_tbl_final from import directory.")
    aaSeqTblFinal <- readRDS(aaSeqFileImport)
    workflowData$aa_seq_tbl_final <- aaSeqTblFinal

    saveRDS(aaSeqTblFinal, aaSeqFileScripts)
    logger::log_info("Copied aa_seq_tbl_final to scripts directory for persistence.")

    if (file.exists(fastaMetadataFileImport)) {
      workflowData$fasta_metadata <- readRDS(fastaMetadataFileImport)
      saveRDS(workflowData$fasta_metadata, fastaMetadataFileScripts)
      logger::log_info("Loaded and copied FASTA metadata from import directory.")
    }
  } else if (identical(fastaSource, "project_table")) {
    logger::log_info("Loading existing aa_seq_tbl_final from scripts directory.")
    aaSeqTblFinal <- readRDS(aaSeqFileScripts)
    workflowData$aa_seq_tbl_final <- aaSeqTblFinal

    if (file.exists(fastaMetadataFileScripts)) {
      workflowData$fasta_metadata <- readRDS(fastaMetadataFileScripts)
      logger::log_info("Loaded FASTA metadata from scripts directory.")
    }
  } else if (!identical(fastaSource, "fasta_new")) {
    logger::log_warn("No aa_seq_tbl_final found. Protein accession cleanup will be skipped.")
    workflowData$aa_seq_tbl_final <- NULL
    workflowData$fasta_metadata <- NULL
  }

  # KIT-277: a FASTA file that is new to the project replaces the project's earlier table (and a failure is an error: the
  # earlier table stays and the Save is refused, instead of the file being recorded without being applied).
  if (identical(fastaSource, "fasta_new") || (is.null(workflowData$aa_seq_tbl_final) && !is.null(fastaPath))) {
    logger::log_info("Processing FASTA file for accession cleanup...")

    tryCatch({
      # KIT-103 W3: the computation is the core's annotation step.
      fastaResult <- processProtDesignImportedFasta(fastaPath, resultsDir = resultsDir, organismName = organismName)

      aaSeqTblFinal <- fastaResult$aa_seq_tbl_final
      fastaMetadata <- fastaResult$fasta_metadata

      workflowData$aa_seq_tbl_final <- aaSeqTblFinal
      workflowData$fasta_metadata <- fastaMetadata

      if (!is.null(sourceDir)) {
        scriptsAaSeqPath <- file.path(sourceDir, "aa_seq_tbl_final.RDS")
        saveRDS(aaSeqTblFinal, scriptsAaSeqPath)
        logger::log_info(sprintf("Saved aa_seq_tbl_final to scripts: %s", scriptsAaSeqPath))

        fastaMetadataPath <- file.path(sourceDir, "fasta_metadata.RDS")
        saveRDS(fastaMetadata, fastaMetadataPath)
        logger::log_info(sprintf("Saved FASTA metadata: %s", fastaMetadataPath))
        logger::log_info(sprintf(
          "FASTA Format: %s, Sequences: %d",
          fastaMetadata$fasta_format,
          fastaMetadata$num_sequences
        ))
      }

      logger::log_info(sprintf("FASTA processed successfully: %d sequences", nrow(aaSeqTblFinal)))
      protDesignImportNote(
        sprintf(
          "FASTA file processed: %d protein sequences available for accession cleanup (Format: %s).",
          nrow(aaSeqTblFinal),
          fastaMetadata$fasta_format
        ),
        duration = 5
      )
    }, error = function(e) {
      if (identical(fastaSource, "fasta_new")) {
        rlang::abort(paste("The new FASTA file could not be processed:", conditionMessage(e)))
      }
      logger::log_warn(paste("Error processing FASTA file:", e$message))
      logger::log_warn("Continuing without FASTA - accession cleanup will be skipped")
      workflowData$aa_seq_tbl_final <- NULL
      workflowData$fasta_metadata <- NULL
      shiny::showNotification(
        paste("Warning: Could not process FASTA file:", e$message),
        type = "warning",
        duration = 8
      )
    })
  }

  invisible(workflowData$aa_seq_tbl_final)
}

#' KIT-353. The workflow type the design builder recorded in a saved folder's config.ini, or NULL when the file or the
#' key is absent or empty.
#' @noRd
readProtDesignSavedWorkflowType <- function(configPath, fileExists = file.exists) {
  if (!fileExists(configPath)) return(NULL)
  saved <- tryCatch(ini::read.ini(configPath)$globalParameters$workflow_type, error = function(e) {
    logger::log_warn(paste("The saved folder's config.ini could not be read:", conditionMessage(e)))
    NULL
  })
  if (is.null(saved) || length(saved) != 1L || is.na(saved) || !nzchar(trimws(as.character(saved)))) return(NULL)
  trimws(as.character(saved))
}

#' KIT-353 (owner's decision, VAL-866). A saved proteomics folder that records no workflow type is refused.
#' DRAFT wording for the owner.
#' @noRd
abortProtDesignNoRecordedType <- function() {
  rlang::abort(paste("This saved design folder does not record its workflow type (DIA, DIA-limpa, LFQ or TMT).",
    "Save the design again from the original import."), class = c("prot_design_no_recorded_workflow_type", "error"))
}

#' KIT-353 (audit R1-3). What a refused import must put back: the bus fields it sets and the state owner's workflow type.
#' @noRd
protDesignImportKeptFields <- c("design_matrix", "data_cln", "contrasts_tbl", "config_list", "taxon_id", "organism_name",
  "aa_seq_tbl_final", "fasta_metadata", "uniprot_dat_cln", "column_mapping",
  "ruv_control_list", "session_control_list", "design_renames")

#' @noRd
snapshotProtDesignImportState <- function(workflowData) {
  list(
    fields = lapply(stats::setNames(protDesignImportKeptFields, protDesignImportKeptFields),
      function(field) shiny::isolate(workflowData[[field]])),
    type = shiny::isolate(workflowData$state_manager$workflow_type)
  )
}

#' @noRd
restoreProtDesignImportState <- function(workflowData, snapshot) {
  for (field in protDesignImportKeptFields) workflowData[[field]] <- snapshot$fields[[field]]
  if (!is.null(snapshot$type)) workflowData$state_manager$setWorkflowType(snapshot$type)
  invisible(workflowData)
}

loadProtDesignImportedConfigAndTables <- function(
    workflowData,
    experimentPaths,
    designFile,
    dataClnFile,
    contrastFile,
    readConfig = readProtGuiConfig,
    # VAL-1184 D1: the run names ("Run") are read as text, never as numbers; so are the batch, group and factor columns.
    readTabular = function(path) omicsIdColumnsAsText(omicsTemporalColumnsAsText(recoverSparseNumericColumns(suppressWarnings(
        vroom::vroom(path, col_types = omicsDesignColTypes(), show_col_types = FALSE, altrep = FALSE), classes = "vroom_mismatched_column_name"), path, what = "Column"), path), PROT_ID_COLUMNS),
    systemFileFn = system.file,
    fileExists = file.exists,
    fileCopy = file.copy,
    downloadFile = download.file,
    showNotification = shiny::showNotification
) {
  configPath <- file.path(experimentPaths$source_dir, "config.ini")

  if (!fileExists(configPath)) {
    logger::log_info("config.ini not found in project. Retrieving default config.")
    tryCatch({
      pkgConfig <- systemFileFn("config", "config.ini", package = "MultiScholaR")

      if (fileExists(pkgConfig) && pkgConfig != "") {
        logger::log_info(paste("Found default config.ini in package:", pkgConfig))
        fileCopy(pkgConfig, configPath)
        logger::log_info(paste("Default config.ini copied to:", configPath))
        protDesignImportNote("Using default config.ini (from package).", notify = showNotification)
      } else {
        logger::log_info("Default config.ini not found in package, downloading from GitHub...")
        defaultConfigUrl <- "https://raw.githubusercontent.com/APAF-bioinformatics/MultiScholaR/main/inst/config/config.ini"
        downloadFile(defaultConfigUrl, destfile = configPath, quiet = TRUE)
        logger::log_info(paste("Default config.ini downloaded to:", configPath))
        protDesignImportNote("Using default config.ini (downloaded).", notify = showNotification)
      }
    }, error = function(e_download) {
      msg <- paste("Failed to retrieve default config.ini:", e_download$message)
      logger::log_error(msg)
      showNotification(msg, type = "error", duration = 10)
      stop("Could not obtain a configuration file.")
    })
  }

  logger::log_info("Loading config.ini from project.")
  workflowData$config_list <- readOmicsDesignFile(configPath, readConfig(file = configPath))

  # KIT-353: the saved folder's own config.ini records the workflow type the design builder wrote, and that is the type
  # the saved data belongs to; it wins over the session's configuration (a fresh session's has none).
  # A folder that records none is refused (owner's decision, VAL-866): there is no guess and no fallback to the session's.
  savedType <- readProtDesignSavedWorkflowType(file.path(dirname(designFile), "config.ini"), fileExists)
  if (is.null(savedType)) abortProtDesignNoRecordedType()
  if (!savedType %in% c("LFQ", "TMT", "DIA", "DIA_LIMPA")) {
    stop(sprintf(paste("The saved design's config.ini names the workflow type '%s', which proteomics does not use.",
      "It must be one of LFQ, TMT, DIA or DIA_LIMPA."), savedType), call. = FALSE)
  }
  sessionType <- workflowData$config_list$globalParameters$workflow_type
  typeNotice <- NULL
  if (!is.null(sessionType) && nzchar(as.character(sessionType)[1L]) &&
      !identical(as.character(sessionType)[1L], savedType)) {
    logger::log_warn(sprintf("The session's configuration has workflow type %s; the saved folder's is %s. Using %s.",
      as.character(sessionType)[1L], savedType, savedType))
    # The page's steps were started for the earlier type and are not started again (DRAFT wording).
    # Said only once the folder has been imported: a refused or cancelled import changes nothing.
    if (!is.null(shiny::isolate(workflowData$data_tbl))) {
      label <- function(type) if (identical(type, "DIA_LIMPA")) "DIA with limpa" else type
      typeNotice <- sprintf(paste("The imported folder is a %s project and this project was %s. Close the project, open",
        "it again and import this project's own design folder before you continue."), label(savedType),
        label(as.character(sessionType)[1L]))
    }
  }
  workflowData$config_list$globalParameters$workflow_type <- savedType
  # The saved folder's formula is the design's; the project's config.ini (a new project's default) does not replace it.
  workflowData$config_list <- setOmicsDesignFormula(workflowData$config_list,
    readOmicsDesignFolderFormula(dirname(designFile)))
  logger::log_info(paste("Workflow type read from the saved folder's config.ini:", savedType))

  logger::log_info("Loading imported design/data/contrast artifacts from disk.")
  importedDesign <- readOmicsDesignFile(designFile, readTabular(designFile))
  # KIT-359: the supplied RUV control list and the group order the folder records (a folder that records none: NULL).
  importedControlList <- readOmicsDesignControlList(dirname(designFile))
  groupOrder <- omicsDesignGroupOrder(importedDesign, readOmicsDesignGroupOrder(dirname(designFile)),
    used = FALSE)
  protDesignImportNote(groupOrder$note, duration = 15, notify = showNotification)
  # The folder's own formula must be readable and name columns of its design, as lipidomics and metabolomics require.
  recorded <- readOmicsDesignFolderFormula(dirname(designFile))
  if (!is.null(recorded)) {
    named <- tryCatch(all.vars(stats::as.formula(recorded)), error = function(e) NULL)
    if (is.null(named) || length(setdiff(named, c(names(importedDesign), ".")))) {
      stop(omicsDesignFormulaProblem(recorded, importedDesign, "Proteomics", ""), call. = FALSE)
    }
  }
  importedContrasts <- readOmicsDesignFile(contrastFile,
    readProtDesignImportedContrasts(contrastFile, importedDesign$group))
  comparisonNote <- attr(importedContrasts, "import_note")
  if (!is.null(importedContrasts)) attr(importedContrasts, "import_note") <- NULL
  list(
    importedDesign = importedDesign,
    importedDataCln = readOmicsDesignFile(dataClnFile, readTabular(dataClnFile)),
    importedContrasts = importedContrasts,
    comparisonNote = comparisonNote,
    importedControlList = importedControlList,
    importedGroupOrder = groupOrder$levels,
    typeNotice = typeNotice
  )
}

#' KIT-350. The imported data of this session as a design-only import takes it, from what the design builder starts from:
#' the runs and the cleaned table (held by reference under a session owner). NULL when no data is imported.
#' @noRd
protDesignSessionData <- function(workflowData) {
  data <- shiny::isolate(workflowData$data_tbl)
  if (is.null(data)) return(NULL)
  manager <- shiny::isolate(workflowData$state_manager)
  configList <- shiny::isolate(workflowData$config_list)
  columnMapping <- shiny::isolate(workflowData$column_mapping)
  state <- if (inherits(manager, "DIAStateAdapter") && isSavedWorkflowReference(data)) {
    withDIAStateScope(manager, function() buildDIAReferenceDesignState(manager, data, configList, columnMapping))
  } else {
    buildProtDesignInitialState(dataTbl = resolveDIAOwnedValue(data), configList = configList,
      columnMapping = columnMapping)
  }
  list(runs = as.character(state$design_matrix$Run), data = state$data_reference %||% state$data_cln)
}

resolveProtDesignImportArtifacts <- function(
    importPath,
    selectedFastaPath = NULL,
    listFiles = list.files,
    fileExists = file.exists,
    basenameFn = basename
) {
  fastaFiles <- listFiles(
    importPath,
    pattern = "\\.fasta$|\\.fa$|\\.faa$",
    ignore.case = TRUE,
    full.names = TRUE
  )

  fastaPath <- NULL
  if (!is.null(selectedFastaPath) && fileExists(selectedFastaPath)) {
    logger::log_info(sprintf("Using user-selected FASTA file: %s", basenameFn(selectedFastaPath)))
    fastaPath <- selectedFastaPath
  } else if (length(fastaFiles) > 0) {
    logger::log_info(sprintf("Auto-detected FASTA file: %s", basenameFn(fastaFiles[1])))
    fastaPath <- fastaFiles[1]
  } else {
    logger::log_info("No FASTA file provided - accession cleanup will be skipped if aa_seq_tbl_final.RDS not found")
  }

  folder <- omicsDesignFolderOmicCheck(importPath, "proteomics")
  if (!is.null(folder$refusal)) return(list(ok = FALSE, errorMessage = folder$refusal))

  designFile <- file.path(importPath, "design_matrix.tab")
  dataClnFile <- file.path(importPath, "data_cln.tab")
  contrastFile <- file.path(importPath, "contrast_strings.tab")

  # KIT-350: a folder without data_cln.tab but with design files is a design to apply to the data imported in this
  # session (the shell routes it: `runOmicsDesignOnlyImport`); the saved-design resume below is unchanged.
  if (!fileExists(dataClnFile)) {
    designFiles <- listFiles(importPath, pattern = "^design.*\\.tab$", ignore.case = TRUE)
    if (length(designFiles) > 0) {
      return(list(
        ok = FALSE,
        designOnly = TRUE,
        errorMessage = omicsDesignImportText("no_data")
      ))
    }
  }
  if (!fileExists(designFile) || !fileExists(dataClnFile)) {
    return(list(
      ok = FALSE,
      errorMessage = omicsDesignImportText(
        # R1-07: a folder saved by the app whose design file has another name is not "without a design file".
        if (fileExists(dataClnFile) && length(listFiles(importPath, pattern = "^design.*\\.tab$", ignore.case = TRUE)) > 0) {
          "saved_design_name"
        } else "no_design")
    ))
  }

  list(
    ok = TRUE,
    importPath = importPath,
    fastaPath = fastaPath,
    designFile = designFile,
    dataClnFile = dataClnFile,
    contrastFile = contrastFile
  )
}

initializeProtDesignImportedWorkflowState <- function(
    workflowData,
    importedDesign,
    importedDataCln,
    importedContrasts,
    taxonId,
    organismName
) {
  # VAL-1253: the blank and empty samples a sample_role column names leave the design and the table.
  settled <- settleOmicsSampleRoles(importedDesign, declare = FALSE)
  if (length(settled$removed)) {
    importedDesign <- settled$design
    runColumn <- shiny::isolate(workflowData$column_mapping)$run_col %||% "Run"
    importedDataCln <- importedDataCln[!as.character(importedDataCln[[runColumn]]) %in% names(settled$removed), ]
  }
  configBefore <- shiny::withReactiveDomain(NULL, shiny::isolate(workflowData$config_list))
  recorded <- recordOmicsRemovedSamples(configBefore, settled$removed, kept = importedDesign$Run)
  if (!identical(recorded, configBefore)) workflowData$config_list <- recorded
  importedContrasts <- omicsOfferedContrasts(importedContrasts, importedDesign, settled$left_out)
  roleNote <- paste(c(omicsImportedSampleRoleNote(importedDesign),
    if (length(settled$removed)) omicsSampleRoleText(settled$removed, saved = TRUE)), collapse = " ")
  if (nzchar(roleNote) && !is.null(shiny::getDefaultReactiveDomain())) {
    shiny::showNotification(roleNote, type = "warning", duration = NULL)
  }
  # A project started from "Import Existing Design" has imported no data: its session owner is bound here, to the
  # folder's type, before anything is saved (without that no session file can be made). A design the save refuses
  # is left to the checkpoint's refusal, with the owner unbound.
  savedType <- workflowData$config_list$globalParameters$workflow_type
  keyed <- as.data.frame(importedDesign)
  if (all(c("group", "replicates") %in% names(keyed))) keyed$tech_rep_group <- paste(keyed$group, keyed$replicates, sep = "_")
  if (!is.null(savedType) && nzchar(as.character(savedType)[1L]) &&
      is.null(omicsDesignSaveRefusal(keyed, unmarkedWithoutColumn = FALSE))) {
    bindWorkflowOmicsOwnerAtImport(workflowData, savedType, NULL)
  }
  # The record is this design's own: the folder's is put here by `adoptProtDesignFolderRecord()`.
  workflowData$design_renames <- NULL
  workflowData$design_matrix <- importedDesign
  workflowData <- setDIAOwnedPayload(workflowData, "data_cln", importedDataCln)
  workflowData$contrasts_tbl <- importedContrasts

  workflowData$taxon_id <- taxonId
  workflowData$organism_name <- organismName
  logger::log_info(sprintf(
    "Set organism info from import modal: %s (taxon: %d)",
    organismName,
    taxonId
  ))

  # KIT-353 (owner's decision, VAL-866): the type is the config's, which the loader takes from the saved folder; with
  # none the import is refused. This replaces KIT-064 (roar BUG-03)'s detection from the data (peptide columns DIA,
  # else TMT), which mis-typed LFQ and limpa projects.
  workflowType <- workflowData$config_list$globalParameters$workflow_type
  if (is.null(workflowType) || !nzchar(as.character(workflowType)[1L])) abortProtDesignNoRecordedType()
  logger::log_info(paste("Loaded workflow_type from config.ini:", workflowType))

  workflowData$state_manager$setWorkflowType(workflowType)
  logger::log_info(paste("Workflow type set to:", workflowType))

  if (is.null(workflowData$column_mapping)) {
    logger::log_warn("column_mapping not found in workflow_data. Inferring from data structure.")

    if (workflowType == "TMT") {
      workflowData$column_mapping <- list(
        protein_col = "Protein.Ids",
        run_col = "Run",
        quantity_col = "Abundance"
      )
    } else if (workflowType == "LFQ") {
      workflowData$column_mapping <- list(
        protein_col = "Protein.Ids",
        run_col = "Run",
        quantity_col = "Intensity"
      )
    } else {
      workflowData$column_mapping <- list(
        protein_col = "Protein.Ids",
        run_col = "Run",
        quantity_col = "Precursor.Quantity"
      )
    }
    logger::log_info("Inferred column_mapping for workflow operations.")
  }

  workflowType
}

runProtDesignImportConfirmationFlow <- function(
    workflowData,
    experimentPaths,
    importArtifacts,
    importedArtifacts,
    taxonId,
    organismName,
    session,
    qcTrigger = NULL,
    successMessage = "Design imported successfully!",
    successNotificationId = "importing_design",
    hydrateFastaSidecar = hydrateProtDesignImportedFastaSidecar,
    hydrateUniprotSidecar = hydrateProtDesignImportedUniprotSidecar,
    initializeWorkflowState = initializeProtDesignImportedWorkflowState,
    buildStateCheckpointFn = buildProtDesignStateCheckpoint,
    completePostCheckpointFn = completeProtDesignPostCheckpoint,
    designImported = NULL
) {
  # KIT-247 (VAL-239, OD-1 (D)): compared before the bus is hydrated; a changed design over later steps asks first.
  manager <- workflowData$state_manager
  if (inherits(manager, "DIAStateAdapter")) {
    stateName <- protDesignStateName(manager)
    later <- length(omicsDesignLaterStates(manager, stateName)) > 0L
    verdict <- if (later) compareOmicsDesignResult(manager, c(list(design_matrix = importedArtifacts$importedDesign,
      data = importedArtifacts$importedDataCln), if (!is.null(importedArtifacts$importedControlList))
      list(ruv_control_list = importedArtifacts$importedControlList)), stateName,
      omicsDesignCompared(manager, workflowData)) else "first"
    if (later && verdict %in% c("unchanged", "changed")) {
      importedConfig <- workflowData$config_list
      # KIT-277: the formula, the organism and the FASTA file of a save whose design and data are unchanged.
      detected <- if (identical(verdict, "unchanged")) protDesignLimitedChanges(workflowData, importArtifacts,
        experimentPaths, importedConfig, taxonId, organismName) else list()
      asking <- detected[intersect(names(detected), c("formula", "organism"))]
      if (!is.null(detected$fasta$steps)) asking$fasta <- detected$fasta
      # AUDIT I01 (VAL-277): the confirmed import runs inside the import's error handling, as the unconfirmed one does
      # in the shell: an error after Save is shown as "Error during import: ...", and the bus is put back as it was.
      flow <- function(cut) {
        # AUDIT C05: also the FASTA and UniProt tables the sidecars read from the folder before the checkpoint.
        # KIT-353 (R1-3): and the workflow type the import sets on the state owner, and the inferred column mapping.
        kept <- snapshotProtDesignImportState(workflowData)
        # KIT-277 (C05): and the project's copies the hydrate writes, with the recorded `fasta` input.
        keptFiles <- readProtDesignProjectCopies(experimentPaths, manager)
        tryCatch({
          workflowData$config_list <- importedConfig
          runProtDesignImportConfirmationFlowNow(workflowData, experimentPaths, importArtifacts,
          importedArtifacts, taxonId, organismName, session, qcTrigger, successMessage, successNotificationId,
          hydrateFastaSidecar, hydrateUniprotSidecar, initializeWorkflowState, buildStateCheckpointFn,
          completePostCheckpointFn, cut = cut, designImported = designImported)
        }, error = function(e) {
          restoreProtDesignImportState(workflowData, kept)
          restoreProtDesignProjectCopies(keptFiles, manager)
          msg <- paste("Error during import:", conditionMessage(e))
          logger::log_error(msg)
          shiny::removeModal()
          sayProtDesignImportNotes()
          shiny::showNotification(msg, type = "error", duration = 15)
          shiny::removeNotification(successNotificationId)
          invisible(NULL)
        })
      }
      # AUDIT I01 (b): the working notice is closed before the question (Cancel then leaves nothing behind).
      if (identical(verdict, "changed") || length(asking)) shiny::removeNotification(successNotificationId)
      return(invisible(runOmicsDesignResaveGate(session, verdict, later, commit = flow, unchanged = function() {
        on.exit(adoptProtDesignUnchangedFolder(workflowData, importArtifacts$importPath,
          importedArtifacts$importedGroupOrder, designImported, experimentPaths$source_dir), add = TRUE)
        shiny::removeNotification(successNotificationId)
        workflowData$config_list <- importedConfig
        # what was saved is said once the project's files are written
        held <- list()
        differ <- applyOmicsDesignUnchanged(workflowData, list(contrasts_tbl = importedArtifacts$importedContrasts,
          config_list = workflowData$config_list), "differential_expression", quiet = length(detected) > 0L,
          notify = function(...) held[[length(held) + 1L]] <<- list(...))
        showOmicsImportedComparisonNote(importedArtifacts$comparisonNote)
        carried <- !length(detected) || isTRUE(carryProtDesignLimited(workflowData, experimentPaths, importArtifacts,
          taxonId, organismName, detected, hydrateFastaSidecar))
        # Other comparisons with the same design and data are still this folder's design.
        wasBehind <- omicsDesignFilesAreBehind(manager)
        if (carried) {
          writeProtImportedDesignFiles(workflowData, experimentPaths, importArtifacts, importedArtifacts,
            importedArtifacts$importedDesign, shiny::isolate(workflowData$state_manager$workflow_type),
            lead = if (differ) "The imported comparisons are in use. Run the differential analysis again for them.")
        }
        if (omicsDesignFilesAreBehind(manager)) {
          setOmicsDesignStepStatus(workflowData, "pending")
        } else {
          if (wasBehind) setOmicsDesignStepStatus(workflowData, "complete")
          for (note in held) do.call(shiny::showNotification, note)
        }
      }, limited = asking)))
    }
  }
  runProtDesignImportConfirmationFlowNow(workflowData, experimentPaths, importArtifacts, importedArtifacts, taxonId,
    organismName, session, qcTrigger, successMessage, successNotificationId, hydrateFastaSidecar,
    hydrateUniprotSidecar, initializeWorkflowState, buildStateCheckpointFn, completePostCheckpointFn,
    designImported = designImported)
}

#' The committed folder's table becomes the session's imported table (`data_tbl`), as after an import of a search
#' result, where `data_cln` is that table too: without it a project opened from a saved folder had an empty Design page.
#' The same stored copy is used; a session owner also gets the sample summary the Design page is built from.
#' @noRd
adoptProtDesignImportedTable <- function(workflowData, ownFolder = FALSE) {
  table <- shiny::isolate(workflowData$data_cln)
  manager <- shiny::isolate(workflowData$state_manager)
  if (is.null(table)) return(invisible(NULL))
  shiny::isolate(setDIAOwnedPayload(workflowData, "data_tbl", table))
  if (!inherits(manager, "DIAStateAdapter")) return(invisible(NULL))
  type <- shiny::isolate(workflowData$config_list)$globalParameters$workflow_type
  values <- resolveDIAOwnedValue(table, manager)
  # The project's own folder holds the data of the import it records: how that was imported stays on record.
  stored <- if (ownFolder) getDIAImportMetadata(manager)$import_summary
  recordDIAImportMetadata(manager, values, list(data = values, psm_rollup = stored$psm_rollup,
    import_options = stored$import_options,
    data_type = if (isTRUE(type %in% c("DIA", "DIA_LIMPA"))) "peptide" else "protein",
    column_mapping = shiny::isolate(workflowData$column_mapping)), shiny::isolate(workflowData$data_tbl))
  invisible(NULL)
}

#' Proteomics' imported design written to the project (`writeOmicsImportedDesignFiles()`).
#' @noRd
writeProtImportedDesignFiles <- function(workflowData, experimentPaths, importArtifacts, importedArtifacts, design,
    workflowType, lead = NULL) {
  # read outside the session's domain: no dependency is taken
  held <- shiny::withReactiveDomain(NULL, shiny::isolate(list(config = workflowData$config_list,
    controls = workflowData$ruv_control_list)))
  written <- writeOmicsImportedDesignFiles(experimentPaths$source_dir, importArtifacts$designFile, design,
    importedArtifacts$importedContrasts, configList = held$config, controlList = held$controls,
    workflowType = workflowType, manager = shiny::withReactiveDomain(NULL, shiny::isolate(workflowData$state_manager)),
    lead = lead)
  # the project's data table now is the file this table was read from
  if (isTRUE(written)) {
    rememberOmicsDesignTableFile(shiny::isolate(workflowData$state_manager), experimentPaths$source_dir,
      importedArtifacts$importedDataCln)
  }
  invisible(written)
}

#' The import's commit (KIT-247: `runProtDesignImportConfirmationFlow` decides first); `cut` sets the previous design's
#' later states aside after the commit. KIT-368: `designImported` is the design tab's import signal, set once the
#' import is committed so that the builder adopts the imported design (NULL signals nothing).
#' @noRd
runProtDesignImportConfirmationFlowNow <- function(workflowData, experimentPaths, importArtifacts, importedArtifacts,
    taxonId, organismName, session, qcTrigger, successMessage, successNotificationId, hydrateFastaSidecar,
    hydrateUniprotSidecar, initializeWorkflowState, buildStateCheckpointFn, completePostCheckpointFn, cut = FALSE,
    designImported = NULL) {
  # KIT-277 (AUDIT Q03): the file the hydrate applies (decided on the state before it), recorded as the project's input.
  appliedFasta <- protDesignFastaSource(workflowData, importArtifacts$importPath, experimentPaths$source_dir,
    importArtifacts$fastaPath)$file
  organismSource <- protDesignOrganismSource(workflowData, taxonId, organismName, appliedFasta) # VAL-1203: before the import sets the bus
  startProtDesignImportNotes()
  hydrateFastaSidecar(
    workflowData = workflowData,
    importPath = importArtifacts$importPath,
    sourceDir = experimentPaths$source_dir,
    resultsDir = experimentPaths$results_dir,
    fastaPath = importArtifacts$fastaPath,
    organismName = organismName
  )

  hydrateUniprotSidecar(
    workflowData = workflowData,
    importPath = importArtifacts$importPath,
    sourceDir = experimentPaths$source_dir
  )

  workflowType <- initializeWorkflowState(
    workflowData = workflowData,
    importedDesign = importedArtifacts$importedDesign,
    importedDataCln = importedArtifacts$importedDataCln,
    importedContrasts = importedArtifacts$importedContrasts,
    taxonId = taxonId,
    organismName = organismName
  )
  adoptProtDesignFolderRecord(workflowData, importArtifacts$importPath)

  # A loaded session's control list goes before the folder's own is set (a refused import puts it back).
  dropSessionControlList(workflowData)
  # KIT-359: the supplied RUV control list the folder records (a folder that records none leaves the bus's).
  if (!is.null(importedArtifacts$importedControlList)) workflowData$ruv_control_list <- importedArtifacts$importedControlList
  workflowData$prot_design_log2_counts <- NULL
  stateName <- buildStateCheckpointFn(
    workflowData = workflowData,
    workflowType = workflowType,
    actionLabel = "Import",
    validateColumnMapping = TRUE
  )
  # VAL-1184 D4: the organism the folder's import is made with, after the checkpoint (a refused import records nothing);
  # the input-file record below writes the head.
  recordWorkflowOrganism(shiny::isolate(workflowData$state_manager), taxonId, organismName, publish = FALSE,
    source = organismSource)
  # KIT-026: the directory import reads its design (and FASTA, when one is found) from files. KIT-247 (AUDIT C05): recorded
  # after the checkpoint, so an import refused there is never named as the project's input.
  recordDIAWorkflowInputs(workflowData$state_manager, c(design_file = importArtifacts$designFile,
    fasta = appliedFasta))
  rememberOmicsDesignCommit(workflowData$state_manager, workflowData$design_matrix, workflowData$data_cln,
    workflowData$config_list, workflowData$ruv_control_list)
  written <- writeProtImportedDesignFiles(workflowData, experimentPaths, importArtifacts, importedArtifacts,
    shiny::isolate(workflowData$design_matrix), workflowType)
  didCut <- isTRUE(cut) && cutOmicsDesignHistory(workflowData$state_manager, stateName)
  # KIT-368: the builder adopts the imported design, in the group order the folder records (or first appearance).
  signalOmicsDesignImported(designImported, workflowData, importedArtifacts$importedGroupOrder)
  # KIT-177: the values the design step set to missing, named and counted.
  notifyProtDesignLog2Counts(workflowData)

  logger::log_info(sprintf("Import: S4 object saved to R6 state manager as '%s'", stateName))
  logger::log_info("Import: This state is now ACTIVE - QC modules will read from it")
  logger::log_info("Import: User can proceed to QC -> Accession Cleanup")

  pending <- completePostCheckpointFn(
    workflowData = workflowData,
    experimentPaths = experimentPaths,
    session = session,
    qcTrigger = qcTrigger,
    # files that are behind the session leave the step open, and no success is said
    successMessage = if (!omicsDesignFilesAreBehind(shiny::isolate(workflowData$state_manager))) successMessage,
    successNotificationId = successNotificationId
  )
  # The project's config.ini holds the imported formula, so a reopened project finds it (not beside an earlier design).
  if (isTRUE(written)) writeOmicsDaFormulaIni(experimentPaths$source_dir, shiny::isolate(workflowData$config_list), create = TRUE)
  countOmicsDesignFormula(workflowData, resolveOmicsDesignFormula(shiny::isolate(workflowData$config_list)))
  # The Design page lists the samples of `data_tbl`. Last: an import refused above leaves the session's table as it was.
  adoptProtDesignImportedTable(workflowData, omicsDesignOwnFolder(importArtifacts$importPath, experimentPaths$source_dir))
  if (!is.null(importedArtifacts$typeNotice)) {
    shiny::showNotification(importedArtifacts$typeNotice, type = "warning", duration = NULL, id = "prot_import_type")
  }
  showOmicsImportedComparisonNote(importedArtifacts$comparisonNote)
  endSessionFilledOptions(workflowData) # nothing above can refuse the import any more
  # After it: it takes away the notice of an earlier import.
  noteOmicsDesignOtherFolderData(importArtifacts$importPath, experimentPaths$source_dir)
  # KIT-412: after a background UniProt lookup this runs when it ends, in today's order.
  afterProtDesignPostCheckpoint(pending, function() {
    if (didCut) completeOmicsDesignCut(workflowData, "proteomics", experimentPaths)
  })

  invisible(list(
    workflowType = workflowType,
    stateName = stateName
  ))
}

runProtDesignImportObserverShell <- function(
    workflowData,
    experimentPaths,
    importPath,
    selectedFastaPath = NULL,
    taxonId,
    organismName,
    session,
    qcTrigger = NULL,
    resolveImportArtifacts = resolveProtDesignImportArtifacts,
    loadImportedArtifacts = loadProtDesignImportedConfigAndTables,
    runImportConfirmationFlow = runProtDesignImportConfirmationFlow,
    showNotification = shiny::showNotification,
    removeNotification = shiny::removeNotification,
    runDesignOnlyImport = runOmicsDesignOnlyImport,
    designFileName = NULL,
    designImported = NULL
) {
  importArtifacts <- resolveImportArtifacts(
    importPath = importPath,
    selectedFastaPath = selectedFastaPath
  )

  if (isTRUE(importArtifacts$designOnly)) {
    # KIT-350: the design builder's own save, on the data already imported (the organism, the configuration and the
    # FASTA of the data import stay).
    return(invisible(runDesignOnlyImport(workflowData, experimentPaths, importPath, qcTrigger,
      omicGuiConfig("proteomics"), session, designFileName, designImported)))
  }

  if (!isTRUE(importArtifacts$ok)) {
    logger::log_error(importArtifacts$errorMessage)
    showNotification(importArtifacts$errorMessage, type = "error", duration = 10)
    return(invisible(list(
      ok = FALSE,
      stage = "resolve",
      errorMessage = importArtifacts$errorMessage
    )))
  }

  showNotification("Importing design files...", id = "importing_design", duration = NULL)

  previousState <- NULL
  tryCatch({
    # KIT-247: the import reads the folder's config.ini into the bus; a changed design waiting for confirmation keeps
    # the session's own until Save (Cancel then changes nothing).
    previousConfig <- workflowData$config_list
    # KIT-353 (R1-3): a refused import puts back the type, the data and the configuration it found.
    previousState <- snapshotProtDesignImportState(workflowData)
    startProtDesignImportNotes()
    importedArtifacts <- loadImportedArtifacts(
      workflowData = workflowData,
      experimentPaths = experimentPaths,
      designFile = importArtifacts$designFile,
      dataClnFile = importArtifacts$dataClnFile,
      contrastFile = importArtifacts$contrastFile
    )

    flowResult <- runImportConfirmationFlow(
      workflowData = workflowData,
      experimentPaths = experimentPaths,
      importArtifacts = importArtifacts,
      importedArtifacts = importedArtifacts,
      taxonId = taxonId,
      organismName = organismName,
      session = session,
      qcTrigger = qcTrigger,
      designImported = designImported
    )
    if (is.character(flowResult) && length(flowResult) == 1L && flowResult %in% c("changed", "limited")) {
      workflowData$config_list <- previousConfig
    }
    # A committed import (a list) says them in its closing message, perhaps after the UniProt lookup.
    if (!is.list(flowResult)) sayProtDesignImportNotes(showNotification)

    invisible(list(
      ok = TRUE,
      importArtifacts = importArtifacts,
      importedArtifacts = importedArtifacts,
      flowResult = flowResult
    ))
  }, error = function(e) {
    msg <- paste("Error during import:", e$message)
    logger::log_error(msg)
    if (!is.null(previousState)) restoreProtDesignImportState(workflowData, previousState)
    sayProtDesignImportNotes(showNotification)
    showNotification(msg, type = "error", duration = 15)
    removeNotification("importing_design")
    invisible(list(
      ok = FALSE,
      stage = "run",
      errorMessage = msg
    ))
  })
}

#' The import window's organism boxes (KIT-369): the session's organism when it is set, else empty (VAL-1263).
#' "Set" is a finite positive taxon and a non-empty name; each on its own.
#' @noRd
protDesignModalOrganismDefaults <- function(workflowData = NULL) {
  taxon <- if (is.null(workflowData)) NULL else shiny::isolate(workflowData$taxon_id)
  name <- if (is.null(workflowData)) NULL else shiny::isolate(workflowData$organism_name)
  taxon <- if (is.atomic(taxon) && length(taxon) == 1L) suppressWarnings(as.numeric(taxon)) else NA_real_
  name <- if (is.character(name) && length(name) == 1L && !is.na(name) && nzchar(trimws(name))) name else NULL
  list(
    taxon_id = if (is.finite(taxon) && taxon > 0) taxon else NA_real_,
    organism_name = if (is.null(name)) "" else name
  )
}

#' The source an imported folder's record gives for its organism, for a window left empty (VAL-1203): such a number is
#' not one the user entered. NULL when a number was typed or the folder records none.
#' @return `list(organism = c(taxon, name), source)`.
#' @noRd
protDesignFolderSource <- function(importPath, typedTaxon) {
  if (!protOrganismTaxonUnset(typedTaxon)) return(NULL)
  record <- file.path(importPath %||% "", "analysis_record.json")
  if (!file.exists(record)) return(NULL)
  organism <- tryCatch(jsonlite::read_json(record)$organism, error = function(e) NULL)
  found <- protDesignFolderOrganism(importPath, typedTaxon, "")
  if (protOrganismTaxonUnset(found$taxon_id)) return(NULL)
  list(organism = c(format(found$taxon_id, scientific = FALSE, trim = TRUE), trimws(found$organism_name)),
    source = if (length(organism$source) == 1L) as.character(organism$source))
}

#' VAL-1263: an existing project keeps its number. When the window's number box is empty, the organism the imported folder's
#' analysis record names is used.
#' @param importPath The folder being imported.
#' @param taxonId,organismName The window's organism boxes.
#' @return `list(taxon_id, organism_name)`.
#' @noRd
protDesignFolderOrganism <- function(importPath, taxonId, organismName) {
  typed <- list(taxon_id = taxonId, organism_name = organismName)
  if (!protOrganismTaxonUnset(taxonId)) return(typed)
  record <- file.path(importPath %||% "", "analysis_record.json")
  if (!file.exists(record)) return(typed)
  organism <- tryCatch(jsonlite::read_json(record)$organism, error = function(e) NULL)
  taxon <- suppressWarnings(as.numeric(unlist(organism$taxon_id)))
  if (length(taxon) != 1L || !is.finite(taxon) || taxon <= 0) return(typed)
  list(taxon_id = taxon, organism_name = if (length(organism$organism_name) == 1L &&
    !nzchar(trimws(organismName %||% ""))) as.character(organism$organism_name) else organismName)
}

registerProtDesignImportModalShell <- function(
    input,
    output,
    session,
    resolvedVolumes,
    importFastaPath,
    workflowData = NULL,
    importDirState = NULL
) {
  shiny::observeEvent(input$import_fasta_file, {
    if (!is.null(input$import_fasta_file) && !is.integer(input$import_fasta_file)) {
      fileInfo <- shinyFiles::parseFilePaths(resolvedVolumes, input$import_fasta_file)
      if (nrow(fileInfo) > 0) {
        selectedPath <- as.character(fileInfo$datapath[1])
        importFastaPath(selectedPath)
        output$import_fasta_file_path <- shiny::renderText(selectedPath)
        # KIT-380: Browse fills the path box.
        shiny::updateTextInput(session, "import_fasta_typed", value = selectedPath)
      }
    }
  })

  # KIT-380: typed or pasted paths set the same state a Browse selection sets (the folder's state is `importDirState`).
  if (!is_test_mode() && !is.null(importDirState)) {
    registerChooserTypedPath(
      input, session, "import_fasta_typed", "file", c("fasta", "fa", "faa"),
      current = importFastaPath,
      accept = function(path) {
        importFastaPath(path)
        output$import_fasta_file_path <- shiny::renderText(path)
      }
    )
    shiny::observeEvent(input$import_dir, {
      picked <- shinyFiles::parseDirPath(resolvedVolumes, input$import_dir)
      if (length(picked) == 1L && nzchar(picked)) {
        importDirState$path(as.character(picked))
        shiny::updateTextInput(session, "import_dir_typed", value = as.character(picked))
      }
    })
    shiny::observeEvent(input$import_dir_typed, {
      syncChooserTypedPath(input$import_dir_typed, importDirState$seen, importDirState$path, importDirState$path,
        "dir", NULL, session, "import_dir_typed")
    })
  }

  shiny::observeEvent(list(input$import_dir, input$import_dir_typed, input$import_dir_text),
    clearOmicsDesignNoFolder(session), ignoreInit = TRUE)

  shiny::observeEvent(input$show_import_modal, {
    importFastaPath(NULL)

    ns <- session$ns
    dirWidget <- if (is_test_mode()) {
      testid(
        shiny::textInput(ns("import_dir_text"), "Import Directory Path:", value = "")
        , "prot-design-import-dir"
      )
    } else {
      # KIT-380 (DRAFT): a box beside the button takes a typed or pasted folder path.
      shiny::tagList(
        shinyFiles::shinyDirButton(ns("import_dir"), "Select Folder", "Choose a directory")
        , chooserPathInput(ns, "import_dir_typed", if (is.null(importDirState)) "" else importDirState$path() %||% "")
      )
    }

    fastaWidget <- if (is_test_mode()) {
      shiny::p("(FASTA selection not available in test mode)")
    } else {
      shiny::tagList(
        testid(
          shinyFiles::shinyFilesButton(
            ns("import_fasta_file")
            , "Select FASTA file (if not in import folder)"
            , "Choose File"
            , multiple = FALSE
            , icon = shiny::icon("file")
          )
          , "prot-design-import-fasta"
        )
        , chooserPathInput(ns, "import_fasta_typed") # KIT-380 (DRAFT)
      )
    }

    # KIT-369: the boxes show the session's organism (a saved folder's resume writes them back).
    organismDefaults <- protDesignModalOrganismDefaults(workflowData)

    shiny::showModal(shiny::modalDialog(
      title = "Import Existing Design Matrix",
      shiny::p("Select the folder with your design file ('design_matrix.tab', or another design*.tab file you will then pick; 'contrast_strings.tab' is optional). The design is applied to the data you have already imported; the organism and annotation file of that import stay. A folder saved earlier by MultiScholaR, with 'data_cln.tab', is restored as it was saved, and then the FASTA and organism below apply."),
      dirWidget,
      shiny::verbatimTextOutput(ns("import_dir_path"), placeholder = TRUE),
      shiny::hr(),
      # KIT-387 (DRAFT)
      shiny::p("Only for a folder saved earlier by MultiScholaR. For a design file alone these are not used: the FASTA file and organism of your import are kept."),
      shiny::h5("FASTA File (Optional)"),
      shiny::p("Used for protein accession cleanup. Found automatically in the import folder when it is there."),
      fastaWidget,
      shiny::br(),
      shiny::verbatimTextOutput(ns("import_fasta_file_path"), placeholder = TRUE),
      shiny::textOutput(ns("fasta_detection_status")),
      shiny::hr(),
      shiny::h5("Organism Information"),
      shiny::p(paste("Used to look up protein annotation in UniProt. Left empty, the number recorded in a saved",
        "MultiScholaR folder is used; without one, names are looked up for all species.")), # DRAFT
      testid(shiny::numericInput(ns("import_taxon_id"), "Taxonomy ID:", value = organismDefaults$taxon_id, min = 1), "prot-design-import-taxon"),
      # KIT-384 (DRAFT): the design window's line, without the import screen's FASTA clause.
      shiny::helpText(
        "The taxonomy ID is the NCBI number of the species, for example 9606 for human and 10090 for mouse. To find it by name, search ",
        shiny::tags$a("NCBI Taxonomy", href = "https://www.ncbi.nlm.nih.gov/taxonomy", target = "_blank"),
        "."
      ),
      testid(shiny::textInput(ns("import_organism_name"), "Organism Name:", value = organismDefaults$organism_name), "prot-design-import-organism"),
      footer = shiny::tagList(
        shiny::modalButton("Cancel"),
        testid(shiny::actionButton(ns("confirm_import"), "Import", class = "btn-primary"), "prot-design-import-confirm")
      )
    ))
  })

  if (is_test_mode()) {
    output$import_dir_path <- shiny::renderText({
      val <- input$import_dir_text
      if (is.null(val)) "" else val
    })
  } else {
    output$import_dir_path <- shiny::renderText({
      # KIT-380: the folder of the path box (typed, pasted or browsed); without a state, the browsed one.
      if (!is.null(importDirState)) {
        shiny::req(importDirState$path())
      } else {
        shiny::req(input$import_dir)
        shinyFiles::parseDirPath(resolvedVolumes, input$import_dir)
      }
    })
  }

  output$fasta_detection_status <- shiny::renderText({
    if (is_test_mode()) return("")
    importPath <- if (!is.null(importDirState)) {
      shiny::req(importDirState$path())
    } else {
      shiny::req(input$import_dir)
      shinyFiles::parseDirPath(resolvedVolumes, input$import_dir)
    }

    if (length(importPath) > 0 && dir.exists(importPath)) {
      fastaFiles <- list.files(importPath, pattern = "\\.fasta$|\\.fa$|\\.faa$", ignore.case = TRUE)
      if (length(fastaFiles) > 0) {
        paste("[OK] Found FASTA file:", fastaFiles[1])
      } else {
        "[WARNING] No FASTA file detected in folder. Upload one above if needed for accession cleanup."
      }
    } else {
      ""
    }
  })

  invisible(importFastaPath)
}

registerProtDesignImportConfirmationObserver <- function(
    input,
    resolvedVolumes,
    importFastaPath,
    workflowData,
    experimentPaths,
    session,
    qcTrigger = NULL,
    observeEventFn = shiny::observeEvent,
    reqFn = shiny::req,
    parseDirPathFn = shinyFiles::parseDirPath,
    removeModalFn = shiny::removeModal,
    runImportObserverShell = runProtDesignImportObserverShell,
    importDirState = NULL,
    designImported = NULL
) {
  askBeforeForeign <- installForeignDesignGuard(input, session, workflowData, experimentPaths, observeEventFn,
    removeModal = removeModalFn) # G1-07
  observeEventFn(input$confirm_import, {
    if (workflowPressRefused()) return(invisible(NULL))
    importPath <- if (is_test_mode()) {
      if (length(input$import_dir_text) == 0L || identical(input$import_dir_text, "")) showOmicsDesignNoFolder(session)
      reqFn(input$import_dir_text)
      input$import_dir_text
    } else if (!is.null(importDirState)) {
      # KIT-380: the box's text is read when Import is clicked, so a path pasted in the same moment is the one used; a
      # refused text imports nothing.
      if (!isTRUE(syncChooserTypedPath(input$import_dir_typed, importDirState$seen, importDirState$path,
        importDirState$path, "dir", NULL, session, "import_dir_typed"))) return(invisible(NULL))
      val <- importDirState$path()
      if (is.null(val) && !is.null(input$import_dir)) val <- parseDirPathFn(resolvedVolumes, input$import_dir)
      if (length(val) == 0L || identical(as.character(val), "")) showOmicsDesignNoFolder(session)
      reqFn(val)
      val
    } else {
      reqFn(input$import_dir)
      val <- parseDirPathFn(resolvedVolumes, input$import_dir)
      reqFn(val)
      val
    }

    removeModalFn()

    selectedFastaPath <- importFastaPath()
    organism <- protDesignFolderOrganism(importPath, input$import_taxon_id, input$import_organism_name)
    workflowData$prot_design_folder_organism <- protDesignFolderSource(importPath, input$import_taxon_id)
    taxonId <- organism$taxon_id
    organismName <- organism$organism_name
    askBeforeForeign(importPath, function() runImportObserverShell(
      workflowData = workflowData,
      experimentPaths = experimentPaths,
      importPath = importPath,
      selectedFastaPath = selectedFastaPath,
      taxonId = taxonId,
      organismName = organismName,
      session = session,
      qcTrigger = qcTrigger,
      designImported = designImported
    ))
  })
}

initializeProtDesignImportBootstrap <- function(
    input,
    session,
    experimentPaths,
    volumes = NULL,
    dirChooseFn = shinyFiles::shinyDirChoose,
    fileChooseFn = shinyFiles::shinyFileChoose,
    reactiveValFn = shiny::reactiveVal,
    isolateFn = shiny::isolate,
    getVolumesFn = shinyFiles::getVolumes,
    dirExistsFn = dir.exists,
    logInfo = logger::log_info
) {
  resolvedVolumes <- isolateFn({
    baseVolumes <- if (is.function(volumes)) {
      volumes()
    } else if (is.null(volumes)) {
      # KIT-380: the user's home folder leads the system's places.
      chooserVolumesWithHome(logTimedDriveListing("initializeProtDesignImportBootstrap", getVolumesFn()()))
    } else {
      volumes
    }

    if (!is.null(experimentPaths) &&
        !is.null(experimentPaths$base_dir) &&
        dirExistsFn(experimentPaths$base_dir)) {
      enhancedVolumes <- c("Project Base Dir" = experimentPaths$base_dir, baseVolumes)
      logInfo(paste("Added base_dir to volumes for easier navigation:", experimentPaths$base_dir))
      enhancedVolumes
    } else {
      baseVolumes
    }
  })

  if (!is_test_mode()) {
    dirChooseFn(input, "import_dir", roots = resolvedVolumes, session = session, allowDirCreate = FALSE)
    fileChooseFn(
      input,
      "import_fasta_file",
      roots = resolvedVolumes,
      session = session,
      filetypes = c("fasta", "fa", "faa")
    )
  }

  list(
    resolvedVolumes = resolvedVolumes,
    importFastaPath = reactiveValFn(NULL),
    # KIT-380: the folder of the path box, and the text last taken from it.
    importDirState = list(path = reactiveValFn(NULL), seen = new.env(parent = emptyenv()))
  )
}

# ------------------------------------------------------------------------------------------------
# KIT-277 (VAL-331, VAL-345, VAL-353): an Import Existing Design that changes only the model formula, the organism or the
# FASTA file asks first, and Save carries the change through. All texts are DRAFTS (VAL-41).
# ------------------------------------------------------------------------------------------------

#' KIT-277 (4.3, AUDIT Q03). Which table an Import Existing Design applies: one pure decision, used by the hydrate and by
#' the record of the `fasta` input. (1) the folder's `aa_seq_tbl_final.RDS`; (2) a `.fasta` file that is new to a project
#' that already holds a table (its hash is not the recorded `fasta` input's; read only when the session owner is a
#' reference-state owner and the file exists); (3) the project's `source_dir` table; (4) the `.fasta` file; else none.
#' @return `list(source = "folder_rds"|"fasta_new"|"project_table"|"fasta"|"none", file)`: `file` is the file that is
#'   applied (NULL for the project's own table and for none).
#' @noRd
protDesignFastaSource <- function(workflowData, importPath, sourceDir, fastaPath = NULL) {
  folderTable <- if (length(importPath)) file.path(importPath, "aa_seq_tbl_final.RDS") else character()
  if (length(folderTable) == 1L && file.exists(folderTable)) return(list(source = "folder_rds", file = folderTable))
  projectTable <- if (length(sourceDir)) file.path(sourceDir, "aa_seq_tbl_final.RDS") else character()
  heldInFile <- length(projectTable) == 1L && file.exists(projectTable)
  manager <- workflowData$state_manager
  if (!is.null(fastaPath) && inherits(manager, "DIAStateAdapter") && file.exists(fastaPath) &&
      (heldInFile || !is.null(workflowData$aa_seq_tbl_final))) {
    recorded <- manager$.context$snapshot$file_dependencies$fasta$sha256
    if (!identical(hashWorkflowFile(fastaPath), recorded)) return(list(source = "fasta_new", file = fastaPath))
  }
  if (heldInFile) return(list(source = "project_table", file = NULL))
  if (!is.null(fastaPath)) return(list(source = "fasta", file = fastaPath))
  list(source = "none", file = NULL)
}

#' KIT-277. The first Accession Cleanup state of the active history, or NULL when none has run.
#' @noRd
protDesignCleanupState <- function(manager) {
  history <- diaStateHistory(manager)
  hit <- history[history %in% c("protein_accession_cleaned", "peptide_accession_cleaned")]
  if (length(hit)) hit[[1L]] else NULL
}

#' KIT-277 (VAL-345 Q1, route table). The steps a FASTA change after Accession Cleanup sets aside, by route (draft).
#' @noRd
protDesignFastaSteps <- function(manager) {
  switch(shiny::isolate(manager$workflow_type) %||% "",
    DIA = c("Accession Cleanup", "Protein Intensity Filter", "Duplicate Removal", "Protein Replicate Filter",
      "normalisation", "correlation", "the differential analysis", "enrichment"),
    DIA_LIMPA = c("Peptide Accession Cleanup", "DPC Quantification", "Between-Sample Normalisation",
      "Peptide Count Filter", "Run Normalisation & RUV", "correlation", "RUV", "the differential analysis", "enrichment"),
    c("the four protein Quality Control steps (Accession Cleanup first)", "normalisation", "correlation",
      "the differential analysis", "enrichment"))
}

#' KIT-277. The organism of an import form against the bus's.
#' @return `c(from =, to =)` labels, or NULL when the organism and taxonomy id are the bus's (nothing to compare when the
#'   bus holds neither).
#' @noRd
protDesignOrganismChange <- function(workflowData, taxonId, organismName) {
  oldTaxon <- workflowData$taxon_id
  oldName <- workflowData$organism_name
  if (is.null(oldTaxon) && is.null(oldName)) return(NULL)
  # The taxonomy id decides when the bus holds one; the name only when it does not (a textual difference of the name
  # with the same taxonomy id is not a change of organism).
  same <- if (!is.null(oldTaxon)) identical(as.character(oldTaxon), as.character(taxonId)) else
    is.null(oldName) || identical(trimws(as.character(oldName)), trimws(as.character(organismName)))
  if (same) return(NULL)
  label <- function(name, taxon) {
    named <- length(name) == 1L && !is.na(name) && nzchar(trimws(name))
    if (!named && protOrganismTaxonUnset(taxon)) return("none entered")
    sprintf("%s (%s)", if (named) name else "unnamed organism", if (protOrganismTaxonUnset(taxon)) "no taxonomy id" else taxon)
  }
  c(from = label(oldName, oldTaxon), to = label(organismName, taxonId))
}

#' KIT-277. The FASTA change of an import whose design is unchanged: a `.fasta` new to the project, or a folder table that
#' is not the table in force.
#' @return `list(from, to, file, steps)` (`steps` NULL before Accession Cleanup: no question), or NULL.
#' @noRd
protDesignFastaChange <- function(workflowData, importArtifacts, experimentPaths) {
  choice <- protDesignFastaSource(workflowData, importArtifacts$importPath, experimentPaths$source_dir,
    importArtifacts$fastaPath)
  manager <- workflowData$state_manager
  # KIT-449 (KIT-277 I02): a `.fasta` added to a project that held no table is a change when it is not the recorded input.
  added <- identical(choice$source, "fasta") && inherits(manager, "DIAStateAdapter") && file.exists(choice$file) &&
    !identical(hashWorkflowFile(choice$file), manager$.context$snapshot$file_dependencies$fasta$sha256)
  if (!added && !choice$source %in% c("fasta_new", "folder_rds")) return(NULL)
  if (identical(choice$source, "folder_rds")) {
    projectTable <- file.path(experimentPaths$source_dir, "aa_seq_tbl_final.RDS")
    inForce <- workflowData$aa_seq_tbl_final %||% if (file.exists(projectTable)) readRDS(projectTable)
    if (!is.null(inForce) && identical(readRDS(choice$file), inForce)) return(NULL)
  }
  recorded <- manager$.context$snapshot$file_dependencies$fasta$name
  list(from = recorded %||% "none recorded", to = basename(choice$file), file = choice$file, added = added,
    steps = if (!is.null(protDesignCleanupState(manager))) protDesignFastaSteps(manager))
}

#' KIT-277. Every limited change of an import whose design and data are unchanged.
#' @return A named list of `formula`, `organism`, `fasta` (those that apply).
#' @noRd
protDesignLimitedChanges <- function(workflowData, importArtifacts, experimentPaths, config, taxonId, organismName) {
  manager <- workflowData$state_manager
  detected <- list(formula = omicsDesignFormulaChange(manager, workflowData, config),
    organism = protDesignOrganismChange(workflowData, taxonId, organismName),
    fasta = protDesignFastaChange(workflowData, importArtifacts, experimentPaths))
  Filter(Negate(is.null), detected)
}

#' KIT-277 (E-8, C05). The project files a limited Save or a confirmed import writes, read before the first write (bytes;
#' an absent file is recorded as absent), with the recorded `fasta` input.
#' @noRd
readProtDesignProjectCopies <- function(experimentPaths, manager) {
  cache <- if (length(experimentPaths$results_dir)) file.path(experimentPaths$results_dir, "cache", "uniprot_annotations")
  paths <- c(
    if (length(experimentPaths$source_dir)) file.path(experimentPaths$source_dir,
      c("aa_seq_tbl_final.RDS", "fasta_metadata.RDS", "uniprot_dat_cln.RDS")),
    if (length(cache)) file.path(cache, c("uniprot_annotations.RDS", "uniprot_results.tsv")))
  files <- lapply(stats::setNames(paths, paths), function(path) {
    if (file.exists(path)) readBin(path, "raw", file.size(path))
  })
  list(files = files, fasta_input = if (inherits(manager, "DIAStateAdapter")) manager$.context$snapshot$file_dependencies$fasta)
}

#' KIT-277. Puts `readProtDesignProjectCopies()`'s files and recorded `fasta` input back.
#' @noRd
restoreProtDesignProjectCopies <- function(kept, manager) {
  for (path in names(kept$files)) {
    bytes <- kept$files[[path]]
    if (is.null(bytes)) {
      if (file.exists(path)) unlink(path.expand(path), expand = FALSE)
    } else {
      dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
      writeBin(bytes, path)
    }
  }
  if (inherits(manager, "DIAStateAdapter")) {
    snapshot <- manager$.context$snapshot
    snapshot$file_dependencies$fasta <- kept$fasta_input
    publishDIAStateHead(manager$.context, snapshot)
  }
  invisible(NULL)
}

#' KIT-277. Save of a limited import: the changes carried through in the order FASTA, organism, formula, inside the import's
#' error handling (a failure puts the bus fields, the project files and the recorded input back and is shown as an import
#' error).
#' @param detected `protDesignLimitedChanges()`'s value.
#' @noRd
carryProtDesignLimited <- function(workflowData, experimentPaths, importArtifacts, taxonId, organismName, detected,
                                   hydrateFastaSidecar, notify = shiny::showNotification) {
  manager <- workflowData$state_manager
  fields <- c("config_list", "taxon_id", "organism_name", "aa_seq_tbl_final", "fasta_metadata", "uniprot_dat_cln",
    "uniprot_annotation_removed")
  keptBus <- lapply(stats::setNames(fields, fields), function(field) shiny::isolate(workflowData[[field]]))
  keptFiles <- readProtDesignProjectCopies(experimentPaths, manager)
  keptOrganism <- if (usesDIAReferenceStates(manager)) manager$.context$snapshot$organism
  tryCatch({
    if (!is.null(detected$fasta)) {
      fasta <- detected$fasta
      hydrateFastaSidecar(workflowData = workflowData, importPath = importArtifacts$importPath,
        sourceDir = experimentPaths$source_dir, resultsDir = experimentPaths$results_dir,
        fastaPath = importArtifacts$fastaPath, organismName = organismName)
      # KIT-449 (K449P-01): a file that left no table was not applied; the handler below puts everything back.
      if (is.null(shiny::isolate(workflowData$aa_seq_tbl_final))) {
        rlang::abort("The FASTA file could not be processed, so nothing was saved.")
      }
      # VAL-1203 (OS-04): an organism read from the earlier FASTA no longer says so; the input-file record below writes the head.
      if (usesDIAReferenceStates(manager) && identical(manager$.context$snapshot$organism$source, "fasta")) {
        kept <- manager$.context$snapshot$organism
        recordWorkflowOrganism(manager, kept$taxon_id, kept$organism_name, publish = FALSE)
      }
      recordDIAWorkflowInputs(manager, c(fasta = fasta$file))
      if (!is.null(fasta$steps)) {
        target <- shiny::isolate(diaStateHistory(manager))
        cleanup <- protDesignCleanupState(manager)
        removed <- target[match(cleanup, target):length(target)]
        target <- target[[match(cleanup, target) - 1L]]
        cutOmicsDesignHistory(manager, target)
        completeOmicsDesignCut(workflowData, "proteomics", experimentPaths, notify, cutText = function(removed) {
          paste0(omicsDesignLimitedNotice("fasta_cut", detail = fasta),
            if (isTRUE(removed)) " The earlier integration input of this omic was removed." else "")
        }, removedStates = removed)
      } else {
        notify(omicsDesignLimitedNotice("fasta_used", detail = fasta), type = "message")
      }
    }
    if (!is.null(detected$organism)) {
      older <- carryProtDesignOrganism(workflowData, experimentPaths, taxonId, organismName)
      notify(paste(c(omicsDesignLimitedNotice("organism"), older), collapse = " "), type = "message")
    }
    if (!is.null(detected$formula)) {
      notify(carryOmicsDesignFormula(workflowData, "proteomics", detected$formula[["to"]], "differential_expression"),
        type = "message")
      writeOmicsDaFormulaIni(experimentPaths$source_dir, shiny::isolate(workflowData$config_list))
    }
    invisible(TRUE)
  }, error = function(e) {
    for (field in fields) workflowData[[field]] <- keptBus[[field]]
    restoreWorkflowOrganism(manager, keptOrganism) # VAL-1184 D4
    restoreProtDesignProjectCopies(keptFiles, manager)
    msg <- paste("Error during import:", conditionMessage(e))
    logger::log_error(msg)
    shiny::removeModal()
    notify(msg, type = "error", duration = 15)
    invisible(FALSE)
  })
}

#' VAL-1203: the source of the organism the design window applies, read before the bus takes it. A value that differs from
#' what the bus holds was typed in the window ("user"). An unchanged value keeps the recorded source when the head records
#' the same organism; an empty number or name box records no source (NULL; VAL-1263: the window has no filled-in default).
#' @param workflowData Bus holding the organism before the import.
#' @param taxonId,organismName The window's organism boxes.
#' @param fastaFile The FASTA file the import applies, or NULL. A recorded "fasta" source is dropped when this file is not
#'   the recorded `fasta` input (the organism was read from an earlier file; OS-04).
#' @return One of "user", "default", the recorded source, or NULL.
#' @noRd
protDesignOrganismSource <- function(workflowData, taxonId, organismName, fastaFile = NULL) {
  busTaxon <- shiny::isolate(workflowData$taxon_id)
  busName <- shiny::isolate(workflowData$organism_name)
  taxon <- function(x) if (length(x) == 1L && !is.na(suppressWarnings(as.numeric(x)))) format(as.numeric(x), scientific = FALSE, trim = TRUE)
  name <- function(x) if (length(x) == 1L && !is.na(x) && nzchar(trimws(x))) trimws(as.character(x))
  busSet <- !is.null(taxon(busTaxon)) && !is.null(name(busName))
  if (busSet && identical(c(taxon(busTaxon), name(busName)), c(taxon(taxonId), name(organismName)))) {
    manager <- shiny::isolate(workflowData$state_manager)
    recorded <- if (usesDIAReferenceStates(manager)) manager$.context$snapshot$organism
    if (!identical(recorded$taxon_id, taxon(taxonId)) || !identical(recorded$organism_name, name(organismName))) return(NULL)
    if (identical(recorded$source, "fasta") && length(fastaFile) == 1L && file.exists(fastaFile) &&
        !identical(hashWorkflowFile(fastaFile), manager$.context$snapshot$file_dependencies$fasta$sha256)) return(NULL)
    recorded$source
  } else if (is.null(taxon(taxonId)) || is.null(name(organismName))) NULL else {
    folder <- shiny::isolate(workflowData$prot_design_folder_organism)
    if (identical(folder$organism, c(taxon(taxonId), name(organismName)))) folder$source else "user"
  }
}

#' KIT-277 (stage 2). On Save of an organism-only change: the bus takes the organism, the annotation is invalidated
#' everywhere it survives, the DA and the enrichment are set back, and the omic's earlier integration input is removed
#' (VAL-353 (2)). No network call here: the next DA or enrichment run fetches the annotation.
#' @noRd
carryProtDesignOrganism <- function(workflowData, experimentPaths, taxonId, organismName,
                                    notify = shiny::showNotification) {
  organismSource <- protDesignOrganismSource(workflowData, taxonId, organismName) # VAL-1203: before the bus takes it
  workflowData$taxon_id <- taxonId
  workflowData$organism_name <- organismName
  recordWorkflowOrganism(shiny::isolate(workflowData$state_manager), taxonId, organismName, source = organismSource) # VAL-1184 D4
  invalidateProtAnnotations(workflowData, experimentPaths)
  setOmicsDaBack(workflowData, "differential_expression", "enrichment_analysis")
  integrationDir <- experimentPaths$integration_dir %||%
    if (!is.null(experimentPaths$base_dir)) file.path(experimentPaths$base_dir, "integration")
  input <- tryCatch(removeOmicIntegrationInput(integrationDir, "proteomics"), error = function(e) {
    notify(cli::ansi_strip(conditionMessage(e)), type = "warning", duration = NULL)
    NULL
  })
  # what was set aside, for the caller's notice about the organism
  aside <- attr(input, "set_aside")
  invisible(if (length(aside)) workflowSummaryOlderInputText(aside, TRUE))
}
