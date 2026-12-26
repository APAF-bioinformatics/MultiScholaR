announceProtImportStart <- function(
    searchResultsPath
    , fastaPath
    , format
    , messageFn = message
) {
  messageFn("========================================")
  messageFn("[mod_prot_import] Starting data import process")
  messageFn("========================================")
  messageFn(sprintf("[mod_prot_import] Search results: %s", searchResultsPath))
  messageFn(sprintf("[mod_prot_import] FASTA file: %s", fastaPath))
  messageFn(sprintf("[mod_prot_import] Detected format: %s", format))

  invisible(list(
    searchResultsPath = searchResultsPath
    , fastaPath = fastaPath
    , format = format
  ))
}

recordProtImportImportedData <- function(
    dataImportResult
    , captureCheckpoint = .capture_checkpoint
    , logInfo = logger::log_info
    , messageFn = message
) {
  logInfo(sprintf("Data imported successfully. Rows: %d", nrow(dataImportResult$data)))
  captureCheckpoint(dataImportResult, "cp01", "raw_imported")
  messageFn(sprintf("[mod_prot_import] Data imported: %d rows", nrow(dataImportResult$data)))

  invisible(dataImportResult)
}

recordProtImportSetupLog <- function(
    workflowData
    , dataImportResult
    , format
    , useShinyFiles
    , searchResultsPath
    , fastaPath
    , searchResultsStandard = NULL
    , fastaFileStandard = NULL
    , taxonId
    , organismName
    , mixedSpeciesFasta = FALSE
    , resolveFilename = resolveProtImportInputFilename
    , finalizeSetupState = finalizeProtImportSetupState
    , logInfo = logger::log_info
) {
  logInfo("Creating processing log...")

  search_filename <- resolveFilename(
    useShinyFiles = useShinyFiles
    , resolvedPath = searchResultsPath
    , standardInput = searchResultsStandard
  )

  fasta_filename <- resolveFilename(
    useShinyFiles = useShinyFiles
    , resolvedPath = fastaPath
    , standardInput = fastaFileStandard
  )

  finalizeSetupState(
    workflowData = workflowData
    , dataImportResult = dataImportResult
    , format = format
    , searchFilename = search_filename
    , fastaFilename = fasta_filename
    , taxonId = taxonId
    , organismName = organismName
    , mixedSpeciesFasta = mixedSpeciesFasta
  )

  logInfo("Processing log created successfully")

  invisible(list(
    searchFilename = search_filename
    , fastaFilename = fasta_filename
  ))
}

startProtImportProcessing <- function(
    searchResultsPath
    , fastaPath
    , format
    , localData
    , ns
    , requireValue = shiny::req
    , announceStart = announceProtImportStart
    , buildProcessingModal = buildProtImportProcessingModal
    , showModal = shiny::showModal
    , showNotification = shiny::showNotification
    # Outside a Shiny session (the module's function-level tests) there is no notification to remove.
    , removeNotification = function(id) if (!is.null(shiny::getDefaultReactiveDomain())) shiny::removeNotification(id)
) {
  # KIT-101 F-11: a refused import says which file is missing before the gate stops it.
  missing <- c("a search results file", "a FASTA file")[!c(shiny::isTruthy(searchResultsPath), shiny::isTruthy(fastaPath))]
  if (length(missing)) {
    showNotification(sprintf("Please choose %s before processing the data.", paste(missing, collapse = " and ")), type = "warning")
  }
  requireValue(searchResultsPath)
  requireValue(fastaPath)

  localData$processing <- TRUE
  localData$import_error <- NULL
  # KIT-250: a new import starts with no organism dialog waiting and no earlier Cancel shown.
  localData$waiting_for_organism_selection <- FALSE
  localData$organism_unconfirmed <- FALSE
  removeNotification(PROT_IMPORT_ORGANISM_CANCELLED_ID)

  announceStart(
    searchResultsPath = searchResultsPath
    , fastaPath = fastaPath
    , format = format
  )

  showModal(buildProcessingModal(ns))

  invisible(list(
    searchResultsPath = searchResultsPath
    , fastaPath = fastaPath
    , format = format
  ))
}

loadProtImportConfigurationResources <- function(
    workflowData
    , experimentPaths
    , useShinyFiles
    , configFilePath = NULL
    , configFileStandard = NULL
    , uniprotMappingFile = NULL
    , uniprotMappingStandard = NULL
    , uniparcMappingFile = NULL
    , uniparcMappingStandard = NULL
    , updateStatus = updateProtImportProcessingStatus
    , messageFn = message
    , resolveUploadPath = resolveProtImportOptionalUploadPath
    , loadConfiguration = loadProtImportConfiguration
    , storeConfiguration = storeProtImportConfiguration
    , loadOptionalMappings = loadProtImportOptionalMappings
    , readConfig = readConfigFile
    , showNotification = shiny::showNotification
    , logInfo = logger::log_info
    , logError = logger::log_error
    , getDefaultConfig = getDefaultProteomicsConfig
    , fileExists = file.exists
    , fileCopy = file.copy
    , downloadFile = download.file
    , systemFileFn = system.file
    , readOptionalMapping = readProtImportOptionalMapping
) {
  updateStatus("Loading configuration...")
  messageFn("[mod_prot_import] Loading configuration")

  config_path <- resolveUploadPath(
    useShinyFiles = useShinyFiles
    , shinyPath = configFilePath
    , standardInput = configFileStandard
  )

  config_list <- loadConfiguration(
    configPath = config_path
    , experimentPaths = experimentPaths
    , readConfig = readConfig
    , showNotification = showNotification
    , logInfo = logInfo
    , logError = logError
    , getDefaultConfig = getDefaultConfig
    , fileExists = fileExists
    , fileCopy = fileCopy
    , downloadFile = downloadFile
    , systemFileFn = systemFileFn
  )
  # A new data file has had no sample removed: the record an earlier design left in config.ini does not apply to it.
  config_list$sampleRoles <- NULL

  storeConfiguration(
    workflowData = workflowData
    , configList = config_list
    , logInfo = logInfo
  )

  uniprot_path <- resolveUploadPath(
    useShinyFiles = useShinyFiles
    , shinyPath = uniprotMappingFile
    , standardInput = uniprotMappingStandard
  )

  uniparc_path <- resolveUploadPath(
    useShinyFiles = useShinyFiles
    , shinyPath = uniparcMappingFile
    , standardInput = uniparcMappingStandard
  )

  loadOptionalMappings(
    workflowData = workflowData
    , uniprotPath = uniprot_path
    , uniparcPath = uniparc_path
    , readOptionalMapping = readOptionalMapping
    , logInfo = logInfo
    , logError = logError
  )

  invisible(list(
    configPath = config_path
    , configList = config_list
    , uniprotPath = uniprot_path
    , uniparcPath = uniparc_path
  ))
}

finalizeProtImportProcessing <- function(
    workflowData
    , localData
    , dataImportResult
    , format
    , updateStatus = updateProtImportProcessingStatus
    , messageFn = message
    , completeSuccessState = completeProtImportSuccessState
) {
  updateStatus("Finalizing import...")
  messageFn("[mod_prot_import] Finalizing import")

  updated_status <- completeSuccessState(
    workflowData = workflowData
    , localData = localData
    , dataImportResult = dataImportResult
    , format = format
    , messageFn = messageFn
  )

  invisible(list(
    updatedStatus = updated_status
    , format = format
  ))
}

readProtImportDataWithStatus <- function(
    format
    , searchResultsPath
    , input
    , updateStatus = updateProtImportProcessingStatus
    , logInfo = logger::log_info
    , importDataByFormat = importProtImportDataByFormat
    , recordImportedData = recordProtImportImportedData
    , importDiann = importDIANNData
    , importSpectronaut = importSpectronautData
    , importFragpipe = importFragPipeData
    , importMaxquant = importMaxQuantData
    , importPdTmt = importProteomeDiscovererTMTData
    , logError = logger::log_error
    , captureCheckpoint = .capture_checkpoint
    , messageFn = message
    , showNotification = shiny::showNotification
    , psmRollup = NULL
    , unreadChannels = NULL
    , repeatedPlexes = NULL
) {
  updateStatus(sprintf("Reading %s data...", toupper(format)))
  logInfo(sprintf("Reading %s data from %s", format, searchResultsPath))

  # P-05: the readers' notice (missing-value text read as NA, with the count per token) is shown to the user.
  import_arguments <- list(
    format = format
    , searchResultsPath = searchResultsPath
    , input = input
    , importDiann = importDiann
    , importSpectronaut = importSpectronaut
    , importFragpipe = importFragpipe
    , importMaxquant = importMaxquant
    , importPdTmt = importPdTmt
    , logError = logError
  )
  # KIT-302: the roll-up options of a confirmed PSM import reach the reader only when there are some.
  if (!is.null(psmRollup)) import_arguments$psmRollup <- psmRollup
  if (!is.null(unreadChannels)) import_arguments$unreadChannels <- unreadChannels
  if (!is.null(repeatedPlexes)) import_arguments$repeatedPlexes <- repeatedPlexes
  data_import_result <- withCallingHandlers(do.call(importDataByFormat, import_arguments), prot_import_missing_tokens = function(notice) {
    logInfo(conditionMessage(notice))
    showNotification(conditionMessage(notice), type = "warning", duration = 15) # KIT-345 (P16): closes itself
    rlang::cnd_muffle(notice)
  })

  if (is.list(data_import_result) && !is.null(data_import_result$psm_rollup)) {
    logInfo(formatProtImportPsmNotice(data_import_result$psm_rollup))
    showNotification(formatProtImportPsmNotice(data_import_result$psm_rollup), type = "message", duration = NULL)
  }

  recordImportedData(
    dataImportResult = data_import_result
    , captureCheckpoint = captureCheckpoint
    , logInfo = logInfo
    , messageFn = messageFn
  )

  invisible(data_import_result)
}

applyProtImportWorkflowWithStatus <- function(
    workflowData
    , dataImportResult
    , format
    , fastaPath
    , organismName
    , experimentPaths
    , sanitizeNames = FALSE
    , updateStatus = updateProtImportProcessingStatus
    , applyImportResult = applyProtImportResultToWorkflow
    , processFastaData = processProtImportFastaData
    , logInfo = logger::log_info
    , logWarn = logger::log_warn
    , showNotification = shiny::showNotification
    , sanitizeRunNames = sanitizeProtImportRunNames
    , processFasta = processFastaFile
    , deferFasta = FALSE
) {
  updateStatus("Storing imported data...")

  if (isTRUE(sanitizeNames)) {
    updateStatus("Sanitizing sample names...")
  }

  applyImportResult(
    workflowData = workflowData
    , dataImportResult = dataImportResult
    , format = format
    , fastaPath = fastaPath
    , sanitizeNames = sanitizeNames
    , logInfo = logInfo
    , showNotification = showNotification
    , sanitizeRunNames = sanitizeRunNames
  )

  if (isTRUE(deferFasta)) return(invisible(NULL))

  updateStatus("Processing FASTA file...")

  processFastaData(
    workflowData = workflowData
    , fastaPath = fastaPath
    , organismName = organismName
    , experimentPaths = experimentPaths
    , processFasta = processFasta
    , logInfo = logInfo
    , logWarn = logWarn
  )

  invisible(list(
    sanitizeNames = sanitizeNames
    , fastaPath = fastaPath
  ))
}

runProtImportMixedSpeciesAnalysisIfNeeded <- function(
    workflowData
    , localData
    , dataImportResult
    , fastaPath
    , session
    , mixedSpeciesFasta = FALSE
    , analyzeMixedSpeciesData = analyzeProtImportMixedSpeciesData
    , updateStatus = updateProtImportProcessingStatus
    , messageFn = message
    , logInfo = logger::log_info
    , logWarn = logger::log_warn
    , showNotification = shiny::showNotification
    , extractOrganisms = extractOrganismsFromFasta
    , analyzeDistribution = analyzeOrganismDistribution
    , buildSelectionModal = buildProtImportOrganismSelectionModal
    , showModal = shiny::showModal
    , organismName = NULL
    , taxonId = NULL
) {
  if (!isTRUE(mixedSpeciesFasta)) {
    return(FALSE)
  }

  # KIT-265: FASTA processing failed (its handler logs and leaves no table): the organisms cannot be counted, so the
  # import is refused rather than completed on the form's organism, which the form said would be chosen in a window.
  if (is.null(workflowData$aa_seq_tbl_final)) {
    abortProtImportOrganismUnavailable(paste0(
      "The import was stopped: the FASTA file could not be read or processed, so the organisms in it cannot be "
      , "counted. Nothing was imported. Check that the file is a FASTA file of protein sequences, or "
      , PROT_IMPORT_UNTICK_ADVICE
    ))
  }

  analyzeMixedSpeciesData(
    workflowData = workflowData
    , localData = localData
    , dataImportResult = dataImportResult
    , fastaPath = fastaPath
    , session = session
    , updateStatus = updateStatus
    , messageFn = messageFn
    , logInfo = logInfo
    , logWarn = logWarn
    , showNotification = showNotification
    , extractOrganisms = extractOrganisms
    , analyzeDistribution = analyzeDistribution
    , buildSelectionModal = buildSelectionModal
    , showModal = showModal
    , organismName = organismName
    , taxonId = taxonId
  )
}

runProtImportProcessingSafely <- function(
    runProcessing
    , workflowData
    , localData
    , logError = logger::log_error
    , resetWorkflowState = resetProtImportWorkflowStateOnError
    , removeModal = shiny::removeModal
) {
  # A project that already holds an import keeps it when the new one fails.
  earlier <- if (protImportHoldsImport(workflowData)) {
    snapshotProtImportState(workflowData, localData, shiny::isolate(localData$experiment_paths))
  }
  tryCatch(
    {
      result <- runProcessing()
      # Kept while the organism window is open: its Cancel puts the earlier import back.
      waiting <- isTRUE(shiny::isolate(localData$waiting_for_organism_selection))
      localData$earlier_import <- if (waiting) earlier
      if (!waiting) dropProtImportSnapshotCopies(earlier)
      result
    }
    , error = function(e) {
      # A refused route change leaves the existing import as it is (nothing has been replaced yet).
      if (inherits(e, "workflow_route_fixed")) {
        logError(paste("Import refused:", e$message))
        dropProtImportSnapshotCopies(earlier)
        removeModal()
        localData$import_error <- PROT_IMPORT_ROUTE_FIXED_TEXT
        localData$processing <- FALSE
        return(invisible(NULL))
      }
      reset_arguments <- list(
        workflowData = workflowData
        , localData = localData
        , errorMessage = e$message
        , logError = logError
      )
      if (!is.null(earlier)) reset_arguments$earlierImport <- earlier
      do.call(resetWorkflowState, reset_arguments)
    }
  )
}
