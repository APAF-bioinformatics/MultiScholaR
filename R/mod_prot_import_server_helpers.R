createProtImportLocalData <- function(
    reactiveValuesFn = shiny::reactiveValues
) {
  reactiveValuesFn(
    processing = FALSE,
    detected_format = NULL,
    format_confidence = NULL,
    search_results_file = NULL,
    fasta_file_path = NULL,
    uniprot_mapping_file = NULL,
    uniparc_mapping_file = NULL,
    config_file_path = NULL,
    organism_distribution = NULL,
    organism_mapping = NULL,
    pending_import_completion = FALSE,
    waiting_for_organism_selection = FALSE,
    organism_unconfirmed = FALSE,
    import_error = NULL,
    detection_error = NULL,
    format_missing = NULL,
    format_problem = NULL,
    earlier_import = NULL,
    restart_pending = FALSE
  )
}

registerProtImportShinyFileInputs <- function(
    input,
    output,
    session,
    localData,
    volumes,
    registerChooserFn = registerProtImportShinyFileChooser,
    handleSelectionFn = handleProtImportShinyFileSelection,
    observeEventFn = shiny::observeEvent,
    registerTypedPathFn = registerChooserTypedPath
) {
  specs <- list(
    list(
      inputId = "search_results",
      filetypes = c("tsv", "txt", "tab", "csv", "xlsx", "zip", "parquet"),
      localField = "search_results_file",
      outputId = "search_results_path",
      catchErrors = TRUE
    ),
    list(
      inputId = "fasta_file",
      filetypes = c("fasta", "fa", "faa"),
      localField = "fasta_file_path",
      outputId = "fasta_file_path",
      catchErrors = FALSE
    ),
    list(
      inputId = "uniprot_mapping",
      filetypes = c("tsv", "txt", "tab"),
      localField = "uniprot_mapping_file",
      outputId = "uniprot_mapping_path",
      catchErrors = FALSE
    ),
    list(
      inputId = "uniparc_mapping",
      filetypes = c("tsv", "txt", "tab"),
      localField = "uniparc_mapping_file",
      outputId = "uniparc_mapping_path",
      catchErrors = FALSE
    ),
    list(
      inputId = "config_file",
      filetypes = c("ini", "cfg"),
      localField = "config_file_path",
      outputId = "config_file_path",
      catchErrors = FALSE
    )
  )

  for (spec in specs) {
    registerChooserFn(
      input = input,
      inputId = spec$inputId,
      volumes = volumes,
      session = session,
      filetypes = spec$filetypes
    )

    local({
      current_spec <- spec
      typed_id <- paste0(current_spec$inputId, "_typed")
      observeEventFn(input[[current_spec$inputId]], {
        handleSelectionFn(
          selectedInput = input[[current_spec$inputId]],
          volumes = volumes,
          localData = localData,
          localField = current_spec$localField,
          output = output,
          outputId = current_spec$outputId,
          catchErrors = current_spec$catchErrors,
          session = session,
          typedId = typed_id
        )
      })
      # KIT-380: a typed or pasted path sets the same state a Browse selection sets.
      registerTypedPathFn(
        input = input,
        session = session,
        typedId = typed_id,
        kind = "file",
        extensions = current_spec$filetypes,
        current = function() localData[[current_spec$localField]],
        accept = function(path) {
          localData[[current_spec$localField]] <- path
          output[[current_spec$outputId]] <- shiny::renderText(path)
        }
      )
    })
  }

  invisible(volumes)
}

createProtImportPathResolvers <- function(
    input,
    localData,
    useShinyFiles,
    reactiveFn = shiny::reactive,
    resolvePrimaryUploadPathFn = resolveProtImportPrimaryUploadPath,
    resolveActiveFormatFn = resolveActiveProtImportFormat
) {
  list(
    searchResultsPath = reactiveFn({
      resolvePrimaryUploadPathFn(
        useShinyFiles = useShinyFiles,
        shinyPath = localData$search_results_file,
        standardInput = input$search_results_standard
      )
    }),
    fastaPath = reactiveFn({
      resolvePrimaryUploadPathFn(
        useShinyFiles = useShinyFiles,
        shinyPath = localData$fasta_file_path,
        standardInput = input$fasta_file_standard
      )
    }),
    activeFormat = reactiveFn({
      resolveActiveFormatFn(
        formatOverride = input$format_override,
        detectedFormat = localData$detected_format
      )
    })
  )
}

# KIT-419: after the mixed-species organism filter on the owner path, the Data Summary counts come from the import
# metadata re-recorded for the filtered table (KIT-415). Every other case returns the import-time log unchanged.
protImportSummaryLogAfterFilter <- function(setupImportLog) {
  if (!isTRUE(setupImportLog$mixed_species_selection$filter_applied)) return(setupImportLog)
  manager <- getDIAActiveManager()
  if (!inherits(manager, "DIAStateAdapter")) return(setupImportLog)
  recorded <- getDIAImportMetadata(manager)$import_summary
  for (field in c("n_rows", "n_runs", "n_proteins", "n_peptides")) {
    if (!is.null(recorded[[field]])) setupImportLog[[field]] <- recorded[[field]]
  }
  setupImportLog
}

registerProtImportOutputs <- function(
    output,
    workflowData,
    localData,
    session,
    activeFormatReactive,
    renderUiFn = shiny::renderUI,
    renderDtFn = DT::renderDT,
    buildFormatDetectionUiFn = buildProtImportFormatDetectionUi,
    buildFormatSpecificOptionsUiFn = buildProtImportFormatSpecificOptionsUi,
    buildOrganismDistributionTableFn = buildProtImportOrganismDistributionTable,
    buildStatusUiFn = buildProtImportStatusUi,
    buildDataSummaryUiFn = buildProtImportDataSummaryUi,
    reqFn = shiny::req
) {
  output$format_detection <- renderUiFn({
    card_arguments <- list(
      detectedFormat = localData$detected_format,
      formatConfidence = localData$format_confidence,
      detectionError = localData$detection_error
    )
    if (length(localData$format_missing)) card_arguments$missing <- localData$format_missing
    if (!is.null(localData$format_problem)) card_arguments$problem <- localData$format_problem
    if (!is.null(localData$psm_info)) card_arguments$psm <- TRUE
    do.call(buildFormatDetectionUiFn, card_arguments)
  })

  output$format_specific_options <- renderUiFn({
    options_arguments <- list(
      format = activeFormatReactive(),
      ns = session$ns
    )
    # KIT-302: the PSM confirmation box needs the detection result; other formats are called as before.
    if (!is.null(localData$psm_info)) {
      options_arguments$psmInfo <- localData$psm_info
      options_arguments$psmRollup <- localData$psm_rollup
    }
    do.call(buildFormatSpecificOptionsUiFn, options_arguments)
  })

  output$organism_dist_table <- renderDtFn({
    reqFn(localData$organism_distribution)
    buildOrganismDistributionTableFn(localData$organism_distribution)
  })

  output$import_status <- renderUiFn({
    # After an import the route is fixed for the project: lock the choice (the help text under it says why).
    if (!is.null(workflowData$data_tbl)) tryCatch(shinyjs::disable("dia_route"), error = function(e) NULL)
    changed <- isTRUE(workflowData$page_states$setup_import_changed)
    if (changed && is.null(localData$import_error) && !isTRUE(localData$processing)) return(NULL)
    buildStatusUiFn(
      isProcessing = localData$processing,
      dataTbl = workflowData$data_tbl,
      dataFormat = workflowData$data_format,
      dataType = workflowData$data_type,
      waitingForOrganism = localData$waiting_for_organism_selection,
      organismUnconfirmed = localData$organism_unconfirmed,
      importError = localData$import_error
    )
  })

  output$data_summary <- renderUiFn({
    # Data opened from a checkpoint or a session: the earlier import's record describes other data.
    log <- if (isTRUE(localData$restored)) {
      protImportRestoredSummaryLog(workflowData)
    } else {
      protImportSummaryLogAfterFilter(workflowData$processing_log$setup_import)
    }
    if (isTRUE(localData$restored) && is.null(log)) return(NULL)
    summary_arguments <- list(
      dataTbl = workflowData$data_tbl,
      setupImportLog = log,
      organismPending = isTRUE(localData$waiting_for_organism_selection) || isTRUE(localData$organism_unconfirmed)
    )
    # With several plexes, a saved design in which they coincide with the groups is said here.
    if (length(summary_arguments$setupImportLog$tmt_plexes) > 1L && protImportBatchAliased(workflowData$design_matrix)) {
      summary_arguments$batchAliased <- TRUE
    }
    do.call(buildDataSummaryUiFn, summary_arguments)
  })

  invisible(output)
}

#' The Data Summary of opened data, from the summary stored with it; NULL where none is stored.
#' @noRd
protImportRestoredSummaryLog <- function(workflowData) {
  manager <- workflowData$state_manager
  if (!inherits(manager, "DIAStateAdapter")) return(NULL)
  stored <- tryCatch(getDIAImportMetadata(manager)$import_summary, error = function(error) NULL)
  if (is.null(stored)) return(NULL)
  c(stored, list(detected_format = workflowData$data_format, data_type = workflowData$data_type,
    organism = workflowData$organism_name %||% "not recorded", taxon_id = workflowData$taxon_id %||% "not recorded"))
}

#' Whether the saved design's batches cannot be separated from its groups.
#' @noRd
protImportBatchAliased <- function(design) {
  tryCatch(identical(omicBatchDeclaration(as.data.frame(design), "group")$class, "aliased"), error = function(e) FALSE)
}

registerProtImportObservers <- function(
    input,
    output,
    session,
    workflowData,
    localData,
    experimentPaths,
    useShinyFiles,
    searchResultsPathReactive,
    fastaPathReactive,
    activeFormatReactive,
    updateCheckpointCaptureFn = updateProtImportCheckpointCaptureOption,
    toggleMixedSpeciesInputsFn = toggleProtImportMixedSpeciesInputs,
    runFormatDetectionFn = runProtImportFormatDetection,
    startProcessingFn = startProtImportProcessing,
    runProcessingSafelyFn = runProtImportProcessingSafely,
    readDataWithStatusFn = readProtImportDataWithStatus,
    applyWorkflowWithStatusFn = applyProtImportWorkflowWithStatus,
    runMixedSpeciesAnalysisIfNeededFn = runProtImportMixedSpeciesAnalysisIfNeeded,
    loadConfigurationResourcesFn = loadProtImportConfigurationResources,
    recordSetupLogFn = recordProtImportSetupLog,
    finalizeProcessingFn = finalizeProtImportProcessing,
    confirmOrganismSelectionFn = confirmProtImportOrganismSelection,
    cancelOrganismSelectionFn = cancelProtImportOrganismSelection,
    updateStatusFn = updateProtImportProcessingStatus,
    inspectChannelsFn = inspectPdTmtChannels,
    removeModalFn = shiny::removeModal,
    importDataByFormatFn = importProtImportDataByFormat,
    recordImportedDataFn = recordProtImportImportedData,
    importDiannFn = importDIANNData,
    importSpectronautFn = importSpectronautData,
    importFragpipeFn = importFragPipeData,
    importMaxquantFn = importMaxQuantData,
    importPdTmtFn = importProteomeDiscovererTMTData,
    applyImportResultFn = applyProtImportResultToWorkflow,
    processFastaDataFn = processProtImportFastaData,
    sanitizeRunNamesFn = sanitizeProtImportRunNames,
    processFastaFn = processFastaFile,
    analyzeMixedSpeciesDataFn = analyzeProtImportMixedSpeciesData,
    extractOrganismsFn = extractOrganismsFromFasta,
    analyzeDistributionFn = analyzeOrganismDistribution,
    buildSelectionModalFn = buildProtImportOrganismSelectionModal,
    loadConfigurationFn = loadProtImportConfiguration,
    storeConfigurationFn = storeProtImportConfiguration,
    loadOptionalMappingsFn = loadProtImportOptionalMappings,
    resolveFilenameFn = resolveProtImportInputFilename,
    finalizeSetupStateFn = finalizeProtImportSetupState,
    completeSuccessStateFn = completeProtImportSuccessState,
    observeEventFn = shiny::observeEvent,
    reqFn = shiny::req,
    showNotificationFn = shiny::showNotification,
    showModalFn = shiny::showModal,
    readConfigFn = readConfigFile,
    getDefaultConfigFn = getDefaultProteomicsConfig,
    readOptionalMappingFn = readProtImportOptionalMapping,
    fileExistsFn = file.exists,
    fileCopyFn = file.copy,
    downloadFileFn = download.file,
    systemFileFn = system.file,
    logInfo = logger::log_info,
    logError = logger::log_error,
    logWarn = logger::log_warn,
    messageFn = message
) {
  # The Design page leaves its entries while the organism window is open.
  if (is.environment(tryCatch(session$userData, error = function(e) NULL))) {
    session$userData$prot_organism_window <- function() localData$waiting_for_organism_selection
  }
  # A test that passes a stand-in session has no page to draw.
  if (inherits(session, c("ShinySession", "session_proxy", "MockShinySession"))) {
    registerProtImportPage(input, output, session, workflowData, localData, searchResultsPathReactive,
      fastaPathReactive, activeFormatReactive)
  }
  observeEventFn(input$capture_checkpoints, {
    updateCheckpointCaptureFn(
      captureCheckpoints = input$capture_checkpoints,
      optionsFn = options,
      logInfo = logInfo
    )
  }, ignoreInit = FALSE)

  observeEventFn(input$mixed_species_fasta, {
    toggleMixedSpeciesInputsFn(
      mixedSpeciesFasta = input$mixed_species_fasta,
      disableInput = shinyjs::disable,
      enableInput = shinyjs::enable,
      messageFn = messageFn
    )
  }, ignoreInit = FALSE)

  observeEventFn(searchResultsPathReactive(), {
    file_path <- searchResultsPathReactive()
    reqFn(file_path)

    runFormatDetectionFn(
      filePath = file_path,
      useShinyFiles = useShinyFiles,
      localData = localData,
      searchResultsStandard = input$search_results_standard,
      logInfo = logInfo,
      logError = logError
    )
  })

  # KIT-345 (VAL-835): whether the user has edited the organism boxes; the app's own updates (`app`) do not count.
  organism_state <- new.env(parent = emptyenv())
  organism_state$touched <- FALSE
  organism_state$app_taxon <- NULL
  organism_state$app_name <- NULL
  registerProtImportOrganismTouched(input, organism_state, observeEventFn)

  # KIT-302 (VAL-593): the import is one function with two triggers. The Import button passes no roll-up options, so a
  # PSM export is refused by the reader; only the confirmation box's button passes the confirmed options.
  # The question about channels that cannot be read, or sample names repeated over F numbers; the import waits.
  pending_channels <- new.env(parent = emptyenv())
  runImport <- function(psmRollup = NULL, unreadChannels = NULL, repeatedPlexes = NULL,
                        restart = function() invisible(NULL)) {
    if (workflowPressRefused()) return(invisible(NULL))
    search_results_path <- searchResultsPathReactive()
    fasta_path <- fastaPathReactive()
    format <- activeFormatReactive()
    # A file whose format could not be told is not imported until the user chooses the format.
    if (identical(input$format_override, "auto") && identical(format, "unknown")) {
      localData$import_error <- PROT_IMPORT_UNKNOWN_FORMAT_TEXT
      return(invisible(NULL))
    }
    # KIT-345 (VAL-835): the organism boxes still at their default take the FASTA's unanimous OX= taxon.
    organism <- resolveProtImportOrganism(input$taxon_id, input$organism_name, fasta_path, input$mixed_species_fasta,
      touched = organism_state$touched, inferredBefore = isTRUE(organism_state$inferred))
    organism_state$inferred <- identical(organism$source, "fasta")
    # The app's own updates are remembered so that their echo is not taken for the user's edit.
    if (organism$source %in% c("fasta", "default") && inherits(session, c("ShinySession", "session_proxy", "MockShinySession"))) {
      if (!identical(as.numeric(input$taxon_id), as.numeric(organism$taxon_id))) {
        organism_state$app_taxon <- as.numeric(organism$taxon_id)
        shiny::updateNumericInput(session, "taxon_id", value = organism$taxon_id)
      }
      if (!identical(input$organism_name, organism$organism_name)) {
        organism_state$app_name <- organism$organism_name
        shiny::updateTextInput(session, "organism_name", value = organism$organism_name)
      }
    }

    # A taxonomy number is a positive whole number; -1 was accepted here and refused four pages later.
    taxon_problem <- protImportTaxonProblem(organism$taxon_id, input$mixed_species_fasta)
    if (!is.null(taxon_problem)) {
      localData$import_error <- paste(taxon_problem, if (protImportHoldsImport(workflowData))
        "Your earlier import is unchanged." else "Nothing was imported.")
      return(invisible(NULL))
    }

    # G6-11: a DIA import publishes its tables with hard links; refused here, before anything is read or written.
    if (protImportNeedsHardLinks(format, input$dia_route, experimentPaths$source_dir)) {
      localData$import_error <- PROT_IMPORT_NO_HARD_LINKS_TEXT
      showNotificationFn(PROT_IMPORT_NO_HARD_LINKS_TEXT, type = "error", duration = NULL)
      return(invisible(NULL))
    }
    clearProtHardLinkWarning(format, input$dia_route, session)

    if (identical(format, "pd_tmt") && is.null(unreadChannels) && is.null(repeatedPlexes)) {
      channels <- tryCatch(inspectChannelsFn(search_results_path), error = function(e) NULL)
      if (!is.null(channels) && (channels$can_drop || channels$can_keep)) {
        localData$import_error <- NULL
        pending_channels$question <- list(psmRollup = psmRollup, n = length(channels$columns),
          repeated = channels$repeated_plexes, restart = restart)
        showModalFn(buildProtImportChannelModal(channels, session$ns))
        return(invisible(NULL))
      }
    }

    startProcessingFn(
      searchResultsPath = search_results_path,
      fastaPath = fasta_path,
      format = format,
      localData = localData,
      ns = session$ns
    )

    runProcessingSafelyFn(
      runProcessing = function() {
        initializeDIANativeImport(workflowData, experimentPaths, session, format,
          input$dia_route %||% "DIA",
          data_type = if (identical(format, "spectronaut")) {
            if (identical(input$spectronaut_quantity %||% "pg", "pg")) "protein" else "peptide"
          })
        withDIAStateScope(workflowData$state_manager, function() {
        # KIT-026: the paths are named by role so the head records each input's hash at completion.
        input_files <- c(search_results_path, fasta_path)
        names(input_files) <- c(paste0(format, "_report"), "fasta")[seq_along(input_files)]
        registerDIAInputFiles(workflowData$state_manager, input_files)
        read_arguments <- list(
          format = format,
          searchResultsPath = search_results_path,
          input = input,
          updateStatus = updateStatusFn,
          logInfo = logInfo,
          importDataByFormat = importDataByFormatFn,
          recordImportedData = recordImportedDataFn,
          importDiann = importDiannFn,
          importSpectronaut = importSpectronautFn,
          importFragpipe = importFragpipeFn,
          importMaxquant = importMaxquantFn,
          importPdTmt = importPdTmtFn,
          logError = logError,
          captureCheckpoint = .capture_checkpoint,
          messageFn = messageFn
        )
        if (!is.null(psmRollup)) read_arguments$psmRollup <- psmRollup
        if (!is.null(unreadChannels)) read_arguments$unreadChannels <- unreadChannels
        if (!is.null(repeatedPlexes)) read_arguments$repeatedPlexes <- repeatedPlexes
        data_import_result <- do.call(readDataWithStatusFn, read_arguments)
        refuseProtImportRepeatedIds(data_import_result, format, input$mixed_species_fasta)
        # Audit M2: the earlier analysis is set aside only now that the new file has been read; a later refusal puts it
        # back, and the tabs are told only when the import is through.
        restarted <- isTRUE(restart())
        if (is.list(data_import_result) && !is.null(data_import_result$psm_rollup)) {
          recordProtImportPsmRollup(localData, data_import_result$psm_rollup, experimentPaths$source_dir, logInfo)
        }

        apply_arguments <- list(
          workflowData = workflowData,
          dataImportResult = data_import_result,
          format = format,
          fastaPath = fasta_path,
          organismName = organism$organism_name,
          experimentPaths = experimentPaths,
          sanitizeNames = input$sanitize_names,
          updateStatus = updateStatusFn,
          applyImportResult = applyImportResultFn,
          processFastaData = processFastaDataFn,
          logInfo = logInfo,
          logWarn = logWarn,
          showNotification = showNotificationFn,
          sanitizeRunNames = sanitizeRunNamesFn,
          processFasta = processFastaFn
        )
        manager <- getDIAActiveManager()
        candidate <- inherits(manager, "DIAStateAdapter") &&
          !is.na(workflowTypeForImportFormat(format, apply_arguments$dataImportResult$data_type))
        if (candidate) apply_arguments$deferFasta <- TRUE
        do.call(applyWorkflowWithStatusFn, apply_arguments)
        apply_arguments <- NULL
        if (candidate) {
          data_import_result <- getDIAImportMetadata(manager)
          releaseDIAWorkingReference(manager, workflowData$data_tbl)
          observeDIAOwnerBoundary(manager$.context, "import_table_released_before_fasta")
          updateStatusFn("Processing FASTA file...")
          processFastaDataFn(workflowData = workflowData, fastaPath = fasta_path,
            organismName = organism$organism_name, experimentPaths = experimentPaths,
            processFasta = processFastaFn, logInfo = logInfo, logWarn = logWarn)
        }

        runMixedSpeciesAnalysisIfNeededFn(
          workflowData = workflowData,
          localData = localData,
          dataImportResult = data_import_result,
          fastaPath = fasta_path,
          session = session,
          mixedSpeciesFasta = input$mixed_species_fasta,
          analyzeMixedSpeciesData = analyzeMixedSpeciesDataFn,
          updateStatus = updateStatusFn,
          messageFn = messageFn,
          logInfo = logInfo,
          logWarn = logWarn,
          showNotification = showNotificationFn,
          extractOrganisms = extractOrganismsFn,
          analyzeDistribution = analyzeDistributionFn,
          buildSelectionModal = buildSelectionModalFn,
          showModal = showModalFn,
          organismName = organism$organism_name,
          taxonId = organism$taxon_id
        )

        loadConfigurationResourcesFn(
          workflowData = workflowData,
          experimentPaths = experimentPaths,
          useShinyFiles = useShinyFiles,
          configFilePath = localData$config_file_path,
          configFileStandard = input$config_file_standard,
          uniprotMappingFile = localData$uniprot_mapping_file,
          uniprotMappingStandard = input$uniprot_mapping_standard,
          uniparcMappingFile = localData$uniparc_mapping_file,
          uniparcMappingStandard = input$uniparc_mapping_standard,
          loadConfiguration = loadConfigurationFn,
          storeConfiguration = storeConfigurationFn,
          loadOptionalMappings = loadOptionalMappingsFn,
          readConfig = readConfigFn,
          showNotification = showNotificationFn,
          logInfo = logInfo,
          logError = logError,
          getDefaultConfig = getDefaultConfigFn,
          fileExists = fileExistsFn,
          fileCopy = fileCopyFn,
          downloadFile = downloadFileFn,
          systemFileFn = systemFileFn,
          readOptionalMapping = readOptionalMappingFn
        )

        recordSetupLogFn(
          workflowData = workflowData,
          dataImportResult = data_import_result,
          format = format,
          useShinyFiles = useShinyFiles,
          searchResultsPath = search_results_path,
          fastaPath = fasta_path,
          searchResultsStandard = input$search_results_standard,
          fastaFileStandard = input$fasta_file_standard,
          taxonId = organism$taxon_id,
          organismName = organism$organism_name,
          mixedSpeciesFasta = input$mixed_species_fasta,
          resolveFilename = resolveFilenameFn,
          finalizeSetupState = finalizeSetupStateFn,
          logInfo = logInfo
        )

        # KIT-345: where the organism came from, for the import summary's warning.
        tryCatch(workflowData$processing_log$setup_import$organism_source <- organism$source, error = function(e) NULL)
        recordProtImportOrganismSource(workflowData, organism)

        completeDIAInputFiles(workflowData$state_manager)
        finalizeProcessingFn(
          workflowData = workflowData,
          localData = localData,
          dataImportResult = data_import_result,
          format = format,
          completeSuccessState = completeSuccessStateFn
        )
        if (restarted) {
          if (isTRUE(shiny::isolate(localData$waiting_for_organism_selection))) localData$restart_pending <- TRUE else
            announceOmicRestart(workflowData)
        }

        invisible(data_import_result)
        })
      },
      workflowData = workflowData,
      localData = localData,
      logError = logError
    )
  }
  # G1-07: a file of another route is refused by the import itself (the analysis stays), so it is not asked about.
  reimportGuard <- installReimportGuard(input, session, workflowData, omicGuiConfig("proteomics"),
    observeEventFn = observeEventFn, announce = FALSE, resultsDir = experimentPaths$results_dir)
  askBeforeImport <- function(proceed) {
    format <- activeFormatReactive()
    type <- workflowTypeForImportFormat(format, if (identical(format, "spectronaut")) {
      if (identical(input$spectronaut_quantity %||% "pg", "pg")) "protein" else "peptide"
    }, workflowDiaRouteType(input$dia_route %||% "DIA"))
    if (!diaImportRouteFits(shiny::isolate(workflowData$state_manager), format, type))
      return(proceed(function() invisible(NULL)))
    reimportGuard(proceed)
  }
  # The folders whose files a failed second import puts back.
  localData$experiment_paths <- experimentPaths
  observeEventFn(input$process_data, {
    # A PSM export is imported from the box's button, which says how the matches are combined; the Import button only
    # points to it.
    if (!is.null(localData$psm_info) && identical(activeFormatReactive(), "pd_tmt")) {
      showNotificationFn(paste0("This file lists peptide-spectrum matches. Use the button 'Combine the matches and ",
        "import' in the box above to choose how they are combined."), type = "warning")
      return(invisible(NULL))
    }
    askBeforeImport(function(restart) runImport(restart = restart))
  })

  # KIT-302: the box's button confirms the roll-up and starts the import with the options shown in the box.
  observeEventFn(input$psm_confirm, {
    reqFn(!is.null(localData$psm_info))
    rollup <- readProtImportPsmRollupOptions(input)
    askBeforeImport(function(restart) runImport(psmRollup = rollup, restart = restart))
  })

  # Nothing is left out, kept under a channel name, or read as separate plexes, without one of these answers.
  answerChannels <- function(choice, repeats = NULL) {
    # Every answer but Cancel starts or ends an import: refused while a step runs, with the question left open.
    if (!(is.null(choice) && is.null(repeats)) && workflowPressRefused()) return(invisible(NULL))
    question <- pending_channels$question
    reqFn(!is.null(question))
    repeated <- length(question$repeated) > 0L
    # With both questions in one window, the channel buttons wait for the answer about the repeated names.
    if (!is.null(choice) && repeated && question$n > 0L) {
      repeats <- input$tmt_repeats
      if (!isTRUE(repeats %in% c("different_samples", "same_samples"))) {
        showNotificationFn("Say first what the columns with the same channel and sample name hold.", type = "warning")
        return(invisible(NULL))
      }
    }
    pending_channels$question <- NULL
    removeModalFn()
    kept <- function() if (protImportHoldsImport(workflowData)) "Your earlier import is unchanged." else "Nothing was imported."
    if (identical(repeats, "same_samples")) {
      localData$import_error <- paste(sprintf(paste0("Not imported: you said that %s hold the same samples measured ",
        "several times. Combine them in Proteome Discoverer, so that each sample has one column, and export the table ",
        "again."), paste(question$repeated, collapse = ", ")), kept())
      return(invisible(NULL))
    }
    if (is.null(choice) && (is.null(repeats) || question$n > 0L)) {
      localData$import_error <- paste(if (question$n > 0L) {
        sprintf("Cancelled: %d channel column(s) cannot be read as they are.", question$n)
      } else "Cancelled: the question about the repeated sample names was not answered.", kept())
      return(invisible(NULL))
    }
    # The question before replacing an analysis was answered when the import was asked for.
    runImport(psmRollup = question$psmRollup, unreadChannels = choice, repeatedPlexes = repeats,
      restart = question$restart)
  }
  observeEventFn(input$tmt_keep_channels, answerChannels("keep_unnamed"))
  observeEventFn(input$tmt_drop_channels, answerChannels("drop"))
  observeEventFn(input$tmt_cancel_channels, answerChannels(NULL))
  observeEventFn(input$tmt_repeats_different, answerChannels(NULL, "different_samples"))
  observeEventFn(input$tmt_repeats_same, answerChannels(NULL, "same_samples"))

  observeEventFn(input$confirm_organism, {
    reqFn(input$selected_organism)
    reqFn(localData$organism_distribution)

    confirmOrganismSelectionFn(
      selectedTaxon = as.integer(input$selected_organism),
      filterToOrganism = input$filter_to_organism,
      workflowData = workflowData,
      localData = localData,
      session = session
    )
  })

  # KIT-250: Cancel in the organism dialog leaves the import unfinished and cleared.
  observeEventFn(input$cancel_organism, {
    cancelOrganismSelectionFn(
      workflowData = workflowData,
      localData = localData
    )
  })

  invisible(TRUE)
}

# DRAFT wording for the owner. The project's folder is fixed once the analysis has started (KIT-351), hence the restart.
PROT_IMPORT_NO_HARD_LINKS_TEXT <- paste("MultiScholaR cannot import DIA data into this project, because its disk",
  "cannot create hard links (USB drives in exFAT or FAT32 format): nothing was imported. Close MultiScholaR, start it",
  "again and make a new project on this computer's own disk.")

#' G6-11. Take away the setup warning about hard links once an import that needs none is started.
#' @noRd
clearProtHardLinkWarning <- function(format, dia_route, session) {
  type <- workflowTypeForImportFormat(format, dia_route = dia_route %||% "DIA")
  if (!isTRUE(type %in% c("DIA", "DIA_LIMPA")) && is.function(session$sendNotification)) {
    shiny::removeNotification("setup_folder_links", session = session)
  }
  invisible(NULL)
}

#' G6-11. Whether an import is a DIA import into a project whose disk cannot publish its tables.
#' @param format Detected import format.
#' @param dia_route The DIA route chosen.
#' @param folder The project's source folder, or NULL.
#' @param linksFn The check (an argument, so that tests can make it fail).
#' @noRd
protImportNeedsHardLinks <- function(format, dia_route, folder, linksFn = setupFolderHasHardLinks) {
  type <- workflowTypeForImportFormat(format, dia_route = dia_route %||% "DIA")
  type %in% c("DIA", "DIA_LIMPA") && length(folder) == 1L && dir.exists(folder) && !isTRUE(linksFn(folder))
}

#' The roll-up options the confirmation box shows, as the reader takes them (KIT-302).
#' @param input The module's input.
#' @param readTable Reader of the optional mapping table.
#' @noRd
readProtImportPsmRollupOptions <- function(input, readTable = vroom::vroom) {
  mapping_path <- input$psm_mapping_standard$datapath
  list(
    q_threshold = input$psm_q_threshold %||% 0.01,
    interference_cut = if (isTRUE(input$psm_interference %in% c("50", "30"))) as.numeric(input$psm_interference),
    mapping = if (!is.null(mapping_path)) as.data.frame(readTable(mapping_path, show_col_types = FALSE,
      trim_ws = FALSE, col_types = vroom::cols(.default = "c")))
  )
}

#' Keep the counts of a PSM roll-up for the import tab and write them beside the project's source files (KIT-302).
#' @param localData The module's local state.
#' @param rollup The reader's `psm_rollup` element.
#' @param sourceDir The project's source folder, or NULL.
#' @param logInfo Logger.
#' @noRd
recordProtImportPsmRollup <- function(localData, rollup, sourceDir, logInfo = logger::log_info) {
  localData$psm_rollup <- rollup
  if (!is.null(sourceDir) && dir.exists(sourceDir)) {
    path <- file.path(sourceDir, "psm_rollup_counts.tsv")
    utils::write.table(rollup$counts, path, sep = "\t", quote = FALSE, row.names = FALSE)
    logInfo(paste("PSM roll-up counts written to", path))
  }
  invisible(rollup)
}

#' Tracks whether the user has edited the organism boxes (KIT-345, VAL-835). Each box's first value (the render's own, arriving after
#' this server started) and the app's own updates are not edits.
#' @param organism_state Environment with `touched`, `app_taxon`, `app_name`.
#' @noRd
registerProtImportOrganismTouched <- function(input, organism_state, observeEventFn = shiny::observeEvent) {
  seen <- character()
  first <- function(box) if (box %in% seen) FALSE else { seen <<- c(seen, box); TRUE }
  observeEventFn(input$taxon_id, {
    if (first("taxon_id")) return(invisible(NULL))
    if (!is.null(organism_state$app_taxon) && identical(as.numeric(input$taxon_id), organism_state$app_taxon)) {
      organism_state$app_taxon <- NULL
    } else organism_state$touched <- TRUE
  }, ignoreInit = FALSE)
  observeEventFn(input$organism_name, {
    if (first("organism_name")) return(invisible(NULL))
    if (!is.null(organism_state$app_name) && identical(input$organism_name, organism_state$app_name)) {
      organism_state$app_name <- NULL
    } else organism_state$touched <- TRUE
  }, ignoreInit = FALSE)
  invisible(NULL)
}

#' VAL-1203: the source of the import screen's organism (`user`, `fasta` or `default`) in the analysis record, in memory (the
#' input-file record that follows writes the head). "default" is recorded only for the Homo sapiens (9606) default itself: the
#' untouched boxes can hold an earlier FASTA's organism, which is not the default (OS-01). A mixed-species import records no
#' source here: the organism is chosen in the dialog afterwards, which records "user". Nothing changes for a bus that holds no
#' reference-state owner.
#' @param workflowData Workflow bus.
#' @param organism `resolveProtImportOrganism()`'s value.
#' @noRd
recordProtImportOrganismSource <- function(workflowData, organism) {
  source <- organism$source
  manager <- shiny::isolate(workflowData$state_manager)
  # VAL-1263: no number and no name entered; an earlier import's organism is not left in the record.
  if (protOrganismTaxonUnset(organism$taxon_id) && !nzchar(trimws(as.character(organism$organism_name %||% "")))) {
    restoreWorkflowOrganism(manager, NULL)
    return(invisible(NULL))
  }
  if (identical(source, "default") && !(isTRUE(as.numeric(organism$taxon_id) == 9606) &&
      identical(trimws(as.character(organism$organism_name)), "Homo sapiens"))) source <- NULL
  recordWorkflowOrganism(manager, organism$taxon_id, organism$organism_name, publish = FALSE, source = source)
  invisible(NULL)
}

#' The Import page's action bar, number-box sentences, card head and state (shared page parts). One owner of the two
#' buttons' grey state. ALL WORDING IS A PROPOSAL.
#' @noRd
registerProtImportPage <- function(input, output, session, workflowData, localData, searchResultsPathReactive,
                                   fastaPathReactive, activeFormatReactive) {
  path <- function(reactive) tryCatch(reactive(), shiny.silent.error = function(condition) NULL)
  busy <- function() workflowDaBusyText(workflowSessionRunningStep(session))
  taxon_problem <- function() protImportTaxonProblem(input$taxon_id, input$mixed_species_fasta)
  psm <- function() !is.null(localData$psm_info) && identical(path(activeFormatReactive), "pd_tmt")
  noLimpa <- function() identical(path(activeFormatReactive), "diann") && identical(input$dia_route, "DIA_LIMPA") &&
    !requireNamespace("limpa", quietly = TRUE)
  process_reason <- function() {
    if (!is.null(busy())) return(busy())
    missing <- c("the results file", "the FASTA file")[!c(shiny::isTruthy(path(searchResultsPathReactive)),
      shiny::isTruthy(path(fastaPathReactive)))]
    if (length(missing)) return(sprintf("Choose %s first.", paste(missing, collapse = " and ")))
    if (identical(input$format_override, "auto") && identical(path(activeFormatReactive), "unknown"))
      return(PROT_IMPORT_UNKNOWN_FORMAT_TEXT)
    if (noLimpa()) return(protImportNoLimpaText(omicGuiConfig("proteomics")$import))
    if (psm()) return("This file lists peptide-spectrum matches: use 'Combine the matches and import' on this page.")
    if (!is.null(taxon_problem())) paste("Correct the Taxonomy ID:", taxon_problem())
  }
  process_off <- registerOmicAction(session, "process_data", process_reason, "Process Imported Data", output)
  registerOmicAction(session, "psm_confirm", function() {
    if (!is.null(busy())) return(busy())
    if (!is.null(protImportPsmCutoffProblem(input$psm_q_threshold))) "Correct the confidence cut-off."
  }, "Combine the matches and import", output)
  output$taxon_note <- shiny::renderUI({
    problem <- taxon_problem()
    if (!is.null(problem)) shiny::tags$p(class = "text-danger", problem)
  })
  output$psm_q_note <- shiny::renderUI({
    problem <- protImportPsmCutoffProblem(input$psm_q_threshold)
    if (!is.null(problem)) shiny::tags$p(class = "text-danger", problem)
  })

  refused <- function() localData$import_error
  organismOpen <- function() isTRUE(localData$waiting_for_organism_selection) || isTRUE(localData$organism_unconfirmed)
  imported <- function() !is.null(workflowData$data_tbl) && !is.null(workflowData$data_format) && !organismOpen()
  # Data opened from a checkpoint or a session is not what the earlier import's record describes. A load of the
  # window's own export keeps the state owner, and with it the record.
  restored <- function() isTRUE(localData$restored)
  importOwner <- shiny::reactiveVal(NULL)
  counted <- function() {
    # As the Data Summary counts: after "keep only proteins from selected organism", what is left.
    log <- protImportSummaryLogAfterFilter(workflowData$processing_log$setup_import)
    if (restored() || is.null(log$n_proteins)) return(NULL)
    sprintf("%s protein groups in %s sample%s", format(log$n_proteins, big.mark = ","), log$n_runs,
      if (identical(as.numeric(log$n_runs), 1)) "" else "s")
  }
  # What this import was made of, so that a later change can be named. The organism boxes are left out: the import
  # fills them itself from the FASTA file.
  settings <- function() {
    list(files = list(path(searchResultsPathReactive), path(fastaPathReactive)), options = list(input$format_override,
      isTRUE(input$sanitize_names), isTRUE(input$mixed_species_fasta), input$fragpipe_use_maxlfq,
      input$maxquant_use_lfq, input$maxquant_filter_contaminants, input$maxquant_filter_site,
      input$fragpipe_filter_contaminants, input$spectronaut_quantity,
      localData$uniprot_mapping_file, localData$uniparc_mapping_file, localData$config_file_path, input$psm_q_threshold,
      input$psm_interference, input$psm_mapping_standard$datapath))
  }
  importedSettings <- shiny::reactiveVal(NULL)
  # The column headings of the file the import read, taken when it finishes: a later choice is another file.
  importedColumns <- shiny::reactiveVal(NULL)
  recordImport <- function() {
    importedSettings(shiny::isolate(settings()))
    localData$restored <- FALSE
    importOwner(shiny::isolate(workflowData$state_manager))
    importedColumns(shiny::isolate(tryCatch({
      if (is.null(localData$psm_info)) protImportFileColumns(readProtImportHeaders(path(searchResultsPathReactive)),
        workflowData$data_format, workflowData$processing_log$setup_import$import_options)
    }, error = function(error) NULL)))
  }
  # While the organism window is open the import is not finished: what it was made of is taken only when it is.
  heldImport <- NULL
  shiny::observeEvent(workflowData$import_stamp, {
    heldImport <<- NULL
    if (!isTRUE(localData$waiting_for_organism_selection)) return(recordImport())
    heldImport <<- list(time = workflowData$processing_log$setup_import$timestamp)
  })
  shiny::observeEvent(localData$waiting_for_organism_selection, {
    if (isTRUE(localData$waiting_for_organism_selection) || is.null(heldImport)) return()
    # Confirm completes this import; every other way out puts the earlier one back or clears it.
    if (identical(workflowData$tab_status$setup_import, "complete") &&
        identical(workflowData$processing_log$setup_import$timestamp, heldImport$time)) recordImport()
    heldImport <<- NULL
  })
  opened <- function() {
    if (!is.null(importOwner()) && identical(workflowData$state_manager, importOwner())) return()
    importedSettings(NULL)
    importedColumns(NULL)
    localData$restored <- TRUE
  }
  shiny::observeEvent(workflowData$native_session_restored, opened())
  shiny::observeEvent(workflowData$session_reloaded, opened())
  # B3: a refusal is about the files and settings of that press; a new file, format or a corrected number ends it.
  chosen <- NULL
  forgetRefusal <- function() {
    if (!is.null(shiny::isolate(localData$import_error))) localData$import_error <- NULL
  }
  shiny::observe({
    now <- list(path(searchResultsPathReactive), path(fastaPathReactive), input$format_override)
    if (!is.null(chosen) && !identical(now, chosen)) forgetRefusal()
    chosen <<- now
  })
  taxonWasBad <- FALSE
  shiny::observe({
    bad <- !is.null(taxon_problem())
    if (taxonWasBad && !bad) forgetRefusal()
    taxonWasBad <<- bad
  })
  changed <- function() imported() && !is.null(importedSettings()) && !identical(importedSettings(), settings())
  shiny::observeEvent(path(searchResultsPathReactive), omicImportCloseFileHelp(session))
  for (id in c("search_results_path", "fasta_file_path", "uniprot_mapping_path", "uniparc_mapping_path",
    "config_file_path")) output[[id]] <- shiny::renderText("No file chosen yet")
  page <- shiny::reactive(list(
    state = omicImportPageState(isTRUE(localData$processing), refused(), imported() && !changed(), process_off()),
    changed = changed(), button = if (psm()) "Combine the matches and import" else "Process Imported Data",
    chosen = shiny::isTruthy(path(searchResultsPathReactive)) && shiny::isTruthy(path(fastaPathReactive)),
    done_text = "The result is below."))
  registerOmicImportPage(output, workflowData, page)
  output$card_head <- shiny::renderUI({
    state <- page()$state
    if (state == "running") return(omicImportCardHead("Running: import. Please wait..."))
    if (state == "refused") return(omicImportCardHead("Not done", "The reason is below."))
    if (organismOpen()) return(omicImportCardHead("Import not finished"))
    if (changed()) {
      log <- workflowData$processing_log$setup_import
      newFile <- !identical(importedSettings()$files, settings()$files)
      return(omicImportCardHead("Out of date", if (newFile) {
        sprintf(paste("Imported so far: %s (%s samples). The file you have just chosen is not imported yet. Press",
          "Process Imported Data."), log$search_file, log$n_runs)
      } else "The result below is of the earlier import."))
    }
    if (state == "done") return(omicImportCardHead(paste(c("Import done", counted()), collapse = ": ")))
    omicImportCardHead("No result yet", "Choose your two files, then press Process Imported Data.")
  })
  output$card_facts <- shiny::renderUI({
    workflowData$tab_status
    if (!restored()) buildProtImportReadFactsUi(workflowData, importedColumns())
  })
  invisible(page)
}
