persistProtDesignBuilderArtifacts <- function(results, workflowData, sourceDir) {
  # The saved design is one set of files: replaced whole, or left whole (`replaceOmicsDesignSet`).
  # The same groups keep the order on record (a reopened page lists them in another order). Read from the project's
  # folder: the set is written into a temporary one.
  recorded <- readOmicsDesignGroupOrder(sourceDir)
  if (setequal(recorded, results$group_order %||% results$group_levels)) results$group_order <- recorded
  # A data table that is still the one read from the project's file is not written again.
  leave <- omicsDesignTableIsTheFile(workflowData$state_manager, results$data_reference, sourceDir)
  replaceOmicsDesignSet(sourceDir, function(folder) {
    writeProtDesignSetFiles(results, workflowData, folder, writeData = !leave)
  }, keep = c(if (!"ruv_control_list" %in% names(results)) OMICS_DESIGN_CONTROL_LIST_FILE, if (leave) "data_cln.tab"),
    keepEarlier = isTRUE(results$imported))
  noteProtDesignFilesBehind(workflowData, FALSE)
}

#' A save that keeps the design in the window although its files could not be written.
#' @noRd
writeProtDesignFilesOrNote <- function(results, workflowData, sourceDir, imported = FALSE, lead = NULL) {
  tryCatch({
    persistProtDesignBuilderArtifacts(results = results, workflowData = workflowData, sourceDir = sourceDir)
    noteProtDesignFilesBehind(workflowData, FALSE)
    invisible(TRUE)
  }, error = function(e) {
    if (imported) {
      tellOmicsDesignImportBehind(e, shiny::isolate(workflowData$state_manager), lead)
    } else {
      noteProtDesignFilesBehind(workflowData, TRUE, omicsDesignNotWrittenText(e))
      notifyOmicsDesignNotWritten(e)
    }
    invisible(FALSE)
  })
}

#' Whether the project's design files lag behind the window (`noteOmicsDesignFiles()`).
#' @noRd
noteProtDesignFilesBehind <- function(workflowData, behind, why = NULL) {
  noteOmicsDesignFiles(shiny::isolate(workflowData$state_manager),
    if (isTRUE(behind)) why %||% omicsDesignNotWrittenText(simpleError("behind")))
}

#' The files of `persistProtDesignBuilderArtifacts()`, written into `sourceDir` (the set's temporary folder).
#' @noRd
writeProtDesignSetFiles <- function(results, workflowData, sourceDir, writeData = TRUE) {
  designMatrixPath <- file.path(sourceDir, "design_matrix.tab")
  logger::log_info(paste("Writing design matrix to:", designMatrixPath))
  utils::write.table(results$design_matrix, file = designMatrixPath, sep = "\t", row.names = FALSE, quote = FALSE)

  if (writeData) {
    dataClnPath <- file.path(sourceDir, "data_cln.tab")
    logger::log_info(paste("Writing cleaned data to:", dataClnPath))
    writeDIADesignTable(workflowData$state_manager, results$data_reference, dataClnPath)
  }

  writeOmicsDesignContrastsFile(sourceDir, results$contrasts_tbl)

  manifestPath <- file.path(sourceDir, "manifest.json")
  manifestData <- c(list(
    data_path = "data_cln.tab",
    design_matrix_path = "design_matrix.tab",
    contrast_strings_path = "contrast_strings.tab"
  ), omicsDesignGroupOrderEntry(results), list(omic_type = "proteomics"), omicsDesignManifestRenames(shiny::isolate(workflowData$design_renames)))
  jsonlite::write_json(manifestData, manifestPath, auto_unbox = TRUE, pretty = TRUE)
  # KIT-359: the supplied RUV control list is recorded with the design.
  writeOmicsDesignControlList(sourceDir, results)
  logger::log_info(paste("Saved manifest.json to:", manifestPath))

  if (!is.null(workflowData$config_list)) {
    if (!is.null(workflowData$state_manager$workflow_type)) {
      workflowData$config_list$globalParameters$workflow_type <- workflowData$state_manager$workflow_type
      logger::log_info(paste("Added workflow_type to config.ini:", workflowData$state_manager$workflow_type))
    }

    configPath <- file.path(sourceDir, "config.ini")
    logger::log_info(paste("Writing config.ini to:", configPath))
    tryCatch({
      writeOmicConfigIni(workflowData$config_list, configPath)
      stampOmicsDaFormulaTime(configPath)
      logger::log_info("Saved config.ini for future import/export.")
    }, error = function(e) {
      logger::log_warn(paste("Could not save config.ini:", e$message))
      logger::log_warn("Import will use default config if this design is imported.")
    })
  } else {
    logger::log_warn("config_list is NULL, cannot save config.ini.")
  }
}

hydrateProtDesignBuilderResults <- function(results, workflowData) {
  workflowData$design_renames <- omicsDesignRenameRecord(shiny::isolate(workflowData$column_mapping),
    results$sample_renames)
  workflowData$design_matrix <- results$design_matrix
  # KIT-312 (section C): the supplied RUV control list is a design-tab field.
  if ("ruv_control_list" %in% names(results)) workflowData$ruv_control_list <- omicsDesignControlIds(results$ruv_control_list)
  workflowData <- setDIAOwnedPayload(workflowData, "data_cln",
    results$data_reference %||% results$data_cln)
  workflowData$contrasts_tbl <- results$contrasts_tbl
  workflowData$config_list <- results$config_list
}

#' A20. The save's success text: a design saved with no comparison says so (DRAFT wording for the owner).
#' @noRd
protDesignSaveSuccessMessage <- function(contrastsTbl, design = NULL) {
  if (NROW(contrastsTbl) > 0L && !is.null(design)) return(omicsDesignSavedMessage(design, contrastsTbl))
  if (NROW(contrastsTbl) > 0L) return("Design matrix and comparisons saved successfully!")
  paste("Design saved without comparisons. The differential analysis will then compare every pair of groups;",
    "to choose the comparisons yourself, add them under 3 Comparisons and save again.")
}

#' Why a proteomics design cannot be saved, or NULL: no source directory, or a comparison naming a term the formula
#' does not produce (KIT-118, P-10, as lipid and metab check at save; the sample alignment half of that preflight does
#' not apply, because the builder lists the data's own runs).
#' @noRd
protDesignSaveRefusal <- function(results, experimentPaths) {
  sourceDir <- experimentPaths$source_dir
  if (is.null(sourceDir) || !dir.exists(sourceDir)) {
    return("Could not find the source directory to save files. Check experiment paths.")
  }
  preflight <- validateOmicsDesignContrasts(
    designMatrix = results$design_matrix, contrastsTbl = results$contrasts_tbl,
    rules = list(label = "Proteomics"),
    formulaString = resolveOmicsDesignFormula(results$config_list), allowEmpty = TRUE
  )
  if (isTRUE(preflight$valid)) return(NULL)
  paste("Invalid proteomics design:", joinDaReasons(preflight$errors))
}

#' A refused proteomics save: logged, the Processing window closed (KIT-351, K351-01) and the reason shown.
#' @noRd
showProtDesignSaveRefusal <- function(msg) {
  logger::log_error(msg)
  if (!is.null(shiny::getDefaultReactiveDomain())) shiny::removeModal()
  showOmicsDesignRefusal(omicsDesignRefusedText(msg))
}

runProtDesignBuilderSaveFlow <- function(
    results,
    workflowData,
    experimentPaths,
    session,
    qcTrigger = NULL,
    cut = FALSE
) {
  sourceDir <- experimentPaths$source_dir
  msg <- protDesignSaveRefusal(results, experimentPaths)
  if (!is.null(msg)) {
    showProtDesignSaveRefusal(msg)
    return(FALSE)
  }

  stored <- FALSE
  tryCatch({
    persistProtDesignBuilderArtifacts(
      results = results,
      workflowData = workflowData,
      sourceDir = sourceDir
    )

    workflowType <- shiny::isolate(workflowData$state_manager$workflow_type)
    workflowData$prot_design_log2_counts <- NULL
    stateName <- buildProtDesignStateCheckpoint(
      workflowData = workflowData,
      workflowType = workflowType,
      actionLabel = "Save Design"
    )
    stored <- TRUE
    # KIT-247 (VAL-239, OD-1 (D)): a changed design confirmed over later steps sets them aside.
    rememberOmicsDesignCommit(workflowData$state_manager, workflowData$design_matrix, workflowData$data_cln,
      workflowData$config_list, workflowData$ruv_control_list)
    countOmicsDesignFormula(workflowData, resolveOmicsDesignFormula(shiny::isolate(workflowData$config_list)))
    didCut <- isTRUE(cut) && cutOmicsDesignHistory(workflowData$state_manager, stateName)
    # KIT-177: the values the design step set to missing, named and counted.
    notifyProtDesignLog2Counts(workflowData)
    roleNote <- omicsSavedSampleRoleNote(results$design_matrix, results$config_list) # VAL-1253: once it is saved
    if (!is.null(roleNote) && !is.null(shiny::getDefaultReactiveDomain())) {
      shiny::showNotification(roleNote, type = "warning", duration = NULL)
    }
    pending <- completeProtDesignPostCheckpoint(
      workflowData = workflowData,
      experimentPaths = experimentPaths,
      session = session,
      qcTrigger = qcTrigger,
      successMessage = protDesignSaveSuccessMessage(results$contrasts_tbl, results$design_matrix),
      debugQcTrigger = TRUE
    )
    # KIT-412: after a background UniProt lookup these run when it ends, in today's order.
    afterProtDesignPostCheckpoint(pending, function() {
      if (didCut) completeOmicsDesignCut(workflowData, "proteomics", experimentPaths)

      manager <- workflowData$state_manager
      reference <- getDIAStateReference(manager)
      requestDIAReclamation(manager, reference, paste0("design-", reference$entity_id), "design")
    })
    TRUE
  }, error = function(e) {
    # KIT-351 (D2, K351-10): the processing modal is closed with the one plain text shown; the detail is in the log.
    logOmicsDesignSaveError(e)
    if (!is.null(shiny::getDefaultReactiveDomain())) shiny::removeModal()
    text <- if (stored) omicsDesignAfterSaveFailureText() else omicsDesignSaveFailureText(e)
    shiny::showNotification(text, id = "design_save_failed", type = "error", duration = 15)
    omicsDesignKeepRefusal(structure(text, stored = stored))
    if (stored) FALSE else structure(FALSE, not_stored = TRUE)
  })
}

runProtDesignBuilderObserverShell <- function(
    results,
    workflowData,
    experimentPaths,
    session,
    qcTrigger = NULL,
    showProcessingModal = NULL,
    hydrateBuilderResults = hydrateProtDesignBuilderResults,
    runBuilderSaveFlow = runProtDesignBuilderSaveFlow,
    logInfo = logger::log_info,
    saveRefusal = protDesignSaveRefusal,
    onKept = NULL
) {
  if (is.null(showProcessingModal)) {
    showProcessingModal <- function() {
      shiny::showModal(shiny::modalDialog(
        title = "Processing Design Matrix",
        shiny::div(
          style = "text-align: center; padding: 20px;",
          shiny::icon("spinner", class = "fa-spin fa-3x"),
          shiny::br(),
          shiny::br(),
          shiny::p("Saving design matrix and preparing data..."),
          shiny::p(shiny::tags$small("This may take a moment for large datasets."))
        ),
        footer = NULL,
        easyClose = FALSE
      ))
    }
  }

  commit <- function(cut) runOmicsDesignGuardedSave(function() {
    # G3-04: checked before the session is given the design, so that a refused one is nowhere.
    refusal <- saveRefusal(results, experimentPaths)
    if (!is.null(refusal)) {
      showProtDesignSaveRefusal(refusal)
      return(invisible(NULL))
    }
    showProcessingModal()
    logInfo("Received results from design matrix builder module. Now saving to workflow and disk.")

    # A save that fails before the session holds the design puts the bus and the files back as they were.
    kept <- tryCatch(keepOmicsDesignSave(workflowData, experimentPaths$source_dir), omics_design_refused = function(e) {
      showProtDesignSaveRefusal(conditionMessage(e))
      NULL
    })
    if (is.null(kept)) return(FALSE)
    on.exit(kept$drop(), add = TRUE)
    # the earlier files could not be put back: this replaces the save-failure text
    # a failed save leaves the project's files as they were: so does the record that they are behind the session
    behind <- isTRUE(shiny::isolate(workflowData$state_manager)$.context$design_files_behind)
    putBack <- function() {
      back <- kept$restore()
      noteProtDesignFilesBehind(workflowData, behind || !isTRUE(back))
      if (!isTRUE(back)) shiny::showNotification(omicsDesignFilesMismatchText(attr(back, "folder")),
        id = "design_save_failed", type = "error", duration = NULL)
    }
    saved <- tryCatch({
      hydrateBuilderResults(
        results = results,
        workflowData = workflowData
      )

      saved <- if (isTRUE(cut)) {
        runBuilderSaveFlow(results = results, workflowData = workflowData, experimentPaths = experimentPaths,
          session = session, qcTrigger = qcTrigger, cut = TRUE)
      } else {
        runBuilderSaveFlow(
          results = results,
          workflowData = workflowData,
          experimentPaths = experimentPaths,
          session = session,
          qcTrigger = qcTrigger
        )
      }
      saved
    }, error = function(e) {
      putBack()
      stop(e)
    })
    if (isTRUE(attr(saved, "not_stored"))) putBack()
    saved
  })
  # KIT-247 (VAL-239, OD-1 (D)): compared before the bus is hydrated; a changed design over later steps asks first.
  manager <- workflowData$state_manager
  if (!inherits(manager, "DIAStateAdapter")) return(commit(FALSE))
  stateName <- protDesignStateName(manager)
  verdict <- compareOmicsDesignResult(manager,
    c(list(design_matrix = results$design_matrix, data = results$data_reference %||% results$data_cln),
      results[intersect("ruv_control_list", names(results))]), stateName,
    omicsDesignCompared(manager, workflowData))
  later <- length(omicsDesignLaterStates(manager, stateName)) > 0L
  if (!later || !verdict %in% c("unchanged", "changed")) return(commit(FALSE))
  # KIT-277 (stage 1): a formula-only change asks and is carried through on Save.
  formula <- if (identical(verdict, "unchanged")) omicsDesignFormulaChange(manager, workflowData, results$config_list)
  if (!is.null(formula) && refuseOmicsDesignFormula(results$design_matrix, results$config_list, "Proteomics")) {
    return(invisible(NULL))
  }
  runOmicsDesignResaveGate(session, verdict, later, commit = commit, unchanged = function() {
    apply <- function(notify = shiny::showNotification) {
      applyOmicsDesignUnchanged(workflowData, results, "differential_expression", notify = notify,
        quiet = !is.null(formula))
      TRUE
    }
    write <- function(lead = NULL) {
      workflowData$design_renames <- omicsDesignRenameRecord(shiny::isolate(workflowData$column_mapping),
        results$sample_renames)
      sourceDir <- experimentPaths$source_dir
      if (is.null(sourceDir) || !dir.exists(sourceDir)) return(TRUE)
      wasBehind <- omicsDesignFilesAreBehind(manager)
      done <- writeProtDesignFilesOrNote(results, workflowData, sourceDir, imported = is.function(onKept), lead = lead)
      if (done && wasBehind) setOmicsDesignStepStatus(workflowData, "complete")
      done
    }
    carry <- function(notify = shiny::showNotification) {
      if (is.null(formula)) return(TRUE)
      tryCatch({
        notify(carryOmicsDesignFormula(workflowData, "proteomics", formula[["to"]], "differential_expression"),
          type = "message")
        TRUE
      }, error = function(e) {
        msg <- paste("Error saving design matrix results:", conditionMessage(e))
        logger::log_error(msg)
        notify(msg, type = "error", duration = 15)
        FALSE
      })
    }
    if (is.function(onKept)) {
      # an import: the page is told before the files are written
      finishOmicsImportUnchanged(workflowData, results$contrasts_tbl, formula, "proteomics",
        apply = function(notify) apply(notify) && carry(notify), tell = onKept, write = write)
      showOmicsImportedComparisonNote(results$comparison_note)
    } else {
      apply()
      showOmicsImportedComparisonNote(results$comparison_note)
      write()
      carry()
    }
  }, limited = if (!is.null(formula)) list(formula = formula) else character())
}

#' KIT-247. The proteomics design state of the owner's route (`buildProtDesignStateCheckpoint`).
#' @noRd
protDesignStateName <- function(manager) {
  if (isTRUE(shiny::isolate(manager$workflow_type) %in% c("DIA", "DIA_LIMPA"))) "raw_data_s4" else "protein_s4_initial"
}

# KIT-103 W6: the saved-results previews are the shared design tab's (the status outputs are the
# frame's); kept by name as `registerProtDesignServerShells`' default preview registration.
registerProtDesignPreviewOutputs <- function(output, workflowData) {
  registerOmicsDesignPreviewOutputs(output, workflowData, omicGuiConfig("proteomics"))
}

registerProtDesignBuilderModule <- function(
    workflowData,
    moduleId = "builder",
    builderServerExists = exists("mod_prot_design_builder_server"),
    builderServerFn = NULL,
    reactiveFn = shiny::reactive,
    reactiveValFn = shiny::reactiveVal,
    designImported = NULL
) {
  if (isTRUE(builderServerExists)) {
    if (is.null(builderServerFn)) {
      builderServerFn <- mod_prot_design_builder_server
    }

    data_reference <- reactiveFn(workflowData$data_tbl)
    data_provider <- function() resolveDIAOwnedValue(data_reference())
    attr(data_provider, "dia_reference") <- data_reference
    builderArgs <- list(
      moduleId,
      data_tbl = data_provider,
      config_list = reactiveFn(workflowData$config_list),
      column_mapping = reactiveFn(workflowData$column_mapping)
    )
    # KIT-368: the design tab's import signal, when it has one (the builder then adopts a committed import).
    if (!is.null(designImported)) builderArgs$design_imported <- designImported
    return(do.call(builderServerFn, builderArgs))
  }

  reactiveValFn(NULL)
}

registerProtDesignBuilderResultsObserver <- function(
    builderResultsRv,
    workflowData,
    experimentPaths,
    session,
    qcTrigger = NULL,
    observeEventFn = shiny::observeEvent,
    reqFn = shiny::req,
    runBuilderObserverShell = runProtDesignBuilderObserverShell
) {
  observeEventFn(getDIAReactiveReference(builderResultsRv), {
    # KIT-351 (D1, K351-03): the guard is outermost, so an error in the commit, or in entering or leaving the
    # owner's scope, is shown and logged and does not end the session.
    runOmicsDesignGuardedSave(function() withDIAStateScope(workflowData$state_manager, function() {
    results <- builderResultsRv()
    reqFn(results)

    runBuilderObserverShell(
      results = results,
      workflowData = workflowData,
      experimentPaths = experimentPaths,
      session = session,
      qcTrigger = qcTrigger
    )
    }))
  }, ignoreNULL = TRUE)
}
