completeProtDesignPostCheckpoint <- function(
    workflowData,
    experimentPaths,
    session,
    qcTrigger = NULL,
    successMessage,
    successNotificationId = NULL,
    debugQcTrigger = FALSE
) {
  log_info("Design Matrix complete. Triggering UniProt annotation.")

  shiny::showModal(protDesignUniprotModal(session))

  # KIT-412: a lookup that needs the network (a cold cache) runs in a background task with a Cancel button; the
  # callers' continuations then run when it ends (`afterProtDesignPostCheckpoint`). A cache hit, a refused input and
  # test mode take the in-process path below, as before.
  prepared <- tryCatch(prepareProtDesignUniprotBackground(workflowData, experimentPaths), error = function(e) {
    log_warn(paste("The UniProt lookup runs in process; the background route could not be prepared:", conditionMessage(e)))
    NULL
  })
  if (!is.null(prepared)) {
    pending <- startProtDesignUniprotBackground(prepared, workflowData, session, qcTrigger, successMessage,
      successNotificationId)
    if (!is.null(pending)) return(pending)
  }

  runProtDesignUniprotStep(workflowData, function() {
    progressUpdater <- function(current, total) sendProtDesignUniprotProgress(session, current, total)
    taxonId <- protDesignLookupTaxon(workflowData)

    # KIT-103 W3: the computation is the core's annotation step.
    retrieveProtDesignUniprotAnnotations(
      manager = workflowData$state_manager,
      dataCln = workflowData$data_cln,
      proteinColumn = workflowData$column_mapping$protein_col,
      taxonId = taxonId,
      resultsDir = experimentPaths$results_dir,
      sourceDir = experimentPaths$source_dir,
      progressCallback = progressUpdater,
      fastaTable = workflowData$aa_seq_tbl_final,
      # KIT-351 (D4): a mixed species FASTA is annotated for every organism, not the selected one only.
      # VAL-1263: without an organism number the accessions are looked up under every organism.
      organismFilter = !isTRUE(workflowData$mixed_species_analysis$enabled) && !protOrganismTaxonUnset(taxonId)
    )
  })

  finishProtDesignPostCheckpoint(workflowData, qcTrigger, successMessage, successNotificationId)
}

#' The organism number of the Save's UniProt lookup (VAL-1263)
#'
#' The import's number. After an import without one, Ensembl protein IDs cannot be converted, so for them the number
#' entered on the Enrichment page since is used. UniProt accessions are looked up under every organism as before.
#' @noRd
protDesignLookupTaxon <- function(workflowData) {
  taxon <- workflowData$taxon_id
  typed <- trimws(as.character(workflowData$taxon_id_entered %||% ""))
  if (!protOrganismTaxonUnset(taxon) || !grepl("^[1-9][0-9]{0,8}$", typed)) return(taxon)
  column <- workflowData$column_mapping$protein_col
  if (is.null(column)) return(taxon)
  # the bus holds the table as a stored reference: the identifiers are read as the lookup reads them
  found <- readDIAAnnotationIdentifiers(workflowData$state_manager, workflowData$data_cln, column)[[column]]
  ids <- unlist(strsplit(as.character(found), ";"))
  if (isTRUE(detectEnsemblIds(trimws(ids))$is_ensembl)) as.integer(typed) else taxon
}

#' The "Retrieving UniProt Annotations" window (KIT-412: with a Cancel button; the id is the module's).
#' @noRd
protDesignUniprotModal <- function(session) {
  ns <- if (is.function(session$ns)) session$ns else identity
  shiny::modalDialog(
    title = "Retrieving UniProt Annotations",
    shiny::p(
      "Please wait while we retrieve protein annotations from UniProt... ",
      # KIT-412 (DRAFT): the owner sets the final wording. The lookup runs in a background task and can be cancelled.
      "This can take several minutes. You can wait here, or press Cancel to stop the lookup."
    ),
    shiny::div(id = "uniprot_progress_text", "Initialising..."),
    shiny::tags$div(class = "progress",
      shiny::tags$div(
        id = "uniprot_progress_bar",
        class = "progress-bar progress-bar-striped active",
        role = "progressbar",
        style = "width: 0%",
        "0%"
      )
    ),
    footer = shiny::actionButton(ns("uniprot_cancel"), "Cancel", class = "msr-cancel"),
    easyClose = FALSE
  )
}

#' Send one progress record to the page (the `updateUniprotProgress` handler of the design tab).
#' @noRd
sendProtDesignUniprotProgress <- function(session, current, total) {
  tryCatch({
    percent <- round((current / total) * 100)
    session$sendCustomMessage("updateUniprotProgress", list(
      percent = percent,
      text = sprintf("Processing chunk %d of %d (%d%%)", as.integer(current), as.integer(total), percent)
    ))
  }, error = function(e) {
    message(paste("Progress update failed:", e$message))
  })
}

#' The outcome of the lookup on the bus and on the page: the table, the success notice or the notice of its outcome,
#' and the closing of the window (today's code, taking the retrieval as a function).
#' @noRd
runProtDesignUniprotStep <- function(workflowData, retrieve) {
  tryCatch({
    uniprotDatCln <- retrieve()

    workflowData$uniprot_dat_cln <- uniprotDatCln
    shiny::removeModal()
    # KIT-175: a complete retrieval removes an earlier annotation notice; an empty or incomplete one shows the notice
    # of its outcome until it is closed, under a fixed id so that a new attempt replaces it.
    outcome <- attr(uniprotDatCln, "annotation_outcome")
    if (nrow(uniprotDatCln) > 0 && is.null(outcome)) {
      log_info(sprintf("UniProt annotations retrieved successfully. Found %d annotations", nrow(uniprotDatCln)))
      shiny::removeNotification("prot_uniprot_annotation")
      protDesignImportNote("UniProt annotations retrieved successfully.")
    } else {
      notice <- uniprotAnnotationNotice(outcome)
      log_warn(gsub("[{}]", "", notice))
      shiny::showNotification(notice, type = "warning", duration = NULL, id = "prot_uniprot_annotation")
    }
  }, error = function(e) {
    log_warn(paste("Error getting UniProt annotations:", e$message))
    workflowData$uniprot_dat_cln <- NULL
    shiny::removeModal()
    outcome <- list(reason = e$reason %||% "not_attempted", stage = e$stage,
      detail = e$detail %||% redactUniprotDetail(conditionMessage(e)))
    shiny::showNotification(uniprotAnnotationNotice(outcome), type = "warning", duration = NULL,
      id = "prot_uniprot_annotation")
  })
  invisible(NULL)
}

#' What follows the lookup: the QC trigger, the tab status and the success notice.
#' @noRd
finishProtDesignPostCheckpoint <- function(workflowData, qcTrigger, successMessage, successNotificationId) {
  if (!is.null(qcTrigger)) {
    qcTrigger(TRUE)
  }


  updatedStatus <- workflowData$tab_status
  # no success text: an import whose design files could not be written
  updatedStatus$design_matrix <- if (is.null(successMessage)) "pending" else "complete"
  workflowData$tab_status <- updatedStatus

  if (!is.null(successNotificationId)) {
    shiny::removeNotification(successNotificationId)
  }
  # A design saved without comparisons keeps its notice on screen longer; a normal save is unchanged.
  notes <- takeProtDesignImportNotes()
  said <- c(successMessage, notes)
  if (length(said)) shiny::showNotification(paste(said, collapse = " "), type = "message",
    duration = if (length(notes) || any(grepl("without comparisons", said, fixed = TRUE))) 20 else 5)
}

#' Run what a caller does after the post-checkpoint (KIT-412): at once when it ran in process, when the background
#' lookup ends otherwise. A failure in it is shown as a failed save, as the callers' own handlers do.
#' @param pending What `completeProtDesignPostCheckpoint` returned.
#' @param after A function with no arguments.
#' @noRd
afterProtDesignPostCheckpoint <- function(pending, after) {
  if (!inherits(pending, "prot_design_uniprot_pending")) return(after())
  if (isTRUE(pending$done)) return(after())
  pending$after <- after
  invisible(NULL)
}

#' Whether this lookup goes to a background task, and its inputs captured before it starts (KIT-412). NULL sends it
#' to the in-process path: a cache that holds a usable table (`uniprotCacheStatus`, the test `getUniprotAnnotations`
#' applies), an input the in-process path will refuse in its own words, test mode, or an application that is not
#' running. The option `multischolar.uniprot_background` switches the background route on for tests.
#' @return NULL or `list(args, retrieve)`: the plain arguments of the child and the retrieval over captured values.
#' @noRd
prepareProtDesignUniprotBackground <- function(workflowData, experimentPaths) {
  forced <- isTRUE(getOption("multischolar.uniprot_background", FALSE))
  if (!forced && (!isTRUE(shiny::isRunning()) || is_test_mode())) return(NULL)
  manager <- workflowData$state_manager
  dataCln <- workflowData$data_cln
  proteinColumn <- workflowData$column_mapping$protein_col
  taxonId <- protDesignLookupTaxon(workflowData)
  resultsDir <- experimentPaths$results_dir
  sourceDir <- experimentPaths$source_dir
  fastaTable <- workflowData$aa_seq_tbl_final
  organismFilter <- !isTRUE(workflowData$mixed_species_analysis$enabled) && !protOrganismTaxonUnset(taxonId)
  if (is.null(proteinColumn) || is.null(taxonId)) return(NULL)
  cacheDir <- protDesignUniprotCacheDir(resultsDir)
  cache <- uniprotCacheStatus(file.path(cacheDir, "uniprot_annotations.RDS"), organismFilter)
  if (identical(cache$status, "hit")) return(NULL)
  identifiers <- readDIAAnnotationIdentifiers(manager, dataCln, proteinColumn)
  if (!is.data.frame(identifiers) || nrow(identifiers) == 0L) return(NULL)
  list(
    args = list(identifiers = identifiers, proteinColumn = proteinColumn, cacheDir = cacheDir, taxonId = taxonId,
      organismFilter = organismFilter),
    retrieve = function(lookup) retrieveProtDesignUniprotAnnotations(manager = manager, dataCln = dataCln,
      proteinColumn = proteinColumn, taxonId = taxonId, resultsDir = resultsDir, sourceDir = sourceDir,
      fastaTable = fastaTable, organismFilter = organismFilter, lookup = lookup)
  )
}

#' The session's one background-lookup state: the `ExtendedTask`, the running task and the handler of its end.
#' Created once per session, with its Cancel observer and the clean-up when the session ends.
#' @noRd
protDesignUniprotState <- function(session) {
  state <- session$userData$prot_design_uniprot
  if (!is.null(state)) return(state)
  state <- new.env(parent = emptyenv())
  state$active <- FALSE
  state$serial <- 0L
  state$task <- NULL
  state$handler <- NULL
  state$progress_observer <- NULL
  session$userData$prot_design_uniprot <- state
  shiny::withReactiveDomain(session, {
    # One ExtendedTask per session. The child is started by the caller (so that a start failure reaches the in-process
    # fallback); the task only waits for its end and hands the outcome to the handler of the invocation that started it.
    state$extended <- shiny::ExtendedTask$new(function(spec) {
      promises::then(backgroundTaskPromise(spec$task), function(result) {
        if (is.function(state$handler) && identical(spec$serial, state$serial)) {
          state$handler(result)
        } else {
          tryCatch(spec$task$cleanup(), error = function(e) NULL)
        }
        invisible(NULL)
      })
    })
    shiny::observeEvent(session$input$uniprot_cancel, {
      if (isTRUE(session$input$uniprot_cancel > 0)) cancelProtDesignUniprot(session)
    }, ignoreInit = TRUE, domain = session)
  })
  session$onSessionEnded(function() {
    # The window was closed during a lookup: the child goes and its folder with it.
    if (isTRUE(state$active) && !is.null(state$task)) {
      state$active <- FALSE
      tryCatch(state$task$cancel(), error = function(e) NULL)
      tryCatch(state$task$cleanup(), error = function(e) NULL)
    }
  })
  state
}

#' Start the background lookup. NULL when one is already running (the window prevents it; the caller then runs the
#' lookup in process).
#' @return The pending object the callers hand their continuation to (`afterProtDesignPostCheckpoint`).
#' @noRd
startProtDesignUniprotBackground <- function(prepared, workflowData, session, qcTrigger, successMessage,
    successNotificationId) {
  state <- protDesignUniprotState(session)
  if (isTRUE(state$active)) return(NULL)
  owner <- getDIAActiveManager()
  state$serial <- state$serial + 1L
  serial <- state$serial
  pending <- structure(new.env(parent = emptyenv()), class = "prot_design_uniprot_pending")
  pending$done <- FALSE
  pending$after <- NULL
  state$active <- TRUE
  state$task <- NULL
  # A late result or a cancel of an older lookup is a no-op: the handler answers only the current one, once.
  state$handler <- function(result) {
    if (!identical(state$serial, serial) || !isTRUE(state$active)) return(invisible(NULL))
    state$active <- FALSE
    if (!is.null(state$progress_observer)) state$progress_observer$destroy()
    state$progress_observer <- NULL
    task <- state$task
    if (!is.null(task)) tryCatch(task$cleanup(), error = function(e) NULL)
    # Free the task and the captured inputs when this ends (the handler holds `prepared` and `workflowData`).
    on.exit({ state$task <- NULL; state$handler <- NULL }, add = TRUE)
    # I412-01: the end arrives from a promise callback or an observer; the reactive bus is read inside `isolate`, which
    # is harmless in a reactive context. Any failure shows the save-failure text and closes the window.
    tryCatch(shiny::isolate(withDIAStateScope(owner, function() {
      completeProtDesignUniprotBackground(result, prepared, workflowData, qcTrigger, successMessage,
        successNotificationId)
      pending$done <- TRUE
      if (is.function(pending$after)) pending$after()
    })), error = function(e) {
      logOmicsDesignSaveError(e)
      shiny::removeModal()
      # the design was stored before the lookup began
      shiny::showNotification(omicsDesignAfterSaveFailureText(), type = "error", duration = 15)
    })
    invisible(NULL)
  }
  state$progress_observer <- shiny::observe({
    shiny::invalidateLater(500, session)
    if (isTRUE(state$active) && !is.null(state$task)) {
      progress <- tryCatch(state$task$progress(), error = function(e) NULL)
      if (!is.null(progress)) sendProtDesignUniprotProgress(session, progress$current, progress$total)
    }
  }, domain = session)
  started <- tryCatch({
    launcher <- getOption("multischolar.background_launcher", backgroundKeylessTaskStart)
    task <- launcher("asNamespace(\"MultiScholaR\")[[\"uniprotBackgroundBody\"]](args, progress)", prepared$args)
    state$task <- task
    tryCatch(shiny::withReactiveDomain(session, state$extended$invoke(list(task = task, serial = serial))),
      error = function(e) {
        tryCatch(task$cancel(), error = function(e2) NULL)
        tryCatch(task$cleanup(), error = function(e2) NULL)
        stop(e)
      })
    TRUE
  }, error = function(e) {
    log_warn(paste("The UniProt background task could not start:", conditionMessage(e)))
    FALSE
  })
  if (!started) {
    # Nothing ran: the in-process lookup takes over, in this call.
    state$active <- FALSE
    state$task <- NULL
    state$handler <- NULL
    state$progress_observer$destroy()
    state$progress_observer <- NULL
    return(NULL)
  }
  pending
}

#' Cancel the running background lookup: kill the child, close the window, keep the design (KIT-412).
#' @noRd
cancelProtDesignUniprot <- function(session) {
  state <- session$userData$prot_design_uniprot
  if (is.null(state) || !isTRUE(state$active)) return(invisible(NULL))
  if (!is.null(state$task)) tryCatch(state$task$cancel(), error = function(e) NULL)
  state$handler(list(status = "cancelled"))
  invisible(NULL)
}

#' The end of a background lookup, in the main process: the cancel notice and its record row, or the replay of the
#' child's outcome through the same retrieval as the in-process path, then what follows the lookup.
#' @noRd
completeProtDesignUniprotBackground <- function(result, prepared, workflowData, qcTrigger, successMessage,
    successNotificationId) {
  if (identical(result$status, "cancelled")) {
    # A cancel leaves the bus as a failed lookup does: no annotations, the design stays saved. One row says so.
    tryCatch(recordUniprotOutcome(NA_character_, "failed", "annotation not completed: the lookup was cancelled by the user"),
      error = function(e) log_warn(paste("The cancel was not recorded:", conditionMessage(e))))
    workflowData$uniprot_dat_cln <- NULL
    shiny::removeModal()
    shiny::showNotification(protDesignUniprotCancelNotice(), type = "warning", duration = NULL,
      id = "prot_uniprot_annotation")
  } else {
    if (!identical(result$status, "ok")) {
      log_warn(sprintf("The background UniProt lookup ended without an answer (%s, exit status %s)", result$status,
        result$exit_status %||% "unknown"))
    }
    runProtDesignUniprotStep(workflowData, function() prepared$retrieve(uniprotBackgroundLookup(result)))
  }
  finishProtDesignPostCheckpoint(workflowData, qcTrigger, successMessage, successNotificationId)
}

#' DRAFT wording (the owner sets it): the notice after a cancelled lookup.
#' @noRd
protDesignUniprotCancelNotice <- function() {
  paste("The UniProt lookup was cancelled. Your design is saved, but protein annotations were not retrieved.",
    "To fetch them, save the design again before you go on to the next step.",
    "Otherwise the enrichment step uses the annotations saved earlier in this project, if there are any,",
    "or fetches them, which can take several minutes.")
}

#' "Import Existing Design" says what it read and filled in in one message at its end: between start and end the plain
#' messages are kept here. Warnings and refusals are not. Outside an import each message is shown as it comes.
#' @noRd
startProtDesignImportNotes <- function(domain = shiny::getDefaultReactiveDomain()) {
  if (is.environment(domain$userData) && is.null(domain$userData$prot_design_import_notes)) {
    domain$userData$prot_design_import_notes <- character()
  }
  invisible(NULL)
}

protDesignImportNote <- function(text, ..., notify = shiny::showNotification,
                                 domain = shiny::getDefaultReactiveDomain()) {
  notes <- if (is.environment(domain$userData)) domain$userData$prot_design_import_notes
  if (is.null(notes)) return(invisible(notify(text, type = "message", ...)))
  domain$userData$prot_design_import_notes <- c(notes, text)
  invisible(NULL)
}

#' The kept messages, which are then no longer kept (character() when there are none).
#' @noRd
takeProtDesignImportNotes <- function(domain = shiny::getDefaultReactiveDomain()) {
  if (!is.environment(domain$userData)) return(character())
  notes <- domain$userData$prot_design_import_notes
  domain$userData$prot_design_import_notes <- NULL
  as.character(notes)
}

#' Show what an import that stopped or asks a question had read so far.
#' @noRd
sayProtDesignImportNotes <- function(notify = shiny::showNotification) {
  notes <- takeProtDesignImportNotes()
  if (length(notes)) notify(paste(notes, collapse = " "), type = "message", duration = 15)
  invisible(NULL)
}
