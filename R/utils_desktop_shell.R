# What the page tells the desktop window (G1-36, owner decision P-2): which steps run in the background, which finished
# work was not exported, and the project folder. The window reads `window.msrDesktop` before it closes
# (packaging/electron/main.js); in a web browser nothing reads it. A step in the application's own R process is not
# listed here: the window reads Shiny's busy class for it.

#' The page's receiver of the two messages (`msr-desktop-state` replaces its fields, `msr-step` adds or removes a step).
#' @noRd
desktopShellScript <- function() {
  paste(
    "(function() {",
    "  window.msrDesktop = window.msrDesktop || { running: {}, unsaved: [], analysed: false, projectDir: null };",
    "  function arm() {",
    "    if (!window.Shiny || !window.Shiny.addCustomMessageHandler) return;",
    "    window.Shiny.addCustomMessageHandler('msr-desktop-state', function(state) {",
    "      window.msrDesktop.unsaved = [].concat(state.unsaved || []);",
    "      window.msrDesktop.analysed = !!state.analysed;",
    "      window.msrDesktop.projectDir = state.projectDir || null;",
    "    });",
    "    window.Shiny.addCustomMessageHandler('msr-step', function(step) {",
    "      if (step.running) window.msrDesktop.running[step.id] = true;",
    "      else delete window.msrDesktop.running[step.id];",
    "    });",
    "  }",
    "  if (window.Shiny) arm(); else document.addEventListener('DOMContentLoaded', arm);",
    # G6-08. "Open results folder" sends no path: the window opens the folder R wrote (writeDesktopProjectFolder).
    "  document.addEventListener('click', function(event) {",
    "    if (!event.target || !event.target.closest || !event.target.closest('.msr-open-results')) return;",
    "    event.preventDefault();",
    "    if (window.msrShell && window.msrShell.openResultsFolder) window.msrShell.openResultsFolder();",
    "  });",
    # G6-08. A table's CSV or Excel button names the file after the page title: every table was "MultiScholaR".
    "  var title = null;",
    "  document.addEventListener('click', function(event) {",
    "    var button = event.target && event.target.closest && event.target.closest('.buttons-csv, .buttons-excel');",
    "    var box = button && button.closest('.html-widget');",
    "    if (!box || !box.id) return;",
    "    var now = new Date(), two = function(n) { return (n < 10 ? '0' : '') + n; };",
    "    var day = now.getFullYear() + '-' + two(now.getMonth() + 1) + '-' + two(now.getDate());",
    "    if (title === null) title = document.title;",
    "    document.title = box.id.replace(/_workflow-/, '-').replace(/[^A-Za-z0-9.]+/g, '_') + '_' + day;",
    "    setTimeout(function() { if (title !== null) document.title = title; title = null; }, 3000);",
    "  }, true);",
    "})();",
    sep = "\n"
  )
}

#' The "Open results folder" button (G6-08). It opens the present project's folder, which holds the results. Only the
#' installed application (`MSR_BUNDLE`) has a window that can do that: elsewhere there is no button.
#' @param class The button's CSS classes.
#' @return A button, or NULL outside the installed application.
#' @noRd
desktopResultsFolderButton <- function(class = "btn btn-default") {
  if (!nzchar(Sys.getenv("MSR_BUNDLE"))) return(NULL)
  shiny::tags$button(type = "button", class = paste(class, "msr-open-results"),
    shiny::icon("folder-open"), "Open results folder") # DRAFT wording
}

#' The same button as an item of `shinydashboard::dashboardHeader()`, which takes `li.dropdown` items only. Outside the
#' installed application the item is empty and hidden.
#' @noRd
desktopResultsFolderHeaderItem <- function() {
  button <- desktopResultsFolderButton("btn btn-default btn-sm")
  shiny::tags$li(class = "dropdown", style = if (is.null(button)) "display: none;" else "padding: 10px 8px 0 0;",
    button)
}

#' Tell the window which folder is the present project's: `project-folder.json` in this start's run folder. The window
#' reads this file, never a path held by the page. Nothing is written outside the installed application.
#' @param folder The project's folder, or NULL while there is none.
#' @return NULL invisibly.
#' @noRd
writeDesktopProjectFolder <- function(folder) {
  run_folder <- Sys.getenv("MSR_RUN_FOLDER")
  if (!nzchar(Sys.getenv("MSR_BUNDLE")) || !dir.exists(run_folder)) return(invisible(NULL))
  if (!is.null(folder)) folder <- enc2utf8(normalizePath(folder, winslash = "/", mustWork = FALSE))
  target <- file.path(run_folder, "project-folder.json")
  draft <- paste0(target, ".new")
  writeLines(jsonlite::toJSON(list(projectDir = folder), auto_unbox = TRUE, null = "null"), draft, useBytes = TRUE)
  if (!file.rename(draft, target)) logger::log_warn("The project folder could not be told to the window")
  invisible(NULL)
}

#' Say that a step running outside a busy R process (a worker or a background task) started or ended.
#' @param session The session, or NULL (no page to tell).
#' @param id The step's key.
#' @param running TRUE at the start, FALSE at the end.
#' @noRd
sendDesktopStep <- function(session, id, running) {
  writeDesktopRunningSteps(id, running)
  if (is.null(session) || !is.function(session$sendCustomMessage)) return(invisible(NULL))
  tryCatch(session$sendCustomMessage("msr-step", list(id = id, running = running)),
    error = function(error) logger::log_debug(logger::skip_formatter(conditionMessage(error))))
  invisible(NULL)
}

# The steps running beside this R process, by their keys.
desktopRunningSteps <- new.env(parent = emptyenv())

#' Tell the window how many steps run beside this process: `running-steps.json` in this start's run folder. While one
#' does, the window does not report a silent page as hung. Nothing is written outside the installed application.
#' @param id The step's key.
#' @param running TRUE at the start, FALSE at the end.
#' @return NULL invisibly.
#' @noRd
writeDesktopRunningSteps <- function(id, running) {
  run_folder <- Sys.getenv("MSR_RUN_FOLDER")
  if (!nzchar(Sys.getenv("MSR_BUNDLE")) || !dir.exists(run_folder)) return(invisible(NULL))
  if (running) desktopRunningSteps[[id]] <- TRUE else suppressWarnings(rm(list = id, envir = desktopRunningSteps))
  writeLines(jsonlite::toJSON(list(running = length(desktopRunningSteps)), auto_unbox = TRUE),
    file.path(run_folder, "running-steps.json"))
  invisible(NULL)
}

#' The identity of a saved proteomics table without the settings recorded on it: a differential analysis commits its
#' settings onto the table it ran on and leaves the table's parts as they were. Read once per saved state.
#' @param manager The reference state owner.
#' @noRd
desktopStateContent <- function(manager) {
  reference <- getWorkflowStateReference(manager)
  key <- reference$entity_id
  if (is.null(key)) return(NULL)
  if (!is.null(desktopStateContentCache[[key]])) return(desktopStateContentCache[[key]])
  content <- tryCatch(digest::digest(lapply(readComponentMetadata(manager, reference)$data$components, `[[`,
    "entity_id")), error = function(error) NULL)
  if (is.null(content)) return(key)
  desktopStateContentCache[[key]] <- content
  content
}

# Keyed by the saved state's id, which never changes what it names.
desktopStateContentCache <- new.env(parent = emptyenv())

#' The identity of an omic's finished work: it changes when data are imported again, when the design or the comparisons change and when a
#' step is added, repeated or reverted. For an integration it is the trained model (its inputs are files that are
#' imported again). NULL while nothing is finished. A differential analysis does not change it.
#' @param workflow_data The omic's bus.
#' @noRd
sessionWorkFingerprint <- function(workflow_data) {
  shiny::isolate({
    model <- workflow_data$integration_model
    if (!is.null(model)) return(digest::digest(model$reference$entity_id))
    manager <- workflow_data$state_manager
    state <- manager$current_state
    import <- workflow_data$import_stamp
    if (is.null(state) || identical(state, "initial")) {
      if (!identical(workflow_data$tab_status$setup_import, "complete")) return(NULL)
      return(paste0("imported", import))
    }
    history <- as.character(unlist(manager$getHistory()))
    saved <- if (inherits(manager, "DIAStateAdapter")) {
      history <- rle(history)$values # a settings commit repeats the state's name
      desktopStateContent(manager)
    } else {
      manager$states[[state]]$timestamp
    }
    digest::digest(list(state, history, saved, import, workflow_data$design_matrix, workflow_data$contrasts_tbl))
  })
}

#' The one shared signal of "exported": call it where a session that the app can load again was written, or was loaded.
#' Whatever omic calls it, its work as it stands now is not asked about when the window closes.
#' @param workflow_data The omic's bus.
#' @param session The session.
#' @noRd
markSessionExported <- function(workflow_data, session = shiny::getDefaultReactiveDomain()) {
  # what the file holds, for `omicOutdated()`
  if (shiny::is.reactivevalues(workflow_data)) noteOmicMade(workflow_data, "session_export")
  if (is.null(session) || !is.environment(session$userData)) return(invisible(NULL))
  fingerprint <- tryCatch(sessionWorkFingerprint(workflow_data), error = function(error) NULL)
  if (!is.null(fingerprint)) {
    session$userData$exported_work <- union(session$userData$exported_work, fingerprint)
  }
  invisible(NULL)
}

#' The sentence for one omic with finished work that was not exported: how to keep it.
#' @param omic The omic type.
#' @param workflow_data Its bus.
#' @param labels Environment keeping each omic's export button label: building an omic's configuration to read it takes
#'   about 0.3 s, and this sentence is asked for after every flush.
#' @noRd
desktopKeepSentence <- function(omic, workflow_data, labels = new.env(parent = emptyenv())) {
  name <- paste0(toupper(substring(omic, 1L, 1L)), substring(omic, 2L))
  if (identical(omic, "integration")) {
    return(paste0(name, ": press \"", integrationGuiTexts()[["save_button"]],
            "\" on its Results tab to keep the results of the model."))
  }
  if (is.null(labels[[omic]])) {
    label <- tryCatch(omicGuiConfig(omic)$norm$panels$export$label, error = function(error) NULL)
    labels[[omic]] <- if (is.null(label)) NA_character_ else label
  }
  export <- labels[[omic]]
  if (is.na(export)) {
    if (!omic %in% c("proteomics", "lipidomics", "metabolomics")) {
      return(paste0(name, ": this analysis has no session export; result files in the project folder are all that stays."))
    }
    export <- "Export Normalised Data"
  }
  normalised <- identical(shiny::isolate(workflow_data$tab_status)$normalization, "complete")
  # G1-36: on the DIA peptide states the checkpoint is what keeps the work; its button shows once the design is saved.
  if (!normalised && identical(omic, "proteomics") &&
    identical(shiny::isolate(workflow_data$tab_status)$design_matrix, "complete") &&
    isTRUE(tryCatch(shiny::isolate(isDIAPeptideCheckpoint(workflow_data$state_manager)), error = function(e) FALSE))) {
    return(paste0(name, ": press \"Save peptide checkpoint\" to keep the peptide data."))
  }
  paste0(name, ": press \"", export, "\" on the Normalisation tab",
    if (normalised) "." else " after normalisation; before that it cannot be exported.")
}

#' The sentences for every omic with unexported work, in the order the omics were started. An integration counts while
#' its trained model has no saved results.
#' @param workflow_states Named list of the omics' buses.
#' @param exported Fingerprints marked by `markSessionExported`.
#' @param labels The cache `desktopKeepSentence` fills; kept by the caller from one call to the next.
#' @noRd
desktopUnsavedWork <- function(workflow_states, exported, labels = new.env(parent = emptyenv())) {
  sentences <- lapply(names(workflow_states), function(omic) {
    workflow_data <- workflow_states[[omic]]
    tryCatch({
      if (identical(omic, "integration") && is.null(shiny::isolate(workflow_data$integration_model))) return(NULL)
      fingerprint <- sessionWorkFingerprint(workflow_data)
      if (is.null(fingerprint) || fingerprint %in% exported) return(NULL)
      model <- shiny::isolate(workflow_data$integration_model)
      if (!is.null(model) &&
        identical(shiny::isolate(workflow_data$integration_results)$model, model$reference$entity_id)) {
        return(NULL)
      }
      desktopKeepSentence(omic, workflow_data, labels)
    }, error = function(error) {
      logger::log_debug(logger::skip_formatter(paste("unexported work of", omic, ":", conditionMessage(error))))
      NULL
    })
  })
  as.character(unlist(sentences))
}

#' Whether an omic has run a differential analysis (the closing question then says where its settings are). Integration
#' has none.
#' @param workflow_states Named list of the omics' buses.
#' @noRd
desktopAnalysisRun <- function(workflow_states) {
  any(vapply(workflow_states[setdiff(names(workflow_states), "integration")], function(workflow_data) {
    status <- tryCatch(shiny::isolate(workflow_data$tab_status), error = function(error) NULL)
    "complete" %in% c(status$differential_expression, status$differential_analysis)
  }, logical(1)))
}

#' Keep the page's `window.msrDesktop` up to date: after each flush, send it when it changed.
#' @param session The session.
#' @param values The server's reactive values (`workflow_state`, `project_dirs`, `project_base_dir`).
#' @noRd
registerDesktopState <- function(session, values) {
  sent <- NULL
  labels <- new.env(parent = emptyenv())
  if (!is.function(session$onFlushed)) return(invisible(NULL))
  session$onFlushed(function() {
    # A flush can follow the session's end (an observer's error ends it): there is then nothing to tell.
    tryCatch({
      state <- shiny::isolate(list(
        unsaved = as.list(desktopUnsavedWork(values$workflow_state, session$userData$exported_work, labels)),
        analysed = desktopAnalysisRun(values$workflow_state),
        projectDir = if (!is.null(values$project_dirs)) values$project_base_dir
      ))
      if (!identical(state, sent)) {
        writeDesktopProjectFolder(state$projectDir)
        sent <<- state
        session$sendCustomMessage("msr-desktop-state", state)
      }
    }, error = function(error) logger::log_debug(logger::skip_formatter(conditionMessage(error))))
  }, once = FALSE)
  invisible(NULL)
}
