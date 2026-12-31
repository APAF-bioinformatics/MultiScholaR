# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

#' KIT-351 (D3, O1). The refusal of a project folder change or an overwrite after an omic has started (DRAFT; the owner
#' sets the final wording).
#' @param folder The folder the session keeps saving to.
#' @noRd
projectFolderLockedText <- function(folder) {
  paste0(
    "The project folder cannot be changed or overwritten after an analysis has started. This session keeps saving to ",
    folder, ". To use a different folder, or to start the project again, close and restart the app."
  )
}

#' The omics a Home tile click may leave selected. An omic whose analysis is open stays selected: unticking its tile would
#' remove its page and its entered values at once.
#' @param requested The omics ticked on the Home tiles.
#' @param started The omics whose analysis page is already open.
#' @return A list with `selected` (started omics first, then the new ones) and `kept` (started omics the click tried to untick).
#' @noRd
keepStartedOmics <- function(requested, started) {
  requested <- as.character(requested)
  started <- as.character(started)
  list(selected = union(started, requested), kept = setdiff(started, requested))
}

#' What the "project already exists" window says the buttons do.
#' @param omics The omics ticked now (setup deletes only their folders).
#' @noRd
overwriteChoiceText <- function(omics = character()) {
  paste(
    "Use Existing Project keeps the files that are there. Your earlier steps do not open by themselves.",
    "Importing new data here and running the later steps replaces files of this project. Copy the project folder first to keep them.",
    "Overwrite Project deletes the", overwriteOmicsPhrase(omics), "folders inside results, results_summary and scripts",
    "(the scripts folder holds saved sessions and designs) and starts again. Other files are kept."
  )
}

#' The omics named in the overwrite texts.
#' @noRd
overwriteOmicsPhrase <- function(omics) {
  if (length(omics) == 0L) return("ticked-omics")
  omics <- tools::toTitleCase(omics)
  if (length(omics) == 1L) return(omics)
  paste(paste(utils::head(omics, -1L), collapse = ", "), "and", utils::tail(omics, 1L))
}

#' The confirmation shown before Overwrite Project deletes anything.
#' @param folder The project folder.
#' @param omics The omics ticked now.
#' @noRd
overwriteConfirmText <- function(folder, omics = character()) {
  paste0(
    "This permanently deletes the ", overwriteOmicsPhrase(omics), " folders inside results, results_summary and scripts in ",
    folder, ", including the saved ", overwriteOmicsPhrase(omics), " analysis. Other files in the folder are kept. ",
    "Press Delete and start again to continue, or Cancel to keep them."
  )
}

#' G1-41. The window shown by Start Analysis while a project is open: it names the project, says what is lost and how
#' to keep it, and offers to go on or to start another project.
#' @param label,folder The open project.
#' @param integration Whether the project has an Integration page.
#' @param earlier Whether the question was opened with "Use the folder of an earlier project".
#' @noRd
projectOpenModal <- function(label, folder, integration = FALSE, earlier = FALSE) {
  shiny::modalDialog(
    title = "Start another project?",
    shiny::p(paste0("The project ", label, " is open, in ", folder, ".")),
    shiny::p(paste(
      "Starting another project closes it. Files already written stay in that folder and are not changed. A step that",
      "is still running is stopped. Only normalised data that you exported, or a saved DIA peptide checkpoint, can be",
      "opened again; every later step is then run again. A saved design can be reused."
    )),
    shiny::p(paste0(
      "To keep your normalised data, first press the export button on the Normalisation tab of each analysis that has one.",
      if (integration) paste(" For Integration, save the results on the Results tab and the record on the Record tab.",
        "The record contains the model file.") else ""
    )),
    if (earlier) shiny::p(paste(
      "To open an earlier project, press \"Start another project\". The new page starts empty. Tick its omics there and",
      "press \"Use the folder of an earlier project\" again."
    )),
    footer = shiny::tagList(
      shiny::modalButton(paste("Go on with", label)),
      testid(shiny::actionButton("start_other_project", "Start another project", class = "btn-primary"),
        "btn-start-other-project")
    )
  )
}

#' G4-05. What Home says under the Start Analysis button while a project is open. The line above the next step names
#' the project and its folder.
#' @noRd
projectOpenHomeText <- function() {
  "Tick another omic to add it to this project. To work on another project, press Start Analysis."
}

#' The steps of each omic's analysis as the overview writes them, read from the tab configuration that draws the pages.
#' Omics with the same steps share a line.
#' @noRd
homeOverviewSteps <- function(omics = c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
  steps <- vapply(omics, function(omic) {
    keys <- vapply(omicPageTabs(omic), `[[`, character(1), "status_key")
    words <- keys
    words[keys %in% c("differential_expression", "differential_analysis")] <- "differential"
    paste0(omicPageNames(omic)[words], ifelse(keys %in% omicPageOptional(omic), " (optional)", ""), collapse = ", ")
  }, character(1))
  named <- split(tools::toTitleCase(omics), factor(steps, levels = unique(steps)))
  paste0(vapply(named, paste, character(1), collapse = " and "), ": ", names(named), ".")
}

#' The first-visit overview on Home: what the app does, what to have ready and which steps follow. It can be closed, and
#' stays closed (a cookie, because the desktop app's address changes at each start). DRAFT wording.
#' @noRd
homeOverviewUi <- function() {
  shiny::tagList(
    # Bootstrap takes the triangle off a summary, so that nothing shows it opens and closes.
    shiny::tags$style(shiny::HTML("#home-overview > summary { display: list-item; cursor: pointer; font-weight: 700; }")),
    shiny::tags$details(id = "home-overview", open = NA,
      shiny::tags$summary("How an analysis goes"),
      shiny::tags$ul(
        shiny::tags$li(paste("MultiScholaR takes your results table through quality control and normalisation,",
          "compares your groups and makes a report.")),
        shiny::tags$li(paste("Have ready: your results file (each tile below says which; for proteomics also the FASTA",
          "file) and a list of which sample belongs to which group.")),
        shiny::tags$li("The steps:", shiny::tags$ul(lapply(homeOverviewSteps(), shiny::tags$li)))
      )
    ),
    shiny::tags$script(shiny::HTML("
      (function() {
        var overview = document.getElementById('home-overview');
        if (/(?:^|; )msrOverviewClosed=true/.test(document.cookie)) overview.removeAttribute('open');
        overview.addEventListener('toggle', function() {
          document.cookie = 'msrOverviewClosed=' + !overview.open + '; max-age=31536000; path=/; SameSite=Strict';
        });
      })();
    "))
  )
}

#' The top of Home: heading, where line and next line, the action bar with both ways to start, and the overview.
#' @noRd
homeTopUi <- function() {
  shiny::fluidRow(shiny::column(12,
    shiny::h2("Welcome to MultiScholaR Interactive Workflow"),
    shiny::uiOutput("home_next"),
    omicActionBarUi(identity,
      main = testid(shiny::actionButton("start_analysis", "Start Analysis", class = "btn-primary",
        icon = shiny::icon("play")), "btn-start-analysis"),
      others = list(testid(shiny::actionButton("use_earlier_project", "Use the folder of an earlier project",
        icon = shiny::icon("folder-open")), "btn-use-earlier-project")),
      bar = "home", slots = TRUE),
    shiny::uiOutput("home_project"),
    homeOverviewUi()
  ))
}

#' What Home's where line, next line and action bar say. DRAFT wording.
#' @param selected The omics ticked on the tiles.
#' @param initialized The omics whose pages are open.
#' @param reopened Whether the project was opened from an earlier folder.
#' @param problem NULL, or `list(status, next_step)` of something that was not done.
#' @return `list(state, word, status, next_step)`; `state` is one of `omicBarStatusUi()`.
#' @noRd
homePageState <- function(selected, initialized, reopened = FALSE, problem = NULL) {
  if (!is.null(problem)) {
    return(list(state = "refused", word = NULL, status = problem$status, next_step = problem$next_step))
  }
  named <- function(omics) tools::toTitleCase(as.character(omics))
  if (length(initialized) > 0L) {
    # the menu lists the ticked omics, so only a ticked one whose page was made can be opened
    omics <- named(intersect(initialized, selected))
    if (length(omics) == 0L) {
      return(list(state = "done", word = "Project open", status = NULL,
        next_step = "Next: tick an omic to add it to this project."))
    }
    several <- length(omics) > 1L
    listed <- if (several) paste(paste(utils::head(omics, -1L), collapse = ", "), "or", utils::tail(omics, 1L)) else omics
    return(list(state = "done", word = "Project open", status = NULL, next_step = paste0(
      "Next: open ", listed, " in the menu on the left.",
      if (isTRUE(reopened)) " Your earlier steps do not open by themselves; each page says how to go on." else "")))
  }
  if (length(selected) == 0L) {
    return(list(state = "not_ready", word = NULL, status = NULL,
      next_step = "Next: choose what you want to analyse. You can choose more than one."))
  }
  list(state = "ready", word = NULL, status = paste0("Chosen: ", paste(named(selected), collapse = ", "), "."),
    next_step = "Next: press Start Analysis. You will then name the analysis and choose a folder.")
}

#' G3-31. `setupDirectories()` reports a folder it could not make only as a warning, so each results folder is looked
#' for afterwards.
#' @param project_dirs What `setupDirectories()` returned.
#' @noRd
assertResultsFolders <- function(project_dirs) {
  folders <- unlist(lapply(project_dirs, function(paths) paths[["results_dir"]]))
  missing <- folders[!dir.exists(folders)]
  if (length(missing) > 0L) stop("results folders were not created: ", paste(missing, collapse = ", "))
  invisible(project_dirs)
}

#' G1-41. Whether an analysis holds anything that unticking it would lose: imported data, a saved state or a model.
#' @param workflow_data The omic's bus, or NULL when its server did not start.
#' @noRd
omicHasWork <- function(workflow_data) {
  if (is.null(workflow_data)) return(FALSE)
  tryCatch(shiny::isolate({
    state <- workflow_data$state_manager$current_state
    !is.null(workflow_data$processing_log$setup_import) ||
      identical(workflow_data$tab_status$setup_import, "complete") ||
      !is.null(workflow_data$integration_import) || !is.null(workflow_data$integration_model) ||
      (!is.null(state) && !identical(state, "initial"))
  }), error = function(error) TRUE)
}

#' G1-41. Closes what the open project holds in this R process, before the page is loaded again for another one:
#' running managed jobs and their folder lease, the state owners (their locks and workers), the global variables the
#' analysis wrote, the GitHub options a push set, and the log shown in the page. Background tasks and worker steps end
#' with the session itself. It ends every controller of the application and removes globals written by any session, so
#' a second browser window on the same R process would lose its project too; the desktop application has one window.
#' @param workflow_states The omics' buses.
#' @param execution The managed application, or NULL.
#' @param globals_at_start The names in `envir` when the session started.
#' @param envir The global environment.
#' @param options_at_start The options a project sets, as they were when the session started.
#' @noRd
closeOpenProject <- function(workflow_states, execution, globals_at_start, envir = .GlobalEnv, options_at_start = list()) {
  if (inherits(execution, "WorkflowExecutionApplication")) {
    for (owner in execution$controllers) closeWorkflowExecutionController(owner)
  }
  for (workflow_data in workflow_states) {
    manager <- shiny::isolate(workflow_data$state_manager)
    if (!is.null(manager)) closeWorkflowStateOwner(manager)
  }
  # `project_dirs` above all: the session summary only sets it when it is absent.
  written <- union(
    setdiff(ls(envir, all.names = TRUE), c(globals_at_start, ".Random.seed")),
    c("project_dirs", "config_list", "uniprot_dat_cln")
  )
  rm(list = intersect(written, ls(envir, all.names = TRUE)), envir = envir)
  if (length(options_at_start) > 0L) options(options_at_start)
  log_messages("")
  invisible(NULL)
}

#' G1-41. Loads the page again for another project. The page is told first, so that the reload is not reported as a
#' lost connection.
#' @noRd
reloadForNewProject <- function(session) {
  session$sendCustomMessage("msr-fresh-start", TRUE)
  session$reload()
}

#' G4-05. The label and folder that reopen an earlier project, from the project's own folder.
#' @param path The folder the user gave.
#' @return `list(label, dir)`, or NULL when the folder is not a project.
#' @noRd
earlierProjectParts <- function(path) {
  path <- setupCleanPath(path)
  if (length(path) != 1L || !nzchar(path)) return(NULL)
  path <- sub("(?<=[^/\\\\:])[/\\\\]+$", "", path, perl = TRUE)
  # A project has an omic's scripts folder, or two of its three folders; a folder with only `data` is anyone's folder.
  omics <- c("proteomics", "metabolomics", "lipidomics", "transcriptomics", "integration")
  if (!dir.exists(path) || !(any(dir.exists(file.path(path, "scripts", omics))) ||
    sum(dir.exists(file.path(path, c("results", "results_summary", "scripts")))) >= 2L)) {
    return(NULL)
  }
  list(label = basename(path), dir = dirname(path))
}

#' G4-06. Why an experiment label cannot name a new folder, or NULL.
#' @noRd
experimentLabelProblem <- function(label) {
  if (grepl("[/\\\\:*?\"<>|[:cntrl:]]", label) || startsWith(label, ".") || endsWith(label, ".")) {
    return(paste(
      "The experiment label names a folder. Do not use / \\ : * ? \" < > | in it, and do not start or end it with a dot."
    ))
  }
  NULL
}

#' G1-35. What an omic's page says after an earlier project folder is opened: the folders come back, the steps do not.
#' @param omic The omic.
#' @param paths `project_dirs[[omic]]`.
#' @return One string.
#' @noRd
reopenedProjectText <- function(omic, paths) {
  first <- "Your earlier steps do not open by themselves."
  sessions <- reopenedProjectSessions(paths)
  if (length(sessions) > 0L) {
    saved <- max(file.mtime(sessions))
    tab <- if (identical(omic, "transcriptomics")) "Differential expression" else "Differential abundance"
    return(paste0(
      first, " An exported session from ", as.integer(format(saved, "%d")), " ", month.name[as.integer(format(saved, "%m"))],
      " ", format(saved, "%Y"), " was found. To continue from the differential analysis, open '", tab,
      "' and press 'Load Filtered Session'."
    ))
  }
  paste0(
    first, " No exported session was found in this project. Import your data to start again; a saved design can be ",
    "reused with 'Import Existing Design' on the Design tab. Import the data first, then the design, and check ",
    "the formula on the ", if (identical(omic, "transcriptomics")) "Differential expression" else "Differential abundance",
    " tab. Earlier result files are in ", paths$results_dir,
    ". Importing new data here and running the later steps replaces files of this project. Copy the project folder first to keep them."
  )
}

#' The exported sessions of an earlier project, as `reopenedProjectText` looks for them.
#' @noRd
reopenedProjectSessions <- function(paths) {
  list.files(as.character(paths$source_dir), pattern = "filtered_session(_data)?_latest\\.(json|rds)$",
    full.names = TRUE)
}

#' What stays on the Design page of a reopened project once new data is imported: the advice of
#' `reopenedProjectText` for a project without an exported session.
#' @param omic The omic.
#' @param paths `project_dirs[[omic]]`.
#' @return One string, or NULL when the project has an exported session.
#' @noRd
reopenedProjectKeepText <- function(omic, paths) {
  if (length(reopenedProjectSessions(paths)) > 0L) return(NULL)
  paste0("Before you go on, copy the project folder if you want to keep its earlier result files (later steps ",
    "replace them), and check the formula on the ",
    if (identical(omic, "transcriptomics")) "Differential expression" else "Differential abundance",
    " tab once the design is saved.")
}

#' G4-06. A typed or pasted path without the quotes that "Copy as path" puts around it.
#' @noRd
setupCleanPath <- function(path) sub("^([\"'])(.*)\\1$", "\\2", trimws(as.character(path)))

#' The setup window. For a new analysis it asks for the label and the folder; for an earlier project only for that
#' project's folder, from which the (hidden) label and folder boxes are filled.
#' @param label,project_dir The values the two boxes start with.
#' @param earlier Whether the window opens an earlier project.
#' @param earlier_path The value the earlier project's box starts with.
#' @noRd
setupModalUi <- function(label, project_dir, earlier = FALSE, earlier_path = "") {
  system_chooser <- requireNamespace("shinyFiles", quietly = TRUE) && !is_test_mode()
  label_box <- testid(
    shiny::textInput("experiment_label",
      "Experiment Label:",
      value = label,
      placeholder = "e.g., workshop_data",
      width = "100%"
    ),
    "input-experiment-label"
  )
  folder_row <- shiny::fluidRow(
    shiny::column(
      9,
      testid(
        shiny::textInput("project_dir",
          "Save the project in this folder:",
          value = project_dir,
          placeholder = "Enter directory path",
          width = "100%"
        ),
        "input-project-dir"
      )
    ),
    shiny::column(
      3,
      if (system_chooser) {
        # KIT-339 (T11): `shinyDirButton` returns a tag list, so the id went on as visible text; it goes on a wrapper.
        testid(
          shiny::tags$div(
            shinyFiles::shinyDirButton("browse_dir",
              "Browse...",
              "Choose the folder for the project",
              icon = shiny::icon("folder-open"),
              style = "width: 100%; margin-top: 25px;"
            )
          ),
          "btn-browse-dir"
        )
      } else {
        testid(
          shiny::actionButton("browse_dir_fallback",
            "Browse...",
            icon = shiny::icon("folder-open"),
            width = "100%",
            style = "margin-top: 25px;"
          ),
          "btn-browse-dir"
        )
      }
    )
  )
  # G6-11 (DRAFT)
  disk_advice <- shiny::p(
    "Choose a folder on this computer's own disk. USB drives, network folders and synchronised folders (OneDrive, Dropbox) can make steps fail."
  )
  body <- if (earlier) {
    shiny::tagList(
      shiny::fluidRow(
        shiny::column(
          9,
          testid(
            shiny::textInput("browse_earlier_typed", "Folder of the earlier project:", value = earlier_path,
              width = "100%"),
            "input-earlier-project"
          )
        ),
        shiny::column(
          3,
          if (system_chooser) {
            shiny::tags$div(shinyFiles::shinyDirButton("browse_earlier", "Browse...",
              "Choose the folder of the earlier project", icon = shiny::icon("folder-open"),
              style = "width: 100%; margin-top: 25px;"))
          }
        )
      ),
      shiny::uiOutput("earlier_project_note"),
      shiny::uiOutput("earlier_project_problem"),
      # Filled from the folder above; the label and folder are not asked a second time.
      shinyjs::hidden(shiny::div(label_box, folder_row)),
      shiny::uiOutput("project_dir_problem"),
      disk_advice
    )
  } else {
    shiny::tagList(
      label_box,
      shiny::uiOutput("experiment_label_problem"),
      # DRAFT
      shiny::p("Used as the name of the project folder and in file names. Letters, numbers, - and _ are safest."),
      shiny::h4("Choose the folder for the project"),
      folder_row,
      shiny::uiOutput("project_dir_problem"),
      shiny::textOutput("project_path_preview"),
      # KIT-381 (DRAFT)
      shiny::p(
        id = "new_folder_help",
        "MultiScholaR creates a new folder, named with the experiment label, inside the folder you choose. You do not need to create it."
      ),
      disk_advice
    )
  }
  # The body has one height whatever it says, so that a note or message that comes or goes above the buttons does not
  # move them between the press and the release of the mouse: the browser would send no click.
  body_style <- shiny::tags$style(shiny::HTML(paste(
    ".msr-setup-body { height: 500px; max-height: calc(100vh - 200px); overflow-y: auto; overflow-x: hidden; }",
    ".msr-setup-body.msr-setup-earlier { height: 300px; }")))
  shiny::modalDialog(
    title = if (earlier) "Use the folder of an earlier project" else "Experiment Setup",
    size = "m",
    body_style,
    shiny::div(class = paste("msr-setup-body", if (earlier) "msr-setup-earlier"),
      shiny::fluidRow(shiny::column(12, body))),
    footer = shiny::tagList(
      shiny::modalButton("Cancel"),
      # KIT-373: the browser disables the button at the click, so a second click cannot be queued behind the first
      # (a server-side disable arrives only after the first click has been handled). The observer re-enables it on
      # every exit that keeps this window open.
      testid(
        shiny::actionButton("confirm_setup", "Continue", class = "btn-primary", onclick = setupContinueDisableScript()),
        "btn-confirm-setup"
      )
    )
  )
}

#' The notice shown when a Home tile click would close an open analysis.
#' @noRd
startedOmicKeptText <- function(kept) {
  paste0(
    "The ", paste(tools::toTitleCase(kept), collapse = ", "), " analysis is open and stays open, because it holds ",
    "imported data. Use the left menu to go to it. To work on another project, press Start Analysis."
  )
}

#' KIT-373. The id and the text of the notice shown while the project is set up and the analysis opens.
#' DRAFT wording for the owner (tickets/kit/WORDING-093.md row 385; the page element is in app_ui).
#' @noRd
setupInProgressNoticeId <- "setup_in_progress_notice"

#' @noRd
setupContinueDisableScript <- function() "this.disabled = true;"

#' @noRd
setupInProgressNoticeText <- function() {
  # KIT-373 (DRAFT): the owner sets the final wording.
  "Setting up the project and opening the analysis. This can take a minute."
}

#' KIT-373. The notice itself: a fixed banner in the page (app_ui), hidden until setup starts. It is a page element and
#' not a Shiny notification so that it does not join the error notifications the observers raise.
#' @noRd
setupInProgressNoticeUi <- function() {
  shinyjs::hidden(
    shiny::div(
      id = setupInProgressNoticeId,
      class = "alert alert-info",
      style = "position: fixed; top: 60px; left: 50%; transform: translateX(-50%); z-index: 2000; margin: 0;",
      setupInProgressNoticeText()
    )
  )
}

#' KIT-373. Show the setup notice. It is cosmetic, so a failure to show it never stops the setup.
#' @noRd
showSetupInProgressNotice <- function() {
  tryCatch(
    shinyjs::show(setupInProgressNoticeId),
    error = function(e) logger::log_warn(paste("Could not show the setup notice:", conditionMessage(e)))
  )
  invisible(NULL)
}

#' KIT-373. Remove the setup notice (hiding a notice that is not up does nothing).
#' @noRd
removeSetupInProgressNotice <- function() {
  tryCatch(
    shinyjs::hide(setupInProgressNoticeId),
    error = function(e) logger::log_warn(paste("Could not remove the setup notice:", conditionMessage(e)))
  )
  invisible(NULL)
}

#' KIT-373. Enable Continue again after an exit that keeps the Experiment Setup window open.
#' @noRd
enableSetupContinue <- function() {
  tryCatch(
    shinyjs::enable("confirm_setup"),
    error = function(e) logger::log_warn(paste("Could not enable Continue:", conditionMessage(e)))
  )
  invisible(NULL)
}

#' KIT-374. Windows path limits at project setup. Whether the Windows rules apply (a function, so tests can set it).
#' @noRd
setupOnWindows <- function() identical(.Platform$OS.type, "windows")

#' KIT-374. The default "Directory Path": `<profile>/MultiScholaR`, a short folder the user can always create; on Windows
#' outside the OneDrive-redirected Documents folder that `~` means to R there, and on Linux not the bare home folder
#' (G6-11). An empty profile path keeps `normalizePath("~")`.
#' @param windows Whether the Windows rules apply.
#' @param home The user's profile folder.
#' @noRd
setupDefaultProjectDir <- function(windows = setupOnWindows(), home = fs::path_home()) {
  home <- as.character(home)
  if (length(home) == 1L && !is.na(home) && nzchar(home)) {
    if (windows) home <- gsub("\\\\", "/", home)
    return(file.path(home, "MultiScholaR"))
  }
  normalizePath("~", winslash = "/")
}

#' G6-11. Runs a check inside a folder of its own in a project folder, and removes that folder again.
#' @param folder An existing folder.
#' @param check Function of the probe folder.
#' @return What `check` returns, or NA when the probe folder cannot be made.
#' @noRd
setupProbeFolder <- function(folder, check) {
  probe <- file.path(folder, ".multischolar-check")
  suppressWarnings(dir.create(probe))
  if (!dir.exists(probe)) return(NA)
  on.exit(unlink(path.expand(as.character(probe)), recursive = TRUE, force = TRUE, expand = FALSE))
  unlink(path.expand(as.character(file.path(probe, c("a", "b", "lock")))), expand = FALSE)
  check(probe)
}

#' G6-11. Whether a file can be locked, tried in a process of its own: a network folder that refuses the lock keeps the
#' file open until its process ends, and the probe folder could not be removed.
#' @param path The lock file.
#' @param runFn The runner (tests pass a stub).
#' @return FALSE when the lock was refused; TRUE when it was taken or could not be tried.
#' @noRd
setupLockWorks <- function(path, runFn = processx::run) {
  code <- paste("lock <- tryCatch(filelock::lock(commandArgs(TRUE)[[1L]], timeout = 0), error = function(e) NULL);",
    "quit(status = if (is.null(lock)) 3L else 0L)")
  result <- tryCatch(runFn(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", code, path),
    env = backgroundTaskEnvironment(), error_on_status = FALSE, timeout = 30,
    # No pipes: R 4.6.1 on Windows can die asking whether a pipe is a terminal. Only the exit status is read.
    stdout = NULL, stderr = NULL), error = function(error) NULL)
  !identical(result$status, 3L)
}

#' G6-11. Why a new proteomics project cannot be made in a folder: files cannot be written there, or cannot be locked,
#' which running a step needs. A plain test write succeeds on a folder that refuses the lock, so the lock is tried.
#' @param folder An existing folder.
#' @param lockFn Whether a file can be locked (an argument, so that tests can make it fail).
#' @return NULL, or why the folder cannot be used.
#' @noRd
setupFolderProblem <- function(folder, lockFn = setupLockWorks) {
  result <- setupProbeFolder(folder, function(probe) {
    if (!tryCatch({
      writeLines("MultiScholaR folder check", file.path(probe, "a"))
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)) return("files cannot be written in it")
    if (!isTRUE(lockFn(file.path(probe, "lock")))) {
      return("files in it cannot be locked, which running a step needs (network folders often cannot)")
    }
    ""
  })
  if (is.na(result)) return("files cannot be created in it")
  if (nzchar(result)) result else NULL
}

#' G6-11. Whether a folder's disk has hard links, which publishing the tables of a DIA import needs (fastduckdb).
#' exFAT and FAT32 disks have none.
#' @param folder An existing folder.
#' @param linkFn The operation (an argument, so that tests can make it fail).
#' @return FALSE when a link could not be made in a folder that takes files; TRUE otherwise.
#' @noRd
setupFolderHasHardLinks <- function(folder, linkFn = file.link) {
  result <- setupProbeFolder(folder, function(probe) {
    source <- file.path(probe, "a")
    if (!tryCatch({
      writeLines("MultiScholaR folder check", source)
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)) return(TRUE)
    isTRUE(tryCatch(suppressWarnings(linkFn(source, file.path(probe, "b"))), error = function(e) FALSE))
  })
  !identical(result, FALSE)
}

#' G6-11. What Continue says about an analysis's project folder. A folder that refuses the file lock cannot run any omic
#' (seen on a Windows network share: each omic's server failed to start), so a new project there is not made and an
#' existing one is not opened. An existing project with another problem opens with a warning; its own folder is judged,
#' a new one by the folder it will be made in.
#' @param project_dir The folder chosen.
#' @param base_dir The project's folder.
#' @param problemFn,linksFn The two checks (arguments, so that tests can make them fail).
#' @return `list(refusal, warnings)`: a refusal for Continue (or NULL), and what to warn about.
#' @noRd
setupFolderVerdict <- function(project_dir, base_dir, problemFn = setupFolderProblem,
                               linksFn = setupFolderHasHardLinks) {
  existing <- dir.exists(base_dir)
  folder <- if (existing) base_dir else project_dir
  problem <- problemFn(folder)
  if (!is.null(problem) && existing && grepl("cannot be locked", problem, fixed = TRUE)) {
    return(list(refusal = paste0("MultiScholaR cannot open this project here: files in its folder cannot be locked, which ",
      "MultiScholaR needs (network folders often cannot). Copy the project to this computer's own disk and open it ",
      "there."), warnings = character()))
  }
  if (!is.null(problem) && !existing) {
    return(list(refusal = paste0("MultiScholaR cannot work in this folder: ", problem,
      ". Choose a folder on this computer's own disk."), warnings = character()))
  }
  list(refusal = NULL, warnings = c(
    lock = if (!is.null(problem)) paste0("This project's folder may not work: ", problem,
      ". If a step fails, copy the project to this computer's own disk."),
    links = if (!isTRUE(linksFn(folder))) paste("This disk cannot create hard links (USB drives in exFAT or FAT32 format, and",
      "some network folders): new DIA and DIA with limpa imports do not work on it. LFQ and TMT imports run. An",
      "exported DIA session can be loaded and analysed here, but peptide quality control does not work. For DIA",
      "data, copy the project to this computer's own disk, or make a new one there.")))
}

#' KIT-374. Create a folder (a function, so tests can make it fail).
#' @noRd
setupCreateFolder <- function(path) isTRUE(suppressWarnings(dir.create(path, recursive = TRUE, showWarnings = FALSE)))

#' KIT-374. The length of the project folder as Windows sees it: the normalised base folder without a trailing separator,
#' a backslash, and the experiment label, counted in characters.
#' @noRd
setupMeasuredPath <- function(project_dir, label) {
  base <- sub("[\\\\/]+$", "", normalizePath(project_dir, winslash = "\\", mustWork = FALSE))
  paste0(base, "\\", label)
}

#' KIT-374. The warning for a long project folder. DRAFT wording for the owner (WORDING-093.md rows 437 and 438).
#' @param n Length of the project folder path in characters.
#' @param is_default Whether the folder is the default one (then the folder itself is not suggested again).
#' @noRd
setupLongPathWarningText <- function(n, is_default = FALSE) {
  advice <- if (is_default) {
    # KIT-374 (DRAFT) row 438
    "A shorter experiment label works best."
  } else {
    # KIT-374 (DRAFT) row 437
    "A shorter folder or a shorter experiment label works best, for example C:\\Users\\<you>\\MultiScholaR. Avoid OneDrive folders."
  }
  paste0(
    "With the experiment label, this folder's path is ", n, " characters long. With Windows' standard settings, some steps ",
    "may not be able to save their files in folders this deep. ", advice, " Press Continue again to go on with this folder."
  )
}

#' KIT-374. Refusal when the default folder cannot be created. DRAFT wording (WORDING-093.md row 439).
#' @noRd
setupDefaultFolderFailedText <- function(path) {
  paste0("The folder ", path, " could not be created. Choose another folder.")
}

#' KIT-373. Evaluate a drive listing (for example `shinyFiles::getVolumes()()`) and log how long it took, to 0.1 s,
#' because the logger stamps whole seconds. The listing is evaluated lazily, after the clock starts.
#' @param site Where the listing is made (a function name).
#' @param listing The expression that lists the drives.
#' @noRd
logTimedDriveListing <- function(site, listing) {
  started <- proc.time()[["elapsed"]]
  on.exit(
    logger::log_info(sprintf("KIT-373 drive listing at %s took %.1f s", site, proc.time()[["elapsed"]] - started)),
    add = TRUE
  )
  listing
}

#' The application server-side
#'
#' @param input,output,session Internal parameters for {shiny}.
#'     DO NOT REMOVE.
#' @rawNamespace import(shiny, except = c(dataTableOutput, renderDataTable))
#' @rawNamespace import(shinyjs, except = runExample)
#' @import shinydashboard
#' @import logger
#' @import shinyFiles
#' @noRd
app_server <- function(input, output, session) {
  execution <- session$userData$workflow_execution
  if (inherits(execution, "WorkflowExecutionApplication")) {
    execution$sessions <- execution$sessions + 1L
    session$onSessionEnded(function() {
      execution$sessions <- execution$sessions - 1L
      if (execution$sessions == 0L) {
        for (owner in execution$controllers) closeWorkflowExecutionController(owner)
      }
    })
  }
  # Initialize the logger for Shiny
  # Note: setup_shiny_logger should be exported or available in the package
  if (exists("setup_shiny_logger")) {
    setup_shiny_logger()
  } else {
    logger::log_info("Custom logger setup not found, using default")
  }

  # Initialize reactive values
  values <- reactiveValues(
    selected_omics = character(),
    workflow_state = list(),
    current_tab = "home",
    project_dirs = NULL,
    experiment_label = NULL,
    project_base_dir = NULL,
    initialized_omics = character(), # Track which modules have been spun up
    reopened = FALSE # G1-35: the project folder was opened with "Use Existing Project"
  )
  registerDesktopState(session, values) # G1-36: what the desktop window asks about before it closes

  # KIT-373: when each setup started, so the log (the file testers send) shows where the time goes after "Continue".
  # The logger stamps whole seconds, so each line also carries the seconds since Continue to 0.1 s.
  setup_timing <- new.env(parent = emptyenv())
  setup_timing$started <- NULL
  startSetupTiming <- function(point) {
    setup_timing$started <- proc.time()[["elapsed"]]
    logger::log_info(sprintf("KIT-373 timing: %s (0.0 s since Continue)", point))
  }
  logSetupTiming <- function(point) {
    since <- if (is.null(setup_timing$started)) NA_real_ else proc.time()[["elapsed"]] - setup_timing$started
    logger::log_info(sprintf("KIT-373 timing: %s (%.1f s since Continue)", point, since))
  }

  # Log Terminal UI Rendering
  output$log_terminal_ui <- shiny::renderUI({
    shinyjqui::jqui_resizable(
      shiny::div(
        id = "log-terminal-wrapper",
        shiny::div(
          id = "log-terminal-panel",
          shiny::tags$button(
            id = "log-terminal-header",
            type = "button",
            `aria-expanded` = "false",
            onclick = "Shiny.setInputValue('toggle_log', Math.random())",
            shiny::icon("terminal"), "Technical log (for troubleshooting)"
          ),
          shinyjs::hidden(
            shiny::div(
              id = "log-content-wrapper",
              shiny::verbatimTextOutput("log_terminal_content")
            )
          )
        )
      )
    )
  })

  # Render log content
  output$log_terminal_content <- shiny::renderText({
    if (exists("log_messages")) {
      messages <- log_messages()
      if (any(nzchar(messages))) messages else "No activity yet."
    } else {
      "Log messages not available"
    }
  })

  # Toggle log visibility
  observeEvent(input$toggle_log, {
    shinyjs::toggle(id = "log-content-wrapper", anim = TRUE)
  })

  # Set up volumes for shinyFiles at the top level
  # A project left by "Start another project" can write its last lines after it was closed.
  log_messages("")
  logger::log_info("--- MultiScholaR App Starting ---")
  volumes <- NULL
  if (requireNamespace("shinyFiles", quietly = TRUE)) {
    message("   app_server: shinyFiles package is available")
    volumes <- shinyFiles::getVolumes()() # Call the function to get the actual volumes list
    message(sprintf(
      "   app_server: Created volumes. Type = %s, class = %s",
      typeof(volumes), paste(class(volumes), collapse = ", ")
    ))

    # Inspect volumes
    tryCatch(
      {
        message(sprintf("   app_server: volumes length = %d", length(volumes)))
        if (length(volumes) > 0) {
          message(sprintf(
            "   app_server: Volume names: %s",
            paste(names(volumes), collapse = ", ")
          ))
        }
      },
      error = function(e) {
        message(sprintf("   app_server ERROR inspecting volumes: %s", e$message))
      }
    )
  } else {
    message("   app_server: shinyFiles package NOT available")
  }

  # Track omics selection
  observe({
    requested <- input$selected_omics
    # G4-05: an omic with nothing imported can be unticked; its page is kept and comes back with the tick.
    kept <- keepStartedOmics(requested, shiny::isolate(Filter(function(omic) omicHasWork(values$workflow_state[[omic]]),
      values$initialized_omics)))
    values$selected_omics <- kept$selected
    if (length(kept$kept) > 0L) {
      showNotification(startedOmicKeptText(kept$kept), type = "warning", duration = 15)
      # Put the unticked tile back as selected (the tile state lives in the page).
      tryCatch(
        shinyjs::runjs(sprintf(
          "%s.forEach(function(o){ if (!selectedOmics.includes(o)) selectedOmics.push(o); var b = document.getElementById(o + '_box'); if (b) b.classList.add('selected'); var c = document.getElementById(o + '_selected'); if (c) c.checked = true; }); Shiny.setInputValue('selected_omics', selectedOmics);",
          jsonlite::toJSON(kept$kept)
        )),
        error = function(e) NULL
      )
    }
  })

  # G1-41: the names in the global environment before this session wrote any.
  globals_at_start <- ls(.GlobalEnv, all.names = TRUE)
  project_options <- c("github_org", "github_user_email", "github_user_name")
  options_at_start <- stats::setNames(lapply(project_options, getOption), project_options)

  # Start Analysis, and "Use the folder of an earlier project": both open the setup window, or, with a project open,
  # the question about starting another one.
  # What Home could not do; it stands in Home's bar until the next try.
  home_problem <- reactiveVal(NULL)
  # Whether the setup window that is up asks for an earlier project, and what its Continue found missing.
  setup_earlier <- FALSE
  earlier_problem <- reactiveVal(NULL)
  output$earlier_project_problem <- shiny::renderUI({
    shiny::req(earlier_problem())
    shiny::div(class = "alert alert-danger", role = "alert", earlier_problem())
  })
  openProjectSetup <- function(label, earlier = FALSE) {
    open <- length(values$initialized_omics) > 0L
    # The buttons are off in this state; the press is still checked.
    if (!open && length(values$selected_omics) == 0) {
      showNotification(
        "Choose at least one omic first.",
        type = "warning"
      )
      return()
    }
    if (open) {
      showModal(projectOpenModal(values$experiment_label, values$project_base_dir,
        integration = "integration" %in% values$initialized_omics, earlier = earlier))
      return()
    }
    # The notice of a folder that could not be made has said to start again: it goes when that is done.
    removeNotification("setup_folders_failed")
    home_problem(NULL)
    clearFolderProblem()
    setup_earlier <<- earlier
    earlier_problem(NULL)
    showModal(setupModalUi(label, setupDefaultProjectDir(), earlier = earlier))
  }
  observeEvent(input$start_analysis, openProjectSetup(paste0("analysis_", format(Sys.Date(), "%Y%m%d"))))
  observeEvent(input$use_earlier_project, openProjectSetup("", earlier = TRUE))

  # G1-41: the servers of the open project keep its folder, so another project needs a new session.
  observeEvent(input$start_other_project, {
    closed <- tryCatch({
      closeOpenProject(shiny::isolate(values$workflow_state), session$userData$workflow_execution, globals_at_start,
        options_at_start = options_at_start)
      TRUE
    }, error = function(error) {
      logger::log_error(paste("The open project could not be closed:", conditionMessage(error)))
      showNotification(paste("The open project could not be closed, so no other project was started. Close",
        "MultiScholaR and start it again."), type = "error", duration = NULL)
      FALSE
    })
    removeModal()
    if (closed) reloadForNewProject(session)
  })

  # Home: the two buttons say why they are off, and the where line, next line and bar follow the state.
  registerOmicAction(session, "start_analysis", function() {
    if (length(values$initialized_omics) == 0L && length(values$selected_omics) == 0L) "Choose at least one omic first."
  }, "Start Analysis", output)
  registerOmicAction(session, "use_earlier_project", function() {
    if (length(values$initialized_omics) == 0L && length(values$selected_omics) == 0L) {
      "Choose the omics of that project first."
    }
  }, "Use the folder of an earlier project", output)
  home_state <- reactive(homePageState(values$selected_omics, values$initialized_omics, values$reopened, home_problem()))
  output$home_next <- shiny::renderUI({
    next_step <- list(text = home_state()$next_step)
    if (length(values$initialized_omics) == 0L) return(omicNextLineUi(identity, next_step))
    omicPageFrameUi(identity, list(omic = paste("Project", values$experiment_label), experiment = "",
      folder = values$project_base_dir), next_step)
  })
  output$home_status <- shiny::renderUI({
    state <- home_state()
    omicBarStatusUi(state$state, state$status, state$word)
  })
  # With a project open the next thing to do is in the menu, so no button of the bar is filled.
  observe(shinyjs::toggleClass("start_analysis-slot", "omic-main", condition = length(values$initialized_omics) == 0L))
  observeEvent(input$selected_omics, home_problem(NULL), ignoreNULL = FALSE, priority = 10)

  # G4-05: with a project open, Home names it.
  output$home_project <- shiny::renderUI({
    if (length(values$initialized_omics) == 0L) return(NULL)
    shinyjs::addClass(selector = "body", class = "msr-project-open")
    shiny::p(projectOpenHomeText())
  })

  # G4-06: where the project goes, while the two boxes are typed.
  output$project_path_preview <- shiny::renderText({
    shiny::req(input$experiment_label, input$project_dir)
    folder <- file.path(setupCleanPath(input$project_dir), input$experiment_label)
    exists <- !is.null(earlierProjectParts(folder))
    if (!exists && !is.null(experimentLabelProblem(trimws(input$experiment_label)))) return("")
    # not under a refusal that stands
    if (!exists && !is.null(folder_problem())) return("")
    # Not for a folder that Continue refuses; the default one is made by Continue where it is not there yet.
    base <- setupCleanPath(input$project_dir)
    path_key <- function(path) normalizePath(path, winslash = "/", mustWork = FALSE)
    if (!exists && !dir.exists(base) &&
          !identical(path_key(base), path_key(setupDefaultProjectDir(windows = setupOnWindows())))) {
      return("")
    }
    # DRAFT
    paste(if (exists) {
      "A project is already at:"
    } else if (dir.exists(folder)) {
      "A folder with this name already exists:"
    } else {
      "The project will be created at:"
    }, folder)
  })
  # Not where the folder is already there.
  observe({
    shiny::req(input$experiment_label, input$project_dir)
    folder <- file.path(setupCleanPath(input$project_dir), input$experiment_label)
    shinyjs::toggle(id = "new_folder_help", condition = !dir.exists(folder))
  })

  # G3-31: a message about the folder stands under the folder box, and goes when the box changes or Continue is accepted.
  folder_problem <- reactiveVal(NULL)
  output$project_dir_problem <- shiny::renderUI({
    shiny::req(folder_problem())
    shiny::div(class = "alert alert-danger", role = "alert", folder_problem())
  })
  label_problem <- reactiveVal(NULL)
  output$experiment_label_problem <- shiny::renderUI({
    shiny::req(label_problem())
    shiny::div(class = "alert alert-danger", role = "alert", label_problem())
  })
  showFolderProblem <- function(text) folder_problem(text)
  clearFolderProblem <- function() {
    folder_problem(NULL)
    label_problem(NULL)
  }
  observeEvent(input$experiment_label, label_problem(NULL))
  # The long-path warning stands until what it is about changes, or Continue is accepted.
  observeEvent(list(input$experiment_label, input$project_dir), removeNotification("setup_long_path_warning"),
    ignoreInit = TRUE)

  # G4-05: the folder of an earlier project fills in its label and the folder that holds it.
  output$earlier_project_note <- shiny::renderUI({
    # DRAFT
    if (!nzchar(input$browse_earlier_typed %||% "")) {
      return(shiny::p("Type or choose the project's own folder, the one that holds results and scripts."))
    }
    parts <- earlierProjectParts(input$browse_earlier_typed)
    shiny::p(if (is.null(parts)) {
      "No MultiScholaR project was found in this folder. Choose the folder that holds results and scripts."
    } else {
      paste0("Project ", parts$label, " found. Press Continue, then Use Existing Project. Your earlier steps do not ",
        "open by themselves.")
    })
  })
  observeEvent(input$browse_earlier_typed, {
    earlier_problem(NULL)
    parts <- earlierProjectParts(input$browse_earlier_typed)
    if (!is.null(parts)) {
      updateTextInput(session, "experiment_label", value = parts$label)
      updateTextInput(session, "project_dir", value = parts$dir)
    } else {
      # The boxes are not shown here: Continue must not open the project of an earlier entry.
      updateTextInput(session, "experiment_label", value = "")
    }
  })

  observeEvent(input$project_dir, folder_problem(NULL))

  # Set up shinyFiles directory browser if available (skipped in test mode)
  if (requireNamespace("shinyFiles", quietly = TRUE) && !is.null(volumes) && !is_test_mode()) {
    setup_roots <- c(Home = as.character(fs::path_home()), volumes)
    shinyFiles::shinyDirChoose(input, "browse_dir",
      roots = setup_roots,
      session = session,
      allowDirCreate = FALSE
    )

    shinyFiles::shinyDirChoose(input, "browse_earlier", roots = setup_roots, session = session, allowDirCreate = FALSE)
    observeEvent(input$browse_earlier, {
      if (!is.null(input$browse_earlier) && !is.integer(input$browse_earlier)) {
        path <- shinyFiles::parseDirPath(setup_roots, input$browse_earlier)
        if (length(path) > 0) updateTextInput(session, "browse_earlier_typed", value = path)
      }
    })

    observeEvent(input$browse_dir, {
      if (!is.null(input$browse_dir) && !is.integer(input$browse_dir)) {
        path <- shinyFiles::parseDirPath(setup_roots, input$browse_dir)
        if (length(path) > 0) {
          updateTextInput(session, "project_dir", value = path)
        }
      }
    })
  } else {
    # Fallback for when shinyFiles is not available
    observeEvent(input$browse_dir_fallback, {
      showNotification(
        "Please install the 'shinyFiles' package for directory browsing, or enter the path manually.",
        type = "message",
        duration = 5
      )
    })
  }

  # KIT-374: the folder (with its label) the long-path warning was last shown for.
  setup_path_warned <- reactiveVal(NULL)

  # Handle experiment setup confirmation
  observeEvent(input$confirm_setup, {
    # KIT-373: Continue was disabled in the browser at the click. Every exit that keeps this window open (the silent
    # req() exits, the two refusals, an error) enables it again; the flag is cleared where the window is closed or
    # replaced.
    window_open <- TRUE
    on.exit(
      if (window_open) {
        removeSetupInProgressNotice()
        enableSetupContinue()
      },
      add = TRUE
    )
    if (setup_earlier) {
      # From the folder box itself: the hidden label and folder boxes are refilled by a round trip through the browser,
      # which a quick press is ahead of. DRAFT wording.
      typed <- input$browse_earlier_typed %||% ""
      parts <- earlierProjectParts(typed)
      if (is.null(parts)) {
        earlier_problem(if (nzchar(setupCleanPath(typed))) {
          "Continue did nothing: this folder holds no MultiScholaR project. Choose the folder that holds results and scripts."
        } else {
          "Continue did nothing: type or choose the folder of the earlier project."
        })
        return()
      }
      label <- parts$label
      project_dir <- parts$dir
    } else {
      project_dir <- setupCleanPath(input$project_dir %||% "")
      label <- input$experiment_label %||% ""
      # DRAFT
      if (!nzchar(trimws(label))) label_problem("Continue did nothing: type a name for the experiment.")
      if (!nzchar(project_dir)) showFolderProblem("Continue did nothing: type or choose the folder to save the project in.")
      if (!nzchar(trimws(label)) || !nzchar(project_dir)) return()
      if (!dir.exists(file.path(project_dir, label))) label <- trimws(label)
    }
    # G4-06: a new project's label must be a folder name. An existing folder, from any earlier version, opens as it is
    # when it is a project.
    if (is.null(earlierProjectParts(file.path(project_dir, label)))) {
      problem <- experimentLabelProblem(label)
      if (!is.null(problem)) {
        label_problem(problem)
        return()
      }
    }

    # KIT-374: on Windows the default folder (in the profile) is created here if it is not there yet. A typed folder that
    # does not exist is still refused below.
    on_windows <- setupOnWindows()
    default_dir <- setupDefaultProjectDir(windows = on_windows)
    path_key <- function(path) normalizePath(path, winslash = "/", mustWork = FALSE)
    is_default_dir <- identical(path_key(project_dir), path_key(default_dir))
    if (is_default_dir && !dir.exists(project_dir) && !setupCreateFolder(project_dir)) {
      showFolderProblem(setupDefaultFolderFailedText(project_dir))
      return()
    }

    # Validate directory
    if (!dir.exists(project_dir)) {
      showFolderProblem(paste0("The folder ", project_dir,
        " does not exist. Choose an existing folder with Browse, or correct the path."))
      return()
    }

    # G6-11: a project that cannot run is refused before any work is done. Every omic and Integration lock files in
    # their project; only proteomics (DIA) needs hard links.
    folder_verdict <- if (any(c("proteomics", "lipidomics", "metabolomics", "transcriptomics",
      "integration") %in% values$selected_omics)) {
      setupFolderVerdict(project_dir, file.path(project_dir, label),
        linksFn = if ("proteomics" %in% values$selected_omics) setupFolderHasHardLinks else function(folder) TRUE)
    }
    if (!is.null(folder_verdict$refusal)) {
      showFolderProblem(folder_verdict$refusal)
      return()
    }

    # KIT-351 (D3): an omic's server keeps the folder it started with, so a different folder is refused
    # once any omic workflow has started. The wording is a DRAFT (the owner sets the final text).
    new_base_dir <- file.path(project_dir, label)
    if (length(values$initialized_omics) > 0L && !is.null(values$project_base_dir) &&
      !identical(normalizePath(new_base_dir, mustWork = FALSE), normalizePath(values$project_base_dir, mustWork = FALSE))) {
      showNotification(projectFolderLockedText(values$project_base_dir), type = "error", duration = NULL)
      return()
    }

    # KIT-374: the paths the app will write below this folder, against what this system takes (found by writing, not by
    # its name or setting). Where nothing could be saved the folder is refused; where some files may not fit, the first
    # Continue warns and keeps this window open, Continue again with the same folder goes on, and a changed folder is
    # checked again. showNotification is the imported binding, as in the code around it (the same package-namespace mocks
    # capture it), which diverges from conventions/R-shiny.md's shiny:: prefix rule.
    measured <- setupMeasuredPath(project_dir, label)
    path_verdict <- setupProjectPathVerdict(measured, values$selected_omics)
    if (identical(path_verdict$state, "refuse")) {
      showFolderProblem(path_verdict$text)
      return()
    }
    if (identical(path_verdict$state, "warn") && !identical(setup_path_warned(), measured)) {
      setup_path_warned(measured)
      showNotification(
        setupLongPathWarningText(nchar(measured, type = "chars"), is_default = is_default_dir),
        type = "warning", duration = 30, id = "setup_long_path_warning"
      )
      return()
    }

    removeNotification("setup_long_path_warning")
    values$experiment_label <- label
    values$project_base_dir <- new_base_dir
    clearFolderProblem()

    # KIT-373: Continue is accepted; the notice stays up until proceed_with_analysis returns (or the user is asked).
    startSetupTiming("Continue accepted")
    showSetupInProgressNotice()

    # Check if the final experiment directory already exists
    if (dir.exists(values$project_base_dir)) {
      # The user is asked what to do next, so nothing is in progress.
      removeSetupInProgressNotice()
      window_open <- FALSE
      is_project <- !is.null(earlierProjectParts(values$project_base_dir))
      # Show modal asking user what to do
      showModal(modalDialog(
        title = if (is_project) "Project Already Exists" else "Folder Already Exists",
        paste0("A ", if (is_project) "project" else "folder", " named '", values$experiment_label,
          "' already exists at this location."),
        " ", overwriteChoiceText(values$selected_omics),
        footer = tagList(
          actionButton("cancel_reuse", "Cancel", class = "msr-cancel"),
          testid(actionButton("reuse_project", "Use Existing Project", class = "btn-primary"), "btn-reuse-project"),
          testid(actionButton("overwrite_project", "Overwrite Project", class = "btn-danger"), "btn-overwrite-project")
        )
      ))
    } else {
      # Directory doesn't exist, so proceed with creation
      window_open <- FALSE
      removeModal()
      # Using a reactiveVal to trigger the setup process
      setup_action("create_new")
    }
    # G6-11: after the question about an existing project, so that it comes first.
    for (name in names(folder_verdict$warnings)) {
      showNotification(folder_verdict$warnings[[name]], type = "warning", duration = NULL,
        id = paste0("setup_folder_", name))
    }
  })

  # Reactive value to control the setup process
  setup_action <- reactiveVal(NULL)

  # Expose state digest for automated test assertions when test mode is active
  if (is_test_mode()) {
    output$test_state_digest <- shiny::renderText({
      shiny::invalidateLater(250)
      workflow_states <- values$workflow_state
      invisible(lapply(workflow_states, function(workflow_state) {
        tryCatch({
          workflow_state$tab_status
          workflow_state$state_manager
          workflow_state$active_tab
          workflow_state$processing_log
        }, error = function(e) NULL)
      }))
      digest <- collect_state_digest(
        values = shiny::reactiveValuesToList(values),
        workflow_states = workflow_states
      )
      jsonlite::toJSON(digest, auto_unbox = TRUE, pretty = TRUE, null = "null")
    })
    shiny::outputOptions(output, "test_state_digest", suspendWhenHidden = FALSE)
  }

  # G4-06: Cancel in "Project Already Exists" goes back to the setup window with what was typed.
  observeEvent(input$cancel_reuse, {
    showModal(setupModalUi(values$experiment_label, dirname(values$project_base_dir), earlier = setup_earlier,
      earlier_path = if (setup_earlier) values$project_base_dir else ""))
  })

  # Observer for "Use Existing"
  observeEvent(input$reuse_project, {
    removeModal()
    startSetupTiming("Use Existing Project accepted")
    showSetupInProgressNotice()
    setup_action("reuse_existing")
  })

  # Observer for "Overwrite"
  observeEvent(input$overwrite_project, {
    removeModal()
    # KIT-351 (O1): refused at once when an omic has started (the confirmation repeats the check).
    if (length(values$initialized_omics) > 0L) {
      showNotification(projectFolderLockedText(values$project_base_dir), type = "error", duration = NULL)
      return()
    }
    # The first press only asks; the folders are deleted by the confirmation below.
    showModal(modalDialog(
      title = "Delete the earlier results?",
      overwriteConfirmText(values$project_base_dir, values$selected_omics),
      footer = tagList(
        modalButton("Cancel"),
        testid(actionButton("confirm_overwrite_project", "Delete and start again", class = "btn-danger"), "btn-confirm-overwrite-project")
      )
    ))
  })

  observeEvent(input$confirm_overwrite_project, {
    removeModal()
    # KIT-351 (O1): overwriting deletes the folders the started omic servers are using, so it is refused too.
    if (length(values$initialized_omics) > 0L) {
      showNotification(projectFolderLockedText(values$project_base_dir), type = "error", duration = NULL)
      return()
    }
    startSetupTiming("Overwrite Project accepted")
    showSetupInProgressNotice()
    setup_action("create_new") # Same action as creating new, but 'force' will handle it
  })

  # Centralized observer to run setupDirectories
  observeEvent(setup_action(), {
    action <- setup_action()
    req(action)

    experiment_dir <- values$project_base_dir

    tryCatch(
      {
        # Call setupDirectories with the appropriate arguments

        # For both "create_new" and "overwrite", we pre-stage scripts and use force=TRUE
        if (action == "create_new") {
          logger::log_info("Creating new project directories...")
          # KIT-234: no workbook is copied any more. As before, scripts/<omic> exists for the omics that had
          # workbooks when setupDirectories(force = TRUE) runs below (it removes and recreates it empty).
          for (omic in intersect(values$selected_omics, c("proteomics", "metabolomics", "integration"))) {
            dir.create(file.path(experiment_dir, "scripts", omic), recursive = TRUE, showWarnings = FALSE)
          }

          if (exists("setupDirectories")) {
            project_dirs_list <- setupDirectories(
              base_dir = experiment_dir,
              omic_types = values$selected_omics,
              label = NULL,
              force = TRUE # This will handle overwriting if the button was clicked
            )
            assertResultsFolders(project_dirs_list)
          } else {
            # Fallback if function not found (dev mode issue?)
            logger::log_error("setupDirectories function not found")
            stop("setupDirectories function not found")
          }
        } else if (action == "reuse_existing") {
          logger::log_info("Reusing existing project directories...")
          if (exists("setupDirectories")) {
            project_dirs_list <- setupDirectories(
              base_dir = experiment_dir,
              omic_types = values$selected_omics,
              label = NULL,
              force = FALSE,
              reuse_existing = TRUE # Use the new parameter
            )
            assertResultsFolders(project_dirs_list)
          } else {
            stop("setupDirectories function not found")
          }
        } else {
          return() # Do nothing if action is not recognized
        }

        values$project_dirs <- project_dirs_list
        # G1-35: only a project opened with nothing running is "reopened"; a running analysis has its steps.
        if (length(values$initialized_omics) == 0L) values$reopened <- identical(action, "reuse_existing")

        home_problem(NULL)
        logSetupTiming("setupDirectories finished")
        logger::log_info(paste("Project setup complete. Action:", action))

        # Common logic to proceed after setup
        proceed_with_analysis()
      },
      error = function(e) {
        logger::log_error(paste("Failed to set up project directories:", e$message))
        removeSetupInProgressNotice()
        # The setup window is closed by now, so this one is a notice.
        home_problem(list(status = paste0("The project folders could not be created in ", experiment_dir, "."),
          next_step = paste("Next: check that you may write there and that the disk is not full, then press Start",
            "Analysis again.")))
        showNotification(paste0("The project folders could not be created in ", experiment_dir,
          ". Check that you may write there and that the disk is not full, then press Start Analysis again."),
          type = "error", duration = NULL, id = "setup_folders_failed")
      }
    )

    # Reset the action so it can be triggered again
    setup_action(NULL)
  })

  # One omic's page: heading, the reopened-project note and the module's UI.
  drawn_pages <- new.env(parent = emptyenv())
  drawn_pages$omics <- character()
  omicPage <- function(omic) {
    output[[paste0("reopen_note_", omic)]] <- shiny::renderUI({
      # Once this window holds the project's data (a loaded session, a new import), following the note would load
      # over that work.
      shiny::req(isTRUE(values$reopened), omic != "integration", values$project_dirs[[omic]])
      paths <- values$project_dirs[[omic]]
      status <- values$workflow_state[[omic]]$tab_status
      note <- function(text) shiny::div(
        class = "alert alert-info alert-dismissible",
        shiny::tags$button(type = "button", class = "close", `data-dismiss` = "alert", `aria-label` = "Close", "\u00d7"),
        text
      )
      # 'Import Existing Design' restores the data and completes the design step, and leaves the import step pending
      if (!identical(status$setup_import, "complete") && !identical(status$design_matrix, "complete")) {
        return(note(reopenedProjectText(omic, paths)))
      }
      # Later steps replace files of the earlier project: with nothing exported to load, say so until the design is saved.
      keep <- reopenedProjectKeepText(omic, paths)
      shiny::req(keep, !identical(status$design_matrix, "complete"))
      shiny::conditionalPanel(sprintf("input['%s_workflow-%s'] === 'design'", omic,
        omicGuiConfig(omic)$shell$tabset_id), note(keep))
    })
    message(sprintf("   Processing omic: %s", omic))

    shinydashboard::tabItem(
      tabName = paste0(omic, "_tab"),
      # G2-04: the module pages of these omics print their own "<Omic> Workflow" heading.
      # For screen readers only; the experiment stands in the module page's own first line.
      if (!omic %in% c("lipidomics", "metabolomics", "transcriptomics")) {
        shiny::h2(class = "sr-only", tools::toTitleCase(omic), " Workflow")
      },
      shiny::uiOutput(paste0("reopen_note_", omic)),

      # Load the appropriate UI module
      tryCatch(
        {
          message(sprintf("   [%s] Starting UI module load", omic))

          # Call the UI function for this omics type
          # Refactored to use mod_{omic}_ui convention
          ui_function_name <- paste0("mod_", omic, "_ui")
          message(sprintf("   [%s] Looking for function: %s", omic, ui_function_name))

          if (exists(ui_function_name)) {
            message(sprintf("   [%s] Function exists check: TRUE", omic))
            ui_function <- get(ui_function_name)
            message(sprintf(
              "   [%s] Function retrieved. Type: %s, Class: %s",
              omic, typeof(ui_function), class(ui_function)
            ))

            # Check if it's actually a function
            if (!is.function(ui_function)) {
              message(sprintf("   [%s] ERROR: Object is not a function!"))
              stop(sprintf("%s is not a function", ui_function_name))
            }

            # Try to inspect the function
            message(sprintf("   [%s] Function formals:", omic))
            print(formals(ui_function))

            # Call the function
            # Using standard ID
            module_id <- paste0(omic, "_workflow")
            message(sprintf("   [%s] Calling function with id: %s", omic, module_id))

            result <- ui_function(module_id)

            message(sprintf(
              "   [%s] Function call completed. Result type: %s, class: %s",
              omic, typeof(result), class(result)
            ))

            # G2-04: the value of the block, not `return()`, which would drop the page around it.
            result
          } else {
            message(sprintf("   [%s] Function exists check: FALSE", omic))
            shiny::div(
              class = "alert alert-warning",
              shiny::h4("Module not yet implemented"),
              shiny::p(paste("The", omic, "workflow module is under development."))
            )
          }
        },
        error = function(e) {
          message(sprintf("   [%s] ERROR in tryCatch: %s", omic, e$message))
          message(sprintf("   [%s] Error call stack:", omic))
          print(sys.calls())

          shiny::div(
            class = "alert alert-danger",
            shiny::h4("Error loading module"),
            shiny::p("Error details:", e$message)
          )
        }
      )
    )
  }

  # Helper function to continue the app initialization after directory setup
  proceed_with_analysis <- function() {
    # KIT-373: the setup notice ends here on an error, or when no omic is waiting to start. Otherwise it stays until the
    # watchdog below has started the module servers (what the server can observe; the tab renders just after that).
    finished <- FALSE
    on.exit(
      {
        logSetupTiming("proceed_with_analysis returned")
        omic_waiting <- length(setdiff(
          shiny::isolate(values$selected_omics), shiny::isolate(values$initialized_omics)
        )) > 0L
        if (!finished || !omic_waiting) removeSetupInProgressNotice()
      },
      add = TRUE
    )
    # Modules are auto-loaded by package/load_all, so no need to sourceDir

    # Generate dynamic UI elements
    output$dynamic_menu <- renderUI({
      menu_items <- lapply(values$selected_omics, function(omic) {
        menuItem(
          text = tools::toTitleCase(omic),
          tabName = paste0(omic, "_tab"),
          icon = switch(omic,
            proteomics = shiny::icon("dna"),
            metabolomics = shiny::icon("flask"),
            transcriptomics = shiny::icon("chart-line"),
            lipidomics = shiny::icon("oil-can"),
            integration = shiny::icon("project-diagram")
          )
        )
      })
      do.call(tagList, menu_items)
    })

    # G4-05: the pages are drawn once per project. An omic added later is appended (below, in the watchdog), so what
    # was entered on the pages already open stays.
    if (length(shiny::isolate(values$initialized_omics)) == 0L) {
      first_omics <- shiny::isolate(values$selected_omics)
      drawn_pages$omics <- first_omics
      output$dynamic_tabs <- renderUI({
        message(sprintf("   Selected omics: %s", paste(first_omics, collapse = ", ")))
        tab_items <- lapply(first_omics, omicPage)
        message(sprintf("   Total tab items created: %d", length(tab_items)))
        do.call(shiny::tagList, tab_items)
      })
    }

    # Switch to first omics tab if staying on "home"
    if (values$current_tab == "home" && length(values$selected_omics) > 0) {
      shinydashboard::updateTabItems(session, "main_menu", paste0(values$selected_omics[1], "_tab"))
    }
    finished <- TRUE
  }

  # =========================================================================
  # REACTIVE WATCHDOG: Server Module Initialization
  # =========================================================================
  # This observer watches for changes in selected_omics. If a new omic is
  # selected (that hasn't been initialized yet), it spins up the server module.
  # This ensures that even late-added omics get their server logic running.
  observe({
    # Only proceed if the project is set up
    req(values$project_dirs)
    req(values$selected_omics)

    # Identify which selected omics haven't been initialized
    new_omics <- setdiff(values$selected_omics, values$initialized_omics)

    if (length(new_omics) > 0) {
      logger::log_info(sprintf("Watchdog detected new omics to initialize: %s", paste(new_omics, collapse = ", ")))

      # --- 1. Perform Filesystem Setup for New Omics ---
      # We need to ensure folders exist for these new omics
      experiment_dir <- values$project_base_dir

      # KIT-234: no workbook is copied any more. The copy used to create scripts/<omic> for the omics that had
      # workbooks; their session stores need it (createWorkflowSessionOwner, integrationSessionOwner), so it is
      # still created when absent, for the same omics only.
      for (omic in intersect(new_omics, c("proteomics", "metabolomics", "integration"))) {
        dir.create(file.path(experiment_dir, "scripts", omic), recursive = TRUE, showWarnings = FALSE)
      }

      # Update directory structure (Additive)
      if (exists("setupDirectories")) {
        # We pass the full list of selected omics. setupDirectories should be robust enough
        # to just ensure folders exist. We use reuse_existing=TRUE and force=FALSE.
        # KIT-414: a failure here must not end the session with the setup notice still up. The omics are NOT marked as
        # initialised (that would leave their tabs without a server and lock the project folder, KIT-351); unticking and
        # ticking the analysis again changes selected_omics and runs this observer again.
        setup_ok <- tryCatch(
          {
            new_project_dirs <- setupDirectories(
              base_dir = experiment_dir,
              omic_types = values$selected_omics,
              label = NULL,
              force = FALSE,
              reuse_existing = TRUE
            )
            assertResultsFolders(new_project_dirs)
            values$project_dirs <- new_project_dirs
            TRUE
          },
          error = function(e) {
            logger::log_error(paste("Failed to set up project directories for new omics:", conditionMessage(e)))
            removeSetupInProgressNotice()
            home_problem(list(
              status = paste0("The project folders could not be set up for ", paste(new_omics, collapse = ", "), "."),
              next_step = paste("Next: check that the project folder exists and can be written to, then untick and tick",
                "the analysis again.")))
            # KIT-414 (DRAFT): the owner sets the final wording.
            showNotification(
              sprintf(
                paste(
                  "The project folders could not be set up for %s, %s.",
                  "Your files were not changed.",
                  "Check that the project folder exists and can be written to,",
                  "then untick and tick the analysis again on the home page."
                ),
                paste(new_omics, collapse = ", "),
                if (length(new_omics) == 1L) "so that analysis was not started" else "so those analyses were not started"
              ),
              type = "error", duration = NULL, id = "project_setup_failed"
            )
            FALSE
          }
        )
        if (!isTRUE(setup_ok)) {
          return(invisible(NULL))
        }
        logger::log_info("Updated project directories for new omics.")
      } else {
        logger::log_error("setupDirectories function not found during dynamic setup")
      }

      added <- setdiff(new_omics, drawn_pages$omics)
      for (omic in added) {
        shiny::insertUI("#dynamic_tabs", where = "beforeEnd", ui = shiny::isolate(omicPage(omic)), immediate = TRUE,
          session = session)
        drawn_pages$omics <- c(drawn_pages$omics, omic)
      }
      if (length(added) > 0L && length(shiny::isolate(values$initialized_omics)) > 0L) {
        several <- length(added) > 1L
        showNotification(sprintf("%s %s added to project %s. Open %s from the left menu.",
          paste(tools::toTitleCase(added), collapse = " and "), if (several) "were" else "was",
          shiny::isolate(values$experiment_label), if (several) "them" else "it"),
          type = "message", duration = 10)
      }

      for (omic in new_omics) {
        message(sprintf("--- Initializing server module for: %s ---", omic))

        tryCatch(
          {
            # Call the server function for this omics type
            server_function_name <- paste0("mod_", omic, "_server")
            message(sprintf("   Looking for server function: %s", server_function_name))

            if (exists(server_function_name)) {
              server_function <- get(server_function_name)

              # Check if it's actually a function
              if (!is.function(server_function)) {
                stop(sprintf("%s is not a function", server_function_name))
              }

              message(sprintf("   Calling server function for %s", omic))

              # Initialize the Module
              workflow_data <- server_function(
                id = paste0(omic, "_workflow"),
                project_dirs = values$project_dirs,
                omic_type = omic,
                experiment_label = values$experiment_label,
                volumes = volumes
              )

              # Store the workflow data
              values$workflow_state[[omic]] <- workflow_data
              if (!is.null(workflow_data)) watchWorkflowDesignPaths(workflow_data, omic, values$project_dirs[[omic]])
              message(sprintf("   Workflow data stored for %s", omic))

              # Mark as initialized immediately to prevent re-entry
              values$initialized_omics <- c(values$initialized_omics, omic)
            } else {
              message(sprintf("   Server function exists: FALSE for %s", omic))
              # Mark as initialized to stop trying
              values$initialized_omics <- c(values$initialized_omics, omic)
            }
          },
          error = function(e) {
            message(sprintf("   ERROR initializing server for %s: %s", omic, e$message))
            logger::log_error(paste("Could not initialize server for", omic, ":", e$message))
            # The page is never left dead without a word: it says so itself, for any reason.
            shiny::insertUI(paste0("#shiny-tab-", omic, "_tab"), where = "afterBegin",
              ui = omicStartFailedNotice(omic, e$message, values$project_dirs[[omic]]), immediate = TRUE, session = session)
            # Even on error, we might want to mark as initialized to prevent infinite loops,
            # or we might want to retry? For now, let's NOT mark it so it might try again if fixed?
            # Actually, better to mark it to avoid crashing the observer repeatedly.
            values$initialized_omics <- c(values$initialized_omics, omic)
          }
        )
      }

      # KIT-373: the module servers (and the drive listings they make) have started; the setup notice ends here.
      logSetupTiming("module servers started")
      removeSetupInProgressNotice()
    }
  })
}
