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

#' G1-41. The window shown when a project is already open: this session keeps saving to its folder, so work on another
#' project does not start here.
#' @noRd
projectOpenText <- function(label, folder) {
  paste0(
    "MultiScholaR is still working on the project ", label, ". No other project was started. To start another project, ",
    "close MultiScholaR and start it again. The results of ", label, " stay in ", folder, "."
  )
}

#' @noRd
projectOpenModal <- function(label, folder) {
  shiny::modalDialog(
    title = "A project is already open",
    projectOpenText(label, folder),
    footer = shiny::modalButton(paste("Go on with", label))
  )
}

#' G4-05. What Home says in place of the Start Analysis button while a project is open.
#' @noRd
projectOpenHomeText <- function(label, folder) {
  paste0(
    "Open project: ", label, ", in ", folder, ". Tick another omic to add it to this project. To work on another ",
    "project, close MultiScholaR and start it again."
  )
}

#' G1-35. What an omic's page says after an earlier project folder is opened: the folders come back, the steps do not.
#' @param omic The omic.
#' @param paths `project_dirs[[omic]]`.
#' @return One string.
#' @noRd
reopenedProjectText <- function(omic, paths) {
  first <- "Your earlier steps do not open by themselves."
  sessions <- list.files(as.character(paths$source_dir), pattern = "filtered_session(_data)?_latest\\.(json|rds)$",
    full.names = TRUE)
  if (length(sessions) > 0L) {
    saved <- max(file.mtime(sessions))
    tab <- if (omic %in% c("lipidomics", "metabolomics")) "Differential Analysis" else "Differential Expression"
    return(paste0(
      first, " An exported session from ", as.integer(format(saved, "%d")), " ", month.name[as.integer(format(saved, "%m"))],
      " ", format(saved, "%Y"), " was found. To continue from the differential analysis, open '", tab,
      "' and press 'Load Filtered Session'."
    ))
  }
  paste0(
    first, " No exported session was found in this project. Import your data to start again; a saved design can be ",
    "reused with 'Import Existing Design' on the Design Matrix tab. Import the data first, then the design, and check ",
    "the formula on the analysis tab. Earlier result files are kept in ", paths$results_dir, "."
  )
}

#' G4-06. A typed or pasted path without the quotes that "Copy as path" puts around it.
#' @noRd
setupCleanPath <- function(path) sub("^([\"'])(.*)\\1$", "\\2", trimws(as.character(path)))

#' The Experiment Setup window.
#' @param label,project_dir The values the two boxes start with.
#' @noRd
setupModalUi <- function(label, project_dir) {
  shiny::modalDialog(
    title = "Experiment Setup",
    size = "m",
    shiny::fluidRow(
      shiny::column(
        12,
        testid(
          shiny::textInput("experiment_label",
            "Experiment Label:",
            value = label,
            placeholder = "e.g., workshop_data",
            width = "100%"
          ),
          "input-experiment-label"
        ),
        shiny::br(),
        shiny::h4("Project Output Directory"),
        shiny::p("Select where to create the project directories:"),
        shiny::fluidRow(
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
            if (requireNamespace("shinyFiles", quietly = TRUE) && !is_test_mode()) {
              # KIT-339 (T11): `shinyDirButton` returns a tag list, so the id went on as visible text; it goes on a wrapper.
              testid(
                shiny::tags$div(
                  shinyFiles::shinyDirButton("browse_dir",
                    "Browse...",
                    "Select Project Output Directory",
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
        ),
        shiny::textOutput("project_path_preview"),
        # KIT-381 (DRAFT)
        shiny::p(
          "MultiScholaR creates a new folder, named with the experiment label, inside the folder you choose. You do not need to create it."
        ),
        shiny::p(
          "To go back to an earlier project, enter its label and the folder that contains it, then choose Use Existing Project."
        )
      )
    ),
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
    "The ", paste(tools::toTitleCase(kept), collapse = ", "), " analysis is open and stays open, because closing it ",
    "would discard what you entered. Use the left menu to go to it. To start again, close and restart the app."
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

#' KIT-374. Whether Windows has long paths switched on (`LongPathsEnabled` = 1). Any error, missing value or other value
#' counts as off, so the user is warned rather than left unwarned. The key is the one packaging/verify/figure-paths.R reads.
#' `readRegistry` exists in utils on Windows only, so it is looked up by name (a plain `utils::readRegistry` is reported by
#' R CMD check on other systems).
#' @param readFn Returns the registry value (injectable for tests).
#' @noRd
windowsLongPathsEnabled <- function(readFn = function() {
                                      reader <- get("readRegistry", envir = asNamespace("utils"))
                                      reader("SYSTEM\\CurrentControlSet\\Control\\FileSystem", "HLM")$LongPathsEnabled
                                    }) {
  value <- tryCatch(readFn(), error = function(e) NULL)
  isTRUE(length(value) == 1L && !is.na(value) && suppressWarnings(as.numeric(value)) == 1)
}

#' KIT-374. The default "Directory Path". On Windows it is `<profile>/MultiScholaR`: a short folder the user can always
#' create, outside the OneDrive-redirected Documents folder that `~` means to R on Windows. An empty profile path, and any
#' other system, keep `normalizePath("~")`.
#' @param windows Whether the Windows rules apply.
#' @param home The user's profile folder.
#' @noRd
setupDefaultProjectDir <- function(windows = setupOnWindows(), home = fs::path_home()) {
  home <- as.character(home)
  if (windows && length(home) == 1L && !is.na(home) && nzchar(home)) {
    return(file.path(gsub("\\\\", "/", home), "MultiScholaR"))
  }
  normalizePath("~", winslash = "/")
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
      log_messages()
    } else {
      "Log messages not available"
    }
  })

  # Toggle log visibility
  observeEvent(input$toggle_log, {
    shinyjs::toggle(id = "log-content-wrapper", anim = TRUE)
  })

  # Set up volumes for shinyFiles at the top level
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
    kept <- keepStartedOmics(requested, shiny::isolate(values$initialized_omics))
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

  # Handle start analysis button
  observeEvent(input$start_analysis, {
    if (length(values$selected_omics) == 0) {
      showNotification(
        "Please select at least one omics type to analyze",
        type = "warning"
      )
      return()
    }

    # G1-41: the servers of an open project keep its folder, so setup does not start a second one in this session.
    if (length(values$initialized_omics) > 0L) {
      showModal(projectOpenModal(values$experiment_label, values$project_base_dir))
      return()
    }

    # Show modal to get experiment label and output directory
    showModal(setupModalUi(paste0("analysis_", format(Sys.Date(), "%Y%m%d")), setupDefaultProjectDir()))
  })

  # G4-05: with a project open, Home names it instead of offering to start another.
  output$home_project <- shiny::renderUI({
    if (length(values$initialized_omics) == 0L) return(NULL)
    shiny::tagList(
      shiny::tags$style("#start_analysis { display: none; }"),
      shiny::p(projectOpenHomeText(values$experiment_label, values$project_base_dir))
    )
  })

  # G4-06: where the project goes, while the two boxes are typed.
  output$project_path_preview <- shiny::renderText({
    shiny::req(input$experiment_label, input$project_dir)
    paste("The project will be created at:", file.path(setupCleanPath(input$project_dir), input$experiment_label))
  })

  # G3-31: a message about the folder goes when the folder box changes or Continue is accepted.
  folder_problem <- new.env(parent = emptyenv())
  folder_problem$shown <- FALSE
  showFolderProblem <- function(text) {
    folder_problem$shown <- TRUE
    showNotification(text, type = "error", duration = NULL, id = "setup_folder_problem")
  }
  clearFolderProblem <- function() {
    if (folder_problem$shown) shiny::removeNotification("setup_folder_problem")
    folder_problem$shown <- FALSE
  }
  observeEvent(input$project_dir, clearFolderProblem())

  # Set up shinyFiles directory browser if available (skipped in test mode)
  if (requireNamespace("shinyFiles", quietly = TRUE) && !is.null(volumes) && !is_test_mode()) {
    setup_roots <- c(Home = as.character(fs::path_home()), volumes)
    shinyFiles::shinyDirChoose(input, "browse_dir",
      roots = setup_roots,
      session = session,
      allowDirCreate = FALSE
    )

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
    req(input$experiment_label)
    req(input$project_dir)
    project_dir <- setupCleanPath(input$project_dir)
    req(nzchar(project_dir))

    # KIT-374: on Windows the default folder (in the profile) is created here if it is not there yet. A typed folder that
    # does not exist is still refused below.
    on_windows <- setupOnWindows()
    default_dir <- setupDefaultProjectDir(windows = on_windows)
    path_key <- function(path) normalizePath(path, winslash = "/", mustWork = FALSE)
    is_default_dir <- on_windows && identical(path_key(project_dir), path_key(default_dir))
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

    # KIT-351 (D3): an omic's server keeps the folder it started with, so a different folder is refused
    # once any omic workflow has started. The wording is a DRAFT (the owner sets the final text).
    new_base_dir <- file.path(project_dir, input$experiment_label)
    if (length(values$initialized_omics) > 0L && !is.null(values$project_base_dir) &&
      !identical(normalizePath(new_base_dir, mustWork = FALSE), normalizePath(values$project_base_dir, mustWork = FALSE))) {
      showNotification(projectFolderLockedText(values$project_base_dir), type = "error", duration = NULL)
      return()
    }

    # KIT-374: a project folder longer than 60 characters is warned about on Windows when long paths are off (KIT-052
    # measured the limits at 77 and about 99 characters; 60 is the documented margin). With long paths on every figure was
    # present at 101 to 131 characters, so no warning is shown; beyond 131 is not measured. A registry read that fails
    # counts as off. The first Continue shows the warning and keeps this window open; Continue again with the same folder
    # goes on, and a changed folder is checked again. showNotification is the imported binding, as in the code around it
    # (the same package-namespace mocks capture it), which diverges from conventions/R-shiny.md's shiny:: prefix rule.
    if (on_windows) {
      measured <- setupMeasuredPath(project_dir, input$experiment_label)
      if (nchar(measured, type = "chars") > 60L && !windowsLongPathsEnabled() && !identical(setup_path_warned(), measured)) {
        setup_path_warned(measured)
        showNotification(
          setupLongPathWarningText(nchar(measured, type = "chars"), is_default = is_default_dir),
          type = "warning", duration = 30, id = "setup_long_path_warning"
        )
        return()
      }
    }

    values$experiment_label <- input$experiment_label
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
      # Show modal asking user what to do
      showModal(modalDialog(
        title = "Project Already Exists",
        paste0("A project named '", values$experiment_label, "' already exists at this location."),
        " ", overwriteChoiceText(values$selected_omics),
        footer = tagList(
          actionButton("cancel_reuse", "Cancel", class = "msr-cancel"),
          testid(actionButton("reuse_project", "Use Existing Project"), "btn-reuse-project"),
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
    showModal(setupModalUi(values$experiment_label, dirname(values$project_base_dir)))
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
          } else {
            stop("setupDirectories function not found")
          }
        } else {
          return() # Do nothing if action is not recognized
        }

        values$project_dirs <- project_dirs_list
        # G1-35: only a project opened with nothing running is "reopened"; a running analysis has its steps.
        if (length(values$initialized_omics) == 0L) values$reopened <- identical(action, "reuse_existing")

        logSetupTiming("setupDirectories finished")
        logger::log_info(paste("Project setup complete. Action:", action))

        # Common logic to proceed after setup
        proceed_with_analysis()
      },
      error = function(e) {
        logger::log_error(paste("Failed to set up project directories:", e$message))
        removeSetupInProgressNotice()
        showFolderProblem(paste0("The project folders could not be created in ", experiment_dir,
          ". Check that you may write there and that the disk is not full, then press Start Analysis again."))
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
      shiny::req(isTRUE(values$reopened), omic != "integration", values$project_dirs[[omic]])
      shiny::div(
        class = "alert alert-info alert-dismissible",
        shiny::tags$button(type = "button", class = "close", `data-dismiss` = "alert", `aria-label` = "Close", "\u00d7"),
        reopenedProjectText(omic, values$project_dirs[[omic]])
      )
    })
    message(sprintf("   Processing omic: %s", omic))

    shinydashboard::tabItem(
      tabName = paste0(omic, "_tab"),
      # G2-04: the module pages of these omics print their own "<Omic> Workflow" heading.
      if (!omic %in% c("lipidomics", "metabolomics", "transcriptomics")) {
        shiny::h2(tools::toTitleCase(omic), " Workflow")
      },
      shiny::h4("Experiment: ", shiny::isolate(values$experiment_label)),
      shiny::br(),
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
            values$project_dirs <- new_project_dirs
            TRUE
          },
          error = function(e) {
            logger::log_error(paste("Failed to set up project directories for new omics:", conditionMessage(e)))
            removeSetupInProgressNotice()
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
        showNotification(sprintf("%s was added to project %s. Open it from the left menu.",
          paste(tools::toTitleCase(added), collapse = " and "), shiny::isolate(values$experiment_label)),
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
