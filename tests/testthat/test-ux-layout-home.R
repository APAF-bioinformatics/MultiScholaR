# The new layout of Home, the setup window and the log box.

homeHarness <- function(envir = parent.frame()) {
  testthat::local_mocked_bindings(
    setup_shiny_logger = function() invisible(NULL),
    setupDirectories = function(base_dir, omic_types, ...) {
      lapply(stats::setNames(nm = omic_types), function(omic) {
        dir.create(file.path(base_dir, "results", omic), recursive = TRUE, showWarnings = FALSE)
        list(source_dir = file.path(base_dir, "scripts", omic), results_dir = file.path(base_dir, "results", omic))
      })
    },
    mod_proteomics_server = function(...) shiny::reactiveValues(),
    mod_lipidomics_server = function(...) shiny::reactiveValues(),
    showNotification = function(...) invisible(NULL),
    showModal = function(...) invisible(NULL),
    removeModal = function(...) invisible(NULL),
    removeNotification = function(...) invisible(NULL),
    .env = envir
  )
  testthat::local_mocked_bindings(removeNotification = function(...) invisible(NULL),
    insertUI = function(...) invisible(NULL), .package = "shiny", .env = envir)
  testthat::local_mocked_bindings(updateTabItems = function(...) invisible(NULL), .package = "shinydashboard", .env = envir)
  testthat::local_mocked_bindings(getVolumes = function(...) function() c(Root = "/"), .package = "shinyFiles", .env = envir)
}

homeText <- function(rendered) paste(as.character(rendered$html), collapse = "")

test_that("Home: the state names the same next step in the line and the bar", {
  none <- homePageState(character(), character())
  expect_identical(none$state, "not_ready")
  expect_match(none$next_step, "choose what you want to analyse", fixed = TRUE)
  ready <- homePageState(c("proteomics", "lipidomics"), character())
  expect_identical(ready$state, "ready")
  expect_identical(ready$status, "Chosen: Proteomics, Lipidomics.")
  expect_match(ready$next_step, "press Start Analysis", fixed = TRUE)
  opened <- c("proteomics", "lipidomics", "integration")
  open <- homePageState(opened, opened)
  expect_identical(c(open$state, open$word), c("done", "Project open"))
  expect_identical(open$next_step, "Next: open Proteomics, Lipidomics or Integration in the menu on the left.")
  # only what the menu lists, which is what is ticked
  expect_identical(homePageState("proteomics", opened)$next_step, "Next: open Proteomics in the menu on the left.")
  expect_identical(homePageState(character(), opened, reopened = TRUE)$next_step,
    "Next: tick an omic to add it to this project.")
  expect_match(homePageState("proteomics", "proteomics", reopened = TRUE)$next_step,
    "Your earlier steps do not open by themselves", fixed = TRUE)
  refused <- homePageState("proteomics", character(), problem = list(status = "Not made.", next_step = "Next: x."))
  expect_identical(c(refused$state, refused$status, refused$next_step), c("refused", "Not made.", "Next: x."))
})

test_that("Home: one of each button, each with its reason beside it, the overview closable", {
  page <- as.character(htmltools::renderTags(app_ui(NULL))$html)
  for (id in c("start_analysis", "use_earlier_project")) {
    expect_length(regmatches(page, gregexpr(sprintf('id="%s"', id), page, fixed = TRUE))[[1L]], 1L)
    expect_match(page, sprintf('data-omic-why="%s"', id), fixed = TRUE)
  }
  expect_match(page, "btn-start-analysis", fixed = TRUE)
  expect_match(page, "btn-use-earlier-project", fixed = TRUE)
  expect_match(page, '<details id="home-overview" open>', fixed = TRUE)
  # the style is not escaped, or the browser drops the rule and the heading loses its triangle
  expect_match(page, "#home-overview > summary { display: list-item", fixed = TRUE)
})

test_that("Home: both buttons say why they are off until a tile is chosen; a project changes the state", {
  homeHarness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$flushReact()
    expect_identical(output$start_analysis_why, "Start Analysis is off. Choose at least one omic first.")
    expect_identical(output$use_earlier_project_why,
      "Use the folder of an earlier project is off. Choose the omics of that project first.")
    expect_match(homeText(output$home_status), "Not ready", fixed = TRUE)
    session$setInputs(selected_omics = "lipidomics")
    expect_identical(output$start_analysis_why, "")
    expect_identical(output$use_earlier_project_why, "")
    expect_match(homeText(output$home_status), "Chosen: Lipidomics.", fixed = TRUE)
    expect_no_match(homeText(output$home_next), "Experiment:", fixed = TRUE)
    session$setInputs(start_analysis = 1)
    # no "will be created" for a folder that Continue refuses; it returns with a folder that is there
    session$setInputs(experiment_label = "first", project_dir = file.path(base, "nowhere"))
    session$setInputs(confirm_setup = 1)
    expect_match(homeText(output$project_dir_problem), "does not exist", fixed = TRUE)
    expect_identical(output$project_path_preview, "")
    session$setInputs(project_dir = base)
    expect_identical(output$project_path_preview, paste("The project will be created at:", file.path(base, "first")))
    session$setInputs(confirm_setup = 2)
    session$flushReact()
    expect_match(homeText(output$home_status), "Project open", fixed = TRUE)
    # the folder is named once, on the line that names the project
    expect_match(homeText(output$home_project), "Tick another omic", fixed = TRUE)
    expect_no_match(homeText(output$home_project), base, fixed = TRUE)
    frame <- homeText(output$home_next)
    expect_match(frame, "Project first", fixed = TRUE)
    expect_match(frame, file.path(base, "first"), fixed = TRUE)
    expect_match(frame, "Next: open Lipidomics in the menu on the left.", fixed = TRUE)
  }))
})

test_that("Home: folders that were not made stay in the bar until the next try", {
  homeHarness()
  testthat::local_mocked_bindings(setupDirectories = function(base_dir, omic_types, ...) {
    lapply(stats::setNames(nm = omic_types), function(omic) list(results_dir = file.path(base_dir, "none", omic)))
  })
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(selected_omics = "lipidomics")
    session$setInputs(start_analysis = 1)
    session$setInputs(experiment_label = "first", project_dir = base)
    session$setInputs(confirm_setup = 1)
    session$flushReact()
    expect_match(homeText(output$home_status), "Not done", fixed = TRUE)
    expect_match(homeText(output$home_status), "could not be created", fixed = TRUE)
    session$setInputs(start_analysis = 2)
    expect_match(homeText(output$home_status), "Ready", fixed = TRUE)
  }))
})

test_that("The setup window asks each thing once", {
  withr::local_options(list(multischolar.test_mode = TRUE))
  new <- as.character(setupModalUi("lab", "/tmp"))
  expect_no_match(new, "browse_earlier_typed", fixed = TRUE)
  expect_match(new, "Choose the folder for the project", fixed = TRUE)
  expect_no_match(new, "Project Output Directory", fixed = TRUE)
  expect_no_match(new, "shinyjs-hide", fixed = TRUE)
  earlier <- as.character(setupModalUi("", "/tmp", earlier = TRUE, earlier_path = "/a/b"))
  expect_match(earlier, "browse_earlier_typed", fixed = TRUE)
  expect_match(earlier, 'value="/a/b"', fixed = TRUE)
  # The boxes that are filled from the earlier folder are there, not shown.
  expect_match(earlier, "shinyjs-hide", fixed = TRUE)
  expect_match(earlier, 'id="experiment_label"', fixed = TRUE)
  expect_match(earlier, 'id="project_dir"', fixed = TRUE)
  expect_no_match(earlier, "new_folder_help", fixed = TRUE)
})

test_that("An empty log says so", {
  homeHarness()
  testthat::local_mocked_bindings(log_messages = function(value) if (missing(value)) "" else invisible(NULL))
  testServer(app_server, {
    expect_identical(output$log_terminal_content, "No activity yet.")
  })
})

test_that("Home: the overview's steps are those of each omic's tabs", {
  expect_identical(homeOverviewSteps(), c(
    paste("Proteomics: Import, Design, Quality control, Normalisation, Differential abundance, Enrichment (optional),",
      "Summary and report."),
    "Lipidomics and Metabolomics: Import, Design, Quality control, Normalisation, Differential abundance, Summary and report.",
    "Transcriptomics: Import, Design, Quality control, Normalisation, Differential expression, Summary and report."))
})

test_that("The earlier-project window says what is missing when Continue is pressed", {
  homeHarness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(selected_omics = "lipidomics")
    session$setInputs(use_earlier_project = 1)
    session$setInputs(browse_earlier_typed = "", experiment_label = "", project_dir = base)
    session$setInputs(confirm_setup = 1)
    expect_match(homeText(output$earlier_project_problem), "type or choose the folder", fixed = TRUE)
    session$setInputs(browse_earlier_typed = base)
    session$setInputs(confirm_setup = 2)
    expect_match(homeText(output$earlier_project_problem), "holds no MultiScholaR project", fixed = TRUE)
    expect_null(values$project_base_dir)
  }))
})

homeProjectFolder <- function(base, name) {
  dir.create(file.path(base, name, "results"), recursive = TRUE)
  dir.create(file.path(base, name, "scripts", "lipidomics"), recursive = TRUE)
  file.path(base, name)
}

test_that("A reopened project: no text promises a question before files are replaced", {
  base <- withr::local_tempdir()
  project <- homeProjectFolder(base, "old")
  texts <- c(overwriteChoiceText("lipidomics"),
    reopenedProjectText("lipidomics", list(source_dir = file.path(project, "scripts", "lipidomics"),
      results_dir = file.path(project, "results", "lipidomics"))))
  for (text in texts) {
    expect_no_match(text, "you are asked", fixed = TRUE)
    expect_match(text, "Copy the project folder first to keep them.", fixed = TRUE)
  }
})

test_that("The earlier-project window opens the folder in its box, also when Continue is pressed at once", {
  homeHarness()
  base <- withr::local_tempdir()
  homeProjectFolder(base, "alpha")
  beta <- homeProjectFolder(base, "beta")
  empty <- file.path(base, "empty")
  dir.create(empty)
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(selected_omics = "lipidomics")
    session$setInputs(use_earlier_project = 1)
    # the hidden boxes still hold the folder typed before
    session$setInputs(experiment_label = "alpha", project_dir = base)
    session$setInputs(browse_earlier_typed = empty, confirm_setup = 1)
    expect_match(homeText(output$earlier_project_problem), "holds no MultiScholaR project", fixed = TRUE)
    expect_null(values$project_base_dir)
    session$setInputs(experiment_label = "alpha", project_dir = base)
    session$setInputs(browse_earlier_typed = beta, confirm_setup = 2)
    expect_identical(basename(values$project_base_dir), "beta")
  }))
})

test_that("The setup window says what is missing, and calls a folder that is no project a folder", {
  homeHarness()
  seen <- new.env()
  testthat::local_mocked_bindings(showModal = function(ui, ...) {
    seen$modal <- as.character(ui)
    invisible(NULL)
  })
  base <- withr::local_tempdir()
  dir.create(file.path(base, "photos"))
  homeProjectFolder(base, "old")
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(selected_omics = "lipidomics")
    session$setInputs(start_analysis = 1)
    session$setInputs(experiment_label = "  ", project_dir = "", confirm_setup = 1)
    expect_match(homeText(output$experiment_label_problem), "type a name for the experiment", fixed = TRUE)
    expect_match(homeText(output$project_dir_problem), "type or choose the folder", fixed = TRUE)
    session$setInputs(experiment_label = "photos", project_dir = base)
    expect_identical(output$project_path_preview,
      paste("A folder with this name already exists:", file.path(base, "photos")))
    session$setInputs(confirm_setup = 2)
    expect_match(seen$modal, "Folder Already Exists", fixed = TRUE)
    expect_match(seen$modal, "A folder named 'photos' already exists", fixed = TRUE)
    session$setInputs(experiment_label = "old", confirm_setup = 3)
    expect_match(seen$modal, "A project named 'old' already exists", fixed = TRUE)
  }))
})

test_that("A reopened project: the note about earlier steps goes once this window holds the project's data", {
  homeHarness()
  base <- withr::local_tempdir()
  project <- homeProjectFolder(base, "old")
  writeLines("{}", file.path(project, "scripts", "lipidomics", "lipid_filtered_session_data_latest.json"))
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(selected_omics = "lipidomics")
    session$setInputs(use_earlier_project = 1)
    session$setInputs(browse_earlier_typed = project, experiment_label = "", project_dir = base, confirm_setup = 1)
    session$setInputs(reuse_project = 1)
    expect_match(homeText(output$reopen_note_lipidomics), "press 'Load Filtered Session'", fixed = TRUE)
    # a session load, a new import and then a design save all leave the import step complete
    values$workflow_state$lipidomics$tab_status <- list(setup_import = "complete")
    session$flushReact()
    note <- tryCatch(homeText(output$reopen_note_lipidomics), shiny.silent.error = function(e) "")
    expect_no_match(note, "Load Filtered Session", fixed = TRUE)
  }))
})

test_that("A reopened project without an exported session: the copy-first advice stays on Design until it is saved", {
  homeHarness()
  base <- withr::local_tempdir()
  project <- homeProjectFolder(base, "old")
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(selected_omics = "lipidomics")
    session$setInputs(use_earlier_project = 1)
    session$setInputs(browse_earlier_typed = project, experiment_label = "", project_dir = base, confirm_setup = 1)
    session$setInputs(reuse_project = 1)
    expect_match(homeText(output$reopen_note_lipidomics), "Copy the project folder first", fixed = TRUE)
    note <- function() tryCatch(homeText(output$reopen_note_lipidomics), shiny.silent.error = function(e) "")
    values$workflow_state$lipidomics$tab_status <- list(setup_import = "complete", design_matrix = "pending")
    session$flushReact()
    expect_match(note(), "copy the project folder", fixed = TRUE)
    expect_match(note(), "check the formula on the Differential abundance tab", fixed = TRUE)
    expect_match(note(), "lipidomics_workflow-lipidomics_tabs", fixed = TRUE)
    expect_no_match(note(), "Your earlier steps", fixed = TRUE)
    values$workflow_state$lipidomics$tab_status <- list(setup_import = "complete", design_matrix = "complete")
    session$flushReact()
    expect_no_match(note(), "copy the project folder", fixed = TRUE)
  }))
})

test_that("A reopened project: the note goes once a design or new data is imported, and not before", {
  homeHarness()
  base <- withr::local_tempdir()
  project <- homeProjectFolder(base, "old")
  # a design saved by the earlier work is in the folder and not yet imported
  writeLines("Run\tgroup", file.path(project, "scripts", "lipidomics", "design_matrix.tab"))
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(selected_omics = "lipidomics")
    session$setInputs(use_earlier_project = 1)
    session$setInputs(browse_earlier_typed = project, experiment_label = "", project_dir = base, confirm_setup = 1)
    session$setInputs(reuse_project = 1)
    note <- function() tryCatch(homeText(output$reopen_note_lipidomics), shiny.silent.error = function(e) "")
    expect_match(note(), "Your earlier steps do not open by themselves.", fixed = TRUE)
    # a design import that fails or is cancelled leaves the statuses as they were
    values$workflow_state$lipidomics$tab_status <- list(setup_import = "pending", design_matrix = "pending")
    session$flushReact()
    expect_match(note(), "Your earlier steps do not open by themselves.", fixed = TRUE)
    # 'Import Existing Design' restores data and design; the import step itself stays pending
    values$workflow_state$lipidomics$tab_status <- list(setup_import = "pending", design_matrix = "complete")
    session$flushReact()
    expect_no_match(note(), "Your earlier steps", fixed = TRUE)
    expect_no_match(note(), "copy the project folder", fixed = TRUE)
    # a raw import
    values$workflow_state$lipidomics$tab_status <- list(setup_import = "complete", design_matrix = "pending")
    session$flushReact()
    expect_no_match(note(), "Your earlier steps", fixed = TRUE)
  }))
})
