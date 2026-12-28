# UX audit, round two, lane "shell": G2-04 (one page per omic), G1-41 (no second project in a running app), G4-05 (an
# omic added later keeps the open pages), G3-31, G4-06 and G1-35 (the project setup window and a reopened project).

shell2Omics <- c("proteomics", "metabolomics", "transcriptomics", "lipidomics", "integration")

# The app server with the module servers and the project folders doubled; the module UIs are the real ones.
shell2Harness <- function(envir = parent.frame()) {
  seen <- new.env(parent = emptyenv())
  seen$modals <- character()
  seen$notes <- character()
  seen$removed <- character()
  seen$inserted <- character()
  testthat::local_mocked_bindings(
    setup_shiny_logger = function() invisible(NULL),
    setupDirectories = function(base_dir, omic_types, label = NULL, force = FALSE, reuse_existing = FALSE) {
      lapply(stats::setNames(nm = omic_types), function(omic) {
        dir.create(file.path(base_dir, "scripts", omic), recursive = TRUE, showWarnings = FALSE)
        dir.create(file.path(base_dir, "results", omic), recursive = TRUE, showWarnings = FALSE)
        list(source_dir = file.path(base_dir, "scripts", omic), results_dir = file.path(base_dir, "results", omic))
      })
    },
    mod_proteomics_server = function(...) shiny::reactiveValues(),
    mod_metabolomics_server = function(...) shiny::reactiveValues(),
    mod_transcriptomics_server = function(...) shiny::reactiveValues(),
    mod_lipidomics_server = function(...) shiny::reactiveValues(),
    mod_integration_server = function(...) shiny::reactiveValues(),
    showNotification = function(ui, ..., type = "default") {
      seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " "))
      invisible(NULL)
    },
    showModal = function(ui, ...) {
      seen$modals <- c(seen$modals, as.character(ui))
      invisible(NULL)
    },
    removeModal = function(...) invisible(NULL),
    # The server calls the imported removeNotification(), so it is replaced here as well as in shiny.
    removeNotification = function(id, ...) {
      seen$removed <- c(seen$removed, id)
      invisible(NULL)
    },
    .env = envir
  )
  testthat::local_mocked_bindings(
    removeNotification = function(id, ...) {
      seen$removed <- c(seen$removed, id)
      invisible(NULL)
    },
    insertUI = function(selector, where = "beforeEnd", ui, ...) {
      seen$inserted <- c(seen$inserted, as.character(htmltools::renderTags(ui)$html))
      invisible(NULL)
    },
    .package = "shiny", .env = envir
  )
  testthat::local_mocked_bindings(updateTabItems = function(...) invisible(NULL), .package = "shinydashboard", .env = envir)
  testthat::local_mocked_bindings(getVolumes = function(...) function() c(Root = "/"), .package = "shinyFiles", .env = envir)
  seen
}

shell2Start <- function(session, omics, base, label = "first") {
  session$setInputs(selected_omics = omics)
  session$setInputs(start_analysis = 1)
  session$flushReact()
  session$setInputs(experiment_label = label, project_dir = base)
  session$setInputs(confirm_setup = 1)
  session$flushReact()
}

shell2Html <- function(rendered) paste(as.character(rendered$html), collapse = "")
shell2Count <- function(html, pattern) lengths(regmatches(html, gregexpr(pattern, html)))

test_that("G2-04: each omic's page is one tab pane with one heading, inside a tab container", {
  shell2Harness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    shell2Start(session, shell2Omics, base)
    html <- shell2Html(output$dynamic_tabs)
    for (omic in shell2Omics) {
      expect_equal(shell2Count(html, sprintf('id="shiny-tab-%s_tab"', omic)), 1L, info = omic)
    }
    headings <- regmatches(html, gregexpr("(?s)<h2[^>]*>.*?</h2>", html, perl = TRUE))[[1L]]
    headings <- trimws(gsub("[[:space:]]+", " ", gsub("<[^>]*>", "", headings)))
    for (label in c("Proteomics", "Metabolomics", "Transcriptomics", "Lipidomics", "Integration")) {
      # Integration's page has the shell's heading only, as every page has exactly one.
      expect_equal(sum(headings == paste(label, "Workflow")), 1L, info = label)
    }
  }))
  page <- as.character(htmltools::renderTags(app_ui(NULL))$html)
  container <- regmatches(page, regexpr('<div[^>]*id="dynamic_tabs"[^>]*>', page))
  expect_match(container, "tab-content", fixed = TRUE)
})

test_that("G1-41: with a project open, Start Analysis asks, and nothing is set up until the user answers", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  for (omic in shell2Omics) {
    seen$modals <- character()
    withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
      shell2Start(session, omic, base, label = paste0("first_", omic))
      first <- values$project_base_dir
      writeLines("finished", file.path(first, "scripts", omic, "result.tsv"))
      before <- tools::md5sum(list.files(first, recursive = TRUE, full.names = TRUE))
      for (button in c("start_analysis", "use_earlier_project")) {
        seen$modals <- character()
        do.call(session$setInputs, stats::setNames(list(2), button))
        session$flushReact()
        expect_length(seen$modals, 1L)
        expect_no_match(seen$modals, "Experiment Setup", fixed = TRUE, info = omic)
        expect_match(seen$modals, paste0("The project first_", omic, " is open, in ", first), fixed = TRUE)
        expect_match(seen$modals, paste0("Go on with first_", omic), fixed = TRUE)
        expect_match(seen$modals, "Start another project", fixed = TRUE)
        expect_match(seen$modals, "press the export button on the Normalisation tab", fixed = TRUE)
      }
      home <- shell2Html(output$home_project)
      expect_no_match(home, "display: none", fixed = TRUE)
      expect_match(home, "Tick another omic to add it to this project.", fixed = TRUE)
      expect_no_match(home, first, fixed = TRUE)
      where <- shell2Html(output$home_next)
      expect_match(where, paste0("Project first_", omic), fixed = TRUE)
      expect_match(where, first, fixed = TRUE)
      expect_identical(tools::md5sum(list.files(first, recursive = TRUE, full.names = TRUE)), before)
    }))
  }
})

test_that("G1-41: closing the open project removes what it wrote to the global environment, its jobs and owners", {
  envir <- new.env()
  assign("mine", 1, envir = envir)
  at_start <- ls(envir, all.names = TRUE)
  # `project_dirs` can be there from before the session (a page refresh); the rest is written by the analysis.
  for (name in c("project_dirs", "source_dir", "config_list")) assign(name, name, envir = envir)
  closed <- character()
  testthat::local_mocked_bindings(
    closeWorkflowExecutionController = function(owner) closed <<- c(closed, owner),
    closeWorkflowStateOwner = function(manager) closed <<- c(closed, manager)
  )
  log_messages("a line of the first project")
  closeOpenProject(
    list(proteomics = list(state_manager = "owner_a"), lipidomics = list(state_manager = NULL)),
    structure(list(controllers = list(store = "controller_a")), class = "WorkflowExecutionApplication"),
    at_start, envir
  )
  expect_identical(closed, c("controller_a", "owner_a"))
  expect_identical(ls(envir, all.names = TRUE), "mine")
  expect_identical(shiny::isolate(log_messages()), "")
})

test_that("G1-41: after the answer the project is closed and the page is loaded again", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  done <- character()
  testthat::local_mocked_bindings(
    closeOpenProject = function(...) done <<- c(done, "closed"),
    reloadForNewProject = function(session) done <<- c(done, "reloaded")
  )
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    shell2Start(session, "lipidomics", base)
    session$setInputs(start_other_project = 1)
    session$flushReact()
  }))
  expect_identical(done, c("closed", "reloaded"))
})

test_that("G4-05: an omic with nothing imported can be unticked; one with data stays", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  for (omic in shell2Omics) {
    expect_false(omicHasWork(shiny::reactiveValues()), info = omic)
  }
  expect_true(omicHasWork(shiny::reactiveValues(processing_log = list(setup_import = list()))))
  expect_true(omicHasWork(shiny::reactiveValues(tab_status = list(setup_import = "complete"))))
  expect_true(omicHasWork(shiny::reactiveValues(state_manager = list(current_state = "normalised"))))
  expect_true(omicHasWork(shiny::reactiveValues(integration_import = list())))
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    shell2Start(session, c("metabolomics", "lipidomics"), base)
    session$setInputs(selected_omics = "metabolomics")
    session$flushReact()
    expect_identical(values$selected_omics, "metabolomics")
    session$setInputs(selected_omics = c("metabolomics", "lipidomics"))
    session$flushReact()
    expect_setequal(values$selected_omics, c("metabolomics", "lipidomics"))
    expect_length(seen$inserted, 0L)
    values$workflow_state$lipidomics$tab_status <- list(setup_import = "complete")
    session$setInputs(selected_omics = "metabolomics")
    session$flushReact()
    expect_setequal(values$selected_omics, c("metabolomics", "lipidomics"))
    expect_true(any(grepl("holds imported data", seen$notes, fixed = TRUE)))
  }))
})

test_that("G4-05: the folder of an earlier project gives its label and the folder that holds it", {
  base <- withr::local_tempdir()
  dir.create(file.path(base, "study", "results"), recursive = TRUE)
  dir.create(file.path(base, "study", "scripts"))
  expect_identical(earlierProjectParts(paste0('"', file.path(base, "study"), '/"')), list(label = "study", dir = base))
  expect_null(earlierProjectParts(base))
  expect_null(earlierProjectParts(file.path(base, "missing")))
  expect_null(earlierProjectParts(""))
})

test_that("G4-06: a new label must be a folder name; an earlier project with another name still opens", {
  for (bad in c("KO/WT", "a\\b", "a:b", "a*b", "what?", "a|b", "..", "name.")) {
    expect_match(experimentLabelProblem(bad), "names a folder", info = bad)
  }
  for (good in c("study 1", "analysis_20261224", "r\u00e9sum\u00e9", "a-b_(2)")) expect_null(experimentLabelProblem(good))
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    shell2Start(session, "lipidomics", base, label = "KO/WT")
    expect_null(values$project_base_dir)
    expect_match(shell2Html(output$experiment_label_problem), "names a folder", fixed = TRUE)
    expect_identical(list.files(base), character())
    dir.create(file.path(base, "old:name", "scripts", "lipidomics"), recursive = TRUE)
    session$setInputs(experiment_label = "old:name", confirm_setup = 2)
    session$flushReact()
    expect_identical(values$project_base_dir, file.path(base, "old:name"))
  }))
})

test_that("G4-02: a flagged sample says Check", {
  skip_if_not(workflowOwnerCapable())
  object <- metabDeclarationsObject()
  samples <- object@design_matrix$Run
  flags <- omicsSampleQcFlags
  testthat::local_mocked_bindings(omicsSampleQcFlags = function(correlation) {
    out <- flags(correlation)
    out$flagged <- samples[[1L]]
    out$flagged_assays <- stats::setNames(list(names(correlation)[[1L]]), samples[[1L]])
    out
  })
  cell <- omicsSampleQcSummary(metabolomicsDeclarationBinding, object)$table$Flagged
  expect_match(cell[[1L]], "^Check")
  expect_identical(unique(cell[-1L]), "")
})

test_that("G4-05: an omic added later is appended; the pages already open are not drawn again", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    shell2Start(session, "metabolomics", base)
    html <- shell2Html(output$dynamic_tabs)
    session$setInputs(selected_omics = c("metabolomics", "lipidomics"))
    session$flushReact()
    expect_identical(shell2Html(output$dynamic_tabs), html)
    expect_length(seen$inserted, 1L)
    expect_match(seen$inserted, 'id="shiny-tab-lipidomics_tab"', fixed = TRUE)
    expect_true(any(seen$notes == "Lipidomics was added to project first. Open it from the left menu."))
    expect_setequal(values$initialized_omics, c("metabolomics", "lipidomics"))
  }))
})

test_that("G3-31 and G4-06: the folder message stands under the box and goes when it changes; a quoted path; Cancel", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    shell2Start(session, "lipidomics", file.path(base, "missing"))
    expect_match(shell2Html(output$project_dir_problem), "does not exist. Choose an existing folder with Browse",
      fixed = TRUE)
    expect_false(any(grepl("does not exist", seen$notes, fixed = TRUE)))
    session$setInputs(project_dir = base)
    session$flushReact()
    expect_error(output$project_dir_problem, class = "shiny.silent.error")

    dir.create(file.path(base, "first"))
    session$setInputs(project_dir = paste0('"', base, '"'))
    session$setInputs(confirm_setup = 2)
    session$flushReact()
    expect_identical(values$project_base_dir, file.path(base, "first"))
    seen$modals <- character()
    session$setInputs(cancel_reuse = 1)
    session$flushReact()
    expect_match(seen$modals, "Experiment Setup", fixed = TRUE)
    expect_match(seen$modals, 'value="first"', fixed = TRUE)
    # The window for a new project does not ask for an earlier one's folder a second time.
    expect_no_match(seen$modals, "browse_earlier_typed", fixed = TRUE)
  }))
})

test_that("G1-35: a reopened project says what opens and what does not, per omic", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  dir.create(file.path(base, "first"))
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    shell2Start(session, c("proteomics", "transcriptomics"), base)
    session$setInputs(reuse_project = 1)
    session$flushReact()
    invisible(output$dynamic_tabs)
    for (omic in c("proteomics", "transcriptomics")) {
      note <- shell2Html(output[[paste0("reopen_note_", omic)]])
      expect_match(note, "Your earlier steps do not open by themselves.", fixed = TRUE, info = omic)
      expect_match(note, "No exported session was found in this project.", fixed = TRUE)
      expect_no_match(note, "cannot be continued", fixed = TRUE)
    }
  }))
  folder <- withr::local_tempdir()
  for (case in list(c("proteomics", "filtered_session_latest.json", "Differential abundance"),
    c("lipidomics", "lipid_filtered_session_data_latest.rds", "Differential abundance"),
    c("metabolomics", "metab_filtered_session_data_latest.rds", "Differential abundance"))) {
    unlink(list.files(folder, full.names = TRUE))
    file.create(file.path(folder, case[[2L]]))
    Sys.setFileTime(file.path(folder, case[[2L]]), "2026-12-24 12:00:00")
    text <- reopenedProjectText(case[[1L]], list(source_dir = folder, results_dir = folder))
    expect_match(text, "An exported session from 24 December 2026 was found.", fixed = TRUE)
    expect_match(text, paste0("open '", case[[3L]], "' and press 'Load Filtered Session'."), fixed = TRUE)
  }
})

test_that("G5-18 and G4-05: the page has a language, the logo a name, and the tiles say which file they take", {
  ui <- app_ui(NULL)
  expect_identical(attr(ui, "lang"), "en")
  page <- as.character(htmltools::renderTags(ui)$html)
  expect_match(page, 'alt="MultiScholaR"', fixed = TRUE)
  expect_match(page, "you also need the FASTA file of your search", ignore.case = TRUE)
  expect_no_match(page, "DIA-NN or similar tools", fixed = TRUE)
})

test_that("G3-31: folders that were not made are reported, and no analysis is started", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  # As setupDirectories() does when it cannot make a folder: it returns the paths all the same.
  testthat::local_mocked_bindings(setupDirectories = function(base_dir, omic_types, ...) {
    lapply(stats::setNames(nm = omic_types), function(omic) list(results_dir = file.path(base_dir, "results", omic)))
  })
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    shell2Start(session, "lipidomics", base)
    expect_true(any(grepl("The project folders could not be created in ", seen$notes, fixed = TRUE)))
    expect_null(values$project_dirs)
    expect_identical(values$initialized_omics, character())
    # Starting again, as the notice says, takes it away.
    seen$removed <- character()
    session$setInputs(start_analysis = 2)
    expect_true("setup_folders_failed" %in% seen$removed)
  }))
})

test_that("G3-31: folders that were not made for an added omic are reported, and it is not started", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  calls <- new.env(parent = emptyenv())
  calls$n <- 0L
  testthat::local_mocked_bindings(setupDirectories = function(base_dir, omic_types, ...) {
    calls$n <- calls$n + 1L
    lapply(stats::setNames(nm = omic_types), function(omic) {
      folder <- file.path(base_dir, "results", omic)
      if (calls$n == 1L) dir.create(folder, recursive = TRUE, showWarnings = FALSE)
      list(results_dir = folder)
    })
  })
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    shell2Start(session, "metabolomics", base)
    session$setInputs(selected_omics = c("metabolomics", "lipidomics"))
    session$flushReact()
    expect_true(any(grepl("The project folders could not be set up for lipidomics", seen$notes, fixed = TRUE)))
    expect_identical(values$initialized_omics, "metabolomics")
  }))
})

test_that("G4-05: two omics added together are named in the plural; an existing project is not 'to be created'", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  dir.create(file.path(base, "old", "scripts", "metabolomics"), recursive = TRUE)
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(experiment_label = "old", project_dir = base)
    expect_identical(output$project_path_preview, paste("A project is already at:", file.path(base, "old")))
    session$setInputs(experiment_label = "new")
    expect_identical(output$project_path_preview, paste("The project will be created at:", file.path(base, "new")))
    shell2Start(session, "metabolomics", base)
    session$setInputs(selected_omics = c("metabolomics", "lipidomics", "integration"))
    session$flushReact()
    expect_true("Lipidomics and Integration were added to project first. Open them from the left menu." %in% seen$notes)
  }))
})

test_that("Integration > Model: no sentence says a model is kept in the project", {
  texts <- integrationGuiTexts()
  expect_identical(sprintf(texts[["run_count"]], 2L), "Models trained since the import: 2. The latest is shown.")
  expect_identical(sprintf(texts[["result_saved"]], "abc"), "The model file's SHA-256 checksum is abc.")
})

test_that("G4-05: a folder that only holds data is not a project; an omic's scripts folder or two folders are", {
  base <- withr::local_tempdir()
  make <- function(name, ...) {
    for (folder in c(...)) dir.create(file.path(base, name, folder), recursive = TRUE)
    earlierProjectParts(file.path(base, name))
  }
  expect_null(make("data_only", "data"))
  expect_null(make("results_only", "results"))
  expect_identical(make("scripts_omic", "scripts/lipidomics")$label, "scripts_omic")
  expect_identical(make("two_of_three", "results", "results_summary")$label, "two_of_three")
})

test_that("G1-41: the question names the tabs, what can be opened again, and the earlier-project request", {
  asked <- as.character(projectOpenModal("one", "/x/one", integration = TRUE))
  expect_match(asked, "save the results on the Results tab and the record on the Record tab", fixed = TRUE)
  expect_match(asked, "The record contains the model file.", fixed = TRUE)
  expect_match(asked, "Only normalised data that you exported, or a saved DIA peptide checkpoint, can be opened again",
    fixed = TRUE)
  expect_match(asked, "every later step is then run again. A saved design can be reused.", fixed = TRUE)
  expect_no_match(asked, "Tick its omics there", fixed = TRUE)
  expect_match(as.character(projectOpenModal("one", "/x/one", earlier = TRUE)), "Tick its omics there", fixed = TRUE)
})

test_that("G1-41: closing a project puts the GitHub options back, and a new session starts with an empty log", {
  withr::local_options(list(github_org = NULL, github_user_email = "mine@example.org", github_user_name = NULL))
  at_start <- list(github_org = NULL, github_user_email = "mine@example.org", github_user_name = NULL)
  options(github_org = "first-project", github_user_email = "other@example.org", github_user_name = "other")
  envir <- new.env()
  closeOpenProject(list(), NULL, character(), envir, options_at_start = at_start)
  expect_null(getOption("github_org"))
  expect_null(getOption("github_user_name"))
  expect_identical(getOption("github_user_email"), "mine@example.org")
  log_messages("ERROR left by the first project")
  seen <- shell2Harness()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    expect_no_match(paste(shiny::isolate(log_messages()), collapse = " "), "left by the first project", fixed = TRUE)
  }))
})

test_that("G4-06: no creation line for a label that cannot name a folder", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(experiment_label = "a:b", project_dir = base)
    expect_identical(output$project_path_preview, "")
    session$setInputs(experiment_label = "good")
    expect_identical(output$project_path_preview, paste("The project will be created at:", file.path(base, "good")))
  }))
})
