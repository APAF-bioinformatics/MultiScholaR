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

test_that("G1-41: with a project open, no second project can be set up, for every omic", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  for (omic in shell2Omics) {
    seen$modals <- character()
    withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
      shell2Start(session, omic, base, label = paste0("first_", omic))
      first <- values$project_base_dir
      writeLines("finished", file.path(first, "scripts", omic, "result.tsv"))
      before <- tools::md5sum(list.files(first, recursive = TRUE, full.names = TRUE))
      seen$modals <- character()
      session$setInputs(start_analysis = 2)
      session$flushReact()
      expect_length(seen$modals, 1L)
      expect_no_match(seen$modals, "Experiment Setup", fixed = TRUE, info = omic)
      expect_match(seen$modals, paste("still working on the project", paste0("first_", omic)), fixed = TRUE)
      expect_match(seen$modals, "close MultiScholaR and start it again", fixed = TRUE)
      home <- shell2Html(output$home_project)
      expect_match(home, "#start_analysis { display: none; }", fixed = TRUE)
      expect_match(home, paste0("Open project: first_", omic, ", in ", first), fixed = TRUE)
      expect_identical(tools::md5sum(list.files(first, recursive = TRUE, full.names = TRUE)), before)
    }))
    expect_identical(list.files(base), paste0("first_", shell2Omics[seq_len(match(omic, shell2Omics))]) |> sort())
  }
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

test_that("G3-31 and G4-06: the folder message goes when the box changes; a quoted path works; Cancel goes back", {
  seen <- shell2Harness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    shell2Start(session, "lipidomics", file.path(base, "missing"))
    expect_true(any(grepl("does not exist. Choose an existing folder with Browse", seen$notes, fixed = TRUE)))
    expect_length(seen$removed, 0L)
    session$setInputs(project_dir = base)
    session$flushReact()
    expect_identical(seen$removed, "setup_folder_problem")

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
    expect_match(seen$modals, "choose Use Existing Project", fixed = TRUE)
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
  for (case in list(c("proteomics", "filtered_session_latest.json", "Differential Expression"),
    c("lipidomics", "lipid_filtered_session_data_latest.rds", "Differential Analysis"),
    c("metabolomics", "metab_filtered_session_data_latest.rds", "Differential Analysis"))) {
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
