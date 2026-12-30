library(testthat)

# P-3 in the real app: Excel workbooks are chosen, imported and, for lipidomics, analysed to an exported session, which
# is loaded again; the project is then opened again and its analysis record is written. Made-up data only.

.xl3_book <- function(table, name) {
  dir <- file.path(tempdir(), paste0("xl3-", Sys.getpid()))
  dir.create(dir, showWarnings = FALSE)
  path <- file.path(dir, name)
  openxlsx::write.xlsx(list(Peaks = table, Notes = data.frame(note = "made-up data")), path)
  path
}

.xl3_note <- "Sheet 'Peaks' was read: the first sheet with data of the 2 sheets"

test_that("lipidomics: a workbook is analysed; its name stays in the project, the session and the record", {
  skip_if_no_e2e_browser()
  family <- .uxe_family("lipidomics")
  seed <- family$seed
  table <- utils::read.delim(seed, check.names = FALSE, sep = if (grepl("[.]csv$", seed)) "," else "\t")
  book <- .xl3_book(table, "lipid_table.xlsx")
  app <- .uxe_window("lipidomics", "XLSX-lipid")
  driver <- app$driver
  steps <- environment(family$analyse)
  original <- steps$import
  card <- ""
  steps$import <- function(app, file = NULL) {
    app$tab("import")
    lane <- read_e2e_manifest()[["lipid_canonical"]]
    upload <- e2e_upload_lane_inputs
    environment(upload) <- list2env(list(e2e_lane_seed_path = function(lane) book), parent = environment(upload))
    upload(app$driver, lane)
    Sys.sleep(5)
    e2e_wait_for_idle(app$driver, timeout = 180000L)
    card <<- app$text(app$input("import", "validation_summary"))
    e2e_click_process_import(app$driver, "lipidomics")
    e2e_answer_start_again(app$driver)
    e2e_wait_for_step_status(app$driver, "lipidomics", "setup_import", "complete", timeout = 180000L)
  }
  sources <- NULL
  e2e_with_failure_artifacts(driver, "xlsx-lipidomics", {
    family$analyse(app)
    message("---- card: ", card)
    expect_match(card, "Validation Passed", fixed = TRUE)
    expect_match(card, .xl3_note, fixed = TRUE)
    sources <- list.files(file.path(app$source_dir, "import_sources"))
    message("---- import_sources: ", paste(sources, collapse = " "))
    # The lane has a second assay, a text file: the workbook and the text file are imported together.
    sources <- grep("^assay1_", sources, value = TRUE)
    expect_length(sources, 1L)
    expect_match(sources, "[.]xlsx$")
    .uxe_wait_for_file(file.path(app$source_dir, "filtered_session_latest.json"))
    Sys.sleep(8)
    e2e_wait_for_idle(driver, timeout = 600000L)
    session <- file.path(app$root, "xlsx_session.msdia.tar")
    expect_true(file.copy(list.files(app$source_dir, "[.]msdia[.]tar$", full.names = TRUE)[[1L]], session))
  })
  e2e_stop_driver(driver)

  # A new window opens the same project and loads the exported session.
  second <- e2e_new_app_driver(case_id = "XLSX-lipid-2", launch_surface = "run_app", timeout = 60000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(second))
  app$driver <- second
  assign("driver", second, environment(app$tab))
  e2e_wait_for_selector(second, "tile-lipidomics", timeout = 60000L)
  e2e_select_omics(second, "lipidomics", timeout = 60000L)
  e2e_complete_project_setup(second, "XLSX-lipid", app$root, timeout = 60000L)
  e2e_click_testid(second, "btn-reuse-project", timeout = 60000L)
  Sys.sleep(6)
  e2e_wait_for_idle(second, timeout = 600000L)
  e2e_with_failure_artifacts(second, "xlsx-lipidomics-reopened", {
    said <- app$load(file.path(app$root, "xlsx_session.msdia.tar"))
    expect_no_match(said, "rror")
    expect_no_match(said, "nothing to load", fixed = TRUE)
  })
  e2e_stop_driver(second)
  Sys.sleep(5)
  project <- dirname(dirname(app$source_dir))
  stores <- list.files(project, "^store[.]json$", recursive = TRUE, all.files = TRUE, full.names = TRUE)
  # The export's staging copy (.workflow-export) is not a store a project is opened from.
  stores <- stores[basename(dirname(stores)) == ".workflow-entities" & !grepl("/.workflow-export/", stores, fixed = TRUE)]
  message("---- stores: ", paste(sub(project, "", stores, fixed = TRUE), collapse = " | "))
  expect_gte(length(stores), 1L)
  recorded <- 0L
  for (i in seq_along(stores)) {
    identity <- readSavedStoreIdentity(stores[[i]])
    manager <- newWorkflowStateOwner(newWorkflowEntityStore(dirname(dirname(stores[[i]])), identity$project_id,
      identity$workflow_id), reopen = TRUE)
    json <- file.path(app$root, sprintf("analysis_record_%d.json", i))
    writeWorkflowAnalysisRecord(manager, json)
    closeWorkflowStateOwner(manager)
    inputs <- jsonlite::read_json(json, simplifyVector = FALSE)$inputs
    named <- vapply(inputs, function(input) paste(input$role, input$basename %||% ""), "")
    message("---- store ", i, " record inputs: ", paste(named, collapse = " | "))
    if (!length(grep("^lipid_assay_", named))) next
    recorded <- recorded + 1L
    expect_true(paste("lipid_assay_1", sources) %in% named)
    html <- renderWorkflowAnalysisRecord(json, file.path(app$root, paste0("record_", i)), "html")
    expect_true(any(grepl(sources, readLines(html, warn = FALSE), fixed = TRUE)))
  }
  expect_gte(recorded, 1L)
})

test_that("metabolomics and RNA: a workbook is chosen and imported", {
  skip_if_no_e2e_browser()
  samples <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")
  values <- lapply(stats::setNames(seq_along(samples), samples), function(i) seq_len(30) * 100 + i)
  tables <- list(
    metabolomics = data.frame(`Alignment ID` = seq_len(30), Name = paste("Metabolite", seq_len(30)), values,
      check.names = FALSE),
    transcriptomics = data.frame(GeneID = sprintf("ENSG%05d", seq_len(30)), GeneName = paste0("GENE", seq_len(30)),
      values, check.names = FALSE))
  for (omic in names(tables)) {
    prefix <- c(metabolomics = "metab", transcriptomics = "trx")[[omic]]
    book <- .xl3_book(tables[[omic]], paste0(prefix, "_table.xlsx"))
    app <- .uxe_window(omic, paste0("XLSX-", prefix))
    e2e_with_failure_artifacts(app$driver, paste0("xlsx-", omic), {
      app$tab("import")
      e2e_upload_file(app$driver, app$input("import", "assay1_file_std"), book)
      Sys.sleep(5)
      e2e_wait_for_idle(app$driver, timeout = 300000L)
      card <- app$text(app$input("import", "validation_summary"))
      message("---- ", omic, " card: ", card)
      expect_match(card, "Validation Passed", fixed = TRUE)
      expect_match(card, .xl3_note, fixed = TRUE)
      e2e_click_testid(app$driver, paste0(prefix, "-import-process"), timeout = 300000L)
      e2e_answer_start_again(app$driver)
      e2e_wait_for_step_status(app$driver, omic, "setup_import", "complete", timeout = 300000L)
      expect_match(list.files(file.path(app$source_dir, "import_sources")), "^assay1_.*[.]xlsx$")
    })
    e2e_stop_driver(app$driver)
  }
})
