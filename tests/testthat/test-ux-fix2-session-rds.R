library(testthat)

# VAL-1254, re-audit of the `.rds` route (lipidomics and metabolomics): the load writes the files the report reads (R2),
# keeps the run's unwanted-variation removal and settings (R5), accepts the project's own renamed file and says only what
# is known elsewhere (R3), asks only about later files (R1), sets aside a later import's tables (R4), checks a file before
# moving anything (L1), keeps the open analysis when the new one cannot be attached (L2) and says plainly that a file
# could not be written (L3).

local({
  for (file in c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R", "test-ux-fix2-session-h2.R")) {
    for (e in parse(testthat::test_path(file))) {
      if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
    }
  }
})

rdsDeclaredObject <- function(case) {
  object <- case$object
  assays <- names(methods::slot(object, case$slot))
  object@args$ruvFactorsDeclaration <- list(ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_seed = 1L,
    k = stats::setNames(rep(list(1L), length(assays)), assays), tested_matrix = "uncorrected",
    ruv_replicate_structure = "group", ruv_grouping_variable = "group")
  object@args$ruv_factors <- stats::setNames(lapply(assays, function(assay) list(status = "ok", control_count = 3L)), assays)
  object
}

rdsFile <- function(case, root, edit = identity, object = case$object, label = "Owner test") {
  value <- omicsSessionLegacyList(case, object = object)
  value$experiment_label <- label
  file <- file.path(root, paste0(case$prefix, "_session.rds"))
  saveRDS(edit(value), file)
  file
}

# A project that already holds an analysis, its own `.rds` in its session folder.
rdsOwn <- function(case, root) {
  paths <- h2Project(case, file.path(root, "own"))
  h2Export(case, paths)
  paths
}

# What the Normalization tab exports after the load, its controls showing the page's defaults.
rdsExported <- function(case, loaded) {
  config <- omicGuiConfig(case$omic)
  normData <- shiny::reactiveValues(itsd_selections = list())
  shiny::isolate(restoreOmicsNormTabState(loaded$workflow, normData, config))
  input <- list(norm_method = "cyclicloess", apply_itsd = TRUE, itsd_aggregation = "median", ruv_mode = "skip",
    ruv_grouping_variable = "default", min_pearson_correlation_threshold = 0.5)
  shiny::isolate(collectWorkflowOmicsNormSession(config$binding$binding, loaded$workflow, normData, input, "Owner test",
    config$norm$export))
}

# Second re-audit (N2-N4 and the low findings).
for (omic in c("lipidomics", "metabolomics")) {
  case <- omicsSessionCase(omic)

  test_that(sprintf("R3, %s: the project's own file, chosen with the file box (a copy elsewhere), is its own", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- rdsOwn(case, root)
    upload <- file.path(withr::local_tempdir(), "0.rds")
    file.copy(file.path(paths$source_dir, paste0(case$prefix, "_filtered_session_data_latest.rds")), upload)
    loaded <- h2Load(case, paths, upload)
    expect_true(loaded$result$status %in% c("confirm", "success"), info = loaded$notes)
  })

  test_that(sprintf("N2, %s: what an .rds recorded survives the loaded tab's own archive", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    file <- rdsFile(case, root, edit = function(value) {
      value$itsd_selections <- stats::setNames(list(c(1L, 2L)), value$assay_names[[1L]])
      value
    })
    loaded <- h2Load(case, paths, file)
    config <- omicGuiConfig(case$omic)
    normData <- shiny::reactiveValues(itsd_selections = list())
    shiny::isolate(restoreOmicsNormTabState(loaded$workflow, normData, config))
    kept <- shiny::isolate(trxSessionNormTab(normData))
    expect_identical(kept$rds_record$itsd_selections, shiny::isolate(normData$rds_record$itsd_selections))
    expect_false(is.null(kept$rds_record$itsd_selections))
  })

  test_that(sprintf("N3, %s: a design file that cannot be written leaves the project and the open analysis as they were", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    dir.create(file.path(paths$source_dir, "design_matrix.tab"))
    workflow <- omicsSessionWorkflow(case, paths$source_dir, omicsOwnerSession(), commit = FALSE)
    before <- workflow$state_manager
    loaded <- h2Load(case, paths, rdsFile(case, root), replace = TRUE, workflow = workflow)
    expect_identical(loaded$result$status, "error", info = loaded$notes)
    expect_identical(loaded$workflow$state_manager, before)
    expect_false(file.exists(file.path(paths$source_dir, "contrast_strings.tab")))
  })

  test_that(sprintf("N4, %s: a renamed project where nothing moves is asked about its name only", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- rdsOwn(case, root)
    testthat::local_mocked_bindings(omicsRdsReplacedFiles = function(...) character(),
      omicsSameDesignFile = function(...) TRUE)
    asked <- h2Load(case, paths, file.path(paths$source_dir, paste0(case$prefix, "_filtered_session_data_latest.rds")),
      open_project = "Renamed")
    expect_identical(asked$result$status, "confirm", info = asked$notes)
    expect_match(asked$result$message, "this project is 'Renamed'", fixed = TRUE)
    expect_no_match(asked$result$message, "Loading it moves", fixed = TRUE)
  })

  test_that(sprintf("%s: the study parameters of a loaded .rds say none, and nothing about an unrecorded RUV", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    written <- function(inputs) {
      createWorkflowArgsFromConfig(workflow_name = "rds", source_dir_path = root, final_s4_object = case$object,
        workflow_data = list(session_norm_tab = list(ruv_inputs = inputs)), omic_type = omic)
      readLines(file.path(root, "study_parameters.txt"))
    }
    lines <- written(list(from_rds = TRUE, ruv_mode_recorded = "not recorded", norm_method = "none"))
    expect_true("* Method: none" %in% lines)
    expect_false("RUV-III Batch Correction:" %in% lines)
    lines <- written(list(from_rds = TRUE, ruv_mode_recorded = "not recorded"))
    expect_true("* Method: not recorded" %in% lines)
  })
}

for (omic in c("lipidomics", "metabolomics")) {
  case <- omicsSessionCase(omic)
  latest <- paste0(case$prefix, "_filtered_session_data_latest.rds")

  test_that(sprintf("R2, %s: an .rds load writes the design and contrasts the report reads", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    loaded <- h2Load(case, paths, rdsFile(case, root))
    expect_identical(loaded$result$status, "success", info = loaded$notes)
    design <- file.path(paths$source_dir, "design_matrix.tab")
    contrasts <- file.path(paths$source_dir, "contrast_strings.tab")
    expect_true(file.exists(design) && file.exists(contrasts))
    if (file.exists(design)) expect_identical(nrow(utils::read.delim(design)), nrow(case$object@design_matrix))
    if (file.exists(contrasts)) expect_identical(readLines(contrasts), "groupB-groupA")
    # Another analysis's older files are asked about and set aside.
    writeLines("group_old", contrasts)
    Sys.setFileTime(contrasts, as.POSIXct("2026-10-01", tz = "UTC"))
    # The project now holds an analysis, so the file it takes is one in its own session folder.
    again <- h2Load(case, paths, rdsFile(case, paths$source_dir), workflow = loaded$workflow)
    expect_identical(again$result$status, "confirm", info = again$notes)
    again <- h2Load(case, paths, rdsFile(case, paths$source_dir), replace = TRUE, workflow = loaded$workflow)
    expect_identical(again$result$status, "success", info = again$notes)
    expect_identical(readLines(contrasts), "groupB-groupA")
    expect_true(any(grepl("contrast_strings.tab", list.files(paths$source_dir, recursive = TRUE), fixed = TRUE) &
      grepl("replaced_by_session_load", list.files(paths$source_dir, recursive = TRUE))))
  })

  test_that(sprintf("R5, %s: after an .rds load the export and the record keep the run's RUV and settings", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    file <- rdsFile(case, root, object = rdsDeclaredObject(case), edit = function(value) {
      value$ruv_mode <- "groups_all_features"
      value$itsd_applied <- TRUE
      value$itsd_aggregation <- "mean"
      value$itsd_selections <- stats::setNames(list(c(1L, 2L)), value$assay_names[[1L]])
      value
    })
    loaded <- h2Load(case, paths, file)
    expect_identical(loaded$result$status, "success", info = loaded$notes)
    session <- rdsExported(case, loaded)
    expect_identical(session$ruv_mode, "groups_all_features")
    expect_identical(session$log_offset, 1)
    expect_identical(session$normalization_method, "quantile")
    expect_true(session$itsd_applied)
    expect_identical(session$itsd_aggregation, "mean")
    expect_identical(session$itsd_selections, stats::setNames(list(c(1L, 2L)), session$assay_names[[1L]]))
    expect_identical(session$ruv_design_applied[[session$assay_names[[1L]]]]$k, 1L)
    expect_false(grepl("skipped or not applied", omicsRuvSessionSummaryLines(session), fixed = TRUE))
    record <- buildWorkflowAnalysisRecord(loaded$workflow$state_manager)
    summary <- workflowRuvDesignSummary(record)
    expect_false(is.null(summary))
    expect_true(any(vapply(record$steps, function(step) isTRUE(step$outcomes$ruv_applied), logical(1))))
  })

  test_that(sprintf("R5, %s: what an older file does not hold is exported as not recorded", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    file <- rdsFile(case, root, edit = function(value) {
      value[c("normalization_method", "ruv_mode", "log_offset", "itsd_applied", "itsd_aggregation",
        "correlation_threshold", "ruv_grouping_variable")] <- NULL
      value
    })
    loaded <- h2Load(case, paths, file)
    expect_identical(loaded$result$status, "success", info = loaded$notes)
    session <- rdsExported(case, loaded)
    for (name in c("normalization_method", "ruv_mode", "log_offset", "itsd_applied", "itsd_aggregation",
      "correlation_threshold", "ruv_grouping_variable")) {
      expect_identical(session[[name]], "not recorded", info = name)
    }
    expect_identical(omicsItsdSummaryText(session), "not recorded")
    expect_null(workflowRuvDesignSummary(buildWorkflowAnalysisRecord(loaded$workflow$state_manager)))
  })

  test_that(sprintf("R3, %s: the project's own renamed file is accepted with the question; elsewhere it says what is known",
    omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- rdsOwn(case, root)
    inside <- file.path(paths$source_dir, latest)
    asked <- h2Load(case, paths, inside, open_project = "Renamed")
    expect_identical(asked$result$status, "confirm", info = asked$notes)
    expect_match(asked$result$message, "records the project name 'Owner test'; this project is 'Renamed'", fixed = TRUE)
    loaded <- h2Load(case, paths, inside, replace = TRUE, open_project = "Renamed")
    expect_identical(loaded$result$status, "success", info = loaded$notes)
    outside <- rdsFile(case, root)
    before <- h2Tree(paths)
    refused <- h2Load(case, paths, outside, replace = TRUE)
    expect_identical(refused$result$status, "error")
    expect_match(refused$notes, "This file records project 'Owner test'. MultiScholaR cannot tell whether it is this analysis",
      fixed = TRUE)
    expect_match(refused$notes, "Start another project", fixed = TRUE)
    expect_identical(h2Tree(paths), before)
  })

  test_that(sprintf("R1 and R4, %s: only later figures and tables are asked about and set aside", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- rdsOwn(case, root)
    inside <- file.path(paths$source_dir, latest)
    older <- file.path(paths$publication_graphs_dir, "filtering_qc", "old.png")
    dir.create(dirname(older), recursive = TRUE, showWarnings = FALSE)
    writeLines("this analysis", older)
    Sys.setFileTime(older, as.POSIXct("2026-01-01", tz = "UTC"))
    loaded <- h2Load(case, paths, inside)
    expect_identical(loaded$result$status, "success", info = loaded$result$message)
    expect_true(file.exists(older))
    later <- file.path(paths$source_dir, c("data_cln_second.tab", "assay_manifest.txt", "lipidomics_import_summary.tsv"))
    for (file in later) {
      writeLines("a second import", file)
      Sys.setFileTime(file, Sys.time() + 3600)
    }
    asked <- h2Load(case, paths, inside)
    expect_identical(asked$result$status, "confirm", info = asked$notes)
    loaded <- h2Load(case, paths, inside, replace = TRUE)
    expect_identical(loaded$result$status, "success", info = loaded$notes)
    expect_false(any(file.exists(later)))
    expect_true(file.exists(older))
  })

  test_that(sprintf("L1 and L6, %s: a file with bad contrasts, another table as design or another object moves nothing",
    omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- rdsOwn(case, root)
    h2Figures(paths)
    edits <- list(contrasts = function(value) { value$contrasts_tbl <- data.frame(x = 7); value },
      design = function(value) { value$design_matrix <- mtcars; value },
      object = function(value) { value$current_s4_object <- case$other; value },
      omic = function(value) { value$omic_type <- NULL; value })
    for (name in names(edits)) {
      file <- rdsFile(case, paths$source_dir, edit = edits[[name]])
      before <- h2Tree(paths)
      loaded <- h2Load(case, paths, file, replace = TRUE)
      expect_identical(loaded$result$status, "error", info = name)
      expect_identical(h2Tree(paths), before, info = name)
      expect_false(grepl("<data.frame>|omic is [)]|<[A-Za-z]+>", loaded$notes), info = loaded$notes)
    }
  })

  test_that(sprintf("L2, %s: when the new analysis cannot be attached the open one stays open", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- rdsOwn(case, root)
    workflow <- omicsSessionWorkflow(case, paths$source_dir, omicsOwnerSession())
    manager <- workflow$state_manager
    testthat::local_mocked_bindings(attachDIAStateSession = function(...) stop("attach failed"))
    loaded <- h2Load(case, paths, file.path(paths$source_dir, latest), replace = TRUE, workflow = workflow)
    expect_identical(loaded$result$status, "error")
    expect_identical(loaded$workflow$state_manager, manager)
    expect_false(manager$.context$store$closed)
  })

  test_that(sprintf("L3, %s: a file that cannot be written is said in plain words", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    testthat::local_mocked_bindings(ingestWorkflowOmicsLegacySession = function(...) stop("error writing to connection"))
    loaded <- h2Load(case, paths, rdsFile(case, root))
    expect_match(paste(loaded$notes, collapse = " "), trxSessionRefusalTexts(omic)$write, fixed = TRUE)
  })
}

test_that("L4, L5 and L6: the upload box, the Design tab's note and the refusal's bracket", {
  expect_match(sessionUploadWatchScript(), "this.value = ''", fixed = TRUE)
  ui <- paste(as.character(mod_omic_design_ui("design", omicGuiConfig("lipidomics"))), collapse = "")
  expect_match(ui, "opened from a saved .rds file", fixed = TRUE)
  for (omic in c("transcriptomics", "lipidomics")) {
    text <- trxSessionRefusalTexts(omic)$none
    expect_no_match(text, "tar) above", fixed = TRUE)
    expect_no_match(text, "rds) above", fixed = TRUE)
  }
})
