library(testthat)

# VAL-1254, parity audit: a load over another analysis publishes nothing of it (H2), an export names the settings of the
# run (M1), and an `.rds` without an analysis table is refused (M2). Lipidomics and metabolomics, both routes.

local({
  for (file in c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R")) {
    for (e in parse(testthat::test_path(file))) {
      if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
    }
  }
})

h2Project <- function(case, root) {
  paths <- as.list(stats::setNames(file.path(root, c("source", "qc", "da", "graphs", "summary", "integration")),
    c("source_dir", paste0(if (identical(case$omic, "lipidomics")) "lipid" else "metabolite", "_qc_dir"), "da_output_dir",
      "publication_graphs_dir", "results_summary_dir", "integration_dir")))
  for (path in paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  paths
}

h2Export <- function(case, paths) {
  workflow <- omicsSessionWorkflow(case, paths$source_dir, omicsOwnerSession())
  omicsSessionExport(case, workflow, paths$source_dir)
  workflow
}

# Press "Load Filtered Session" in the project at `paths`, in a fresh window.
h2Load <- function(case, paths, chosen = NULL, replace = FALSE, open_project = "Owner test", workflow = NULL) {
  session <- omicsOwnerSession()
  workflow <- workflow %||% omicsSessionWorkflow(case, paths$source_dir, session, commit = FALSE)
  workflow$tab_status <- omicsParityStatus()
  notes <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) notes <<- c(notes, ui), showModal = quietFn,
    removeNotification = quietFn, updateSelectInput = quietFn, updateTextAreaInput = quietFn, .package = "shiny")
  # The question itself needs a page; the load answers "confirm" with its text.
  if (exists("askOmicDaSessionReplace")) testthat::local_mocked_bindings(askOmicDaSessionReplace = quietFn)
  config <- omicGuiConfig(case$omic)
  # Only the arguments the code under test takes, so that the tests also run on the code before.
  arguments <- list(session, workflow, new.env(), paths, config$da, config$binding$binding, chosen = chosen,
    replace = replace, open_project = open_project)
  known <- !nzchar(names(arguments)) | names(arguments) %in% names(formals(loadOmicDaSession))
  result <- shiny::withReactiveDomain(session, do.call(loadOmicDaSession, arguments[known]))
  list(result = result, workflow = workflow, notes = paste(notes, collapse = " | "))
}

h2Tree <- function(paths) {
  files <- unlist(lapply(paths, list.files, recursive = TRUE, full.names = TRUE))
  files <- files[!grepl("/[.]|[.]log$", files)]
  stats::setNames(unname(tools::md5sum(files)), files)
}

# What an analysis leaves where Copy and the report look; `later` dates it after the last export.
h2Figures <- function(paths, later = TRUE) {
  qc <- paths[[grep("_qc_dir$", names(paths))]]
  files <- c(file.path(qc, "extra_pre_norm_pca.png"), file.path(paths$da_output_dir, "extra_da.tsv"),
    file.path(paths$publication_graphs_dir, "Volcano_Plots", "extra.png"),
    file.path(paths$results_summary_dir, "QC_figures", "extra.png"))
  for (file in files) {
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    writeLines("another analysis", file)
    Sys.setFileTime(file, Sys.time() + if (later) 3600 else -3600)
  }
  files
}

for (omic in c("lipidomics", "metabolomics")) {
  case <- omicsSessionCase(omic)
  latest <- paste0(case$prefix, "_filtered_session_data_latest.rds")

  for (route in c("archive", "rds")) {
    chosen <- function(paths) if (identical(route, "rds")) file.path(paths$source_dir, latest)

    test_that(sprintf("%s, %s: a project holding a different analysis refuses, and nothing changes", omic, route), {
      skip_if_not(workflowOwnerCapable())
      root <- withr::local_tempdir()
      first <- h2Project(case, file.path(root, "a"))
      h2Export(case, first)
      second <- h2Project(case, file.path(root, "b"))
      h2Export(case, second)
      h2Figures(second)
      file <- if (identical(route, "rds")) file.path(first$source_dir, latest) else
        readDIANativeLatestPath(file.path(first$source_dir, "filtered_session_latest.json"))
      before <- h2Tree(second)
      loaded <- h2Load(case, second, file, replace = TRUE)
      expect_identical(loaded$result$status, "error")
      # An `.rds` records no project identity: the refusal says only what is known.
      expect_identical(loaded$result$message, if (identical(route, "rds"))
        sprintf(trxSessionRefusalTexts(omic)$unknown, "project 'Owner test'") else trxSessionRefusalTexts(omic)$different)
      expect_identical(h2Tree(second), before)
    })

    test_that(sprintf("%s, %s: the project's later figures are asked about, then moved aside", omic, route), {
      skip_if_not(workflowOwnerCapable())
      root <- withr::local_tempdir()
      paths <- h2Project(case, file.path(root, "a"))
      h2Export(case, paths)
      extra <- h2Figures(paths)
      before <- h2Tree(paths)
      asked <- h2Load(case, paths, chosen(paths))
      expect_identical(asked$result$status, "confirm", info = asked$notes)
      expect_identical(h2Tree(paths), before)
      loaded <- h2Load(case, paths, chosen(paths), replace = TRUE)
      expect_identical(loaded$result$status, "success", info = loaded$notes)
      expect_false(any(file.exists(extra)))
      aside <- list.files(paths$source_dir, pattern = "^replaced_by_session_load_", full.names = TRUE)
      expect_length(list.files(aside, pattern = "^extra", recursive = TRUE), length(extra))
    })
  }

  test_that(sprintf("%s: an .rds of an earlier version loads into an empty project", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    old <- file.path(root, "old.rds")
    saveRDS(omicsSessionLegacyList(case), old)
    loaded <- h2Load(case, paths, old)
    expect_identical(loaded$result$status, "success", info = loaded$notes)
  })

  test_that(sprintf("%s: an .rds without an analysis table is refused before anything is touched", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    empty <- file.path(root, "empty.rds")
    value <- omicsSessionLegacyList(case)
    value$current_s4_object <- NULL
    saveRDS(value, empty)
    loaded <- h2Load(case, paths, empty)
    expect_identical(loaded$result$status, "error")
    expect_match(loaded$notes, "holds no data table", fixed = TRUE)
    expect_identical(loaded$workflow$tab_status, omicsParityStatus())
    expect_null(loaded$workflow$contrasts_tbl[["nothing"]])
  })

  test_that(sprintf("%s: a damaged .rds is refused in a sentence", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    bad <- file.path(root, "bad.rds")
    writeLines("not an rds", bad)
    loaded <- h2Load(case, paths, bad)
    expect_identical(loaded$result$message, trxSessionRefusalTexts(omic)$damaged)
  })

  test_that(sprintf("%s: after an .rds load the tab holds the file's settings, design and control list", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    old <- file.path(root, "old.rds")
    saveRDS(omicsSessionLegacyList(case), old)
    session <- omicsOwnerSession()
    workflow <- omicsSessionWorkflow(case, paths$source_dir, session, commit = FALSE)
    workflow$ruv_control_list <- "stale"
    loaded <- h2Load(case, paths, old, workflow = workflow)
    expect_null(loaded$workflow$ruv_control_list)
    expect_identical(loaded$workflow$session_norm_tab$ruv_inputs$norm_method, "quantile")
    expect_identical(loaded$workflow$session_norm_tab$ruv_inputs$min_pearson_correlation_threshold, 0.75)
    expect_length(loaded$workflow$session_norm_tab$references, 0L)
  })

  test_that(sprintf("%s: the exported settings are the run's, not the page's defaults", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    paths <- h2Project(case, file.path(root, "a"))
    workflow <- omicsSessionWorkflow(case, paths$source_dir, omicsOwnerSession())
    norm <- omicsSessionNormData(case)
    norm$ruv_run_inputs <- list(norm_method = "median", apply_itsd = FALSE,
      min_pearson_correlation_threshold = 0.9, ruv_grouping_variable = "batch")
    omicsSessionLipidExport(workflow, paths$source_dir, norm, omic = omic)
    exported <- readRDS(file.path(paths$source_dir, latest))
    expect_identical(exported$normalization_method, "median")
    expect_identical(exported$correlation_threshold, 0.9)
    expect_identical(exported$ruv_grouping_variable, "batch")
  })
}

test_that("an assay without an annotation column still gets its internal-standard table", {
  assay <- data.frame(id = c("IS_1", "M2"), S1 = c(1, 2), S2 = c(3, 4))
  for (build in list(buildItsdSelectionTable, buildLipidItsdSelectionTable)) {
    table <- build(assay, "id", annotation_cols = NA_character_)
    expect_setequal(table$feature_id, assay$id)
  }
})
