library(testthat)

# A project folder's name may hold * ? [ ] ("Study [1]"). Neither a removal nor a DuckDB read of one of its files may
# reach the folder such a name matches as a pattern ("Study 1"). Every row compares the neighbour by hash.

uxuPairs <- list(c("Study [1]", "Study 1"), c("A*", "AB"), c("P [x]/run", "P x/run"))

uxuPair <- function(pair, env = parent.frame()) {
  testthat::skip_on_os("windows")
  root <- withr::local_tempdir(.local_envir = env)
  list(own = file.path(root, pair[[1L]]), other = file.path(root, pair[[2L]]))
}

uxuFill <- function(dir, files) {
  for (name in files) {
    path <- file.path(dir, name)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeLines(c(name, dir), path)
  }
}

uxuHashes <- function(dir) {
  files <- sort(list.files(dir, recursive = TRUE, all.files = TRUE, include.dirs = TRUE, no.. = TRUE))
  stats::setNames(unname(tools::md5sum(file.path(dir, files))), files)
}

uxuDesignFiles <- c("design_matrix.tab", "contrast_strings.tab", "data_cln_a.tab")

test_that("a Save without comparisons removes only its own comparison file", {
  for (pair in uxuPairs) {
    project <- uxuPair(pair)
    uxuFill(project$other, uxuDesignFiles)
    uxuFill(project$own, uxuDesignFiles)
    before <- uxuHashes(project$other)
    for (contrasts in list(data.frame(contrasts = "groupB-groupA"), NULL)) {
      replaceOmicsDesignSet(project$own, function(folder) writeOmicsDesignArtifacts(folder,
        list(design_matrix = data.frame(Run = "s1", group = "A"), data_cln = list(a = data.frame(id = "x")),
          contrasts_tbl = contrasts), NULL, NULL))
      expect_identical(file.exists(file.path(project$own, "contrast_strings.tab")), !is.null(contrasts),
        info = pair[[1L]])
      expect_identical(uxuHashes(project$other), before, info = pair[[1L]])
    }
    expect_length(list.files(project$own, pattern = "^design-write-"), 0L)
  }
})

test_that("the recovery of a cut-off Save removes only its own files", {
  for (pair in uxuPairs) {
    project <- uxuPair(pair)
    uxuFill(project$other, c(uxuDesignFiles, "design-write-1/moving"))
    uxuFill(project$own, c("design_matrix.tab", "design-write-1/before/contrast_strings.tab"))
    writeLines("design_matrix.tab", file.path(project$own, "design-write-1", "moving"))
    before <- uxuHashes(project$other)
    recoverOmicsDesignSet(project$own)
    expect_identical(sort(list.files(project$own)), "contrast_strings.tab", info = pair[[1L]])
    expect_identical(uxuHashes(project$other), before, info = pair[[1L]])
  }
})

test_that("overwriting a project removes only its own folders", {
  files <- c("results/proteomics/old.tsv", "results_summary/proteomics/old.tsv", "scripts/proteomics/design_matrix.tab")
  for (pair in uxuPairs) {
    project <- uxuPair(pair)
    uxuFill(project$other, files)
    uxuFill(project$own, files)
    before <- uxuHashes(project$other)
    suppressMessages(utils::capture.output(try(setupAndShowDirectories(base_dir = project$own, force = TRUE))))
    expect_false(any(file.exists(file.path(project$own, files))), info = pair[[1L]])
    expect_identical(uxuHashes(project$other), before, info = pair[[1L]])
  }
})

test_that("Copy clears only its own summary folder", {
  for (pair in uxuPairs) {
    project <- uxuPair(pair)
    uxuFill(project$other, c("summary/old.tsv", "source/design_matrix.tab"))
    uxuFill(project$own, "summary/old.tsv")
    names <- c("results_dir", "results_summary_dir", "publication_graphs_dir", "time_dir", "qc_dir", "da_output_dir",
      "pathway_dir", "source_dir", "feature_qc_dir")
    folders <- c("results", "summary", "pub", "time", "qc", "da", "pathway", "source", "featureqc")
    paths <- as.list(stats::setNames(file.path(project$own, folders), names))
    for (path in unlist(paths)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    testthat::local_mocked_bindings(getProjectPaths = function(...) paths, .package = "MultiScholaR")
    before <- uxuHashes(project$other)
    utils::capture.output(suppressWarnings(suppressMessages(copyToResultsSummary("proteomics", "uxu",
      contrasts_tbl = data.frame(contrasts = "groupB-groupA"), design_matrix = data.frame(Run = "S1", group = "A"),
      force = TRUE))))
    expect_false(file.exists(file.path(project$own, "summary", "old.tsv")), info = pair[[1L]])
    expect_identical(uxuHashes(project$other), before, info = pair[[1L]])
  }
})

test_that("a session load's set-aside that fails removes only its own empty folder", {
  for (pair in uxuPairs) {
    project <- uxuPair(pair)
    uxuFill(project$other, "design_matrix.tab")
    dir.create(project$own, recursive = TRUE)
    before <- uxuHashes(project$other)
    files <- stats::setNames("design_matrix.tab", file.path(project$own, "absent.tab"))
    try(setAsideOmicsSessionFiles(files, project$own), silent = TRUE)
    expect_length(list.files(project$own, recursive = TRUE), 0L)
    expect_identical(uxuHashes(project$other), before, info = pair[[1L]])
  }
})

test_that("the report's marker and an integration save touch only their own folder", {
  for (pair in uxuPairs) {
    project <- uxuPair(pair)
    files <- c(".report_without_record", "integration_design.tsv", "integration_sample_match.tsv")
    uxuFill(project$other, files)
    uxuFill(project$own, files)
    before <- uxuHashes(project$other)
    workflowSummaryReportSettings(list(), list(state_manager = NULL), list(source_dir = project$own), "proteomics",
      "l", "d")
    expect_false(file.exists(file.path(project$own, ".report_without_record")), info = pair[[1L]])
    integrationSaveConfirmed(data.frame(sample = "s1", group = "A"), NULL, project$own)
    expect_identical(uxuHashes(project$other), before, info = pair[[1L]])
    expect_length(list.files(project$own, pattern = "^[.]writing-", all.files = TRUE), 0L)
  }
})

test_that("DuckDB reads the file named, not one the name matches", {
  testthat::skip_if_not_installed("duckdb")
  connection <- DBI::dbConnect(duckdb::duckdb())
  withr::defer(DBI::dbDisconnect(connection, shutdown = TRUE))
  for (pair in uxuPairs) {
    project <- uxuPair(pair)
    for (side in c("own", "other")) {
      dir.create(project[[side]], recursive = TRUE, showWarnings = FALSE)
      writeLines(c("v", side), file.path(project[[side]], "t.csv"))
      DBI::dbExecute(connection, paste0("COPY (SELECT '", side, "' AS v) TO ",
        DBI::dbQuoteString(connection, file.path(project[[side]], "t.parquet")), " (FORMAT PARQUET)"))
    }
    parquet <- DBI::dbGetQuery(connection, "SELECT v FROM read_parquet(?)",
      params = list(duckDbLiteralPath(file.path(project$own, "t.parquet"))))
    expect_identical(parquet$v, "own", info = pair[[1L]])
    csv <- DBI::dbGetQuery(connection, paste0("SELECT * FROM ",
      pdPsmReadCsvSql(connection, file.path(project$own, "t.csv"))))
    expect_identical(csv$v, "own", info = pair[[1L]])
  }
})

# DuckDB takes a folder named name=value for a partition: the column of that name would hold the folder's value.
test_that("a folder named name=value changes no column of a saved table or a PSM file read from it", {
  testthat::skip_if_not_installed("duckdb")
  identity <- list(input = "i", design = "d", parameters = "p", selectors = "s", software = "v")
  values <- data.frame(id = c("a", "b"), batch = c("B1", "B2"), value = c(1, 2))
  for (folder in c("batch=2", "Batch=3", "value=10", "id=7", "dose=10")) {
    root <- withr::local_tempdir()
    dir.create(file.path(root, folder, "state"), recursive = TRUE)
    store <- newWorkflowEntityStore(file.path(root, folder, "state"), "P", "W", max_cache_bytes = 0)
    reference <- saveWorkflowTable(store, values, "request", identity, "id")
    page <- as.data.frame(readSavedWorkflowTable(store, reference, names(values), limit = 10L)$data)
    expect_equal(page[names(values)], values, ignore_attr = TRUE, info = folder)
    keyed <- as.data.frame(readSavedWorkflowTable(store, reference, names(values), keys = "b", limit = 10L)$data)
    expect_equal(keyed[names(values)], values[2L, ], ignore_attr = TRUE, info = folder)
    selected <- readWorkflowSelectedOrdinals(store, reference, names(values), 2L)
    selected <- as.data.frame(if (is.data.frame(selected)) selected else selected$data)
    expect_equal(selected[names(values)], values[2L, ], ignore_attr = TRUE, info = folder)

    psm <- file.path(root, folder, "psm.txt")
    writeLines(c("Spectrum File\tbatch", "run.raw\tB1"), psm)
    connection <- DBI::dbConnect(duckdb::duckdb())
    rows <- DBI::dbGetQuery(connection, paste0("SELECT * FROM ", pdPsmReadCsvSql(connection, psm)))
    DBI::dbDisconnect(connection, shutdown = TRUE)
    expect_identical(names(rows), c("Spectrum File", "batch"), info = folder)
    expect_identical(rows$batch, "B1", info = folder)
  }
})

# Guards over R/. A new unlink() says expand = FALSE (with path.expand() for a leading "~"); a path given to
# read_parquet() or read_csv() goes through duckDbLiteralPath(). Add a site here only for a name the code itself makes.
uxuSources <- function() {
  folder <- testthat::test_path("..", "..", "R")
  testthat::skip_if_not(dir.exists(folder), "the package sources are not here")
  list.files(folder, pattern = "[.]R$", full.names = TRUE)
}

uxuUnlinks <- function(expression) {
  if (!is.call(expression) && !is.pairlist(expression)) return(list())
  here <- if (is.call(expression) && (identical(expression[[1L]], quote(unlink)) || identical(expression[[1L]], quote(unlinkFn)))) list(expression) else list()
  parts <- as.list(expression)
  # a missing argument (x[, 1]) cannot be passed on
  parts <- parts[!vapply(seq_along(parts), function(i) identical(parts[[i]], quote(expr = )), NA)]
  c(here, unlist(lapply(parts, uxuUnlinks), recursive = FALSE))
}

test_that("every unlink() in R/ reads its path as written", {
  unsafe <- unlist(lapply(uxuSources(), function(file) {
    calls <- unlist(lapply(as.list(parse(file, keep.source = FALSE)), uxuUnlinks), recursive = FALSE)
    bad <- Filter(function(call) !identical(call$expand, FALSE), calls)
    if (length(bad)) paste(basename(file), vapply(bad, function(call) paste(deparse(call), collapse = " "), ""))
  }))
  expect_identical(as.character(unsafe), character())
})

test_that("every DuckDB read of a file in R/ takes its path through duckDbLiteralPath()", {
  reads <- unlist(lapply(uxuSources(), function(file) {
    lines <- readLines(file, warn = FALSE)
    rep(basename(file), sum(grepl("(?<![A-Za-z0-9_:.])(read_parquet|read_csv)\\(", lines[!grepl("^\\s*#", lines)], perl = TRUE)))
  }))
  literal <- unlist(lapply(uxuSources(), function(file) {
    lines <- readLines(file, warn = FALSE)
    rep(basename(file), sum(grepl("duckDbLiteralPath", lines[!grepl("^\\s*#", lines)])))
  }))
  expect_identical(setdiff(unique(reads), unique(literal)), character())
})

test_that("every DuckDB read of a file in R/ says hive_partitioning = false", {
  count <- function(lines, pattern) sum(lengths(regmatches(lines, gregexpr(pattern, lines, perl = TRUE))))
  for (file in uxuSources()) {
    lines <- readLines(file, warn = FALSE)
    lines <- lines[!grepl("^\\s*#", lines)]
    expect_identical(count(lines, "hive_partitioning = false"),
      count(lines, "(?<![A-Za-z0-9_:.])(read_parquet|read_csv)\\("), info = basename(file))
  }
})
