library(testthat)

# A saved proteomics design folder opened in a new project: the Design page's builder lists the folder's samples with
# their groups and comparisons, on all four routes, each value with its own sample name. Made-up data only.

.uxdf_folder <- function(type, env = parent.frame()) {
  runs <- c("s_ko2", "s_wt1", "s_ko1", "s_wt2")
  folder <- withr::local_tempdir(.local_envir = env)
  design <- data.frame(Run = runs, group = c("KO", "WT", "KO", "WT"), factor1 = c("KO", "WT", "KO", "WT"),
    replicates = c(2L, 1L, 1L, 2L), stringsAsFactors = FALSE)
  data <- data.frame(Protein.Ids = rep(c("P1", "P2"), each = 4L), Run = rep(runs, 2L), stringsAsFactors = FALSE)
  value <- c(10, 11, 20, 21, 30, 31, 40, 41)
  if (type %in% c("DIA", "DIA_LIMPA")) {
    data$Precursor.Id <- paste0(data$Protein.Ids, "AAK2")
    data$Precursor.Charge <- 2L
    data$Stripped.Sequence <- paste0(data$Protein.Ids, "AAK")
    data$Precursor.Quantity <- value
    data$Q.Value <- data$PG.Q.Value <- data$Global.Q.Value <- data$Global.PG.Q.Value <- data$Lib.Q.Value <- 0.001
  } else data[[if (identical(type, "TMT")) "Abundance" else "Intensity"]] <- value
  utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  utils::write.table(data, file.path(folder, "data_cln.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
  ini::write.ini(list(globalParameters = list(workflow_type = type),
    deAnalysisParameters = list(formula_string = "~ 0 + group")), file.path(folder, "config.ini"))
  list(folder = folder, design = design, data = data)
}

for (type in c("DIA", "DIA_LIMPA", "LFQ", "TMT")) local({
  type <- type
  test_that(sprintf("the Design page of a new project lists a saved folder's samples (%s)", type), {
    saved <- .uxdf_folder(type)
    source_dir <- withr::local_tempdir()
    file.copy(system.file("config", "config.ini", package = "MultiScholaR"), file.path(source_dir, "config.ini"))
    paths <- list(source_dir = source_dir, results_dir = withr::local_tempdir())
    workflow <- shiny::reactiveValues()
    signal <- shiny::reactiveVal(NULL)
    reference <- shiny::reactive(workflow$data_tbl)
    provider <- function() resolveDIAOwnedValue(reference())
    attr(provider, "dia_reference") <- reference
    args <- list(data_tbl = provider, config_list = shiny::reactive(workflow$config_list),
      column_mapping = shiny::reactive(workflow$column_mapping), design_imported = signal,
      config = omicGuiConfig("proteomics"))
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL),
      removeNotification = function(...) invisible(NULL), removeModal = function(...) invisible(NULL), .package = "shiny")

    # The builder itself, as the proteomics wrapper calls it: the wrapper's own session holds none of its values.
    shiny::testServer(mod_omic_design_builder_server, args = args, {
      suppressMessages(shiny::isolate({
        workflow$state_manager <- createDIASessionOwner(workflow, paths, session)
        session$flushReact()
        artifacts <- loadProtDesignImportedConfigAndTables(workflow, paths,
          file.path(saved$folder, "design_matrix.tab"), file.path(saved$folder, "data_cln.tab"),
          file.path(saved$folder, "contrast_strings.tab"),
          readConfig = function(file) readConfigFile(file, create_workers = FALSE), showNotification = function(...) NULL)
        runProtDesignImportConfirmationFlowNow(workflow, paths, list(importPath = saved$folder,
          designFile = file.path(saved$folder, "design_matrix.tab"), fastaPath = NULL), artifacts, 9606L,
          "Homo sapiens", session, NULL, "", "importing_design",
          hydrateFastaSidecar = function(...) NULL, hydrateUniprotSidecar = function(...) NULL,
          initializeWorkflowState = initializeProtDesignImportedWorkflowState,
          buildStateCheckpointFn = buildProtDesignStateCheckpoint, completePostCheckpointFn = function(...) NULL,
          designImported = signal)
      }))
      session$flushReact()

      shown <- shiny::isolate(design_matrix())
      expect_false(is.null(shown))
      expect_setequal(shown$Run, saved$design$Run)
      at <- match(saved$design$Run, shown$Run)
      expect_identical(as.character(shown$group[at]), saved$design$group)
      expect_identical(as.integer(shown$replicates[at]), saved$design$replicates)
      expect_setequal(shiny::isolate(groups()), c("KO", "WT"))
      expect_identical(nrow(shiny::isolate(contrasts())), 1L)
      # The values are the folder's, each with its own sample name.
      quantity <- shiny::isolate(workflow$column_mapping)$quantity_col
      held <- as.data.frame(shiny::isolate(resolveDIAOwnedValue(workflow$data_tbl)))
      key <- function(data) paste(data$Protein.Ids, data$Run)
      expect_equal(held[[quantity]][match(key(saved$data), key(held))], saved$data[[quantity]])
    })
  })
})

test_that("a DIA folder imported into an LFQ project with a saved design replaces the whole set", {
  earlier <- .uxdf_folder("LFQ")
  saved <- .uxdf_folder("DIA")
  source_dir <- withr::local_tempdir()
  file.copy(list.files(earlier$folder, full.names = TRUE), source_dir)
  writeLines('{"data_path":"data_cln.tab"}', file.path(source_dir, "manifest.json"))
  files <- c("data_cln.tab", "design_matrix.tab", "contrast_strings.tab")
  old <- unname(tools::md5sum(file.path(source_dir, files)))
  paths <- list(source_dir = source_dir, results_dir = withr::local_tempdir())
  workflow <- shiny::reactiveValues()
  testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL),
    removeNotification = function(...) invisible(NULL), removeModal = function(...) invisible(NULL), .package = "shiny")
  shiny::testServer(function(input, output, session) NULL, {
    suppressMessages(shiny::isolate({
      workflow$state_manager <- createDIASessionOwner(workflow, paths, session)
      workflow$state_manager$setWorkflowType("LFQ")
      artifacts <- loadProtDesignImportedConfigAndTables(workflow, paths,
        file.path(saved$folder, "design_matrix.tab"), file.path(saved$folder, "data_cln.tab"),
        file.path(saved$folder, "contrast_strings.tab"),
        readConfig = function(file) readConfigFile(file, create_workers = FALSE), showNotification = function(...) NULL)
      runProtDesignImportConfirmationFlowNow(workflow, paths, list(importPath = saved$folder,
        designFile = file.path(saved$folder, "design_matrix.tab"), fastaPath = NULL), artifacts, 9606L,
        "Homo sapiens", session, NULL, "", "importing_design",
        hydrateFastaSidecar = function(...) NULL, hydrateUniprotSidecar = function(...) NULL,
        initializeWorkflowState = initializeProtDesignImportedWorkflowState,
        buildStateCheckpointFn = buildProtDesignStateCheckpoint, completePostCheckpointFn = function(...) NULL)
    }))
  })
  expect_identical(shiny::isolate(workflow$state_manager$workflow_type), "DIA")
  written <- utils::read.delim(file.path(source_dir, "data_cln.tab"), check.names = FALSE)
  expect_true("Precursor.Quantity" %in% names(written))
  expect_false("Intensity" %in% names(written))
  expect_identical(ini::read.ini(file.path(source_dir, "config.ini"))$globalParameters$workflow_type, "DIA")
  aside <- list.files(source_dir, pattern = "^earlier_design_", full.names = TRUE)
  expect_length(aside, 1L)
  expect_identical(unname(tools::md5sum(file.path(aside, files))), old)
})

test_that("a refused import of a saved folder leaves the session's imported table as it was", {
  workflow <- new.env(parent = emptyenv())
  workflow$data_tbl <- "the session's table"
  expect_error(suppressMessages(runProtDesignImportConfirmationFlowNow(workflow, list(source_dir = tempdir()),
    list(importPath = tempdir(), designFile = "design_matrix.tab", fastaPath = NULL), list(), 9606L, "Homo sapiens",
    NULL, NULL, "", "importing_design", hydrateFastaSidecar = function(...) NULL,
    hydrateUniprotSidecar = function(...) NULL, initializeWorkflowState = function(...) stop("refused"),
    buildStateCheckpointFn = function(...) NULL, completePostCheckpointFn = function(...) NULL)), "refused")
  expect_identical(workflow$data_tbl, "the session's table")
})

test_that("the Import tab says nothing about a table that came from a saved design folder", {
  expect_null(buildProtImportStatusUi(FALSE, data.frame(Run = "S1"), NULL, NULL))
  expect_match(as.character(buildProtImportStatusUi(FALSE, data.frame(Run = "S1"), "diann", "peptide")),
    "Data imported successfully", fixed = TRUE)
})

# The saved design is one set of files. An import writes all of it, from the imported folder, or leaves the old set whole.

.uxds_events <- function(env = parent.frame()) {
  seen <- new.env(parent = emptyenv())
  seen$events <- character()
  testthat::local_mocked_bindings(
    showNotification = function(ui, ..., type = "default") {
      seen$events <- c(seen$events, sprintf("%s: %s", type, paste(as.character(ui), collapse = " ")))
      invisible(NULL)
    },
    removeNotification = function(...) invisible(NULL), showModal = function(...) invisible(NULL),
    removeModal = function(...) invisible(NULL), .package = "shiny", .env = env)
  seen
}

.uxds_md5 <- function(folder, names) stats::setNames(unname(tools::md5sum(file.path(folder, names))), names)

.uxds_table <- function(file) utils::read.delim(file, check.names = FALSE, colClasses = "character")
.uxds_write <- function(table, file) utils::write.table(table, file, sep = "\t", row.names = FALSE, quote = FALSE)

# A copy of a saved folder in which the names of one sample of each of two groups are exchanged, values and groups
# together (a corrected sample sheet).
.uxds_corrected <- function(folder, env = parent.frame()) {
  copy <- withr::local_tempdir(.local_envir = env)
  file.copy(list.files(folder, full.names = TRUE), copy)
  design <- .uxds_table(file.path(copy, "design_matrix.tab"))
  pair <- c(design$Run[[1L]], design$Run[design$group != design$group[[1L]]][[1L]])
  at <- match(pair, design$Run)
  for (column in setdiff(names(design), "Run")) design[[column]][at] <- design[[column]][rev(at)]
  .uxds_write(design, file.path(copy, "design_matrix.tab"))
  for (file in list.files(copy, pattern = "^data_cln", full.names = TRUE)) {
    data <- .uxds_table(file)
    if (all(pair %in% names(data))) names(data)[match(pair, names(data))] <- rev(pair) else {
      old <- data$Run
      data$Run[old == pair[[1L]]] <- pair[[2L]]
      data$Run[old == pair[[2L]]] <- pair[[1L]]
    }
    .uxds_write(data, file)
  }
  list(folder = copy, pair = pair)
}

# A project of an omic with a saved design (the builder's save), ready to import into.
.uxds_project <- function(omic, env = parent.frame()) {
  source_dir <- withr::local_tempdir(.local_envir = env)
  config <- omicGuiConfig(omic)
  if (identical(omic, "transcriptomics")) {
    corpus <- module_ci_trx_corpus()
    fixture <- module_ci_trx_fixture_owner(env)
    module_ci_trx_import(fixture, file.path(corpus, "counts.tsv"))
    workflow <- fixture$workflow
    session <- fixture$session
    paths <- fixture$paths
    source_dir <- paths$source_dir
    design <- utils::read.delim(file.path(corpus, "design_matrix.tab"), stringsAsFactors = FALSE)
    results <- buildOmicsDesignSavePayload(design, character(0),
      shiny::isolate(getWorkflowOmicsBusTables(workflow, "data_tbl")), shiny::isolate(workflow$column_mapping), NULL,
      shiny::isolate(workflow$config_list), "~ 0 + group", idKey = config$design$id_mapping_key,
      unmarkedWithoutColumn = FALSE)
    results$group_levels <- config$design$group_levels(results$design_matrix, character())
  } else {
    config$design$design_import$qc_baseline <- function(...) invisible(NULL)
    prefix <- if (identical(omic, "lipidomics")) "lipid" else "metab"
    helper <- function(name, ...) get(sprintf("module_ci_%s_design_%s", prefix, name))(...)
    samples <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")
    payload <- list(design_matrix = helper("matrix", samples = samples),
      data_cln = helper("assays", layout = "lc_pair", samples = samples), config_list = helper("config"),
      column_mapping = helper("column_mapping", samples))
    workflow <- helper("workflow", payload)
    session <- omicsOwnerSession()
    paths <- list(source_dir = source_dir)
    results <- buildOmicsDesignSavePayload(payload$design_matrix, character(0), payload$data_cln,
      payload$column_mapping, NULL, payload$config_list, "~ 0 + group", idKey = config$design$id_mapping_key)
  }
  # the stand-in session takes shiny's graph log, which `isolate()` writes to inside a domain
  session$reactlog <- function(...) invisible(NULL)
  results$contrasts_tbl <- data.frame(contrasts = "groupKO-groupWT", stringsAsFactors = FALSE)
  if (identical(omic, "transcriptomics")) {
    groups <- unique(results$design_matrix$group)
    results$contrasts_tbl$contrasts <- sprintf("group%s-group%s", groups[[2L]], groups[[1L]])
  }
  shiny::withReactiveDomain(session, suppressMessages(commitOmicsDesign(workflow, results, source_dir, config)))
  list(workflow = workflow, session = session, paths = paths, folder = source_dir, config = config,
    contrast = results$contrasts_tbl$contrasts)
}

.uxds_import <- function(project, folder) {
  shiny::withReactiveDomain(project$session, suppressMessages(runOmicsDesignImport(project$workflow, project$paths,
    folder, NULL, project$config, project$session)))
}

for (omic in c("lipidomics", "metabolomics", "transcriptomics")) local({
  omic <- omic
  test_that(sprintf("an import into a project with a saved design writes the whole set (%s)", omic), {
    skip_if_not(workflowOwnerCapable())
    seen <- .uxds_events()
    project <- .uxds_project(omic)
    corrected <- .uxds_corrected(project$folder)
    data_files <- list.files(project$folder, pattern = "^data_cln")
    old <- .uxds_md5(project$folder, data_files)
    .uxds_import(project, corrected$folder)
    expect_false(any(grepl("^error", seen$events)), info = paste(seen$events, collapse = " | "))
    kept <- c(data_files, "assay_manifest.txt", "column_mapping.json", "manifest.json")
    expect_identical(.uxds_md5(project$folder, kept), .uxds_md5(corrected$folder, kept))
    here <- .uxds_table(file.path(project$folder, "design_matrix.tab"))
    there <- .uxds_table(file.path(corrected$folder, "design_matrix.tab"))
    expect_identical(here$group[match(there$Run, here$Run)], there$group)
    aside <- list.files(project$folder, pattern = "^earlier_design_", full.names = TRUE)
    expect_length(aside, 1L)
    expect_identical(.uxds_md5(aside, data_files), old)
    expect_true(any(grepl("are kept in its folder 'earlier_design_", seen$events, fixed = TRUE)))
    expect_length(list.files(project$folder, pattern = "^design-write-"), 0L)
  })

  test_that(sprintf("other comparisons with the same design and data replace the comparisons file (%s)", omic), {
    skip_if_not(workflowOwnerCapable())
    seen <- .uxds_events()
    project <- .uxds_project(omic)
    manager <- project$workflow$state_manager
    state <- project$config$design$state_name
    shiny::withReactiveDomain(project$session, withWorkflowStateScope(manager, function() manager$saveState("later_step",
      manager$getState(state), shiny::isolate(project$workflow$config_list), "a later step")))
    folder <- withr::local_tempdir()
    file.copy(list.files(project$folder, full.names = TRUE), folder)
    reversed <- sub("^(group[^-]+)-(group.+)$", "\\2-\\1", project$contrast)
    writeLines(reversed, file.path(folder, "contrast_strings.tab"))
    .uxds_import(project, folder)
    expect_false(any(grepl("^error", seen$events)), info = paste(seen$events, collapse = " | "))
    expect_identical(readLines(file.path(project$folder, "contrast_strings.tab")), reversed)
    expect_true("later_step" %in% unlist(manager$getHistory()))
    # none at all: the file goes
    unlink(file.path(folder, "contrast_strings.tab"))
    .uxds_import(project, folder)
    expect_false(file.exists(file.path(project$folder, "contrast_strings.tab")))
  })
})

test_that("a folder of another omic leaves the project's saved design whole", {
  skip_if_not(workflowOwnerCapable())
  seen <- .uxds_events()
  lipid <- .uxds_project("lipidomics")
  metab <- .uxds_project("metabolomics")
  names <- omicsDesignSetNames(lipid$folder)
  before <- .uxds_md5(lipid$folder, names)
  .uxds_import(lipid, metab$folder)
  expect_true(any(grepl("^error", seen$events)), info = paste(seen$events, collapse = " | "))
  expect_identical(.uxds_md5(lipid$folder, omicsDesignSetNames(lipid$folder)), before)
})

test_that("a design saved without comparisons leaves no earlier comparisons file", {
  folder <- withr::local_tempdir()
  results <- list(design_matrix = data.frame(Run = "S1", group = "A"), data_cln = list(A = data.frame(id = "a", S1 = 1)),
    contrasts_tbl = data.frame(contrasts = "groupA-groupB"))
  suppressMessages(writeOmicsDesignArtifacts(folder, results, NULL, NULL))
  expect_true(file.exists(file.path(folder, "contrast_strings.tab")))
  results$contrasts_tbl <- NULL
  paths <- suppressMessages(writeOmicsDesignArtifacts(folder, results, NULL, NULL))
  expect_false(file.exists(file.path(folder, "contrast_strings.tab")))
  expect_identical(paths$design_matrix, file.path(folder, "design_matrix.tab"))
})

test_that("a set that cannot be written whole leaves every earlier file as it was, and says which file", {
  folder <- withr::local_tempdir()
  writeLines("old design", file.path(folder, "design_matrix.tab"))
  writeLines("old data", file.path(folder, "data_cln_A.tab"))
  writeLines("old comparisons", file.path(folder, "contrast_strings.tab"))
  error <- tryCatch(replaceOmicsDesignSet(folder, function(staged) {
    for (name in c("data_cln_A.tab", "design_matrix.tab", "manifest.json")) writeLines("new", file.path(staged, name))
    # the last file cannot be replaced: something else holds its place
    dir.create(file.path(folder, "manifest.json", "held"), recursive = TRUE)
  }), error = identity)
  expect_s3_class(error, "omics_design_set_not_written")
  expect_match(conditionMessage(error), "manifest.json could not be written", fixed = TRUE)
  expect_match(conditionMessage(error), "Excel", fixed = TRUE)
  expect_identical(omicsDesignSaveFailureText(error), conditionMessage(error))
  expect_identical(readLines(file.path(folder, "design_matrix.tab")), "old design")
  expect_identical(readLines(file.path(folder, "data_cln_A.tab")), "old data")
  expect_identical(readLines(file.path(folder, "contrast_strings.tab")), "old comparisons")
  expect_length(list.files(folder, pattern = "^design-write-"), 0L)
})

test_that("a reloaded lipid or metabolite session takes the formula its own configuration records", {
  skip_if_not(workflowOwnerCapable())
  project <- withr::local_tempdir()
  writeLines(c("[deAnalysisParameters]", "formula_string = ~ 0 + group"), file.path(project, "config.ini"))
  stampOmicsDaFormulaTime(file.path(project, "config.ini"))
  Sys.sleep(1.1)
  # The saved table itself records another formula than the file's configuration does.
  object <- lipidDeclarationsObject()
  object@args$deAnalysisParameters$formula_string <- "~ 0 + group + batch"
  saveRDS(list(current_s4_object = object, omic_type = "lipidomics", config_list = list(deAnalysisParameters =
    list(formula_string = "~ 0 + group")), export_timestamp = Sys.time()), file.path(project, "session.rds"))
  workflow <- omicsTestOwner(omic_type = "lipidomics", bind = FALSE)
  testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
  restored <- suppressMessages(shiny::withReactiveDomain(omicsOwnerSession(), loadWorkflowOmicsDaSession(
    omicsDeclarationBindings()$lipidomics, workflow, new.env(parent = emptyenv()), list(source_dir = project),
    list(file = "session.rds"))))
  expect_identical(restored$status, "success", info = restored$message)
  expect_identical(restored$formula, "~ 0 + group")
  expect_null(restored$ask_formula)
})

test_that("a replay names the samples with no batch once, and says nothing about numbers for RNA", {
  design <- data.frame(Run = c("S1", "S2", "S3"), group = c("A", "A", "B"), batch = c(1, NA, 2))
  testthat::local_mocked_bindings(withWorkflowStateScope = function(manager, operation) operation(),
    getWorkflowStateReference = function(...) NULL, readWorkflowOmicsMetadata = function(...) list(design_matrix = design))
  said <- function(omic) {
    withr::local_options(MultiScholaR.replay_said = new.env())
    seen <- character()
    withCallingHandlers({
      sayWorkflowReplayDesignColumns(NULL, list(omic_type = omic), "~ 0 + group + batch")
      sayWorkflowReplayDesignColumns(NULL, list(omic_type = omic), "~ 0 + group + batch")
    }, message = function(m) {
      seen <<- c(seen, gsub("\\s+", " ", conditionMessage(m)))
      invokeRestart("muffleMessage")
    })
    seen
  }
  lipid <- said("lipidomics")
  expect_length(lipid, 2L)
  expect_match(lipid[[1L]], "entered the model as numbers", fixed = TRUE)
  expect_match(lipid[[2L]], "S2", fixed = TRUE)
  rna <- said("transcriptomics")
  expect_length(rna, 1L)
  expect_match(rna[[1L]], "no value in", fixed = TRUE)
})

# A folder is refused when it was saved from another omic, and what an older folder cannot tell is said.

.uxom_wide <- c("lipidomics", "metabolomics", "transcriptomics")

# A saved folder of `omic`, copied so that it can be changed.
.uxom_folder <- function(omic, env = parent.frame()) {
  if (identical(omic, "proteomics")) return(.uxdf_folder("LFQ", env)$folder)
  copy <- withr::local_tempdir(.local_envir = env)
  file.copy(list.files(.uxds_project(omic, env)$folder, full.names = TRUE), copy)
  copy
}

# As a folder saved before the omic was recorded.
.uxom_older <- function(folder) {
  file <- file.path(folder, "manifest.json")
  if (file.exists(file)) {
    manifest <- jsonlite::read_json(file)
    manifest$omic_type <- NULL
    jsonlite::write_json(manifest, file, auto_unbox = TRUE)
  }
  folder
}

.uxom_record <- function(project) {
  list(files = tools::md5sum(list.files(project$folder, full.names = TRUE, recursive = TRUE)),
    history = project$workflow$state_manager$getHistory(),
    design = shiny::isolate(project$workflow$design_matrix),
    columns = shiny::isolate(project$workflow$column_mapping))
}

for (target in .uxom_wide) local({
  target <- target
  test_that(sprintf("a folder saved from another omic is refused and nothing changes (into %s)", target), {
    skip_if_not(workflowOwnerCapable())
    seen <- .uxds_events()
    project <- .uxds_project(target)
    for (source in setdiff(c("proteomics", .uxom_wide), target)) {
      folder <- .uxom_folder(source)
      seen$events <- character()
      before <- .uxom_record(project)
      .uxds_import(project, folder)
      said <- paste(seen$events, collapse = " | ")
      expect_true(grepl(sprintf("saved from %s data and this is a %s project", source, target), said, fixed = TRUE),
        info = paste(source, said))
      expect_identical(.uxom_record(project), before, info = source)
    }
  })
})

test_that("a wide-omic folder is refused on the proteomics Design page, older or not", {
  skip_if_not(workflowOwnerCapable())
  .uxds_events()
  for (source in .uxom_wide) {
    folder <- .uxom_folder(source)
    for (older in c(FALSE, TRUE)) {
      if (older) .uxom_older(folder)
      resolved <- suppressMessages(resolveProtDesignImportArtifacts(folder))
      expect_false(resolved$ok)
      expect_false(isTRUE(resolved$designOnly))
      expect_match(resolved$errorMessage, paste0("saved from .*", source, ".* data and this is a proteomics project"))
    }
  }
  expect_true(resolveProtDesignImportArtifacts(.uxom_folder("proteomics"))$ok)
})

test_that("an older folder that records no omic is judged on its columns, or the user is told", {
  skip_if_not(workflowOwnerCapable())
  seen <- .uxds_events()
  project <- .uxds_project("lipidomics")
  folder <- .uxom_older(.uxom_folder("metabolomics"))
  .uxds_import(project, folder)
  expect_true(any(grepl("saved from metabolomics data", seen$events, fixed = TRUE)))
  seen$events <- character()
  .uxds_import(project, .uxom_older(.uxom_folder("lipidomics")))
  expect_true(any(grepl("whether it was saved from lipidomics or transcriptomics data", seen$events, fixed = TRUE)),
    info = paste(seen$events, collapse = " | "))
  expect_false(any(grepl("^error", seen$events)))
})

for (omic in .uxom_wide) local({
  omic <- omic
  test_that(sprintf("a folder without column_mapping.json shows which columns were taken (%s)", omic), {
    skip_if_not(workflowOwnerCapable())
    seen <- .uxds_events()
    project <- .uxds_project(omic)
    folder <- .uxom_folder(omic)
    id <- names(.uxds_table(list.files(folder, pattern = "^data_cln", full.names = TRUE)[[1L]]))[[1L]]
    unlink(file.path(folder, "column_mapping.json"))
    .uxds_import(project, folder)
    expect_true(any(grepl(sprintf("identifiers from the column '%s'", id), seen$events, fixed = TRUE)),
      info = paste(seen$events, collapse = " | "))
    expect_false(any(grepl("^error", seen$events)), info = paste(seen$events, collapse = " | "))
  })

  test_that(sprintf("a file that cannot be read or used is refused in plain words (%s)", omic), {
    skip_if_not(workflowOwnerCapable())
    seen <- .uxds_events()
    project <- .uxds_project(omic)
    refused <- function(change) {
      folder <- .uxom_folder(omic)
      change(folder)
      seen$events <- character()
      before <- .uxom_record(project)
      .uxds_import(project, folder)
      expect_identical(.uxom_record(project), before)
      paste(grep("^error", seen$events, value = TRUE), collapse = " | ")
    }
    said <- refused(function(folder) writeLines("{\"sample_columns\":", file.path(folder, "column_mapping.json")))
    expect_match(said, "The file column_mapping.json could not be read", fixed = TRUE)
    said <- refused(function(folder) {
      design <- .uxds_table(file.path(folder, "design_matrix.tab"))
      design$group <- NULL
      .uxds_write(design, file.path(folder, "design_matrix.tab"))
    })
    expect_match(said, "group", fixed = TRUE)
    expect_false(grepl("object 'group' not found|mutate", said), info = said)
    build <- project$config$design$build_object
    project$config$design$build_object <- function(...) stop("invalid class \"X\" object: raw text")
    said <- refused(function(folder) NULL)
    expect_match(said, "design file and data tables do not fit together", fixed = TRUE)
    expect_false(grepl("invalid class", said, fixed = TRUE), info = said)
    project$config$design$build_object <- build
    # No sample column can be found without the file that records them.
    said <- refused(function(folder) {
      unlink(file.path(folder, "column_mapping.json"))
      design <- .uxds_table(file.path(folder, "design_matrix.tab"))
      design$Run <- paste0("x_", design$Run)
      .uxds_write(design, file.path(folder, "design_matrix.tab"))
    })
    expect_match(said, "has no column_mapping.json and no column of data_cln_", fixed = TRUE)
  })
})

test_that("a saved design records its omic in manifest.json", {
  skip_if_not(workflowOwnerCapable())
  .uxds_events()
  for (omic in .uxom_wide) {
    expect_identical(jsonlite::read_json(file.path(.uxom_folder(omic), "manifest.json"))$omic_type, omic)
  }
})

# A saved session beside the project's files, a set cut short or cut off, and two sets that hold the same design.

test_that("a set with a file cut short is not written, and the reason is said", {
  folder <- withr::local_tempdir()
  writeLines("old design", file.path(folder, "design_matrix.tab"))
  error <- tryCatch(replaceOmicsDesignSet(folder, function(staged) {
    cat("Run\tgroup\nS1\tA", file = file.path(staged, "design_matrix.tab"))
  }), error = identity)
  expect_s3_class(error, "omics_design_set_not_written")
  expect_match(conditionMessage(error), "disk is full", fixed = TRUE)
  expect_identical(readLines(file.path(folder, "design_matrix.tab")), "old design")
})

test_that("a move cut off by closing the app is undone", {
  folder <- withr::local_tempdir()
  work <- file.path(folder, "design-write-x")
  dir.create(file.path(work, "before"), recursive = TRUE)
  writeLines("old design", file.path(work, "before", "design_matrix.tab"))
  writeLines("manifest.json", file.path(work, "moving"))
  writeLines("new design", file.path(folder, "design_matrix.tab"))
  writeLines("new manifest", file.path(folder, "manifest.json"))
  expect_true(recoverOmicsDesignSet(folder))
  expect_identical(readLines(file.path(folder, "design_matrix.tab")), "old design")
  expect_false(file.exists(file.path(folder, "manifest.json")))
  expect_false(dir.exists(work))
  expect_false(recoverOmicsDesignSet(folder))
})

test_that("empty and NA cells, an empty JSON entry and the recorded omic do not make a design differ", {
  one <- withr::local_tempfile(fileext = ".tab")
  two <- withr::local_tempfile(fileext = ".tab")
  writeLines(c("Run\tfactor2", "S1\tNA"), one)
  writeLines(c("Run\tfactor2", "S1\t"), two)
  expect_true(omicsDesignSameFile(one, two))
  writeLines(c("Run\tfactor2", "S1\tx"), two)
  expect_false(omicsDesignSameFile(one, two))
  one <- withr::local_tempfile(fileext = ".json")
  two <- withr::local_tempfile(fileext = ".json")
  writeLines("{\"a\":1,\"annotation_col\":{}}", one)
  writeLines("{\"a\":1,\"omic_type\":\"lipidomics\"}", two)
  expect_true(omicsDesignSameFile(one, two))
})

test_that("a session is refused beside a changed design or comparisons, and opens beside the same ones", {
  folder <- withr::local_tempdir()
  design <- data.frame(Run = c("a", "b", "c"), group = c("KO", "WT", "WT"), batch = c(NA, "1", ""), replicates = 1:3)
  view <- list(design_matrix = design, contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"))
  expect_true(assertDIASessionDesignCurrent(view, folder))
  utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
  expect_true(assertDIASessionDesignCurrent(view, folder))
  # a session that recorded the project's files is refused beside other ones
  view$project_inputs <- diaProjectInputFingerprint(folder)
  expect_true(assertDIASessionDesignCurrent(view, folder))
  writeLines("groupWT-groupKO", file.path(folder, "contrast_strings.tab"))
  expect_error(assertDIASessionDesignCurrent(view, folder), "list of comparisons", class = "saved_entity_conflict")
  writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
  design$group <- c("WT", "KO", "WT")
  utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  expect_error(assertDIASessionDesignCurrent(view, folder), "export the session again", class = "saved_entity_conflict")
})

test_that("files an analysis writes again do not count against a saved session; data and settings do", {
  for (path in c("da/x.tsv", "publication_graphs/Volcano_Plots/a.png", "source/study_parameters.txt",
      "source/analysis_record.json")) expect_true(diaNativeAnalysisOutput(path), info = path)
  for (path in c("protein_qc/normalised_results_cln_with_replicates.tsv", "source/config.ini",
      "source/qc_params.RDS", "publication_graphs/filtering_qc/a.png")) expect_false(diaNativeAnalysisOutput(path), info = path)
  source_dir <- withr::local_tempdir()
  path <- file.path(source_dir, "config.ini")
  copy <- withr::local_tempfile()
  writeLines(c("[deAnalysisParameters]", "formula_string = ~ 0 + group", "", "[other]", "x = 1"), path)
  file.copy(path, copy)
  stampOmicsDaFormulaTime(path)
  write(c("", "[ruvParameters]", "best_k = 2"), path, append = TRUE)
  # an added RUV section is accepted only with the session's own values
  expect_false(diaNativeFormulaOnlyChange(copy, path))
  expect_true(diaNativeFormulaOnlyChange(copy, path, list(ruvParameters = list(best_k = 2))))
  expect_false(diaNativeFormulaOnlyChange(copy, path, list(ruvParameters = list(best_k = 1))))
  # a section the archive already holds is a setting, and a changed one still refuses
  write(c("", "[ruvParameters]", "best_k = 1"), copy, append = TRUE)
  expect_false(diaNativeFormulaOnlyChange(copy, path))
})

test_that("B1: a design save that writes the session's applied settings into config.ini does not refuse the session", {
  folder <- withr::local_tempdir()
  path <- file.path(folder, "config.ini")
  copy <- file.path(withr::local_tempdir(), "config.ini")
  stale <- list(deAnalysisParameters = list(formula_string = "~ 0 + group", treat_lfc_cutoff = 0),
    filterQc = list(groupwise_percentage_cutoff = 60, cutoff_percentile = 1))
  applied <- stale
  applied$filterQc <- list(groupwise_percentage_cutoff = 80, cutoff_percentile = 0.1)
  ini::write.ini(stale, copy)
  ini::write.ini(applied, path)
  stampOmicsDaFormulaTime(path)
  expect_true(diaNativeFormulaOnlyChange(copy, path, applied))
  # not the session's values, or no session values: a changed setting
  expect_false(diaNativeFormulaOnlyChange(copy, path, stale))
  expect_false(diaNativeFormulaOnlyChange(copy, path))
  other <- applied
  other$filterQc$cutoff_percentile <- 5
  ini::write.ini(other, path)
  stampOmicsDaFormulaTime(path)
  expect_false(diaNativeFormulaOnlyChange(copy, path, applied))
  # a removed setting and a changed comment are changes
  ini::write.ini(list(deAnalysisParameters = stale$deAnalysisParameters,
    filterQc = stale$filterQc[1L]), path)
  stampOmicsDaFormulaTime(path)
  expect_false(diaNativeFormulaOnlyChange(copy, path, stale))
  ini::write.ini(stale, path)
  write("; edited", path, append = TRUE)
  stampOmicsDaFormulaTime(path)
  expect_false(diaNativeFormulaOnlyChange(copy, path, stale))
})

test_that("N3: any changed design column, added column, sample or data value refuses a session with a record", {
  folder <- withr::local_tempdir()
  design <- data.frame(Run = c("a", "b", "c"), group = c("KO", "WT", "WT"), age = c(30, 41, 52), replicates = 1:3)
  data <- data.frame(Run = c("a", "b", "c"), Precursor.Quantity = c(1.5, 2, 3))
  write <- function(table, name) utils::write.table(table, file.path(folder, name), sep = "\t", row.names = FALSE,
    quote = FALSE)
  reset <- function() {
    write(design, "design_matrix.tab")
    write(data, "data_cln.tab")
    writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
  }
  reset()
  recorded <- list(design_matrix = design, contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"),
    project_inputs = diaProjectInputFingerprint(folder))
  expect_true(assertDIASessionDesignCurrent(recorded, folder))
  # the same content written again, rows in another order, is the same design
  write(design[3:1, ], "design_matrix.tab")
  expect_true(assertDIASessionDesignCurrent(recorded, folder))
  changes <- list(age = transform(design, age = c(31, 41, 52)), added = transform(design, site = c("x", "y", "x")),
    group = transform(design, group = c("WT", "KO", "WT")),
    sample = rbind(design, data.frame(Run = "d", group = "KO", age = 20, replicates = 4)))
  for (name in names(changes)) {
    reset()
    write(changes[[name]], "design_matrix.tab")
    expect_error(assertDIASessionDesignCurrent(recorded, folder), "design in this project",
      class = "saved_entity_conflict", info = name)
  }
  reset()
  write(transform(data, Precursor.Quantity = Precursor.Quantity * 4), "data_cln.tab")
  expect_error(assertDIASessionDesignCurrent(recorded, folder), "data table", class = "saved_entity_conflict")
  other <- recorded
  other$design_matrix$Run <- c("x", "y", "z")
  expect_error(assertDIASessionDesignCurrent(other, folder), "another project", class = "saved_entity_conflict")
})

test_that("N4/N12: a session of an earlier version opens beside its own design, however written, and is refused beside another", {
  folder <- withr::local_tempdir()
  latin <- "\xb5M"
  Encoding(latin) <- "latin1"
  design <- data.frame(Run = c("01", "02", latin), group = c("KO", "WT", "WT"), batch = c("1", "1", "2"), replicates = 1:3)
  write <- function(table, name = "design_matrix.tab", quote = FALSE) utils::write.table(table, file.path(folder, name),
    sep = "\t", row.names = FALSE, quote = quote, fileEncoding = "UTF-8")
  view <- list(design_matrix = design, contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"))
  project <- transform(design, Run = enc2utf8(Run))
  writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
  # nothing read of the data table: an unreadable one does not matter
  writeLines("\"", file.path(folder, "data_cln.tab"))
  # quotes, the technical-replicate key, and the order of rows and columns are writing, not another design
  for (written in list(list(project, FALSE), list(project, TRUE), list(transform(project, tech_rep_group = "x"), FALSE),
      list(project[3:1, rev(names(project))], FALSE))) {
    write(written[[1L]], quote = written[[2L]])
    expect_true(assertDIASessionDesignCurrent(view, folder))
    expect_length(alignDIAEarlierSessionDesign(view, folder), 1L)
  }
  refused <- function(table, words) {
    write(table)
    before <- tools::md5sum(list.files(folder, full.names = TRUE))
    expect_error(assertDIASessionDesignCurrent(view, folder), paste0("differs from the session's design in its ", words),
      fixed = TRUE, class = "saved_entity_conflict")
    expect_identical(tools::md5sum(list.files(folder, full.names = TRUE)), before)
    expect_length(list.files(folder, pattern = "^earlier_design_|^design-write-"), 0L)
  }
  refused(transform(project, Run = c("01", "new", enc2utf8(latin))), "sample names")
  refused(project[1:2, ], "sample names")
  refused(transform(project, Run = c("x", "y", "z")), "sample names")
  refused(transform(project, group = c("WT", "KO", "WT")), "groups")
  refused(transform(project, batch = c("1", "2", "2")), "column 'batch'")
  refused(project[, names(project) != "batch"], "column 'batch'")
  refused(transform(project, group = c("WT", "KO", "WT"), age = 1:3), "groups and column 'age'")
  expect_error(assertDIASessionDesignCurrent(view, folder), "make a new, empty project", fixed = TRUE)
})

test_that("N6: only result tables decide whether old results are shown, by their content", {
  expect_true(diaNativeResultOutput("da/da_proteins_x_long_annot.tsv"))
  expect_true(diaNativeResultOutput("publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.tab"))
  for (path in c("da/x.xlsx", "publication_graphs/Volcano_Plots/x.pdf", "publication_graphs/Volcano_Plots/x.png",
      "source/study_parameters.txt")) expect_false(diaNativeResultOutput(path), info = path)
})

test_that("N7: a list setting written back reads the same", {
  expect_identical(splitConfigList("pdf,png"), c("pdf", "png"))
  expect_identical(splitConfigList("c(\"pdf\", \"png\")"), c("pdf", "png"))
  expect_identical(as.numeric(splitConfigList("c(-3, 3)")), c(-3, 3))
  path <- withr::local_tempfile(fileext = ".ini")
  writeLines(c("[deAnalysisParameters]", "plots_format = pdf,png", "[plotRle]", "yaxis_limit=-3,3"), path)
  first <- readConfigFile(path, create_workers = FALSE)
  again <- withr::local_tempfile(fileext = ".ini")
  ini::write.ini(first, again)
  second <- readConfigFile(again, create_workers = FALSE)
  expect_identical(second$deAnalysisParameters$plots_format, c("pdf", "png"))
  expect_identical(second$plotRle$yaxis_limit, c(-3, 3))
})

test_that("N10: a kept file is not moved or parsed; the data table is written as before", {
  folder <- withr::local_tempdir()
  writeLines(c("Run\tgene\tn", "a\tNA\t1e+05"), file.path(folder, "data_cln.tab"))
  writeLines("Run", file.path(folder, "design_matrix.tab"))
  Sys.setFileTime(file.path(folder, "data_cln.tab"), Sys.time() - 100)
  before <- file.info(file.path(folder, "data_cln.tab"))[c("size", "mtime")]
  replaceOmicsDesignSet(folder, function(staged) writeLines("Run", file.path(staged, "design_matrix.tab")),
    keep = "data_cln.tab")
  expect_identical(file.info(file.path(folder, "data_cln.tab"))[c("size", "mtime")], before)
  expect_false(omicsDesignTableIsTheFile(NULL, NULL, folder))
  # one digest per column: the same values are the same, whatever the number's storage; one digit is not
  table <- data.frame(Run = c("a", "b"), q = c(1.66533e-16, 3.45e-23), n = c(1L, 100000L))
  mark <- function(x) omicsDesignTableMark(names(x), function(name) x[[name]])
  expect_identical(mark(table), mark(transform(table, n = as.numeric(n))))
  expect_false(identical(mark(table), mark(transform(table, q = c(1.6e-16, 3.45e-23)))))
  expect_false(identical(mark(table), mark(table[2:1, ])))
})

test_that("N9: beside a session without a record, settings the session holds are accepted without a recorded time", {
  folder <- withr::local_tempdir()
  path <- file.path(folder, "config.ini")
  copy <- file.path(withr::local_tempdir(), "config.ini")
  stale <- list(deAnalysisParameters = list(formula_string = "~ 0 + group"), filterQc = list(cutoff = 60))
  applied <- list(deAnalysisParameters = list(formula_string = "~ 0 + group"), filterQc = list(cutoff = 80))
  ini::write.ini(stale, copy)
  ini::write.ini(applied, path)
  expect_false(diaNativeFormulaOnlyChange(copy, path, applied))
  expect_true(diaNativeFormulaOnlyChange(copy, path, applied, timed = FALSE))
  expect_false(diaNativeFormulaOnlyChange(copy, path, stale, timed = FALSE))
})

test_that("N11: an earlier session's comparisons are replaced with the earlier list kept, or nothing changes", {
  folder <- withr::local_tempdir()
  design <- data.frame(Run = c("a", "b"), group = c("KO", "WT"))
  utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  view <- list(design_matrix = design, contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"))
  writeLines("groupWT-groupKO", file.path(folder, "contrast_strings.tab"))
  writeLines("data", file.path(folder, "data_cln.tab"))
  before <- tools::md5sum(list.files(folder, full.names = TRUE))
  testthat::with_mocked_bindings(
    expect_error(alignDIAEarlierSessionDesign(view, folder), "contrast_strings.tab is open",
      class = "saved_entity_conflict"),
    writeOmicsDesignContrastsFile = function(...) stop("contrast_strings.tab is open"))
  expect_identical(tools::md5sum(list.files(folder, full.names = TRUE)), before)
  expect_length(list.files(folder, pattern = "^earlier_design_|^design-write-"), 0L)
  said <- alignDIAEarlierSessionDesign(view, folder)
  expect_match(said[[2L]], "comparisons differ from the session's", fixed = TRUE)
  expect_identical(readLines(file.path(folder, "contrast_strings.tab")), "groupKO-groupWT")
  expect_identical(readLines(file.path(folder, "data_cln.tab")), "data")
  kept <- list.files(folder, pattern = "^earlier_design_", full.names = TRUE)
  expect_identical(readLines(file.path(kept, "contrast_strings.tab")), "groupWT-groupKO")
})


test_that("a later session of the project is named beside a refusal", {
  folder <- withr::local_tempdir()
  file.create(file.path(folder, "filtered_session_20260101_100000_native-export-a.msdia.tar"),
    file.path(folder, "filtered_session_20260102_100000_native-export-b.msdia.tar"))
  at <- as.POSIXct("2026-01-01 10:00:00")
  expect_match(diaNativeLaterSessionText(folder, at), "20260102_100000", fixed = TRUE)
  expect_identical(diaNativeLaterSessionText(folder, at + 86400), "")
  expect_identical(diaNativeLaterSessionText(folder, NULL), "")
})

test_that("a cut-off save that could not be undone is not undone over a newer save", {
  folder <- withr::local_tempdir()
  writeLines("old", file.path(folder, "design_matrix.tab"))
  work <- file.path(folder, "design-write-1")
  dir.create(file.path(work, "before"), recursive = TRUE)
  writeLines("very old", file.path(work, "before", "design_matrix.tab"))
  writeLines(character(), file.path(work, "moving"))
  testthat::local_mocked_bindings(recoverOmicsDesignSet = function(sourceDir) invisible(FALSE))
  replaceOmicsDesignSet(folder, function(staged) writeLines("new", file.path(staged, "design_matrix.tab")))
  expect_false(file.exists(file.path(work, "moving")))
  expect_identical(readLines(file.path(folder, "design_matrix.tab")), "new")
})

test_that("an annotation table that differs only in its lookup time is the same table", {
  one <- file.path(withr::local_tempdir(), "uniprot_dat_cln.RDS")
  two <- file.path(withr::local_tempdir(), "uniprot_dat_cln.RDS")
  table <- data.frame(Entry = c("P1", "P2"))
  attr(table, "processing_timestamp") <- as.POSIXct("2026-01-01", tz = "UTC")
  saveRDS(table, one)
  attr(table, "processing_timestamp") <- as.POSIXct("2026-02-01", tz = "UTC")
  saveRDS(table, two)
  expect_true(diaNativeSameAnnotation(one, two))
  table$Entry[[2L]] <- "P3"
  saveRDS(table, two)
  expect_false(diaNativeSameAnnotation(one, two))
})

test_that("N2: results are shown only with the formula, comparisons and thresholds they were fitted with", {
  results <- list(parameters = list(formula = "~ 0 + group", qvalue = 0.05, lfc = 0),
    contrasts = data.frame(contrasts = "groupKO-groupWT"))
  session <- list(contrasts_tbl = data.frame(contrasts = "KO-WT"),
    da_ui_params = list(q_value_threshold = 0.05, log_fold_change_cutoff = 0))
  expect_true(diaSessionResultsBelong(results, session, "~0 + group"))
  expect_false(diaSessionResultsBelong(results, session, "~ 0 + group + batch"))
  expect_false(diaSessionResultsBelong(results, session, NULL))
  other <- session
  other$da_ui_params$q_value_threshold <- 0.01
  expect_false(diaSessionResultsBelong(results, other, "~ 0 + group"))
  # results that do not record the limits they were fitted with are not taken to agree; a session without its own
  # setting takes the results' limits
  unrecorded <- results
  unrecorded$parameters$lfc <- NULL
  expect_false(diaSessionResultsBelong(unrecorded, session, "~ 0 + group"))
  unset <- session
  unset$da_ui_params <- NULL
  expect_true(diaSessionResultsBelong(results, unset, "~ 0 + group"))
  other <- session
  other$contrasts_tbl <- data.frame(contrasts = "WT-KO")
  expect_false(diaSessionResultsBelong(results, other, "~ 0 + group"))
})

test_that("a cut-off design save is reported as put back only for files that were", {
  folder <- withr::local_tempdir()
  work <- file.path(folder, "design-write-1")
  dir.create(file.path(work, "before"), recursive = TRUE)
  writeLines("manifest.json", file.path(work, "moving"))
  recovered <- recoverOmicsDesignSet(folder)
  expect_false(isTRUE(recovered))
  expect_match(attr(recovered, "unfinished"), "no earlier design files")
})

test_that("a run of the formula config.ini already holds records when, in a project of an earlier version", {
  folder <- withr::local_tempdir()
  path <- file.path(folder, "config.ini")
  archived <- withr::local_tempfile()
  first <- "~ 0 + group + replicates"
  writeLines(c("[deAnalysisParameters]", paste("formula_string =", first)), path)
  file.copy(path, archived)
  saved <- list(export_timestamp = Sys.time() - 60, da_ui_params = list(q_value_threshold = 0.05),
    config_list = list(deAnalysisParameters = list(formula_string = first)))
  args <- list(daAnalysisUI = list(formula_string = "~ 0 + group"))
  bus <- new.env()
  bus$config_list <- saved$config_list
  recordFittedDaFormula(bus, folder, first)
  expect_false(is.null(readOmicsDaFormulaTime(folder)))
  expect_identical(reopenedProtDaFormula(saved, args, folder)$formula, first)
  # the session of that version still opens beside the file, and a second run of it leaves the file as it is
  expect_true(diaNativeFormulaOnlyChange(archived, path))
  before <- readLines(path)
  recordFittedDaFormula(bus, folder, first)
  expect_identical(readLines(path), before)
})

test_that("a project without design files gets the session's own, and opens a second time", {
  folder <- withr::local_tempdir()
  design <- data.frame(Run = c("01", "02"), group = c("KO", "WT"), replicates = 1:2, tech_rep_group = c("KO_1", "WT_2"))
  view <- list(design_matrix = design, contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"),
    project_inputs = list(design = "a digest of the source project's file", contrasts = "another"))
  expect_true(assertDIASessionDesignCurrent(view, folder))
  added <- addDIAMissingSessionDesign(view, folder)
  expect_identical(basename(added), c("design_matrix.tab", "contrast_strings.tab"))
  expect_identical(diaNativeTextTable(added[[1L]])$Run, design$Run)
  expect_identical(readLines(added[[2L]]), "groupKO-groupWT")
  expect_length(list.files(folder, pattern = "^design-write-|^earlier_design_"), 0L)
  # the written files are not the ones the record was made from, but they are the session's own
  expect_true(assertDIASessionDesignCurrent(view, folder))
  expect_length(addDIAMissingSessionDesign(view, folder), 0L)
  # a design that really differs is still refused, and is not replaced
  utils::write.table(transform(design, group = c("WT", "KO")), added[[1L]], sep = "\t", row.names = FALSE, quote = FALSE)
  expect_error(assertDIASessionDesignCurrent(view, folder), "design in this project", class = "saved_entity_conflict")
  expect_length(addDIAMissingSessionDesign(view, folder), 0L)
  writeLines("groupWT-groupKO", added[[2L]])
  expect_error(assertDIASessionDesignCurrent(view, folder), "list of comparisons", class = "saved_entity_conflict")
})

# v0.9.2 guessed column types when it imported a design folder, so its session can hold the values written otherwise.
test_that("N12: numbers and true/false written otherwise than the session holds them are the same design", {
  folder <- withr::local_tempdir()
  file <- file.path(folder, "design_matrix.tab")
  runs <- c("01", "02", "03", "04")
  write <- function(design) utils::write.table(design, file, sep = "\t", row.names = FALSE, quote = FALSE)
  # the file's text of a column against the values the session holds
  holds <- function(column, text, values) {
    write(data.frame(Run = runs, group = rep(c("KO", "WT"), 2L), x = text))
    view <- list(design_matrix = data.frame(Run = runs, group = rep(c("KO", "WT"), 2L), x = values))
    different <- diaNativeDesignDifference(view, folder)
    expect_identical(diaNativeHoldsSessionDesign(view, folder), !length(different), info = column)
    different
  }
  same <- list(
    "1.0 and 1" = list(c("1.0", "2.0", "1.0", "2.0"), c(1, 2, 1, 2)),
    "0.50 and 0.5" = list(c("0.50", "1.25", "0.50", "1.25"), c(0.5, 1.25, 0.5, 1.25)),
    "100000 and 1e+05" = list(c("100000", "250000", "100000", "250000"), c(1e5, 2.5e5, 1e5, 2.5e5)),
    "T and F" = list(c("T", "F", "T", "F"), c(TRUE, FALSE, TRUE, FALSE)),
    "empty and NA" = list(c("", "", "", ""), rep(NA_character_, 4L)),
    "a date" = list(c("2026-01-02", "2026-01-03", "2026-01-02", "2026-01-03"),
      as.Date(c("2026-01-02", "2026-01-03", "2026-01-02", "2026-01-03"))),
    "numbers and text" = list(c("1.0", "a", "1.0", "b"), c("1.0", "a", "1.0", "b")),
    # v0.9.2 read these as one label, so its session cannot tell them apart
    "two labels becoming one" = list(c("1", "1.0", "2", "2.0"), c(1, 1, 2, 2)),
    "a time" = list(c("10:30", "11:45", "10:30", "11:45"),
      structure(c(37800, 42300, 37800, 42300), units = "secs", class = c("hms", "difftime"))))
  for (column in names(same)) expect_identical(holds(column, same[[column]][[1L]], same[[column]][[2L]]),
    character(), info = column)
  different <- list(
    "1 and 2" = list(c("1", "1", "1", "1"), c(2, 1, 1, 1)),
    "0.5 and 0.51" = list(c("0.5", "0.5", "0.5", "0.5"), c(0.51, 0.5, 0.5, 0.5)),
    "TRUE and FALSE" = list(c("T", "F", "T", "F"), c(FALSE, FALSE, TRUE, FALSE)),
    "a number that moved" = list(c("1.0", "2.0", "2.0", "1.0"), c(1, 2, 1, 2)),
    "numbers beside text stay text" = list(c("1.0", "a", "1.0", "b"), c("1", "a", "1", "b")),
    "another date" = list(rep("2026-01-02", 4L), as.Date(rep("2026-01-04", 4L))),
    "another time" = list(rep("10:30", 4L),
      structure(rep(37860, 4L), units = "secs", class = c("hms", "difftime"))))
  for (column in names(different)) expect_identical(holds(column, different[[column]][[1L]], different[[column]][[2L]]),
    "column 'x'", info = column)
  # a batch column is compared the same way
  write(data.frame(Run = runs, group = rep(c("KO", "WT"), 2L), batch = c("1.0", "1.0", "2.0", "2.0")))
  view <- list(design_matrix = data.frame(Run = runs, group = rep(c("KO", "WT"), 2L), batch = c(1, 1, 2, 2)))
  expect_identical(diaNativeDesignDifference(view, folder), character())
  view$design_matrix$batch <- c(1, 2, 2, 2)
  expect_identical(diaNativeDesignDifference(view, folder), "column 'batch'")
  # sample and group names are names: "01" is not "1"
  design <- data.frame(Run = runs, group = c("01", "02", "01", "02"))
  write(design)
  expect_identical(diaNativeDesignDifference(list(design_matrix = transform(design, group = c(1, 2, 1, 2))), folder),
    "groups")
  expect_identical(diaNativeDesignDifference(list(design_matrix = transform(design, Run = 1:4)), folder), "sample names")
})

test_that("N12: beside a session with a record, labels are text: 1 and 1.0 are two", {
  folder <- withr::local_tempdir()
  file <- file.path(folder, "design_matrix.tab")
  runs <- c("01", "02", "03", "04")
  write <- function(design) utils::write.table(design, file, sep = "\t", row.names = FALSE, quote = FALSE)
  design <- data.frame(Run = runs, group = rep(c("KO", "WT"), 2L), factor2 = c("1", "1", "2", "2"),
    batch = c("1", "2", "1", "2"))
  write(design)
  view <- list(design_matrix = design, project_inputs = diaProjectInputFingerprint(folder))
  expect_true(assertDIASessionDesignCurrent(view, folder))
  for (column in c("factor2", "batch")) for (rows in list(1L, which(design[[column]] == "1"))) {
    changed <- design
    changed[[column]][rows] <- "1.0"
    write(changed)
    expect_false(diaNativeHoldsSessionDesign(view, folder), info = column)
    expect_error(assertDIASessionDesignCurrent(view, folder), "design in this project", class = "saved_entity_conflict")
  }
  # a session of this version whose labels are written so opens in its own project, and beside its design written again
  labels <- data.frame(Run = runs, group = rep(c("KO", "WT"), 2L), factor2 = c("1.0", "0.50", "100000", "T"),
    batch = c("1.0", "0.50", "100000", "T"))
  write(labels)
  view <- list(design_matrix = labels, project_inputs = diaProjectInputFingerprint(folder))
  expect_true(assertDIASessionDesignCurrent(view, folder))
  view$project_inputs$design <- "a digest of another writing of the file"
  expect_true(assertDIASessionDesignCurrent(view, folder))
})

test_that("an earlier session into an empty project writes its design with the one notice of an earlier version", {
  folder <- withr::local_tempdir()
  view <- list(design_matrix = data.frame(Run = c("a", "b"), group = c("KO", "WT")),
    contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"))
  expect_true(assertDIASessionDesignCurrent(view, folder))
  expect_length(addDIAMissingSessionDesign(view, folder), 2L)
  expect_length(alignDIAEarlierSessionDesign(view, folder), 1L)
})

test_that("a project holding the session's own design opens whatever its digest, and a differing one is refused", {
  folder <- withr::local_tempdir()
  design <- data.frame(Run = c("01", "02"), group = c("KO", "WT"), replicates = 1:2, tech_rep_group = c("KO_1", "WT_2"))
  view <- list(design_matrix = design, contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"),
    project_inputs = list(design = "a digest of the source project's file", contrasts = "another"))
  file <- file.path(folder, "design_matrix.tab")
  utils::write.table(design, file, sep = "\t", row.names = FALSE, quote = FALSE)
  writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
  expect_true(assertDIASessionDesignCurrent(view, folder))
  utils::write.table(transform(design, group = c("WT", "KO")), file, sep = "\t", row.names = FALSE, quote = FALSE)
  expect_error(assertDIASessionDesignCurrent(view, folder), "design in this project", class = "saved_entity_conflict")
})
