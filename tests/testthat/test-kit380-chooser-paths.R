# KIT-380: every file and folder chooser takes a typed or pasted path through one resolver, and the user's home folder
# leads every chooser's places. These tests need functions and input ids that do not exist on the base commit.

kit380Norm <- function(path) normalizePath(path, winslash = "/", mustWork = FALSE)

kit380File <- function(ext) {
  path <- tempfile(fileext = ext)
  writeLines("x", path)
  path
}

# The app's mode: shinyFiles choosers, not the test-mode text boxes.
kit380AppMode <- function(env = parent.frame()) {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false", .local_envir = env)
  withr::local_options(multischolar.test_mode = FALSE, .local_envir = env)
}

# The notifications and the path-box updates of a run (shiny's functions mocked in the caller).
kit380Capture <- function(env = parent.frame()) {
  seen <- new.env(parent = emptyenv())
  seen$notes <- character()
  seen$updates <- list()
  testthat::local_mocked_bindings(
    showNotification = function(ui, ..., type = "default") {
      seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " "))
      invisible(NULL)
    },
    updateTextInput = function(session, inputId, label = NULL, value = NULL, placeholder = NULL) {
      seen$updates[[length(seen$updates) + 1L]] <- list(id = inputId, value = value)
      invisible(NULL)
    },
    .package = "shiny", .env = env)
  seen
}

kit380Exists <- function(file = TRUE, dir = FALSE) {
  list(fileExistsFn = function(p) file, dirExistsFn = function(p) dir)
}

# ------------------------------------------------------------------------------------------------
# The resolver
# ------------------------------------------------------------------------------------------------

test_that("KIT-380 the resolver trims spaces and the quotes Copy as path adds", {
  asked <- NULL
  res <- resolveChooserPath("  \"C:\\Users\\me\\My Data\\a.tsv\"  ", "file", "tsv", windows = TRUE,
    fileExistsFn = function(p) {
      asked <<- p
      TRUE
    }, dirExistsFn = function(p) FALSE)
  expect_true(res$ok)
  expect_identical(asked, res$path)
  expect_false(grepl("\"", res$path, fixed = TRUE))
  expect_identical(trimws(res$path), res$path)
  expect_match(res$path, "My Data", fixed = TRUE)

  file <- kit380File(".tsv")
  spaced <- resolveChooserPath(paste0("   ", file, "   "), "file", "tsv", windows = FALSE)
  expect_true(spaced$ok)
  expect_identical(spaced$path, kit380Norm(file))
})

test_that("KIT-380 the resolver expands ~ to the Home folder, on Windows too", {
  home <- resolveChooserPath("~", "dir", windows = FALSE)
  expect_true(home$ok)
  expect_identical(home$path, kit380Norm(as.character(fs::path_home())))
  expect_identical(as.character(fs::path_expand("~")), as.character(fs::path_home()))
  expect_identical(chooserVolumesWithHome(c(Computer = "/"), home = fs::path_home())[["Home"]],
    as.character(fs::path_expand("~")))

  windows <- resolveChooserPath("~/Documents/a.tsv", "file", "tsv", windows = TRUE,
    pathExpandFn = function(p) sub("^~", "C:/Users/me", p), fileExistsFn = function(p) TRUE,
    dirExistsFn = function(p) FALSE)
  expect_true(windows$ok)
  expect_identical(windows$path, "C:/Users/me/Documents/a.tsv")
})

test_that("KIT-380 the resolver refuses a path that is not complete (fs::is_absolute_path would accept two of them)", {
  # Why fs::is_absolute_path is not used on Windows: it accepts a drive-relative and a rooted-without-drive path (fs 2.1.0).
  expect_true(fs::is_absolute_path("C:x"))
  expect_true(fs::is_absolute_path("\\x"))
  for (path in c("data/x.tsv", "x.tsv", "./x.tsv")) {
    res <- resolveChooserPath(path, "file", windows = FALSE)
    expect_false(res$ok)
    expect_match(res$message, "full path", fixed = TRUE)
  }
  for (path in c("data\\x.tsv", "C:x", "\\x", "x.tsv")) {
    res <- resolveChooserPath(path, "file", windows = TRUE, fileExistsFn = function(p) TRUE,
      dirExistsFn = function(p) FALSE)
    expect_false(res$ok)
    expect_match(res$message, "full path", fixed = TRUE)
  }
})

test_that("KIT-380 the resolver accepts a UNC path and a path with spaces on Windows", {
  for (path in c("\\\\server\\share\\a.tsv", "//server/share/a.tsv", "D:\\My Files\\a b.tsv", "D:/My Files/a b.tsv")) {
    res <- resolveChooserPath(path, "file", "tsv", windows = TRUE, fileExistsFn = function(p) TRUE,
      dirExistsFn = function(p) FALSE)
    expect_true(res$ok, info = path)
  }
  folder <- file.path(tempdir(), "kit380 folder with spaces")
  dir.create(folder, showWarnings = FALSE)
  expect_true(resolveChooserPath(folder, "dir", windows = FALSE)$ok)
})

test_that("KIT-380 the resolver applies each chooser's file types", {
  families <- list(
    checkpoint = "tar",
    da_session = c("tar", "rds"),
    fasta = c("fasta", "fa", "faa"),
    feature_table = c("tsv", "tab", "txt", "csv", "xlsx", "parquet")
  )
  for (name in names(families)) {
    wrong <- kit380File(".xyz")
    refused <- resolveChooserPath(wrong, "file", families[[name]], windows = FALSE)
    expect_false(refused$ok, info = name)
    expect_match(refused$message, "takes", fixed = TRUE)
    right <- kit380File(paste0(".", toupper(families[[name]][[1L]])))
    expect_true(resolveChooserPath(right, "file", families[[name]], windows = FALSE)$ok, info = name)
  }
  expect_true(resolveChooserPath(kit380File(".msdia.tar"), "file", "tar", windows = FALSE)$ok)
})

test_that("KIT-380 the resolver names a missing path and tells a folder from a file", {
  missing <- file.path(tempdir(), "kit380-missing.tsv")
  res <- resolveChooserPath(missing, "file", "tsv", windows = FALSE)
  expect_false(res$ok)
  expect_match(res$message, "kit380-missing.tsv", fixed = TRUE)

  folder_for_file <- resolveChooserPath(tempdir(), "file", "tsv", windows = FALSE)
  expect_false(folder_for_file$ok)
  expect_match(folder_for_file$message, "is a folder", fixed = TRUE)

  file_for_folder <- resolveChooserPath(kit380File(".tsv"), "dir", windows = FALSE)
  expect_false(file_for_folder$ok)
  expect_match(file_for_folder$message, "is a file", fixed = TRUE)
})

test_that("KIT-380 a missing Windows path of 260 characters or more gets the length sentence", {
  long <- paste0("C:\\", strrep("a", 260), ".tsv")
  res <- resolveChooserPath(long, "file", "tsv", windows = TRUE, fileExistsFn = function(p) FALSE,
    dirExistsFn = function(p) FALSE)
  expect_false(res$ok)
  expect_match(res$message, "260 characters", fixed = TRUE)
  short <- resolveChooserPath("C:\\a\\b.tsv", "file", "tsv", windows = TRUE, fileExistsFn = function(p) FALSE,
    dirExistsFn = function(p) FALSE)
  expect_false(short$ok)
  expect_false(grepl("260", short$message, fixed = TRUE))
})

# ------------------------------------------------------------------------------------------------
# The roots
# ------------------------------------------------------------------------------------------------

test_that("KIT-380 Home leads the default places, and an injected list is left as given", {
  with_home <- chooserVolumesWithHome(c(Computer = "/", Home = "/old"), home = "/home/u")
  expect_identical(names(with_home), c("Home", "Computer"))
  expect_identical(with_home[["Home"]], "/home/u")

  expect_identical(names(omicsDesignImportVolumes(NULL, list(base_dir = tempdir())))[1:2],
    c("Project Base Dir", "Home"))
  expect_identical(names(omicsDesignImportVolumes(NULL, list(base_dir = NULL)))[[1L]], "Home")
  expect_identical(names(omicsDesignImportVolumes(c(Home = "/project/home"), list(base_dir = tempdir()))),
    c("Project Base Dir", "Home"))

  expect_identical(names(resolveProtImportShinyFileVolumes(getVolumes = function() function() c(Computer = "/"))),
    c("Home", "Computer"))
  expect_identical(resolveProtImportShinyFileVolumes(volumes = c(Own = "/x")), c(Own = "/x"))

  boot <- initializeProtDesignImportBootstrap(input = list(), session = NULL,
    experimentPaths = list(base_dir = tempdir()), volumes = NULL, dirChooseFn = function(...) NULL,
    fileChooseFn = function(...) NULL, getVolumesFn = function() function() c(Computer = "/"),
    logInfo = function(...) NULL)
  expect_identical(names(boot$resolvedVolumes), c("Project Base Dir", "Home", "Computer"))
})

# ------------------------------------------------------------------------------------------------
# The path box: one state for Browse and typing
# ------------------------------------------------------------------------------------------------

kit380TypedModule <- function(id) {
  shiny::moduleServer(id, function(input, output, session) {
    accepted <- shiny::reactiveVal(NULL)
    sync <- registerChooserTypedPath(input, session, "box", "file", "tsv", current = accepted, accept = accepted)
  })
}

test_that("KIT-380 a typed path sets the state, a refused one leaves it and the box goes back", {
  kit380AppMode()
  seen <- kit380Capture()
  good <- kit380File(".tsv")
  shiny::testServer(kit380TypedModule, {
    session$setInputs(box = "")
    expect_null(accepted())
    session$setInputs(box = good)
    expect_identical(accepted(), kit380Norm(good))
    expect_identical(seen$updates[[length(seen$updates)]]$value, kit380Norm(good))
    session$setInputs(box = "relative/x.tsv")
    expect_identical(accepted(), kit380Norm(good))
    expect_length(seen$notes, 1L)
    expect_match(seen$notes[[1L]], "full path", fixed = TRUE)
    expect_identical(seen$updates[[length(seen$updates)]]$value, kit380Norm(good))
    session$setInputs(box = kit380File(".xyz"))
    expect_identical(accepted(), kit380Norm(good))
    expect_length(seen$notes, 2L)
  })
})

test_that("KIT-380 the box's text is taken when it is asked for, without waiting for the observer", {
  seen <- kit380Capture()
  state <- new.env(parent = emptyenv())
  file <- kit380File(".tsv")
  taken <- NULL
  ok <- syncChooserTypedPath(file, state, current = function() taken, accept = function(p) taken <<- p, "file", "tsv",
    session = NULL, typedId = "box")
  expect_true(ok)
  expect_identical(taken, kit380Norm(file))
  refused <- syncChooserTypedPath("relative.tsv", state, current = function() taken,
    accept = function(p) taken <<- p, "file", "tsv", session = NULL, typedId = "box")
  expect_false(refused)
  expect_identical(taken, kit380Norm(file))
})

# ------------------------------------------------------------------------------------------------
# The consumers
# ------------------------------------------------------------------------------------------------

test_that("KIT-380 the proteomics import takes a typed path for each of its five files", {
  kit380AppMode()
  seen <- kit380Capture()
  module <- function(id) {
    shiny::moduleServer(id, function(input, output, session) {
      local_data <- createProtImportLocalData()
      registerProtImportShinyFileInputs(input, output, session, local_data, volumes = c(Home = tempdir()),
        registerChooserFn = function(...) invisible(NULL))
    })
  }
  specs <- list(
    list(box = "search_results_typed", ext = ".tsv", field = "search_results_file", out = "search_results_path"),
    list(box = "fasta_file_typed", ext = ".fasta", field = "fasta_file_path", out = "fasta_file_path"),
    list(box = "uniprot_mapping_typed", ext = ".tab", field = "uniprot_mapping_file", out = "uniprot_mapping_path"),
    list(box = "uniparc_mapping_typed", ext = ".txt", field = "uniparc_mapping_file", out = "uniparc_mapping_path"),
    list(box = "config_file_typed", ext = ".ini", field = "config_file_path", out = "config_file_path"))
  for (spec in specs) {
    file <- kit380File(spec$ext)
    wrong <- kit380File(".xyz")
    shiny::testServer(module, {
      inputs <- list()
      inputs[[spec$box]] <- file
      do.call(session$setInputs, inputs)
      expect_identical(shiny::isolate(local_data[[spec$field]]), kit380Norm(file), info = spec$box)
      expect_identical(output[[spec$out]], kit380Norm(file), info = spec$box)
      inputs[[spec$box]] <- wrong
      do.call(session$setInputs, inputs)
      expect_identical(shiny::isolate(local_data[[spec$field]]), kit380Norm(file), info = spec$box)
    })
  }
  expect_length(seen$notes, length(specs))
})

test_that("KIT-380 Browse fills the proteomics import's path box", {
  seen <- kit380Capture()
  picked <- handleProtImportShinyFileSelection("token", c(Home = tempdir()), shiny::reactiveValues(), "field",
    new.env(parent = emptyenv()), "out", parseFilePaths = function(volumes, selection, ...) {
      data.frame(datapath = "/tmp/import/report.tsv", stringsAsFactors = FALSE)
    }, renderText = function(x) x, session = "the-session", typedId = "search_results_typed")
  expect_identical(picked, "/tmp/import/report.tsv")
  expect_identical(seen$updates[[1L]], list(id = "search_results_typed", value = "/tmp/import/report.tsv"))
})

test_that("KIT-380 the production import panels carry a path box that takes the path on Enter or leaving it", {
  kit380AppMode()
  html <- paste(as.character(protImportPanelUi(shiny::NS("p"), omicGuiConfig("proteomics"))), collapse = "\n")
  for (id in c("search_results", "fasta_file", "uniprot_mapping", "uniparc_mapping", "config_file")) {
    expect_match(html, paste0("p-", id, "_typed"), fixed = TRUE)
  }
  expect_match(html, "data-update-on=\"blur\"", fixed = TRUE)
  expect_match(html, "Or type or paste the full path", fixed = TRUE)
  panel <- paste(as.character(omicImportAssayPanel(shiny::NS("f"), omicGuiConfig("lipidomics")$import, "assay1",
    "Assay Name", "x", NULL, TRUE)), collapse = "\n")
  expect_match(panel, "f-assay1_typed", fixed = TRUE)
  withr::local_options(multischolar.test_mode = TRUE)
  test_html <- paste(as.character(protImportPanelUi(shiny::NS("p"), omicGuiConfig("proteomics"))), collapse = "\n")
  expect_false(grepl("_typed", test_html, fixed = TRUE))
})

test_that("KIT-380 the feature-table import sets what Browse sets from a typed path, and refuses a bad one", {
  kit380AppMode()
  seen <- kit380Capture()
  seen$previews <- character()
  testthat::local_mocked_bindings(
    omicImportFeatureTablePreview = function(path, config, ...) {
      seen$previews <- c(seen$previews, path)
      list(headers = c("a", "b"), detected_format = "custom", format_confidence = 1,
        import_result = list(sample_columns = "b"), assay_data = data.frame(a = "x", b = 1),
        updates = list(id = list(choices = "a", selected = "a"), annotation = list(choices = "b", selected = "b")))
    })
  testthat::local_mocked_bindings(shinyFileChoose = function(...) invisible(NULL), .package = "shinyFiles")
  file <- kit380File(".tsv")
  shiny::testServer(function(input, output, session) {
    omicImportFeatureTableServer(input, output, session, workflow_data = shiny::reactiveValues(),
      experiment_paths = list(), volumes = c(Home = tempdir()), config = omicGuiConfig("lipidomics"),
      complete = function(...) NULL)
  }, {
    session$setInputs(assay1_typed = file)
    expect_identical(output$assay1_path, kit380Norm(file))
    expect_identical(seen$previews, kit380Norm(file))
    session$setInputs(assay1_typed = "relative.tsv")
    expect_identical(seen$previews, kit380Norm(file))
    expect_identical(output$assay1_path, kit380Norm(file))
    expect_length(seen$notes, 1L)
    session$setInputs(assay1_typed = kit380File(".xyz"))
    expect_length(seen$notes, 2L)
    expect_identical(seen$updates[[length(seen$updates)]]$value, kit380Norm(file))
  })
})

kit380WideModule <- function(id) {
  shiny::moduleServer(id, function(input, output, session) {
    registerOmicsDesignFeatureImport(input, output, session, workflow_data = list(),
      experiment_paths = list(base_dir = tempdir()), volumes = c(Home = tempdir()), qc_trigger = NULL,
      config = omicGuiConfig("lipidomics"))
  })
}

test_that("KIT-380 the wide Import Existing Design uses the typed folder, in its path output and at the Import click", {
  kit380AppMode()
  seen <- kit380Capture()
  seen$imports <- character()
  testthat::local_mocked_bindings(shinyDirChoose = function(...) invisible(NULL), .package = "shinyFiles")
  testthat::local_mocked_bindings(
    runOmicsDesignImport = function(workflowData, experimentPaths, importPath, ...) {
      seen$imports <- c(seen$imports, importPath)
      invisible(NULL)
    })
  first <- file.path(tempdir(), "kit380-first")
  second <- file.path(tempdir(), "kit380-second")
  dir.create(first, showWarnings = FALSE)
  dir.create(second, showWarnings = FALSE)
  shiny::testServer(kit380WideModule, {
    session$setInputs(import_dir_typed = first)
    expect_identical(output$import_dir_path, kit380Norm(first))
    session$setInputs(confirm_import = 1L)
    expect_identical(seen$imports, kit380Norm(first))
    # A path pasted and Import clicked in the same flush: the click uses the pasted folder.
    session$setInputs(import_dir_typed = second, confirm_import = 2L)
    expect_identical(seen$imports, kit380Norm(c(first, second)))
    expect_identical(output$import_dir_path, kit380Norm(second))
    # A refused folder imports nothing.
    session$setInputs(import_dir_typed = "relative/folder", confirm_import = 3L)
    expect_identical(seen$imports, kit380Norm(c(first, second)))
  })
})

test_that("KIT-380 the wide Import Existing Design modal carries the path box in the app and not in test mode", {
  config <- omicGuiConfig("lipidomics")
  ns <- shiny::NS("design")
  app <- paste(as.character(buildOmicsDesignImportModal(ns, config, testMode = FALSE)), collapse = "\n")
  expect_match(app, "design-import_dir_typed", fixed = TRUE)
  test <- paste(as.character(buildOmicsDesignImportModal(ns, config, testMode = TRUE)), collapse = "\n")
  expect_false(grepl("import_dir_typed", test, fixed = TRUE))
})

test_that("KIT-380 the proteomics Import Existing Design uses the typed folder and FASTA at every reader", {
  kit380AppMode()
  seen <- kit380Capture()
  seen$calls <- list()
  module <- function(id) {
    shiny::moduleServer(id, function(input, output, session) {
      boot <- initializeProtDesignImportBootstrap(input, session, list(base_dir = tempdir()),
        volumes = function() c(Home = tempdir()), dirChooseFn = function(...) NULL, fileChooseFn = function(...) NULL)
      registerProtDesignImportModalShell(input, output, session, boot$resolvedVolumes, boot$importFastaPath,
        importDirState = boot$importDirState)
      registerProtDesignImportConfirmationObserver(input, boot$resolvedVolumes, boot$importFastaPath,
        workflowData = list(), experimentPaths = list(), session = session, importDirState = boot$importDirState,
        removeModalFn = function() NULL,
        runImportObserverShell = function(...) seen$calls[[length(seen$calls) + 1L]] <- list(...))
    })
  }
  folder <- file.path(tempdir(), "kit380-prot-folder")
  other <- file.path(tempdir(), "kit380-prot-other")
  dir.create(folder, showWarnings = FALSE)
  dir.create(other, showWarnings = FALSE)
  writeLines(">x", file.path(folder, "found.fasta"))
  fasta <- kit380File(".fa")
  shiny::testServer(module, {
    session$setInputs(import_dir_typed = folder)
    expect_identical(output$import_dir_path, kit380Norm(folder))
    expect_identical(output$fasta_detection_status, "[OK] Found FASTA file: found.fasta")
    session$setInputs(import_fasta_typed = fasta)
    expect_identical(boot$importFastaPath(), kit380Norm(fasta))
    expect_identical(output$import_fasta_file_path, kit380Norm(fasta))
    session$setInputs(confirm_import = 1L)
    expect_identical(seen$calls[[1L]]$importPath, kit380Norm(folder))
    expect_identical(seen$calls[[1L]]$selectedFastaPath, kit380Norm(fasta))
    # Pasted and clicked in the same flush: the click uses the pasted folder.
    session$setInputs(import_dir_typed = other, confirm_import = 2L)
    expect_identical(seen$calls[[2L]]$importPath, kit380Norm(other))
    # A refused folder imports nothing, and a refused FASTA keeps the earlier one.
    session$setInputs(import_dir_typed = "relative/folder", confirm_import = 3L)
    expect_length(seen$calls, 2L)
    session$setInputs(import_fasta_typed = kit380File(".xyz"))
    expect_identical(boot$importFastaPath(), kit380Norm(fasta))
  })
  testthat::local_mocked_bindings(parseDirPath = function(roots, selection) kit380Norm(other), .package = "shinyFiles")
  shiny::testServer(module, {
    session$setInputs(import_dir = "token")
    expect_identical(output$import_dir_path, kit380Norm(other))
    expect_identical(seen$updates[[length(seen$updates)]], list(id = "import_dir_typed", value = kit380Norm(other)))
  })
})

test_that("KIT-380 the peptide checkpoint opens the typed file, and a refused path opens nothing", {
  kit380AppMode()
  seen <- kit380Capture()
  seen$opened <- character()
  testthat::local_mocked_bindings(shinyFileChoose = function(...) invisible(NULL), .package = "shinyFiles")
  testthat::local_mocked_bindings(
    openDIAPeptideCheckpoint = function(path, ...) {
      seen$opened <- c(seen$opened, path)
      "peptide_state"
    })
  testthat::local_mocked_bindings(updateTabsetPanel = function(...) invisible(NULL), .package = "shiny")
  workflow_data <- shiny::reactiveValues(native_session_restored = NULL, tab_status = list())
  module <- function(id) {
    shiny::moduleServer(id, function(input, output, session) {
      protPeptideCheckpointServer(input, output, session,
        list(workflow_data = workflow_data, experiment_paths = list(), qc_trigger = function(...) NULL))
    })
  }
  archive <- kit380File(".tar")
  shiny::testServer(module, {
    session$setInputs(peptide_checkpoint_typed = "relative.tar", open_peptide_checkpoint = 1L)
    expect_length(seen$opened, 0L)
    session$setInputs(peptide_checkpoint_typed = archive, open_peptide_checkpoint = 2L)
    expect_identical(seen$opened, kit380Norm(archive))
  })
})

test_that("KIT-380 the DA saved session reads the typed file, and a refused path loads nothing", {
  kit380AppMode()
  seen <- kit380Capture()
  seen$loaded <- character()
  testthat::local_mocked_bindings(shinyFileChoose = function(...) invisible(NULL), .package = "shinyFiles")
  testthat::local_mocked_bindings(
    withProgress = function(expr, ...) expr,
    incProgress = function(...) invisible(NULL),
    .package = "shiny")
  testthat::local_mocked_bindings(
    withDIAStateScope = function(manager, fn) fn(),
    getDIAActiveManager = function() NULL,
    resolveDIAOwnedExport = function(manager, path) {
      seen$loaded <- c(seen$loaded, path)
      stop("stop after reading the path")
    })
  asked <- character()
  testthat::local_mocked_bindings(showModal = function(ui, ...) asked <<- c(asked, as.character(ui)),
    removeModal = function(...) invisible(NULL), .package = "shiny")
  module <- function(id) {
    shiny::moduleServer(id, function(input, output, session) {
      da_server_load_session_handler(input, output, session, da_data = shiny::reactiveValues(),
        workflow_data = shiny::reactiveValues(state_manager = NULL),
        experiment_paths = list(source_dir = tempdir()))
    })
  }
  session_file <- kit380File(".rds")
  shiny::testServer(module, {
    session$setInputs(session_archive_typed = "relative.rds", load_filtered_session = 1L)
    expect_length(seen$loaded, 0L)
    # The made-up file records no project that can be read, so the app asks before it loads; answered here.
    session$setInputs(session_archive_typed = session_file, load_filtered_session = 2L)
    expect_length(seen$loaded, 0L)
    expect_match(asked, "It could not be checked whether this saved data belongs to this project", all = FALSE,
      fixed = TRUE)
    session$setInputs(confirm_load_session = 1L)
    expect_identical(seen$loaded, kit380Norm(session_file))
  })
})

test_that("KIT-380 a refused path entered again after its cause is fixed is taken, with no path accepted before", {
  kit380AppMode()
  seen <- kit380Capture()
  later <- tempfile(fileext = ".tsv")
  shiny::testServer(kit380TypedModule, {
    session$setInputs(box = later)
    expect_null(accepted())
    expect_length(seen$notes, 1L)
    session$setInputs(box = "")
    writeLines("x", later)
    session$setInputs(box = later)
    expect_identical(accepted(), kit380Norm(later))
  })
})

test_that("KIT-380 the proteomics Import Existing Design takes the same FASTA again after the window is reopened", {
  kit380AppMode()
  seen <- kit380Capture()
  testthat::local_mocked_bindings(showModal = function(ui, ...) invisible(NULL), .package = "shiny")
  module <- function(id) {
    shiny::moduleServer(id, function(input, output, session) {
      boot <- initializeProtDesignImportBootstrap(input, session, list(base_dir = tempdir()),
        volumes = function() c(Home = tempdir()), dirChooseFn = function(...) NULL, fileChooseFn = function(...) NULL)
      registerProtDesignImportModalShell(input, output, session, boot$resolvedVolumes, boot$importFastaPath,
        importDirState = boot$importDirState)
    })
  }
  fasta <- kit380File(".fasta")
  shiny::testServer(module, {
    session$setInputs(import_fasta_typed = fasta)
    expect_identical(boot$importFastaPath(), kit380Norm(fasta))
    # Opening the window clears the FASTA; the new box starts empty and the same FASTA is pasted again.
    session$setInputs(show_import_modal = 1L)
    expect_null(boot$importFastaPath())
    session$setInputs(import_fasta_typed = "")
    session$setInputs(import_fasta_typed = fasta)
    expect_identical(boot$importFastaPath(), kit380Norm(fasta))
  })
})
