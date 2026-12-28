# A saved design folder's import that fails late leaves the session as it was, and a data import leaves the files of a
# saved design alone.

test_that("a design-folder import that fails late leaves the bus as it was", {
  testthat::local_mocked_bindings(vroom = function(file, show_col_types = FALSE, ...) {
    utils::read.delim(file, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  }, .package = "vroom")
  for (omic in c("lipidomics", "metabolomics")) {
    lipid <- identical(omic, "lipidomics")
    payload <- if (lipid) module_ci_lipid_design_payload(layout = "combined") else
      module_ci_metab_design_payload(layout = "combined")
    workflow <- if (lipid) module_ci_lipid_design_workflow(payload) else module_ci_metab_design_workflow(payload)
    paths <- if (lipid) module_ci_lipid_design_paths() else module_ci_metab_design_paths()
    root <- withr::local_tempdir()
    if (lipid) module_ci_lipid_design_write_import_pack(root, payload) else
      module_ci_metab_design_write_import_pack(root, payload)
    config <- validateOmicGuiConfig(omicGuiConfig(omic))
    config$design$record_provenance <- function(...) stop("the state could not be stored")
    fields <- c("design_matrix", "data_tbl", "data_cln", "contrasts_tbl", "config_list", "column_mapping",
      "design_renames", "ruv_control_list")
    bus <- function() shiny::isolate(stats::setNames(lapply(fields, function(field) workflow[[field]]), fields))
    before <- bus()
    shiny::withReactiveDomain(omicsOwnerSession(), {
      imported <- readOmicsDesignImport(root, config, paths$source_dir)
      expect_error(commitOmicsDesignImport(workflow, imported, paths$source_dir, config), "could not be stored")
    })
    expect_identical(bus(), before, info = omic)
  }
})

test_that("a data import leaves the tables of a saved design as they are", {
  dir <- withr::local_tempdir()
  saved <- c("design_matrix.tab" = "Run\tgroup", "data_cln_a.tab" = "saved table", "assay_manifest.txt" = "a",
    "column_mapping.json" = "{}")
  for (name in names(saved)) writeLines(saved[[name]], file.path(dir, name))
  source <- file.path(withr::local_tempdir(), "new.csv")
  writeLines("new", source)
  # The saved design's own copy of the file it was imported from, under the same name, and its summary.
  dir.create(file.path(dir, "import_sources"))
  writeLines("A's file", file.path(dir, "import_sources", "assay1_new.csv"))
  writeLines("A's summary", file.path(dir, "import_summary.tab"))
  result <- writeOmicsImportArtifacts(list(b = data.frame(id = "x", s1 = 1)), list(sample_columns = "s1"),
    list(source_dir = dir), list(assay1 = source), "import_summary.tab")
  expect_true(result$written)
  for (name in names(saved)) expect_identical(readLines(file.path(dir, name)), saved[[name]], info = name)
  expect_false(file.exists(file.path(dir, "data_cln_b.tab")))
  expect_identical(readLines(file.path(dir, "import_sources", "assay1_new.csv")), "A's file")
  expect_identical(readLines(file.path(dir, "import_summary.tab")), "A's summary")
})

test_that("saving the design puts the new import's file copy and summary in with it", {
  payload <- module_ci_lipid_design_payload(layout = "combined")
  workflow <- module_ci_lipid_design_workflow(payload)
  dir <- withr::local_tempdir()
  writeLines("Run\tgroup", file.path(dir, "design_matrix.tab"))
  dir.create(file.path(dir, "import_sources"))
  writeLines("A's file", file.path(dir, "import_sources", "assay1_new.csv"))
  source <- file.path(withr::local_tempdir(), "new.csv")
  writeLines("B's file", source)
  artifacts <- writeOmicsImportArtifacts(payload$data_cln, list(sample_columns = "s1"), list(source_dir = dir),
    list(assay1 = source), "lipidomics_import_summary.tsv")
  workflow$processing_log <- list(setup_import = list(artifacts = artifacts))
  config <- validateOmicGuiConfig(omicGuiConfig("lipidomics"))
  suppressWarnings(suppressMessages(shiny::withReactiveDomain(omicsOwnerSession(),
    commitOmicsDesign(workflow, payload, dir, config))))
  expect_identical(readLines(file.path(dir, "import_sources", "assay1_new.csv")), "B's file")
  expect_true(file.exists(file.path(dir, "lipidomics_import_summary.tsv")))
  expect_false(dir.exists(artifacts$pending))
})

# A file or folder nobody can write, as on a protected or shared disk. Not for a superuser, who can.
laterUnwritable <- function(path, mode, env = parent.frame()) {
  Sys.chmod(path, mode)
  withr::defer(Sys.chmod(path, "0755"), envir = env)
  testthat::skip_if(file.access(path, 2L) == 0L, "the permissions do not stop this user")
}

test_that("a config.ini of the project's own design folder that cannot be written is not reported as written", {
  dir <- withr::local_tempdir()
  config <- file.path(dir, "config.ini")
  writeLines(c("[deAnalysisParameters]", "formula_string = ~ 0 + old"), config)
  laterUnwritable(config, "0444")
  written <- suppressWarnings(writeOmicsImportedDesignFiles(dir, file.path(dir, "design_matrix.tab"),
    data.frame(Run = "s1"), data.frame(contrasts = "a-b"),
    configList = list(deAnalysisParameters = list(formula_string = "~ 0 + group"))))
  expect_false(written)
  expect_match(readLines(config), "old", all = FALSE)
})

test_that("earlier comparisons that cannot be removed are not reported as removed", {
  dir <- withr::local_tempdir()
  writeLines("groupA-groupB", file.path(dir, "contrast_strings.tab"))
  laterUnwritable(dir, "0555")
  written <- suppressWarnings(writeOmicsImportedDesignFiles(dir, file.path(dir, "design_matrix.tab"),
    data.frame(Run = "s1"), NULL))
  expect_false(written)
  expect_true(file.exists(file.path(dir, "contrast_strings.tab")))
})

test_that("an import over a saved design says that the saved project keeps the earlier design", {
  said <- character()
  workflow <- new.env(parent = emptyenv())
  workflow$tab_status <- list(setup_import = "pending", design_matrix = "disabled")
  config <- omicGuiConfig("lipidomics")
  run <- function(artifacts) {
    workflow$processing_log <- list(setup_import = list(artifacts = artifacts))
    completeOmicImport(workflow, config, showNotification = function(ui, ...) said <<- c(said, ui))
    said[[length(said)]]
  }
  expect_identical(run(list(written = TRUE)), "Data imported successfully!")
  expect_identical(run(list(written = TRUE, pending = tempfile())), paste("Data imported successfully!",
    "The saved project keeps the earlier design and tables until you save the design again."))
})
