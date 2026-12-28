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
  result <- writeOmicsImportArtifacts(list(b = data.frame(id = "x", s1 = 1)), list(sample_columns = "s1"),
    list(source_dir = dir), list(assay1 = source), "import_summary.tab")
  expect_true(result$written)
  for (name in names(saved)) expect_identical(readLines(file.path(dir, name)), saved[[name]], info = name)
  expect_false(file.exists(file.path(dir, "data_cln_b.tab")))
  expect_true(file.exists(file.path(dir, "import_sources", "assay1_new.csv")))
  expect_true(file.exists(file.path(dir, "import_summary.tab")))
})

test_that("a file of the project's own design folder that cannot be written is said, not thrown", {
  dir <- withr::local_tempdir()
  testthat::local_mocked_bindings(writeOmicsDaFormulaIni = function(...) stop("the disk is full"))
  expect_false(writeOmicsImportedDesignFiles(dir, file.path(dir, "design_matrix.tab"), data.frame(Run = "s1"),
    data.frame(contrasts = "a-b"), configList = list()))
})
