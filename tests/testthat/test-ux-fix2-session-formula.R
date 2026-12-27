library(testthat)

# Lipid, metabolite and RNA archives: a config.ini that differs only in a formula saved later is not a differing file.
# No question for it, it is not moved aside, and the project's newer formula stays.

# a project identity is 64 hexadecimal characters
.uxf3_identity <- strrep("a", 64L)

.uxf3_config <- function(formula, extra = "a = 1") c("[deAnalysisParameters]", paste("formula_string =", formula),
  "[other]", extra)

.uxf3_project <- function(omic, config) {
  root <- normalizePath(withr::local_tempdir(.local_envir = parent.frame()), winslash = "/")
  paths <- list(source_dir = file.path(root, "scripts", omic), da_output_dir = file.path(root, "da"))
  dir.create(paths$source_dir, recursive = TRUE)
  dir.create(paths$da_output_dir)
  writeLines(config, file.path(paths$source_dir, "config.ini"))
  writeLines(.uxf3_identity, file.path(paths$source_dir, TRX_SESSION_PROJECT_FILE))
  paths
}

.uxf3_imported <- function(formula) {
  store <- normalizePath(withr::local_tempdir(.local_envir = parent.frame()), winslash = "/")
  archived <- file.path(store, "archived-config.ini")
  writeLines(.uxf3_config(formula), archived)
  list(manager = list(.context = list(store = list(directory = store))),
    dependencies = list(list(destination = "source/config.ini", path = archived)))
}

.uxf3_bus <- function() list(state_manager = structure(list(getHistory = function() list("initial", "normalised"),
  .context = list(head = list(entity_id = "x"), trx_saved_generation = "x")), class = "DIAStateAdapter"))

for (omic in c("lipidomics", "metabolomics", "transcriptomics")) local({
  omic <- omic
  later <- c(.uxf3_config("~ group + 0"), "; formula saved: 2026-12-26T10:00:00+1100")

  test_that(paste(omic, "- a formula saved after the session asks nothing and stays"), {
    paths <- .uxf3_project(omic, later)
    imported <- .uxf3_imported("~ 0 + group")
    metadata <- list(project_identity = .uxf3_identity, config_list = list())
    expect_identical(trxSessionLoadRule(imported, metadata, .uxf3_bus(), paths), "load")
    for (replace in c(FALSE, TRUE)) {
      restored <- restoreTrxSessionFiles(imported, paths, replace = replace, omic_type = omic)
      expect_identical(restored$moved, 0L)
      expect_identical(readLines(file.path(paths$source_dir, "config.ini")), later)
    }
  })

  test_that(paste(omic, "- another difference in config.ini is still asked about"), {
    paths <- .uxf3_project(omic, c(.uxf3_config("~ group + 0", "a = 2"), "; formula saved: 2026-12-26T10:00:00+1100"))
    metadata <- list(project_identity = .uxf3_identity, config_list = list())
    expect_identical(trxSessionLoadRule(.uxf3_imported("~ 0 + group"), metadata, .uxf3_bus(), paths), "confirm")
  })
})
