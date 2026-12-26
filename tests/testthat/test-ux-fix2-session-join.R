library(testthat)

# What opening tolerates is never moved aside by a session load: a formula saved later, and an annotation looked up
# again. And every omic's session records the design's renames; one without them is unknown.

.uxj_project <- function(config, extra = character()) {
  root <- normalizePath(withr::local_tempdir(.local_envir = parent.frame()), winslash = "/")
  paths <- list(source_dir = file.path(root, "scripts"), protein_qc_dir = file.path(root, "protein_qc"),
    peptide_qc_dir = file.path(root, "peptide_qc"), da_output_dir = file.path(root, "da"))
  for (path in paths) dir.create(path)
  writeLines(config, file.path(paths$source_dir, "config.ini"))
  paths
}

.uxj_imported <- function(files) {
  store <- normalizePath(withr::local_tempdir(.local_envir = parent.frame()), winslash = "/")
  list(manager = list(.context = list(store = list(directory = store))),
    dependencies = lapply(names(files), function(name) list(destination = name, path = files[[name]])))
}

.uxj_open <- function() {
  structure(list(getHistory = function() list("initial", "normalised"),
    .context = list(head = list(entity_id = "x"), trx_saved_generation = "x")), class = "DIAStateAdapter")
}

.uxj_config <- function(formula, extra = "a = 1") c("[deAnalysisParameters]", paste("formula_string =", formula),
  "[other]", extra)

test_that("a formula saved after the session stays in the project, and the load asks nothing", {
  later <- c(.uxj_config("~ group + 0"), "; formula saved: 2026-12-26T10:00:00+1100")
  paths <- .uxj_project(later)
  archived <- withr::local_tempfile(fileext = ".ini")
  writeLines(.uxj_config("~ 0 + group"), archived)
  result <- protRestoreSessionFiles(.uxj_imported(list("source/config.ini" = archived)), list(), .uxj_open(), paths,
    own = TRUE)
  expect_null(result$aside)
  expect_identical(readLines(file.path(paths$source_dir, "config.ini")), later)
  expect_false(dir.exists(file.path(paths$source_dir, "replaced_by_session_load")))
})

test_that("another difference in config.ini is still asked about", {
  later <- c(.uxj_config("~ group + 0", "a = 2"), "; formula saved: 2026-12-26T10:00:00+1100")
  paths <- .uxj_project(later)
  archived <- withr::local_tempfile(fileext = ".ini")
  writeLines(.uxj_config("~ 0 + group"), archived)
  expect_error(protRestoreSessionFiles(.uxj_imported(list("source/config.ini" = archived)), list(), .uxj_open(), paths,
    own = TRUE), class = "prot_session_confirm")
  expect_identical(readLines(file.path(paths$source_dir, "config.ini")), later)
})

test_that("an annotation that differs only in when it was looked up stays in the project", {
  paths <- .uxj_project(.uxj_config("~ 0 + group"))
  target <- file.path(paths$source_dir, "uniprot_dat_cln.RDS")
  saveRDS(structure(data.frame(Entry = "P1"), processing_timestamp = 2), target)
  archived <- withr::local_tempfile(fileext = ".RDS")
  saveRDS(structure(data.frame(Entry = "P1"), processing_timestamp = 1), archived)
  before <- readRDS(target)
  result <- protRestoreSessionFiles(.uxj_imported(list("source/uniprot_dat_cln.RDS" = archived)), list(), .uxj_open(),
    paths, own = TRUE)
  expect_null(result$aside)
  expect_identical(readRDS(target), before)
})

test_that("every omic's session carries the design's rename record", {
  for (omic in c("transcriptomics", "lipidomics", "metabolomics")) {
    expect_true("design_renames" %in% trxSessionBusFields(omic))
  }
})
