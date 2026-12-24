# Repairs of the Design page from the 2026-12-24 UX audit (lane "design").

uxFix2Contrasts <- function() {
  data.frame(contrasts = "groupKO-groupWT", friendly_names = "KO_vs_WT", full_format = "KO_vs_WT=groupKO-groupWT",
    stringsAsFactors = FALSE)
}

test_that("G1-33 a design saved without comparisons leaves none to reopen", {
  payload <- module_ci_lipid_design_payload()
  source_dir <- withr::local_tempdir()
  results <- payload[c("design_matrix", "data_cln", "contrasts_tbl")]
  writeOmicsDesignArtifacts(source_dir, results, payload$column_mapping, NULL)
  path <- file.path(source_dir, "contrast_strings.tab")
  expect_identical(readLines(path), "groupKO-groupWT")
  results$contrasts_tbl <- uxFix2Contrasts()[0, ]
  writeOmicsDesignArtifacts(source_dir, results, payload$column_mapping, NULL)
  expect_null(readOmicsDesignImportContrasts(path))

  # Proteomics and the standalone applet write the same file.
  testthat::local_mocked_bindings(writeDIADesignTable = function(...) invisible(NULL),
    resolveDIAOwnedValue = function(value, owner) value)
  writeLines("groupKO-groupWT", path)
  persistProtDesignBuilderArtifacts(list(design_matrix = payload$design_matrix, contrasts_tbl = NULL,
    config_list = list()), list(), source_dir)
  expect_false(file.exists(path))
  writeLines("groupKO-groupWT", path)
  suppressMessages(writeDesignAppletResult(list(design_matrix = payload$design_matrix, contrasts_tbl = NULL), NULL,
    source_dir, file.path(source_dir, "design_matrix_results.rds")))
  expect_false(file.exists(path))
})
