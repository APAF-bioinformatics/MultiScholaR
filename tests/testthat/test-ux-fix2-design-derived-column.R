# `tech_rep_group` is worked out again at every save from the group and the replicate number. A saved design that enters
# the Design page (opened again, or imported) is listed as the page listed it when it was saved: without that column.

derivedColumnDesign <- function() {
  data.frame(Run = c("s1", "s2", "s3", "s4"), group = c("KO", "KO", "WT", "WT"), factor1 = c("KO", "KO", "WT", "WT"),
    factor2 = "", factor3 = "", batch = "", replicates = c(1L, 2L, 1L, 2L), tech_reps = NA_integer_,
    tech_rep_group = c("KO_1", "KO_2", "WT_1", "WT_2"), stringsAsFactors = FALSE)
}

test_that("the builder's first table holds no tech_rep_group of a saved design", {
  config <- MultiScholaR:::omicGuiConfig("lipidomics")
  assays <- list(A = data.frame(lipid_id = "x", s1 = 1, s2 = 2, s3 = 3, s4 = 4))
  state <- MultiScholaR:::buildOmicsDesignInitialState(assays, list(),
    list(lipid_id_col = "lipid_id", sample_columns = c("s1", "s2", "s3", "s4")), config,
    existingDesignMatrix = derivedColumnDesign())
  expect_identical(state$design_matrix, derivedColumnDesign()[, -9L])
})

test_that("an imported design's tech_rep_group is not listed, and the next save writes the same column", {
  adopted <- MultiScholaR:::adoptOmicsDesignImport(list(sample_names = c("s1", "s2", "s3", "s4")),
    list(design_matrix = derivedColumnDesign()))
  expect_false("tech_rep_group" %in% names(adopted$design_matrix))
  expect_identical(MultiScholaR:::buildOmicsDesignSaveDesignMatrix(adopted$design_matrix)$tech_rep_group,
    derivedColumnDesign()$tech_rep_group)
})
