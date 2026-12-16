# KIT-443 PRE-1: the test-features setting also switches on the reference mapping, for the session only.
library(testthat)

test_that("without the variable no option is set and nothing is reported (shipped default off)", {
    withr::local_envvar(MULTISCHOLAR_TEST_FEATURES = NA)
    withr::local_options(MultiScholaR.reference_mapping = NULL, MultiScholaR.ruv_design_panel = NULL)
    expect_null(applyTestFeatureOptions())
    expect_null(getOption("MultiScholaR.reference_mapping"))
    expect_false(referenceMappingEnabled())
})

test_that("a value other than 1 does not switch anything on", {
    withr::local_envvar(MULTISCHOLAR_TEST_FEATURES = "0")
    withr::local_options(MultiScholaR.reference_mapping = NULL, MultiScholaR.ruv_design_panel = NULL)
    expect_null(applyTestFeatureOptions())
    expect_false(referenceMappingEnabled())
})

test_that("with MULTISCHOLAR_TEST_FEATURES=1 the reference mapping and the RUV design panel are on and reported", {
    withr::local_envvar(MULTISCHOLAR_TEST_FEATURES = "1")
    withr::local_options(MultiScholaR.reference_mapping = NULL, MultiScholaR.ruv_design_panel = NULL)
    reported <- applyTestFeatureOptions()
    expect_true(reported$reference_mapping)
    expect_true(reported$ruv_design_panel)
    expect_identical(reported$variable, "MULTISCHOLAR_TEST_FEATURES")
    expect_true(referenceMappingEnabled())
})

test_that("the shipped gate default is FALSE when the option is unset", {
    withr::local_options(MultiScholaR.reference_mapping = NULL)
    expect_false(referenceMappingEnabled())
})

test_that("entry.R reports through the package function", {
    entry <- file.path(testthat::test_path("..", ".."), "packaging", "electron", "entry.R")
    skip_if_not(file.exists(entry))
    expect_true(any(grepl("applyTestFeatureOptions()", readLines(entry), fixed = TRUE)))
})
