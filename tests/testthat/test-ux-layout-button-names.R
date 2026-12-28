# The next line names buttons. A name it writes out itself (not `{button}`, which the page hands over) must be on a
# button of the app, in the file that draws it.
library(testthat)

# The words the next line writes, and the file whose button (or heading) carries words that begin with them.
layoutNamedButtons <- list("Start Analysis" = "app_server.R", "Save Design" = "mod_omic_design_builder.R",
    "Undo" = "mod_omic_qc_tabs.R", "Skip" = "mod_omic_norm_panels.R", "Apply" = "mod_omic_norm_panels.R",
    "Compute RUV-III Covariates" = "mod_prot_norm_observer_helpers.R", "Run RUVIII Export" = "utils_omic_gui_config.R",
    "Save Workflow Arguments" = "mod_omic_summary.R", "Import selected data" = "utils_integration_gui.R",
    "Confirm this sample table" = "utils_integration_gui.R", "Correct the match" = "utils_integration_gui.R",
    "Train the model" = "utils_integration_gui.R", "Save tables" = "utils_integration_gui.R",
    "Save the results and write the report" = "utils_integration_record.R", "Run the enrichment" = "utils_integration_gui.R",
    "Download the pathway tables" = "utils_integration_gui.R")

test_that("every button the next line names by itself exists", {
    skip_if_not(dir.exists(testthat::test_path("..", "..", "R")), "no source tree")
    texts <- vapply(omicNextStepTexts(), `[[`, character(1), "text")
    texts <- gsub("{button}", "", texts, fixed = TRUE)
    named <- unlist(regmatches(texts, gregexpr("([Pp]ress|'Correct) (Skip \\(or Apply\\)|[A-Z][^,.;']*)", texts)))
    named <- sub("^([Pp]ress|') ?", "", sub("^'", "", named))
    named <- sub("^ +", "", named)
    for (words in named) {
        expect_true(any(vapply(names(layoutNamedButtons), grepl, logical(1), x = words, fixed = TRUE)), info = words)
    }
    for (name in names(layoutNamedButtons)) {
        source <- readLines(testthat::test_path("..", "..", "R", layoutNamedButtons[[name]]), warn = FALSE)
        # "Apply" and "Skip" begin longer labels of the correlation filter
        expect_true(any(grepl(paste0("\"", name), source, fixed = TRUE)) ||
            (name == "Undo" && any(grepl("Undo", source, fixed = TRUE))), info = name)
    }
})
