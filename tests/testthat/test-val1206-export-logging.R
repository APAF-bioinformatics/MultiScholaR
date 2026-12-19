# VAL-1206 (APP-03, APP-07): the filtered co-regulation legend describes what is drawn; the project setup logs print their
# values and the integration project neither warns about a scripts folder nor lists folders it does not make.
# Synthetic data only (helper-kit436-coregulation.R and a temporary project folder).

measure_fixed <- function(labels) 1.15 * nchar(labels)

legend_of <- function(result, name) {
    base <- withr::local_tempdir(.local_envir = parent.frame())
    plots <- file.path(base, "plots")
    tables <- file.path(base, "tables")
    dir.create(plots)
    dir.create(tables)
    integrationCoregulationWriteExport(result, plots, tables, "double", "none", "png", list(entity_id = strrep("b", 64L)),
        integrationCoregulationTexts(), cairo = TRUE, measure = measure_fixed)
    readLines(file.path(plots, name), warn = FALSE)
}

test_that("VAL-1206 APP-03: with the factor filter on, the legend's statistics after the subset line are the subset's own", {
    result <- integrationCoregulation(k436CoregulationLayers(), model = k436CoregulationModel(), factor = "Factor1", top_n = 5L)
    expect_true(result$settings$filter$active)
    texts <- integrationCoregulationTexts()
    legend <- legend_of(result, "coregulation_legend_double_none_png.txt")
    whole <- integrationCoregulationSentences(result, texts)
    inner <- result
    inner$summary <- result$summary$subset
    inner$summary$subset <- result$summary$subset
    own <- integrationCoregulationSentences(inner, texts)
    expect_false(identical(whole[["correlation"]], own[["correlation"]]))
    at <- function(text) which(legend == text)
    for (key in c("correlation", "agreement_counts", "sign")) {
        expect_length(at(own[[key]]), 1L)
        expect_length(at(whole[[key]]), 1L)
    }
    # the whole-set block is labelled and comes before the subset line; the subset's own sentences come after it
    expect_length(at(texts[["cor_legend_all_pairs"]]), 1L)
    expect_lt(at(texts[["cor_legend_all_pairs"]]), at(whole[["correlation"]]))
    expect_lt(at(whole[["correlation"]]), at(whole[["subset"]]))
    expect_lt(at(whole[["subset"]]), at(own[["correlation"]]))
    expect_lt(at(own[["correlation"]]), at(whole[["weight_sign"]]))
})

test_that("VAL-1206 APP-03: without the filter the legend has one block of statistics and no label", {
    result <- integrationCoregulation(k436CoregulationLayers())
    expect_false(isTRUE(result$settings$filter$active))
    legend <- legend_of(result, "coregulation_legend_double_none_png.txt")
    expect_false(any(legend == integrationCoregulationTexts()[["cor_legend_all_pairs"]]))
    expect_length(which(legend == integrationCoregulationSentences(result)[["correlation"]]), 1L)
})

# The app's logger configuration (setup_shiny_logger: paste formatter, simple layout, INFO), writing into `collected$lines`.
capture_app_logging <- function(collected, frame = parent.frame()) {
    withr::defer({
        logger::log_appender(logger::appender_console)
        logger::log_layout(logger::layout_simple)
        logger::log_formatter(logger::formatter_glue)
        logger::log_threshold(logger::INFO)
    }, envir = frame)
    logger::log_appender(function(lines) collected$lines <- c(collected$lines, lines))
    logger::log_layout(logger::layout_simple)
    logger::log_formatter(logger::formatter_paste)
    logger::log_threshold(logger::INFO)
}

test_that("VAL-1206 APP-07: the integration project setup logs print their values, warn of no scripts folder and list only folders it makes", {
    collected <- new.env()
    collected$lines <- character()
    capture_app_logging(collected)
    base <- withr::local_tempdir()
    suppressMessages(capture.output(paths <- setupDirectories(base_dir = base, omic_types = "integration", label = NULL, force = TRUE)))
    expect_false(any(grepl("\\{[A-Za-z_.$]+\\}", collected$lines)))
    expect_true(any(grepl("Creating directory structure for 'integration", collected$lines, fixed = TRUE)))
    expect_false(any(grepl("Source script directory", collected$lines, fixed = TRUE)))
    expect_false(any(c("qc_figures_dir", "publication_figures_dir", "publication_tables_dir") %in% names(paths[[1L]])))
    expect_true("study_report_dir" %in% names(paths[[1L]]))
    dirs <- unlist(paths[[1L]][grepl("_dir$", names(paths[[1L]]))], use.names = FALSE)
    expect_true(all(dir.exists(dirs)))
})

test_that("VAL-1206 APP-07 (F-03): no omic warns about a missing scripts folder; the folders each omic makes are unchanged", {
    for (omic in c("proteomics", "transcriptomics")) {
        collected <- new.env()
        collected$lines <- character()
        capture_app_logging(collected)
        base <- withr::local_tempdir()
        suppressMessages(capture.output(paths <- setupDirectories(base_dir = base, omic_types = omic, label = NULL, force = TRUE)))
        expect_false(any(grepl("Source script directory", collected$lines, fixed = TRUE)), info = omic)
        expect_false(any(grepl("WARN.*script", collected$lines)), info = omic)
        expect_false(any(grepl("\\{[A-Za-z_.$]+\\}", collected$lines)), info = omic)
        expect_true(all(c("qc_figures_dir", "publication_figures_dir", "publication_tables_dir", "study_report_dir") %in% names(paths[[1L]])), info = omic)
        expect_true(dir.exists(paths[[1L]]$source_dir), info = omic)
    }
})

test_that("VAL-1206 APP-07 (F-03): scripts that exist are still copied", {
    base <- withr::local_tempdir()
    dir.create(file.path(base, "scripts", "proteomics"), recursive = TRUE)
    writeLines("cat('x')", file.path(base, "scripts", "proteomics", "run_me.R"))
    suppressMessages(capture.output(paths <- setupDirectories(base_dir = base, omic_types = "proteomics", label = "Alpha", force = TRUE)))
    expect_true(file.exists(file.path(paths[[1L]]$source_dir, "run_me.R")))
})
