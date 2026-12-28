# Layout build plan section 7: one download with the results of every comparison.
library(testthat)

test_that("the download of all comparisons has a folder per comparison with that comparison's files", {
    contrasts <- c("KO vs WT", "KD vs WT")
    local_mocked_bindings(
        resolveProtEnrichSelectedContrastResults = function(selected, ...) {
            if (selected != "KO vs WT") return(list(found = FALSE))
            list(found = TRUE, gprofilerResults = data.frame(term = "a"))
        },
        .package = "MultiScholaR")
    write_archive <- function(file, contrast, results, ...) {
        writeProtEnrichResultsDownloadArchive(file = file, selectedContrast = contrast,
            methodInfo = list(method = "gprofiler2", species_name = "human"), organismTaxid = "9606",
            upCutoff = 1, downCutoff = -1, qCutoff = 0.05, gprofilerResults = results$gprofiler, ...)
    }
    file <- withr::local_tempfile(fileext = ".zip")
    writeOmicEnrichAllComparisons(file, contrasts, list(), NULL, write_archive)
    expect_setequal(grep("/$", zip::zip_list(file)$filename, invert = TRUE, value = TRUE),
        c("KO_vs_WT/gprofiler2_results.tsv", "KO_vs_WT/enrichment_analysis_summary.txt",
            "KD_vs_WT/enrichment_analysis_summary.txt"))
    out <- withr::local_tempdir()
    zip::unzip(file, exdir = out)
    expect_match(paste(readLines(file.path(out, "KD_vs_WT", "enrichment_analysis_summary.txt")), collapse = "\n"),
        "Contrast: KD vs WT", fixed = TRUE)
})

test_that("the Enrichment page has the button", {
    expect_match(as.character(mod_omic_enrich_ui("e", omicGuiConfig("proteomics")$enrichment)),
        "Download all comparisons (.zip)", fixed = TRUE)
})
