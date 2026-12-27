# G3-29 follow-on: an import with no internal-standard pattern and 'Apply ITSD' ticked is "no standards", not an error.

g329bObject <- function(omic, pattern) {
    table <- tibble::tibble(id = c("ISTD_1", "a", "b"), annotation = c("ISTD_1", "a", "b"), S1 = c(10, 5, 50),
        S2 = c(20, 15, 60))
    fields <- list(design_matrix = data.frame(Run = c("S1", "S2")), sample_id = "Run", annotation_id_column = "annotation",
        internal_standard_regex = pattern)
    if (omic == "lipid") {
        do.call(methods::new, c(list("LipidomicsAssayData", lipid_data = list(A = table), lipid_id_column = "id"), fields))
    } else {
        do.call(methods::new, c(list("MetaboliteAssayData", metabolite_data = list(A = table),
            metabolite_id_column = "id"), fields))
    }
}

test_that("no import pattern normalises nothing and says why", {
    for (omic in c("lipid", "metab")) {
        for (pattern in list(NA_character_, "")) {
            object <- g329bObject(omic, pattern)
            warnings <- list()
            result <- withCallingHandlers(suppressMessages(normaliseUntransformedData(object, method = "ITSD")),
                omics_itsd_not_applied = function(w) {
                    warnings[[length(warnings) + 1L]] <<- w$reason
                    invokeRestart("muffleWarning")
                })
            slot <- if (omic == "lipid") "lipid_data" else "metabolite_data"
            expect_identical(methods::slot(result, slot)$A$S1, c(10, 5, 50), info = omic)
            expect_identical(unlist(warnings), "no_import_pattern", info = omic)
            expect_false(result@args$ITSDNormalization$applied_per_assay$A, info = omic)
        }
    }
})

test_that("the run's notice gives the reason in words", {
    notice <- character()
    omicsItsdReportResult(list(itsd = list(applied_per_assay = list(A = FALSE), counts_per_assay = list(A = 0L),
        not_applied_reason_per_assay = list(A = "no_import_pattern"))), addLog = function(...) NULL,
        warn = function(text) notice <<- text)
    expect_match(notice, "the import gave no pattern to recognise internal standards by", fixed = TRUE)
})
