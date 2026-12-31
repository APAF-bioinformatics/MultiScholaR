# What the "Normalisation done" card says about a run: a factor count of 0, and the method after a RUV step. Synthetic.
library(testthat)

zeroSentence <- "Unwanted variation (RUV): no factor was found, so nothing was removed."
zeroEstimate <- list(ruv_k_rule = "num_sv_be", ruv_k_estimate = 0L, ruv_applied = FALSE)
facts <- function(result, omic, ...) omicNormRuvFacts(list(ruv_design_result = result, ...), omic)

test_that("proteomics: a factor count of 0 is said; skipped, failed, unknown and a typed k are not", {
    saved <- function(r, design = "groups_all_features") protNormRuvDesignResult(list(
        parameters = list(ruv_design = design), ruv_result = r, best_k = 0L, ruv_model = list()))
    expect_identical(facts(saved(zeroEstimate), "proteomics", best_k = 0L), zeroSentence)
    # a session loaded from disk has the record's result only
    expect_identical(omicNormRuvFacts(list(ruv_record_result = saved(zeroEstimate)), "proteomics"), zeroSentence)
    expect_null(facts(saved(zeroEstimate, "none"), "proteomics"))
    expect_null(facts(saved(zeroEstimate, "batch_in_model"), "proteomics"))
    expect_null(facts(saved(list(ruv_k_rule = "num_sv_be", ruv_applied = FALSE)), "proteomics", best_k = 0L))
    expect_null(facts(saved(list(ruv_k_rule = "num_sv_be", ruv_k_estimate = 2L, ruv_applied = FALSE)), "proteomics"))
    expect_null(facts(saved(list(ruv_k_rule = "user", ruv_k_estimate = 0L, ruv_applied = FALSE)), "proteomics"))
    expect_null(facts(NULL, "proteomics", best_k = NA))
})

test_that("lipidomics and metabolomics: a count of 0 is said, per assay where they differ", {
    for (omic in c("lipidomics", "metabolomics")) {
        value <- function(ks) omicsRuvDesignResult(list(ruv_design = "groups_all_features", ruv_k_rule = "num_sv_be",
            factors = lapply(ks, function(k) list(k = k, ruv_k_estimate = k)),
            ruv_applied = lapply(ks, function(k) isTRUE(k > 0L))))
        run <- function(ks) facts(value(ks), omic,
            ruv_optimization_results = lapply(ks, function(k) list(best_k = k)))
        expect_identical(run(list(LCMS_Pos = 0L)), zeroSentence, info = omic)
        expect_identical(run(list(LCMS_Pos = 0L, LCMS_Neg = 0L)), zeroSentence, info = omic)
        expect_identical(run(list(LCMS_Neg = 2L, LCMS_Pos = 0L)),
            "Unwanted variation (RUV): 2 factors in LCMS_Neg, in LCMS_Pos: no factor found.", info = omic)
        expect_null(run(list(LCMS_Pos = NA_integer_)), info = omic)
        expect_null(facts(value(list(LCMS_Pos = 0L)) |> replace("design", "none"), omic), info = omic)
    }
})

test_that("transcriptomics: a count of 0 from its own record is said", {
    value <- function(estimate) trxRuvDesignResult(list(ruv_design = list(id = "groups_all_features", k_rule = "num_sv_be",
        k = estimate, applied = FALSE, method = "RUVs"), k_record = list(k_estimate = estimate)))
    expect_identical(facts(value(0L), "transcriptomics"), zeroSentence)
    expect_null(facts(value(NA_integer_), "transcriptomics"))
})

test_that("the method is read from the step that wrote the table, with or without a RUV step", {
    manager <- function(history, values) structure(list(.context = list(snapshot = list(state_history = as.list(history),
        step_provenance = lapply(values, function(method) list(values = list(norm_method = method)))))),
        class = "DIAStateAdapter")
    corrected <- manager(c("protein_s4_initial", "ruv_corrected", "correlation_filtered"), list(ruv_corrected = "cyclicloess"))
    expect_identical(omicNormRecordedMethod(corrected, "proteomics"), "cyclicloess")
    later <- manager(c("ruv_corrected", "normalized"), list(ruv_corrected = "cyclicloess", normalized = "quantile"))
    expect_identical(omicNormRecordedMethod(later, "proteomics"), "quantile")
    expect_null(omicNormRecordedMethod(manager("ruv_corrected", list()), "proteomics"))
})

test_that("an unknown share of negative controls is left out, not printed as NA", {
    for (share in list(NULL, NA_real_, 10)) {
        texts <- list()
        normData <- list2env(list(best_k = 2L, control_genes_index = c(TRUE, FALSE, TRUE),
            ruv_optimization_result = list(best_percentage = share, replicate_structure = "group")))
        suppressMessages(finishProtNormRuvCovariates("accepted", "covariates", list2env(list()), NULL, normData,
            renderTextFn = function(text) texts$summary <<- text, showNotificationFn = function(...) NULL,
            messageFn = function(...) NULL))
        filtering <- protNormRuvFilteringText(10L, 8L, "cyclicloess", "x", 2L, share)
        expect_no_match(paste(texts$summary, filtering), "NA%|: NA")
        expect_length(filtering, 1L)
        if (isTRUE(share == 10)) {
            expect_match(texts$summary, "negative controls 10% (2 proteins);", fixed = TRUE)
            expect_match(filtering, "* Negative control %: 10.0", fixed = TRUE)
        } else {
            expect_match(texts$summary, "negative controls: 2 proteins;", fixed = TRUE)
            expect_no_match(filtering, "Negative control", fixed = TRUE)
        }
    }
})
