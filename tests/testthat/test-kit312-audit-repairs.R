# KIT-312 repair pass (audit I-03, I-04): the supplied control list is saved with the session and put back on open
# (lipidomics, metabolomics through the normalisation session list), and a listed internal standard the ITSD normalisation
# removed is reported at the RUV step as removed as internal standard, not as unmatched (ticket 3.7, T9).

k312ItsdJourney <- function(listed, class = "lipid", env = parent.frame()) {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE, .local_envir = env)
    skip_if_not(workflowOwnerCapable())
    fixture <- kit172Owner(withr::local_tempdir(.local_envir = env), kit172Object(kit172Values(312L)$values, class), class)
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    owner <- fixture$owner
    config <- fixture$workflow$config_list
    binding <- kit172Binding(class)
    seen <- character()
    run <- kit172Quiet(withCallingHandlers({
        runWorkflowOmicsReferenceIntensityFilter(binding, owner, 1, 0.5, config, protected_features = listed)
        commitWorkflowOmicsStoreStep(owner, paste0(binding$prefix, "_qc_finalize"), paste0(binding$prefix, "_qc_complete"), config, "QC complete")
        runWorkflowOmicsReferenceItsdNormalisation(binding, owner, "median", list(LCMS_Pos = "IS_1"), config)
        runWorkflowOmicsReferenceLog2(binding, owner, 0, config)
        runWorkflowOmicsReferenceBetweenSampleNormalisation(binding, owner, "cyclicloess", config)
        runWorkflowOmicsReferenceRuv(binding, owner, list(ruv_design = "supplied_controls", ruv_grouping_variable = "group", ruv_k = 1L,
            ruv_k_rule = "user", ruv_k_seed = NULL, ruv_control_ids = listed), config)
    }, condition = function(condition) seen <<- c(seen, class(condition))))
    list(run = run, conditions = seen, owner = owner)
}

for (class in c("lipid", "metab")) {
    test_that(paste("(KIT-312 T9)", class, "a listed internal standard that ITSD normalisation removed is reported as removed as internal standard"), {
        features <- sprintf("F%03d", 1:80)
        listed <- c(features, "IS_1", "absent_x")
        out <- k312ItsdJourney(listed, class)
        value <- out$run$value
        expect_identical(value$ruv_control_list_removed_as_itsd, "IS_1")
        # the standard is not counted as unmatched; the identifier absent from the data still is
        expect_identical(value$ruv_control_list_unmatched, "absent_x")
        expect_true("ruv_controls_removed_as_itsd" %in% out$conditions)
        expect_identical(omicNormRuvControlList(value)$itsd, 1L)
        # a list without a standard records none and says nothing
        plain <- k312ItsdJourney(c(features, "absent_x"), class)
        expect_null(plain$run$value$ruv_control_list_removed_as_itsd)
        expect_false("ruv_controls_removed_as_itsd" %in% plain$conditions)
        expect_identical(plain$run$value$ruv_control_list_unmatched, "absent_x")
    })
}

test_that("(KIT-312 T9) the panel's list line names the standards removed, and finds the rest", {
    design <- omicGuiConfig("lipidomics")$norm$ruv_design
    presets <- omicNormRuvPresets(design)
    line <- function(control_list) as.character(omicNormRuvResultTags(omicNormRuvDesignResult("supplied_controls", "user", NA_integer_,
        "group", list(all = list(k = 1L, applied = TRUE)), control_list = control_list), presets, omicNormRuvRunTable("lipidomics")$texts))
    expect_match(line(list(listed = 10L, unmatched = 2L, itsd = 1L)), "of which 7 were found", fixed = TRUE)
    expect_match(line(list(listed = 10L, unmatched = 2L, itsd = 1L)), "1 of them were removed as internal standards", fixed = TRUE)
    sentence <- sprintf(omicNormRuvRunTable("lipidomics")$texts[["result_list_itsd"]], 1L)
    expect_match(line(list(listed = 10L, unmatched = 2L, itsd = 1L)), sentence, fixed = TRUE)
    expect_false(grepl(sentence, line(list(listed = 10L, unmatched = 2L)), fixed = TRUE))
})

for (class in c("lipid", "metab")) {
    test_that(paste("(KIT-312 I-03)", class, "the session list carries the design tab's control list and the restore puts it back"), {
        skip_if_not(workflowOwnerCapable())
        testthat::local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) NULL, .package = "MultiScholaR")
        fixture <- kit172Owner(withr::local_tempdir(), kit172Object(kit172Values(312L)$values, class), class)
        withr::defer(try(closeDIAStateAdapter(fixture$owner), silent = TRUE))
        binding <- kit172Binding(class)
        kit172Quiet(commitWorkflowOmicsStoreStep(fixture$owner, paste0(binding$prefix, "_qc_finalize"), paste0(binding$prefix, "_qc_complete"),
            fixture$workflow$config_list, "QC complete"))
        omic <- if (identical(class, "lipid")) "lipidomics" else "metabolomics"
        export <- omicGuiConfig(omic)$norm$export
        input <- list(apply_itsd = FALSE, itsd_aggregation = "median", log_offset = 0, norm_method = "quantile", ruv_mode = "skip",
            ruv_grouping_variable = "group", min_pearson_correlation_threshold = 0.5)
        collect <- function() shiny::isolate(kit172Quiet(collectWorkflowOmicsNormSession(binding, fixture$workflow, omicNormReactiveState(), input, "k312", export)))
        # without a list the session list is the list it was
        expect_false("ruv_control_list" %in% names(collect()))
        fixture$workflow$ruv_control_list <- c("F001", "F002")
        session <- collect()
        expect_identical(session$ruv_control_list, c("F001", "F002"))
        # the restore: the bus gets the saved list; a session without one leaves the bus alone
        bus <- new.env()
        bus$ruv_control_list <- "keep"
        restoreWorkflowOmicsControlList(bus, list())
        expect_identical(bus$ruv_control_list, "keep")
        restoreWorkflowOmicsControlList(bus, session)
        expect_identical(bus$ruv_control_list, c("F001", "F002"))
    })
}
