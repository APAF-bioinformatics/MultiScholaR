# KIT-340: metabolomics UX quick fixes (M01, M03, M04, M05) and the VAL-833 wording rule. Logic only; the new strings are drafts.

test_that("M05: the intensity pop-up gives the count kept of the total, and each assay when there are several", {
    texts <- omicGuiConfig("metabolomics")$qc$texts
    two <- data.frame(Assay = c("GCMS", "LCMS"), Original = c(118, 170), Filtered = c(109, 156), stringsAsFactors = FALSE)
    expect_identical(omicQcIntensitySuccessText(two, texts),
        "Intensity filter applied: kept 265 of 288 metabolites (GCMS: 109 of 118; LCMS: 156 of 170)")
    expect_identical(omicQcIntensitySuccessText(two[1L, ], texts), "Intensity filter applied: kept 109 of 118 metabolites")
})

test_that("M03: the export pop-up is true for the omic; the analysis noun comes from the omic's configuration", {
    pop <- function(heatmaps) {
        seen <- NULL
        reportWorkflowOmicsDaExport(list(success = TRUE), notify = function(text, ...) seen <<- text, logInfo = function(...) NULL,
            heatmaps = heatmaps)
        seen
    }
    expect_identical(pop(TRUE), "Differential abundance results saved to disk (tables, volcano plots, heatmaps)")
    expect_identical(pop(FALSE), "Differential abundance results saved to disk (tables and volcano plots)")
    da <- function(omic) omicGuiConfig(omic)$da
    # The notice the tab itself shows names RNA's analysis as its pages do (VAL-1254).
    said <- function(omic) {
        seen <- character()
        testthat::local_mocked_bindings(showNotification = function(ui, ...) seen <<- c(seen, paste(ui)), .package = "shiny")
        omicDaReportExport(list(success = TRUE), list(), da(omic))
        seen[[1L]]
    }
    expect_identical(said("transcriptomics"), "Differential expression results saved to disk (tables and volcano plots)")
    expect_identical(said("metabolomics"), "Differential abundance results saved to disk (tables, volcano plots, heatmaps)")
    expect_identical(said("lipidomics"), "Differential abundance results saved to disk (tables, volcano plots, heatmaps)")
    expect_true(omicDaSavesHeatmaps(da("metabolomics")))
    expect_true(omicDaSavesHeatmaps(da("lipidomics")))
    expect_false(omicDaSavesHeatmaps(da("transcriptomics")))
    expect_identical(omicDaCompleteText(da("metabolomics")), "Differential abundance analysis complete!")
    expect_identical(omicDaCompleteText(da("lipidomics")), "Differential abundance analysis complete!")
    expect_identical(omicDaCompleteText(da("transcriptomics")), "Differential expression analysis complete!")
    expect_identical(omicDaRunningText(da("metabolomics")), "Running differential abundance analysis...")
    expect_identical(omicDaRunningText(da("transcriptomics")), "Running differential expression analysis...")
    expect_match(paste(as.character(omicDaHeatmapSaveNote(TRUE)), collapse = ""), "default heatmaps are saved with the results", fixed = TRUE)
})

test_that("M04: the summary and column labels follow the method that decided significance", {
    da <- list(significance_choice = TRUE, columns = list(significance = "fdr_qvalue", significance_label = "Q"),
        summary = list(noun = "metabolites", significance_label = "Q"))
    long <- data.frame(fdr_qvalue = 0.1, fdr_value_bh_adjustment = 0.2)
    bh <- omicDaMethodDisplay(da, list(da_significance_method = "bh", long = long), "long")
    expect_identical(bh$summary$significance_label, "adjusted p (BH)")
    expect_identical(bh$columns$significance, "fdr_value_bh_adjustment")
    storey <- omicDaMethodDisplay(da, list(da_significance_method = "storey", long = long), "long")
    expect_identical(storey$summary$significance_label, "q (Storey)")
})

test_that("M01: the finalise summary reads the state again once the QC is finalised", {
    reads <- 0L
    testthat::local_mocked_bindings(
        readWorkflowOmicsShell = function(...) { reads <<- reads + 1L; NULL },
        omicQcDataSummaryUi = function(shell, config) paste("read", reads))
    config <- omicGuiConfig("metabolomics")
    workflow_data <- shiny::reactiveValues(state_manager = "manager", tab_status = list(quality_control = "pending"))
    shiny::testServer(function(input, output, session) registerOmicQcFinalizeSummary(output, workflow_data, config), {
        first <- output$data_summary
        workflow_data$tab_status <- list(quality_control = "complete")
        session$flushReact()
        second <- output$data_summary
        expect_false(identical(first, second))
        # a re-finalise sets the same status; the head change still refreshes it
        workflow_data$state_update_trigger <- Sys.time()
        session$flushReact()
        expect_false(identical(second, output$data_summary))
    })
})

test_that("VAL-833: a factor is 'associated' only above both the detection limit and the 95-in-100 value", {
    expect_false(ruvAssociationIsAssociated("not_detectable", 0.9, 0.5))
    expect_false(ruvAssociationIsAssociated("detectable", 0.190, 0.581)) # above the limit 0.089, within the null range
    expect_true(ruvAssociationIsAssociated("detectable", 0.7, 0.581))
    expect_true(ruvAssociationIsAssociated("detectable", 0.190, NA_real_)) # an earlier record keeps the limit's verdict
    texts <- omicGuiRuvTexts("features")
    check <- list(ruv_group_association = 0.190, ruv_group_association_threshold = 0.089,
        ruv_group_association_outcome = "detectable", ruv_group_association_reference = 0.581,
        ruv_group_association_fdp_0 = 0.05, ruv_group_association_fdp_03 = 0.06, ruv_group_association_fdp_06 = 0.07,
        ruv_group_association_uncorrected_06 = 0.5)
    within <- omicNormRuvAssociationText(check, texts)
    expect_match(within, "within the range expected when no estimated factor is related to your groups", fixed = TRUE)
    expect_false(grepl("is associated with your groups", within, fixed = TRUE))
    check$ruv_group_association <- 0.7
    expect_match(omicNormRuvAssociationText(check, texts), "is associated with your groups", fixed = TRUE)
})

test_that("M21: the Combined banner names no assay; a chosen assay builds the plot", {
    ui <- omicDaVolcanoGlimmaUi(list(x = 1), "A-B", "Combined", 0.05, function(...) stop("not asked"))
    html <- as.character(ui)
    expect_match(html, "one assay at a time", fixed = TRUE)
    expect_false(grepl("LCMS_Pos", html, fixed = TRUE))
    built <- omicDaVolcanoGlimmaUi(list(x = 1), "A-B", "GCMS", 0.05, function(selected_assay, ...) paste("plot", selected_assay))
    expect_identical(built, "plot GCMS")
})

test_that("VAL-833: the reference is the 95-in-100 value of the largest of k unrelated factors; k = 1 is the single-factor value", {
    group <- rep(c("a", "b", "c"), each = 4)
    one <- ruvMaxFactorAssociationReference(group, 1L, draws = 200L)
    expect_identical(one, ruvDesignCorrelationReference(group, 1L, draws = 200L, level = 0.95))
    three <- ruvMaxFactorAssociationReference(group, 3L, draws = 200L)
    expect_gt(three, one)
    expect_lte(three, 1)
    set.seed(1)
    before <- .Random.seed
    ruvMaxFactorAssociationReference(group, 3L, draws = 20L)
    expect_identical(.Random.seed, before)
})
