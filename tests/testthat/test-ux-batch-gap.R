# A batch entered for some samples only: what the Normalisation, Differential analysis and Design pages say.

batch_gap_design <- function(batch) data.frame(Run = c("KO_1", "KO_2", "WT_1", "WT_2"), group = c("KO", "KO", "WT", "WT"),
    replicates = c(1L, 2L, 1L, 2L), batch = batch)

test_that("the samples without a batch are named only where others have one", {
    expect_identical(omicsBatchGapSamples(batch_gap_design(c("1", "2", "1", "2"))), character(0))
    expect_identical(omicsBatchGapSamples(batch_gap_design(c("", "2", "1", "2"))), "KO_1")
    expect_identical(omicsBatchGapSamples(batch_gap_design(c("", "", "", ""))), character(0))
    expect_identical(omicsBatchGapSamples(batch_gap_design(NA_character_)[, -4L]), character(0))
    renamed <- stats::setNames(batch_gap_design(c("1", NA, "1", "2")), c("sample", "condition", "replicates", "batch"))
    expect_identical(omicsBatchGapSamples(renamed, "sample", "condition"), "KO_2")
})

test_that("the two pages say it for a partly entered batch and nothing for a complete or an absent one", {
    expect_null(omicNormRuvBatchGapText(character(0)))
    expect_null(omicDaBatchGapText(character(0), "~ 0 + group"))
    expect_identical(omicNormRuvBatchGapText("KO_1"),
        "The options with batch are not offered: KO_1 has no batch. Enter it on the Design page and save.")
    expect_match(omicNormRuvBatchGapText(c("KO_1", "WT_1")), "KO_1, WT_1 have no batch.", fixed = TRUE)
    for (formula in list(NULL, "~ 0 + group")) {
        expect_identical(omicDaBatchGapText("KO_1", formula), "Batch is not in the model: KO_1 has no batch.")
    }
    # with batch in the formula the run is refused and the page says that instead
    expect_null(omicDaBatchGapText("KO_1", "~ 0 + group + batch"))
})

test_that("a design with a partly entered batch is not headed as saved", {
    card <- function(batch) {
        design <- batch_gap_design(batch)
        held <- list(design = design, removed = character(0), factors = c("KO", "WT"), contrasts = NULL,
            renames = list(), formula = "~ 0 + group", formula_box = NULL, omic = "lipidomics")
        shown <- NULL
        shiny::testServer(function(input, output, session) {
            session$userData$omics_design_progress_lipidomics <- function() held
            registerOmicsDesignProgress(session, output, "lipidomics", prefix = "builder-", hasData = function() TRUE,
                saved = function() list(design_matrix = design, contrasts_tbl = NULL, file = NULL),
                toggle = function(...) NULL)
        }, {
            session$flushReact()
            shown <<- paste(c(as.character(output[["builder-design_card"]]$html),
                as.character(output[["builder-design_steps"]]$html)), collapse = "")
        })
        shown
    }
    for (batch in list(c("1", "2", "1", "2"), c("", "", "", ""))) {
        expect_match(card(batch), "Design saved: 4 samples in 2 groups", fixed = TRUE)
        expect_false(grepl("batch is not complete", card(batch), fixed = TRUE))
    }
    partial <- card(c("", "2", "1", "2"))
    expect_match(partial, "Design in use: 4 samples in 2 groups", fixed = TRUE)
    expect_false(grepl("Design saved", partial, fixed = TRUE))
    expect_match(partial, "no changes since. The batch is not complete.", fixed = TRUE)
})

test_that("the head state's gap leaves pooled samples out and reads the design's own columns", {
    design <- data.frame(sample = c("S1", "S2", "S3", "P1"), condition = c("A", "B", "B", "Pool"),
        batch = c("1", "", "2", ""), sample_role = c("sample", "sample", "sample", "pooled"))
    testthat::local_mocked_bindings(withWorkflowStateScope = function(manager, operation) operation(),
        getWorkflowStateReference = function(manager, state_name = NULL) "reference",
        readWorkflowStateMetadata = function(manager, reference = NULL) list(data = list(
            components = list(design_matrix = "design"), slots = list(sample_id = "sample", group_id = "condition"))),
        materializeWorkflowTable = function(context, reference, ...) design, .package = "MultiScholaR")
    adapter <- structure(new.env(), class = "DIAStateAdapter")
    expect_identical(omicsHeadBatchGap(adapter), "S2")
    expect_identical(omicsHeadBatchGap(new.env()), character(0))
})

test_that("proteins are told of a pooled sample without a batch before Run, as the run would refuse it", {
    design <- data.frame(Run = c("S1", "S2", "P1"), group = c("A", "B", "Pool"), batch = c("1", "2", ""),
        sample_role = c("sample", "sample", "pooled"))
    testthat::local_mocked_bindings(withWorkflowStateScope = function(manager, operation) operation(),
        getWorkflowStateReference = function(manager, state_name = NULL) "reference",
        readWorkflowStateMetadata = function(manager, reference = NULL) list(data = list(
            components = list(design_matrix = "design"), slots = list(sample_id = "Run", group_id = "group"))),
        materializeWorkflowTable = function(context, reference, ...) design, .package = "MultiScholaR")
    adapter <- structure(new.env(), class = "DIAStateAdapter")
    expect_identical(omicDaPluginDesignRefusal(list(state_manager = adapter), "~ 0 + group + batch"),
        "The design has no value in 'batch' for P1, and the model formula uses that column.")
    expect_null(omicDaPluginDesignRefusal(list(state_manager = adapter), "~ 0 + group"))
    expect_identical(omicsHeadBatchGap(adapter), character(0))
})

test_that("the page says the reason alone, and a pressed run keeps its whole message", {
    pressed <- tryCatch(assertOmicsDaDesignValues(batch_gap_design(c("", "2", "1", "2")), "~ 0 + group + batch",
        sample_column = "Run"), error = conditionMessage)
    expect_match(pressed, "^The differential analysis was not run: ")
    expect_identical(omicsDaDesignValuesPageText(pressed),
        "The design has no value in 'batch' for KO_1, and the model formula uses that column.")
    expect_identical(omicsDaDesignValuesPageText(paste("another reason;", pressed)),
        "another reason; The design has no value in 'batch' for KO_1, and the model formula uses that column.")
    expect_null(omicsDaDesignValuesPageText(NULL))
})
