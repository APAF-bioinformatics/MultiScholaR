# KIT-400, audit finding I400-07: two required checks that had no evidence.
#   1. Reopen, per omic: a project saved with a Skip-RUV (`none`) result, reopened, is not described as the earlier
#      approach and shows the same text as a fresh Skip run.
#   2. Plot after opening: after a run, the plots of the closed "What your data show" section render without error.
# Test only; no package change.

i407Omics <- c("proteomics", "lipidomics", "metabolomics", "transcriptomics")

# The summary the RUV design section renders for one result, read from the module's own output.
i407Summary <- function(omic, result) {
    design <- omicGuiConfig(omic)$norm$ruv_design
    html <- NULL
    server <- function(input, output, session) {
        normData <- shiny::reactiveValues(ruv_design_result = result)
        workflow <- shiny::reactiveValues(state_manager = NULL, state_update_trigger = 0L, ruv_control_list = NULL)
        registerOmicNormRuvDesignOutputs(output, normData, design, 1L, input, workflow)
    }
    shiny::testServer(server, {
        html <<- as.character(output$ruv_design_summary$html)
    })
    html
}

# A stored Skip record of each omic, mapped to the tab's result as the reopened session maps it (the omic's own
# `*RuvDesignResult` function reading the saved product), and the same for a stored earlier-approach record.
i407Stored <- function(omic, skip) {
    switch(omic,
        proteomics = protNormRuvDesignResult(list(parameters = list(ruv_design = if (skip) "none" else NULL))),
        lipidomics = , metabolomics = omicsRuvDesignResult(list(ruv_design = if (skip) "none" else NULL)),
        transcriptomics = trxRuvDesignResult(list(ruv_design = if (skip) list(id = "none") else NULL)))
}

test_that("KIT-400 I400-07 (1): a reopened Skip project is not the earlier approach and reads as a fresh Skip run, per omic", {
    for (omic in i407Omics) {
        fresh <- i407Summary(omic, omicNormRuvDesignResult("none", NA, NA, NA, list()))
        reopened <- i407Summary(omic, i407Stored(omic, skip = TRUE))
        expect_true(nzchar(fresh), info = omic)
        expect_identical(reopened, fresh, info = omic)
        expect_false(grepl("earlier approach|earlier versions|legacy", reopened, ignore.case = TRUE), info = omic)
        # the check can fail: a stored earlier-approach record is described as such
        earlier <- i407Summary(omic, i407Stored(omic, skip = FALSE))
        expect_match(earlier, "earlier versions", fixed = TRUE, info = omic)
    }
})

# One assay of 300 features on the S8 layout (as test-kit316-ruv-diagnostics-panel.R).
i407Inputs <- function(seed = 31631, strength = 1) {
    set.seed(seed)
    group <- rep(c("A", "B"), each = 6L)
    batch <- c(rep("b1", 4L), rep("b2", 2L), rep("b1", 2L), rep("b2", 4L))
    values <- matrix(stats::rnorm(300 * 12, sd = 0.4), 300, 12) + outer(stats::rnorm(300, sd = strength), (batch == "b2") * 1)
    values[1:20, 7:12] <- values[1:20, 7:12] + 0.9 * strength
    dimnames(values) <- list(sprintf("F%04d", 1:300), sprintf("s%02d", 1:12))
    design <- data.frame(Run = colnames(values), group = group, batch = batch, stringsAsFactors = FALSE)
    list(scale = "log2_median", group_column = "group", assays = list(proteins = list(values = values, design = design)))
}

i407AfterInputs <- function(seed = 31631) {
    inputs <- i407Inputs(seed)
    values <- inputs$assays$proteins$values
    set.seed(seed + 1L)
    factors <- matrix(stats::rnorm(12) + (inputs$assays$proteins$design$batch == "b2"), ncol = 1L,
        dimnames = list(colnames(values), "W1"))
    replicate_matrix <- outer(inputs$assays$proteins$design$group, c("A", "B"), "==") * 1
    dimnames(replicate_matrix) <- list(colnames(values), c("A", "B"))
    complete <- values[rowSums(is.na(values)) == 0L, , drop = FALSE]
    inputs$assays$proteins$run <- list(legacy = FALSE, terms = factors, test_values = values[61:300, ], all_features = FALSE,
        supplied = TRUE, k = 1L, ruv_values = values, kernel = ruvDiagD8Kernel(complete, replicate_matrix, 1L))
    inputs
}

test_that("KIT-400 I400-07 (2): after a run, the plots of the closed 'What your data show' section draw in testServer", {
    skip_if_not_installed("sva")
    skip_if_not_installed("limma")
    controls <- sprintf("F%04d", 1:60)
    state <- list(
        before = list(cheap = buildRuvDiagnosticsProduct("before", "cheap", i407Inputs(), control_ids = controls),
            shuffle = buildRuvDiagnosticsProduct("before", "shuffle", i407Inputs(), control_ids = controls)),
        after = list(cheap = buildRuvDiagnosticsProduct("after", "cheap", i407AfterInputs(), control_ids = controls),
            shuffle = buildRuvDiagnosticsProduct("after", "shuffle", i407AfterInputs(), control_ids = controls)))
    design <- omicGuiConfig("proteomics")$norm$ruv_design
    texts <- design$tables[[1L]]$texts
    # the section is closed and holds the plots' slot
    html <- as.character(omicNormRuvDiagnosticsSection(shiny::NS("norm"), design, 1L))
    expect_false(grepl("<details open", html, fixed = TRUE))
    expect_match(html, "norm-ruv_diag_assay1", fixed = TRUE)
    view <- ruvDiagnosticsView(state, 1L)
    drawn <- Filter(function(id) ruvDiagnosticHasPlot(id, view[[id]]$value), setdiff(names(view), "d1"))
    expect_true(all(c("d2", "d3", "d4", "d5") %in% drawn))
    server <- function(input, output, session) {
        normData <- shiny::reactiveValues(ruv_diagnostics = state)
        registerOmicNormRuvDiagnosticsOutputs(input, output, session, normData, design, 1L)
    }
    shiny::testServer(server, {
        expect_match(as.character(output$ruv_diag_assay1$html), "ruv_diag_d2_assay1", fixed = TRUE)
        for (id in drawn) {
            result <- NULL
            expect_no_error(result <- output[[sprintf("ruv_diag_%s_assay1", id)]])
            expect_true(is.list(result) && is.character(result$src) && nzchar(result$src), info = id)
        }
    })
})
