# The Normalisation page's sentence on what the correlation filter would remove, held against the filter itself.
library(testthat)

local({
    for (file in c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R")) {
        for (e in parse(testthat::test_path(file))) {
            if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
        }
    }
})

test_that("the filter sentence names who would go, the lowest value and what keeps samples", {
    preview <- list(assays = list(c(S1 = 0.99, S2 = 0.99, S3 = 0.4321, S4 = 0.93)))
    expect_identical(omicsFilterEffect(preview, 0.5)$removed, "S3")
    expect_match(omicsFilterEffectText(omicsFilterEffect(preview, 0.5), 0.5),
        "At 0.5: S3 would be removed (1 of 4). Lowest in your data: 0.432 (S3, its best correlation", fixed = TRUE)
    expect_match(omicsFilterEffectText(omicsFilterEffect(preview, 0.4), 0.4), "no sample would be removed", fixed = TRUE)
    all <- omicsFilterEffect(list(assays = list(c(S1 = 0.62, S2 = 0.62))), 0.8)
    expect_true(all$all)
    expect_match(omicsFilterEffectText(all, 0.8), "A threshold of 0.6 or lower keeps samples.", fixed = TRUE)
    two <- omicsFilterEffect(list(assays = list(A = c(S1 = 0.9, S2 = 0.2), B = c(S1 = 0.9, S2 = 0.95))), 0.5)
    expect_identical(two$removed, character())
    expect_identical(two$partly, "S2 (A)")
    expect_identical(two$lowest_assay, "A")
    none <- omicsFilterEffect(list(assays = list(c(S1 = -Inf, S2 = 0.9))), 0)
    expect_identical(none$removed, "S1")
    expect_match(omicsFilterEffectText(none, 0), "No correlation could be computed for S1.", fixed = TRUE)
    expect_null(omicsFilterEffect(list(assays = list(numeric())), 0.5))
})

test_that("a sample is judged by its best pair, and a sample in no counted pair is not judged", {
    pairs <- data.frame(Run.x = c("a", "a", "b", "d"), Run.y = c("b", "c", "c", "e"),
        pearson_correlation = c(0.2, 0.9, NA, 0.5))
    expect_identical(omicsBestCorrelation(pairs, "Run", skip = "e"), c(a = 0.9, b = 0.2, c = 0.9))
})

test_that("the proteomics preview agrees with the proteomics filter on both sides of the lowest value", {
    set.seed(1)
    base <- stats::rnorm(60)
    values <- vapply(1:6, function(i) base + stats::rnorm(60, sd = c(0.1, 0.1, 1.5, 0.1, 0.2, 0.4)[[i]]), numeric(60))
    colnames(values) <- paste0("S", 1:6)
    object <- methods::new("ProteinQuantitativeData",
        protein_quant_table = data.frame(Protein.Ids = paste0("P", 1:60), values), protein_id_column = "Protein.Ids",
        design_matrix = data.frame(Run = paste0("S", 1:6), group = rep(c("A", "B"), each = 3), replicates = rep(1:3, 2)),
        sample_id = "Run", group_id = "group", technical_replicate_id = "replicates",
        protein_id_table = data.frame(Protein.Ids = paste0("P", 1:60)), args = list())
    testthat::local_mocked_bindings(readDIAExecutionComponents = function(...) object)
    preview <- omicsFilterPreview(NULL, "proteomics", NULL, "group")
    lowest <- min(preview$assays[[1L]])
    pairs <- diaPearsonPairsOperation()$kernel(object, diaPearsonPairsParameters("group"), NULL)
    kept <- function(threshold) {
        filtered <- suppressMessages(filterSamplesByProteinCorrelationThreshold(object,
            pearson_correlation_per_pair = pairs, min_pearson_correlation_threshold = threshold))
        setdiff(names(filtered@protein_quant_table), "Protein.Ids")
    }
    expect_setequal(kept(lowest - 1e-6), paste0("S", 1:6))
    expect_setequal(setdiff(paste0("S", 1:6), kept(lowest + 1e-6)),
        omicsFilterEffect(preview, lowest + 1e-6)$removed)
    expect_gt(length(omicsFilterEffect(preview, lowest + 1e-6)$removed), 0L)
})

for (omic in c("lipidomics", "metabolomics")) {
    local({
        omic <- omic
        case <- omicsSessionCase(omic)
        test_that(paste("the", omic, "preview saves nothing and agrees with the filter on both sides of its value"), {
            skip_if_not(workflowOwnerCapable())
            root <- withr::local_tempdir()
            workflow <- omicsSessionWorkflow(case, root, omicsOwnerSession())
            manager <- workflow$state_manager
            history <- as.character(unlist(manager$getHistory()))
            source <- getWorkflowStateReference(manager)
            preview <- withWorkflowStateScope(manager, function() omicsFilterPreview(manager, omic, source, "group"))
            expect_identical(as.character(unlist(manager$getHistory())), history)
            binding <- omicsDeclarationBindings()[[omic]]
            pairs <- omicsPearsonPairsOperation(binding)$kernel(case$object, list(correlation_group = "group"), NULL)
            values <- unlist(unname(preview$assays))
            expect_gt(length(values), 0L)
            lowest <- min(values)
            filtered <- function(threshold) suppressWarnings(omicsCorrelationFilterWithinAssay(case$object, case$slot,
                pairs, threshold))
            count <- function(object) sum(vapply(methods::slot(object, case$slot), function(assay) {
                sum(vapply(intersect(object@design_matrix[[object@sample_id]], names(assay)),
                    function(s) any(is.finite(assay[[s]])), logical(1)))
            }, numeric(1)))
            whole <- count(case$object)
            expect_identical(count(filtered(lowest - 1e-6)), whole)
            above <- tryCatch(count(filtered(lowest + 1e-6)), error = function(e) 0)
            expect_lt(above, whole)
            expect_identical(workflowActionSpec(omicsFilterPreviewOperation(omic))$omic_type, omic)
        })
    })
}
