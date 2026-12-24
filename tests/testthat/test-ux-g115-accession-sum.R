# G1-15 (VAL-1249): "sum" in Accession Cleanup adds rows of one protein on the original scale and takes log2 again.
library(testthat)

g115Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# Two rows of P1 (isoforms), one row of P2. Runs: r1 both rows 25; r2 20 and 22; r3 one row only; r4 none.
g115Table <- function() data.frame(Protein.Ids = c("P1", "P1-2", "P2"), r1 = c(25, 25, 17.3), r2 = c(20, 22, 0),
    r3 = c(23.1234567, NA, NA), r4 = c(NA, NA, 19.7), stringsAsFactors = FALSE)

g115Fasta <- function() data.frame(database_id = c("P1", "P1-2", "P2"), gene_name = c("G1", "G1", "G2"),
    cleaned_acc = c("P1", "P1", "P2"), protein_evidence = 1, status = "reviewed",
    is_isoform = c("Canonical", "Isoform", "Canonical"), isoform_num = c(0L, 2L, 0L), seq_length = 100L,
    annotation_score = 5, stringsAsFactors = FALSE)

g115Object <- function() {
    design <- data.frame(Run = paste0("r", 1:4), group = c("a", "a", "b", "b"), replicates = paste0("r", 1:4),
        stringsAsFactors = FALSE)
    ProteinQuantitativeData(protein_quant_table = g115Table(), design_matrix = design, sample_id = "Run",
        group_id = "group", technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = g115Table()$Protein.Ids, stringsAsFactors = FALSE),
        args = list(globalParameters = list(workflow_type = "LFQ")))
}

g115Clean <- function(method, object = g115Object()) {
    cleaned <- g115Quiet(chooseBestProteinAccession(object, delim = ";",
        seqinr_obj = dplyr::rename(g115Fasta(), uniprot_acc = "database_id"), seqinr_accession_column = "uniprot_acc",
        replace_zero_with_na = TRUE, aggregation_method = method))
    table <- as.data.frame(cleaned@protein_quant_table)
    table[order(table$Protein.Ids), ]
}

test_that("sum adds on the original scale and takes log2 again, missing values staying missing", {
    result <- g115Clean("sum")
    p1 <- unlist(result[result$Protein.Ids == "P1", paste0("r", 1:4)])
    p2 <- unlist(result[result$Protein.Ids == "P2", paste0("r", 1:4)])
    # by hand: 2^25 + 2^25 = 2^26; 2^20 + 2^22 = 5 * 2^20, so log2(5) + 20
    expect_equal(p1[["r1"]], 26)
    expect_equal(p1[["r2"]], 20 + log2(5))
    # one measured row, and a protein of one row, keep their values exactly (0 is a value)
    expect_identical(p1[["r3"]], 23.1234567)
    expect_true(is.na(p1[["r4"]]) && !is.nan(p1[["r4"]]))
    expect_identical(unname(p2), c(17.3, 0, NA, 19.7))
})

test_that("mean and median are unchanged", {
    for (method in c("mean", "median")) {
        result <- g115Clean(method)
        expect_identical(unlist(result[result$Protein.Ids == "P1", paste0("r", 1:4)], use.names = FALSE),
            c(25, 21, 23.1234567, NA), info = method)
    }
})

test_that("a table recorded as log2(x + 1) adds x and takes log2(x + 1) again", {
    object <- g115Object()
    object@args$protein_quant_log_offset <- 1
    result <- g115Clean("sum", object)
    # by hand: x = 2^25 - 1 twice, x sum = 2^26 - 2, log2(sum + 1) = log2(2^26 - 1)
    expect_equal(result$r1[result$Protein.Ids == "P1"], log2(2^26 - 1), tolerance = 1e-12)
})

g115Manager <- function(transform, env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, paste0("g115-", basename(root)), "LFQ"),
        WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("LFQ")
    setDIAStepProvenance(manager, "design_builder", fixed = c(list(pivot = "protein x run"), transform))
    manager$saveState("protein_s4_initial", g115Object(), list(), "design")
    manager
}

g115Kernel <- function(manager) {
    value <- g115Quiet(withDIAStateScope(manager, function() computeDIAReferenceAccessionCleanup(manager,
        getDIAStateReference(manager), list(delimiter = ";", aggregation_method = "sum"), seqinr = g115Fasta())))
    workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list())))
    g115Quiet(withDIAStateScope(manager, function() finishDIAReferenceProteinStep(workflow, value, publish = FALSE)))
    object <- manager$getState("protein_accession_cleaned")
    list(object = object, p1 = object@protein_quant_table$r1[object@protein_quant_table$Protein.Ids == "P1"])
}

test_that("the workflow step reads the scale the design step recorded", {
    now <- g115Kernel(g115Manager(list(transform = "log2(x); 0 missing")))
    expect_equal(now$p1, 26)
    expect_null(now$object@args$protein_quant_log_offset)
    earlier <- g115Kernel(g115Manager(list(transform = "log2(x + 1)")))
    expect_equal(earlier$p1, log2(2^26 - 1), tolerance = 1e-12)
    expect_null(earlier$object@args$protein_quant_log_offset)
})

test_that("a record made before this version replays with the sum of the log2 values", {
    marker <- workflowReplayRuleMarkers$accession_sum_scale
    expect_true("accession_sum_scale" %in% names(workflowOperationEntry("protein_accession_cleanup")$declaration$fixed))
    result <- withr::with_options(stats::setNames(list(marker$earlier), marker$option), g115Clean("sum"))
    expect_identical(result$r1[result$Protein.Ids == "P1"], 50)
})

test_that("the page says how sum combines rows", {
    html <- paste(as.character(mod_prot_qc_protein_cleanup_ui("c")), collapse = " ")
    expect_match(html, "'sum' adds the values on the original scale and takes log2 again", fixed = TRUE)
})

test_that("sum stops with a plain message when finite values do not give a finite sum", {
    expect_error(sumLog2Abundance(c(2e4, 3e4)), "not on the log2 scale")
    expect_identical(sumLog2Abundance(c(3e4, NA)), 3e4)
    expect_identical(sumLog2Abundance(c(10, 10)), 11)
})
