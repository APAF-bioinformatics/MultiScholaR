# G1-14 (owner decision S-3): the results files' per-sample columns beside `log2norm.*` hold the values after quality
# control and before normalisation, matched by protein and sample, not a second copy of the normalised values.

g114Long <- function() {
    ids <- c("P1", "P2")
    lfc <- tibble::tibble(Protein.Ids = ids, comparison = "A-B", log2FC = c(1, -1), fdr_qvalue = c(0.01, 0.2),
        raw_pvalue = c(0.001, 0.1), lqm = 1, colour = "x", analysis_type = "t", expression = "groupA-groupB")
    normalised <- matrix(c(10, 11, 20, 21, 30, 31, 40, 41), 2L, dimnames = list(ids, c("s.1", "s.2", "s.3", "s.4")))
    design <- data.frame(Run = c("s.1", "s.2", "s.3", "s.4"), group = c("A", "A", "B", "B"))
    createDaResultsLongFormat(lfc_qval_tbl = lfc, norm_counts_input_tbl = normalised, raw_counts_input_tbl = normalised,
        row_id = "Protein.Ids", sample_id = "Run", group_id = "group", group_pattern = "^s\\.",
        design_matrix_norm = design, design_matrix_raw = design,
        protein_id_table = data.frame(Protein.Ids = ids), expression_column = expression)
}

# The table before normalisation: other rows, other order, one sample more (removed later by the correlation filter).
g114Before <- function() list(id_column = "Protein.Ids", table = data.frame(Protein.Ids = c("P3", "P2", "P1"),
    s.4 = c(0, 8.5, 7.5), s.3 = c(0, 6.5, 5.5), s.2 = c(0, 4.5, 3.5), s.1 = c(0, 2.5, 1.5), s.9 = c(0, 1, 1)))

test_that("G1-14: the before-normalisation columns hold those values, by protein and sample", {
    long <- g114Long()
    out <- labelProtDaBeforeColumns(long, g114Before(), "Protein.Ids")
    expect_null(out$reason)
    table <- out$table[match(c("P1", "P2"), out$table$Protein.Ids), ]
    expect_identical(table$log2_before_normalisation.s.1.A, c(1.5, 2.5))
    expect_identical(table$log2_before_normalisation.s.2.A, c(3.5, 4.5))
    expect_identical(table$log2_before_normalisation.s.3.B, c(5.5, 6.5))
    expect_identical(table$log2_before_normalisation.s.4.B, c(7.5, 8.5))
    expect_false(any(startsWith(names(out$table), "raw.")))
    # every other column is the model's, in its place
    kept <- !startsWith(names(long), "raw.")
    expect_identical(as.data.frame(out$table)[, kept], as.data.frame(long)[, kept])
})

test_that("G1-14: without values before normalisation the columns are left out and the reason is given", {
    for (before in list(NULL, list(id_column = "Protein.Ids", table = data.frame(Protein.Ids = "P1", s.1 = 1)))) {
        out <- labelProtDaBeforeColumns(g114Long(), before, "Protein.Ids")
        expect_false(any(grepl("^raw\\.|^log2_before", names(out$table))))
        expect_match(out$reason, "not available")
    }
})

test_that("G1-14: a results download writes no copy of the normalised values under 'raw.'", {
    file <- withr::local_tempfile(fileext = ".csv")
    diaDaDownloadContent(list(da_proteins_long = g114Long()), file, manager = NULL)
    expect_false(any(startsWith(names(utils::read.csv(file, check.names = FALSE)), "raw.")))
})

test_that("G1-14: the table before normalisation is read with its design, which the object needs to be valid", {
    read <- NULL
    testthat::local_mocked_bindings(protDaStateBeforeNormalisation = function(manager) "before",
        getDIAStateReference = function(manager, state) state, withDIAStateScope = function(manager, operation) operation(),
        readDIAExecutionComponents = function(manager, reference, fields) {
            read <<- fields
            cli::cli_abort("stop here")
        })
    suppressWarnings(protDaBeforeNormalisation(NULL))
    expect_setequal(read, c("protein_quant_table", "design_matrix"))
})
