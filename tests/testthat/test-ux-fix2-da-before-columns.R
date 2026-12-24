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

# Unequal groups: the model's table pads the smaller group with empty columns that belong to no sample.
g114Unbalanced <- function(sizes) {
    samples <- sprintf("s.%02d", seq_len(sum(sizes)))
    design <- data.frame(Run = samples, group = rep(names(sizes), sizes))
    ids <- c("P1", "P2", "P3")
    normalised <- matrix(seq_len(3L * length(samples)) + 100, 3L, dimnames = list(ids, samples))
    before <- list(id_column = "Protein.Ids", table = data.frame(Protein.Ids = rev(ids), normalised[3:1, , drop = FALSE] - 50,
        lost = 0, check.names = FALSE))
    long <- function(left, right) createDaResultsLongFormat(
        lfc_qval_tbl = tibble::tibble(Protein.Ids = ids, comparison = paste0(left, "-", right), log2FC = 1, fdr_qvalue = 0.1,
            raw_pvalue = 0.01, lqm = 1, colour = "x", analysis_type = "t", expression = paste0("group", left, "-group", right)),
        norm_counts_input_tbl = normalised, raw_counts_input_tbl = normalised, row_id = "Protein.Ids", sample_id = "Run",
        group_id = "group", group_pattern = "^s\\.", design_matrix_norm = design, design_matrix_raw = design,
        protein_id_table = data.frame(Protein.Ids = ids), expression_column = expression)
    list(design = design, before = before, long = long, normalised = normalised)
}

test_that("G1-14: unequal groups keep their before-normalisation columns, each with its sample's values", {
    # 4/2/2 and 5/3/2 studies, 3 against 2, and 3 against 3 that lost one sample
    for (sizes in list(c(A = 4L, B = 2L, C = 2L), c(A = 5L, B = 3L, C = 2L), c(A = 3L, B = 2L), c(A = 2L, B = 3L))) {
        study <- g114Unbalanced(sizes)
        for (pair in utils::combn(names(sizes), 2L, simplify = FALSE)) {
            long <- study$long(pair[[1L]], pair[[2L]])
            out <- labelProtDaBeforeColumns(long, study$before, "Protein.Ids")
            expect_null(out$reason)
            columns <- grep("^log2_before_normalisation[.]", names(out$table), value = TRUE)
            samples <- study$design$Run[study$design$group %in% pair]
            expect_setequal(sub("[.][ABC]$", "", sub("^log2_before_normalisation[.]", "", columns)), samples)
            for (column in columns) {
                sample <- sub("[.][ABC]$", "", sub("^log2_before_normalisation[.]", "", column))
                expect_identical(out$table[[column]], unname(study$normalised[out$table$Protein.Ids, sample]) - 50)
            }
            expect_false(any(startsWith(names(out$table), "raw.")))
        }
    }
})

test_that("G1-14: the download of unequal groups lists one column per sample, none for the padding", {
    study <- g114Unbalanced(c(A = 4L, B = 2L, C = 2L))
    file <- withr::local_tempfile(fileext = ".csv")
    tables <- list(study$long("A", "B"), study$long("A", "C"))
    testthat::local_mocked_bindings(protDaBeforeNormalisation = function(manager) study$before,
        isDIAResultManifest = function(x) TRUE, materializeDIATable = function(context, table, ...) table)
    manager <- structure(list(.context = NULL), class = "DIAStateAdapter")
    diaDaDownloadContent(list(protein_id_column = "Protein.Ids", results = lapply(tables, function(table)
        list(tables = list(da_proteins_long = table), columns = names(table)))), file, manager = manager)
    written <- utils::read.csv(file, check.names = FALSE)
    before <- grep("^log2_before_normalisation[.]", names(written), value = TRUE)
    expect_length(before, 8L)
    expect_false(any(grepl("[.](left|right)$", before)))
    for (column in before) expect_false(all(is.na(written[[column]])), info = column)
})

test_that("limpa without the between-sample step: the values before normalisation are those of the filtered protein table", {
    history <- c("initial", "log2_matrix", "protein_dpc_quant", "peptide_count_filtered", "correlation_filtered", "ruv_covariates")
    testthat::local_mocked_bindings(diaStateHistory = function(manager) history)
    manager <- structure(list(), class = "DIAStateAdapter")
    expect_identical(protDaStateBeforeNormalisation(manager), "peptide_count_filtered")
    history <- c("initial", "protein_dpc_quant", "correlation_filtered")
    expect_identical(protDaStateBeforeNormalisation(manager), "protein_dpc_quant")
    history <- c("loaded_for_de")
    expect_null(protDaStateBeforeNormalisation(manager))
})
