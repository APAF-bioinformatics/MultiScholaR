# The results table's per-sample columns are chosen by the design's sample names and named for the sample their values
# came from. A name without a digit was left out and every later column took its neighbour's name.

sampleNameStudy <- function(samples, groups, contrasts = list(c("B", "A")), seed = 1L) {
    ids <- c("P1", "P2", "P3")
    normalised <- matrix(as.numeric(seq_len(3L * length(samples))) + 100, 3L, dimnames = list(ids, samples))
    design <- data.frame(Run = samples, group = groups)
    lfc <- do.call(rbind, lapply(contrasts, function(pair) tibble::tibble(Protein.Ids = ids,
        comparison = paste0(pair[[1L]], "-", pair[[2L]]), log2FC = c(1, -1, 0.5), fdr_qvalue = c(0.01, 0.2, 0.3),
        raw_pvalue = c(0.001, 0.1, 0.2), lqm = 1, colour = "x", analysis_type = "t",
        expression = paste0("group", pair[[1L]], "-group", pair[[2L]]))))
    list(ids = ids, design = design, normalised = normalised, lfc = lfc)
}

sampleNameLong <- function(study, normalised = study$normalised, raw = normalised - 50, design = study$design,
                           pattern = "(\\d+)") {
    createDaResultsLongFormat(lfc_qval_tbl = study$lfc, norm_counts_input_tbl = normalised, raw_counts_input_tbl = raw,
        row_id = "Protein.Ids", sample_id = "Run", group_id = "group", group_pattern = pattern,
        design_matrix_norm = design, design_matrix_raw = design,
        protein_id_table = data.frame(Protein.Ids = study$ids), expression_column = expression)
}

# Every named column holds the values of the sample in its name, and every sample of the two groups has one.
expectOwnValues <- function(table, matrix, prefix, design, groups = c("A", "B")) {
    samples <- as.character(design$Run[design$group %in% groups & design$Run %in% colnames(matrix)])
    names <- paste0(prefix, ".", samples, ".", design$group[match(samples, design$Run)])
    testthat::expect_setequal(grep(paste0("^", prefix, "[.]"), colnames(table), value = TRUE)[
        !vapply(table[grep(paste0("^", prefix, "[.]"), colnames(table))], function(x) all(is.na(x)), logical(1L))], names)
    for (i in seq_along(samples)) {
        testthat::expect_identical(table[[names[[i]]]], unname(matrix[table$Protein.Ids, samples[[i]]]), info = names[[i]])
    }
}

test_that("sample names with and without digits each head their own values", {
    for (samples in list(c("control", "treated", "plain", "WT_a", "wt_4", "wt_5"),
        c("plain", "wt_4", "wt_5", "ko_1", "ko_2", "ko_3"),
        c("alpha", "beta", "gamma", "delta", "epsilon", "zeta"),
        c("10", "2", "1", "3", "11", "20"), c("WT a", "WT-b", "WT.c", "KO a", "KO-b", "KO.c"))) {
        study <- sampleNameStudy(samples, rep(c("A", "B"), each = 3L))
        table <- sampleNameLong(study)
        expectOwnValues(table, study$normalised, "log2norm", study$design)
        expectOwnValues(table, study$normalised - 50, "raw", study$design)
    }
})

test_that("unequal groups and a pattern that matches nothing still show every sample", {
    study <- sampleNameStudy(c("control", "plain", "s1", "treated", "WT_a"), c("A", "A", "A", "B", "B"))
    table <- sampleNameLong(study, pattern = "no sample is called this")
    expectOwnValues(table, study$normalised, "log2norm", study$design)
})

test_that("a sample missing from one table, or from the design, shifts no other", {
    study <- sampleNameStudy(c("control", "plain", "s1", "treated", "WT_a", "s2"), rep(c("A", "B"), each = 3L))
    # the raw table still holds a sample the normalised one lost (correlation filter)
    fewer <- study$normalised[, setdiff(colnames(study$normalised), "control")]
    table <- sampleNameLong(study, normalised = fewer, raw = study$normalised - 50)
    expectOwnValues(table, fewer, "log2norm", study$design)
    expectOwnValues(table, study$normalised - 50, "raw", study$design)
    # a sample of the design that neither table holds, and a column that is no sample of the design
    wider <- cbind(study$normalised, extra_9 = 1:3)
    design <- rbind(study$design, data.frame(Run = "gone_7", group = "A"))
    table <- sampleNameLong(study, normalised = wider, design = design)
    expectOwnValues(table, study$normalised, "log2norm", study$design)
    expect_false(any(grepl("extra_9|gone_7", names(table))))
})

test_that("with several comparisons the numbers follow each group's samples in name order", {
    study <- sampleNameStudy(c("plain", "control", "s1", "treated", "WT_a", "s2"), rep(c("A", "B", "C"), each = 2L),
        contrasts = list(c("B", "A"), c("C", "A")))
    table <- sampleNameLong(study)
    for (group in c("B", "C")) {
        rows <- table[table$numerator == group, ]
        for (side in list(c("A", ".right"), c(group, ".left"))) {
            samples <- sort(study$design$Run[study$design$group == side[[1L]]], method = "radix")
            for (i in seq_along(samples)) {
                expect_identical(rows[[paste0("log2norm.", i, side[[2L]])]],
                    unname(study$normalised[rows$Protein.Ids, samples[[i]]]), info = paste(group, samples[[i]]))
            }
        }
    }
})

test_that("a sample name used twice is refused in words", {
    study <- sampleNameStudy(c("control", "plain", "treated", "WT_a"), c("A", "A", "B", "B"))
    design <- rbind(study$design, study$design[1L, ])
    expect_error(sampleNameLong(study, design = design), "more than one sample is named 'control'")
})

test_that("the files' before-normalisation columns follow names without digits", {
    study <- sampleNameStudy(c("control", "treated", "plain", "WT_a"), c("A", "A", "B", "B"))
    before <- list(id_column = "Protein.Ids", table = data.frame(Protein.Ids = study$ids, study$normalised - 70,
        check.names = FALSE))
    out <- labelProtDaBeforeColumns(sampleNameLong(study), before, "Protein.Ids")
    expect_null(out$reason)
    expectOwnValues(out$table, study$normalised - 70, "log2_before_normalisation", study$design)
})

test_that("lipid and metabolite long tables already head each sample's values with its name", {
    for (long in list(createLipidDaResultsLongFormat, createMetabDaResultsLongFormat)) {
        matrix <- matrix(as.numeric(1:8), 2L, dimnames = list(c("F1", "F2"), c("control", "plain", "WT_a", "s1")))
        design <- data.frame(sample_id = colnames(matrix), group = c("A", "A", "B", "B"))
        lfc <- data.frame(id = c("F1", "F2"), comparison = "groupA-groupB", logFC = c(1, -1), fdr_qvalue = c(0.1, 0.2))
        arguments <- list(lfc, matrix, design, "sample_id", "group", "id")
        table <- as.data.frame(do.call(long, arguments))
        for (sample in colnames(matrix)) {
            column <- paste0("intensity.", sample, ".", design$group[design$sample_id == sample])
            expect_identical(table[[column]], unname(matrix[table$id, sample]), info = column)
        }
    }
})

test_that("the analysis itself writes each sample's values under its name", {
    samples <- c("control", "treated", "plain", "WT_a", "wt_4", "wt_5")
    ids <- paste0("P", 1:60)
    matrix <- withr::with_seed(1L, matrix(rnorm(360L, 20), 60L, dimnames = list(ids, samples)))
    object <- ProteinQuantitativeData(
        protein_quant_table = data.frame(uniprot_acc = ids, matrix, check.names = FALSE, row.names = NULL),
        design_matrix = data.frame(Run = samples, group = rep(c("A", "B"), each = 3L),
            replicates = rep(c("A", "B"), each = 3L)),
        protein_id_column = "uniprot_acc", protein_id_table = data.frame(uniprot_acc = ids), sample_id = "Run",
        group_id = "group", technical_replicate_id = "replicates", args = list())
    utils::capture.output(out <- suppressWarnings(suppressMessages(differentialAbundanceAnalysisHelper(object,
        contrasts_tbl = data.frame(contrasts = "B_vs_A=groupB-groupA"), formula_string = " ~ 0 + group"))))
    table <- as.data.frame(out$da_proteins_long)
    expectOwnValues(table, matrix, "log2norm", object@design_matrix)
})
