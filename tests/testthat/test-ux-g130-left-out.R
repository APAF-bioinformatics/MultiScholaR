# VAL-1257 (owner's decision): pooled and QC samples are left out of the estimate of the unwanted-variation (RUV)
# factors, in every omic. They still get factor values and are corrected like the other samples.
library(testthat)

leftOutQuiet <- function(expr) {
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# Three groups of four, one hidden factor in every sample, and three pooled samples with a far larger one of their own,
# so that an estimate that counted them would differ.
leftOutCase <- function(seed = 5L, n = 120L) {
    set.seed(seed)
    runs <- c(paste0("A", 1:4), paste0("B", 1:4), paste0("C", 1:4), paste0("P", 1:3))
    hidden <- c(stats::rnorm(12L), 6, -5, 4)
    values <- matrix(stats::rnorm(n * 15L, 0, 0.2), n, 15L, dimnames = list(sprintf("f%03d", seq_len(n)), runs)) +
        stats::rnorm(n, 20, 2) + outer(stats::rnorm(n), hidden)
    values[1:10, 5:8] <- values[1:10, 5:8] + 2
    values[11:40, 13:15] <- values[11:40, 13:15] + outer(stats::rnorm(30L, 0, 2), c(1, -1, 2))
    design <- data.frame(Run = runs, group = c(rep("A", 4), rep("B", 4), rep("C", 4), rep("Pool", 3)),
        tech_rep_group = runs, sample_role = c(rep("sample", 12), rep("pooled", 3)), stringsAsFactors = FALSE)
    list(values = values, design = design, ordinary = runs[1:12], pooled = runs[13:15],
        controls = stats::setNames(rownames(values) %in% rownames(values)[11:120], rownames(values)))
}

leftOutProtein <- function(case, runs = case$design$Run) {
    design <- case$design[match(runs, case$design$Run), ]
    methods::new("ProteinQuantitativeData",
        protein_quant_table = data.frame(Protein.Ids = rownames(case$values), case$values[, runs], check.names = FALSE, row.names = NULL),
        protein_id_column = "Protein.Ids", design_matrix = design, sample_id = "Run", group_id = "group",
        technical_replicate_id = "tech_rep_group", args = list())
}

centred <- function(m, rows) sweep(m[rows, , drop = FALSE], 2L, colMeans(m[rows, , drop = FALSE]))

test_that("protein RUV factors: the estimate does not see pooled samples, which still get factor values", {
    case <- leftOutCase()
    full <- leftOutQuiet(computeRuvCovariates(leftOutProtein(case), 2L, unname(case$controls)))
    ordinary <- leftOutQuiet(computeRuvCovariates(leftOutProtein(case, case$ordinary), 2L, unname(case$controls)))
    expect_equal(abs(full$alpha), abs(ordinary$alpha), ignore_attr = TRUE)
    expect_equal(abs(centred(full$W, case$ordinary)), abs(centred(ordinary$W, case$ordinary)), ignore_attr = TRUE)
    expect_true(all(is.finite(full$W[case$pooled, ])))
    expect_identical(colnames(full$adjusted), case$design$Run)
})

test_that("protein factors in the model: limits and factors come from the ordinary samples", {
    case <- leftOutCase()
    run <- function(object) leftOutQuiet(computeProtRuvModelFactors(object, ruv_k = 2L, ruv_k_rule = "user"))
    full <- run(leftOutProtein(case))
    ordinary <- run(leftOutProtein(case, case$ordinary))
    expect_identical(full$k_max, ordinary$k_max)
    expect_equal(abs(centred(full$W, case$ordinary)), abs(centred(ordinary$W, case$ordinary)), ignore_attr = TRUE)
    expect_identical(rownames(full$W), case$design$Run)
})

test_that("the controls and the separation rule do not count pooled samples", {
    case <- leftOutCase()
    controls <- function(object) leftOutQuiet(getNegCtrlProtAnova(object, ruv_grouping_variable = "group",
        percentage_as_neg_ctrl = 50, num_neg_ctrl = 60, ruv_qval_cutoff = 0.05, ruv_fdr_method = "BH"))
    expect_identical(controls(leftOutProtein(case)), controls(leftOutProtein(case, case$ordinary)))
    curve <- function(object) leftOutQuiet(ruvCancorFromInput(prepareRuvCancorInput(object, 2), object,
        unname(case$controls), "group"))$data
    expect_equal(curve(leftOutProtein(case)), curve(leftOutProtein(case, case$ordinary)))
})

test_that("lipid and metabolite RUV factors: the estimate does not see pooled samples", {
    case <- leftOutCase()
    sets <- getRuvIIIReplicateMatrixHelper(case$design, !!rlang::sym("Run"), !!rlang::sym("group"))
    full <- computeOmicsRuvAssayFactors(case$values, sets[case$design$Run, ], 2L, control_ids = names(which(case$controls)),
        groups = 3L, left_out = 3L)
    alone <- case$design[1:12, ]
    ordinary <- computeOmicsRuvAssayFactors(case$values[, case$ordinary],
        getRuvIIIReplicateMatrixHelper(alone, !!rlang::sym("Run"), !!rlang::sym("group"))[case$ordinary, ], 2L,
        control_ids = names(which(case$controls)), groups = 3L)
    expect_identical(c(full$status, ordinary$status), c("ok", "ok"))
    expect_equal(abs(centred(full$W, case$ordinary)), abs(centred(ordinary$W, case$ordinary)), ignore_attr = TRUE)
    expect_true(all(is.finite(full$W[case$pooled, ])))
})

leftOutCounts <- function(seed = 9L) {
    set.seed(seed)
    case <- leftOutCase(seed)
    mu <- 2^((case$values - 20) / 2 + 7)
    counts <- matrix(stats::rnbinom(length(mu), mu = pmin(mu, 1e5), size = 20), nrow(mu), dimnames = dimnames(mu))
    case$counts <- counts + 1L
    case
}

test_that("RNA RUV factors (RUVs and RUVg): the estimate does not see pooled samples", {
    skip_if_not_installed("RUVSeq")
    skip_if_not_installed("EDASeq")
    case <- leftOutCounts()
    control <- names(which(case$controls))
    # Pooled samples stay in the upper-quartile normalisation of the counts, so the comparison estimates on the ordinary
    # samples of the same normalised counts.
    at <- match(case$ordinary, case$design$Run)
    for (method in c("RUVs", "RUVg")) {
        log_cpm <- log2(sweep(case$counts, 2L, colSums(case$counts), "/") * 1e6 + 1)
        full <- as.matrix(leftOutQuiet(trxRuvFactors(case$counts, log_cpm, case$design, control, 2L, method))$W)
        rownames(full) <- case$design$Run
        uq <- leftOutQuiet(trxUpperQuartileCounts(case$counts))[, case$ordinary]
        ordinary <- leftOutQuiet(if (method == "RUVs") {
            RUVSeq::RUVs(uq, control, 2L, RUVSeq::makeGroups(as.character(case$design$group[at])))
        } else RUVSeq::RUVg(uq, control, 2L))$W
        rownames(ordinary) <- case$ordinary
        expect_equal(abs(centred(full, case$ordinary)), abs(centred(ordinary, case$ordinary)), ignore_attr = TRUE,
            info = method)
        expect_true(all(is.finite(full[case$pooled, ])), info = method)
    }
})

test_that("the page, the study parameters and every report say what pooled samples are left out of", {
    design <- data.frame(Run = c("A1", "P1"), group = c("A", "A"), sample_role = c("sample", "pooled"))
    note <- omicsSavedSampleRoleNote(design, list())
    expect_match(note, "left out of the filter decisions and low-intensity cutoffs", fixed = TRUE)
    expect_match(note, "of the estimate of unwanted variation (RUV)", fixed = TRUE)
    expect_match(note, "of the input for combining omics.", fixed = TRUE)
    folder <- withr::local_tempdir()
    writeLines(c("Sample types:", "-------------", note, "", "Contrasts:"), file.path(folder, "study_parameters.txt"))
    templates <- list.files(system.file("reports", package = "MultiScholaR"), "report\\.rmd$", recursive = TRUE, full.names = TRUE)
    templates <- templates[!grepl("integration", templates)]
    expect_length(templates, 7L)
    for (template in templates) {
        lines <- readLines(template)
        start <- grep("^```\\{r left-out-sample-types", lines)
        expect_length(start, 1L)
        end <- start + which(lines[-seq_len(start)] == "```")[[1L]]
        chunk <- parse(text = lines[(start + 1L):(end - 1L)])
        printed <- utils::capture.output(eval(chunk, list2env(list(report_source_dir = folder))))
        expect_match(printed[[1L]], "Pooled or QC samples: 1 (P1).", fixed = TRUE, info = basename(template))
    }
})
