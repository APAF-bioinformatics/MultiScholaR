# KIT-314 run copy of S3 (transcriptomics): the KIT-313 script s3_trx.R with the edits below and no others (see k314_common.R and
# k314_s1.R for the usage, the cells and the arms). Edits: (1) K314_ARGS, the KIT-313 common file from K314_BASE_DIR, the k314
# columns, the stream numbers of arms 51 and 52; (2) the k314 cells and their seed indexes (the base's S8 stays at index 15),
# the BC and BM layouts of the true batch, BU's undeclared factor, and the factor-count ratios they need; (3) the declaration of
# each run and arms 51 and 52 through the package's functions (assertProtRuvBatchEstimable, trxDaFormula, trxDaFit and
# trxDaApply; trxRuvFactors with batch_column), arm 7 guarded by the extended k limit; (4) the package's refusal classes counted as
# designed refusals; (5) the arms of a k314 cell. Arm 51 is itself the direct package call (there is no harness test to rename).
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
source(file.path(dirname(this_file), "k314_common.R"))
edit <- function(from, to, all = FALSE) list(from = from, to = to, all = all)
edits <- list(
    edit('args <- commandArgs(trailingOnly = TRUE)', 'args <- K314_ARGS'),
    edit('file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])), "k313_common.R")',
        'file.path(K314_BASE_DIR, "k313_common.R")', all = TRUE),
    edit('source(file.path(K314_BASE_DIR, "k313_common.R"))', 'source(file.path(K314_BASE_DIR, "k313_common.R"))\nk314OverrideComplete()'),
    edit('`43` = 43L)', '`43` = 43L, `51` = 51L, `52` = 52L)'),
    edit('RATIOS <- list(`1` = 3, `3` = c(3, 1.5, 0.75))', 'RATIOS <- list(`1` = 3, `2` = c(3, 3), `3` = c(3, 1.5, 0.75), `5` = rep(3, 5))'),
    edit('names(CELLS) <- vapply(CELLS, `[[`, "", "id")', paste0(
        'CELLS <- c(CELLS, list(B0 = cell(30L, "B0", "stress"), BP25 = cell(32L, "BP25", "stress", batch = TRUE),\n',
        '    BP50 = cell(33L, "BP50", "stress", batch = TRUE), BU = cell(34L, "BU", "stress", nf = 2L, rho = 0.3, batch = TRUE),\n',
        '    BC = c(cell(35L, "BC", "stress", batch = TRUE), list(layout = "bc")), BM = c(cell(36L, "BM", "stress", nf = 5L, batch = TRUE), list(layout = "bm")),\n',
        '    `C0-k314` = cell(39L, "C0-k314", "core"), `C3-k314` = cell(40L, "C3-k314", "core", nf = 0L), `C4-k314` = cell(41L, "C4-k314", "core", pi = 0),\n',
        '    `S8-k314` = cell(42L, "S8-k314", "stress", batch = TRUE)))\n',
        'names(CELLS) <- vapply(CELLS, `[[`, "", "id")')),
    edit('batch <- if (cl$batch) factor(c(1, 1, 1, 1, 2, 2, 1, 1, 2, 2, 2, 2)) else NULL', 'batch <- if (cl$batch) factor(k314S3Layout(cl$layout)) else NULL'),
    edit('W[, 1L] <- standardise(as.numeric(batch == "2"))', 'W <- k314S3Factors(cl, batch, group, W)'),
    edit('armsOf <- function(cl) {', paste0(
        'armsOf <- function(cl) if (cl$id %in% names(K314_SPEC)) k314Arms(cl$id, arms_wanted, labels = TRUE) else armsOfK313(cl)\n',
        'armsOfK313 <- function(cl) {')),
    edit('designed <- inherits(result, "trx_error") || inherits(result, "s3_refusal")',
        'designed <- inherits(result, c("trx_error", "s3_refusal", K314_REFUSAL_CLASSES))'),
    edit('    d <- prep$d; y <- prep$y; n <- prep$n; uq <- prep$uq; E <- prep$E; design <- d$design\n', paste0(
        '    d <- prep$d; y <- prep$y; n <- prep$n; uq <- prep$uq; E <- prep$E; design <- d$design\n',
        '    k314 <- k314Setup(cl$id, d$design, if (cl$batch) as.character(d$batch), seed)\n',
        '    arm_stats[["k314:run"]] <- k314$info\n')),
    edit('arm("7", function() if (E == 0L) noRuv() else withW(RUVSeq::RUVs(uq, genes, E, by_group)$W))',
        'arm("7", function() { if (E == 0L) noRuv() else withW(RUVSeq::RUVs(uq, genes, E, by_group)$W) })'),
    edit('    for (label in K313_ARMS) local({ lab <- label; arm(lab, function() k313Arm(lab)) })', paste0(
        '    k314Arm51 <- function() {\n',
        '        k314ForceFail(51L, run)\n',
        '        assertProtRuvBatchEstimable(k314$design, "group")\n',
        '        table <- trxDaApply(trxDaFit(y, k314$design, trxDaFormula(k314$design, "batch")), ENTRY)$results[[1L]]$top_table\n',
        '        if (nzchar(Sys.getenv("K314_LIFECYCLE"))) {\n',
        '            dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = y, group = k314$design$group), method = "TMM")\n',
        '            mm <- stats::model.matrix(~ 0 + group + batch, k314$design); colnames(mm) <- make.names(colnames(mm))\n',
        '            fit <- edgeR::glmQLFit(edgeR::estimateDisp(dge, mm, robust = TRUE), mm, robust = TRUE)\n',
        '            hand <- edgeR::topTags(edgeR::glmQLFTest(fit, contrast = c(-1, 1, 0)), n = Inf, sort.by = "none")$table\n',
        '            arm_stats[["k314:51"]] <<- list(direct_diff = max(abs(hand[genes, "PValue"] - table[genes, "PValue"])))\n',
        '        }\n',
        '        list(table = table[genes, c("logFC", "PValue", "FDR")], k = 0L)\n',
        '    }\n',
        '    arm("51", k314Arm51)\n',
        '    arm("52", function() {\n',
        '        k314ForceFail(52L, run)\n',
        '        if (E == 0L) return(k314Arm51())\n',
        '        k314GuardK(E, k314)\n',
        '        s <- trxRuvFactors(y, n$log_cpm_tmm, k314$design, genes, E, "RUVs", batch_column = "batch")\n',
        '        arm_stats[["k314:52"]] <<- list(w_batch_cancor = k314WBatchCancor(s$W, k314$declared))\n',
        '        table <- trxDaApply(trxDaFit(y, s$pdata, trxDaFormula(s$pdata, "batch")), ENTRY)$results[[1L]]$top_table\n',
        '        list(table = table[genes, c("logFC", "PValue", "FDR")], k = ncol(s$W))\n',
        '    })\n',
        '    for (label in K313_ARMS) local({ lab <- label; arm(lab, function() k313Arm(lab)) })'))
)
k314Run("S3", "s3_trx.R", edits, commandArgs(TRUE))
