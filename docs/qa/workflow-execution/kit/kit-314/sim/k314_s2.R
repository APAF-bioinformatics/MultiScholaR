# KIT-314 run copy of S2 (DIA with limpa): the KIT-313 script s2_limpa.R with the edits below and no others (see k314_common.R and
# k314_s1.R for the usage, the cells and the arms; the first run number is K124_FIRST_RUN as in the base). Edits: (1) K314_ARGS,
# the KIT-313 common file from K314_BASE_DIR, the k314 columns; (2) the k314 cells and their seed indexes (the base's S8 stays at
# its own index, 18); BC and BM layouts (a factor batch for six levels, its dummies in arm 2); (3) the declaration of each run and
# arms 51 and 52 through the package's DA route (a state that declares the batch, differentialAbundanceAnalysis) and the
# carrier kernel (diaRuvCovariatesByRuleKernel), arm 7 guarded by the extended k limit; (4) the package's refusal classes
# counted as refusals; (5) the arms of a k314 cell.
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
source(file.path(dirname(this_file), "k314_common.R"))
edit <- function(from, to, all = FALSE) list(from = from, to = to, all = all)
edits <- list(
    edit('args <- commandArgs(TRUE)', 'args <- K314_ARGS'),
    edit('file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])), "k313_common.R")',
        'file.path(K314_BASE_DIR, "k313_common.R")'),
    edit('file.path(dirname(script), "k313_common.R")', 'file.path(K314_BASE_DIR, "k313_common.R")'),
    edit('source(file.path(K314_BASE_DIR, "k313_common.R"))', 'source(file.path(K314_BASE_DIR, "k313_common.R"))\nk314OverrideComplete()'),
    edit('refused <- arm != 1L && !is.null(first_measures) && grepl(REFUSALS, conditionMessage(outcome))',
        'refused <- arm != 1L && !is.null(first_measures) && (grepl(REFUSALS, conditionMessage(outcome)) || inherits(outcome, K314_REFUSAL_CLASSES))'),
    edit('`G6-H65` = list(n = 3L, groups = 6L, effects = 0.65)\n    )', paste0(
        '`G6-H65` = list(n = 3L, groups = 6L, effects = 0.65),\n',
        '        B0 = list(), BP25 = list(batch = TRUE), BP50 = list(batch = TRUE), BU = list(batch = TRUE, rho = 0.3),\n',
        '        BC = list(batch = TRUE, layout = "bc"), BM = list(batch = TRUE, layout = "bm"),\n',
        '        `C0-k314` = list(), `C3-k314` = list(factors = 0L), `C4-k314` = list(effects = 0), `S8-k314` = list(batch = TRUE)\n    )')),
    edit('index = if (name %in% names(K313_NEW_CELL_INDEX))',
        'index = if (name %in% names(K314_CELL_INDEX)) K314_CELL_INDEX[[name]] else if (name %in% names(K313_NEW_CELL_INDEX))'),
    edit('armsFor <- function(cell) {', paste0(
        'armsFor <- function(cell) if (cell$cell %in% names(K314_SPEC)) k314Arms(cell$cell, arms_wanted) else armsForK313(cell)\n',
        'armsForK313 <- function(cell) {')),
    edit(paste0('        first <- ifelse(group_index == 1L, ceiling(2 * cell$n / 3), floor(cell$n / 3))\n',
        '        batch <- as.numeric(within_group > first)\n',
        '        term <- term + outer(stats::rnorm(N_PROTEINS, 0, sqrt(cell$strength * RESIDUAL_VAR)), standardise(batch))\n'), paste0(
        '        if (identical(cell$layout, "bm")) {\n',
        '            batch <- within_group\n',
        '            for (j in 2:cell$n) term <- term + outer(stats::rnorm(N_PROTEINS, 0, sqrt(cell$strength * RESIDUAL_VAR)), standardise(as.numeric(batch == j)))\n',
        '        } else {\n',
        '            first <- if (identical(cell$layout, "bc")) ifelse(group_index == 1L, cell$n - 1L, 1L) else\n',
        '                ifelse(group_index == 1L, ceiling(2 * cell$n / 3), floor(cell$n / 3))\n',
        '            batch <- as.numeric(within_group > first)\n',
        '            term <- term + outer(stats::rnorm(N_PROTEINS, 0, sqrt(cell$strength * RESIDUAL_VAR)), standardise(batch))\n',
        '        }\n')),
    edit('if (cell$batch) design$batch <- batch', 'if (cell$batch) design$batch <- if (length(unique(batch)) > 2L) factor(batch) else batch'),
    edit('if (cell$batch) true_terms <- cbind(true_terms, batch = design$batch)', 'if (cell$batch) true_terms <- cbind(true_terms, k314BatchTerms(design$batch))'),
    edit('        rownames(design) <- design$Run\n', paste0(
        '        rownames(design) <- design$Run\n',
        '        k314 <- k314Setup(cell$cell, design, if (cell$batch) as.character(design$batch), seed)\n',
        '        arm_stats[["k314:run"]] <- k314$info\n')),
    edit('        `7` = \\() if (k_e > 0L) inModel(k_e, all_controls) else noRuv(),',
        '        `7` = \\() { k314GuardK(k_e, k314); if (k_e > 0L) inModel(k_e, all_controls) else noRuv() },'),
    edit('        `31` = \\() k313Arm(31L),', paste0(
        '        `51` = \\() {\n',
        '            k314ForceFail(51L, run)\n',
        '            state <- quantified\n',
        '            state@design_matrix <- k314$design\n',
        '            state@args$ruvCovariates <- list(k = 0L, ruv_mode = "none", ruv_k_rule = NA_character_, ruv_batch_column = "batch")\n',
        '            table <- k314LimpaTable(k314DaResult(state, FORMULA, CONTRAST, "Protein.Ids"), "Protein.Ids")\n',
        '            if (nzchar(Sys.getenv("K314_LIFECYCLE"))) {   # the lifecycle compares it with the carrier kernel\'s state\n',
        '                kernel <- NULL\n',
        '                state0 <- quantified\n',
        '                state0@design_matrix <- k314$design\n',
        '                quietly(kernel <- diaRuvCovariatesByRuleKernel(state0, k314LimpaParameters(1L, "batch_in_model"), k314Store))\n',
        '                direct <- k314LimpaTable(k314DaResult(kernel$final, FORMULA, CONTRAST, "Protein.Ids"), "Protein.Ids")\n',
        '                arm_stats[["k314:51"]] <<- list(direct_diff = k314MaxPDiff(table$id, table$p, direct$id, direct$p))\n',
        '            }\n',
        '            list(k = 0L, table = table)\n',
        '        },\n',
        '        `52` = \\() {\n',
        '            k314ForceFail(52L, run)\n',
        '            if (k_e == 0L) return(arm_functions[["51"]]())\n',
        '            k314GuardK(k_e, k314)\n',
        '            state <- quantified\n',
        '            state@design_matrix <- k314$design\n',
        '            kernel <- NULL\n',
        '            quietly(kernel <- diaRuvCovariatesByRuleKernel(state, k314LimpaParameters(k_e, "groups_all_features_batch"), k314Store))\n',
        '            final <- kernel$final\n',
        '            w <- final@design_matrix[grep("^W[0-9]+$", names(final@design_matrix))]\n',
        '            arm_stats[["k314:52"]] <<- list(w_batch_cancor = k314WBatchCancor(w, k314$declared))\n',
        '            list(k = ncol(w), table = k314LimpaTable(k314DaResult(final, FORMULA, CONTRAST, "Protein.Ids"), "Protein.Ids"))\n',
        '        },\n',
        '        `31` = \\() k313Arm(31L),'))
)
k314Run("S2", "s2_limpa.R", edits, commandArgs(TRUE))
