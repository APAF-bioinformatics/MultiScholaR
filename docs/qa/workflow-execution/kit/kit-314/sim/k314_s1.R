# KIT-314 run copy of S1 (classic proteomics): the KIT-313 script s1_classic.R with the edits below and no others (the base is
# read from K314_BASE_DIR, see k314_common.R). Usage as the base script (from the repository root, after the package is loadable):
#   Rscript docs/qa/workflow-execution/kit/kit-314/sim/k314_s1.R <out dir> <runs per core cell> <runs per stress cell> <cores> [cells = all] [first run = 1]
# `all` is the twelve k314 cells (S8 = B1, B0, BP25, BP50, BU, BC, BM, BN, BA, C0-k314, C3-k314, C4-k314, S8-k314); BN and BA
# assert `aliased` and write k314-declarations-s1.tsv. Edits: (1) K314_ARGS and the KIT-313 common file from K314_BASE_DIR,
# with the k314 columns added to every row; (2) the k314 cells in the cell table, their seed indexes, and the batch layouts
# BC (5 : 1 per group pair) and BM (six batches of two, one sample of each group each, a step per batch contrast); (3) the
# declaration of each run (k314Setup) and arms 51 and 52 through the package's batch routes, arm 7 guarded by the extended
# k limit; (4) the package's refusal classes counted as refusals (scored as arm 1); (5) the arms of a k314 cell; (6) arm 17 through the package's no-factor kernel (pre-run decision, see predictions-sim-lifecycle.md).
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
source(file.path(dirname(this_file), "k314_common.R"))
edit <- function(from, to, all = FALSE) list(from = from, to = to, all = all)
edits <- list(
    edit('args <- commandArgs(TRUE)', 'args <- K314_ARGS'),
    edit('file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])), "k313_common.R")',
        'file.path(K314_BASE_DIR, "k313_common.R")', all = TRUE),
    edit('source(file.path(K314_BASE_DIR, "k313_common.R"))', 'source(file.path(K314_BASE_DIR, "k313_common.R"))\nk314OverrideComplete()'),
    edit('inherits(e, c("s1_refusal", "prot_ruv_insufficient_controls", "prot_ruv_empty_result"))',
        'inherits(e, c("s1_refusal", "prot_ruv_insufficient_controls", "prot_ruv_empty_result", K314_REFUSAL_CLASSES))'),
    edit('"seconds", K313_COLUMNS)', '"seconds", K313_COLUMNS, K314_COLUMNS)'),
    edit('cell_names <- names(cell_table)', paste0(
        'cell_table <- c(cell_table, list(B0 = list(), BP25 = list(batch = TRUE), BP50 = list(batch = TRUE),\n',
        '    BU = list(batch = TRUE, rho = 0.3), BC = list(batch = TRUE, batch_layout = "bc"), BM = list(batch = TRUE, batch_layout = "bm"),\n',
        '    `C0-k314` = list(), `C3-k314` = list(factors = 0L), `C4-k314` = list(share = 0), `S8-k314` = list(batch = TRUE)))\n',
        'cell_names <- names(cell_table)')),
    edit('cell_index <- function(cell) match(cell, cell_names) - 1L',
        'cell_index <- function(cell) if (cell %in% names(K314_CELL_INDEX)) K314_CELL_INDEX[[cell]] else match(cell, cell_names) - 1L'),
    edit('arms_of <- function(cell) {', paste0(
        'arms_of <- function(cell) if (cell %in% names(K314_SPEC)) k314Arms(cell, arms_wanted) else arms_of_k313(cell)\n',
        'arms_of_k313 <- function(cell) {')),
    # the batch layouts of BC and BM (S8's layout and every other cell are untouched)
    edit('    if (p$batch) {\n        batch <- character(n_samples)',
        '    if (p$batch && !identical(p$batch_layout, "bm")) {\n        batch <- character(n_samples)'),
    edit('first <- if (level == "control") 4L else 2L',
        'first <- if (identical(p$batch_layout, "bc")) { if (level == "control") 5L else 1L } else if (level == "control") 4L else 2L'),
    edit('    scores <- NULL\n    for (f in seq_len(p$factors)) {', paste0(
        '    if (p$batch && identical(p$batch_layout, "bm")) {\n',
        '        batch <- character(n_samples)\n',
        '        for (level in group_levels) batch[groups == level] <- paste0("b", seq_len(p$n))\n',
        '        for (b in 2:p$n) {\n',
        '            step <- scale1(batch == paste0("b", b))\n',
        '            basis <- cbind(basis, step)\n',
        '            unwanted <- cbind(unwanted, step)\n',
        '            loadings <- cbind(loadings, stats::rnorm(m, 0, tau))\n',
        '        }\n',
        '    }\n',
        '    scores <- NULL\n    for (f in seq_len(p$factors)) {')),
    # the declaration of each run and the run's record
    edit('    x <- sim$x; design <- sim$design; complete <- sim$complete\n', paste0(
        '    x <- sim$x; design <- sim$design; complete <- sim$complete\n',
        '    k314 <- k314Setup(cell, design, if (sim$has_batch) as.character(design$batch), seed)\n')),
    edit('    arm_stats <- list()\n    object <- function(technical) {',
        '    arm_stats <- list()\n    arm_stats[["k314:run"]] <- k314$info\n    object <- function(technical) {'),
    edit('        `7` = function() in_model(all_controls, E(), "no_tech"),',
        '        `7` = function() { k314GuardK(E(), k314); in_model(all_controls, E(), "no_tech") },'),
    # arm 17 (the true batch in the model) through the package's no-factor kernel with the same settings as arm 51 (exact = FALSE,
    # TREAT trend and robust, M30, the per-feature rule), so that arm 51 against arm 17 tests the wiring of the batch term alone
    edit('        `17` = function() list(tab = da(x, design, NULL, "batch"), k = 0L),', paste0(
        '        `17` = function() {\n',
        '            value <- NULL\n',
        '            quietly(value <- runProtRuvModelContrasts(x, test_settings$contrast, design, paste(test_settings$formula_string, "+ batch"),\n',
        '                treat_lfc_cutoff = test_settings$treat_lfc_cutoff, eBayes_trend = test_settings$eBayes_trend,\n',
        '                eBayes_robust = test_settings$eBayes_robust, group_id = "group", technical_replicate_id = "tech_rep_group",\n',
        '                exact = FALSE, batch_column = "batch"))\n',
        '            list(tab = k314ProtTable(value), k = 0L)\n',
        '        },')),
    edit('        `31` = function() k313_arm(31L),', paste0(
        '        `51` = function() {\n',
        '            k314ForceFail(51L, run)\n',
        '            declared_object <- declareProtRuvNoFactors(make_object(x, k314$design, "tech_rep_group"),\n',
        '                list(ruv_design = "batch_in_model", ruv_batch_column = "batch"))\n',
        '            resolved <- resolveProtRuvModelInput(declared_object, test_settings$formula_string)\n',
        '            value <- NULL\n',
        '            quietly(value <- runProtRuvModelContrasts(x, test_settings$contrast, k314$design, resolved$formula_used,\n',
        '                treat_lfc_cutoff = test_settings$treat_lfc_cutoff, eBayes_trend = test_settings$eBayes_trend,\n',
        '                eBayes_robust = test_settings$eBayes_robust, group_id = "group", technical_replicate_id = "tech_rep_group",\n',
        '                exact = FALSE, batch_column = "batch"))\n',
        '            tab <- k314ProtTable(value)\n',
        '            if (nzchar(Sys.getenv("K314_LIFECYCLE"))) {   # the lifecycle compares it with the whole DA route\n',
        '                direct <- k314DaResult(declared_object, test_settings$formula_string, paste0("treated_vs_control=", test_settings$contrast), "Protein.Group")\n',
        '                arm_stats[["k314:51"]] <<- list(direct_diff = k314MaxPDiff(tab$id, tab$p,\n',
        '                    as.character(direct$contrasts_results_table$Protein.Group), direct$contrasts_results_table$raw_pvalue))\n',
        '            }\n',
        '            list(tab = tab, k = 0L)\n',
        '        },\n',
        '        `52` = function() {\n',
        '            k314ForceFail(52L, run)\n',
        '            k <- E()\n',
        '            if (k == 0L) return(arm_functions[["51"]]())\n',
        '            k314GuardK(k, k314)\n',
        '            normalised <- make_object(x, k314$design, "tech_rep_group")\n',
        '            factors <- NULL\n',
        '            quietly(factors <- computeProtRuvModelFactors(normalised, ruv_k = k, ruv_k_rule = "user",\n',
        '                ruv_grouping_variable = "group", ruv_batch_column = "batch"))\n',
        '            arm_stats[["k314:52"]] <<- list(w_batch_cancor = k314WBatchCancor(factors$W,\n',
        '                k314$declared[match(rownames(factors$W), k314$design$Run)]))\n',
        '            design_w <- k314$design\n',
        '            for (i in seq_len(factors$k)) design_w[[paste0("W", i)]] <- unname(factors$W[design_w$Run, i])\n',
        '            with_w <- normalised\n',
        '            with_w@design_matrix <- design_w\n',
        '            formula_used <- protRuvBatchModel(with_w, paste(c(test_settings$formula_string, paste0("W", seq_len(factors$k))), collapse = " + "), "batch")\n',
        '            value <- NULL\n',
        '            quietly(value <- runProtRuvModelContrasts(x, test_settings$contrast, design_w, formula_used,\n',
        '                treat_lfc_cutoff = test_settings$treat_lfc_cutoff, eBayes_trend = test_settings$eBayes_trend,\n',
        '                eBayes_robust = test_settings$eBayes_robust, group_id = "group", technical_replicate_id = "tech_rep_group",\n',
        '                exact = TRUE, batch_column = "batch"))\n',
        '            list(tab = k314ProtTable(value), k = factors$k)\n',
        '        },\n',
        '        `31` = function() k313_arm(31L),'))
)
k314Run("S1", "s1_classic.R", edits, commandArgs(TRUE))
