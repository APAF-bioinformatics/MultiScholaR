# KIT-316 run copy of S2 (DIA with limpa): the KIT-313 script s2_limpa.R with the edits of KIT-314's run copy k314_s2.R and
# then the edits below, and no others (both are read at the pins of k316_common.R). Usage, from the repository root with
# the package loadable (K124_ARMS names the arms, arm 1 among them; K124_FIRST_RUN is the first run number, as in the
# base: a sixth argument is not read by this script):
#   K124_FIRST_RUN=<first run> Rscript docs/qa/workflow-execution/kit/kit-316/sim/k316_s2.R <out dir> <runs per core cell> <runs per stress cell> <cores> <cells>
# Edits: (1) the k316 columns on every row (this script writes whatever columns its rows carry, so the wrapper of
# k313Complete is the whole of it); (2) the new cells T025, T05, T1, CR, R6N12 and the rule cells BN and BA (C0's
# generator; KIT-314's layouts declared) with their seed indexes. This script draws the factor scores of every cell
# without an orthogonalisation (w = rho g + sqrt(1 - rho^2) z, z normal: the tie to the groups is rho in expectation
# and random run by run), so CR is the centre's generator under its own seed index and no line of the generator
# changes; (3) the arms of a cell (k316Arms); an arm 61 to 65 writes one row (the script has the subset `full` only);
# (4) the run's generator record; (5) the degraded list is drawn (its own stream, 100 * seed + 9, as before) also when
# arm 61 or 63 runs without arm 9; (6) under K316_REDACT the run's k = E, the residual variance, the fitted DPC and the
# sweep's values are blank in s2-data.tsv; (7) arms 61 to 65; (8) every test's table carries its fit's standard errors
# (the route's test and the DA results of arms 51 and 52), and a reference arm's row gains the column `se`
# (k316SeRatios against arm 1; the standard errors are the weighted fit's, as the test's own).
# The after stage is given what diaRuvDiagnosticsRunInputs gives it on this route: the matrix that entered RUV is the
# quantified protein table, the test's values are the EList's (D7 is computed on them without the precision weights
# of dpcDE), the factors are the arm's own (computeRuvCovariates), and D8's kernel is the route's
# (computeDiaRuvCovariatesByRule with the supplied list and the run's k on the table without the held-out proteins).
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
source(file.path(dirname(this_file), "k316_common.R"))
edit <- function(from, to, all = FALSE) list(from = from, to = to, all = all)
edits <- list(
    edit('k314OverrideComplete()',
        'k314OverrideComplete()\nk316OverrideComplete(c("n_features", "n_true", "n_calls", "null_p05", "null_p01", "fdp", "power", "bias", "rmse"))'),
    # the standard errors of every test beside its table, and the reference arms' ratios to arm 1 (no value is missing
    # in the quantified table: every protein is measured in every sample)
    edit(paste0('    data.frame(id = rownames(table), logFC = table$logFC, p = table$raw_pvalue, q = table$fdr_qvalue,\n',
        '        stringsAsFactors = FALSE)\n}'), paste0(
        '    k316WithSe(data.frame(id = rownames(table), logFC = table$logFC, p = table$raw_pvalue, q = table$fdr_qvalue,\n',
        '        stringsAsFactors = FALSE), result$fit.eb)\n}')),
    edit('k314LimpaTable(k314DaResult(', 'k316LimpaTable(k314DaResult(', all = TRUE),
    edit('        rows[[i]] <- runRow(cell, run, seed, arm, "ok", outcome$k, measures, seconds)\n', paste0(
        '        rows[[i]] <- runRow(cell, run, seed, arm, "ok", outcome$k, measures, seconds)\n',
        '        if (!(arm %in% K316_ARMS) && !is.null(first)) {\n',
        '            arm_stats[[paste0("k316:", arm)]] <- k316SeRatios(outcome$table, first, ids[rowSums(!is.finite(elist$E)) == 0L])\n',
        '        }\n')),
    edit('`S8-k314` = list(batch = TRUE)\n    )', paste0(
        '`S8-k314` = list(batch = TRUE),\n',
        '        T025 = list(strength = 0.25), T05 = list(strength = 0.5), T1 = list(strength = 1), CR = list(),\n',
        '        R6N12 = list(n = 12L, rho = 0.6), BN = list(), BA = list()\n    )')),
    edit('index = if (name %in% names(K314_CELL_INDEX))',
        'index = if (name %in% names(K316_CELL_INDEX)) K316_CELL_INDEX[[name]] else if (name %in% names(K314_CELL_INDEX))'),
    edit('armsFor <- function(cell) if (cell$cell %in% names(K314_SPEC)) k314Arms(cell$cell, arms_wanted) else armsForK313(cell)',
        'armsFor <- function(cell) k316Arms(cell$cell, if (cell$cell %in% names(K314_SPEC)) k314Arms(cell$cell, arms_wanted) else armsForK313(cell), arms_wanted)'),
    # under K316_REDACT no k and no estimate of the run leaves it in s2-data.tsv (the generator's settings and the seconds stay)
    edit('    values <- utils::modifyList(fields, values)\n', paste0(
        '    values <- utils::modifyList(fields, values)\n',
        '    if (nzchar(Sys.getenv("K316_REDACT"))) values[c("k_e", "residual_var_median", "dpc_intercept_fit", "dpc_slope_fit", "sweep_k", "sweep_percentage", "sweep_controls")] <- NA\n')),
    # the run generator record: the settings and the first factor realised correlation with the scored contrast and with
    # the decoy layout
    edit('        arm_stats[["k314:run"]] <- k314$info\n', paste0(
        '        arm_stats[["k314:run"]] <- k314$info\n',
        '        arm_stats[["k316:gen"]] <- k316Gen(n = cell$n, groups = cell$groups, factors = cell$factors, strength = cell$strength, rho = cell$rho,\n',
        '            missing = cell$missing, features = nrow(elist$E), complete = sum(rowSums(!is.finite(elist$E)) == 0L),\n',
        '            factor_group_cor = sim$factor_group_cor,\n',
        '            factor_decoy_cor = if (cell$factors > 0L) stats::cor(sim$scores[, 1L], as.numeric(k316DecoyDesign(design)$batch == "d2")) else NA)\n')),
    # the degraded list for arms 61 and 63 also when arm 9 is not run (the same draw on arm 9 stream; no other stream moves)
    edit('    degraded <- if (9L %in% armsFor(cell)) {',
        '    degraded <- if (9L %in% armsFor(cell) || (cell$effects > 0 && any(c(61L, 63L) %in% armsFor(cell)))) {'),
    edit('        `31` = \\() k313Arm(31L),', paste0(
        '        `61` = function() {\n',
        '            k316ForceFail(61L, run)\n',
        '            k316PeakReset()\n',
        '            declared <- if (is.null(k314)) design else k314$design\n',
        '            values <- k316ForcedRows(elist$E, run)\n',
        '            oracle_ids <- ids[oracle]\n',
        '            inputs_of <- function(d) {                        # the quantified state, as the normalisation tab reads it\n',
        '                state <- quantified\n',
        '                state@design_matrix <- d\n',
        '                state@protein_quant_table <- quantified@protein_quant_table[ids %in% rownames(values), , drop = FALSE]\n',
        '                ruvDiagnosticsObjectInputs(state)\n',
        '            }\n',
        '            pieces <- list(k316Before(inputs_of(declared), oracle_ids))\n',
        '            if (cell$cell %in% K316_DECOY_CELLS) pieces <- c(pieces, list(k316Before(inputs_of(k316DecoyDesign(design)), oracle_ids, "decoy.")))\n',
        '            if (!is.null(degraded)) pieces <- c(pieces, list(k316Before(inputs_of(declared), ids[degraded], "degraded.", parts = "cheap")))\n',
        '            direct <- NULL\n',
        '            if (nzchar(Sys.getenv("K316_LIFECYCLE"))) {\n',
        '                scaled <- sweep(values, 2L, apply(values, 2L, stats::median, na.rm = TRUE))\n',
        '                direct <- k316Same(pieces[[1L]]$leaves, k316DirectBefore(scaled, declared, oracle_ids, "proteins"), "proteins", c("d2", "d5"))\n',
        '            }\n',
        '            arm_stats[["k316:61"]] <<- k316Pack(pieces, direct, k316PeakMb())\n',
        '            noRuv()\n',
        '        },\n',
        '        `62` = function() {                                   # arm 7 factors (all proteins, k = E)\n',
        '            k316ForceFail(62L, run)\n',
        '            k316PeakReset()\n',
        '            declared <- if (is.null(k314)) design else k314$design\n',
        '            factors <- if (k_e > 0L) factorsOf(k_e, all_controls)\n',
        '            state <- quantified\n',
        '            state@design_matrix <- declared\n',
        '            inputs <- ruvDiagnosticsObjectInputs(state)\n',
        '            inputs$assays$proteins$run <- k316RunOf(inputs$assays$proteins$values, factors$W, k_e, all_features = TRUE, test_values = elist$E)\n',
        '            piece <- k316After(inputs, ids[oracle])\n',
        '            direct <- if (nzchar(Sys.getenv("K316_LIFECYCLE")) && k_e > 0L) k316Same(piece$leaves, k316DirectAfter(elist$E, declared, factors$W, "proteins"), "proteins", c("d6", "d7"))\n',
        '            arm_stats[["k316:62"]] <<- k316Pack(list(piece), direct, k316PeakMb())\n',
        '            noRuv()\n',
        '        },\n',
        '        `63` = function() {                                   # arm 8 factors (oracle controls, k = E) and arm 9 (degraded), with D8\n',
        '            k316ForceFail(63L, run)\n',
        '            k316PeakReset()\n',
        '            one_list <- function(controls, label) {\n',
        '                factors <- if (k_e > 0L) factorsOf(k_e, controls)\n',
        '                kernel <- function(control_ids, excluded_ids) {       # the route kernel, as diaRuvDiagnosticsRunInputs builds it\n',
        '                    subset <- quantified\n',
        '                    subset@protein_quant_table <- quantified@protein_quant_table[!ids %in% excluded_ids, , drop = FALSE]\n',
        '                    tryCatch({\n',
        '                        estimated <- NULL\n',
        '                        quietly(estimated <- computeDiaRuvCovariatesByRule(subset, resolveDIARuvCovariatesParameters(list(), grouping = "group",\n',
        '                            ruv_mode = "covariates", ruv_control_rule = "supplied_list", ruv_k_rule = "user", ruv_k = k_e, ruv_control_ids = control_ids)))\n',
        '                        if (!identical(estimated$status, "ok") || !is.matrix(estimated$factors$W)) {\n',
        '                            list(status = "refused", reason = estimated$reason %||% "no factor was estimated", W = NULL)\n',
        '                        } else {\n',
        '                            list(status = "ok", reason = NA_character_, W = estimated$factors$W)\n',
        '                        }\n',
        '                    }, error = function(e) list(status = "refused", reason = conditionMessage(e), W = NULL))\n',
        '                }\n',
        '                inputs <- ruvDiagnosticsObjectInputs(quantified)\n',
        '                inputs$assays$proteins$run <- k316RunOf(inputs$assays$proteins$values, factors$W, k_e, all_features = FALSE, supplied = TRUE,\n',
        '                    kernel = kernel, test_values = elist$E)\n',
        '                k316After(inputs, ids[controls], label, d8 = TRUE)\n',
        '            }\n',
        '            pieces <- list(one_list(oracle, ""))\n',
        '            if (!is.null(degraded)) pieces <- c(pieces, list(tryCatch(one_list(degraded, "degraded."),\n',
        '                error = function(e) list(leaves = list(degraded.refused = gsub("[\\r\\n\\t]+", " ", conditionMessage(e))), seconds = numeric()))))\n',
        '            arm_stats[["k316:63"]] <<- k316Pack(pieces, NULL, k316PeakMb())\n',
        '            noRuv()\n',
        '        },\n',
        '        `64` = function() {                                   # arm 31 factors (first pass, share 0.75, k = E)\n',
        '            k316ForceFail(64L, run)\n',
        '            k316PeakReset()\n',
        '            controls <- ruvFirstPassRankControls(first$p, k313Share(31L), k313Floor(31L))\n',
        '            factors <- if (k_e > 0L) factorsOf(k_e, controls)\n',
        '            inputs <- ruvDiagnosticsObjectInputs(quantified)\n',
        '            inputs$assays$proteins$run <- k316RunOf(inputs$assays$proteins$values, factors$W, k_e, all_features = FALSE, test_values = elist$E)\n',
        '            arm_stats[["k316:64"]] <<- k316Pack(list(k316After(inputs, ids[oracle])), NULL, k316PeakMb())\n',
        '            noRuv()\n',
        '        },\n',
        '        `65` = function() {                                   # arms 51 and 52: the declared batch in the model, alone and with the factors\n',
        '            k316ForceFail(65L, run)\n',
        '            k316PeakReset()\n',
        '            declaredState <- function() {\n',
        '                state <- quantified\n',
        '                state@design_matrix <- k314$design\n',
        '                state\n',
        '            }\n',
        '            after <- function(W, k_used, label) {\n',
        '                inputs <- ruvDiagnosticsObjectInputs(declaredState())\n',
        '                inputs$assays$proteins$run <- k316BatchRunOf(inputs$assays$proteins$values, W, k_used, test_values = elist$E)\n',
        '                k316After(inputs, ids[oracle], label)\n',
        '            }\n',
        '            pieces <- k316BatchPieces(k314$design, "group", k_e, function() after(NULL, 0L, "a51."), function() {\n',
        '                k314GuardK(k_e, k314)                         # as arm 52: the carrier kernel of the batch design\n',
        '                kernel <- NULL\n',
        '                quietly(kernel <- diaRuvCovariatesByRuleKernel(declaredState(), k314LimpaParameters(k_e, "groups_all_features_batch"), k314Store))\n',
        '                final_design <- as.data.frame(kernel$final@design_matrix)\n',
        '                w <- as.matrix(final_design[grep("^W[0-9]+$", names(final_design))])\n',
        '                rownames(w) <- as.character(final_design$Run)\n',
        '                after(w, ncol(w), "a52.")\n',
        '            }, function(e) inherits(e, K314_REFUSAL_CLASSES) || grepl(REFUSALS, conditionMessage(e)))\n',
        '            arm_stats[["k316:65"]] <<- k316Pack(pieces, NULL, k316PeakMb())\n',
        '            noRuv()\n',
        '        },\n',
        '        `31` = \\() k313Arm(31L),'))
)
k316Run("S2", "s2_limpa.R", "k314_s2.R", edits, commandArgs(TRUE))
