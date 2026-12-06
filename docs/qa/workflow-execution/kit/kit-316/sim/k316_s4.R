# KIT-316 run copy of S4 (lipidomics and metabolomics): the KIT-313 script s4_lipid_metab.R with the edits of KIT-314's
# run copy k314_s4.R and then the edits below, and no others (both are read at the pins of k316_common.R). Usage, from
# the repository root with the package loadable and OMP_NUM_THREADS=1 (K124_ARMS names the arms; arm 1 must be among them):
#   Rscript docs/qa/workflow-execution/kit/kit-316/sim/k316_s4.R <out dir> <runs per core cell> <runs per stress cell> <cores> <cells> [first run = 1]
# Edits: (1) the k316 columns on every row (the rows are written whole, so the wrappers of k313Complete add them);
# (2) the stream numbers of arms 61 to 65; (3) the new cells
# T025, T05, T1, CR, R6N12 and the rule cells BN and BA (C0's generator; KIT-314's nested and aliased layouts declared)
# with their seed indexes; the cell's strength where it has one (here the strength is the variance of the whole unwanted
# part over the median residual variance, 3 at the centre, split equally over the components present: in T025, T05 and
# T1 the drift and the factor take half of 0.25, 0.5 and 1 each); CR's factor scores are standardised and not made
# orthogonal to the groups (the same random draw, so no other cell's data moves; the drift keeps the run order nearest
# correlation 0 with the group score); (4) an unknown cell stops at start with a message; (5) the arms of a cell
# (k316Arms; BN and BA run arms 1 and 61) and one row, subset `full`, for an arm 61 to 65; (6) the run's declared design
# (the declaration k314_s4.R makes with k314Setup: the known batch in S8, the layouts in BN and BA and of KIT-314's cells;
# no batch column otherwise, although the generator's design always carries the two halves of the run as `batch`) and
# the generator record; (7) arms 61 to
# 65, which return arm 1's tables; (8) under K316_REDACT the table of the script's sharing check, which holds the k of C0,
# run 1, is not printed to the console (the check runs and stops the script as before; `s4-kernel-check.tsv` is written
# as before and is not uploaded by this ticket's requests); (9) every test's table carries its fit's standard errors
# (the harness's kernel and the package route of KIT-314's arms), and a reference arm's `full` row gains the column `se`
# (k316SeRatios against arm 1's tables of the same run, per assay).
# What the diagnostics read here. Before (arm 61): an object of raw intensities, 2^(log2 values), features and the five
# internal standards of each assay as rows, as the ITSD arm's object (arm I); the diagnostic scale is `raw_log2_median`
# with offset 0 (the panel's plain log2). The control list is the ten standards' ids (pos_ITSD_1 to 5, neg_ITSD_1 to 5;
# one list, five found per assay). The degraded list is the same ids on the contaminated standards (arm 9's: the first
# standard of each assay shifted in group B). After (arms 62 to 64), as omicsRuvDiagnosticsRunInputs gives it: per assay
# the log2 matrix that entered RUV (arm 7 and arm 31: the features; arm 8: the features and the standards), the factors
# of the arm's own estimate (arm 7: the package's, `runOmicsRuvFactors("groups_all_features", k = E, "user")` per assay,
# as k314_s4.R's arm 7 estimates them; arms 8 and 31: ruvW), the values the test uses (the features, without the standards) and, for arm 8, a
# kernel that repeats arm 8's estimate without the held-out rows (D8 never calls it: five controls per assay are below
# its size). An assay whose estimate the harness refuses has no factors, a key `<assay>.refused.status` with the reason,
# and makes the row `refused`.
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
source(file.path(dirname(this_file), "k316_common.R"))
edit <- function(from, to, all = FALSE) list(from = from, to = to, all = all)
edits <- list(
    edit('k314OverrideComplete()',
        'k314OverrideComplete()\nk316OverrideComplete(c("n_features", "n_true", "n_calls", "null_p05", "null_p01", "fdp", "power", "bias", "rmse"))'),
    edit('"51" = 51L, "52" = 52L)', '"51" = 51L, "52" = 52L, stats::setNames(61:65, 61:65))'),
    # the new cells and the rule cells, after the base cells and KIT-314's have their positions (KIT-314's loop, which
    # follows, gives its cells their indexes: BN and BA have the same ones here)
    edit('    for (i in seq_along(cells)) cells[[i]]$index <- i - 1L\n', paste0(
        '    for (i in seq_along(cells)) cells[[i]]$index <- i - 1L\n',
        '    k316_cells <- list(c(cell("T025", "stress"), list(strength = 0.25)), c(cell("T05", "stress"), list(strength = 0.5)),\n',
        '        c(cell("T1", "stress"), list(strength = 1)), c(cell("CR", "core"), list(random_tie = TRUE)),\n',
        '        cell("R6N12", "stress", n = 12L, rho = 0.6), cell("BN", "stress"), cell("BA", "stress"))\n',
        '    for (i in seq_along(k316_cells)) k316_cells[[i]]$index <- c(K316_CELL_INDEX, K314_CELL_INDEX[K316_RULE_CELLS])[[k316_cells[[i]]$id]]\n',
        '    cells <- c(cells, k316_cells)\n')),
    edit('armsOfCell <- function(cell) if (cell$id %in% names(K314_SPEC)) k314Arms(cell$id, arms_wanted, labels = TRUE) else armsOfCellK313(cell)\n', paste0(
        'armsOfCell <- function(cell) k316Arms(cell$id, if (cell$id %in% names(K314_SPEC)) k314Arms(cell$id, arms_wanted, labels = TRUE) else armsOfCellK313(cell),\n',
        '    if (!is.null(arms_wanted)) suppressWarnings(as.integer(arms_wanted)), labels = TRUE)\n')),
    # CR: the factor is a random direction (mean 0, variance 1), not made orthogonal to the group model
    edit('    e <- stats::residuals(stats::lm(stats::rnorm(n) ~ factor(design$group)))',
        '    e <- if (isTRUE(cell$random_tie)) stats::rnorm(n) else stats::residuals(stats::lm(stats::rnorm(n) ~ factor(design$group)))'),
    edit('    v_each <- if (length(components)) STRENGTH * MED_RES_VAR / length(components) else 0',
        '    v_each <- if (length(components)) (cell$strength %||% STRENGTH) * MED_RES_VAR / length(components) else 0'),
    # under K316_REDACT the sharing check's table (it holds the k of C0, run 1) is not printed; the check itself runs
    edit('    cat("A1 sharing check (C0, run 1), per assay:\\n"); print(diagnostics)\n', paste0(
        '    if (nzchar(Sys.getenv("K316_REDACT"))) cat("A1 sharing check (C0, run 1): table not printed (K316_REDACT)\\n") else {\n',
        '        cat("A1 sharing check (C0, run 1), per assay:\\n"); print(diagnostics)\n',
        '    }\n')),
    # arms 61 to 65
    edit('for (arm in K313_ARMS) armFunctions[[arm]] <- k313ArmFunction(arm)\n', paste0(
        'for (arm in K313_ARMS) armFunctions[[arm]] <- k313ArmFunction(arm)\n',
        '\n',
        '# ---- KIT-316: arms 61 to 65 (the diagnostics of the run; one row each, with arm 1 as its tables) ----------------------\n',
        'K316_RUN <- new.env()                                 # the columns of the arm that just ran (read by runOne)\n',
        'k316Standards <- function(view) unlist(lapply(view$assays, function(a) rownames(a$is)), use.names = FALSE)\n',
        'k316Object <- function(mats, design) {                # the script\'s object with the declared design\n',
        '    object <- lipidObject(mats, design)\n',
        '    object@design_matrix <- design\n',
        '    object\n',
        '}\n',
        'k316NoRuv <- function(view, refused = list()) {       # arm 1\'s tables; a refused assay makes the row `refused`\n',
        '    tables <- view$base()\n',
        '    for (assay in names(refused)) tables[[assay]] <- refused[[assay]]\n',
        '    list(tables = tables, k = c(NA_real_, NA_real_))\n',
        '}\n',
        '# The after stage of one arm\'s factors, as omicsRuvDiagnosticsRunInputs gives it: `standards` names the standards the\n',
        '# matrix that entered RUV holds (NULL: the features alone); `controls_of` as modelArm takes it.\n',
        'k316S4After <- function(view, controls_of, standards = NULL, supplied = FALSE, all_features = FALSE, label = "", factors_of = NULL, batch = FALSE) {\n',
        '    declared <- view$k316$design\n',
        '    inputs <- ruvDiagnosticsObjectInputs(k316Object(lapply(view$assays, function(a) if (is.null(standards)) a$y else rbind(a$y, a[[standards]])), declared))\n',
        '    estimated <- lapply(stats::setNames(ASSAYS, ASSAYS), function(assay) {\n',
        '        a <- view$assays[[assay]]\n',
        '        y <- completeY(a, if (!is.null(standards)) a[[standards]])\n',
        '        factorsOf <- function(y, ctl) if (isRefusal(ctl)) ctl else\n',
        '            ruvW(y, groupM(view$design), ctl, a$E, keep = view$design$Sample_ID, residual_df = residualDf(view))\n',
        '        w <- if (is.null(factors_of)) factorsOf(y, controls_of(a, assay, colnames(y))) else factors_of(assay)\n',
        '        kernel <- if (supplied) function(control_ids, excluded_ids) {   # the arm\'s estimate without the held-out rows\n',
        '            rest <- y[, !colnames(y) %in% excluded_ids, drop = FALSE]\n',
        '            value <- factorsOf(rest, colnames(rest) %in% control_ids)\n',
        '            if (isRefusal(value)) list(status = "refused", reason = value$reason, W = NULL) else list(status = "ok", reason = NA_character_, W = value)\n',
        '        }\n',
        '        list(w = if (is.matrix(w)) w, refusal = if (isRefusal(w)) w, kernel = kernel)\n',
        '    })\n',
        '    for (assay in ASSAYS) {\n',
        '        values <- inputs$assays[[assay]]$values\n',
        '        w <- estimated[[assay]]$w\n',
        '        inputs$assays[[assay]]$run <- k316RunOf(values, w, if (is.null(w)) 0L else ncol(w), all_features = all_features, supplied = supplied,\n',
        '            kernel = estimated[[assay]]$kernel, test_values = view$assays[[assay]]$y[, colnames(values), drop = FALSE])\n',
        '        if (batch) inputs$assays[[assay]]$run$batch_in_model <- TRUE   # KIT-314\'s batch designs: the batch is a term of the test\n',
        '    }\n',
        '    piece <- k316After(inputs, k316Standards(view), label, d8 = supplied)\n',
        '    refused <- Filter(Negate(is.null), lapply(estimated, `[[`, "refusal"))\n',
        '    for (assay in names(refused)) piece$leaves[[paste0(label, assay, ".refused.status")]] <- refused[[assay]]$reason\n',
        '    list(piece = piece, refused = refused, factors = lapply(estimated, `[[`, "w"), inputs = inputs)\n',
        '}\n',
        'armFunctions[["61"]] <- function(view) {\n',
        '    run <- view$k316$run\n',
        '    k316ForceFail(61L, run)\n',
        '    k316PeakReset()\n',
        '    declared <- view$k316$design\n',
        '    standards <- k316Standards(view)\n',
        '    raw <- function(slot) lapply(view$assays, function(a) 2^rbind(a$y, a[[slot]]))\n',
        '    inputs_of <- function(mats, design) {\n',
        '        inputs <- ruvDiagnosticsObjectInputs(k316Object(mats, design))\n',
        '        for (assay in names(inputs$assays)) inputs$assays[[assay]]$values <- k316ForcedRows(inputs$assays[[assay]]$values, run)\n',
        '        inputs\n',
        '    }\n',
        '    pieces <- list(k316Before(inputs_of(raw("is"), declared), standards))\n',
        '    if (view$cell$id %in% K316_DECOY_CELLS) pieces <- c(pieces, list(k316Before(inputs_of(raw("is"), k316DecoyDesign(declared)), standards, "decoy.")))\n',
        '    pieces <- c(pieces, list(k316Before(inputs_of(raw("isc"), declared), standards, "degraded.", parts = "cheap")))\n',
        '    direct <- NULL\n',
        '    if (nzchar(Sys.getenv("K316_LIFECYCLE"))) {\n',
        '        first <- ASSAYS[[1L]]\n',
        '        scaled <- ruvDiagnosticScale(k316ForcedRows(raw("is")[[first]], run), "raw_log2_median", 0)$values\n',
        '        direct <- k316Same(pieces[[1L]]$leaves, k316DirectBefore(scaled, declared, standards, first), first, c("d2", "d5"))\n',
        '    }\n',
        '    K316_RUN$pack <- k316Pack(pieces, direct, k316PeakMb())\n',
        '    k316NoRuv(view)\n',
        '}\n',
        '# The factors of arm 7 for one assay, as k314_s4.R\'s arm 7 (k314S4Arm7) estimates them: the package\'s, on the object\n',
        '# that carries the declared batch, no batch in the model; a matrix, NULL (k = 0) or a refusal.\n',
        'k316S4Arm7Factors <- function(view, assay) {\n',
        '    k <- view$assays[[assay]]$E\n',
        '    if (is.na(k)) return(refusal("k could not be estimated"))\n',
        '    if (k == 0L) return(NULL)\n',
        '    record <- k314S4Refuse(quiet(runOmicsRuvFactors(k314S4Object(view, assay), "groups_all_features", as.integer(k), "user"))$factors[[assay]])\n',
        '    if (isRefusal(record)) return(record)\n',
        '    if (identical(record$status, "refused")) return(refusal(record$reason))   # the package analyses the assay without RUV\n',
        '    record$W\n',
        '}\n',
        'armFunctions[["62"]] <- function(view) {              # arm 7\'s factors: all features, k = E\n',
        '    k316ForceFail(62L, view$k316$run)\n',
        '    k316PeakReset()\n',
        '    value <- k316S4After(view, allComplete, all_features = TRUE, factors_of = function(assay) k316S4Arm7Factors(view, assay))\n',
        '    first <- ASSAYS[[1L]]\n',
        '    direct <- if (nzchar(Sys.getenv("K316_LIFECYCLE")) && is.matrix(value$factors[[first]])) {\n',
        '        k316Same(value$piece$leaves, k316DirectAfter(view$assays[[first]]$y, view$k316$design, value$factors[[first]], first), first, c("d6", "d7"))\n',
        '    }\n',
        '    peak <- k316PeakMb()                                  # the instrument gate is not the arm\'s memory\n',
        '    K316_RUN$pack <- k316Pack(list(value$piece, k316T7Gate(value$inputs)), direct, peak)\n',
        '    k316NoRuv(view, value$refused)\n',
        '}\n',
        'armFunctions[["63"]] <- function(view) {              # arm 8\'s factors (the standards, k = E) with D8, and arm 9\'s\n',
        '    k316ForceFail(63L, view$k316$run)\n',
        '    k316PeakReset()\n',
        '    oracle <- k316S4After(view, standardsOnly, standards = "is", supplied = TRUE)\n',
        '    degraded <- tryCatch(k316S4After(view, standardsOnly, standards = "isc", supplied = TRUE, label = "degraded.")$piece,\n',
        '        error = function(e) list(leaves = list(degraded.refused = gsub("[\\r\\n\\t]+", " ", conditionMessage(e))), seconds = numeric()))\n',
        '    K316_RUN$pack <- k316Pack(list(oracle$piece, degraded), NULL, k316PeakMb())\n',
        '    k316NoRuv(view, oracle$refused)\n',
        '}\n',
        'armFunctions[["64"]] <- function(view) {              # arm 31\'s factors (first pass, share 0.75, k = E)\n',
        '    k316ForceFail(64L, view$k316$run)\n',
        '    k316PeakReset()\n',
        '    controls <- lapply(view$first_pass(), function(fp) fp$feature[ruvFirstPassRankControls(fp$p, k313Share("31"), k313Floor("31"))])\n',
        '    usable <- all(vapply(controls, length, integer(1L)) > 0L)\n',
        '    value <- k316S4After(view, function(a, assay, columns) {\n',
        '        if (!usable) return(refusal("an assay has no first-pass controls"))\n',
        '        columns %in% controls[[assay]]\n',
        '    })\n',
        '    K316_RUN$pack <- k316Pack(list(value$piece), NULL, k316PeakMb())\n',
        '    k316NoRuv(view, value$refused)\n',
        '}\n',
        '# The factors of arm 52 for one assay, as k314_s4.R\'s arm 52 (k314S4Arm52) estimates them: the package\'s, with the\n',
        '# declared batch; a matrix, NULL (k = 0) or a refusal.\n',
        'k316S4BatchFactors <- function(view, assay) {\n',
        '    k <- view$assays[[assay]]$E\n',
        '    if (k == 0L) return(NULL)\n',
        '    record <- k314S4Refuse(quiet(runOmicsRuvFactors(k314S4Object(view, assay), "groups_all_features", as.integer(k), "user", ruv_batch_column = "batch"))$factors[[assay]])\n',
        '    if (isRefusal(record)) return(record)\n',
        '    if (identical(record$status, "refused")) return(refusal(record$reason))\n',
        '    record$W\n',
        '}\n',
        'armFunctions[["65"]] <- function(view) {              # arms 51 and 52: the declared batch in the model, alone and with the factors\n',
        '    k316ForceFail(65L, view$k316$run)\n',
        '    k316PeakReset()\n',
        '    es <- vapply(ASSAYS, function(assay) as.numeric(view$assays[[assay]]$E), numeric(1L))\n',
        '    pieces <- k316BatchPieces(view$k316$design, "group", es,\n',
        '        function() k316S4After(view, allComplete, label = "a51.", factors_of = function(assay) NULL, batch = TRUE)$piece,\n',
        '        function() {\n',
        '            k314GuardK(max(es), K314_SETUP)                   # as arm 52; an assay the package refuses is a status of that assay\n',
        '            k316S4After(view, allComplete, label = "a52.", factors_of = function(assay) k316S4BatchFactors(view, assay), batch = TRUE)$piece\n',
        '        }, function(e) inherits(e, K314_REFUSAL_CLASSES))\n',
        '    K316_RUN$pack <- k316Pack(pieces, NULL, k316PeakMb())\n',
        '    k316NoRuv(view)\n',
        '}\n',
        '# The standard errors of the harness\'s kernel beside its table.\n',
        'k316LongTable <- function(value) k316WithSe(longTable(value$results), value$fit.eb)\n')),
    # the standard errors of every test beside its table: the harness's kernel, and the package route of KIT-314's arms
    edit('    longTable(quiet(runTestsContrastsLipidDA(data = m, contrast_strings = contrasts, design_matrix = design,',
        '    k316LongTable(quiet(runTestsContrastsLipidDA(data = m, contrast_strings = contrasts, design_matrix = design,'),
    edit('        eBayes_robust = TRUE, ruv_removed_k = removed_k))$results)', '        eBayes_robust = TRUE, ruv_removed_k = removed_k)))'),
    edit('quiet(runLipidsDA(object, ct, "~ 0 + group", 0.05, 0, TRUE, TRUE, ruv_factors = factors))$da_lipids_long',
        '(whole <- quiet(runLipidsDA(object, ct, "~ 0 + group", 0.05, 0, TRUE, TRUE, ruv_factors = factors)))$da_lipids_long'),
    edit('quiet(runMetabolitesDA(object, ct, "~ 0 + group", 0.05, 0, TRUE, TRUE, ruv_factors = factors))$da_metabolites_long',
        '(whole <- quiet(runMetabolitesDA(object, ct, "~ 0 + group", 0.05, 0, TRUE, TRUE, ruv_factors = factors)))$da_metabolites_long'),
    edit(paste0('        data.frame(feature = rows[[idc]], contrast = rows$comparison, est = rows$logFC, p = rows$P.Value, q = rows$fdr_qvalue,\n',
        '            bh = rows$fdr_value_bh, stringsAsFactors = FALSE)\n'), paste0(
        '        k316WithSe(data.frame(feature = rows[[idc]], contrast = rows$comparison, est = rows$logFC, p = rows$P.Value, q = rows$fdr_qvalue,\n',
        '            bh = rows$fdr_value_bh, stringsAsFactors = FALSE), whole$contrasts_results[[assay]]$fit.eb)\n')),
    # the script's sharing check compares the lipid kernel's table with the metabolomics kernel's by identity: it compares
    # the tables as before, without the attribute this copy adds to the first
    edit('kernels_equal <- kernels_equal && identical(k_l, k_m)',
        'kernels_equal <- kernels_equal && identical(`attr<-`(k_l, "k316_se", NULL), k_m)'),
    # the tables of the arm that just ran, for the reference arms' ratios to arm 1 (the `full` view's)
    edit('scoreArm <- function(result, view) {\n    tables <- result$tables\n',
        'scoreArm <- function(result, view) {\n    tables <- result$tables\n    K316_RUN$tables <- tables\n'),
    # the run number and the declared design travel with the data; the declaration and the generator records
    edit('    assign("K314_SETUP", k314, envir = globalenv())\n', paste0(
        '    assign("K314_SETUP", k314, envir = globalenv())\n',
        '    data$k316 <- list(run = run, design = if (is.null(k314)) data$design[, c("Sample_ID", "group")] else\n',
        '        data.frame(Sample_ID = k314$design$Run, group = k314$design$group, batch = k314$design$batch, stringsAsFactors = FALSE))\n')),
    edit('    if (!is.null(k314)) arm_stats[["k314:run"]] <- k314$info\n', paste0(
        '    if (!is.null(k314)) arm_stats[["k314:run"]] <- k314$info\n',
        '    arm_stats[["k316:gen"]] <- local({\n',
        '        d <- data$design\n',
        '        drift <- exp(-2 * (d$pos - 1) / (max(data$pos_q) - 1))\n',
        '        contrast <- (d$group == "B") - (d$group == "A")\n',
        '        decoy <- as.numeric(k316DecoyDesign(d)$batch == "d2")\n',
        '        complete <- function(assay) sum(rowSums(!is.finite(data$assays[[assay]]$y)) == 0L)\n',
        '        drifting <- !identical(cell$unwanted, "none")\n',
        '        k316Gen(n = cell$n, groups = cell$groups, components = switch(cell$unwanted, two = 2, three = 3, batch = 2, none = 0),\n',
        '            factors = as.numeric(data$has_factor), strength = cell$strength %||% STRENGTH, rho = cell$rho, missing = cell$missing,\n',
        '            features_pos = nrow(data$assays$pos$y), features_neg = nrow(data$assays$neg$y), complete_pos = complete("pos"), complete_neg = complete("neg"),\n',
        '            factor_group_cor = if (data$has_factor) stats::cor(data$f, contrast) else NA,\n',
        '            factor_decoy_cor = if (data$has_factor) stats::cor(data$f, decoy) else NA,\n',
        '            drift_group_cor = if (drifting) stats::cor(drift, contrast) else NA, drift_decoy_cor = if (drifting) stats::cor(drift, decoy) else NA)\n',
        '    })\n')),
    # one row (subset `full`) for an arm 61 to 65; its columns are read after it ran
    edit('            if (subset == "full" && arm %in% COMPLETE_ONLY && !same) next\n', paste0(
        '            if (subset == "full" && arm %in% COMPLETE_ONLY && !same) next\n',
        '            if (subset == "complete" && arm %in% as.character(K316_ARMS)) next\n')),
    edit('            rm(list = ls(K313_ASSAY_STATS), envir = K313_ASSAY_STATS)\n', paste0(
        '            rm(list = ls(K313_ASSAY_STATS), envir = K313_ASSAY_STATS)\n',
        '            K316_RUN$pack <- NULL\n',
        '            K316_RUN$tables <- NULL\n')),
    edit('arm_stats[[arm]] <- k313CombineStats(as.list(K313_ASSAY_STATS))\n', paste0(
        'arm_stats[[arm]] <- k313CombineStats(as.list(K313_ASSAY_STATS))\n',
        '            if (arm %in% as.character(K316_ARMS)) arm_stats[[paste0("k316:", arm)]] <- K316_RUN$pack\n',
        '            if (subset == "full" && arm == "1") K316_RUN$first <- K316_RUN$tables\n',
        '            if (subset == "full" && !(arm %in% as.character(K316_ARMS)) && identical(scored$status, "ok") && !is.null(K316_RUN$first)) {\n',
        '                arm_stats[[paste0("k316:", arm)]] <- k316SeRatios(K316_RUN$tables, K316_RUN$first, arm = arm,\n',
        '                    lapply(view$assays, function(a) rownames(a$y)[rowSums(!is.finite(a$y)) == 0L]))\n',
        '            }\n')),
    # arm 61 does not use E: its seconds stay its own
    edit('c("1", "2", "3", "4", "5", "6", "11", "13", "17", "22", "I", "L")', 'c("1", "2", "3", "4", "5", "6", "11", "13", "17", "22", "I", "L", "61")'),
    edit('    if (!identical(cells_arg, "all")) cells <- cells[strsplit(cells_arg, ",")[[1L]]]\n', paste0(
        '    if (!identical(cells_arg, "all")) cells <- cells[strsplit(cells_arg, ",")[[1L]]]\n',
        '    if (any(vapply(cells, is.null, logical(1L)))) stop("unknown cell(s) in: ", cells_arg, call. = FALSE)\n')),
    edit('expand.grid(arm = arms, subset = "complete", stringsAsFactors = FALSE))',
        'expand.grid(arm = setdiff(arms, as.character(K316_ARMS)), subset = "complete", stringsAsFactors = FALSE))')
)
k316Run("S4", "s4_lipid_metab.R", "k314_s4.R", edits, commandArgs(TRUE))
