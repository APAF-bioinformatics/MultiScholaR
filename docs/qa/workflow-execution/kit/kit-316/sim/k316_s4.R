# KIT-316 run copy of S4 (lipidomics and metabolomics): the KIT-313 script s4_lipid_metab.R with the edits below and no
# others (read at the pin of k316_common.R; KIT-314 has no run copy of this script, so every edit is listed here). Usage,
# from the repository root with the package loadable and OMP_NUM_THREADS=1 (K124_ARMS names the arms; arm 1 must be among them):
#   Rscript docs/qa/workflow-execution/kit/kit-316/sim/k316_s4.R <out dir> <runs per core cell> <runs per stress cell> <cores> <cells> [first run = 1]
# Edits: (1) K314_ARGS, the KIT-313 common file from K314_BASE_DIR, the k314 and k316 columns on every row (the rows are
# written whole, so the wrappers of k313Complete add them); (2) the stream numbers of arms 61 to 65; (3) the new cells
# T025, T05, T1, CR, R6N12 and the rule cells BN and BA (C0's generator; KIT-314's nested and aliased layouts declared)
# with their seed indexes; the cell's strength where it has one (here the strength is the variance of the whole unwanted
# part over the median residual variance, 3 at the centre, split equally over the components present: in T025, T05 and
# T1 the drift and the factor take half of 0.25, 0.5 and 1 each); CR's factor scores are standardised and not made
# orthogonal to the groups (the same random draw, so no other cell's data moves; the drift keeps the run order nearest
# correlation 0 with the group score); (4) an unknown cell stops at start with a message; (5) the arms of a cell
# (k316Arms; BN and BA run arms 1 and 61) and one row, subset `full`, for an arm 61 to 65; (6) the run's declared design
# (k314Setup: the known batch in S8, the layouts in BN and BA; no batch column otherwise, although the generator's design
# always carries the two halves of the run as `batch`), its declaration record and the generator record; (7) arms 61 to
# 65, which return arm 1's tables; (8) under K316_REDACT the table of the script's sharing check, which holds the k of C0,
# run 1, is not printed to the console (the check runs and stops the script as before; `s4-kernel-check.tsv` is written
# as before and is not uploaded by this ticket's requests).
# What the diagnostics read here. Before (arm 61): an object of raw intensities, 2^(log2 values), features and the five
# internal standards of each assay as rows, as the ITSD arm's object (arm I); the diagnostic scale is `raw_log2_median`
# with offset 0 (the panel's plain log2). The control list is the ten standards' ids (pos_ITSD_1 to 5, neg_ITSD_1 to 5;
# one list, five found per assay). The degraded list is the same ids on the contaminated standards (arm 9's: the first
# standard of each assay shifted in group B). After (arms 62 to 64), as omicsRuvDiagnosticsRunInputs gives it: per assay
# the log2 matrix that entered RUV (arm 7 and arm 31: the features; arm 8: the features and the standards), the factors
# of the arm's own estimate (ruvW), the values the test uses (the features, without the standards) and, for arm 8, a
# kernel that repeats arm 8's estimate without the held-out rows (D8 never calls it: five controls per assay are below
# its size). An assay whose estimate the harness refuses has no factors, a key `<assay>.refused.status` with the reason,
# and makes the row `refused`.
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
source(file.path(dirname(this_file), "k316_common.R"))
edit <- function(from, to, all = FALSE) list(from = from, to = to, all = all)
edits <- list(
    edit('args <- commandArgs(trailingOnly = TRUE)', 'args <- K314_ARGS'),
    edit('file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])), "k313_common.R")',
        'file.path(K314_BASE_DIR, "k313_common.R")', all = TRUE),
    edit('source(file.path(K314_BASE_DIR, "k313_common.R"))', paste0(
        'source(file.path(K314_BASE_DIR, "k313_common.R"))\n',
        'k314OverrideComplete()\n',
        'k316OverrideComplete(c("n_features", "n_true", "n_calls", "null_p05", "null_p01", "fdp", "power", "bias", "rmse"))')),
    edit('stats::setNames(as.integer(K313_ARMS), K313_ARMS))', 'stats::setNames(as.integer(K313_ARMS), K313_ARMS), stats::setNames(61:65, 61:65))'),
    # the new cells and the rule cells, after the base cells have their indexes
    edit('    for (i in seq_along(cells)) cells[[i]]$index <- i - 1L\n', paste0(
        '    for (i in seq_along(cells)) cells[[i]]$index <- i - 1L\n',
        '    k316_cells <- list(c(cell("T025", "stress"), list(strength = 0.25)), c(cell("T05", "stress"), list(strength = 0.5)),\n',
        '        c(cell("T1", "stress"), list(strength = 1)), c(cell("CR", "core"), list(random_tie = TRUE)),\n',
        '        cell("R6N12", "stress", n = 12L, rho = 0.6), cell("BN", "stress"), cell("BA", "stress"))\n',
        '    for (i in seq_along(k316_cells)) k316_cells[[i]]$index <- c(K316_CELL_INDEX, K314_CELL_INDEX[K316_RULE_CELLS])[[k316_cells[[i]]$id]]\n',
        '    cells <- c(cells, k316_cells)\n')),
    edit('armsOfCell <- function(cell) {', paste0(
        'armsOfCell <- function(cell) k316Arms(cell$id, if (cell$id %in% K316_RULE_CELLS) "1" else armsOfCellK313(cell),\n',
        '    if (!is.null(arms_wanted)) suppressWarnings(as.integer(arms_wanted)), labels = TRUE, declared = FALSE)\n',
        'armsOfCellK313 <- function(cell) {')),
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
        'k316S4After <- function(view, controls_of, standards = NULL, supplied = FALSE, all_features = FALSE, label = "") {\n',
        '    declared <- view$k316$design\n',
        '    inputs <- ruvDiagnosticsObjectInputs(k316Object(lapply(view$assays, function(a) if (is.null(standards)) a$y else rbind(a$y, a[[standards]])), declared))\n',
        '    estimated <- lapply(stats::setNames(ASSAYS, ASSAYS), function(assay) {\n',
        '        a <- view$assays[[assay]]\n',
        '        y <- completeY(a, if (!is.null(standards)) a[[standards]])\n',
        '        factorsOf <- function(y, ctl) if (isRefusal(ctl)) ctl else\n',
        '            ruvW(y, groupM(view$design), ctl, a$E, keep = view$design$Sample_ID, residual_df = residualDf(view))\n',
        '        w <- factorsOf(y, controls_of(a, assay, colnames(y)))\n',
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
        '    }\n',
        '    piece <- k316After(inputs, k316Standards(view), label, d8 = supplied)\n',
        '    refused <- Filter(Negate(is.null), lapply(estimated, `[[`, "refusal"))\n',
        '    for (assay in names(refused)) piece$leaves[[paste0(label, assay, ".refused.status")]] <- refused[[assay]]$reason\n',
        '    list(piece = piece, refused = refused, factors = lapply(estimated, `[[`, "w"))\n',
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
        'armFunctions[["62"]] <- function(view) {              # arm 7\'s factors: all features, k = E\n',
        '    k316ForceFail(62L, view$k316$run)\n',
        '    k316PeakReset()\n',
        '    value <- k316S4After(view, allComplete, all_features = TRUE)\n',
        '    first <- ASSAYS[[1L]]\n',
        '    direct <- if (nzchar(Sys.getenv("K316_LIFECYCLE")) && is.matrix(value$factors[[first]])) {\n',
        '        k316Same(value$piece$leaves, k316DirectAfter(view$assays[[first]]$y, view$k316$design, value$factors[[first]], first), first, c("d6", "d7"))\n',
        '    }\n',
        '    K316_RUN$pack <- k316Pack(list(value$piece), direct, k316PeakMb())\n',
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
        'armFunctions[["65"]] <- function(view) stop("k316: arm 65 (the declared batch options) is written after KIT-314 Part B is merged", call. = FALSE)\n')),
    # the run number and the declared design travel with the data; the declaration and the generator records
    edit('    data <- generateData(cell, seed)\n    seconds_E <- system.time(', paste0(
        '    data <- generateData(cell, seed)\n',
        '    k314 <- k314Setup(cell$id, data$design[, c("Sample_ID", "group")], if (identical(cell$unwanted, "batch")) data$design$batch, seed)\n',
        '    data$k316 <- list(run = run, design = if (is.null(k314)) data$design[, c("Sample_ID", "group")] else k314$design[, c("Sample_ID", "group", "batch")])\n',
        '    seconds_E <- system.time(')),
    edit('    arm_stats <- list()\n    for (subset in c("full", "complete")) {', paste0(
        '    arm_stats <- list()\n',
        '    arm_stats[["k314:run"]] <- k314$info\n',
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
        '    })\n',
        '    for (subset in c("full", "complete")) {')),
    # one row (subset `full`) for an arm 61 to 65; its columns are read after it ran
    edit('            if (subset == "full" && arm %in% COMPLETE_ONLY && !same) next\n', paste0(
        '            if (subset == "full" && arm %in% COMPLETE_ONLY && !same) next\n',
        '            if (subset == "complete" && arm %in% as.character(K316_ARMS)) next\n')),
    edit('            rm(list = ls(K313_ASSAY_STATS), envir = K313_ASSAY_STATS)\n', paste0(
        '            rm(list = ls(K313_ASSAY_STATS), envir = K313_ASSAY_STATS)\n',
        '            K316_RUN$pack <- NULL\n')),
    edit('arm_stats[[arm]] <- k313CombineStats(as.list(K313_ASSAY_STATS))\n', paste0(
        'arm_stats[[arm]] <- k313CombineStats(as.list(K313_ASSAY_STATS))\n',
        '            if (arm %in% as.character(K316_ARMS)) arm_stats[[paste0("k316:", arm)]] <- K316_RUN$pack\n')),
    # arm 61 does not use E: its seconds stay its own
    edit('c("1", "2", "3", "4", "5", "6", "11", "13", "17", "22", "I", "L")', 'c("1", "2", "3", "4", "5", "6", "11", "13", "17", "22", "I", "L", "61")'),
    edit('    if (!identical(cells_arg, "all")) cells <- cells[strsplit(cells_arg, ",")[[1L]]]\n', paste0(
        '    if (!identical(cells_arg, "all")) cells <- cells[strsplit(cells_arg, ",")[[1L]]]\n',
        '    if (any(vapply(cells, is.null, logical(1L)))) stop("unknown cell(s) in: ", cells_arg, call. = FALSE)\n')),
    edit('expand.grid(arm = arms, subset = "complete", stringsAsFactors = FALSE))',
        'expand.grid(arm = setdiff(arms, as.character(K316_ARMS)), subset = "complete", stringsAsFactors = FALSE))')
)
k316Run("S4", "s4_lipid_metab.R", NULL, edits, commandArgs(TRUE))
