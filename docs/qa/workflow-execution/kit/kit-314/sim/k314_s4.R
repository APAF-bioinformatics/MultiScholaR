# KIT-314 run copy of S4 (lipidomics and metabolomics): the KIT-313 script s4_lipid_metab.R with the edits below and no others (see
# k314_common.R and k314_s1.R for the usage, the cells and the arms). Edits: (1) K314_ARGS, the KIT-313 common file from K314_BASE_DIR,
# the k314 columns, the stream numbers of arms 51 and 52; (2) the k314 cells and their seed indexes (the base's S8 stays at index 15):
# the generator takes `first_a` (BC: five controls and one treated sample in the first batch) and `batches` (BM: six batches of two, one
# sample of each group, one standardised indicator per batch contrast, each loading drawn as S8's step; the QC injections carry no
# batch step), BU is the base cell "three" (drift, step, an undeclared factor of rho 0.3); (3) the declaration of each run (k314Setup)
# on the design with Run = Sample_ID; (4) arms 51 and 52 through the package: `runLipidsDA(ruv_factors = )` on a record that declares the
# batch (arm 51: no factors, status none, the record the package's batch_in_model step builds; arm 52: `runOmicsRuvFactors(
# "groups_all_features", k = E, "user", ruv_batch_column = "batch")` per assay), refusals (the extended k limit, the package's classes)
# scored as arm 1's table; (5) the arms of a k314 cell. In the lifecycle (K314_LIFECYCLE set) arm 51 also runs `runMetabolitesDA` on the
# same records and reports the largest p-value difference as direct_diff (the metab cross-check). The tolerance of B1 (arm 51 = arm 17)
# in S4 is 1e-12 (two routes into the same limma kernel).
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
source(file.path(dirname(this_file), "k314_common.R"))
edit <- function(from, to, all = FALSE) list(from = from, to = to, all = all)

# The k314 cells, added to the base table (indexes set after the base's own loop).
k314S4Cells <- function(cell) list(
    B0 = cell("B0", "stress"), BP25 = cell("BP25", "stress", unwanted = "batch"), BP50 = cell("BP50", "stress", unwanted = "batch"),
    BU = cell("BU", "stress", unwanted = "three", rho = 0.3), BC = cell("BC", "stress", unwanted = "batch", first_a = 5L),
    BM = cell("BM", "stress", unwanted = "batch", batches = 6L), `C0-k314` = cell("C0-k314", "core"),
    `C3-k314` = cell("C3-k314", "core", unwanted = "none"), `C4-k314` = cell("C4-k314", "core", effects = 0),
    `S8-k314` = cell("S8-k314", "stress", unwanted = "batch"))

edits <- list(
    edit('args <- commandArgs(trailingOnly = TRUE)', 'args <- K314_ARGS'),
    edit('file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])), "k313_common.R")',
        'file.path(K314_BASE_DIR, "k313_common.R")', all = TRUE),
    edit('source(file.path(K314_BASE_DIR, "k313_common.R"))', 'source(file.path(K314_BASE_DIR, "k313_common.R"))\nk314OverrideComplete()'),
    edit('stats::setNames(as.integer(K313_ARMS), K313_ARMS))', 'stats::setNames(as.integer(K313_ARMS), K313_ARMS), "51" = 51L, "52" = 52L)'),
    # cells and the generator
    edit('tails = FALSE, up = 0.5, abundance = FALSE, duplicates = FALSE) {', 'tails = FALSE, up = 0.5, abundance = FALSE, duplicates = FALSE, first_a = 4L, batches = 2L) {'),
    edit('missing = missing, tails = tails, up = up, abundance = abundance, duplicates = duplicates)',
        'missing = missing, tails = tails, up = up, abundance = abundance, duplicates = duplicates, first_a = first_a, batches = batches)'),
    edit('    for (i in seq_along(cells)) cells[[i]]$index <- i - 1L',
        paste0('    cells <- c(cells, k314S4Cells(cell))\n    for (i in seq_along(cells)) cells[[i]]$index <- i - 1L\n',
            '    for (i in seq_along(cells)) if (cells[[i]]$id %in% names(K314_CELL_INDEX)) cells[[i]]$index <- K314_CELL_INDEX[[cells[[i]]$id]]')),
    edit('first <- c(sample(which(inj$group == "A"), 4L), sample(which(inj$group == "B"), 2L))',
        'first <- c(sample(which(inj$group == "A"), cell$first_a), sample(which(inj$group == "B"), 6L - cell$first_a))'),
    edit('batch = paste0("b", batch_s), pos = pos_s, stringsAsFactors = FALSE)',
        paste0('batch = paste0("b", batch_s), pos = pos_s, stringsAsFactors = FALSE)\n',
            '    if (cell$batches > 2L) {\n',
            '        batch_s <- stats::ave(seq_len(n), design$group, FUN = seq_along)\n',
            '        design$batch <- paste0("b", batch_s)\n',
            '        h_s <- vapply(2:cell$batches, function(j) popStandardise(as.numeric(batch_s == j)), numeric(n))\n',
            '        h_q <- matrix(0, length(pos_q), cell$batches - 1L)\n',
            '    }')),
    edit('s <- loading("step" %in% components)',
        's <- if (cell$batches > 2L) vapply(seq_len(cell$batches - 1L), function(j) loading("step" %in% components), numeric(p + N_IS)) else loading("step" %in% components)'),
    edit('unwanted <- function(rows, g, h, f) outer(b[rows], g) + outer(s[rows], h) + outer(a[rows], f)',
        paste0('step <- function(rows, h) if (is.matrix(s)) tcrossprod(s[rows, , drop = FALSE], h) else outer(s[rows], h)\n',
            '        unwanted <- function(rows, g, h, f) outer(b[rows], g) + step(rows, h) + outer(a[rows], f)')),
    edit('known <- outer(b[feat], g_s) + outer(s[feat], h_s)', 'known <- outer(b[feat], g_s) + step(feat, h_s)'),
    # the arms of a k314 cell
    edit('armsOfCell <- function(cell) {', paste0(
        'armsOfCell <- function(cell) if (cell$id %in% names(K314_SPEC)) k314Arms(cell$id, arms_wanted, labels = TRUE) else armsOfCellK313(cell)\n',
        'armsOfCellK313 <- function(cell) {')),
    # the run's declaration
    edit('    keep <- lapply(data$assays, completeFeatures)\n    same <- all(unlist(keep))', paste0(
        '    k314 <- k314Setup(cell$id, data.frame(Run = data$design$Sample_ID, group = data$design$group, stringsAsFactors = FALSE),\n',
        '        if (!is.null(K314_SPEC[[cell$id]]) && K314_SPEC[[cell$id]]$true_batch) data$design$batch, seed)\n',
        '    assign("K314_SETUP", k314, envir = globalenv())\n',
        '    keep <- lapply(data$assays, completeFeatures)\n    same <- all(unlist(keep))')),
    edit('    arm_stats <- list()\n    for (subset in c("full", "complete")) {',
        '    arm_stats <- list()\n    if (!is.null(k314)) arm_stats[["k314:run"]] <- k314$info\n    for (subset in c("full", "complete")) {'),
    edit('            scored <- tryCatch(scoreArm(armFunctions[[arm]](view), view),',
        paste0('            assign("K314_RUN", run, envir = globalenv())\n            assign("K314_ARM_STATS", NULL, envir = globalenv())\n',
            '            scored <- tryCatch(scoreArm(armFunctions[[arm]](view), view),')),
    edit('            seconds <- proc.time()[["elapsed"]] - t0\n',
        paste0('            seconds <- proc.time()[["elapsed"]] - t0\n',
            '            if (subset == "full" && arm %in% c("51", "52") && length(K314_ARM_STATS)) arm_stats[[paste0("k314:", arm)]] <- K314_ARM_STATS\n')),
    edit('# KIT-313: the new first-pass arm (shares', paste0(
        'k314S4Object <- function(view, assays = ASSAYS, omic = "lipid") {\n',
        '    design <- view$design[, c("Sample_ID", "group")]\n',
        '    design$batch <- K314_SETUP$declared\n',
        '    mats <- lapply(view$assays[assays], `[[`, "y")\n',
        '    if (identical(omic, "lipid")) methods::new("LipidomicsAssayData", lipid_data = lapply(mats, assayTable), lipid_id_column = ID_COL,\n',
        '        annotation_id_column = "name", design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())\n',
        '    else methods::new("MetaboliteAssayData", metabolite_data = lapply(mats, assayTable), metabolite_id_column = ID_COL,\n',
        '        annotation_id_column = "name", design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())\n',
        '}\n',
        'k314S4Tables <- function(view, factors, omic = "lipid") {\n',
        '    object <- k314S4Object(view, names(factors), omic)\n',
        '    ct <- contrastsTable(view$contrasts)\n',
        '    da <- if (identical(omic, "lipid")) quiet(runLipidsDA(object, ct, "~ 0 + group", 0.05, 0, TRUE, TRUE, ruv_factors = factors))$da_lipids_long\n',
        '        else quiet(runMetabolitesDA(object, ct, "~ 0 + group", 0.05, 0, TRUE, TRUE, ruv_factors = factors))$da_metabolites_long\n',
        '    idc <- if (identical(omic, "lipid")) "lipid_id" else "metabolite_id"\n',
        '    lapply(stats::setNames(names(factors), names(factors)), function(assay) {\n',
        '        rows <- da[da$assay == assay, ]\n',
        '        data.frame(feature = rows[[idc]], contrast = rows$comparison, est = rows$logFC, p = rows$P.Value, q = rows$fdr_qvalue,\n',
        '            bh = rows$fdr_value_bh, stringsAsFactors = FALSE)\n',
        '    })\n',
        '}\n',
        'k314S4Refuse <- function(expr) tryCatch(expr, error = function(e) if (inherits(e, K314_REFUSAL_CLASSES)) refusal(conditionMessage(e)) else stop(e))\n',
        'k314S4NoFactors <- function(assays) lapply(stats::setNames(assays, assays), function(assay)\n',
        '    list(assay = assay, status = "none", W = NULL, not_tested = character(), ruv_batch_column = "batch"))\n',
        'k314S4Arm51 <- function(view) {\n',
        '    k314ForceFail(51L, K314_RUN)\n',
        '    result <- k314S4Refuse({\n',
        '        factors <- k314S4NoFactors(ASSAYS)\n',
        '        tables <- k314S4Tables(view, factors)\n',
        '        if (nzchar(Sys.getenv("K314_LIFECYCLE"))) {\n',
        '            other <- k314S4Tables(view, factors, "metab")\n',
        '            diff <- max(unlist(lapply(ASSAYS, function(a) k314MaxPDiff(paste(tables[[a]]$feature, tables[[a]]$contrast), tables[[a]]$p,\n',
        '                paste(other[[a]]$feature, other[[a]]$contrast), other[[a]]$p))), na.rm = TRUE)\n',
        '            assign("K314_ARM_STATS", list(direct_diff = diff), envir = globalenv())\n',
        '        }\n',
        '        list(tables = tables, k = c(0, 0))\n',
        '    })\n',
        '    if (isRefusal(result)) list(tables = list(pos = result, neg = result), k = c(0, 0)) else result\n',
        '}\n',
        'k314S4Arm52 <- function(view) {\n',
        '    k314ForceFail(52L, K314_RUN)\n',
        '    result <- k314S4Refuse({\n',
        '        es <- vapply(ASSAYS, function(assay) view$assays[[assay]]$E, numeric(1L))\n',
        '        if (anyNA(es)) stop(structure(class = c("k314_refusal", "error", "condition"), list(message = "k could not be estimated", call = NULL)))\n',
        '        if (all(es == 0)) return(k314S4Arm51(view))\n',
        '        k314GuardK(max(es), K314_SETUP)\n',
        '        factors <- lapply(stats::setNames(ASSAYS, ASSAYS), function(assay) {\n',
        '            if (es[[assay]] == 0) return(k314S4NoFactors(assay)[[assay]])\n',
        '            run <- quiet(runOmicsRuvFactors(k314S4Object(view, assay), "groups_all_features", as.integer(es[[assay]]), "user", ruv_batch_column = "batch"))\n',
        '            run$factors[[assay]]\n',
        '        })\n',
        '        assign("K314_ARM_STATS", list(w_batch_cancor = max(vapply(factors, function(f) if (is.null(f$W)) NA_real_ else k314WBatchCancor(f$W, K314_SETUP$declared), numeric(1L)), na.rm = TRUE)), envir = globalenv())\n',
        '        list(tables = k314S4Tables(view, factors), k = unname(es))\n',
        '    })\n',
        '    if (isRefusal(result)) list(tables = list(pos = result, neg = result), k = c(0, 0)) else result\n',
        '}\n',
        'armFunctions[["51"]] <- k314S4Arm51\n',
        'armFunctions[["52"]] <- k314S4Arm52\n\n',
        '# KIT-313: the new first-pass arm (shares'))
)
k314Run("S4", "s4_lipid_metab.R", edits, commandArgs(TRUE))
