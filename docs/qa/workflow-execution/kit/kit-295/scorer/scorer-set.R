# KIT-295 scorer, plan file and set level: the plan reader, `scScoreRuns` (every run of a plan, scored inside the job on the
# private tables), the set-level layer (unit medians and intervals, mean-ECDF KS, agreement between options, cross-batch
# concordance, subsample reproducibility, exemplars, the table twin) and the plan checks of the blind schema check.
# Needs scorer-lib.R and scorer-cell.R sourced first. The plan format is documented in plan-format.md.

SC_PLAN_REQUIRED <- c("run", "set", "unit", "option", "route", "option_class", "baseline_run", "design_file", "primary",
                      "key_adapter")
SC_PLAN_OPTIONAL <- c(variant = "", design = "", level = "", band = "", n_samples = "", exemplar_candidate = "TRUE",
                      nuisance_cols = "", nuisance_types = "", batch_main = "", rep_col = "", treat_lfc = "0",
                      truth_dir = "", truth_ids = "truth", truth_modes = "standard", truth_frame_rules = "uncentred",
                      truth_complete_null = "FALSE", contrast_map = "", primary_contrast = "", controls_file = "",
                      controls_untested = "FALSE", controls_tested_label = "FALSE", assays = "", display_assay = "",
                      sens_exact = "FALSE", linear_label = "FALSE", bootstrap = "FALSE", seed = "1",
                      pair_group = "", pair_shared_file = "", full_run = "", nuisance_readings = "", rep_from = "",
                      primary_file = "", supplied_controls_file = "", null_error_summary = "FALSE", batch_in_model = "FALSE",
                      split_pair = "", pca_export = "FALSE", export_features = "FALSE")
SC_KEY_ADAPTERS <- c("identity", "assay_feature", "featureKey")
SC_TRUTH_MODES <- c("standard", "quartet_rna", "tl4", "all_null", "qpcr", "none")

scSplit <- function(x) {
    if (is.null(x) || is.na(x) || !nzchar(x)) character() else trimws(strsplit(x, ",", fixed = TRUE)[[1L]])
}

#' Read and validate a plan file (tab-separated, one row per run). Missing optional columns are filled with defaults.
scReadPlan <- function(path_or_df) {
    p <- if (is.data.frame(path_or_df)) path_or_df else
        utils::read.delim(path_or_df, colClasses = "character", na.strings = character(), quote = "", comment.char = "",
                          check.names = FALSE, stringsAsFactors = FALSE)
    miss <- setdiff(SC_PLAN_REQUIRED, names(p))
    if (length(miss)) stop("the plan lacks the column(s): ", paste(miss, collapse = ", "), call. = FALSE)
    for (nm in names(SC_PLAN_OPTIONAL)) if (!nm %in% names(p)) p[[nm]] <- SC_PLAN_OPTIONAL[[nm]]
    if (anyDuplicated(p$run)) stop("the plan repeats a run", call. = FALSE)
    bad <- setdiff(p$option_class, SC_OPTION_CLASSES)
    if (length(bad)) stop("unknown option_class: ", paste(bad, collapse = ", "), call. = FALSE)
    bad <- setdiff(p$key_adapter, SC_KEY_ADAPTERS)
    if (length(bad)) stop("unknown key_adapter: ", paste(bad, collapse = ", "), call. = FALSE)
    modes <- unlist(lapply(p$truth_modes, scSplit))
    bad <- setdiff(modes, SC_TRUTH_MODES)
    if (length(bad)) stop("unknown truth mode: ", paste(bad, collapse = ", "), call. = FALSE)
    nobase <- setdiff(p$baseline_run, c(p$run, ""))
    if (length(nobase)) stop("baseline_run not in the plan: ", paste(nobase, collapse = ", "), call. = FALSE)
    nofull <- setdiff(p$full_run, c(p$run, ""))
    if (length(nofull)) stop("full_run not in the plan: ", paste(nofull, collapse = ", "), call. = FALSE)
    blank <- !nzchar(p$level)
    if (any(blank)) {
        lv <- scDeclaredLevel(p$unit[blank])
        lv2 <- scDeclaredLevel(p$set[blank])
        p$level[blank] <- ifelse(nzchar(lv), lv, lv2)
    }
    for (i in seq_len(nrow(p))) {
        nc <- length(scSplit(p$nuisance_cols[[i]]))
        nt <- length(scSplit(p$nuisance_types[[i]]))
        if (nt != 0L && nt != nc) stop("nuisance_types must match nuisance_cols in run ", p$run[[i]], call. = FALSE)
        if (nzchar(p$batch_main[[i]]) && !p$batch_main[[i]] %in% scSplit(p$nuisance_cols[[i]])) {
            stop("batch_main is not a nuisance column in run ", p$run[[i]], call. = FALSE)
        }
        rd <- unlist(lapply(strsplit(p$nuisance_readings[[i]], ";", fixed = TRUE)[[1L]], scSplit))
        if (length(setdiff(rd, scSplit(p$nuisance_cols[[i]])))) stop("nuisance_readings must name nuisance columns in run ", p$run[[i]], call. = FALSE)
        if (length(scSplit(p$primary[[i]])) != 2L) stop("primary must be two groups in run ", p$run[[i]], call. = FALSE)
    }
    p
}

scReadContrastMap <- function(path, set) {
    if (is.na(path) || !nzchar(path) || !file.exists(path)) return(character())
    m <- utils::read.delim(path, colClasses = "character", na.strings = character(), quote = "", comment.char = "")
    m <- m[m$set %in% c(set, ""), , drop = FALSE]
    stats::setNames(m$truth_contrast, m$app_contrast)
}

#' The plan row of one run as the `plan` argument of `scScoreCell`
scPlanRun <- function(row, cmap = character()) {
    ids <- scSplit(row$truth_ids)
    if (!length(ids)) ids <- "truth"
    pad <- function(v, default) { v <- scSplit(v); c(v, rep(default, max(0L, length(ids) - length(v))))[seq_along(ids)] }
    modes <- pad(row$truth_modes, "standard")
    frames <- pad(row$truth_frame_rules, "uncentred")
    cn <- pad(row$truth_complete_null, "FALSE")
    ncols <- scSplit(row$nuisance_cols)
    ntypes <- scSplit(row$nuisance_types)
    if (!length(ntypes)) ntypes <- rep("categorical", length(ncols))
    readings <- if (nzchar(row$nuisance_readings)) lapply(strsplit(row$nuisance_readings, ";", fixed = TRUE)[[1L]], scSplit)
    list(option = row$option, option_class = row$option_class, primary = scSplit(row$primary),
         nuisance_cols = ncols, nuisance_types = ntypes, nuisance_readings = readings, batch_main = row$batch_main, rep_col = row$rep_col,
         treat_lfc = as.numeric(row$treat_lfc), key_adapter = row$key_adapter,
         truths = lapply(seq_along(ids), function(i) list(id = ids[[i]], mode = modes[[i]], frame_rule = frames[[i]],
                                                          complete_null = identical(cn[[i]], "TRUE"))),
         contrast_map = cmap,
         controls = if (nzchar(row$controls_file) && file.exists(row$controls_file)) readLines(row$controls_file),
         controls_untested = identical(row$controls_untested, "TRUE"),
         controls_tested_label = identical(row$controls_tested_label, "TRUE"),
         # KIT-317 (all default to the 0.9.1 behaviour): the controls the cell took out of the test (SC-1, F3), the null
         # fold-change error summary (SC-4), the declared batch is a term of the model (SC-5)
         supplied_controls = if (nzchar(row$supplied_controls_file)) readLines(row$supplied_controls_file),
         null_error_summary = identical(row$null_error_summary, "TRUE"),
         batch_in_model = identical(row$batch_in_model, "TRUE"),
         assays = if (nzchar(row$assays)) scSplit(row$assays), display_assay = row$display_assay, pca_export = identical(row$pca_export, "TRUE"), sens_exact = identical(row$sens_exact, "TRUE"),
         linear_label = identical(row$linear_label, "TRUE"), bootstrap = identical(row$bootstrap, "TRUE"),
         seed = as.integer(row$seed),
         # KIT-435: "TRUE", "truth_only" or "aggregate" turns the per-feature export on for the cell; `meta` names the cell in the export's columns
         export_features = row$export_features,
         meta = list(run = row$run, set = row$set, unit = row$unit, route = row$route, option = row$option,
                     variant = if (nzchar(row$variant)) row$variant else "N1", design = if (nzchar(row$design)) row$design else "A"))
}

#' The truth of a run by the default route: `<truth_dir>/<truth_id>/<truth_contrast>.tsv`, for every truth contrast the
#' contrast map names (all files of the folder without a map). `truth_fn(truth_id, truth_contrast, row)` replaces it
#' in a job that builds the truth in memory (the preparations' `buildTruth`).
scLoadTruth <- function(row, cmap, truth_fn = NULL) {
    ids <- scSplit(row$truth_ids)
    if (!length(ids)) ids <- "truth"
    out <- list()
    for (id in ids) {
        dir <- file.path(row$truth_dir, id)
        tcs <- if (length(cmap)) unique(unname(cmap)) else if (dir.exists(dir)) sub("[.]tsv$", "", list.files(dir, "[.]tsv$")) else character()
        out[[id]] <- list()
        for (tc in tcs) {
            tb <- if (!is.null(truth_fn)) truth_fn(id, tc, row) else {
                f <- file.path(dir, paste0(tc, ".tsv"))
                if (file.exists(f)) scReadTsv(f, id_cols = "key") else NULL
            }
            if (!is.null(tb)) out[[id]][[tc]] <- tb
        }
    }
    out
}

scErrorRows <- function(e) {
    msg <- conditionMessage(e)
    scRow("scorer_error", NA_real_, status = scNC(sprintf("scorer error (%s)", class(e)[[1L]])),
          detail = paste0("message sha256 ", digest::digest(msg, algo = "sha256", serialize = FALSE)))
}

#' Score every run of a plan, inside the job, on the private tables. Only the files written to `out_dir` leave the job:
#' `metrics.tsv`, and with `set_layer` the set-level files. Runs of one set must be in one job where the set layer pairs
#' them (all options of a set; a draw with its full design; the units of a cross-batch group); a pair whose partner is
#' not in the folder is written to `set-unpaired.tsv` and not scored.
#' @param truth_fn,key_fn See `scLoadTruth` and `scTruthKeys`.
#' @param features_dir KIT-435: the private folder the per-feature files (`feature-lfc-<set>-<route>.tsv`) are written to for the cells whose plan row
#'   asks for them (`export_features`); NULL writes none (the cells are then listed as not exported). Never `out_dir`: the job encrypts them (score-job.R).
scScoreRuns <- function(plan, records_dir, cells_dir, out_dir, truth_fn = NULL, key_fn = NULL, set_layer = TRUE, features_dir = NULL) {
    plan <- scReadPlan(plan)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    # KIT-435 test switch (the lifecycle's forced failure): the export of the named runs (comma list) is refused; their metrics are unchanged
    if (nzchar(Sys.getenv("K295_TEST_EXPORT_FAIL"))) options(k295.test.export_fail = trimws(strsplit(Sys.getenv("K295_TEST_EXPORT_FAIL"), ",", fixed = TRUE)[[1L]]))
    designs <- list()
    all_m <- list()
    das <- list()
    pca_all <- list()
    feat_all <- list(); agg_all <- list(); fstat_all <- list(); mchk_all <- list(); mdiag_all <- list(); ref_all <- list()
    for (i in seq_len(nrow(plan))) {
        row <- plan[i, , drop = FALSE]
        m <- tryCatch({
            if (is.null(designs[[row$design_file]])) {
                designs[[row$design_file]] <- scReadTsv(row$design_file, id_cols = c("sample", "group"))
            }
            cmap <- scReadContrastMap(row$contrast_map, row$set)
            pl <- scPlanRun(row, cmap)
            des <- designs[[row$design_file]]
            if (nzchar(row$rep_from)) {
                des$rep_group_sheet <- scReplicateGroups(des, row$rep_from)
                pl$rep_col <- "rep_group_sheet"
            }
            truth <- if (nzchar(row$truth_dir) || !is.null(truth_fn)) scLoadTruth(row, cmap, truth_fn)
            base <- if (nzchar(row$baseline_run) && !identical(row$baseline_run, row$run)) file.path(cells_dir, row$baseline_run)
            scScoreCell(file.path(records_dir, row$run), file.path(cells_dir, row$run), pl, des, base,
                        truth, key_fn)
        }, error = function(e) scErrorRows(e))
        d <- attr(m, "da")
        if (!is.null(d)) das[[row$run]] <- d
        pc <- attr(m, "pca_scores")
        if (!is.null(pc) && nrow(pc)) pca_all[[row$run]] <- cbind(data.frame(set = row$set, unit = row$unit, option = row$option, stringsAsFactors = FALSE), pc)
        fl <- attr(m, "feature_lfc")
        if (!is.null(fl) && nrow(fl)) feat_all[[length(feat_all) + 1L]] <- fl
        for (ag in attr(m, "feature_agg")) agg_all[[length(agg_all) + 1L]] <- ag
        fs <- attr(m, "feature_status")
        if (!is.null(fs)) fstat_all[[length(fstat_all) + 1L]] <- fs
        mc <- attr(m, "moderated_check")
        if (!is.null(mc)) mchk_all[[length(mchk_all) + 1L]] <- mc
        md <- attr(m, "moderated_diag")
        if (!is.null(md)) mdiag_all[[length(mdiag_all) + 1L]] <- md
        for (rf in attr(m, "ref")) ref_all[[length(ref_all) + 1L]] <- rf       # KIT-448: the referenced measures of the flagged cells
        all_m[[i]] <- cbind(data.frame(run = row$run, set = row$set, unit = row$unit, level = row$level, option = row$option,
                                       variant = row$variant, design = row$design, stringsAsFactors = FALSE), m)
    }
    metrics <- do.call(rbind, all_m)
    scWriteTsv(metrics, file.path(out_dir, "metrics.tsv"))
    # KIT-295 restart rule R1: written only when a plan row asked for it; sample-level scores, no feature-level value
    if (length(pca_all)) scWriteTsv(do.call(rbind, unname(pca_all)), file.path(out_dir, "pca-scores.tsv"))
    scWriteFeatureExport(feat_all, agg_all, fstat_all, mchk_all, plan, out_dir, features_dir, mdiag_all)
    if (length(ref_all)) scWriteRefExport(ref_all, out_dir)
    if (isTRUE(set_layer)) scSetLayer(plan, metrics, das, out_dir)
    invisible(metrics)
}

#' KIT-435: the files of the per-feature export. Per-feature rows: `<features_dir>/feature-lfc-<set>-<route>.tsv`, written to a temporary name and renamed,
#' so a failure leaves no half file. Counts and statuses only go to `out_dir`: `feature-export-status.tsv` (every flagged cell and truth id, exported or not)
#' `feature-export-moderated-check.tsv` and `feature-export-moderated-diag.tsv` (counts and quantiles of the check, per class); the aggregate files (`feature-agg-<set>-<route>-<bins|grid|centred>.tsv`) hold no feature key. Nothing is written when
#' no plan row is flagged.
scWriteFeatureExport <- function(feat_all, agg_all, fstat_all, mchk_all, plan, out_dir, features_dir, mdiag_all = list()) {
    if (length(fstat_all)) {
        st <- do.call(rbind, fstat_all)
        if (length(feat_all) && is.null(features_dir)) {
            st$status[st$n_rows > 0L & st$status == "exported"] <- "not exported"
            st$error_class[st$status == "not exported" & !nzchar(st$error_class)] <- "no_private_folder"
        }
        scWriteTsv(st, file.path(out_dir, "feature-export-status.tsv"))
    }
    if (length(mchk_all)) scWriteTsv(do.call(rbind, mchk_all), file.path(out_dir, "feature-export-moderated-check.tsv"))
    if (length(mdiag_all)) scWriteTsv(do.call(rbind, mdiag_all), file.path(out_dir, "feature-export-moderated-diag.tsv"))
    if (length(feat_all) && !is.null(features_dir)) {
        dir.create(features_dir, recursive = TRUE, showWarnings = FALSE)
        fl <- do.call(rbind, feat_all)
        for (g in unique(paste(fl$set, fl$route, sep = "\r"))) {
            x <- fl[paste(fl$set, fl$route, sep = "\r") == g, SC_FEATURE_COLS, drop = FALSE]
            nm <- gsub("[^A-Za-z0-9_.-]", "_", paste0("feature-lfc-", x$set[[1L]], "-", x$route[[1L]], ".tsv"))
            tmp <- file.path(features_dir, paste0(nm, ".part"))
            scWriteTsv(x, tmp)
            file.rename(tmp, file.path(features_dir, nm))
        }
    }
    if (length(agg_all)) {
        keys <- vapply(agg_all, function(a) paste(a$set, a$route, sep = "\r"), "")
        for (g in unique(keys)) {
            sel <- agg_all[keys == g]
            for (kind in c("bins", "grid", "centred")) {
                x <- do.call(rbind, lapply(sel, `[[`, kind))
                nm <- gsub("[^A-Za-z0-9_.-]", "_", paste0("feature-agg-", sel[[1L]]$set, "-", sel[[1L]]$route, "-", kind, ".tsv"))
                scWriteTsv(x, file.path(out_dir, nm))
            }
        }
    }
    invisible(NULL)
}

scWriteTsv <- function(x, path) utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# ---- the set layer -----------------------------------------------------------------------------------------------

scFeatKey <- function(d) paste(d$assay, d$feature_id, sep = "\r")

#' Unit medians and across-unit intervals (9.4 item 12; common rule (i)): per level and option, every numeric measure
scUnitSummary <- function(metrics, plan) {
    m <- metrics[nzchar(metrics$level) & is.finite(metrics$value) & metrics$status %in% "computed", , drop = FALSE]
    if (!nrow(m)) return(NULL)
    for (cn in c("variant", "design")) if (!cn %in% names(m)) m[[cn]] <- ""
    key <- paste(m$level, m$variant, m$design, m$option, m$measure, m$assay, m$contrast, m$detail, sep = "\r")
    parts <- split(seq_len(nrow(m)), key)
    do.call(rbind, lapply(parts, function(ix) {
        u <- scAcrossUnits(m$value[ix])
        data.frame(level = m$level[ix[[1L]]], variant = m$variant[ix[[1L]]], design = m$design[ix[[1L]]],
                   option = m$option[ix[[1L]]], measure = m$measure[ix[[1L]]],
                   assay = m$assay[ix[[1L]]], contrast = m$contrast[ix[[1L]]], detail = m$detail[ix[[1L]]],
                   n_units = u$n, median = u$median %||% u$value %||% NA_real_, lower = u$lower %||% NA_real_,
                   upper = u$upper %||% NA_real_, basis = u$basis %||% u$status, stringsAsFactors = FALSE)
    }))
}

#' KS distance to the uniform per level, option, assay and contrast: the median over the units and the distance of the
#' mean empirical distribution function over the units (6.4.5)
scKsLevel <- function(plan, das) {
    rows <- list()
    pl <- plan[nzchar(plan$level) & plan$run %in% names(das), , drop = FALSE]
    for (cn in c("variant", "design")) if (!cn %in% names(pl)) pl[[cn]] <- ""
    grp <- paste(pl$level, pl$variant, pl$design, pl$option, sep = "\r")
    for (g in unique(grp)) {
        ix <- which(grp == g)
        runs <- pl$run[ix]
        lv <- pl$level[ix[[1L]]]
        op <- pl$option[ix[[1L]]]
        a_c <- unique(do.call(rbind, lapply(runs, function(r) unique(das[[r]][, c("assay", "contrast")]))))
        for (i in seq_len(nrow(a_c))) {
            ps <- lapply(runs, function(r) {
                d <- das[[r]]
                d$p[d$assay == a_c$assay[[i]] & d$contrast == a_c$contrast[[i]] & is.finite(d$p)]
            })
            ps <- ps[lengths(ps) > 0L]
            if (!length(ps)) next
            rows[[length(rows) + 1L]] <- data.frame(level = lv, variant = pl$variant[ix[[1L]]], design = pl$design[ix[[1L]]],
                                                    option = op, assay = a_c$assay[[i]], contrast = a_c$contrast[[i]],
                                                    n_units = length(ps), ks_median_units = stats::median(vapply(ps, scKs, numeric(1))),
                                                    ks_mean_ecdf = scKsMean(ps), stringsAsFactors = FALSE)
        }
    }
    if (length(rows)) do.call(rbind, rows)
}

#' Agreement between the options of each unit (M4): Jaccard of the signed call sets and the fold-change correlations, per
#' assay and contrast, over the features both tested
scAgreementTable <- function(plan, das) {
    rows <- list()
    pl <- plan[plan$run %in% names(das), , drop = FALSE]
    grp <- paste(pl$set, pl$unit, pl$variant, pl$design, sep = "\r")
    for (g in unique(grp)) {
        runs <- pl$run[grp == g]
        if (length(runs) < 2L) next
        for (pr in utils::combn(runs, 2L, simplify = FALSE)) {
            da <- das[[pr[[1L]]]]
            db <- das[[pr[[2L]]]]
            for (a in unique(da$assay)) for (ct in unique(da$contrast[da$assay == a])) {
                x <- da[da$assay == a & da$contrast == ct, , drop = FALSE]
                y <- db[db$assay == a & db$contrast == ct, , drop = FALSE]
                ag <- scAgreement(data.frame(key = scFeatKey(x), log2fc = x$log2fc, p = x$p, called = x$called),
                                  data.frame(key = scFeatKey(y), log2fc = y$log2fc, p = y$p, called = y$called))
                rows[[length(rows) + 1L]] <- data.frame(
                    set = pl$set[pl$run == pr[[1L]]], unit = pl$unit[pl$run == pr[[1L]]],
                    option_a = pl$option[pl$run == pr[[1L]]], option_b = pl$option[pl$run == pr[[2L]]],
                    assay = a, contrast = ct, jaccard = ag$jaccard, n_both_tested = ag$n_both_tested,
                    pearson = ag$pearson, spearman = ag$spearman, stringsAsFactors = FALSE)
            }
        }
    }
    if (length(rows)) do.call(rbind, rows)
}

scLfcByUnit <- function(das, runs, a, ct) {
    stats::setNames(lapply(runs, function(r) {
        d <- das[[r]]
        d <- d[d$assay == a & d$contrast == ct & is.finite(d$p) & is.finite(d$log2fc), , drop = FALSE]
        stats::setNames(d$log2fc, scFeatKey(d))
    }), runs)
}

#' Cross-batch reproducibility (6.4.2): per pair group and option, the concordance of every pair of units, and the summary
#' over all pairs and over the pairs that share nothing (the units are the runs of the group)
scPairTable <- function(plan, das) {
    pairs <- list()
    summ <- list()
    unpaired <- list()
    pl <- plan[nzchar(plan$pair_group), , drop = FALSE]
    for (cn in c("variant", "design", "split_pair", "level")) if (!cn %in% names(pl)) pl[[cn]] <- ""
    # SC-2 (KIT-317): pairing is within (pair group, option, design, variant); the design and variant columns are written only
    # when the plan names one, so a single-design plan writes the 0.9.1 files
    keyed <- any(nzchar(pl$design) | nzchar(pl$variant))
    split_rows <- list()
    cells <- unique(pl[, c("pair_group", "option", "design", "variant")])
    # the 0.9.1 order: pair group, then option, each in order of first appearance; design and variant within
    cells <- cells[order(match(cells$pair_group, unique(pl$pair_group)), match(paste(cells$pair_group, cells$option),
                         unique(paste(pl$pair_group, pl$option))), match(paste(cells$design, cells$variant), unique(paste(pl$design, pl$variant)))), , drop = FALSE]
    for (ci in seq_len(nrow(cells))) {
        pg <- cells$pair_group[[ci]]
        op <- cells$option[[ci]]
        sel <- pl[pl$pair_group == pg & pl$option == op & pl$design == cells$design[[ci]] & pl$variant == cells$variant[[ci]], , drop = FALSE]
        have <- sel$run %in% names(das)
        if (any(!have)) unpaired[[length(unpaired) + 1L]] <- data.frame(run = sel$run[!have], needs = "a completed cell in the pair group",
                                                                          partner = pg, stringsAsFactors = FALSE)
        runs <- sel$run[have]
        if (length(runs) < 2L) next
        shared <- NULL
        sf <- sel$pair_shared_file[[1L]]
        if (nzchar(sf) && file.exists(sf)) {
            s <- utils::read.delim(sf, colClasses = "character", na.strings = character(), quote = "")
            shared <- matrix(FALSE, length(runs), length(runs), dimnames = list(sel$unit[have], sel$unit[have]))
            for (i in seq_len(nrow(s))) {
                if (s$unit_a[[i]] %in% rownames(shared) && s$unit_b[[i]] %in% rownames(shared)) {
                    shared[s$unit_a[[i]], s$unit_b[[i]]] <- shared[s$unit_b[[i]], s$unit_a[[i]]] <- identical(s$shares[[i]], "TRUE")
                }
            }
        }
        units <- sel$unit[have]
        a_c <- unique(do.call(rbind, lapply(runs, function(r) unique(das[[r]][, c("assay", "contrast")]))))
        for (i in seq_len(nrow(a_c))) {
            lfc <- scLfcByUnit(das, runs, a_c$assay[[i]], a_c$contrast[[i]])
            names(lfc) <- units
            pr <- scPairConcordance(lfc, shared)
            pr <- cbind(data.frame(pair_group = pg, option = op, assay = a_c$assay[[i]], contrast = a_c$contrast[[i]],
                                   stringsAsFactors = FALSE), pr)
            if (keyed) pr <- cbind(pr[, 1:2, drop = FALSE], data.frame(design = cells$design[[ci]], variant = cells$variant[[ci]],
                                                                       stringsAsFactors = FALSE), pr[, -(1:2), drop = FALSE])
            pairs[[length(pairs) + 1L]] <- pr
            # SC-3: the declared split pairs (the two halves of one split, e.g. H01a and H01b, `split_pair` H01) are collected across
            # the pair groups (the writer's `split:H01` .. `split:H10` hold one pair each) and aggregated after the loop
            sp <- sel$split_pair[have]
            if (any(nzchar(sp))) {
                su <- stats::setNames(sp, units)
                ok <- nzchar(su[pr$unit_a]) & su[pr$unit_a] == su[pr$unit_b]
                if (any(ok)) split_rows[[length(split_rows) + 1L]] <- cbind(
                    data.frame(level = sel$level[[1L]], option = op, design = cells$design[[ci]], variant = cells$variant[[ci]],
                               assay = a_c$assay[[i]], contrast = a_c$contrast[[i]], stringsAsFactors = FALSE),
                    pr[ok, c("pearson", "spearman", "ccc"), drop = FALSE])
            }
            for (reading in c("all pairs", "pairs sharing nothing")) {
                x <- if (reading == "all pairs") pr else pr[pr$shares_nothing %in% TRUE, , drop = FALSE]
                for (mm in c("pearson", "spearman", "ccc")) {
                    u <- scAcrossUnits(x[[mm]])
                    sm <- data.frame(
                        pair_group = pg, option = op, assay = a_c$assay[[i]], contrast = a_c$contrast[[i]], reading = reading,
                        measure = mm, n_pairs = u$n, median = u$median %||% u$value %||% NA_real_,
                        lower = u$lower %||% NA_real_, upper = u$upper %||% NA_real_, basis = u$basis %||% u$status,
                        stringsAsFactors = FALSE)
                    if (keyed) sm <- cbind(sm[, 1:2, drop = FALSE], data.frame(design = cells$design[[ci]], variant = cells$variant[[ci]],
                                                                               stringsAsFactors = FALSE), sm[, -(1:2), drop = FALSE])
                    summ[[length(summ) + 1L]] <- sm
                }
            }
        }
    }
    # SC-3 (I-02): per (level, option, design, variant, assay, contrast) over every split pair of every group
    split_summ <- NULL
    if (length(split_rows)) {
        sr <- do.call(rbind, split_rows)
        key <- paste(sr$level, sr$option, sr$design, sr$variant, sr$assay, sr$contrast, sep = "\r")
        split_summ <- do.call(rbind, lapply(split(seq_len(nrow(sr)), factor(key, levels = unique(key))), function(ix) {
            do.call(rbind, lapply(c("pearson", "spearman", "ccc"), function(mm) {
                u <- scAcrossUnits(sr[[mm]][ix])
                data.frame(sr[ix[[1L]], c("level", "option", "design", "variant", "assay", "contrast")], measure = mm, n_pairs = u$n,
                           median = u$median %||% u$value %||% NA_real_, min = u$min %||% u$value %||% NA_real_,
                           max = u$max %||% u$value %||% NA_real_, lower = u$lower %||% NA_real_, upper = u$upper %||% NA_real_,
                           basis = u$basis %||% u$status, stringsAsFactors = FALSE)
            }))
        }))
        rownames(split_summ) <- NULL
    }
    list(pairs = if (length(pairs)) do.call(rbind, pairs), summary = if (length(summ)) do.call(rbind, summ),
         split_summary = split_summ,
         unpaired = if (length(unpaired)) do.call(rbind, unpaired))
}

#' Subsample reproducibility (6.4.3): each draw against the same option's full-design calls, with the across-draw
#' interval per option and contrast
scSubsampleTable <- function(plan, das) {
    pl <- plan[nzchar(plan$full_run), , drop = FALSE]
    for (cn in c("variant", "design")) if (!cn %in% names(pl)) pl[[cn]] <- ""
    rows <- list()
    unpaired <- list()
    for (i in seq_len(nrow(pl))) {
        dr <- pl$run[[i]]
        fr <- pl$full_run[[i]]
        if (!dr %in% names(das) || !fr %in% names(das)) {
            unpaired[[length(unpaired) + 1L]] <- data.frame(run = dr, needs = "a completed full-design cell", partner = fr, stringsAsFactors = FALSE)
            next
        }
        d <- das[[dr]]
        f <- das[[fr]]
        for (a in unique(d$assay)) for (ct in unique(d$contrast[d$assay == a])) {
            x <- d[d$assay == a & d$contrast == ct & is.finite(d$p), , drop = FALSE]
            y <- f[f$assay == a & f$contrast == ct & is.finite(f$p), , drop = FALSE]
            s <- scSubsample(scSignedCalls(scFeatKey(x), x$log2fc, x$called), scSignedCalls(scFeatKey(y), y$log2fc, y$called))
            rows[[length(rows) + 1L]] <- data.frame(run = dr, full_run = fr, option = pl$option[[i]], level = pl$level[[i]],
                                                    variant = pl$variant[[i]], design = pl$design[[i]], assay = a,
                                                    contrast = ct, jaccard = s$jaccard, precision = s$precision, recall = s$recall,
                                                    n_draw = s$n_draw, n_full = s$n_full, stringsAsFactors = FALSE)
        }
    }
    draws <- if (length(rows)) do.call(rbind, rows)
    summ <- NULL
    if (!is.null(draws)) {
        key <- paste(draws$level, draws$variant, draws$design, draws$option, draws$assay, draws$contrast, sep = "\r")
        summ <- do.call(rbind, lapply(split(seq_len(nrow(draws)), key), function(ix) {
            do.call(rbind, lapply(c("jaccard", "precision", "recall"), function(mm) {
                u <- scAcrossUnits(draws[[mm]][ix])
                data.frame(level = draws$level[ix[[1L]]], variant = draws$variant[ix[[1L]]], design = draws$design[ix[[1L]]],
                           option = draws$option[ix[[1L]]], assay = draws$assay[ix[[1L]]],
                           contrast = draws$contrast[ix[[1L]]], measure = mm, n_draws = u$n, median = u$median %||% u$value %||% NA_real_,
                           lower = u$lower %||% NA_real_, upper = u$upper %||% NA_real_, min = u$min %||% NA_real_,
                           max = u$max %||% NA_real_, basis = u$basis %||% u$status, stringsAsFactors = FALSE)
            }))
        }))
    }
    list(draws = draws, summary = summ, unpaired = if (length(unpaired)) do.call(rbind, unpaired))
}

#' The exemplar of each band of the plan (9.2 item 4): the sets of a band, their declared options and sizes
scExemplarTable <- function(plan) {
    pl <- plan[nzchar(plan$band), , drop = FALSE]
    rows <- list()
    for (b in unique(pl$band)) {
        x <- pl[pl$band == b, , drop = FALSE]
        sets <- unique(x$set)
        sizes <- vapply(sets, function(s) max(suppressWarnings(as.numeric(x$n_samples[x$set == s])), na.rm = TRUE), numeric(1))
        opts <- lapply(sets, function(s) unique(x$option[x$set == s]))
        df <- data.frame(set = sets, n_samples = sizes, stringsAsFactors = FALSE)
        df$options <- I(opts)
        full <- unique(unlist(opts))
        cand <- sets[vapply(sets, function(s) all(x$exemplar_candidate[x$set == s] != "FALSE"), logical(1))]
        if (!length(cand)) cand <- sets
        e <- scExemplar(df, full, candidates = cand)
        rows[[length(rows) + 1L]] <- data.frame(band = b, exemplar = e$set, rule = e$rule, n_sets = length(sets),
                                                full_option_list = paste(sort(full), collapse = ","), stringsAsFactors = FALSE)
    }
    if (length(rows)) do.call(rbind, rows)
}

#' The table twin (item 23): one row per run with the numbers plotted in F-J and F-K, for the displayed assay and the
#' primary contrast; the first truth of the run for the columns of e and f
scTableTwin <- function(metrics, plan) {
    rows <- lapply(seq_len(nrow(plan)), function(i) {
        run <- plan$run[[i]]
        m <- metrics[metrics$run == run, , drop = FALSE]
        a <- plan$display_assay[[i]]
        if (!nzchar(a)) a <- {
            ka <- m$assay[m$measure == "k_assay"]
            if (length(ka)) ka[[1L]] else ""
        }
        pc <- plan$primary_contrast[[i]]
        tid <- scSplit(plan$truth_ids[[i]])
        tid <- if (length(tid)) tid[[1L]] else "truth"
        g <- function(measure, detail = NULL, assay = a, contrast = NULL) {
            x <- m[m$measure == measure & m$assay %in% assay, , drop = FALSE]
            if (!is.null(detail)) x <- x[x$detail %in% detail, , drop = FALSE]
            if (!is.null(contrast)) x <- x[x$contrast %in% contrast, , drop = FALSE]
            if (nrow(x)) x$value[[1L]] else NA_real_
        }
        st <- m$status[m$measure == "cell_status"]
        data.frame(run = run, set = plan$set[[i]], unit = plan$unit[[i]], level = plan$level[[i]], option = plan$option[[i]],
                   status = if (length(st)) st[[1L]] else NA_character_, assay = a, k = g("k_assay"),
                   S_df_ratio = g("ratio_S_df"), S_ratio = g("ratio_S"), D_w_ratio = g("ratio_D_w"),
                   nuisance_r2 = g("partial_r2_nuisance", "option"), group_r2 = g("partial_r2_group", "option"),
                   chance_none = g("chance_level", "baseline"),
                   n_calls = g("truth_n_calls", tid, contrast = pc), false_calls = g("truth_n_false_calls", tid, contrast = pc),
                   true_calls = g("truth_n_true_calls_in_denominator", tid, contrast = pc),
                   tpr_denominator = g("truth_tpr_denominator", tid, contrast = pc), fdp = g("truth_fdp", tid, contrast = pc),
                   tpr = g("truth_tpr", tid, contrast = pc), stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}

#' Write the set-level files into `out_dir`
scSetLayer <- function(plan, metrics, das, out_dir) {
    w <- function(x, name) if (!is.null(x)) scWriteTsv(x, file.path(out_dir, name))
    w(scUnitSummary(metrics, plan), "set-summary.tsv")
    w(scKsLevel(plan, das), "ks-level.tsv")
    w(scAgreementTable(plan, das), "agreement.tsv")
    pt <- scPairTable(plan, das)
    w(pt$pairs, "pair-concordance.tsv")
    w(pt$summary, "pair-summary.tsv")
    w(pt$split_summary, "pair-split-summary.tsv")
    ss <- scSubsampleTable(plan, das)
    w(ss$draws, "subsample.tsv")
    w(ss$summary, "subsample-summary.tsv")
    un <- rbind(pt$unpaired, ss$unpaired)
    scWriteTsv(if (is.null(un)) data.frame(run = character(), needs = character(), partner = character()) else un,
               file.path(out_dir, "set-unpaired.tsv"))
    w(scExemplarTable(plan), "exemplar.tsv")
    w(scTableTwin(metrics, plan), "table-twin.tsv")
    invisible(NULL)
}

# ---- the plan checks of the blind schema check ------------------------------------------------------------------------

#' For the runs of a plan: (a) the hash of `matrix` against `matrix_pre_ruv` by option class, from the record's table
#' hashes (class none: equal; correcting: different; w_in_model: the display differs from the matrix, or without a
#' display the matrix from `matrix_pre_ruv`); (b) the design samples against the matrix columns (exact or lowercased:
#' counts); (c) the truth-key coverage (counts: tested features, mapped, in the truth, per contrast); (d) the
#' contrast labels of `da.tsv` against the contrast map and the truth files. No numeric value is read into the output.
scPlanChecks <- function(plan, records_dir, cells_dir, key_fn = NULL) {
    plan <- scReadPlan(plan)
    res <- list()
    add <- function(...) res[[length(res) + 1L]] <<- scCheckRow(...)
    for (i in seq_len(nrow(plan))) {
        row <- plan[i, , drop = FALSE]
        run <- row$run
        rec_path <- file.path(records_dir, run, "record.json")
        rec <- if (file.exists(rec_path)) jsonlite::fromJSON(rec_path, simplifyVector = FALSE)
        if (is.null(rec) || !identical(rec$outcome, "completed")) next
        hashes <- stats::setNames(vapply(rec$tables, function(t) as.character(t$sha256 %||% NA), character(1)),
                                  vapply(rec$tables, function(t) as.character(t$table %||% ""), character(1)))
        h <- function(nm) hashes[paste0(nm, ".tsv")]
        pre <- h("matrix_pre_ruv")
        mat <- h("matrix")
        dsp <- h("matrix_display")
        cls <- row$option_class
        if (!is.na(pre) && !is.na(mat)) {
            if (cls %in% c("none", "batch_in_model")) {
                add("plan", run, "matrix.tsv", "hash vs matrix_pre_ruv", "identical", if (identical(unname(pre), unname(mat))) "ok" else "fail: table hash differs")
            } else if (identical(cls, "w_in_model") && !is.na(dsp)) {
                add("plan", run, "matrix_display.tsv", "hash vs matrix", "different", if (!identical(unname(dsp), unname(mat))) "ok" else "fail: table hash identical")
            } else {
                add("plan", run, "matrix.tsv", "hash vs matrix_pre_ruv", "different", if (!identical(unname(pre), unname(mat))) "ok" else "fail: table hash identical")
            }
        } else add("plan", run, "record.json", "table hashes", "matrix and matrix_pre_ruv listed", "fail: hash missing")
        cd <- file.path(cells_dir, run)
        mf <- file.path(cd, "matrix.tsv")
        if (file.exists(mf) && file.exists(row$design_file)) {
            cols <- setdiff(names(utils::read.delim(mf, nrows = 1L, check.names = FALSE, colClasses = "character")), c("feature_id", "assay", "label"))
            ds <- utils::read.delim(row$design_file, colClasses = "character", na.strings = character(), quote = "")$sample
            ms <- scMatchSamples(ds, cols)
            add("plan", run, basename(row$design_file), "design samples vs matrix columns", "every matrix column has a design row",
                if (ms$n_unmatched == 0L) "ok" else sprintf("fail: %d of %d matrix columns unmatched", ms$n_unmatched, ms$n_matrix),
                ms$n_matrix, ms$n_unmatched)
            if (ms$n_unmatched == 0L) add("plan", run, basename(row$design_file), "sample name match", "exact or lowercased", "ok", ms$n_matrix, 0L)
        }
        if (nzchar(row$primary_file) && file.exists(row$primary_file) && file.exists(row$design_file)) {
            lab <- trimws(readLines(row$primary_file, n = 1L, warn = FALSE))
            grp_names <- unique(as.character(utils::read.delim(row$design_file, colClasses = "character", quote = "")$group))
            add("plan", run, basename(row$primary_file), "primary contrast against the declared primary", "the declared primary, same orientation",
                scCheckPrimary(lab, scSplit(row$primary), grp_names))
        }
        df <- file.path(cd, "da.tsv")
        if (file.exists(df)) {
            da <- utils::read.delim(df, colClasses = "character", na.strings = c("NA", ""), quote = "", check.names = FALSE)
            labels <- unique(da$contrast)
            cmap <- scReadContrastMap(row$contrast_map, row$set)
            if (length(cmap)) {
                miss <- setdiff(labels, names(cmap))
                add("plan", run, "da.tsv", "contrast labels in the contrast map", "every label mapped",
                    if (!length(miss)) "ok" else sprintf("fail: %d label(s) not mapped", length(miss)), length(labels), length(miss))
                grp_names <- unique(as.character(utils::read.delim(row$design_file, colClasses = "character", quote = "")$group))
                ori <- vapply(names(cmap), function(l) scContrastOrientation(l, cmap[[l]], grp_names), integer(1))
                add("plan", run, "da.tsv", "contrast label orientation against the truth contrast", "same orientation",
                    if (all(ori %in% 1L)) "ok" else if (anyNA(ori)) "fail: orientation unknown for a label" else
                        "fail: a label is reversed against the truth contrast (the scorer flips the sign)",
                    length(ori), sum(!(ori %in% 1L)))
                for (id in scSplit(row$truth_ids)) for (tc in unique(unname(cmap))) {
                    f <- file.path(row$truth_dir, id, paste0(tc, ".tsv"))
                    add("plan", run, paste0(id, "/", tc, ".tsv"), "truth file of a mapped contrast", "exists",
                        if (file.exists(f)) "ok" else "fail: truth file absent")
                }
            } else add("plan", run, "da.tsv", "contrast labels in the contrast map", "a contrast map", "fail: no contrast map")
            # truth-key coverage, counts only
            ids <- scSplit(row$truth_ids)
            for (id in ids) for (ct in names(cmap)) {
                f <- file.path(row$truth_dir, id, paste0(cmap[[ct]], ".tsv"))
                if (!file.exists(f)) next
                d <- da[da$contrast == ct & !is.na(da$p), , drop = FALSE]
                tk <- tryCatch(scTruthKeys(d$feature_id, d$assay, row$key_adapter, key_fn), error = function(e) NULL)
                if (is.null(tk)) {
                    add("plan", run, paste0(id, "/", cmap[[ct]], ".tsv"), "truth-key coverage", "a key function", "fail: key function missing")
                    next
                }
                tr <- scReadTsv(f, id_cols = "key")
                mapped <- !is.na(tk$key)
                add("plan", run, paste0(id, "/", cmap[[ct]], ".tsv"), paste0("truth-key coverage (", ct, ")"),
                    "tested features mapped to a truth key", "ok", length(tk$key), sum(!mapped))
                add("plan", run, paste0(id, "/", cmap[[ct]], ".tsv"), paste0("tested features in the truth (", ct, ")"),
                    "count of tested features whose key is in the truth", "ok", sum(mapped & tk$key %in% tr$key), sum(!(mapped & tk$key %in% tr$key)))
            }
        }
    }
    if (length(res)) do.call(rbind, res) else NULL
}
