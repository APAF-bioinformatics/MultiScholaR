# KIT-295 scorer, cell level: reads the files a counted cell writes (the harness tables `da.tsv`, `matrix_pre_ruv.tsv`,
# `matrix.tsv`, `matrix_display.tsv`, `ruv.tsv`, `features.tsv`, `itsd.tsv` in the private cell folder; `record.json`
# and `da-counts.tsv` in the record folder) and the set's truth table (a step-P output), and writes the long
# `metrics.tsv` (7.3). Also the schema check: columns and types only, no value read into any output.
# Needs scorer-lib.R sourced first.

# ---- reading ---------------------------------------------------------------------------------------------------

scReadTsv <- function(path, id_cols = c("feature_id", "assay", "contrast", "key")) {
    hdr <- names(utils::read.delim(path, nrows = 1L, check.names = FALSE, stringsAsFactors = FALSE))
    cc <- stats::setNames(rep(NA, length(hdr)), hdr)
    cc[names(cc) %in% id_cols] <- "character"
    utils::read.delim(path, colClasses = cc, check.names = FALSE, stringsAsFactors = FALSE,
                      na.strings = c("NA", ""), quote = "")
}

scReadRecord <- function(rec_dir) jsonlite::fromJSON(file.path(rec_dir, "record.json"), simplifyVector = FALSE)

#' A cell's DA rows in the scorer's form: key, feature_id, assay, contrast, log2fc, p, called. The key is the truth key
#' (`scTruthKeys`); a feature with no key has NA. The count of unmapped features is the attribute `n_unmapped`.
scNormaliseDa <- function(da, key_adapter = "identity", key_fn = NULL, keep_adj = FALSE) {
    tk <- scTruthKeys(da$feature_id, da$assay, key_adapter, key_fn)
    out <- data.frame(key = tk$key, feature_id = as.character(da$feature_id), assay = da$assay, contrast = da$contrast,
                      log2fc = as.numeric(da$log2fc), p = as.numeric(da$p),
                      called = as.character(da$called_own) %in% c("TRUE", "T", "true"), stringsAsFactors = FALSE)
    # KIT-435: the per-feature export needs the app's adjusted value and the mean intensity; only under the plan flag (the default output is unchanged)
    if (isTRUE(keep_adj)) {
        out$adj_p <- as.numeric(da$s_own)
        out$mean_expr <- if ("mean_expression" %in% names(da)) as.numeric(da$mean_expression) else NA_real_
    }
    # P2-15: the runner's key remap marks a feature with no unique truth key as `unmapped:<id>`; the adapter is then identity and counts 0, so the marked tested rows are added
    attr(out, "n_unmapped") <- tk$n_unmapped + sum(startsWith(out$key %||% "", "unmapped:") & is.finite(out$p), na.rm = TRUE)
    out
}

scRecordK <- function(record) {
    for (v in list(record$ruv_record$k_proteomics$best_k, record$ruv_record$k_trx$k, record$ruv_record$k_omics$k)) {
        if (!is.null(v) && length(v) && !is.na(v[[1L]])) return(paste(unlist(v), collapse = ","))
    }
    NA_character_
}

#' A truth object for one truth id and truth contrast: a table (used for every contrast), a list of tables by
#' contrast, or a list by truth id of lists of tables by contrast
scGetTruth <- function(truth, id, contrast) {
    if (is.null(truth)) return(NULL)
    if (is.data.frame(truth)) return(truth)
    t1 <- if (!is.null(truth[[id]])) truth[[id]] else truth
    if (is.data.frame(t1)) return(t1)
    t1[[contrast]]
}

# ---- one cell --------------------------------------------------------------------------------------------------

scRow <- function(measure, value = NA_real_, status = "computed", assay = "", contrast = "", detail = "") {
    data.frame(measure = measure, assay = assay, contrast = contrast, detail = detail,
               value = suppressWarnings(as.numeric(value)), status = status, stringsAsFactors = FALSE)
}

# KIT-317 SC-7: "batch_in_model" = the declared batch is a term of the test model and there is no W (option batch_in_model). The
# option groups_all_features_batch is class "w_in_model" with the plan flag `batch_in_model` TRUE (W plus a batch term).
SC_OPTION_CLASSES <- c("none", "correcting", "w_in_model", "batch_in_model")

#' Score one cell.
#' @param rec_dir The record folder (`record.json`).
#' @param cell_dir The private cell folder (the harness tables). Needed only for a completed cell.
#' @param plan List (one run of the plan file, see `scPlanRun`): `option`, `option_class` ("none", "correcting" or
#'   "w_in_model", from route x option per 6.1, never from the files), `primary`, `nuisance_cols` and `nuisance_types`
#'   (design columns; "categorical" or "order"), `batch_main` (the design column used by silhouette, LISI and PVCA),
#'   `rep_col`, `treat_lfc`, `key_adapter`, `truths` (list of list(id, mode, frame_rule, complete_null)), `contrast_map`
#'   (named: app label -> truth contrast), `controls`, `controls_untested`, `controls_tested_label`, `assays`,
#'   `sens_exact`, `linear_label`, `bootstrap`, `seed`.
#' @param samples Design data frame: `sample`, `group` and the columns the plan names.
#' @param base_cell_dir The private folder of the baseline `none` cell of the same set, unit, variant and design, or
#'   NULL when this cell is the baseline.
#' @param truth NULL, a truth table, a list of tables by contrast, or a list by truth id of those.
#' @param key_fn The preparation's `featureKey(feature_id, arm)`, for the adapter "featureKey".
#' @return The long metrics data frame, with the keyed DA rows as the attribute `da`.
scScoreCell <- function(rec_dir, cell_dir, plan, samples, base_cell_dir = NULL, truth = NULL, key_fn = NULL) {
    # KIT-317 I-01: an option whose scoring class or flag the producer did not set is a plan error, never a silent 0.9.1 reading
    if (identical(plan$option, "batch_in_model") && !identical(plan$option_class, "batch_in_model")) {
        stop(structure(class = c("sc_plan_inconsistent", "error", "condition"), list(call = NULL,
            message = "option batch_in_model needs option_class batch_in_model")))
    }
    if (identical(plan$option, "groups_all_features_batch") && !isTRUE(plan$batch_in_model)) {
        stop(structure(class = c("sc_plan_inconsistent", "error", "condition"), list(call = NULL,
            message = "option groups_all_features_batch needs the plan flag batch_in_model")))
    }
    record <- scReadRecord(rec_dir)
    acc <- list()
    add <- function(...) acc[[length(acc) + 1L]] <<- scRow(...)
    status <- scCellStatus(record$outcome, record$refusal_step, record$refusal_class)
    add("cell_status", status = status, detail = record$outcome %||% "")
    add("seconds", record$seconds %||% NA_real_)
    add("samples_retained", record$samples_retained %||% NA_real_)
    k_rec <- scRecordK(record)
    add("k_recorded", NA_real_, detail = if (is.na(k_rec)) "" else k_rec)
    if (!identical(status, "completed")) return(do.call(rbind, acc))
    cls <- plan$option_class %||% "none"
    if (!cls %in% SC_OPTION_CLASSES) stop("unknown option class: ", cls, call. = FALSE)
    # KIT-435: "TRUE", "truth_only" (rows of the truth's features only) or "aggregate" (no row leaves: Cox); anything else builds nothing
    export_mode <- if ((plan$export_features %||% "FALSE") %in% SC_EXPORT_MODES) plan$export_features else ""
    export_meta <- plan$meta %||% list(run = basename(rec_dir), set = "", unit = "", route = "", option = plan$option %||% "", variant = "N1", design = "A")
    feat_rows <- list(); feat_agg <- list(); feat_status <- list(); mod_check <- list(); mod_diag <- list()
    # KIT-448: the referenced measures (aggregates only) of the flagged cells; the captured fit is read once per cell (SEQC has none: no referenced calls, VAL-1126 D3)
    ref_on <- nzchar(export_mode) && (isTRUE(plan$ref_measures) || identical(Sys.getenv("K448_REF"), "1"))
    ref_acc <- list()
    ref_fs <- if (ref_on && !identical(as.character(export_meta$route), "trx_screen")) scReadFitStats(cell_dir)

    pre <- scMatrix(scReadTsv(file.path(cell_dir, "matrix_pre_ruv.tsv")))
    mat <- scMatrix(scReadTsv(file.path(cell_dir, "matrix.tsv")))
    disp_path <- file.path(cell_dir, "matrix_display.tsv")
    disp <- if (file.exists(disp_path)) scMatrix(scReadTsv(disp_path))
    ruv_path <- file.path(cell_dir, "ruv.tsv")
    ruv <- if (file.exists(ruv_path)) scReadTsv(ruv_path, id_cols = c("assay", "sample", "factor"))
    da <- scNormaliseDa(scReadTsv(file.path(cell_dir, "da.tsv")), plan$key_adapter %||% "identity", key_fn, keep_adj = nzchar(export_mode))
    add("n_unmapped_keys", attr(da, "n_unmapped"))
    base_pre <- if (is.null(base_cell_dir)) pre else scMatrix(scReadTsv(file.path(base_cell_dir, "matrix_pre_ruv.tsv")))
    base_da <- if (is.null(base_cell_dir)) da else
        scNormaliseDa(scReadTsv(file.path(base_cell_dir, "da.tsv")), plan$key_adapter %||% "identity", key_fn)

    # design rows by matrix column (exact, else lowercased)
    all_cols <- union(colnames(mat), colnames(base_pre))
    ms <- scMatchSamples(samples$sample, all_cols)
    add("samples_matched", ms$n_matrix - ms$n_unmatched, status = if (ms$n_unmatched == 0L) "computed" else
        scNC(sprintf("%d of %d matrix samples have no design row", ms$n_unmatched, ms$n_matrix)), detail = ms$method)
    if (ms$n_unmatched > 0L) return(structure(do.call(rbind, acc), da = da))
    smp <- samples[ms$at, , drop = FALSE]
    rownames(smp) <- all_cols
    g_all <- stats::setNames(as.character(smp$group), all_cols)
    # KIT-435 D-03 (b): the Cox aggregates need the moderated fit; the scorer refits the cell's matrix and the check decides whether it is used
    # The settings of the moderation come from the cell's analysis record; the check refuses when they cannot be read (never a guess)
    ebs <- if (identical(export_mode, "aggregate")) scRecordedEbayes(rec_dir)
    mod <- if (!is.null(ebs) && identical(ebs$status, "ok"))
        tryCatch(scRefitModerated(cell_dir, g_all, unique(da$contrast), trend = ebs$trend, robust = ebs$robust), error = function(e) NULL)
    ncols <- plan$nuisance_cols %||% character()
    ntypes <- plan$nuisance_types %||% rep("categorical", length(ncols))
    nuis_all <- if (length(ncols)) {
        out <- smp[, ncols, drop = FALSE]
        for (i in seq_along(ncols)) out[[i]] <- if (identical(ntypes[[i]], "order")) as.numeric(out[[i]]) else as.character(out[[i]])
        out
    }
    bmain <- plan$batch_main %||% ""
    batch_type <- if (nzchar(bmain)) ntypes[[match(bmain, ncols)]] else "none"
    batch_all <- if (nzchar(bmain)) stats::setNames(as.character(smp[[bmain]]), all_cols)
    rep_all <- if (nzchar(plan$rep_col %||% "")) stats::setNames(as.character(smp[[plan$rep_col]]), all_cols)

    # the representation of the option (6.1): the PCA matrix and the values the test uses, from the class in the plan
    # SC-7: a batch_in_model cell has no correction: its matrix is the pre-RUV matrix (identical to design A's), the test fits the
    # batch as a term, and the "after" side of the representation measures is not computed
    bim <- identical(cls, "batch_in_model")
    after_nc <- if (bim) scNC("batch held in the model")
    opt_mat <- if (identical(cls, "w_in_model") && !is.null(disp)) disp else if (bim) pre else mat
    test_mat <- if (identical(cls, "w_in_model")) (if (!is.null(disp)) mat else pre) else if (bim) pre else mat
    assays <- plan$assays %||% unique(sub("\r.*$", "", rownames(opt_mat)))
    kk <- scKFromRecord(record, assays, plan$option %||% "none", ruv)
    rows_of <- function(M, a) M[startsWith(rownames(M), paste0(a, "\r")), , drop = FALSE]
    primary <- plan$primary
    pca_rows <- NULL

    for (a in assays) {
        oa <- rows_of(opt_mat, a)
        ba <- rows_of(base_pre, a)
        ma <- rows_of(test_mat, a)
        ra <- if (!is.null(ruv)) ruv[ruv$assay %in% c(a, "all"), , drop = FALSE]
        k <- kk$k[[a]]
        add("k_assay", k, status = if (is.na(k)) scNC("k not in the record") else "computed", assay = a)
        if (nzchar(kk$notes[[a]])) add("assay_note", NA_real_, assay = a, detail = kk$notes[[a]])
        cm <- scCommon(oa, ba)
        if (!ncol(cm$a)) next
        g <- g_all[cm$samples]
        sep <- scPcaOptionVsBaseline(oa, ba, g_all, primary, k = k)
        add("n_common_features", cm$n_features, assay = a)
        add("pca_status", NA_real_, status = after_nc %||% sep$option$status, assay = a)
        # KIT-295 restart rule R1: the option side's sample scores, for the plan rows that ask for them, on the displayed assay (the first assay without one)
        if (isTRUE(plan$pca_export) && !bim && scIsOk(sep$option$status) &&
            identical(a, if (nzchar(plan$display_assay %||% "")) plan$display_assay else assays[[1L]])) {
            pca_rows <- scPcaExportRows(cm$a, g, primary)
        }
        for (side in c("option", "baseline")) {
            s <- sep[[side]]
            if (!scIsOk(s$status)) next
            if (bim && identical(side, "option")) next
            for (nm in c("D_w", "D_b_primary", "D_b_mean", "S", "S_mean")) add(nm, s[[nm]], assay = a, detail = side)
            if (scIsOk(s$status_df)) {
                for (nm in c("D_w_df", "D_b_full", "S_df")) add(nm, s[[nm]], assay = a, detail = side)
            } else add("S_df", NA_real_, status = s$status_df, assay = a, detail = side)
        }
        if (bim) {
            add("separation", NA_real_, status = after_nc, assay = a, detail = "option")
        } else if (scIsOk(sep$option$status) && scIsOk(sep$baseline$status)) {
            for (nm in c("D_w", "D_b_primary", "S", "S_df")) {
                add(paste0("ratio_", nm), sep$ratios[[nm]], assay = a,
                    status = if (nm == "S_df" && !scIsOk(sep$option$status_df)) sep$option$status_df else "computed")
            }
            for (nm in names(sep$ratios$words)) add(paste0("words_", nm), NA_real_, assay = a, detail = sep$ratios$words[[nm]] %||% "")
        }
        # W and the sensitivity representation, only where the plan says W is in the model (6.1)
        W <- NULL
        sens <- NULL
        w_missing <- identical(cls, "w_in_model")
        # D4-02: with k 0 the test model holds no W: the partial R squared is the none model on the test values and the sensitivity
        # representation equals the test values; the rows are labelled "k 0", never "W not in the outputs"
        k_zero <- identical(cls, "w_in_model") && length(k) == 1L && is.finite(k) && k == 0
        if (k_zero) {
            w_missing <- FALSE
            add("w_status", NA_real_, assay = a, detail = "k 0: no W in the model; computed as the model without W")
        } else if (identical(cls, "w_in_model") && !is.null(ra)) {
            W <- scWFromRuv(ra, a, cm$samples)
            w_missing <- is.null(W)
        }
        lab_lin <- if (isTRUE(plan$linear_label)) "linear approximation of the test's model" else ""
        if (identical(cls, "w_in_model")) {
            if (w_missing) {
                add("sensitivity", NA_real_, status = scNC("W not in the outputs"), assay = a)
            } else {
                rn <- intersect(rownames(cm$a), rownames(ma))
                sens <- scCommon(if (k_zero) ma[rn, cm$samples, drop = FALSE] else scSensitivity(ma[rn, cm$samples, drop = FALSE], g, W))$a
                ss <- scPcaSeparation(sens, g, primary, k = k)
                lab <- if (k_zero) "sensitivity k 0" else if (isTRUE(plan$sens_exact)) "sensitivity" else paste("sensitivity", lab_lin)
                for (nm in c("D_w", "D_b_primary", "S", "S_df")) {
                    if (scIsOk(ss$status) && (nm != "S_df" || scIsOk(ss$status_df))) add(nm, ss[[nm]], assay = a, detail = trimws(lab))
                }
            }
        }
        reps <- list(option = cm$a, baseline = cm$b)
        if (!is.null(sens)) reps$sensitivity <- sens
        for (nm in names(reps)) {
            if (bim && identical(nm, "option")) {
                add("rle", NA_real_, status = after_nc, assay = a, detail = nm)
                next
            }
            rle <- scRle(reps[[nm]], g)
            if (scIsOk(rle$status)) {
                add("rle_abs_median", rle$abs_median, assay = a, detail = nm)
                add("rle_iqr", rle$iqr, assay = a, detail = nm)
            } else add("rle", NA_real_, status = rle$status, assay = a, detail = nm)
        }
        # silhouette, LISI and PVCA by group and by the main batch, on the m-PC scores of 6.2
        batch <- if (!is.null(batch_all)) batch_all[cm$samples]
        elig <- scBatchEligibility(g, batch, batch_type)
        if (scIsOk(sep$option$status)) {
            for (nm in c("option", "baseline")) {
                if (bim && identical(nm, "option")) {
                    for (mn in c("silhouette_group", "lisi_group", "lisi_group_full_space", "silhouette_batch", "lisi_batch",
                                 "lisi_batch_full_space")) add(mn, NA_real_, status = after_nc, assay = a, detail = nm)
                    next
                }
                X <- if (nm == "option") cm$a else cm$b
                pcs <- scPcaScores(X)
                m <- sep[[nm]]$m
                sc <- pcs$scores[, seq_len(m), drop = FALSE]
                sg <- scSilhouette(sc, g)
                add("silhouette_group", sg$mean, status = sg$status, assay = a, detail = nm)
                lg <- scLisi(sc, g)
                add("lisi_group", lg$median %||% NA_real_, status = lg$status, assay = a, detail = nm)
                lgf <- scLisi(pcs$scores, g)
                add("lisi_group_full_space", lgf$median %||% NA_real_, status = lgf$status, assay = a, detail = nm)
                if (scIsOk(elig)) {
                    sb <- scSilhouette(sc, batch)
                    add("silhouette_batch", sb$mean, status = sb$status, assay = a, detail = nm)
                    lb <- scLisi(sc, batch)
                    add("lisi_batch", lb$median %||% NA_real_, status = lb$status, assay = a, detail = nm)
                    add("lisi_batch_perfect_mixing", scPerfectMixing(batch), assay = a, detail = nm)
                    lbf <- scLisi(pcs$scores, batch)
                    add("lisi_batch_full_space", lbf$median %||% NA_real_, status = lbf$status, assay = a, detail = nm)
                } else {
                    add("silhouette_batch", NA_real_, status = elig, assay = a, detail = nm)
                    add("lisi_batch", NA_real_, status = elig, assay = a, detail = nm)
                }
            }
            for (nm in names(reps)) {
                if (bim && identical(nm, "option")) {
                    add("pvca", NA_real_, status = after_nc, assay = a, detail = nm)
                    next
                }
                pv <- if (scIsOk(elig)) scPvca(reps[[nm]], g, batch) else list(status = elig)
                if (scIsOk(pv$status)) {
                    for (fn in names(pv$fractions)) add(paste0("pvca_", fn), pv$fractions[[fn]], assay = a, detail = nm)
                    if (length(unique(g)) == 2L) {
                        add("pvca_label", NA_real_, assay = a, detail = "two-level group: weakly estimated random effect")
                    }
                } else add("pvca", NA_real_, status = pv$status, assay = a, detail = nm)
            }
        }
        # median partial R^2 from the model the option's test fits (6.3): the values the test uses, W where it is in the model
        yv <- ma[intersect(rownames(cm$a), rownames(ma)), cm$samples, drop = FALSE]
        nuis <- if (!is.null(nuis_all)) nuis_all[cm$samples, , drop = FALSE]
        reason <- "no recorded nuisance factor"
        # one reading per declared nuisance reading (R3-05); no readings declared: one joint model of all the columns
        readings <- plan$nuisance_readings
        if (is.null(readings) || !length(readings)) readings <- if (length(ncols)) list(ncols) else list(NULL)
        for (nm in c("option", "baseline")) {
            if (identical(nm, "option") && identical(cls, "w_in_model") && w_missing) {
                add("partial_r2", NA_real_, status = scNC("W not in the outputs"), assay = a, detail = nm)
                next
            }
            for (ri in seq_along(readings)) {
                rd <- readings[[ri]]
                nu <- if (!is.null(nuis) && !is.null(rd)) nuis[, rd, drop = FALSE]
                dd <- if (ri == 1L) nm else sprintf("%s [%s]", nm, paste(rd, collapse = "+"))
                p <- if (nm == "option") scPartialR2(yv, g, nu, W = W, nuisance_reason = reason) else
                    scPartialR2(cm$b, g, nu, nuisance_reason = reason)
                add("partial_r2_nuisance", p$nuisance_median, status = p$nuisance_status %||% p$status, assay = a, detail = dd)
                if (ri == 1L) add("partial_r2_group", p$group_median, status = p$status, assay = a, detail = nm)
                add("partial_r2_df_resid", p$df_resid %||% NA_real_, assay = a, detail = dd)
                add("partial_r2_q", p$q %||% NA_real_, assay = a, detail = dd)
                add("chance_level", p$chance %||% NA_real_, assay = a, detail = dd)
            }
        }
        if (nzchar(lab_lin)) add("partial_r2_label", NA_real_, assay = a, detail = lab_lin)
        # SC-5: the declared batch is a term of the model the option fits: its partial R squared is "in the model"
        if (bim || isTRUE(plan$batch_in_model)) {
            add("partial_r2_nuisance_in_model", NA_real_, assay = a, detail = sprintf("option: the declared batch (%s) is in the model", bmain))
        }
        # technical-replicate agreement (6.4.4)
        if (!is.null(rep_all)) {
            rg <- rep_all[cm$samples]
            for (nm in names(reps)) {
                tr <- scTechRep(reps[[nm]], rg)
                add("techrep_median_sd", tr$median_sd %||% NA_real_, status = tr$status, assay = a, detail = nm)
                add("techrep_median_pearson", tr$median_pairwise_pearson %||% NA_real_, status = tr$status, assay = a, detail = nm)
            }
        }
    }

    # DA based measures, per assay and contrast
    treat <- plan$treat_lfc %||% 0
    truths <- plan$truths %||% list(list(id = "truth", mode = "standard", frame_rule = "uncentred", complete_null = FALSE))
    cmap <- plan$contrast_map %||% character()
    for (a in unique(da$assay)) for (ct in unique(da$contrast[da$assay == a])) {
        d <- da[da$assay == a & da$contrast == ct, , drop = FALSE]
        tct <- if (!is.na(cmap[ct])) cmap[[ct]] else ct
        # orientation of the app's contrast against the truth's (R3-11): a reversed label flips the sign, an unknown one refuses
        orient <- if (identical(tct, ct)) 1L else scContrastOrientation(ct, tct, unique(as.character(samples$group)))
        if (!identical(orient, 1L)) {
            add("contrast_orientation", if (is.na(orient)) NA_real_ else orient, assay = a, contrast = ct,
                status = if (is.na(orient)) scNC("contrast orientation unknown") else "computed",
                detail = if (is.na(orient)) "" else "reversed against the truth contrast: log2FC sign flipped for the truth rows")
        }
        d_truth <- d
        if (identical(orient, -1L)) d_truth$log2fc <- -d_truth$log2fc
        cl <- scCalls(d)
        for (nm in names(cl)) add(paste0("calls_", nm), cl[[nm]], assay = a, contrast = ct)
        p <- d$p[is.finite(d$p)]
        h <- scPHist(p)
        for (i in seq_along(h)) add("p_hist", h[[i]], assay = a, contrast = ct, detail = sprintf("bin%02d", i))
        add("p_hist_label", NA_real_, assay = a, contrast = ct,
            detail = if (treat != 0) "conservative by construction (TREAT threshold is not 0)" else "")
        pi0 <- scPi0(p)
        add("pi0", pi0$pi0 %||% NA_real_, status = pi0$status, assay = a, contrast = ct)
        add("ks_distance", scKs(p), assay = a, contrast = ct, detail = "this cell")
        add("null_rate_p05", scNullRate(p, 0.05), assay = a, contrast = ct)
        add("null_rate_p01", scNullRate(p, 0.01), assay = a, contrast = ct)
        ctl <- plan$controls
        first_truth <- NULL
        for (ts in truths) {
            tr <- scGetTruth(truth, ts$id, tct)
            if (is.null(tr)) next
            if (is.na(orient)) {
                add("truth", NA_real_, status = scNC("contrast orientation unknown"), assay = a, contrast = ct, detail = ts$id)
                next
            }
            if (is.null(first_truth)) first_truth <- tr
            bd <- base_da[base_da$assay == a & base_da$contrast == ct & is.finite(base_da$p), , drop = FALSE]
            sc_t <- scTruthScore(d_truth, tr, if (is.null(base_cell_dir)) NULL else bd$key, ts$mode %||% "standard",
                                 ts$frame_rule %||% "uncentred")
            id <- ts$id
            if (!identical(sc_t$status, "computed")) {
                add("truth", NA_real_, status = sc_t$status, assay = a, contrast = ct, detail = id)
                next
            }
            if (identical(sc_t$mode, "qpcr")) {
                q <- sc_t$qpcr
                add("qpcr_n", q$n, status = q$status, assay = a, contrast = ct, detail = id)
                for (nm in c("offset", "rmsd_centred", "bias_uncentred", "rmse_uncentred", "bias_centred", "rmse_centred")) {   # R5 adds the last two
                    add(paste0("qpcr_", nm), q[[nm]] %||% NA_real_, status = q$status, assay = a, contrast = ct, detail = id)
                }
                next
            }
            # KIT-435: the per-feature rows (or the Cox aggregates) of this cell and truth id, with their own error handler: an export
            # error is a status row and never touches the cell's metrics. Nothing is appended unless the whole export of the id succeeded.
            if (nzchar(export_mode)) {
                est <- tryCatch({
                    if (basename(rec_dir) %in% getOption("k295.test.export_fail", character())) stop("test switch: the export of this cell is refused", call. = FALSE)
                    mm <- if (identical(export_mode, "aggregate")) scMatchModerated(d, mod, why = if (!identical(ebs$status, "ok")) "settings not recorded" else "no moderated table of the cell")
                    chk <- if (!is.null(mm)) data.frame(run = export_meta$run, assay = a, contrast = ct, status = mm$status, coef = mm$coef,
                                                        n_checked = mm$n_checked, max_rel_dev = mm$max_rel_dev, ebayes_trend = ebs$trend %||% NA,
                                                        ebayes_robust = ebs$robust %||% NA, ebayes_source = ebs$source %||% "settings not recorded", stringsAsFactors = FALSE)
                    if (identical(export_mode, "aggregate")) {
                        ag <- scFeatureAggregates(d_truth, tr, export_meta, a, ct, id, mm)
                        n_out <- nrow(ag$bins)
                        n_om <- 0L
                        new_rows <- NULL
                    } else {
                        new_rows <- scFeatureLfcRows(d_truth, tr, export_meta, a, ct, tct, orient, id, include_absent = !identical(export_mode, "truth_only"))
                        n_out <- nrow(new_rows)
                        n_om <- attr(new_rows, "n_absent_omitted") %||% 0L
                        ag <- NULL
                    }
                    if (!is.null(new_rows)) feat_rows[[length(feat_rows) + 1L]] <- new_rows
                    if (!is.null(ag)) feat_agg[[length(feat_agg) + 1L]] <- ag
                    if (!is.null(chk)) mod_check[[length(mod_check) + 1L]] <- chk
                    if (identical(export_mode, "aggregate") && identical(ebs$status, "ok")) {
                        cl0 <- scFeatureClassify(d_truth, tr)
                        cls_row <- rep(NA_character_, nrow(d_truth))
                        cls_row[cl0$row] <- ifelse(cl0$role %in% c("positive", "null", "other") & !is.na(cl0$species), cl0$species, "not_scored")
                        # the diagnostic reads the refit under each setting of the moderation (the check itself uses the cell's recorded setting)
                        for (tr_i in c(FALSE, TRUE)) for (rb_i in c(FALSE, TRUE)) {
                            mi <- if (identical(tr_i, ebs$trend) && identical(rb_i, ebs$robust)) mm else scMatchModerated(d, tryCatch(scRefitModerated(cell_dir, g_all, unique(da$contrast), trend = tr_i, robust = rb_i), error = function(e) NULL))
                            dg <- scModeratedDiagRows(mi, cls_row, export_meta, a, ct, sprintf("trend=%s,robust=%s", tr_i, rb_i))
                            if (!is.null(dg)) mod_diag[[length(mod_diag) + 1L]] <- dg
                        }
                    }
                    data.frame(run = export_meta$run, truth_id = id, assay = a, contrast = ct, status = "exported", n_rows = n_out,
                               n_absent_omitted = n_om, error_class = "", message_sha256 = "", stringsAsFactors = FALSE)
                }, error = function(e) data.frame(run = export_meta$run, truth_id = id, assay = a, contrast = ct,
                                                  status = "not exported", n_rows = 0L, n_absent_omitted = 0L, error_class = class(e)[[1L]],
                                                  message_sha256 = digest::digest(conditionMessage(e), algo = "sha256", serialize = FALSE),
                                                  stringsAsFactors = FALSE))
                feat_status[[length(feat_status) + 1L]] <- est
                if (ref_on) ref_acc[[length(ref_acc) + 1L]] <- tryCatch(scRefCell(d_truth, d, tr, export_meta, a, ct, id, ref_fs, scReadPaperKeys()),
                    error = function(e) list(error = data.frame(run = as.character(export_meta$run), assay = a, contrast = ct, truth_id = id, error_class = class(e)[[1L]],
                                                                message_sha256 = digest::digest(conditionMessage(e), algo = "sha256", serialize = FALSE), stringsAsFactors = FALSE)))
            }
            for (nm in c("n_tested", "n_scored", "n_positives_tested", "n_nulls_tested", "n_calls", "n_true_calls",
                         "n_true_calls_in_denominator", "n_true_calls_outside_denominator", "n_false_calls",
                         "n_wrong_sign_calls", "n_null_calls", "tpr_denominator", "calls_outside_reference",
                         "calls_on_excluded_reference", "n_positive_no_sign", "n_positive_direction_only",
                         "n_unmapped", "n_truth_not_scored")) {
                add(paste0("truth_", nm), sc_t[[nm]], assay = a, contrast = ct, detail = id)
            }
            # SC-1 (VAL-553, owner answer VAL-586): per (cell, truth set), where the cell took a control list out of the test
            sn <- if (!is.null(plan$supplied_controls)) scSuppliedNullClass(tr, plan$supplied_controls)
            # I-03: also "removed" when the truth has nulls outside the list but the cell tested none of them
            null_removed <- !is.null(sn) && (identical(sn$kind, "all_controls") ||
                                             (!identical(sn$kind, "no_null_class") && sc_t$n_nulls_tested == 0L))
            if (null_removed && !identical(sn$kind, "all_controls")) sn$label <- SC_VAL553_NONE_TESTED
            if (null_removed) {
                add("truth_fdp", NA_real_, status = sn$label, assay = a, contrast = ct, detail = id)
                for (m in c("truth_n_null_calls", "truth_n_false_calls")) {
                    row_i <- which(vapply(acc, function(r) r$measure == m && r$detail == id && r$contrast == ct && r$assay == a, logical(1)))
                    if (length(row_i)) acc[[row_i[[length(row_i)]]]] <- scRow(m, NA_real_, status = sn$label, assay = a, contrast = ct, detail = id)
                }
            } else {
                add("truth_fdp", sc_t$fdp, status = sc_t$fdp_status, assay = a, contrast = ct, detail = id)
            }
            add("truth_tpr", sc_t$tpr, status = sc_t$tpr_status, assay = a, contrast = ct, detail = id)
            if (null_removed) add("truth_null_call_rate", NA_real_, status = sn$label, assay = a, contrast = ct, detail = id) else
                add("truth_null_call_rate", sc_t$null_call_rate, assay = a, contrast = ct, detail = id)
            if (!is.null(sn)) {
                add("truth_n_null_tested", sc_t$n_nulls_tested, assay = a, contrast = ct, detail = id)
                add("truth_n_null_truth", sn$n_null_truth, assay = a, contrast = ct, detail = id)
                add("truth_n_null_in_list", sn$n_null_controls, assay = a, contrast = ct, detail = id)
                if (null_removed) {
                    if (sc_t$n_nulls_tested > 0L) add("null_class_label", NA_real_, assay = a, contrast = ct,
                        detail = sprintf("%s: %d truth-null features were tested although the list names them", id, sc_t$n_nulls_tested))
                } else if (sn$kind %in% "partly_controls") {
                    add("null_class_label", NA_real_, assay = a, contrast = ct, detail = paste0(id, ": ", sn$label))
                }
                # F3: the BH family of a supplied cell is the non-control features
                n_t <- sum(is.finite(d$p))   # the BH family of the cell: one size, also in calls_family_label
                add("truth_family_size", n_t, assay = a, contrast = ct, detail = id)
                add("truth_family_positive_share", if (n_t) sc_t$n_positives_tested / n_t else NA_real_, assay = a, contrast = ct, detail = id)
                add("truth_family_label", NA_real_, assay = a, contrast = ct, detail = sprintf(
                    "%s: test family = non-control features (size %d, positive share %s); not comparable with options that test the controls",
                    id, as.integer(n_t), if (n_t) format(round(sc_t$n_positives_tested / n_t, 4)) else "NA"))
            }
            e <- sc_t$error
            for (i in seq_len(nrow(e))) {
                dd <- paste(id, e$frame[[i]], e$class[[i]])
                nst <- if (null_removed && e$class[[i]] == "null") sn$label else e$status[[i]]
                add("truth_bias", if (identical(nst, e$status[[i]])) e$bias[[i]] else NA_real_, status = nst, assay = a, contrast = ct, detail = dd)
                add("truth_rmse", if (identical(nst, e$status[[i]])) e$rmse[[i]] else NA_real_, status = nst, assay = a, contrast = ct, detail = dd)
                add("truth_error_n", e$n[[i]], assay = a, contrast = ct, detail = dd)
            }
            # SC-4: the null fold-change error summary, per frame (asked for by the plan)
            if (isTRUE(plan$null_error_summary) && sc_t$mode %in% c("standard", "tl4", "all_null") && sc_t$n_truth_null_keys > 0L) {
                for (fr in names(sc_t$null_abs_error_status)) {
                    dd <- paste(id, fr, "null")
                    if (null_removed) {
                        add("null_error_summary", NA_real_, status = sn$label, assay = a, contrast = ct, detail = dd)
                        next
                    }
                    if (!identical(sc_t$null_abs_error_status[[fr]], "computed")) {   # I-04: the frame's own reason
                        add("null_error_summary", NA_real_, status = sc_t$null_abs_error_status[[fr]], assay = a, contrast = ct, detail = dd)
                        next
                    }
                    ns <- scNullErrorSummary(sc_t$null_abs_error[[fr]])
                    add("null_error_n", ns$n, assay = a, contrast = ct, detail = dd)
                    if (!identical(ns$status, "computed")) {
                        add("null_error_summary", NA_real_, status = ns$status, assay = a, contrast = ct, detail = dd)
                        next
                    }
                    add("null_abs_error_median", ns$median, assay = a, contrast = ct, detail = dd)
                    add("null_abs_error_p95", ns$p95, assay = a, contrast = ct, detail = dd)
                    add("null_abs_error_p99", ns$p99, assay = a, contrast = ct, detail = dd)
                    for (b in names(ns$exceed)) {
                        add("null_abs_error_exceed_count", ns$exceed[[b]]$count, assay = a, contrast = ct, detail = paste(dd, ">", b))
                        add("null_abs_error_exceed_share", ns$exceed[[b]]$share, assay = a, contrast = ct, detail = paste(dd, ">", b))
                    }
                }
            }
            fo <- sc_t$frame_offsets
            for (i in which(fo$frame != "uncentred")) {
                add("frame_offset", fo$offset[[i]], status = fo$status[[i]], assay = a, contrast = ct, detail = paste(id, fo$frame[[i]]))
            }
            tt <- scTruthPrep(tr)$table
            if (is.null(ctl) && identical(ts$id, truths[[1L]]$id)) ctl <- tt$key[tt$role == "null"]
            if (identical(ts$id, truths[[1L]]$id)) {
                add("true_null_share", if (!null_removed && isTRUE(ts$complete_null) && isTRUE(sc_t$null_class_complete)) mean(tt$role[match(d$key[is.finite(d$p)], tt$key)] %in% "null") else NA_real_,
                    status = if (null_removed) sn$label else if (isTRUE(ts$complete_null) && isTRUE(sc_t$null_class_complete)) "computed" else
                        scNotApplicable(sprintf("the reference defines no complete null class (%d tested features have no unique truth key)", as.integer(sc_t$n_unmapped %||% 0L))),   # P2-15: with n
                    assay = a, contrast = ct, detail = "share of the tested features that are truth nulls")
            }
            if (identical(sc_t$mode, "standard") && id %in% c("k160", "k161", "k161share")) {   # VAL-545: the owner-requested recall at a fixed precision, with its own error handler
                for (tg in c(0.98, 0.95)) {
                    ra <- if (null_removed) list(status = sn$label, recall = NA_real_, n_called = NA_real_, p = NA_real_) else tryCatch(scRecallAtPrecision(sc_t$recall_rows, tg), error = function(e) list(status = scNC(paste("error", class(e)[[1L]])), recall = NA_real_, n_called = NA_real_, p = NA_real_))
                    dd <- format(tg)
                    add("truth_recall_at_precision", ra$recall, status = ra$status, assay = a, contrast = ct, detail = dd)
                    add("truth_recall_at_precision_n_called", ra$n_called, status = ra$status, assay = a, contrast = ct, detail = dd)
                    add("truth_recall_at_precision_p", ra$p, status = ra$status, assay = a, contrast = ct, detail = dd)
                }
            }
            if (isTRUE(plan$bootstrap) && sc_t$mode %in% c("standard", "quartet_rna", "tl4")) {   # P2-03: the TPR interval also applies in quartet_rna and tl4; FDP only in standard
                bs <- scTruthBootstrap(sc_t, seed = plan$seed %||% 1L)
                for (m in if (identical(sc_t$mode, "standard") && !null_removed) c("fdp", "tpr") else "tpr") for (b in c("lower", "upper")) {
                    add(paste0("truth_", m, "_", b, "_feature_resampling"), bs[[m]][[b]] %||% NA_real_, status = bs[[m]]$status,
                        assay = a, contrast = ct, detail = paste(id, "feature-resampling interval: supplementary table only"))
                }
            }
        }
        if (!is.null(plan$supplied_controls)) {   # F3: the call counts of a supplied cell are on the non-control family
            add("calls_family_label", NA_real_, assay = a, contrast = ct, detail = sprintf(
                "test family = non-control features (size %d); not comparable with options that test the controls", sum(is.finite(d$p))))
        }
        cc <- scControlCalls(d[is.finite(d$p), , drop = FALSE], ctl, isTRUE(plan$controls_untested))
        add("control_calls", cc$n_calls %||% NA_real_, status = cc$status, assay = a, contrast = ct)
        add("control_call_share", cc$share %||% NA_real_, status = cc$status, assay = a, contrast = ct)
        if (isTRUE(plan$controls_tested_label) && !isTRUE(plan$controls_untested)) {
            add("control_calls_label", NA_real_, assay = a, contrast = ct, detail = "used to estimate W: few calls by construction")
        }
    }
    out <- structure(do.call(rbind, acc), da = da, pca_scores = pca_rows)
    if (nzchar(export_mode)) {      # KIT-435: attributes only under the flag (a NULL attribute is not set, so the unflagged object is unchanged)
        attr(out, "feature_lfc") <- if (length(feat_rows)) do.call(rbind, feat_rows)
        attr(out, "feature_agg") <- if (length(feat_agg)) feat_agg
        attr(out, "feature_status") <- if (length(feat_status)) do.call(rbind, feat_status)
        attr(out, "moderated_check") <- if (length(mod_check)) do.call(rbind, mod_check)
        attr(out, "moderated_diag") <- if (length(mod_diag)) do.call(rbind, mod_diag)
        if (ref_on && length(ref_acc)) attr(out, "ref") <- ref_acc
    }
    out
}

# ---- KIT-435: the per-feature export and the Cox aggregates -----------------------------------------------------------------
# Built only under the plan flag `export_features` (SC_EXPORT_MODES). The per-feature rows go to a private folder of the job and leave it
# only encrypted (score-job.R); the aggregate mode (Cox, VAL-47) writes counts in bins and never a feature key or a per-feature value.

SC_EXPORT_MODES <- c("TRUE", "truth_only", "aggregate")
SC_FEATURE_COLS <- c("run", "set", "unit", "route", "option", "variant", "design", "assay", "contrast", "truth_contrast", "orientation",
                     "truth_id", "feature_key", "truth_status", "role", "truth_class", "species", "expected", "theta", "log2fc", "p", "adj_p", "called")
SC_AGG_LABEL <- "post hoc (declared 2026-12-16, after run-3 results)"
# D-10 (declared before dispatch): log2 fold-change bins of 0.05 on [-6, 6); the intensity is the table's `mean_expression` (log2 scale), bins of 1 on [0, 40)
# for the grid, whose fold-change bins are 0.25 wide. A bin's lower edge is written; -Inf is the bin below the range and the range's upper edge the bin above it.
SC_AGG_LFC <- c(lo = -6, hi = 6, width = 0.05)
SC_AGG_GRID_LFC <- c(lo = -6, hi = 6, width = 0.25)
SC_AGG_EXPR <- c(lo = 0, hi = 40, width = 1)

#' Roles of the tested features (finite p) of one cell and contrast against one truth table, as the scorer reads them: `unmapped` (NA or
#' `unmapped:<id>` key), `duplicate` (a second row of a key: the first is kept, scorer-lib.R scTruthAccuracy), `absent` (no truth row), else the
#' truth's role (`positive`, `null`, `other`, `excluded`). `row` indexes the rows of `d`.
scFeatureClassify <- function(d, tr) {
    row <- which(is.finite(d$p))
    key <- as.character(d$key[row])
    unmapped <- is.na(key) | startsWith(key, "unmapped:")
    dup <- !unmapped & duplicated(key)
    tp <- scTruthPrep(tr)
    m <- match(key, tp$table$key)
    m[unmapped] <- NA_integer_
    role <- ifelse(unmapped, "unmapped", ifelse(dup, "duplicate", ifelse(is.na(m), "absent", tp$table$role[m])))
    col <- function(nm) if (nm %in% names(tr)) as.character(tr[[nm]])[m] else rep(NA_character_, length(m))
    data.frame(row = row, role = role, truth_status = col("truth_status"), truth_class = col("class"), species = col("species"),
               expected = if ("expected" %in% names(tr)) suppressWarnings(as.numeric(tr$expected))[m] else rep(NA_real_, length(m)), theta = tp$table$theta[m], stringsAsFactors = FALSE)
}

#' One row per tested feature of a cell, contrast and truth id (KIT-435 K435-03). `d` is the DA table in the truth contrast's orientation
#' (`key, log2fc, p, called, adj_p`); `meta` the plan row's `run, set, unit, route, option, variant, design`. `include_absent` FALSE leaves out the
#' features with no truth row (their count is the attribute `n_absent_omitted`).
scFeatureLfcRows <- function(d, tr, meta, assay, contrast, truth_contrast, orientation, truth_id, include_absent = TRUE) {
    cl <- scFeatureClassify(d, tr)
    n <- nrow(cl)
    rp <- function(x) rep(as.character(x), length.out = n)
    r <- cl$row
    out <- data.frame(run = rp(meta$run), set = rp(meta$set), unit = rp(meta$unit), route = rp(meta$route), option = rp(meta$option),
                      variant = rp(meta$variant), design = rp(meta$design), assay = rp(assay), contrast = rp(contrast),
                      truth_contrast = rp(truth_contrast), orientation = rep(as.integer(orientation), length.out = n), truth_id = rp(truth_id),
                      feature_key = as.character(d$key[r]), truth_status = cl$truth_status, role = cl$role, truth_class = cl$truth_class,
                      species = cl$species, expected = cl$expected, theta = cl$theta, log2fc = d$log2fc[r], p = d$p[r],
                      adj_p = if ("adj_p" %in% names(d)) d$adj_p[r] else rep(NA_real_, n), called = d$called[r], stringsAsFactors = FALSE)
    n_om <- 0L
    if (!isTRUE(include_absent)) {
        drop <- out$role == "absent"
        n_om <- sum(drop)
        out <- out[!drop, , drop = FALSE]
    }
    rownames(out) <- NULL
    attr(out, "n_absent_omitted") <- as.integer(n_om)
    out
}

#' The lower edge of the bin of x (see SC_AGG_LFC); NA stays NA
scBinLo <- function(x, edges) {
    lo <- edges[["lo"]]; hi <- edges[["hi"]]; w <- edges[["width"]]
    b <- ifelse(x < lo, -Inf, ifelse(x >= hi, hi, lo + floor((x - lo) / w + 1e-9) * w))
    ifelse(is.na(x), NA_real_, ifelse(is.finite(b), round(b, 6), b))
}

#' Counts of the identical rows of a data frame of keys, in order of the keys
scCountRows <- function(x) {
    if (!nrow(x)) { x$n <- integer(); return(x) }
    k <- do.call(paste, c(unname(as.list(x)), sep = "\r"))
    first <- !duplicated(k)
    out <- x[first, , drop = FALSE]
    out$n <- as.integer(table(factor(k, levels = k[first])))
    out <- out[do.call(order, unname(as.list(out[, setdiff(names(out), "n"), drop = FALSE]))), , drop = FALSE]
    rownames(out) <- NULL
    out
}

#' KIT-435 D-03 (b): the eBayes settings (`trend`, `robust`) of a cell's differential abundance, read from its analysis record (`analysis-record.json` in the
#' record folder: the parameters of the `differential_abundance` entry, or its `model` block). A readable record that holds no value for a setting gives
#' the app's installed default (TRUE, as `inst/config/config.ini`), and `source` says so; a record that cannot be read gives `status` "unreadable" and nothing
#' is assumed.
scRecordedEbayes <- function(rec_dir) {
    rec <- tryCatch(jsonlite::fromJSON(file.path(rec_dir, "analysis-record.json"), simplifyVector = FALSE), error = function(e) NULL)
    da <- if (is.list(rec)) rec$analyses$differential_abundance
    if (!is.list(da)) return(list(status = "unreadable"))
    val <- function(nm) {
        for (pm in da$parameters) if (is.list(pm) && identical(tolower(as.character(pm$name %||% "")), tolower(nm))) {
            v <- as.logical(unlist(pm$value$value)); if (length(v) == 1L && !is.na(v)) return(v)
        }
        v <- as.logical(unlist(da$model[[nm]])); if (length(v) == 1L && !is.na(v)) return(v)
        NULL
    }
    tr <- val("eBayes_trend"); rb <- val("eBayes_robust")
    src <- if (!is.null(tr) && !is.null(rb)) "record" else if (is.null(tr) && is.null(rb)) "installed default (not in the record)" else
        "record for one setting, installed default (not in the record) for the other"
    list(status = "ok", trend = tr %||% TRUE, robust = rb %||% TRUE, source = src)
}

#' KIT-435 D-03 (b): the moderated fit of a proteomics cell, refitted by the scorer from the cell's private `matrix.tsv` with the app's own limma steps
#' (`lmFit` on the group means, `contrasts.fit` for each contrast label `first-second` of the DA table, `eBayes`). One row per feature and contrast: the
#' estimate, its standard error (`stdev.unscaled * sqrt(s2.post)`), the moderated t and the total degrees of freedom. `g_all` names the group of each
#' matrix sample. The ids are those of the DA table (`da.tsv` after the key remap; `da-app.tsv` is the same table with the app's ids, row for row).
#' The table is used only if `scMatchModerated` shows that it reproduces the DA table's raw p.
scRefitModerated <- function(cell_dir, g_all, labels, trend, robust) {
    tb <- scReadTsv(file.path(cell_dir, "matrix.tsv"))
    y <- scMatrix(tb)
    cols <- intersect(colnames(y), names(g_all))
    if (length(cols) < 3L) stop("fewer than 3 matrix samples have a group", call. = FALSE)
    y <- y[, cols, drop = FALSE]
    grp <- factor(unname(g_all[cols]))
    assay <- if ("assay" %in% names(tb)) as.character(tb$assay) else rep("all", nrow(tb))
    ids <- as.character(tb$feature_id)
    app_f <- file.path(cell_dir, "da-app.tsv")
    if (file.exists(app_f)) {
        a <- scReadTsv(app_f)
        b <- scReadTsv(file.path(cell_dir, "da.tsv"))
        if (nrow(a) != nrow(b)) stop("da-app.tsv and da.tsv differ in length", call. = FALSE)
        from <- paste(if ("assay" %in% names(a)) a$assay else "all", a$feature_id, sep = "\r")
        keep <- !duplicated(from)
        ids <- as.character(b$feature_id)[keep][match(paste(assay, ids, sep = "\r"), from[keep])]
    }
    design <- stats::model.matrix(~ 0 + grp)
    colnames(design) <- levels(grp)
    fit0 <- limma::lmFit(y, design)
    out <- list()
    for (lab in as.character(labels)) {
        pos <- gregexpr("-", lab, fixed = TRUE)[[1L]]
        hit <- NULL
        for (p in pos[pos > 0L]) {
            first <- substr(lab, 1L, p - 1L); second <- substr(lab, p + 1L, nchar(lab))
            if (first %in% levels(grp) && second %in% levels(grp)) { hit <- c(first, second); break }
        }
        if (is.null(hit)) next                      # a label that is not `group-group` has no refit: the check then fails for it
        cm <- matrix(0, nrow = ncol(design), ncol = 1L, dimnames = list(colnames(design), lab))
        cm[hit[[1L]], 1L] <- 1; cm[hit[[2L]], 1L] <- -1
        fit <- limma::eBayes(limma::contrasts.fit(fit0, cm), trend = trend, robust = robust)
        out[[length(out) + 1L]] <- data.frame(feature_id = ids, coef = lab, estimate = unname(fit$coefficients[, 1L]),
                                              se = unname(fit$stdev.unscaled[, 1L] * sqrt(fit$s2.post)), t = unname(fit$t[, 1L]),
                                              df_total = rep(as.numeric(fit$df.total), length.out = nrow(y)), stringsAsFactors = FALSE)
    }
    if (!length(out)) stop("no contrast label of the DA table names two groups", call. = FALSE)
    res <- do.call(rbind, out)
    res[!is.na(res$feature_id), , drop = FALSE]
}

#' Which coefficient of the moderated fit is this DA table? The one whose moderated t and total degrees of freedom reproduce the table's raw p
#' (relative deviation below `tol`) and whose estimate equals its log2 fold change, on every tested feature with a unique id: the falsifiable check of
#' KIT-435 D-03 (b). `d` is the DA table as the app wrote it (the app's orientation). Returns the standard error and the degrees of freedom aligned
#' to the rows of `d`, or a "not computed" status.
scMatchModerated <- function(d, mod, tol = 1e-6, why = "no moderated table of the cell") {
    n <- nrow(d)
    res <- function(status, coef = NA_character_, n_checked = 0L, dev = NA_real_, se = rep(NA_real_, n), df = rep(NA_real_, n), diag = NULL)
        list(status = status, coef = coef, n_checked = as.integer(n_checked), max_rel_dev = dev, se = se, df = df, diag = diag)
    if (is.null(mod) || !nrow(mod)) return(res(scNC(why)))
    id <- as.character(d$feature_id)
    ok <- is.finite(d$p) & !(id %in% id[duplicated(id)])
    if (!any(ok)) return(res(scNC("no tested feature with a unique id")))
    worst <- NA_real_
    best <- NULL      # the readings of the coefficient closest to the table (KIT-435 diagnostic): per row of `d`, NA where the row was not compared
    for (cf in unique(mod$coef)) {
        mc <- mod[mod$coef == cf, , drop = FALSE]
        mc <- mc[!(mc$feature_id %in% mc$feature_id[duplicated(mc$feature_id)]), , drop = FALSE]
        m <- match(id, mc$feature_id)
        use <- ok & !is.na(m)
        if (sum(use) < sum(ok)) next
        t_m <- mc$t[m[use]]; df_m <- mc$df_total[m[use]]
        p_re <- 2 * stats::pt(-abs(t_m), df_m)
        rel <- abs(p_re - d$p[use]) / pmax(d$p[use], 1e-300)
        lfc_dev <- abs(mc$estimate[m[use]] - d$log2fc[use]) / pmax(1, abs(d$log2fc[use]))
        dev <- suppressWarnings(max(rel, na.rm = TRUE))
        worst <- if (is.na(worst)) dev else min(worst, dev)
        if (is.null(best) || isTRUE(dev < best$dev)) {
            rel_all <- rep(NA_real_, n); lfc_all <- rep(NA_real_, n)
            rel_all[use] <- rel; lfc_all[use] <- abs(mc$estimate[m[use]] - d$log2fc[use])
            best <- list(coef = cf, dev = dev, rel = rel_all, abs_lfc = lfc_all, p = d$p)
        }
        if (all(is.finite(rel)) && all(rel < tol) && all(is.finite(lfc_dev)) && all(lfc_dev < 1e-8)) {
            se <- rep(NA_real_, n); df <- rep(NA_real_, n)
            se[use] <- mc$se[m[use]]; df[use] <- df_m
            return(res("computed", cf, sum(use), dev, se, df, diag = best))
        }
    }
    res(scNC("moderated check failed: no coefficient of the refit reproduces the raw p and the log2 fold change of the table"), n_checked = sum(ok), dev = worst, diag = best)
}

#' KIT-435 diagnostic of a failed (or passed) moderated check: per class of the aggregates and for all classes together, the readings of the coefficient
#' closest to the table: the number of features, the median and 95th percentile of the relative p deviation, the largest absolute log2 fold-change
#' deviation, and the count and share within `tol` (relative p deviation); then the same four figures for the features with raw p above `p_min`. Counts
#' and quantiles only, no feature value. `cls` is the class of each row of the table the check ran on (NA for a row outside the classification).
scModeratedDiagRows <- function(mm, cls, meta, assay, contrast, ebayes = "trend=FALSE,robust=FALSE", tol = 1e-6, p_min = 1e-10) {
    g <- mm$diag
    if (is.null(g)) return(NULL)
    one <- function(k, cl) {
        i <- if (is.na(k)) is.finite(g$rel) & !is.na(cl) else is.finite(g$rel) & !is.na(cl) & cl == k
        j <- i & g$p > p_min
        q <- function(v, pr) if (length(v)) unname(stats::quantile(v, pr, names = FALSE)) else NA_real_
        mx <- function(v) if (length(v)) max(v) else NA_real_
        data.frame(run = as.character(meta$run), assay = as.character(assay), contrast = as.character(contrast), ebayes = ebayes, class = if (is.na(k)) "all" else k,
                   coef = g$coef, n = sum(i), rel_p_median = q(g$rel[i], 0.5), rel_p_p95 = q(g$rel[i], 0.95), max_abs_lfc_dev = mx(g$abs_lfc[i]),
                   n_within = sum(g$rel[i] < tol), share_within = if (any(i)) mean(g$rel[i] < tol) else NA_real_,
                   n_p_above = sum(j), rel_p_median_p_above = q(g$rel[j], 0.5), rel_p_p95_p_above = q(g$rel[j], 0.95), max_abs_lfc_dev_p_above = mx(g$abs_lfc[j]),
                   n_within_p_above = sum(g$rel[j] < tol), share_within_p_above = if (any(j)) mean(g$rel[j] < tol) else NA_real_,
                   stringsAsFactors = FALSE)
    }
    do.call(rbind, c(list(one(NA_character_, cls)), lapply(sort(unique(stats::na.omit(cls))), one, cl = cls)))
}

#' The Cox aggregates of one cell, contrast and truth id (VAL-47: no feature key, no per-feature value). `class` is the truth's species for a scored
#' feature and `not_scored` otherwise (excluded truth rows, unmapped, absent and duplicate keys). Tables: `bins` (class by log2 fold-change bin),
#' `grid` (class by mean-intensity bin by fold-change bin) and `centred` (per class: the features whose Benjamini-Hochberg adjusted p is below `alpha`
#' for "the log ratio equals the `centre_species` median": t = (log2fc - offset) / se, the moderated se, the total df, BH over every tested feature
#' with a standard error; `up` and `down` by the sign of log2fc - offset). `mm` is the result of `scMatchModerated`.
scFeatureAggregates <- function(d, tr, meta, assay, contrast, truth_id, mm = NULL, centre_species = "human", alpha = 0.05) {
    cl <- scFeatureClassify(d, tr)
    r <- cl$row
    scored <- cl$role %in% c("positive", "null", "other") & !is.na(cl$species)
    cls <- ifelse(scored, cl$species, "not_scored")
    lfc <- d$log2fc[r]
    ex <- if ("mean_expr" %in% names(d)) d$mean_expr[r] else rep(NA_real_, length(r))
    with_meta <- function(x) {
        k <- nrow(x)
        rp <- function(v) rep(as.character(v), length.out = k)
        cbind(data.frame(run = rp(meta$run), set = rp(meta$set), unit = rp(meta$unit), route = rp(meta$route), option = rp(meta$option),
                         variant = rp(meta$variant), design = rp(meta$design), assay = rp(assay), contrast = rp(contrast), truth_id = rp(truth_id),
                         stringsAsFactors = FALSE), x)
    }
    f <- is.finite(lfc)
    bins <- scCountRows(data.frame(class = cls[f], lfc_lo = scBinLo(lfc[f], SC_AGG_LFC), stringsAsFactors = FALSE))
    g <- f & is.finite(ex)
    grid <- scCountRows(data.frame(class = cls[g], expr_lo = scBinLo(ex[g], SC_AGG_EXPR), lfc_lo = scBinLo(lfc[g], SC_AGG_GRID_LFC), stringsAsFactors = FALSE))
    e <- scored & cl$species %in% centre_species & is.finite(cl$theta) & f
    offset <- if (any(e)) stats::median(lfc[e] - cl$theta[e]) else NA_real_
    classes <- sort(unique(cls))
    status <- if (is.null(mm)) scNC("no moderated table of the cell") else if (!scIsOk(mm$status)) mm$status else if (is.na(offset)) scNC(sprintf("no %s feature tested", centre_species)) else "computed"
    cen <- data.frame(class = classes, n_tested = vapply(classes, function(k) sum(cls == k), 1L, USE.NAMES = FALSE), n_in_family = NA_integer_, n_called_centred = NA_integer_,
                      n_up = NA_integer_, n_down = NA_integer_, offset = offset, alpha = alpha, status = status, label = SC_AGG_LABEL, stringsAsFactors = FALSE)
    if (identical(status, "computed")) {
        se <- mm$se[r]; df <- mm$df[r]
        use <- f & is.finite(se) & se > 0 & is.finite(df)
        padj <- rep(NA_real_, length(r))
        padj[use] <- stats::p.adjust(2 * stats::pt(-abs((lfc[use] - offset) / se[use]), df[use]), method = "BH")
        called <- use & padj < alpha
        cen$n_in_family <- vapply(classes, function(k) sum(use & cls == k), 1L, USE.NAMES = FALSE)
        cen$n_called_centred <- vapply(classes, function(k) sum(called & cls == k), 1L, USE.NAMES = FALSE)
        cen$n_up <- vapply(classes, function(k) sum(called & cls == k & lfc > offset), 1L, USE.NAMES = FALSE)
        cen$n_down <- vapply(classes, function(k) sum(called & cls == k & lfc < offset), 1L, USE.NAMES = FALSE)
    }
    list(bins = with_meta(bins), grid = with_meta(grid), centred = with_meta(cen), set = as.character(meta$set), route = as.character(meta$route))
}

# ---- schema check ----------------------------------------------------------------------------------------------

SC_SCHEMA <- list(
    da = c(feature_id = "chr", assay = "chr", contrast = "chr", log2fc = "num", p = "num", s_own = "num",
           call_statistic = "chr", called_own = "lgl", mean_expression = "num"),
    features = c(feature_id = "chr", assay = "chr", in_matrix_pre_ruv = "lgl", in_matrix = "lgl", tested = "lgl"),
    ruv = c(assay = "chr", design = "chr", k = "int", controls_n = "int", controls_share = "num",
            features_tested = "int", fallback = "chr", sample = "chr", factor = "chr", w = "num"),
    itsd = c(assay = "chr", applied = "lgl", standards_n = "int"),
    da_counts = c(run = "chr", assay = "chr", contrast = "chr", tested = "int", significant = "int", up = "int",
                  down = "int", k = "chr"))
SC_MATRIX_LEAD <- list(matrix_pre_ruv = c("feature_id", "assay"), matrix = c("feature_id", "assay"),
                       matrix_display = c("feature_id", "assay", "label"))
SC_TRUTH_CORE <- c(key = "chr", class = "chr", expected = "num", truth_status = "chr", reason = "chr")
SC_DESIGN_CORE <- c(sample = "chr", group = "chr")
SC_RECORD_KEYS <- c(run = "chr", set = "chr", unit = "any", option = "chr", route = "chr", induced = "any",
                    variant = "any", design = "any", refusal_step = "any", refusal_class = "any", seed = "num",
                    outcome = "chr", exit = "chr", reason = "any", steps = "any", hook = "any", ruv_record = "any",
                    warning_classes = "any", pre_ruv = "any", matrix_pre_ruv_sha256 = "any", samples_retained = "any",
                    tables = "any", ruv = "any", treat_ledger = "any", controls_check = "any", controls_sha256 = "any",
                    seconds = "num")

#' How many cells of a character vector do not parse as the declared type ("NA" and "" are missing, allowed)
scBadCount <- function(v, type) {
    v <- v[!(v %in% c("NA", ""))]
    switch(type,
        chr = 0L,
        num = sum(is.na(suppressWarnings(as.numeric(v)))),
        int = {
            x <- suppressWarnings(as.numeric(v))
            sum(is.na(x) | x != round(x))
        },
        lgl = sum(!(v %in% c("TRUE", "FALSE", "T", "F", "true", "false"))),
        stop("unknown type"))
}

scCheckRow <- function(scope, run, file, column, expected, status, n_rows = NA_integer_, n_bad = NA_integer_) {
    data.frame(scope = scope, run = run, file = file, column = column, expected = expected, status = status,
               n_rows = n_rows, n_bad = n_bad, stringsAsFactors = FALSE)
}

#' Check one table: the columns (and their order) and the types of their cells; no value goes to the output.
#' `kind` is a SC_SCHEMA entry name, "matrix:<name>", "truth" or "design".
scCheckTable <- function(path, kind, scope, run, extra_ok = FALSE) {
    file <- basename(path)
    if (!file.exists(path)) return(scCheckRow(scope, run, file, "", "file", "absent"))
    x <- tryCatch(utils::read.delim(path, colClasses = "character", na.strings = character(), quote = "",
                                    comment.char = "", check.names = FALSE, stringsAsFactors = FALSE),
                  error = function(e) NULL)
    if (is.null(x)) return(scCheckRow(scope, run, file, "", "readable table", "fail"))
    rows <- nrow(x)
    if (startsWith(kind, "matrix:")) {
        lead <- SC_MATRIX_LEAD[[sub("^matrix:", "", kind)]]
        spec <- c(stats::setNames(rep("chr", length(lead)), lead))
        res <- lapply(seq_along(lead), function(i) {
            ok <- length(names(x)) >= i && identical(names(x)[[i]], lead[[i]])
            scCheckRow(scope, run, file, lead[[i]], "chr", if (ok) "ok" else "fail", rows, 0L)
        })
        samples <- setdiff(names(x), lead)
        res[[length(res) + 1L]] <- scCheckRow(scope, run, file, "<samples>", "at least one sample column, unique names",
                                              if (length(samples) >= 1L && !anyDuplicated(samples)) "ok" else "fail", rows, 0L)
        nb <- vapply(samples, function(s) scBadCount(x[[s]], "num"), integer(1))
        res[[length(res) + 1L]] <- scCheckRow(scope, run, file, "<samples>", "num",
                                              if (all(nb == 0L)) "ok" else "fail", rows, sum(nb))
        return(do.call(rbind, res))
    }
    spec <- switch(kind, truth = SC_TRUTH_CORE, design = SC_DESIGN_CORE, SC_SCHEMA[[kind]])
    extra_ok <- extra_ok || kind %in% c("truth", "design")
    res <- lapply(seq_along(spec), function(i) {
        nm <- names(spec)[[i]]
        if (!nm %in% names(x)) return(scCheckRow(scope, run, file, nm, spec[[i]], "fail: column missing", rows))
        bad <- scBadCount(x[[nm]], spec[[i]])
        scCheckRow(scope, run, file, nm, spec[[i]], if (bad == 0L) "ok" else "fail: type", rows, bad)
    })
    if (!extra_ok) {
        res[[length(res) + 1L]] <- scCheckRow(scope, run, file, "<order>", "the declared column order",
                                              if (identical(names(x), names(spec))) "ok" else "fail: order", rows)
    }
    unexpected <- setdiff(names(x), names(spec))
    if (length(unexpected) && !extra_ok) {
        res[[length(res) + 1L]] <- scCheckRow(scope, run, file, paste(unexpected, collapse = ","), "no further column",
                                              "fail: unexpected column", rows)
    }
    do.call(rbind, res)
}

#' Check a record.json: the declared keys and their JSON kinds; and, from its `tables` list, the header of every
#' table the cell wrote (so a record alone checks the columns when the private tables are absent)
scCheckRecord <- function(rec_dir, run) {
    path <- file.path(rec_dir, "record.json")
    if (!file.exists(path)) return(scCheckRow("record", run, "record.json", "", "file", "absent"))
    r <- tryCatch(jsonlite::fromJSON(path, simplifyVector = FALSE), error = function(e) NULL)
    if (is.null(r)) return(scCheckRow("record", run, "record.json", "", "valid JSON", "fail"))
    res <- lapply(names(SC_RECORD_KEYS), function(k) {
        has <- k %in% names(r)
        v <- r[[k]]
        kind_ok <- switch(SC_RECORD_KEYS[[k]],
            chr = is.character(v) && length(v) == 1L,
            num = is.numeric(v) && length(v) == 1L,
            any = TRUE)
        scCheckRow("record", run, "record.json", k, SC_RECORD_KEYS[[k]],
                   if (has && kind_ok) "ok" else if (has) "fail: type" else "fail: key missing")
    })
    out <- do.call(rbind, res)
    if (identical(r$outcome, "completed")) {
        tabs <- r$tables
        names_t <- vapply(tabs, function(t) as.character(t$table %||% ""), character(1))
        need <- c("da.tsv", "matrix_pre_ruv.tsv", "matrix.tsv", "features.tsv")
        out <- rbind(out, do.call(rbind, lapply(need, function(n) {
            scCheckRow("record", run, "record.json", paste0("tables:", n), "listed for a completed cell",
                       if (n %in% names_t) "ok" else "fail: table not listed")
        })))
        for (t in tabs) {
            nm <- sub("[.]tsv$", "", as.character(t$table %||% ""))
            cols <- strsplit(as.character(t$columns %||% ""), ",", fixed = TRUE)[[1L]]
            spec <- if (nm %in% names(SC_SCHEMA)) names(SC_SCHEMA[[nm]]) else if (nm %in% names(SC_MATRIX_LEAD)) SC_MATRIX_LEAD[[nm]]
            if (is.null(spec)) next
            ok <- identical(cols[seq_along(spec)], spec) && (nm %in% names(SC_MATRIX_LEAD) || identical(cols, spec))
            out <- rbind(out, scCheckRow("record", run, "record.json", paste0("tables:", nm, " columns"),
                                         paste(spec, collapse = ","), if (ok) "ok" else "fail: columns", as.integer(t$rows %||% NA)))
        }
    }
    out
}

#' The schema check of a run's outputs: every `record.json` under `records_dir` (one folder per run), the private
#' tables under `cells_dir/<run>/` where they exist, `da-counts.tsv`, and optionally the truth tables and design
#' sheets (paths). Returns the check rows; the numbers of the data are never read into them.
scSchemaCheck <- function(records_dir, cells_dir = NULL, truth_files = character(), design_files = character()) {
    recs <- list.files(records_dir, pattern = "^record[.]json$", recursive = TRUE, full.names = TRUE)
    res <- list()
    for (p in recs) {
        rd <- dirname(p)
        run <- basename(rd)
        res[[length(res) + 1L]] <- scCheckRecord(rd, run)
        dc <- file.path(rd, "da-counts.tsv")
        if (file.exists(dc)) res[[length(res) + 1L]] <- scCheckTable(dc, "da_counts", "records", run)
        if (!is.null(cells_dir) && dir.exists(file.path(cells_dir, run))) {
            cd <- file.path(cells_dir, run)
            for (nm in names(SC_MATRIX_LEAD)) {
                f <- file.path(cd, paste0(nm, ".tsv"))
                if (file.exists(f)) res[[length(res) + 1L]] <- scCheckTable(f, paste0("matrix:", nm), "cell", run)
            }
            for (nm in c("da", "features", "ruv", "itsd")) {
                f <- file.path(cd, paste0(nm, ".tsv"))
                if (file.exists(f)) res[[length(res) + 1L]] <- scCheckTable(f, nm, "cell", run)
            }
        }
    }
    for (f in truth_files) res[[length(res) + 1L]] <- scCheckTable(f, "truth", "truth", basename(dirname(f)))
    for (f in design_files) res[[length(res) + 1L]] <- scCheckTable(f, "design", "design", basename(dirname(f)))
    if (!length(res)) {
        return(scCheckRow("records", "", "", "", "at least one record.json", "fail: none found"))
    }
    do.call(rbind, res)
}

# ---- KIT-448: the Figure 4 measures referenced to the unchanged class (VAL-1116, VAL-1126; tickets/kit/KIT-448-design.md, revision 2) -------------
# Built only under `K448_REF=1` (or plan$ref_measures), on the cells that carry the KIT-435 export flag. All results are aggregates (counts, medians,
# intervals, shares): no feature key and no per-feature value is written (VAL-47). The standard error and degrees of freedom of the application's own
# moderated fit are read from the cell's private `fit-stats.tsv`, written inside the cell session by the harness hook (k448CaptureFits); nothing is solved
# back from a p value (VAL-1125 (c)).
SC_REF_ALPHA <- 0.05
SC_REF_TARGETS <- c(0.98, 0.95)
SC_REF_PAPER_N <- c(ecoli = 1556, human = 3453)      # Cox et al. 2014, the class sizes of their precision-recall figure
SC_REF_GRID <- seq(0, 1, by = 0.01)
SC_REF_META <- c("run", "set", "unit", "route", "option", "variant", "design", "assay", "contrast", "truth_id")

#' Distribution-free 95 % interval of a median from order statistics (R2.2): l = qbinom(0.025, n, 1/2), u = n + 1 - l, achieved coverage
#' 1 - 2 P(Bin(n, 1/2) <= l - 1). No bootstrap and no seed. n below 6 has no 95 % interval ("not computed").
scRefInterval <- function(x) {
    x <- sort(x[is.finite(x)])
    n <- length(x)
    if (n == 0L) return(list(n = 0L, median = NA_real_, mean = NA_real_, lo = NA_real_, hi = NA_real_, coverage = NA_real_, status = scNC("no feature")))
    l <- as.integer(stats::qbinom(0.025, n, 0.5))
    base <- list(n = n, median = stats::median(x), mean = mean(x))
    if (l < 1L) return(c(base, list(lo = NA_real_, hi = NA_real_, coverage = NA_real_, status = scNC("too few features for a 95 % interval"))))
    u <- n + 1L - l
    c(base, list(lo = x[[l]], hi = x[[u]], coverage = 1 - 2 * stats::pbinom(l - 1L, n, 0.5), status = "computed"))
}

#' Directional ROC-AUC of a changed class against the unchanged class (M4): the score of both classes is sign(theta_G) x log2 ratio; the area is the
#' Mann-Whitney probability that a changed feature scores above an unchanged one, ties counted half. Unchanged by a common shift.
scRefAuc <- function(s_g, s_u) {
    s_g <- s_g[is.finite(s_g)]; s_u <- s_u[is.finite(s_u)]
    ng <- length(s_g); nu <- length(s_u)
    if (ng == 0L || nu == 0L) return(NA_real_)
    r <- rank(c(s_g, s_u))
    (sum(r[seq_len(ng)]) - ng * (ng + 1) / 2) / (ng * nu)
}

#' Benjamini-Hochberg over the rows with `use`; NA elsewhere
scRefBh <- function(p, use) {
    out <- rep(NA_real_, length(p))
    out[use] <- stats::p.adjust(p[use], method = "BH")
    out
}

#' The unchanged class U, the changed groups G and the label of each G feature, from `scFeatureClassify` rows. U: truth role "null" (a scored truth row whose
#' expected ratio is 0); G: role "positive" with a finite non-zero expected ratio. Label of G: the species (p15, Cox, IonStar), the expected ratio (SEQC) or
#' the truth class (TMT).
scRefClasses <- function(cl, set) {
    th <- cl$theta
    u <- cl$role %in% "null" & cl$truth_status %in% "scored"
    g <- cl$role %in% "positive" & cl$truth_status %in% "scored" & is.finite(th) & th != 0
    lab <- if (set %in% c("p15", "cox", "ion1")) as.character(cl$species) else if (set %in% "seqc") format(round(th, 3), trim = TRUE) else as.character(cl$truth_class)
    lab[!g] <- NA_character_
    ulab <- if (set %in% c("p15", "cox", "ion1")) as.character(cl$species) else rep("unchanged", length(u))
    ulab[!u] <- NA_character_
    list(u = u, g = g, g_label = lab, u_label = ulab)
}

#' The centres of the unchanged class for one cell and contrast (D1, D2, D4). `b` is the log2 ratio of the classified rows (truth orientation), `u` and `g`
#' as from scRefClasses, `species` the truth species of the rows. Rules: class_median (the primary), and for p15 ecoli_median and human_median
#' (the pre-registered frame and the human centre); for SEQC all_ercc_median (the unweighted median of b - theta over every scored control, a sensitivity row).
scRefCentres <- function(b, theta, u, g, species, set) {
    rule <- function(name, v) c(list(rule = name), scRefInterval(v))
    out <- list(rule("class_median", b[u & is.finite(b)]))
    if (set %in% "p15") {
        out[[length(out) + 1L]] <- rule("ecoli_median", b[u & species %in% "ecoli" & is.finite(b)])
        out[[length(out) + 1L]] <- rule("human_median", b[u & species %in% "human" & is.finite(b)])
    }
    if (set %in% "seqc") {
        any_c <- (u | g) & is.finite(b) & is.finite(theta)
        out[[length(out) + 1L]] <- rule("all_ercc_median", (b - theta)[any_c])
    }
    out
}

#' M1 to M4 rows of one cell, contrast and truth id: per centre rule one "unchanged" row (n, centre, mean, interval, coverage, M2 about the centre and
#' about 0) and one row per changed group (class median, expected ratio, M3 error and recovered share relative to the unchanged class and as tested, M4).
scRefMeasureRows <- function(b, theta, cls, species, set, meta) {
    u <- cls$u; g <- cls$g
    centres <- scRefCentres(b, theta, u, g, species, set)
    groups <- sort(unique(stats::na.omit(cls$g_label[g])))
    rows <- list()
    for (ce in centres) {
        cval <- ce$median
        bu <- b[u & is.finite(b)]
        rows[[length(rows) + 1L]] <- data.frame(rule = ce$rule, class_kind = "unchanged", class = "all", n = ce$n, centre = cval, mean = ce$mean,
            int_lo = ce$lo, int_hi = ce$hi, coverage = ce$coverage, m2_about_centre = if (length(bu) && is.finite(cval)) stats::median(abs(bu - cval)) else NA_real_,
            m2_about_zero = if (length(bu)) stats::median(abs(bu)) else NA_real_, class_median = NA_real_, expected = NA_real_, m3_err_ref = NA_real_,
            m3_share_ref = NA_real_, m3_err_zero = NA_real_, m3_share_zero = NA_real_, m4_auc = NA_real_, n_unchanged = length(bu), status = ce$status,
            stringsAsFactors = FALSE)
        for (gl in groups) {
            sel <- g & cls$g_label %in% gl & is.finite(b)
            if (!any(sel)) next
            tg <- stats::median(theta[sel]); mg <- stats::median(b[sel])
            rows[[length(rows) + 1L]] <- data.frame(rule = ce$rule, class_kind = "changed", class = gl, n = sum(sel), centre = cval, mean = NA_real_,
                int_lo = NA_real_, int_hi = NA_real_, coverage = NA_real_, m2_about_centre = NA_real_, m2_about_zero = NA_real_, class_median = mg, expected = tg,
                m3_err_ref = if (is.finite(cval)) mg - cval - tg else NA_real_, m3_share_ref = if (is.finite(cval)) (mg - cval) / tg else NA_real_,
                m3_err_zero = mg - tg, m3_share_zero = mg / tg, m4_auc = scRefAuc(sign(tg) * b[sel], sign(tg) * b[u & is.finite(b)]), n_unchanged = length(bu),
                status = ce$status, stringsAsFactors = FALSE)
        }
    }
    out <- do.call(rbind, rows)
    cbind(meta[rep(1L, nrow(out)), , drop = FALSE], out, row.names = NULL)
}

#' The standard error and degrees of freedom of the application's own fit for one cell: `fit-stats.tsv` of the private cell folder, written inside the cell
#' session (k448CaptureFits). Returns the table `scMatchModerated` reads (`feature_id, coef, estimate, se, t, df_total`, feature ids as in `da.tsv`) and a status:
#' "absent" (no file: an instrument failure of M5 to M7, VAL-1125 (c)), "no_df" (the capture ran and holds no degrees of freedom: the valid result "not computed"),
#' or "ok". The ids of the file are the application's; `da-app.tsv` and `da.tsv` are the same table row for row (the key remap), as in scRefitModerated.
scReadFitStats <- function(cell_dir) {
    f <- file.path(cell_dir, "fit-stats.tsv")
    cap_f <- file.path(cell_dir, "fit-capture.tsv")
    cap <- if (file.exists(cap_f)) tryCatch(scReadTsv(cap_f, id_cols = c("run", "status", "note", "expected_source", "source_read", "da_model", "expected_model")), error = function(e) NULL)
    cst <- if (!is.null(cap) && nrow(cap) && "status" %in% names(cap)) as.character(cap$status[[1L]]) else NA_character_
    # the capture's own account (k448CaptureFits): the lifecycle switch is labelled; a wrong source or model, no fit or a failed capture is an instrument failure (K448D-16)
    if (identical(cst, "test_switch_absent")) return(list(status = "switch"))
    if (!is.na(cst) && !cst %in% c("ok", "no_df", "test_switch_no_df")) return(list(status = "absent", note = cst))
    if (!file.exists(f)) return(list(status = "absent"))
    fs <- tryCatch(scReadTsv(f, id_cols = c("feature_id", "assay", "contrast", "coef", "source", "status")), error = function(e) NULL)
    if (is.null(fs) || !nrow(fs) || !all(c("feature_id", "coef", "est", "se", "df") %in% names(fs))) return(list(status = "absent"))
    if (!any(is.finite(fs$se) & is.finite(fs$df))) return(list(status = "no_df", n_rows = nrow(fs)))
    ids <- as.character(fs$feature_id)
    assay <- if ("assay" %in% names(fs)) as.character(fs$assay) else rep("all", nrow(fs))
    app_f <- file.path(cell_dir, "da-app.tsv")
    if (file.exists(app_f)) {
        a <- scReadTsv(app_f)
        b <- scReadTsv(file.path(cell_dir, "da.tsv"))
        if (nrow(a) != nrow(b)) return(list(status = "absent"))
        from <- paste(if ("assay" %in% names(a)) a$assay else "all", a$feature_id, sep = "\r")
        keep <- !duplicated(from)
        ids <- as.character(b$feature_id)[keep][match(paste(assay, ids, sep = "\r"), from[keep])]
    }
    ok <- !is.na(ids) & is.finite(fs$se) & fs$se > 0 & is.finite(fs$df)
    mod <- data.frame(feature_id = ids[ok], coef = as.character(fs$coef[ok]), estimate = fs$est[ok], se = fs$se[ok],
                      t = fs$est[ok] / fs$se[ok], df_total = fs$df[ok], t_fit = if ("t_fit" %in% names(fs)) fs$t_fit[ok] else NA_real_, stringsAsFactors = FALSE)
    src <- if ("source" %in% names(fs)) paste(sort(unique(as.character(fs$source))), collapse = ",") else ""
    list(status = "ok", mod = mod, source = src, n_rows = nrow(fs), note = if (!is.null(cap) && "da_model" %in% names(cap)) as.character(cap$da_model[[1L]]) else "")
}

#' F2 and its second reading for one cell and contrast: the source reproduces the application's raw p (1e-6 relative) and log2 ratio (1e-8), by
#' `scMatchModerated`; and the fit's own t equals estimate / se (1e-8 relative) on the matched coefficient. Returns the match and the readings.
scRefMatchFit <- function(d, fs) {
    if (is.null(fs) || !identical(fs$status, "ok")) {
        why <- if (identical(fs$status, "no_df")) "the captured fit holds no degrees of freedom" else if (identical(fs$status, "switch")) "lifecycle switch: the capture was withheld on purpose"
               else paste0("no captured fit (instrument failure: the capture file is absent, unreadable or from an undeclared source or model", if (nzchar(fs$note %||% "")) paste0(": ", fs$note) else "", ")")
        return(list(match = list(status = scNC(why), se = rep(NA_real_, nrow(d)), df = rep(NA_real_, nrow(d)), max_rel_dev = NA_real_, coef = NA_character_),
                    class = switch(fs$status, no_df = "no_df", switch = "switch", "capture_absent"), t_dev = NA_real_, lfc_dev = NA_real_, source = ""))
    }
    mm <- scMatchModerated(d, fs$mod, why = "no captured fit")
    t_dev <- NA_real_; lfc_dev <- NA_real_
    if (identical(mm$status, "computed")) {
        mc <- fs$mod[fs$mod$coef == mm$coef & fs$mod$feature_id %in% d$feature_id, , drop = FALSE]
        ok <- is.finite(mc$t_fit) & is.finite(mc$t) & mc$t != 0
        t_dev <- if (any(ok)) max(abs(mc$t_fit[ok] - mc$t[ok]) / abs(mc$t[ok])) else NA_real_
        m <- match(d$feature_id, mc$feature_id)
        okd <- is.finite(d$p) & !is.na(m)
        lfc_dev <- if (any(okd)) max(abs(mc$estimate[m[okd]] - d$log2fc[okd])) else NA_real_
    }
    list(match = mm, class = if (identical(mm$status, "computed")) "computed" else "f2_failed", t_dev = t_dev, lfc_dev = lfc_dev, source = fs$source)
}

#' The called features of one reference point (M5): t = (b - point) / se, p = 2 pt(-|t|, df), Benjamini-Hochberg over every tested feature with a standard
#' error and degrees of freedom (the application's own family), called when the adjusted p is below `alpha`.
scRefCall <- function(b, se, df, point, alpha = SC_REF_ALPHA) {
    use <- is.finite(b) & is.finite(se) & se > 0 & is.finite(df)
    p <- rep(NA_real_, length(b))
    p[use] <- 2 * stats::pt(-abs((b[use] - point) / se[use]), df[use])
    padj <- scRefBh(p, use)
    list(use = use, p = p, padj = padj, called = use & padj < alpha)
}

#' M5 rows of one cell and contrast: for each reference point (zero; the class median; its interval ends; the p15 species centres), per class of the
#' tested features: tested, in the family, called, above and below the point, called in the expected direction and in the wrong one; and the scorer's own
#' false discovery proportion and recall (a wrong-sign call on a changed feature is false). Also the F3 identity at zero and the family size (F7).
scRefCallRows <- function(b, theta, cl, cls, set, meta, fitres, centres, app_adj, app_called, n_tested, diag = NULL) {
    mm <- fitres$match
    base <- function(point, rule, value, kind, cname, ...) {
        data.frame(point = point, rule = rule, point_value = value, class_kind = kind, class = cname, n_tested = NA_integer_, n_in_family = NA_integer_, n_called = NA_integer_,
                   n_above = NA_integer_, n_below = NA_integer_, n_called_expected = NA_integer_, n_called_wrong = NA_integer_, n_false = NA_integer_, n_calls = NA_integer_,
                   fdp = NA_real_, recall = NA_real_, status = mm$status, source = fitres$source %||% "", f2_max_rel_p = mm$max_rel_dev %||% NA_real_,
                   f2_lfc_dev = fitres$lfc_dev, f2_t_dev = fitres$t_dev, f3_max_rel = NA_real_, f3_call_diff = NA_integer_, f7_tested = as.integer(n_tested),
                   f3_both = NA_integer_, f3_app_only = NA_integer_, f3_mine_only = NA_integer_, f3_neither = NA_integer_, f3_key_diff = NA_integer_, f3_app_calls = NA_integer_,
                   f3_dis_app_adj_le05 = NA_integer_, f3_dis_app_adj_le01 = NA_integer_, f3_dis_lfc_ge025 = NA_integer_, f3_dis_lfc_ge05 = NA_integer_, f3_dis_lfc_ge1 = NA_integer_, f3_dup_keys = NA_integer_,
                   stringsAsFactors = FALSE)
    }
    pts <- list(list(point = "zero", rule = "zero", value = 0))
    for (ce in centres) {
        if (identical(ce$rule, "all_ercc_median")) next
        pts[[length(pts) + 1L]] <- list(point = "c", rule = ce$rule, value = ce$median)
        if (identical(ce$rule, "class_median") && identical(ce$status, "computed")) {
            pts[[length(pts) + 1L]] <- list(point = "c_lo", rule = ce$rule, value = ce$lo)
            pts[[length(pts) + 1L]] <- list(point = "c_hi", rule = ce$rule, value = ce$hi)
        }
    }
    if (!identical(mm$status, "computed")) {      # one row per point: nothing is computed (no fallback, no approximation)
        return(do.call(rbind, lapply(pts, function(pt) cbind(meta[1L, , drop = FALSE], base(pt$point, pt$rule, pt$value, "all", "all"), row.names = NULL))))
    }
    se <- mm$se[cl$row]; df <- mm$df[cl$row]      # the matched standard error runs over the application's table rows; b is over the tested rows (finite p), as everywhere else (K448 L2 diagnosis: a cell with rows of NA p)
    rows <- list()
    sp <- as.character(cl$species)
    for (pt in pts) {
        if (!is.finite(pt$value)) next
        ca <- scRefCall(b, se, df, pt$value)
        in_fam <- sum(ca$use)
        sg <- ifelse(is.finite(theta) & theta != 0, sign(theta), NA_real_)
        ac <- app_called %in% TRUE
        # KIT-448 F3 diagnosis (counts only): the cross-tab of the application's call and the recomputed call over a selection
        f3_tab <- function(r, sel) {
            r$f3_both <- sum(sel & ca$called & ac); r$f3_app_only <- sum(sel & !ca$called & ac)
            r$f3_mine_only <- sum(sel & ca$called & !ac); r$f3_neither <- sum(sel & !ca$called & !ac)
            r
        }
        one <- function(sel, kind, cname) {
            r <- base(pt$point, pt$rule, pt$value, kind, cname)
            r$n_tested <- sum(sel); r$n_in_family <- sum(sel & ca$use); r$n_called <- sum(sel & ca$called)
            r$n_above <- sum(sel & ca$called & b > pt$value); r$n_below <- sum(sel & ca$called & b < pt$value)
            if (identical(pt$point, "zero")) r <- f3_tab(r, sel)
            if (identical(kind, "changed")) {
                dirn <- sign(b - pt$value) == sg
                r$n_called_expected <- sum(sel & ca$called & dirn); r$n_called_wrong <- sum(sel & ca$called & !dirn)
            }
            r
        }
        for (ul in sort(unique(stats::na.omit(cls$u_label[cls$u])))) rows[[length(rows) + 1L]] <- one(cls$u & cls$u_label %in% ul, "unchanged", ul)
        for (gl in sort(unique(stats::na.omit(cls$g_label[cls$g])))) rows[[length(rows) + 1L]] <- one(cls$g & cls$g_label %in% gl, "changed", gl)
        scored <- cls$u | cls$g
        rows[[length(rows) + 1L]] <- one(!scored, "not_scored", "not_scored")
        # the scorer's own measures over the scored features (scTruthAccuracy): calls on scored features, null calls plus wrong-sign calls on changed ones
        called <- ca$called & is.finite(b)
        wrong <- cls$g & called & sign(b - pt$value) != sg
        n_calls <- sum(called & scored); n_false <- sum(called & cls$u) + sum(wrong)
        allr <- base(pt$point, pt$rule, pt$value, "all", "all")
        allr$n_tested <- length(b); allr$n_in_family <- in_fam; allr$n_called <- sum(ca$called)
        allr$n_calls <- n_calls; allr$n_false <- n_false; allr$fdp <- if (n_calls == 0L) 0 else n_false / n_calls
        nchg <- sum(cls$g & is.finite(b))
        allr$recall <- if (nchg) sum(called & cls$g & !wrong) / nchg else NA_real_
        if (identical(pt$point, "zero")) {      # F3: at 0 the recomputed adjusted p and calls are the application's own
            both <- is.finite(ca$padj) & is.finite(app_adj)
            allr$f3_max_rel <- if (any(both)) max(abs(ca$padj[both] - app_adj[both]) / pmax(app_adj[both], 1e-300)) else NA_real_
            allr$f3_call_diff <- sum(ca$called != (app_called %in% TRUE))
            allr <- f3_tab(allr, rep(TRUE, length(b)))
            allr$f3_app_calls <- sum(ac)
            dis <- ca$called != ac
            aa <- if (!is.null(diag)) diag$app_adj else app_adj
            allr$f3_dis_app_adj_le05 <- sum(dis & is.finite(aa) & aa <= 0.05); allr$f3_dis_app_adj_le01 <- sum(dis & is.finite(aa) & aa <= 0.01)
            allr$f3_dis_lfc_ge025 <- sum(dis & abs(b) >= 0.25); allr$f3_dis_lfc_ge05 <- sum(dis & abs(b) >= 0.5); allr$f3_dis_lfc_ge1 <- sum(dis & abs(b) >= 1)
            if (!is.null(diag)) { allr$f3_key_diff <- diag$key_diff; allr$f3_dup_keys <- diag$dup_keys }
        }
        rows[[length(rows) + 1L]] <- allr
    }
    out <- do.call(rbind, rows)
    cbind(meta[rep(1L, nrow(out)), , drop = FALSE], out, row.names = NULL)
}

#' Recall and precision along a ranking (M6). `rows`: `p` (the ranking value, ascending), `tie` (absolute log2 ratio, descending), `key`, `changed`; `n_changed`
#' the changed features of the key set (misses included), `n_human` the unchanged features of the set, `paper` the class sizes. Returns one row per cut-off.
scRefPrCurve <- function(rows, n_changed, n_human, paper = SC_REF_PAPER_N) {
    o <- order(rows$p, -rows$tie, rows$key)
    r <- rows[o, , drop = FALSE]
    called <- seq_len(nrow(r)); tp <- cumsum(r$changed); fp <- called - tp
    rec <- if (n_changed > 0) tp / n_changed else rep(NA_real_, length(tp))
    fr <- if (n_human > 0) fp / n_human else rep(NA_real_, length(fp))
    data.frame(n_called = called, recall = rec, precision = tp / called,
               precision_paper = ifelse(rec * paper[["ecoli"]] + fr * paper[["human"]] > 0, rec * paper[["ecoli"]] / (rec * paper[["ecoli"]] + fr * paper[["human"]]), NA_real_))
}

#' The largest recall among the cut-offs whose precision is at least `target` (ties: the largest cut-off), as `scRecallAtPrecision`; "not reached" when none.
scRefPrAt <- function(cv, target, col = "precision") {
    ok <- which(cv[[col]] >= target)
    if (!length(ok)) return(list(status = "not reached", recall = NA_real_, n_called = NA_real_))
    i <- max(ok[cv$recall[ok] == max(cv$recall[ok])])
    list(status = "computed", recall = cv$recall[[i]], n_called = cv$n_called[[i]])
}

#' Precision at each grid recall: the highest precision among the cut-offs with at least that recall (NA where none)
scRefPrGrid <- function(cv, grid = SC_REF_GRID) {
    vapply(grid, function(g) { ok <- which(cv$recall >= g - 1e-12); if (length(ok)) max(cv$precision[ok]) else NA_real_ }, numeric(1))
}

#' M6 for Cox: the 2 x 2 (two-sided or signed; against 0 or against the human centre) on the key sets KS-rec (the scorer's own recall rows), KS-union (KS-rec plus
#' the paper's E. coli keys the application did not test, as misses) and KS-paper (the paper's key set; tested features outside it are not ranked). Anchor
#' (F9): cell A (two-sided, against 0) on KS-rec is the recorded `scRecallAtPrecision` value. `paper_keys`: data frame `key, species`, or NULL.
scRefPrRows <- function(d_truth, cl, b, se, df, theta, centre, meta, paper_keys = NULL, truth = NULL, paper_n = SC_REF_PAPER_N) {
    scored <- cl$role %in% c("null", "positive") & !is.na(cl$key_row)
    ok <- scored & is.finite(b) & is.finite(se) & se > 0 & is.finite(df)
    key <- cl$key_row
    chg <- cl$role %in% "positive" & is.finite(theta) & theta != 0
    dirn <- if (any(chg & ok)) sign(stats::median(theta[chg & ok])) else 1
    rank_p <- function(ref, signed) {
        t <- (b - ref) / se
        if (signed) stats::pt(-dirn * t, df) else 2 * stats::pt(-abs(t), df)
    }
    cells <- list(A = list(rank = "two_sided", ref = "zero", p = cl$p_app, tie = abs(b)),
                  B = list(rank = "signed", ref = "zero", p = rank_p(0, TRUE), tie = abs(b)),
                  C = list(rank = "two_sided", ref = "c", p = rank_p(centre, FALSE), tie = abs(b - centre)),
                  D = list(rank = "signed", ref = "c", p = rank_p(centre, TRUE), tie = abs(b - centre)))
    # the paper's key set is accepted only when KIT-161's group counts hold (within 2 % of the paper's): a build outside them is "not computed" (K448D-18)
    paper_e <- if (!is.null(paper_keys)) paper_keys$key[paper_keys$species %in% "ecoli"] else NULL
    paper_why <- if (is.null(paper_keys)) "paper key set not built (instrument failure: the build in the request gave no key set)" else {
        nh <- sum(paper_keys$species %in% "human"); ne <- length(paper_e)
        if (abs(nh - paper_n[["human"]]) <= 0.02 * paper_n[["human"]] && abs(ne - paper_n[["ecoli"]]) <= 0.02 * paper_n[["ecoli"]]) NULL
        else sprintf("paper key set not reproduced (%d human, %d E. coli against %d and %d)", nh, ne, as.integer(paper_n[["human"]]), as.integer(paper_n[["ecoli"]]))
    }
    sets <- list(`KS-rec` = list(sel = ok, n_changed = sum(ok & chg), n_human = sum(ok & !chg), paper_basis = TRUE))
    # KS-union (S6's union view): the scored truth keys of the changed class; one with no tested feature is a miss. From the truth file alone.
    tp <- if (!is.null(truth)) scTruthPrep(truth)$table else NULL
    miss <- if (!is.null(tp)) setdiff(tp$key[tp$role %in% "positive"], key[ok & chg]) else character()
    sets[["KS-union"]] <- list(sel = ok, n_changed = sum(ok & chg) + length(miss), n_human = sum(ok & !chg), paper_basis = TRUE)
    if (is.null(paper_why)) {
        inset <- ok & key %in% paper_keys$key
        sets[["KS-paper"]] <- list(sel = inset, n_changed = length(paper_e), n_human = sum(inset & !chg), paper_basis = FALSE)
    }
    rows <- list(); curves <- list()
    add_row <- function(ks, cn, cell, basis, tg, res, n_extra) {
        data.frame(key_set = ks, cell = cn, ranking = cell$rank, reference = cell$ref, size_basis = basis, target = tg, recall = res$recall, n_called = res$n_called,
                   status = res$status, n_changed = n_extra$n_changed, n_unchanged = n_extra$n_human, stringsAsFactors = FALSE)
    }
    for (ks in names(sets)) {
        s <- sets[[ks]]
        for (cn in names(cells)) {
            cell <- cells[[cn]]
            rr <- data.frame(p = cell$p[s$sel], tie = cell$tie[s$sel], key = key[s$sel], changed = chg[s$sel], stringsAsFactors = FALSE)
            cv <- scRefPrCurve(rr, s$n_changed, s$n_human)
            for (tg in SC_REF_TARGETS) {
                rows[[length(rows) + 1L]] <- add_row(ks, cn, cell, "observed", tg, scRefPrAt(cv, tg), s)
                if (s$paper_basis) rows[[length(rows) + 1L]] <- add_row(ks, cn, cell, "paper_sizes", tg, scRefPrAt(cv, tg, "precision_paper"), s)
            }
            curves[[length(curves) + 1L]] <- data.frame(key_set = ks, cell = cn, ranking = cell$rank, reference = cell$ref, recall_grid = SC_REF_GRID, precision = scRefPrGrid(cv),
                                                        stringsAsFactors = FALSE)
        }
    }
    if (!is.null(paper_why)) {
        rows[[length(rows) + 1L]] <- data.frame(key_set = "KS-paper", cell = "all", ranking = NA_character_, reference = NA_character_, size_basis = "observed", target = NA_real_,
                                                recall = NA_real_, n_called = NA_real_, status = scNC(paper_why), n_changed = NA_real_, n_unchanged = NA_real_, stringsAsFactors = FALSE)
    }
    pr <- do.call(rbind, rows)
    a <- pr$key_set == "KS-rec" & pr$cell == "A" & pr$size_basis == "observed"
    pr$anchor_expected <- ifelse(a, "not reached", NA_character_)
    pr$anchor_ok <- ifelse(a, pr$status == "not reached", NA)
    m <- function(x) cbind(meta[rep(1L, nrow(x)), , drop = FALSE], x, row.names = NULL)
    list(pr = m(pr), curve = m(do.call(rbind, curves)))
}

#' All referenced outputs of one cell, contrast and truth id. `d_truth` is the DA table in the truth contrast's orientation, `d_app` as the application wrote
#' it (the orientation of the standard error and degrees of freedom), `tr` the truth, `fs` the result of `scReadFitStats` (NULL where the route has no
#' referenced calls: SEQC, VAL-1126 D3). Aggregates only.
scRefCell <- function(d_truth, d_app, tr, meta, assay, contrast, truth_id, fs = NULL, paper_keys = NULL, paper_n = SC_REF_PAPER_N) {
    cl <- scFeatureClassify(d_truth, tr)
    r <- cl$row
    b <- d_truth$log2fc[r]
    cls <- scRefClasses(cl, as.character(meta$set))
    mrow <- cbind(as.data.frame(lapply(meta[c("run", "set", "unit", "route", "option", "variant", "design")], as.character), stringsAsFactors = FALSE),
                  assay = as.character(assay), contrast = as.character(contrast), truth_id = as.character(truth_id), stringsAsFactors = FALSE)
    measures <- scRefMeasureRows(b, cl$theta, cls, as.character(cl$species), as.character(meta$set), mrow)
    out <- list(measures = measures, calls = NULL, pr = NULL, curve = NULL)
    if (is.null(fs)) return(out)
    fitres <- scRefMatchFit(d_app, fs)
    centres <- scRefCentres(b, cl$theta, cls$u, cls$g, as.character(cl$species), as.character(meta$set))
    app_adj <- if ("adj_p" %in% names(d_truth)) d_truth$adj_p[r] else rep(NA_real_, length(r))
    diag <- NULL
    if (identical(fitres$match$status, "computed")) {      # KIT-448: the key-joined comparison. The recomputed call is made on the application's own table rows (the rows `scMatchModerated` aligned the standard
        # error to), then joined to the application's `called` on the feature key, not on row position; the count after the join stands beside the positional one
        ca_d <- scRefCall(d_app$log2fc, fitres$match$se, fitres$match$df, 0)
        kd <- as.character(d_app$key); kt <- as.character(d_truth$key)
        kk <- !is.na(kd) & !duplicated(kd) & !is.na(match(kd, kt)) & !duplicated(kt)[match(kd, kt)]
        j <- match(kd[kk], kt)
        diag <- list(app_adj = app_adj, dup_keys = sum(duplicated(kt[!is.na(kt)])),
                     key_diff = sum(ca_d$called[kk] != (d_truth$called[j] %in% TRUE)))
    }
    out$calls <- scRefCallRows(b, cl$theta, cl, cls, as.character(meta$set), mrow, fitres, centres, app_adj, d_truth$called[r], sum(is.finite(d_truth$p)), diag)
    mm <- fitres$match
    if (identical(as.character(meta$set), "cox") && identical(mm$status, "computed")) {
        cen <- centres[[1L]]$median
        cl$key_row <- as.character(d_truth$key[r]); cl$p_app <- d_truth$p[r]
        pr <- scRefPrRows(d_truth, cl, b, mm$se[r], mm$df[r], cl$theta, cen, mrow, paper_keys, truth = tr, paper_n = paper_n)
        out$pr <- pr$pr; out$curve <- pr$curve
    }
    out
}

#' The checks of one cell's referenced calls, one row per check (F2 to F4, F7, F9): value, expectation, pass. Cell-level, aggregates only.
scRefChecks <- function(calls, pr = NULL) {
    if (is.null(calls) || !nrow(calls)) return(NULL)
    key <- unique(calls[, c(SC_REF_META), drop = FALSE])
    rows <- list()
    for (i in seq_len(nrow(key))) {
        m <- calls$run == key$run[[i]] & calls$assay == key$assay[[i]] & calls$contrast == key$contrast[[i]] & calls$truth_id == key$truth_id[[i]]
        cc <- calls[m, , drop = FALSE]
        add <- function(check, value, expected, pass) rows[[length(rows) + 1L]] <<- cbind(key[i, , drop = FALSE], data.frame(check = check, value = value, expected = expected,
                                                                                                         pass = pass, stringsAsFactors = FALSE), row.names = NULL)
        st <- cc$status[[1L]]
        add("capture_status", NA_real_, "computed", identical(st, "computed"))
        if (!identical(st, "computed")) next
        add("F2_p_rel_dev", cc$f2_max_rel_p[[1L]], "< 1e-6", is.finite(cc$f2_max_rel_p[[1L]]) && cc$f2_max_rel_p[[1L]] < 1e-6)
        add("F2_lfc_dev", cc$f2_lfc_dev[[1L]], "< 1e-8", is.finite(cc$f2_lfc_dev[[1L]]) && cc$f2_lfc_dev[[1L]] < 1e-8)
        add("F2_t_dev", cc$f2_t_dev[[1L]], "< 1e-8 (or no t)", is.na(cc$f2_t_dev[[1L]]) || cc$f2_t_dev[[1L]] < 1e-8)
        if (identical(as.character(cc$set[[1L]]), "cox")) {      # F4: the Cox anchor of VAL-1013 at the human median
            h <- cc[cc$point == "c" & cc$rule == "class_median" & cc$class_kind == "unchanged" & cc$class == "human", , drop = FALSE]
            e <- cc[cc$point == "c" & cc$rule == "class_median" & cc$class_kind == "changed" & cc$class == "ecoli", , drop = FALSE]
            n <- cc[cc$point == "c" & cc$rule == "class_median" & cc$class_kind == "not_scored", , drop = FALSE]
            got <- c(if (nrow(h)) c(h$n_called, h$n_above, h$n_below, h$n_tested) else rep(NA, 4), if (nrow(e)) c(e$n_called, e$n_in_family) else rep(NA, 2),
                     if (nrow(n)) c(n$n_called, n$n_in_family) else rep(NA, 2))
            add("F4_cox_anchor", NA_real_, "human 282 (97 up, 185 down) of 2122; E. coli 1462 of 1541; not scored 215 of 1348",
                identical(as.integer(got), c(282L, 97L, 185L, 2122L, 1462L, 1541L, 215L, 1348L)))
        }
        z <- cc[cc$point == "zero" & cc$class_kind == "all", , drop = FALSE]
        if (nrow(z)) {
            add("F3_adj_p_rel", z$f3_max_rel[[1L]], "< 1e-9", is.finite(z$f3_max_rel[[1L]]) && z$f3_max_rel[[1L]] < 1e-9)
            add("F3_calls", z$f3_call_diff[[1L]], "0", identical(as.integer(z$f3_call_diff[[1L]]), 0L))
            add("F7_family", z$n_in_family[[1L]], as.character(z$f7_tested[[1L]]), identical(as.integer(z$n_in_family[[1L]]), as.integer(z$f7_tested[[1L]])))
        }
    }
    out <- do.call(rbind, rows)
    if (!is.null(pr) && nrow(pr)) {
        a <- pr[!is.na(pr$anchor_ok), , drop = FALSE]
        for (i in seq_len(nrow(a))) rows[[length(rows) + 1L]] <- cbind(a[i, SC_REF_META, drop = FALSE], data.frame(check = paste0("F9_anchor_", a$target[[i]]), value = NA_real_,
                                                                      expected = "not reached", pass = isTRUE(a$anchor_ok[[i]]), stringsAsFactors = FALSE), row.names = NULL)
        out <- do.call(rbind, rows)
    }
    out
}

#' M7: the pooled false discovery proportion over the contrasts of one cell, from the M5 rows (calls over the scored features, false = null calls plus
#' wrong-sign calls), per reference point and rule. TMT sets only (the publications' measure).
scRefPooled <- function(calls) {
    a <- calls[calls$class_kind == "all" & is.finite(calls$n_calls), , drop = FALSE]
    if (!nrow(a)) return(NULL)
    key <- paste(a$run, a$truth_id, a$assay, a$point, a$rule, sep = "\r")
    do.call(rbind, lapply(split(seq_len(nrow(a)), key), function(ix) {
        x <- a[ix, , drop = FALSE]
        cbind(x[1L, c("run", "set", "unit", "route", "option", "variant", "design", "assay", "truth_id", "point", "rule"), drop = FALSE], contrast = "pooled", n_contrasts = nrow(x),
              n_calls = sum(x$n_calls), n_false = sum(x$n_false), pooled_fdp = if (sum(x$n_calls)) sum(x$n_false) / sum(x$n_calls) else 0, row.names = NULL)
    }))
}

#' The paper key set of the Cox data (KS-paper, R2.3): `key, species` from the file named by the option `k448.paper_keys` (written by the request's first script),
#' or NULL where there is none. Keys are read in the job only; no output carries one.
scReadPaperKeys <- function() {
    f <- getOption("k448.paper_keys")
    if (is.null(f) || !nzchar(f) || !file.exists(f)) return(NULL)
    x <- tryCatch(scReadTsv(f, id_cols = c("key", "species")), error = function(e) NULL)
    if (is.null(x) || !all(c("key", "species") %in% names(x))) NULL else x
}

#' The files of the referenced measures (aggregates only; no feature key, no per-feature value): `ref-measures.tsv` (M1 to M4), `ref-calls.tsv` (M5, and the
#' pooled M7 rows of the TMT sets), `ref-pr-cox.tsv` and `ref-pr-cox-curve.tsv` (M6), `ref-checks.tsv` (F2 to F4, F7, F9) and `ref-errors.tsv`.
scWriteRefExport <- function(ref_all, out_dir) {
    pick <- function(nm) { x <- Filter(Negate(is.null), lapply(ref_all, `[[`, nm)); if (length(x)) do.call(rbind, x) }
    meas <- pick("measures"); calls <- pick("calls"); pr <- pick("pr"); curve <- pick("curve"); err <- pick("error")
    if (!is.null(meas)) scWriteTsv(meas, file.path(out_dir, "ref-measures.tsv"))
    if (!is.null(calls)) {
        scWriteTsv(calls, file.path(out_dir, "ref-calls.tsv"))
        tmt <- calls[calls$set %in% c("tmt", "tmt_tech"), , drop = FALSE]
        pooled <- if (nrow(tmt)) scRefPooled(tmt)
        if (!is.null(pooled)) scWriteTsv(pooled, file.path(out_dir, "ref-calls-pooled.tsv"))
    }
    if (!is.null(pr)) scWriteTsv(pr, file.path(out_dir, "ref-pr-cox.tsv"))
    if (!is.null(curve)) scWriteTsv(curve, file.path(out_dir, "ref-pr-cox-curve.tsv"))
    chk <- if (!is.null(calls)) scRefChecks(calls, pr)
    if (!is.null(chk)) scWriteTsv(chk, file.path(out_dir, "ref-checks.tsv"))
    if (!is.null(err)) scWriteTsv(err, file.path(out_dir, "ref-errors.tsv"))
    invisible(NULL)
}
