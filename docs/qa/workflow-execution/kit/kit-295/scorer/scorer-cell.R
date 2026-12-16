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
scNormaliseDa <- function(da, key_adapter = "identity", key_fn = NULL) {
    tk <- scTruthKeys(da$feature_id, da$assay, key_adapter, key_fn)
    out <- data.frame(key = tk$key, feature_id = as.character(da$feature_id), assay = da$assay, contrast = da$contrast,
                      log2fc = as.numeric(da$log2fc), p = as.numeric(da$p),
                      called = as.character(da$called_own) %in% c("TRUE", "T", "true"), stringsAsFactors = FALSE)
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

    pre <- scMatrix(scReadTsv(file.path(cell_dir, "matrix_pre_ruv.tsv")))
    mat <- scMatrix(scReadTsv(file.path(cell_dir, "matrix.tsv")))
    disp_path <- file.path(cell_dir, "matrix_display.tsv")
    disp <- if (file.exists(disp_path)) scMatrix(scReadTsv(disp_path))
    ruv_path <- file.path(cell_dir, "ruv.tsv")
    ruv <- if (file.exists(ruv_path)) scReadTsv(ruv_path, id_cols = c("assay", "sample", "factor"))
    da <- scNormaliseDa(scReadTsv(file.path(cell_dir, "da.tsv")), plan$key_adapter %||% "identity", key_fn)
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
            for (nm in c("n_tested", "n_scored", "n_positives_tested", "n_nulls_tested", "n_calls", "n_true_calls",
                         "n_true_calls_in_denominator", "n_true_calls_outside_denominator", "n_false_calls",
                         "n_wrong_sign_calls", "n_null_calls", "tpr_denominator", "calls_outside_reference",
                         "calls_on_excluded_reference", "n_positive_no_sign", "n_positive_direction_only",
                         "n_unmapped", "n_truth_not_scored")) {
                add(paste0("truth_", nm), sc_t[[nm]], assay = a, contrast = ct, detail = id)
            }
            # KIT-434 (VAL-1080): the raw-p rates among truth-null features (the all-feature null_rate_p05/p01 above stay as they are)
            tpn <- scTruthPrep(tr, c("changed", "reference"), c("null", "spike", "endogenous", "unannotated"))
            dn <- d_truth[is.finite(d_truth$p) & !is.na(d_truth$key), , drop = FALSE]
            dn <- dn[!duplicated(dn$key), , drop = FALSE]
            pn <- dn$p[tpn$table$role[match(dn$key, tpn$table$key)] %in% "null"]
            add("null_feature_rate_p05", scNullRate(pn, 0.05), assay = a, contrast = ct, detail = ts$id)
            add("null_feature_rate_p01", scNullRate(pn, 0.01), assay = a, contrast = ct, detail = ts$id)
            add("null_feature_n", length(pn), assay = a, contrast = ct, detail = ts$id)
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
    structure(do.call(rbind, acc), da = da, pca_scores = pca_rows)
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
