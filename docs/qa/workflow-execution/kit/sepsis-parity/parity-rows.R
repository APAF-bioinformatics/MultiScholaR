# Sepsis parity (post hoc, descriptive): builders of aggregate rows (the guard's columns) from matched tables held in memory.
# A matched table M has one row per matched feature: id (identifier, memory only), lo/po/ao (ours: log2 FC Sera - RPMI, raw p, BH
# recomputed), as (the app's own adjusted p, may be NA), lt/at/ord_t (theirs: log2 FC Sera - RPMI, adjusted p used for the call, ordering value).
# Needs parity-measures.R.

pp_new <- function() { acc <- new.env(); acc$rows <- list(); acc$suppressed <- 0L; acc }

#' One row. A row that summarises fewer than 3 features is not made (it is counted instead).
pp_add <- function(acc, omic, source, row_id, measure_id, n = NA, k = NA, estimate = NA, lo = NA, hi = NA, label = NA, group_id = NA, hash = NA) {
    if (!is.na(n) && n < PM$min_features) { acc$suppressed <- acc$suppressed + 1L; return(invisible(NULL)) }
    acc$rows[[length(acc$rows) + 1L]] <- data.frame(omic = omic, source = source, row_id = row_id, measure_id = measure_id,
        group_id = as.character(group_id), n = as.numeric(n), k = as.numeric(k), estimate = as.numeric(estimate), interval_low = as.numeric(lo),
        interval_high = as.numeric(hi), label = as.character(label), hash_value = as.character(hash), stringsAsFactors = FALSE)
    invisible(NULL)
}

pp_table <- function(acc) {
    if (acc$suppressed > 0L) {
        n <- acc$suppressed; acc$suppressed <- 0L
        pp_add(acc, "run", "public", "E", "suppressed_rows", estimate = n)
    }
    out <- do.call(rbind, acc$rows)
    rownames(out) <- NULL
    out
}

pp_design_rows <- function(acc, omic, source, design_code, look_code) {
    pp_add(acc, omic, source, "E", "design_label", label = design_code)
    pp_add(acc, omic, source, "E", "earlier_look", label = look_code)
}

pp_match_rows <- function(acc, omic, source, total_ours, total_theirs, mt) {
    matched <- length(mt$io)
    pp_add(acc, omic, source, "I-match", "match_exact_n", n = total_theirs, estimate = sum(mt$how != "second_key"))
    pp_add(acc, omic, source, "I-match", "match_second_n", n = total_theirs, estimate = sum(mt$how == "second_key"))
    pp_add(acc, omic, source, "I-match", "match_excluded_ours", n = total_ours, estimate = mt$excluded_ours)
    pp_add(acc, omic, source, "I-match", "match_excluded_theirs", n = total_theirs, estimate = mt$excluded_theirs)
    pp_add(acc, omic, source, "I-match", "match_share_theirs", n = total_theirs, k = matched, estimate = matched / total_theirs)
    pp_add(acc, omic, source, "I-match", "match_share_ours", n = total_ours, k = matched, estimate = matched / total_ours)
    share <- matched / total_theirs
    flag <- if (matched < 30L || share < 0.5) "no_band" else if (share < 0.9) "flagged" else "ok"
    pp_add(acc, omic, source, "I-match", "match_flag", label = flag)
    flag
}

pp_family_rows <- function(acc, omic, source, row_id, fam_o, fam_t) {
    pp_add(acc, omic, source, row_id, "family_ours", n = fam_o, estimate = fam_o)
    if (is.na(fam_t)) pp_add(acc, omic, source, row_id, "family_theirs", label = "not_known")
    else pp_add(acc, omic, source, row_id, "family_theirs", n = fam_t, estimate = fam_t)
}

#' Effect measures (the headline) and rank concordance. band_ok FALSE: numbers without a band (plan I-match).
pp_effect_rows <- function(acc, omic, source, M, band_ok = TRUE, scale = FALSE) {
    sp <- pm_spearman(M$lo, M$lt)
    pp_add(acc, omic, source, "E", "spearman_rho", n = sp[["n"]], estimate = sp[["rho"]], lo = sp[["lo"]], hi = sp[["hi"]],
        label = if (band_ok) pm_band(sp[["rho"]]) else NA_character_)
    fin <- is.finite(M$lo) & is.finite(M$lt)
    if (!scale) {   # a scale outcome of the orientation check drops the fold-change measures (shift, slope) and keeps the rank and sign measures
        sh <- pm_shift(M$lo, M$lt)
        pp_add(acc, omic, source, "E", "shift_median", n = sum(fin), estimate = sh[["median"]], lo = sh[["q1"]], hi = sh[["q3"]])
        pp_add(acc, omic, source, "E", "shift_mad_abs", n = sum(fin), estimate = sh[["mad_abs"]])
        pp_add(acc, omic, source, "E", "slope", n = sum(fin), estimate = pm_slope(M$lo, M$lt))
    }
    nz <- fin & M$lo != 0 & M$lt != 0
    same <- sum(sign(M$lo[nz]) == sign(M$lt[nz])); ex <- pm_exact(same, sum(nz))
    pp_add(acc, omic, source, "E", "sign_all_share", n = sum(nz), k = same, estimate = if (sum(nz)) same / sum(nz) else NA_real_, lo = ex[[1L]], hi = ex[[2L]])
    ct <- pm_cat(M$id, M$po, M$lo, M$ord_t, M$lt)   # ties: by |log2 FC|, then by the in-memory feature identifier (M$id)
    for (i in seq_len(nrow(ct))) {
        pp_add(acc, omic, source, "E", "cat_value", n = nrow(M), k = ct$k[[i]], estimate = ct$cat[[i]])
        pp_add(acc, omic, source, "E", "cat_chance", n = nrow(M), k = ct$k[[i]], estimate = ct$chance[[i]])
    }
    pp_add(acc, omic, source, "E", "tied_share_ours", n = nrow(M), estimate = pm_tied_share(M$po))
    pp_add(acc, omic, source, "E", "tied_share_theirs", n = nrow(M), estimate = pm_tied_share(M$ord_t))
    invisible(NULL)
}

#' One call row (cr$id, cr$fc): directions, 2 x 2 counts, same-direction recovery both ways with Wilson intervals and chance, Jaccard,
#' sign among features both sides call. Every count is "of matched features".
pp_call_rows <- function(acc, omic, source, M, cr) {
    N <- nrow(M)
    co <- pm_call(M$ao, M$lo, cr$fc); ct <- pm_call(M$at, M$lt, cr$fc)
    id <- cr$id
    pp_add(acc, omic, source, id, "calls_up_ours", n = N, estimate = sum(co & M$lo > 0, na.rm = TRUE))
    pp_add(acc, omic, source, id, "calls_down_ours", n = N, estimate = sum(co & M$lo < 0, na.rm = TRUE))
    pp_add(acc, omic, source, id, "calls_up_theirs", n = N, estimate = sum(ct & M$lt > 0, na.rm = TRUE))
    pp_add(acc, omic, source, id, "calls_down_theirs", n = N, estimate = sum(ct & M$lt < 0, na.rm = TRUE))
    ov <- pm_overlap(co, ct, M$lo, M$lt)
    pp_add(acc, omic, source, id, "cell_both_same", n = N, estimate = ov$same)
    pp_add(acc, omic, source, id, "cell_both_opposite", n = N, estimate = ov$opposite)
    pp_add(acc, omic, source, id, "cell_ours_only", n = N, estimate = ov$ours_only)
    pp_add(acc, omic, source, id, "cell_theirs_only", n = N, estimate = ov$theirs_only)
    pp_add(acc, omic, source, id, "cell_neither", n = N, estimate = ov$neither)
    # the two recovery rows are written together or not at all (both suppressed, counted, when either side has fewer than 3 features)
    if (ov$theirs >= PM$min_features && ov$ours >= PM$min_features) {
        w <- pm_wilson(ov$same, ov$theirs)
        pp_add(acc, omic, source, id, "recovery_theirs_by_ours", n = ov$theirs, k = ov$same, estimate = ov$same / ov$theirs, lo = w[[1L]], hi = w[[2L]])
        w <- pm_wilson(ov$same, ov$ours)
        pp_add(acc, omic, source, id, "recovery_ours_by_theirs", n = ov$ours, k = ov$same, estimate = ov$same / ov$ours, lo = w[[1L]], hi = w[[2L]])
    } else acc$suppressed <- acc$suppressed + 2L
    pp_add(acc, omic, source, id, "chance_theirs_by_ours", n = N, k = ov$ours, estimate = ov$ours / N)
    pp_add(acc, omic, source, id, "chance_ours_by_theirs", n = N, k = ov$theirs, estimate = ov$theirs / N)
    # Jaccard = the same-direction overlap over the union of the two call sets (stated by the label)
    pp_add(acc, omic, source, id, "jaccard", n = ov$union, k = ov$same, estimate = ov$same / ov$union, label = "same_direction_over_union")
    ex <- pm_exact(ov$same, ov$both)
    pp_add(acc, omic, source, id, "sign_both_share", n = ov$both, k = ov$same, estimate = ov$same / ov$both, lo = ex[[1L]], hi = ex[[2L]])
    if (any(!is.na(M$as))) pp_add(acc, omic, source, id, "app_adj_calls", n = N, estimate = sum(pm_call(M$as, M$lo, cr$fc)))
    invisible(NULL)
}

#' Everything for one source of one omic or view.
#' scale TRUE (orientation outcome "scale"): the (ii) rows (the fold-change rule), shift, slope are not written; a status row says so.
pp_source_rows <- function(acc, omic, source, M, call_rows, fam_o, fam_t, total_ours, total_theirs, mt, design_code, look_code, scale = FALSE) {
    flag <- pp_match_rows(acc, omic, source, total_ours, total_theirs, mt)
    pp_design_rows(acc, omic, source, design_code, look_code)
    if (scale) {
        pp_add(acc, omic, source, "E", "fc_dropped", label = "scale")
        call_rows <- Filter(function(cr) !isTRUE(cr$fc), call_rows)
    }
    pp_effect_rows(acc, omic, source, M, band_ok = !identical(flag, "no_band"), scale = scale)
    for (cr in call_rows) {
        pp_family_rows(acc, omic, source, cr$id, fam_o, fam_t)
        pp_call_rows(acc, omic, source, M, cr)
    }
    invisible(flag)
}

#' One side of a named group, from that side's whole table: member flags, log2 FC, raw p and the adjusted p used for the call.
pp_group_side <- function(member, lfc, p, padj) {
    q <- member & is.finite(lfc) & !is.na(p)
    list(in_group = sum(member), lfc = lfc[q], sig = pm_call(padj[q], lfc[q], TRUE))
}

#' Counts and the verdict word of one named group on both sides (plan 6.4). expected NA: directions only (group d).
#' A group with fewer than 3 quantified features on either side gives not_testable and no counts (and one g_reason row when a reason is given).
pp_group_rows <- function(acc, omic, source, row_id, gid, expected, o, t, reason = NULL) {
    testable <- length(o$lfc) >= PM$min_features && length(t$lfc) >= PM$min_features
    if (!testable && !is.null(reason)) pp_add(acc, omic, source, row_id, "g_reason", group_id = gid, label = reason)   # a fixed word: view_stopped or few_members
    for (side in c("ours", "theirs")) {
        s <- if (side == "ours") o else t
        if (!testable) { pp_add(acc, omic, source, row_id, paste0("g_verdict_", side), group_id = gid, label = "not_testable"); next }
        nq <- length(s$lfc)
        pp_add(acc, omic, source, row_id, paste0("g_in_group_", side), n = nq, estimate = s$in_group, group_id = gid)
        pp_add(acc, omic, source, row_id, paste0("g_quantified_", side), n = nq, estimate = nq, group_id = gid)
        pp_add(acc, omic, source, row_id, paste0("g_up_", side), n = nq, estimate = sum(s$lfc > 0), group_id = gid)
        pp_add(acc, omic, source, row_id, paste0("g_down_", side), n = nq, estimate = sum(s$lfc < 0), group_id = gid)
        pp_add(acc, omic, source, row_id, paste0("g_sig_", side), n = nq, estimate = sum(s$sig), group_id = gid)
        pp_add(acc, omic, source, row_id, paste0("g_verdict_", side), n = nq, group_id = gid,
            label = if (is.na(expected)) "none" else pm_verdict(s$lfc, s$sig, expected))
    }
    invisible(NULL)
}
