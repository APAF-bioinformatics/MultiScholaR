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

#' A cell's DA rows in the scorer's form: key, assay, contrast, log2fc, p, called. `key_mode` "feature" uses the
#' feature id, "assay_feature" the key `<assay>:<feature_id>` of the lipidomics truth.
scNormaliseDa <- function(da, key_mode = "feature") {
    key <- if (identical(key_mode, "assay_feature")) paste(da$assay, da$feature_id, sep = ":") else as.character(da$feature_id)
    data.frame(key = key, assay = da$assay, contrast = da$contrast, log2fc = as.numeric(da$log2fc),
               p = as.numeric(da$p), called = as.character(da$called_own) %in% c("TRUE", "T", "true"),
               stringsAsFactors = FALSE)
}

scRecordK <- function(record) {
    for (v in list(record$ruv_record$k_proteomics$best_k, record$ruv_record$k_trx$k, record$ruv_record$k_omics$k)) {
        if (!is.null(v) && length(v) && !is.na(v[[1L]])) return(paste(unlist(v), collapse = ","))
    }
    NA_character_
}

# ---- one cell --------------------------------------------------------------------------------------------------

scRow <- function(measure, value = NA_real_, status = "computed", assay = "", contrast = "", detail = "") {
    data.frame(measure = measure, assay = assay, contrast = contrast, detail = detail,
               value = suppressWarnings(as.numeric(value)), status = status, stringsAsFactors = FALSE)
}

#' Score one cell.
#' @param rec_dir The record folder (`record.json`).
#' @param cell_dir The private cell folder (the harness tables). Needed only for a completed cell.
#' @param plan List: `primary` (two groups of the primary contrast), `key_mode`, `nuisance_type` ("batch", "order",
#'   "none"), `treat_lfc` (the route's fold-change threshold), `bootstrap` (TRUE adds the feature-resampling
#'   intervals), `seed`, `sens_exact` (TRUE where the sensitivity representation is exact), `controls` (keys of a
#'   declared supplied-control list), `controls_untested` (TRUE: the option leaves them out), `assays` (NULL: all).
#' @param samples Data frame `sample, group[, batch][, replicate_group]`.
#' @param base_cell_dir The private folder of the baseline `none` cell of the same set and unit, or NULL when this
#'   cell is the baseline.
#' @param truth A truth table or a list of tables named by contrast (`key, class, expected, truth_status`), or NULL.
scScoreCell <- function(rec_dir, cell_dir, plan, samples, base_cell_dir = NULL, truth = NULL) {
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

    pre <- scMatrix(scReadTsv(file.path(cell_dir, "matrix_pre_ruv.tsv")))
    mat <- scMatrix(scReadTsv(file.path(cell_dir, "matrix.tsv")))
    disp_path <- file.path(cell_dir, "matrix_display.tsv")
    disp <- if (file.exists(disp_path)) scMatrix(scReadTsv(disp_path))
    ruv_path <- file.path(cell_dir, "ruv.tsv")
    ruv <- if (file.exists(ruv_path)) scReadTsv(ruv_path, id_cols = c("assay", "sample", "factor"))
    da_raw <- scReadTsv(file.path(cell_dir, "da.tsv"))
    da <- scNormaliseDa(da_raw, plan$key_mode %||% "feature")
    base_pre <- if (is.null(base_cell_dir)) pre else scMatrix(scReadTsv(file.path(base_cell_dir, "matrix_pre_ruv.tsv")))
    base_da <- if (is.null(base_cell_dir)) da else
        scNormaliseDa(scReadTsv(file.path(base_cell_dir, "da.tsv")), plan$key_mode %||% "feature")
    opt_mat <- if (!is.null(disp)) disp else mat
    w_in_model <- !is.null(disp) && !is.null(ruv)
    g_all <- stats::setNames(as.character(samples$group), samples$sample)
    nuis_all <- if (!is.null(samples$batch)) stats::setNames(as.character(samples$batch), samples$sample)
    rep_all <- if (!is.null(samples$replicate_group)) stats::setNames(as.character(samples$replicate_group), samples$sample)
    assays <- plan$assays %||% unique(sub("\r.*$", "", rownames(opt_mat)))
    rows_of <- function(M, a) M[startsWith(rownames(M), paste0(a, "\r")), , drop = FALSE]
    primary <- plan$primary

    for (a in assays) {
        oa <- rows_of(opt_mat, a)
        ba <- rows_of(base_pre, a)
        ma <- rows_of(mat, a)
        ra <- if (!is.null(ruv)) ruv[ruv$assay %in% a | length(unique(ruv$assay)) == 1L, , drop = FALSE]
        k <- if (!is.null(ra) && nrow(ra)) suppressWarnings(max(as.integer(ra$k), 0L, na.rm = TRUE)) else 0L
        add("k_assay", k, assay = a)
        cm <- scCommon(oa, ba)
        if (!ncol(cm$a)) next
        g <- g_all[cm$samples]
        sep <- scPcaOptionVsBaseline(oa, ba, g_all, primary, k = k)
        add("n_common_features", cm$n_features, assay = a)
        add("pca_status", NA_real_, status = sep$option$status, assay = a)
        for (side in c("option", "baseline")) {
            s <- sep[[side]]
            if (!scIsOk(s$status)) next
            for (nm in c("D_w", "D_b_primary", "D_b_mean", "S", "S_mean")) add(nm, s[[nm]], assay = a, detail = side)
            if (scIsOk(s$status_df)) {
                for (nm in c("D_w_df", "D_b_full", "S_df")) add(nm, s[[nm]], assay = a, detail = side)
            } else add("S_df", NA_real_, status = s$status_df, assay = a, detail = side)
        }
        if (scIsOk(sep$option$status) && scIsOk(sep$baseline$status)) {
            for (nm in c("D_w", "D_b_primary", "S", "S_df")) add(paste0("ratio_", nm), sep$ratios[[nm]], assay = a)
            for (nm in names(sep$ratios$words)) add(paste0("words_", nm), NA_real_, assay = a, detail = sep$ratios$words[[nm]] %||% "")
        }
        # sensitivity representation where W is in the model (6.1)
        sens <- NULL
        if (w_in_model) {
            W <- scWFromRuv(ra, a, cm$samples)
            if (!is.null(W)) {
                ya <- ma[rownames(cm$a), cm$samples, drop = FALSE]
                sens <- scSensitivity(ya, g, W)
                ss <- scPcaSeparation(sens, g, primary, k = k)
                lab <- if (isTRUE(plan$sens_exact)) "sensitivity" else "sensitivity (linear approximation of the test's model)"
                for (nm in c("D_w", "D_b_primary", "S", "S_df")) {
                    if (scIsOk(ss$status) && (nm != "S_df" || scIsOk(ss$status_df))) add(nm, ss[[nm]], assay = a, detail = lab)
                }
            }
        }
        reps <- list(option = cm$a, baseline = cm$b)
        if (!is.null(sens)) reps$sensitivity <- sens
        for (nm in names(reps)) {
            rle <- scRle(reps[[nm]], g)
            if (scIsOk(rle$status)) {
                add("rle_abs_median", rle$abs_median, assay = a, detail = nm)
                add("rle_iqr", rle$iqr, assay = a, detail = nm)
            } else add("rle", NA_real_, status = rle$status, assay = a, detail = nm)
        }
        # silhouette, LISI, by group and by batch, on the m-PC scores of 6.2
        batch <- if (!is.null(nuis_all)) nuis_all[cm$samples]
        elig <- scBatchEligibility(g, batch, plan$nuisance_type %||% "none")
        if (scIsOk(sep$option$status)) {
            for (nm in c("option", "baseline")) {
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
            pv <- if (scIsOk(elig)) scPvca(cm$a, g, batch) else list(status = elig)
            if (scIsOk(pv$status)) {
                for (nm in names(pv$fractions)) add(paste0("pvca_", nm), pv$fractions[[nm]], assay = a, detail = "option")
            } else add("pvca", NA_real_, status = pv$status, assay = a, detail = "option")
        }
        # median partial R^2 from the model the option's test fits (6.3): the values the test uses, with W where it is in the model
        yv <- ma[rownames(cm$a), cm$samples, drop = FALSE]
        nuis <- if (scIsOk(elig)) batch else if (identical(plan$nuisance_type, "order") && !is.null(samples$run_rank)) {
            as.numeric(stats::setNames(samples$run_rank, samples$sample)[cm$samples])
        }
        reason <- if (grepl("aliased", elig)) "aliased with the group: not computable" else if (scIsOk(elig)) "" else
            if (identical(elig, "no batch")) "no recorded nuisance factor" else elig
        pr <- scPartialR2(yv, g, nuis, W = if (w_in_model) scWFromRuv(ra, a, cm$samples), nuisance_reason = reason)
        pr0 <- scPartialR2(cm$b, g, nuis, nuisance_reason = reason)
        for (nm in c("option", "baseline")) {
            p <- if (nm == "option") pr else pr0
            add("partial_r2_nuisance", p$nuisance_median, status = p$nuisance_status %||% p$status, assay = a, detail = nm)
            add("partial_r2_group", p$group_median, status = p$status, assay = a, detail = nm)
            add("partial_r2_df_resid", p$df_resid %||% NA_real_, assay = a, detail = nm)
            add("chance_level", p$chance %||% NA_real_, assay = a, detail = nm)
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
    for (a in unique(da$assay)) for (ct in unique(da$contrast[da$assay == a])) {
        d <- da[da$assay == a & da$contrast == ct, , drop = FALSE]
        cl <- scCalls(d)
        for (nm in names(cl)) add(paste0("calls_", nm), cl[[nm]], assay = a, contrast = ct)
        p <- d$p[is.finite(d$p)]
        h <- scPHist(p)
        for (i in seq_along(h)) add("p_hist", h[[i]], assay = a, contrast = ct, detail = sprintf("bin%02d", i))
        add("p_hist_label", NA_real_, assay = a, contrast = ct,
            detail = if (treat != 0) "conservative by construction (TREAT threshold is not 0)" else "")
        tt <- NULL
        tr <- if (is.data.frame(truth)) truth else truth[[ct]]
        if (!is.null(tr)) tt <- scTruthPrep(tr)$table
        pi0 <- scPi0(p)
        add("pi0", pi0$pi0 %||% NA_real_, status = pi0$status, assay = a, contrast = ct)
        if (!is.null(tt)) {
            tk <- d$key[is.finite(d$p)]
            add("true_null_share", mean(tt$role[match(tk, tt$key)] %in% "null"), assay = a, contrast = ct,
                detail = "share of the tested features that are truth nulls")
        }
        add("ks_distance", scKs(p), assay = a, contrast = ct, detail = "this cell")
        add("null_rate_p05", scNullRate(p, 0.05), assay = a, contrast = ct)
        add("null_rate_p01", scNullRate(p, 0.01), assay = a, contrast = ct)
        ctl <- if (!is.null(tt)) tt$key[tt$role == "null"] else plan$controls
        cc <- scControlCalls(d[is.finite(d$p), , drop = FALSE], ctl, isTRUE(plan$controls_untested))
        add("control_calls", cc$n_calls %||% NA_real_, status = cc$status, assay = a, contrast = ct)
        add("control_call_share", cc$share %||% NA_real_, status = cc$status, assay = a, contrast = ct)
        if (!is.null(tr)) {
            bd <- base_da[base_da$assay == a & base_da$contrast == ct & is.finite(base_da$p), , drop = FALSE]
            acc_t <- scTruthAccuracy(d, tr, if (is.null(base_cell_dir)) NULL else bd$key, frames = plan$frames %||% list(uncentred = 0))
            for (nm in c("n_tested", "n_scored", "n_positives_tested", "n_nulls_tested", "n_calls", "n_true_calls",
                         "n_false_calls", "n_wrong_sign_calls", "n_null_calls", "fdp", "tpr_denominator",
                         "calls_outside_reference", "null_call_rate")) add(paste0("truth_", nm), acc_t[[nm]], assay = a, contrast = ct)
            add("truth_tpr", acc_t$tpr, status = acc_t$tpr_status, assay = a, contrast = ct)
            e <- acc_t$error
            for (i in seq_len(nrow(e))) {
                add("truth_bias", e$bias[[i]], assay = a, contrast = ct, detail = paste(e$frame[[i]], e$class[[i]]))
                add("truth_rmse", e$rmse[[i]], assay = a, contrast = ct, detail = paste(e$frame[[i]], e$class[[i]]))
                add("truth_error_n", e$n[[i]], assay = a, contrast = ct, detail = paste(e$frame[[i]], e$class[[i]]))
            }
            if (isTRUE(plan$bootstrap)) {
                bs <- scTruthBootstrap(acc_t, seed = plan$seed %||% 1L)
                for (m in c("fdp", "tpr")) for (b in c("lower", "upper")) {
                    add(paste0("truth_", m, "_", b, "_feature_resampling"), bs[[m]][[b]] %||% NA_real_, status = bs[[m]]$status,
                        assay = a, contrast = ct, detail = "feature-resampling interval: supplementary table only")
                }
            }
        }
    }
    do.call(rbind, acc)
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
