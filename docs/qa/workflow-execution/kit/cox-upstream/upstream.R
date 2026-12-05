# cox-upstream (diagnostic after VAL-655): per-class aggregates of log2(H/L) at each stage of the Cox chain.
# Aggregates only (counts, class means, medians, quartiles); no feature-level value leaves the job.
# Called from kit-295/counted.R when K295_UPSTREAM=1, after the key remap of the DA tables.

coxUpGroupDiff <- function(m) {
    # m: numeric matrix on the log2 scale, columns named H1..H3, L1..L3 (any subset)
    g <- substr(colnames(m), 1L, 1L)
    h <- m[, g == "H", drop = FALSE]; l <- m[, g == "L", drop = FALSE]
    nh <- rowSums(is.finite(h)); nl <- rowSums(is.finite(l))
    d <- rowMeans(h, na.rm = TRUE) - rowMeans(l, na.rm = TRUE)
    d[!(nh >= 1L & nl >= 1L)] <- NA_real_
    list(d = d, nh = nh, nl = nl)
}

coxUpAgg <- function(run, stage, rowset, cls, d, note = "") {
    do.call(rbind, lapply(sort(unique(cls)), function(k) {
        x <- d[cls == k & is.finite(d)]
        q <- if (length(x)) stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE) else rep(NA_real_, 3L)
        data.frame(run = run, stage = stage, rowset = rowset, class = k, n = length(x), median = q[[2L]],
                   mean = if (length(x)) mean(x) else NA_real_, q25 = q[[1L]], q75 = q[[3L]], note = note, stringsAsFactors = FALSE)
    }))
}

coxUpStage <- function(run, stage, keys, m, class_of, tested_keys, note = "") {
    ok <- colnames(m) %in% c("H1", "H2", "H3", "L1", "L2", "L3")
    if (sum(ok) < 2L) return(data.frame(run = run, stage = stage, rowset = "error", class = "-", n = ncol(m), median = NA_real_, mean = NA_real_,
                                        q25 = NA_real_, q75 = NA_real_, note = "sample columns are not H1..L3", stringsAsFactors = FALSE))
    m <- m[, ok, drop = FALSE]
    fin <- m[is.finite(m)]
    scale <- "log2 as held"
    if (length(fin) && stats::median(fin) > 64) { m <- log2(m); m[!is.finite(m)] <- NA_real_; scale <- "log2 taken here" }
    gd <- coxUpGroupDiff(m)
    cls <- class_of(keys)
    nt <- sprintf("%s; %s; rows %d; keys mapped %d; duplicate keys %d; samples %d", note, scale, nrow(m), sum(!is.na(keys)), sum(duplicated(keys[!is.na(keys)])), ncol(m))
    ge2 <- gd$nh >= 2L & gd$nl >= 2L
    tst <- keys %in% tested_keys
    out <- rbind(coxUpAgg(run, stage, "ge1_per_group", cls, gd$d, nt),
                 coxUpAgg(run, stage, "ge2_per_group", cls[ge2], gd$d[ge2], nt),
                 coxUpAgg(run, stage, "da_tested_keys", cls[tst], gd$d[tst], nt))
    # per-sample offset: median over complete rows of (value - row mean), by class, on the tested keys
    full <- rowSums(is.finite(m)) == ncol(m) & tst
    for (k in sort(unique(cls[full]))) {
        sel <- full & cls == k
        r <- m[sel, , drop = FALSE] - rowMeans(m[sel, , drop = FALSE])
        for (s in colnames(m)) out <- rbind(out, data.frame(run = run, stage = stage, rowset = paste0("sample_offset_", s), class = k, n = sum(sel),
            median = stats::median(r[, s]), mean = mean(r[, s]), q25 = NA_real_, q75 = NA_real_, note = "complete rows among the DA tested keys", stringsAsFactors = FALSE))
    }
    out
}

coxUpMatrix <- function(df, id = "feature_id") {
    cols <- intersect(c("H1", "H2", "H3", "L1", "L2", "L3"), names(df))
    m <- as.matrix(data.frame(lapply(df[cols], function(v) suppressWarnings(as.numeric(v))), check.names = FALSE))
    colnames(m) <- cols
    list(ids = as.character(df[[id]]), m = m)
}

coxUpstream <- function(env, unit, data_dir, cells_work, runs, truth, out_file) {
    rows <- list()
    add <- function(x) rows[[length(rows) + 1L]] <<- x
    fail <- function(stage, e, run = "-") add(data.frame(run = run, stage = stage, rowset = "error", class = "-", n = NA_integer_, median = NA_real_, mean = NA_real_,
        q25 = NA_real_, q75 = NA_real_, note = gsub("[0-9]+", "<n>", paste(class(e)[[1L]], substr(conditionMessage(e), 1L, 200L))), stringsAsFactors = FALSE))
    on.exit(utils::write.table(do.call(rbind, rows), out_file, sep = "\t", quote = FALSE, row.names = FALSE), add = TRUE)
    ds <- "cox"
    tn <- grep("^cox:H-L", names(truth), value = TRUE)[[1L]]
    tr <- truth[[tn]]
    # the exclusion reason of a row that is not scored (a label of the preparation, e.g. "header missing")
    sp <- tryCatch({ s <- env$loadKeyState(data_dir, ds)$classes; if (is.data.frame(s)) stats::setNames(gsub("[^A-Za-z0-9]+", "_", as.character(s$reason)), as.character(s$key)) else NULL }, error = function(e) NULL)
    tcls <- ifelse(tr$truth_status %in% "scored", ifelse(tr$class %in% "changed", "ecoli_scored", "human_scored"), "not_scored")
    names(tcls) <- as.character(tr$key)
    class_of <- function(keys) {
        k <- tcls[as.character(keys)]
        k[is.na(k)] <- "no_truth_row"
        if (!is.null(sp)) { ns <- k == "not_scored"; s <- sp[as.character(keys)[ns]]; k[ns] <- paste0("not_scored_", ifelse(is.na(s), "reason_na", s)) }
        unname(k)
    }
    add(data.frame(run = "-", stage = "truth", rowset = paste("expected", sort(unique(tcls))), class = sort(unique(tcls)),
                   n = as.integer(table(tcls)[sort(unique(tcls))]), median = vapply(sort(unique(tcls)), function(k) stats::median(tr$expected[tcls == k], na.rm = TRUE), 1),
                   mean = vapply(sort(unique(tcls)), function(k) mean(tr$expected[tcls == k], na.rm = TRUE), 1), q25 = NA_real_, q75 = NA_real_, note = tn, stringsAsFactors = FALSE))
    key_of <- function(x) {
        u <- unique(as.character(x))
        kk <- env$featureKey(u, "app", ds)
        k <- ifelse(as.character(kk$status) %in% "ok", as.character(kk$key), NA_character_)
        k[match(as.character(x), u)]
    }
    # the DA tested keys per run (da.tsv is already key-remapped)
    das <- list()
    for (run in runs) {
        p <- file.path(cells_work, run, "da.tsv")
        if (file.exists(p)) das[[run]] <- utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE, quote = "", colClasses = c(feature_id = "character"))
    }
    tested_of <- function(run) { d <- das[[run]]; if (is.null(d)) character() else as.character(d$feature_id[is.finite(d$p)]) }
    tested_any <- if (length(das)) tested_of(names(das)[[1L]]) else character()
    path <- unit$files$search_results
    # 1, 2 the deposit as written, by its own row id
    tryCatch({
        raw <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "")
        flag <- function(nm) if (nm %in% names(raw)) raw[[nm]] %in% "+" else rep(FALSE, nrow(raw))
        keep <- !(flag("Reverse") | flag("Contaminant") | flag("Potential contaminant"))
        for (kind in c("LFQ intensity", "Intensity", "iBAQ")) {
            cols <- paste(kind, c("H1", "H2", "H3", "L1", "L2", "L3"))
            if (!all(cols %in% names(raw))) { fail(paste0("deposit_", kind), simpleError("columns absent")); next }
            m <- as.matrix(data.frame(lapply(raw[cols], function(v) suppressWarnings(as.numeric(v)))))
            colnames(m) <- sub(".* ", "", cols)
            m[!is.finite(m) | m <= 0] <- NA_real_
            m <- log2(m)
            add(coxUpStage("-", paste0("deposit_", gsub(" ", "_", kind)), as.character(raw$id)[keep], m[keep, , drop = FALSE], class_of, tested_any,
                           "file rows without Reverse or Contaminant mark; key = id; 0 missing"))
        }
    }, error = function(e) fail("deposit", e))
    # 3 after the package's reader
    tryCatch({
        imp <- get("importMaxQuantData", asNamespace("MultiScholaR"))(path)
        long <- as.data.frame(imp$data, stringsAsFactors = FALSE)
        ids <- unique(as.character(long$Protein.Ids)); runs_i <- unique(as.character(long$Run))
        m <- matrix(NA_real_, length(ids), length(runs_i), dimnames = list(NULL, runs_i))
        ndup <- sum(duplicated(paste(long$Protein.Ids, long$Run, sep = "\r")))
        m[cbind(match(as.character(long$Protein.Ids), ids), match(as.character(long$Run), runs_i))] <- as.numeric(long$Intensity)
        m[!is.finite(m) | m <= 0] <- NA_real_
        add(coxUpStage("-", "after_import_reader", key_of(ids), log2(m), class_of, tested_any,
                       sprintf("importMaxQuantData defaults; id = Protein.Ids; repeated id-run pairs %d; data_type %s", ndup, imp$data_type)))
    }, error = function(e) fail("after_import_reader", e))
    # 4 the states of each cell, 5 its matrices, 6 its DA
    for (run in runs) {
        cd <- file.path(cells_work, run)
        files <- c(sort(list.files(cd, "^upstream-state-.*[.]tsv$")), "matrix_pre_ruv.tsv", "matrix.tsv")
        last <- NULL
        for (f in files) tryCatch({
            if (!file.exists(file.path(cd, f))) stop("file absent", call. = FALSE)
            df <- utils::read.delim(file.path(cd, f), check.names = FALSE, stringsAsFactors = FALSE, quote = "", colClasses = c(feature_id = "character"))
            mm <- coxUpMatrix(df)
            keys <- key_of(mm$ids)
            add(coxUpStage(run, sub("[.]tsv$", "", f), keys, mm$m, class_of, tested_of(run), "state matrix; key by featureKey"))
            if (identical(f, "matrix.tsv")) last <- list(keys = keys, d = coxUpGroupDiff(mm$m)$d)
        }, error = function(e) fail(sub("[.]tsv$", "", f), e, run))
        err <- list.files(cd, "^upstream-state-error")
        if (length(err)) fail("state_dump", simpleError(paste(length(err), "state(s) not written")), run)
        tryCatch({
            d <- das[[run]]
            if (is.null(d)) stop("da.tsv absent", call. = FALSE)
            d <- d[is.finite(d$p), , drop = FALSE]
            cls <- class_of(ifelse(startsWith(d$feature_id, "unmapped:"), NA_character_, d$feature_id))
            add(coxUpAgg(run, "da_log2fc", "da_tested_keys", cls, as.numeric(d$log2fc), sprintf("contrast labels: %s; rows %d", paste(unique(d$contrast), collapse = ","), nrow(d))))
            if (!is.null(last)) {
                i <- match(d$feature_id, last$keys)
                df2 <- as.numeric(d$log2fc) - last$d[i]
                okc <- is.finite(df2)
                add(data.frame(run = run, stage = "da_minus_group_mean_difference", rowset = "da_tested_keys", class = "all", n = sum(okc),
                               median = stats::median(df2[okc]), mean = mean(df2[okc]), q25 = min(df2[okc]), q75 = max(df2[okc]),
                               note = sprintf("q25 and q75 hold min and max here; within 1e-8: %d", sum(abs(df2[okc]) < 1e-8)), stringsAsFactors = FALSE))
            }
        }, error = function(e) fail("da_log2fc", e, run))
    }
    invisible(NULL)
}
