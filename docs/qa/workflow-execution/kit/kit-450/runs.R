# KIT-450: job B (the counted tables) and job C (the none units, their controls, the change table). Needs lib447.R, omic.R (constants only),
# lib450.R sourced first.

K450_SHA <- c(protein = "35d48b0caf6b67b8c11a1fd1a16c4210ac6f1d6c9536612016106860a8549e4e", rna = "107f6d940079ef516e1e28d58cb20745726b4bdbd0b35416a2facea549b80cd5",
    lipid = "cc5cc9b1ccd3771634f67a2cc058a7eaf188467bd29e419d36e065c06d7afcd0", metabolite = "9de33a59e2a7a4aa238c31942d30fe0627b32f99a76134ccd542774036e8bb94")
K450_UNITS <- c(protein = "proteomics", lipid = "lipidomics", metabolite = "metabolomics")

k450_fread <- function(f) data.table::fread(f, sep = "\t", data.table = FALSE, check.names = FALSE, na.strings = "", quote = "")

#' The inputs both jobs read: the analysis set, the authors' database, the derived tables. The universe of identifiers of the run is filled
#' for the guard. `da_files` are the package tables read (their identifiers join the universe).
k450_load_inputs <- function(cfg, da_files = character()) {
    S <- new.env(); d <- file.path(cfg$work, "derived")
    s <- k347_read_tsv(file.path(d, "samples.tsv")); s <- s[order(s$patient), , drop = FALSE]; S$samples <- s
    db <- list.files(file.path(cfg$work, "raw"), "\\.sqlite$", full.names = TRUE)
    if (length(db) != 1L) stop("expected one SQLite file among the raw inputs")
    S$their <- k447_their(db)
    S$pg <- k450_fread(file.path(d, "prot_pg.txt")); S$rna <- k450_fread(file.path(d, "rna.tsv"))
    S$lipid <- k450_fread(file.path(d, "lipid.tsv")); S$metab <- k450_fread(file.path(d, "metab.tsv"))
    cov <- data.frame(icu = as.numeric(s$icu), sex = factor(s$sex), age = as.numeric(s$age)); S$X0 <- k447_design(~ icu, cov)
    bio <- S$their$bio
    k447_add_universe(c(s$patient, s$Sample_label, bio$standardized_name, unlist(strsplit(bio$standardized_name, "[;|,]")),
        unlist(strsplit(S$their$meta$value[S$their$meta$type == "gene_name"], "[;|, ]+")), S$rna[[1L]], S$lipid[[1L]], S$metab[[1L]],
        unlist(strsplit(as.character(S$pg[["Majority protein IDs"]]), ";", fixed = TRUE))))
    for (f in da_files) k447_add_universe(k450_fread(f)$feature_id)
    k450_set_classes(S$lipid[["Lipid.Class"]], S$lipid[[1L]])
    k447_check("analysis set: 50 ICU and 50 non-ICU patients", sum(s$icu == 1L) == 50L && sum(s$icu == 0L) == 50L, nrow(s))
    S
}

k450_counted_path <- function(dir, o) file.path(dir, paste0("da-full-", K447_OME_FILE[[o]], ".tsv"))

k450_pkg <- function(f, o) k447_pkg_da(k450_fread(f), protein = identical(o, "protein"))

k450_bind <- function(acc, new) {
    for (n in names(new)) if (!is.null(new[[n]]) && nrow(new[[n]])) acc[[n]] <- rbind(acc[[n]], new[[n]])
    acc
}

#' Reference comparison of the counted run's counts and undivided overlap with KIT-447's published aggregates. `stop_on_diff` stops the stage.
k450_check_reference <- function(tabs, ref_dir, stop_on_diff) {
    q1 <- k347_read_tsv(file.path(ref_dir, "ref-q1-counts.tsv")); q4 <- k347_read_tsv(file.path(ref_dir, "ref-q4-overlap.tsv"))
    bad <- 0L
    cl <- tabs$b_calls[tabs$b_calls$arm == "counted" & tabs$b_calls$source == "pkg" & tabs$b_calls$call_rule == "bh", , drop = FALSE]
    ap <- tabs$b_calls[tabs$b_calls$arm == "counted" & tabs$b_calls$source == "pkg" & tabs$b_calls$call_rule == "app_call", , drop = FALSE]
    for (o in intersect(q1$omic, cl$omic)) {
        r <- q1[q1$omic == o, ]; c1 <- cl[cl$omic == o, ]; c2 <- ap[ap$omic == o, ]
        ok <- c1$tested == r$tested && c1$called == r$sig_bh && c1$higher == r$sig_up && c1$lower == r$sig_down && c2$called == r$app_call
        k447_check(paste0("counted package counts equal KIT-447 q1_da_counts (", o, ")"), ok, sprintf("%d tested, %d called, %d higher, %d lower, app %d", c1$tested, c1$called, c1$higher, c1$lower, c2$called))
        if (!ok) bad <- bad + 1L
    }
    ov <- tabs$b_overlap[tabs$b_overlap$arm == "counted" & tabs$b_overlap$our_call == "bh", , drop = FALSE]
    q4$comparison <- sub("_.*$", "", q4$comparison)
    for (i in seq_len(nrow(q4))) {
        if (q4$our_call[[i]] != "bh" || !q4$omic[[i]] %in% ov$omic) next
        r <- ov[ov$omic == q4$omic[[i]] & ov$comparison == q4$comparison[[i]], , drop = FALSE]
        ok <- nrow(r) == 1L && r$matched == q4$matched[[i]] && r$both == q4$both[[i]] && r$ours_only == q4$ours_only[[i]] && r$theirs_only == q4$theirs_only[[i]] && r$neither == q4$neither[[i]]
        k447_check(paste0("undivided overlap equals KIT-447 q4_overlap (", q4$omic[[i]], ", ", q4$comparison[[i]], ")"), ok,
            if (nrow(r) == 1L) sprintf("matched %d: %d / %d / %d / %d", r$matched, r$both, r$ours_only, r$theirs_only, r$neither) else "row missing")
        if (!ok) bad <- bad + 1L
    }
    if (bad && stop_on_diff) stop(bad, " reference check(s) differ from KIT-447's published aggregates")
    invisible(bad)
}

# --- job B ----------------------------------------------------------------------------------------------------------------------
k450_run_b <- function(cfg) {
    tabs <- list(); S <- NULL
    files <- vapply(names(K450_SHA), function(o) k450_counted_path(cfg$da_dir, o), character(1))
    k447_stage("inputs", function() {
        if (!isTRUE(cfg$skip_pins)) {
            for (o in names(files)) k447_check(paste0("counted DA table sha256 equals the pin (", o, ")"), identical(k347_sha256(files[[o]]), K450_SHA[[o]]), "")
            if (any(vapply(names(files), function(o) !identical(k347_sha256(files[[o]]), K450_SHA[[o]]), logical(1)))) stop("a counted DA table does not have its pinned sha256")
        }
        S <<- k450_load_inputs(cfg, files)
    })
    if (is.null(S)) stop("the inputs were not loaded")
    for (o in names(files)) k447_stage(paste0("measures:", o), function() {
        pk <- k450_pkg(files[[o]], o); src <- k450_sources(S, o)
        k447_note(paste0("reference (", o, ")"), src$ref$name, "INFO", sprintf("%d features tested; their side %d features", nrow(src$ref$da), length(src$their$tid)))
        tabs <<- k450_bind(tabs, k450_measure(o, pk, src, "counted", S))
        if (identical(o, "protein")) {
            sp <- tabs$b_spearman[tabs$b_spearman$omic == "protein" & tabs$b_spearman$comparison == "TB", , drop = FALSE]
            k447_check("Spearman of the package with the textbook pipeline within 0.001 of 0.970 (proteins)", isTRUE(abs(sp$spearman - 0.970) <= 0.001), sprintf("%.4f on %d", sp$spearman, sp$matched))
        }
    })
    k447_stage("reference_checks", function() k450_check_reference(tabs, cfg$ref_dir, stop_on_diff = !isTRUE(cfg$skip_pins)))
    tabs
}

# --- job C ----------------------------------------------------------------------------------------------------------------------
k450_delta_rows <- function(tabs, o) {
    g <- function(t, filt) { x <- tabs[[t]]; x <- x[x$omic == o, , drop = FALSE]; filt(x) }
    ref <- if (o %in% c("protein", "rna")) "TB" else "TB0"
    one <- function(arm) {
        calls <- g("b_calls", function(x) x[x$arm == arm & x$source == "pkg" & x$call_rule == "bh", ])
        off <- g("b_offset", function(x) x[x$arm == arm, ]); sp <- g("b_spearman", function(x) x[x$arm == arm, ])
        dr <- g("b_direction", function(x) x[x$arm == arm & x$stratum == "all" & x$comparison == "T3", ])
        ov <- g("b_overlap", function(x) x[x$arm == arm & x$comparison == "T3" & x$our_call == "bh", ])
        v <- c(tested = calls$tested, called_bh = calls$called, higher_bh = calls$higher, lower_bh = calls$lower, median_log2fc = calls$median_log2fc,
            offset_ref = off$median_offset[off$comparison == ref], offset_T1 = off$median_offset[off$comparison == "T1"], offset_T3 = off$median_offset[off$comparison == "T3"],
            spearman_ref = if (ref == "TB") sp$spearman[sp$comparison == "TB"] else NA_real_, spearman_T1 = sp$spearman[sp$comparison == "T1"], spearman_T3 = sp$spearman[sp$comparison == "T3"],
            found_higher_T3 = dr$found_by_ours[dr$direction == "higher"], found_lower_T3 = dr$found_by_ours[dr$direction == "lower"],
            precision_higher_T3 = dr$precision[dr$direction == "higher"], precision_lower_T3 = dr$precision[dr$direction == "lower"],
            both_T3 = ov$both, ours_only_T3 = ov$ours_only, theirs_only_T3 = ov$theirs_only, precision_T3 = ov$ours_found_by_theirs, recall_T3 = ov$theirs_found_by_ours)
        v
    }
    a <- one("counted"); b <- one("none")
    data.frame(omic = o, measure = names(a), counted = unname(a), none = unname(b), difference = unname(b - a), stringsAsFactors = FALSE)
}

k450_shift <- function(o, counted, none, axis) {
    m <- merge(counted[, c("id", "effect")], none[, c("id", "effect")], by = "id", suffixes = c("_c", "_n"))
    ax <- axis$axis[k447_match(m$id, axis$id)$index]
    dd <- k450_deciles(m$effect_c - m$effect_n, ax, m$id)
    data.frame(omic = o, decile = dd$decile, n = dd$n, median_shift = dd$median, stringsAsFactors = FALSE)
}

#' Settings records of the units and the counted run's design record, as one instrument table (a value the scan refuses is withheld).
k450_settings_table <- function(private, counted_record, uniprot) {
    f <- list.files(private, "^settings-.*[.]tsv$", full.names = TRUE)
    x <- if (length(f)) do.call(rbind, lapply(f, k347_read_tsv)) else data.frame(unit = character(), omic = character(), arm = character(), field = character(), value = character())
    x$omic <- names(K450_UNITS)[match(x$omic, K450_UNITS)]
    x$arm <- ifelse(x$arm == "nonorm", "nonorm", "shipped")
    if (!is.null(counted_record) && nrow(counted_record)) {
        cr <- counted_record[grepl("^full-(proteomics|lipidomics|metabolomics)$", counted_record$unit), , drop = FALSE]
        if (nrow(cr)) x <- rbind(x, data.frame(unit = "counted", omic = names(K450_UNITS)[match(sub("^full-", "", cr$unit), K450_UNITS)], arm = "counted", field = paste0("counted_", cr$field), value = cr$value, stringsAsFactors = FALSE))
    }
    if (!is.null(uniprot) && nrow(uniprot)) x <- rbind(x, data.frame(unit = "counted", omic = "protein", arm = "counted", field = paste0("counted_uniprot_", names(uniprot)), value = vapply(uniprot, function(v) as.character(v[[1L]]), ""), stringsAsFactors = FALSE))
    x$value <- k447_clean(x$value); x$field <- k447_clean(x$field); x$unit <- k447_clean(x$unit)
    bad <- k447_refused(x$value) | k447_refused(x$field) | k447_refused(x$unit)
    x$value[bad] <- "[withheld by the identifier scan]"
    x[, c("unit", "omic", "arm", "field", "value")]
}

k450_run_c <- function(cfg) {
    tabs <- list(); S <- NULL; settings_extra <- NULL
    files <- vapply(names(K450_SHA), function(o) k450_counted_path(cfg$da_dir, o), character(1))
    k447_stage("inputs", function() {
        if (!isTRUE(cfg$skip_pins)) {
            for (o in names(K450_UNITS)) if (!identical(k347_sha256(files[[o]]), K450_SHA[[o]])) stop("a counted DA table does not have its pinned sha256")
            k447_note("counted DA tables", "sha256 equal to the pins (protein, lipid, metabolite)", "PASS")
        }
        S <<- k450_load_inputs(cfg, files[names(K450_UNITS)])
    })
    if (is.null(S)) stop("the inputs were not loaded")
    private_da <- function(kind, o) file.path(cfg$private, paste0("da-c-", kind, "-", K450_UNITS[[o]], ".tsv"))
    for (o in names(K450_UNITS)) k447_stage(paste0("omic:", o), function() {
        fn <- private_da("none", o); fc <- private_da("ship", o)
        have_none <- file.exists(fn); have_ctl <- file.exists(fc)
        k447_note(paste0("units completed (", o, ")"), sprintf("none unit %s, control unit %s", if (have_none) "yes" else "no", if (have_ctl) "yes" else "no"), if (have_none && have_ctl) "PASS" else "FAIL")
        if (have_ctl) {
            cc <- k450_control(k450_fread(files[[o]]), k450_fread(fc))
            k447_check(paste0("control reproduces the counted table (", o, ")"), isTRUE(cc$pass), sprintf("max |log2fc| %.2g, |-log10 p| %.2g, |padj| %.2g", cc$max_diff_log2fc, cc$max_diff_neglog10p, cc$max_diff_padj))
            tabs <<- k450_bind(tabs, list(c_control = cbind(data.frame(omic = o, stringsAsFactors = FALSE), cc)))
        }
        if (!have_none) return(invisible(NULL))
        src <- k450_sources(S, o)
        pc <- k450_pkg(files[[o]], o); pn <- k450_pkg(fn, o)
        tabs <<- k450_bind(tabs, k450_measure(o, pc, src, "counted", S))
        tabs <<- k450_bind(tabs, k450_measure(o, pn, src, "none", S))
        tabs <<- k450_bind(tabs, list(c_delta = k450_delta_rows(tabs, o), c_shift = k450_shift(o, pc$da, pn$da, src$ref$axis)))
    })
    k447_stage("reference_checks", function() if (!is.null(tabs$b_calls)) k450_check_reference(tabs, cfg$ref_dir, stop_on_diff = FALSE))
    k447_stage("settings", function() {
        crf <- file.path(cfg$da_dir, "design-record.tsv"); up <- file.path(cfg$da_dir, "uniprot-cache.tsv")
        rec <- if (file.exists(crf)) k347_read_tsv(crf) else NULL
        unp <- if (file.exists(up)) k347_read_tsv(up) else NULL
        st <- k450_settings_table(cfg$private, rec, unp)
        tabs[["instrument_c_settings"]] <<- st
        for (o in names(K450_UNITS)) {
            n <- st[st$omic == o & st$arm == "nonorm", ]; s <- st[st$omic == o & st$arm == "shipped", ]
            val <- function(x, f) { v <- x$value[x$field == f]; if (length(v)) v[[1L]] else NA_character_ }
            if (nrow(n)) {
                k447_check(paste0("the none unit's kernel records the method none (", o, ")"), identical(val(n, "kernel_method"), "none"), val(n, "kernel_method"))
                k447_check(paste0("the none unit's matrix after normalisation equals the one before (", o, ")"), grepl("equal to either at 1e-9: TRUE", val(n, "matrix_check"), fixed = TRUE), val(n, "matrix_check"))
            }
            if (nrow(s)) {
                k447_check(paste0("the control unit's kernel records a method other than none (", o, ")"), !is.na(val(s, "kernel_method")) && !identical(val(s, "kernel_method"), "none"), val(s, "kernel_method"))
                k447_check(paste0("the control unit's matrix after normalisation differs from the one before (", o, ")"), grepl("equal to either at 1e-9: FALSE", val(s, "matrix_check"), fixed = TRUE), val(s, "matrix_check"))
            }
            if (nrow(n) && nrow(s)) {
                rest <- setdiff(unique(c(n$field, s$field)), c("norm_method_input", "kernel_method", "matrix_check", "samples_entering_da", "ruv_applied_args", "state_history", "design_rows", "design_columns", "config_between_sample_method"))
                same <- vapply(rest, function(f) identical(val(n, f), val(s, f)), logical(1))
                k447_note(paste0("settings differing between the none and the control unit besides the method (", o, ")"), if (all(same)) "none" else paste(rest[!same], collapse = ";"), "INFO")
                k447_note(paste0("samples entering DA: none against control (", o, ")"), paste0(val(n, "samples_entering_da"), " | ", val(s, "samples_entering_da")), "INFO")
            }
        }
    })
    tabs
}
