# KIT-450: measures of the post hoc check of the protein direction imbalance and the lipid excess (declaration rev 2, sha256 in the ledger row
# VAL-1132). Diagnostic code only. Built on the KIT-447 helpers (lib447.R at 14dd18873), which must be sourced first.
# One declared change to the KIT-447 writer: the kind `class_label` (k447_kind_problem is wrapped here; lib447.R is not edited).

K450 <- list(deciles = 10L, min_cell = 5L, min_class = 10L, alpha = 0.05,
    omes = c(protein = "proteomics", rna = "transcriptomics", lipid = "lipidomics", metabolite = "metabolomics"))

# --- the class_label kind (K450P-02, K450P-16) -----------------------------------------------------------------------------
k450_env <- new.env()
k450_env$classes <- character()      # the distinct sanitised class labels of the input, built on the runner
k450_env$feature_keys <- character() # sanitised, lower-case feature identifiers of the run

k450_sanitise <- function(x) gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", as.character(x)))
k450_class_label <- function(x) paste0("class_", k450_sanitise(x))
k450_set_classes <- function(labels, feature_ids) {
    k450_env$classes <- unique(c(k450_class_label(labels[!is.na(labels) & nzchar(labels)]), "class_other_small"))
    k450_env$feature_keys <- unique(tolower(k450_sanitise(feature_ids)))
    invisible(NULL)
}
k447_kind_problem_447 <- k447_kind_problem
k447_kind_problem <- function(v, kind, table) {
    if (!identical(kind, "class_label")) return(k447_kind_problem_447(v, kind, table))
    if (is.list(v)) return("a list column")
    v <- as.character(v); v <- v[!is.na(v)]
    if (!length(v)) return("")
    if (!all(grepl("^class_[A-Za-z0-9_]{1,24}$", v))) return("not a class label")
    if (!all(v %in% k450_env$classes)) return("a class label that is not in the input's set")
    if (any(tolower(sub("^class_", "", v)) %in% k450_env$feature_keys)) return("a class label equal to a feature identifier")
    ""
}

# --- small statistics --------------------------------------------------------------------------------------------------------
#' The median with its distribution-free 95% interval (order statistics, binomial) and the IQR. Nominal: features are correlated.
k450_median_ci <- function(x) {
    x <- sort(x[is.finite(x)]); n <- length(x)
    if (!n) return(c(n = 0, median = NA_real_, lo = NA_real_, hi = NA_real_, iqr = NA_real_))
    l <- max(stats::qbinom(0.025, n, 0.5), 1L)
    c(n = n, median = stats::median(x), lo = x[[l]], hi = x[[min(n + 1L - l, n)]], iqr = unname(diff(stats::quantile(x, c(0.25, 0.75), type = 7))))
}

#' Decile medians of `x` by the rank of `axis` (ties by `id`); decile 1 = lowest axis. A cell with fewer than 5 features is suppressed (NA).
k450_deciles <- function(x, axis, id, min_cell = K450$min_cell) {
    ok <- is.finite(x) & is.finite(axis) & !is.na(id)
    x <- x[ok]; axis <- axis[ok]; id <- id[ok]
    n <- length(x)
    dec <- integer(n)
    if (n) { r <- integer(n); r[order(axis, id)] <- seq_len(n); dec <- pmin(K450$deciles, 1L + floor(K450$deciles * (r - 1L) / n)) }
    out <- do.call(rbind, lapply(seq_len(K450$deciles), function(d) {
        v <- x[dec == d]
        data.frame(decile = d, n = if (length(v) >= min_cell) length(v) else NA_integer_, median = if (length(v) >= min_cell) stats::median(v) else NA_real_)
    }))
    out
}

#' Calls by direction on matched features: `ours` and `theirs` are +1 (called higher), -1 (called lower) or 0 (not called).
#' Per direction: ours_called, theirs_called, both (called by both in that direction), found_by_ours = both / theirs_called,
#' precision = both / ours_called (Wilson 95%). `suppress` writes a count of 1 to 4 as NA (class rows) and what depends on it.
k450_direction <- function(ours, theirs, suppress = FALSE) {
    sup <- function(v) if (suppress && v >= 1L && v < K450$min_cell) NA_integer_ else v
    rows <- lapply(c(higher = 1L, lower = -1L), function(d) {
        a <- sup(sum(ours == d)); t <- sup(sum(theirs == d)); b <- sup(sum(ours == d & theirs == d))
        ratio <- function(num, den) if (is.na(num) || is.na(den) || den == 0) c(NA_real_, NA_real_, NA_real_) else c(num / den, k447_wilson(num, den))
        f <- ratio(b, t); p <- ratio(b, a)
        data.frame(ours_called = a, theirs_called = t, both = b, found_by_ours = f[[1L]], found_lo = f[[2L]], found_hi = f[[3L]],
            precision = p[[1L]], prec_lo = p[[2L]], prec_hi = p[[3L]], stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows); out$direction <- c("higher", "lower")
    out[, c("direction", setdiff(names(out), "direction"))]
}

# --- the counted and none package tables ------------------------------------------------------------------------------------
#' The control (M6): a shipped-arm table against the counted one. Same feature set; maximum differences of log2fc, -log10 p, the BH
#' adjusted p (frozen rule, within contrast and assay), s_own; the app's call identical. `tol` = 1e-6.
k450_control <- function(counted, control, tol = 1e-6) {
    need <- c("feature_id", "assay", "contrast", "log2fc", "p")
    if (!all(need %in% names(counted)) || !all(need %in% names(control))) stop("a DA table lacks a column")
    fin <- function(d) d[is.finite(d$p) & is.finite(d$log2fc), , drop = FALSE]
    a <- fin(counted); b <- fin(control)
    key <- function(d) paste(d$feature_id, d$assay, d$contrast, sep = "\r")
    adj <- function(d) stats::ave(d$p, paste(d$contrast, d$assay, sep = "\r"), FUN = function(x) stats::p.adjust(x, "BH"))
    a$adj <- adj(a); b$adj <- adj(b)
    same <- setequal(key(a), key(b)) && !anyDuplicated(key(a)) && !anyDuplicated(key(b))
    if (!same) return(data.frame(counted_rows = nrow(a), control_rows = nrow(b), same_features = FALSE, max_diff_log2fc = NA_real_, max_diff_neglog10p = NA_real_,
        max_diff_padj = NA_real_, max_diff_s_own = NA_real_, call_identical = NA, pass = FALSE))
    b <- b[match(key(a), key(b)), , drop = FALSE]
    nl <- function(p) -log10(pmax(p, .Machine$double.xmin))
    mx <- function(x, y) if (all(is.na(x) & is.na(y))) NA_real_ else max(abs(x - y), na.rm = TRUE)
    call_of <- function(d) if ("called_own" %in% names(d)) toupper(as.character(d$called_own)) %in% c("TRUE", "T", "1") else rep(NA, nrow(d))
    ci <- if ("called_own" %in% names(a) && "called_own" %in% names(b)) identical(call_of(a), call_of(b)) else NA
    so <- if (all(c("s_own") %in% names(a)) && "s_own" %in% names(b)) mx(a$s_own, b$s_own) else NA_real_
    d <- c(mx(a$log2fc, b$log2fc), mx(nl(a$p), nl(b$p)), mx(a$adj, b$adj))
    data.frame(counted_rows = nrow(a), control_rows = nrow(b), same_features = TRUE, max_diff_log2fc = d[[1L]], max_diff_neglog10p = d[[2L]],
        max_diff_padj = d[[3L]], max_diff_s_own = so, call_identical = ci,
        pass = all(d <= tol) && (is.na(so) || so <= tol) && isTRUE(ci), stringsAsFactors = FALSE)
}

# --- the sources of one omic ------------------------------------------------------------------------------------------------
#' Their side (T1: the stored ICU test, effect from the refit; T3: their data in our design) and the textbook or unnormalised limma
#' reference with the abundance axis. S holds samples, their (k447_their), pg, rna, lipid, metab.
k450_abundance_protein <- function(pg, patients) {
    flag <- function(col) if (col %in% names(pg)) pg[[col]] %in% "+" else rep(FALSE, nrow(pg))
    keep <- !(flag("Reverse") | flag("Potential contaminant") | flag("Only identified by site"))
    E <- as.matrix(pg[keep, paste("LFQ intensity", patients), drop = FALSE]); storage.mode(E) <- "double"
    E[!is.finite(E) | E <= 0] <- NA; E <- log2(E)
    id <- k447_first_accession(pg[["Majority protein IDs"]][keep])
    ok <- !is.na(id) & rowSums(!is.na(E)) > 0 & !duplicated(id)
    data.frame(id = id[ok], axis = rowMeans(E[ok, , drop = FALSE], na.rm = TRUE), stringsAsFactors = FALSE)
}
#' Lipid and metabolite reference TB0: the derived input values, non-positive and missing as missing, log2, seen in at least 50 patients,
#' no normalisation, no imputation, limma lmFit + eBayes, ~ ICU. The axis is the mean of the observed log2 values.
k450_std_ms <- function(tbl, patients, icu, min_seen = 50L) {
    E <- as.matrix(tbl[, patients, drop = FALSE]); storage.mode(E) <- "double"
    E[!is.finite(E) | E <= 0] <- NA; E <- log2(E)
    id <- as.character(tbl[[1L]])
    axis <- data.frame(id = id, axis = ifelse(rowSums(!is.na(E)) > 0, rowMeans(E, na.rm = TRUE), NA_real_), stringsAsFactors = FALSE)
    seen <- rowSums(!is.na(E)) >= min_seen
    Es <- E[seen, , drop = FALSE]; rownames(Es) <- make.unique(id[seen])
    r <- k447_limma(Es, icu)
    list(da = k447_da_frame(id[seen], r$effect, r$stat, r$p), axis = axis, tested = nrow(Es))
}

k450_their_side <- function(S, o) {
    bio <- S$their$bio; cov <- S$their$cov; pv <- S$their$pv; s <- S$samples
    ome <- S$their$omes[[o]]; bid <- as.integer(rownames(ome$M))
    nm <- bio$standardized_name[match(bid, bio$biomolecule_id)]
    tid <- if (o == "protein") k447_first_accession(nm) else nm
    icu <- pv[pv$comparison == "ICU", , drop = FALSE]; st <- icu[match(bid, icu$biomolecule_id), , drop = FALSE]
    r1 <- k447_refit_icu(ome, cov)
    tp <- k447_their_patients(ome, s$sample_id)
    r3 <- k447_ols(tp$M, S$X0, "icu")
    list(tid = tid, t1 = list(effect = r1$est, p = st$p_value, call = st$q_value < K450$alpha),
        t3 = list(effect = r3$est, p = r3$p, call = k447_bh(r3$p) < K450$alpha))
}

k450_reference <- function(S, o) {
    s <- S$samples
    if (o == "protein") {
        sp <- k447_std_protein(S$pg, s$patient, s$icu)
        list(name = "TB", da = sp$da, axis = k450_abundance_protein(S$pg, s$patient))
    } else if (o == "rna") {
        counts <- as.matrix(S$rna[, s$patient, drop = FALSE]); storage.mode(counts) <- "double"; rownames(counts) <- as.character(S$rna[[1L]])
        sr <- k447_std_rna(counts, s$icu)
        list(name = "TB", da = sr$da, axis = data.frame(id = rownames(counts), axis = log2(rowMeans(counts) + 1), stringsAsFactors = FALSE))
    } else {
        r <- k450_std_ms(if (o == "lipid") S$lipid else S$metab, s$patient, s$icu)
        list(name = "TB0", da = r$da, axis = r$axis)
    }
}

k450_sources <- function(S, o) {
    th <- k450_their_side(S, o); ref <- k450_reference(S, o)
    list(their = th, ref = ref)
}

# --- the measures of one package table of one omic ------------------------------------------------------------------------------
#' pk = k447_pkg_da() output; src = k450_sources(); arm = "counted" or "none". Returns a list of data frames (all with omic and arm).
k450_measure <- function(o, pk, src, arm, S) {
    d <- pk$da; alpha <- K450$alpha
    tag <- function(x) cbind(data.frame(omic = o, arm = arm, stringsAsFactors = FALSE), x)
    call_dir <- function(effect, call) ifelse(call %in% TRUE, sign(effect), 0)
    tabs <- list()
    # --- M1 calls by direction, the centre of every source
    row1 <- function(source, rule, effect, call, tested) data.frame(source = source, call_rule = rule, tested = tested, called = sum(call %in% TRUE),
        higher = sum(call %in% TRUE & effect > 0, na.rm = TRUE), lower = sum(call %in% TRUE & effect < 0, na.rm = TRUE), median_log2fc = stats::median(effect, na.rm = TRUE), stringsAsFactors = FALSE)
    fin <- function(t) is.finite(t$p) & is.finite(t$effect)
    th <- src$their; ref <- src$ref; rd <- ref$da
    m1 <- rbind(row1("pkg", "bh", d$effect, d$padj < alpha, nrow(d)),
        row1("pkg", "app_call", d$effect, d$called, nrow(d)),
        row1("T1", "stored_q_all_omes", th$t1$effect[fin(th$t1)], th$t1$call[fin(th$t1)], sum(fin(th$t1))),
        row1("T3", "bh_within_omic", th$t3$effect[fin(th$t3)], th$t3$call[fin(th$t3)], sum(fin(th$t3))),
        row1(ref$name, "bh", rd$effect, rd$padj < alpha, nrow(rd)))
    tabs$b_calls <- tag(m1)
    # --- the comparisons
    mt <- k447_match(d$id, th$tid); keep <- !is.na(mt$index)
    cmp <- list()
    for (cn in c("T1", "T3")) {
        t <- if (cn == "T1") th$t1 else th$t3
        j <- mt$index[keep]; ok <- is.finite(t$p[j]) & is.finite(t$effect[j])
        o2 <- d[keep, , drop = FALSE][ok, , drop = FALSE]; j <- j[ok]
        cmp[[cn]] <- list(o2 = o2, eff = t$effect[j], call = t$call[j] %in% TRUE, p = t$p[j])
    }
    mr <- k447_match(d$id, rd$id); kr <- !is.na(mr$index)
    cmp[[ref$name]] <- list(o2 = d[kr, , drop = FALSE], eff = rd$effect[mr$index[kr]], call = rd$padj[mr$index[kr]] < alpha, p = rd$p[mr$index[kr]])
    ax <- src$ref$axis
    # --- M2, M3, M5 per comparison
    offs <- list(); decs <- list(); spear <- list()
    for (cn in names(cmp)) {
        cc <- cmp[[cn]]; x <- cc$o2$effect - cc$eff
        axis <- ax$axis[k447_match(cc$o2$id, ax$id)$index]
        ci <- k450_median_ci(x); rho <- k447_spearman(x, axis)
        offs[[cn]] <- data.frame(comparison = cn, matched = nrow(cc$o2), median_offset = ci[["median"]], lo = ci[["lo"]], hi = ci[["hi"]], iqr = ci[["iqr"]],
            rho_axis = rho[["rho"]], rho_lo = rho[["lo"]], rho_hi = rho[["hi"]], axis_missing = sum(!is.finite(axis)), stringsAsFactors = FALSE)
        dd <- k450_deciles(x, axis, cc$o2$id); dd$comparison <- cn; decs[[cn]] <- dd
        if (cn %in% c("T1", "T3") || o %in% c("protein", "rna")) {
            sp <- k447_spearman(cc$o2$effect, cc$eff)
            spear[[cn]] <- data.frame(comparison = cn, matched = nrow(cc$o2), spearman = sp[["rho"]], lo = sp[["lo"]], hi = sp[["hi"]], stringsAsFactors = FALSE)
        }
    }
    tabs$b_offset <- tag(do.call(rbind, offs)); rownames(tabs$b_offset) <- NULL
    dd <- do.call(rbind, decs); rownames(dd) <- NULL
    tabs$b_offset_decile <- tag(dd[, c("comparison", "decile", "n", "median")])
    tabs$b_spearman <- tag(do.call(rbind, spear)); rownames(tabs$b_spearman) <- NULL
    # --- M4, overlap split by direction (T1, T3), with classes for lipids
    cls <- NULL
    if (o == "lipid") {
        lc <- as.character(S$lipid[["Lipid.Class"]])[k447_match(d$id, as.character(S$lipid[[1L]]))$index]
        cls <- ifelse(is.na(lc) | !nzchar(lc), NA_character_, lc)
    }
    dirs <- list(); overl <- list(); cshare <- list()
    for (cn in c("T1", "T3")) {
        cc <- cmp[[cn]]; o2 <- cc$o2
        od <- call_dir(o2$effect, o2$padj < alpha); td <- call_dir(cc$eff, cc$call)
        r <- k450_direction(od, td); r$comparison <- cn; r$stratum <- "all"; r$class <- NA_character_; dirs[[length(dirs) + 1L]] <- r
        if (!is.null(cls)) {
            cl <- cls[match(o2$feature_id, d$feature_id)]
            tab <- table(cl[!is.na(cl)]); big <- names(tab)[tab >= K450$min_class]
            lab <- ifelse(is.na(cl), NA_character_, ifelse(cl %in% big, cl, "other_small"))
            for (g in sort(unique(lab[!is.na(lab)]))) {
                sel <- which(lab == g)
                r <- k450_direction(od[sel], td[sel], suppress = TRUE); r$comparison <- cn; r$stratum <- "class"
                r$class <- if (g == "other_small") "class_other_small" else k450_class_label(g); dirs[[length(dirs) + 1L]] <- r
            }
        }
        for (oc in c("bh", "app_call")) {
            ours_call <- if (oc == "bh") o2$padj < alpha else o2$called
            ours_call <- ours_call %in% TRUE
            ov <- k447_overlap(ours_call, cc$call)
            od2 <- ifelse(ours_call, sign(o2$effect), 0)
            overl[[length(overl) + 1L]] <- cbind(data.frame(comparison = cn, their_call = if (cn == "T1") "stored_q_all_omes" else "bh_within_omic", our_call = oc,
                matched = nrow(o2), stringsAsFactors = FALSE), ov, data.frame(opposite = sum(od2 * td == -1)))
        }
        if (!is.null(cls) && cn == "T1") {
            cl <- cls[match(o2$feature_id, d$feature_id)]
            for (nm in c("tg", "pc", "plasmenyl-pc")) {
                sel <- which(tolower(cl) == nm)
                if (length(sel) >= K450$min_class) {
                    lab <- k450_class_label(unique(cl[sel])[[1L]])
                    cshare[[length(cshare) + 1L]] <- data.frame(class = lab, side = c("pkg", "T1"), members = length(sel),
                        share_higher = c(mean(o2$effect[sel] > 0), mean(cc$eff[sel] > 0)), stringsAsFactors = FALSE)
                }
            }
        }
    }
    dd <- do.call(rbind, dirs); rownames(dd) <- NULL
    tabs$b_direction <- tag(dd[, c("comparison", "stratum", "class", "direction", "ours_called", "theirs_called", "both", "found_by_ours", "found_lo", "found_hi", "precision", "prec_lo", "prec_hi")])
    tabs$b_overlap <- tag(do.call(rbind, overl)); rownames(tabs$b_overlap) <- NULL
    tabs$b_class_share <- if (length(cshare)) tag(do.call(rbind, cshare)) else NULL
    tabs
}
