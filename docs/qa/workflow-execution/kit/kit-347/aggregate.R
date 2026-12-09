# KIT-347 aggregation to the decision tables (aggregate tables only; no patient-level data is read or written).
#   Rscript aggregate.R freeze --in <job folders> --out <dir>             writes pairs.tsv from term ids and sizes only
#   Rscript aggregate.R report --in <job folders> --out <dir> [--pairs <frozen pairs.tsv>]
# <job folders> hold one folder per job: unit-results.tsv, units-status.tsv, prot-enrichment-terms.tsv, integration/,
# measure/steps.tsv and measure/tree.tsv. A gating FAIL is reported as the result (ticket section 6); nothing is re-run.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
cmd <- commandArgs(trailingOnly = TRUE)[[1L]]
a <- k347_args(commandArgs(trailingOnly = TRUE)[-1L])
targets <- k347_read_tsv(file.path(here, "targets.tsv"))
dirs <- list.dirs(a$`in`, recursive = FALSE)
collect <- function(rel, pattern = NULL) {
    fs <- if (is.null(pattern)) file.path(dirs, rel) else unlist(lapply(dirs, function(d) list.files(file.path(d, rel), pattern, full.names = TRUE)))
    fs <- fs[file.exists(fs)]
    if (!length(fs)) return(NULL)
    do.call(rbind, lapply(fs, function(f) { x <- k347_read_tsv(f); x$job <- basename(dirs[vapply(dirs, function(d) startsWith(f, paste0(d, "/")), logical(1))][[1L]]); x }))
}
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
status <- collect("units-status.tsv"); res <- collect("unit-results.tsv"); pe <- collect("prot-enrichment-terms.tsv")
int_files <- function(suffix) unlist(lapply(dirs, function(d) list.files(file.path(d, "integration"), suffix, full.names = TRUE)))
pick <- function(x, pat) { m <- grep(pat, names(x), ignore.case = TRUE, value = TRUE); if (length(m)) m[[1L]] else NA_character_ }

if (cmd == "freeze") {
    # The scored (set, view) pairs from the engines' own term tables of the full-n units: term id and size columns only.
    rows <- list()
    full_prot <- pe[grepl("^full-proteomics", pe$tag), ]
    for (i in seq_len(nrow(targets))) for (view in strsplit(targets$view[[i]], ";")[[1L]]) {
        if (view == "protein" && grepl("proteomics_gprofiler", targets$engine[[i]])) {
            t <- data.frame(set = full_prot$key, term_size_in_background = full_prot$term_size)
            t <- t[!duplicated(t$set), ]
            r <- k347_size_rule(targets$term_key[[i]], "protein:proteomics_gprofiler", t)
            rows[[length(rows) + 1L]] <- cbind(set_id = targets$set[[i]], r[, -1L])
        }
        for (f in int_files("^full-int-.*-terms\\.tsv$")) {
            nm <- sub("^full-int-[^-]*-", "", basename(f))
            if (!grepl(if (view == "rna") "transcriptomics" else if (view == "protein") "proteomics" else "metabolomics", nm, ignore.case = TRUE)) next
            x <- k347_read_tsv(f); sz <- pick(x, "size|count|members")
            t <- data.frame(set = x$key, term_size_in_background = if (is.na(sz)) K347$min_set_size else x[[sz]])
            rows[[length(rows) + 1L]] <- cbind(set_id = targets$set[[i]], k347_size_rule(targets$term_key[[i]], paste0(view, ":integration:", nm), t[!duplicated(t$set), ])[, -1L])
        }
    }
    pairs <- do.call(rbind, rows)
    k347_write_tsv(pairs, file.path(a$out, "pairs.tsv"))
    cat("pairs.tsv sha256", k347_sha256(file.path(a$out, "pairs.tsv")), "\n")
    quit(status = 0L)
}

# ---- report -----------------------------------------------------------------------------------------------------------
out <- function(x, name) { k347_write_tsv(x, file.path(a$out, name)); invisible(x) }
ok_units <- status[status$status == "completed", ]
out(as.data.frame(table(kind = status$kind, status = status$status)), "units-by-status.tsv")

# 1. null calibration (gating), per ome: permutations with any feature at BH < 0.05
gate <- NULL
perm <- res[grepl("^null-", res$unit), ]
for (o in unique(perm$ome)) {
    p <- perm[perm$ome == o & perm$exit == "completed", ]
    k <- sum(p$n_bh_sig > 0); mx <- k347_gate_max(100L)
    gate <- rbind(gate, data.frame(ome = o, completed_permutations = nrow(p), planned = 100L, with_any_discovery = k, max_allowed = mx,
        verdict = if (nrow(p) < 100L) "INCOMPLETE" else if (k <= mx) "PASS" else "FAIL"))
    out(cbind(ome = o, k347_share_summary(p$share_p05, round(median(p$n_tested)))), paste0("calibration-share-", o, ".tsv"))
}
out(gate, "gate-null-discovery.tsv")
if (!is.null(pe)) {   # proteomics enrichment under permuted labels: any pathway at adjusted p < 0.05
    pn <- pe[grepl("^null-proteomics", pe$tag), ]
    n_perm <- length(unique(pn$tag)); k <- length(unique(pn$tag[pn$p_adjusted < K347$alpha]))
    out(data.frame(permutations_with_terms = n_perm, with_any_significant_pathway = k, max_allowed = k347_gate_max(100L),
        verdict = if (n_perm < 100L) "INCOMPLETE (permutations with no list leave no terms)" else if (k <= k347_gate_max(100L)) "PASS" else "FAIL"), "gate-null-enrichment.tsv")
}
assoc <- do.call(rbind, lapply(int_files("-association\\.tsv$"), function(f) { x <- k347_read_tsv(f); x$unit <- sub("-association\\.tsv$", "", basename(f)); x }))
if (!is.null(assoc)) {
    nm <- assoc[grepl("^intnull-", assoc$unit), ]
    k <- length(unique(nm$unit[which(nm$p_adjusted < K347$alpha)])); n <- length(unique(nm$unit))
    out(data.frame(permutations = n, with_factor_associated_with_ICU = k, max_allowed = k347_gate_max(20L),
        verdict = if (n < 20L) "INCOMPLETE" else if (k <= k347_gate_max(20L)) "PASS" else "FAIL"), "gate-null-mofa2.tsv")
}

# 2. correctness at full n and the curve: target recovery per (set, view, engine)
pairs <- if (!is.null(a$pairs)) k347_read_tsv(a$pairs) else NULL
recovered <- function(t, expected, sign = 1) {
    padj <- pick(t, "^p_adjusted$|adj|fdr"); dirc <- pick(t, "^direction$|up_down")
    if (is.na(padj)) return(NA)
    sig <- t[[padj]] < K347$alpha
    if (expected == "nondirectional") return(sig)
    if (is.na(dirc)) return(NA)
    d <- tolower(as.character(t[[dirc]])); d <- ifelse(sign < 0, ifelse(d == "up", "down", ifelse(d == "down", "up", d)), d)
    sig & d == expected
}
if (!is.null(pe)) {
    pt <- pe[pe$key %in% targets$term_key, ]
    rec <- do.call(rbind, lapply(split(pt, list(pt$tag, pt$key)), function(g) {
        e <- targets$expected[targets$term_key == g$key[[1L]]][[1L]]
        g <- g[g$direction %in% (if (e == "nondirectional") c("up", "down") else e), ]
        data.frame(tag = g$tag[[1L]], key = g$key[[1L]], recovered = any(g$p_adjusted < K347$alpha), best_rank = min(g$rank))
    }))
    out(rec, "target-recovery-proteomics-gprofiler.tsv")
}
tf <- int_files("-targets\\.tsv$")
if (length(tf)) {
    ori <- do.call(rbind, lapply(int_files("-orientation\\.tsv$"), function(f) { x <- k347_read_tsv(f); x$unit <- sub("-orientation\\.tsv$", "", basename(f)); x }))
    rows <- lapply(tf, function(f) {
        t <- k347_read_tsv(f); bn <- sub("-targets\\.tsv$", "", basename(f))
        fac <- regmatches(bn, regexpr("Factor[0-9]+", bn))
        unit <- if (length(fac)) sub(paste0("-", fac, "-.*$"), "", bn) else bn
        sg <- if (!is.null(ori) && length(fac)) ori$sign_icu[ori$unit == unit & ori$factor == fac] else 1
        sg <- if (length(sg) && !is.na(sg[[1L]]) && sg[[1L]] != 0) sg[[1L]] else 1
        data.frame(file = basename(f), key = t$key, factor_sign_icu = sg, recovered = vapply(seq_len(nrow(t)), function(i) isTRUE(recovered(t[i, , drop = FALSE], targets$expected[match(t$key[[i]], targets$term_key)], sg)), logical(1)))
    })
    out(do.call(rbind, rows), "target-recovery-integration.tsv")
}
if (!is.null(pairs)) out(pairs, "scored-pairs-used.tsv")

# 3. replication curve (descriptive): n, completed draws, overlap is computed by the planner's seeds (lib.R), Jaccard of the top 20
draws <- res[grepl("^curve-", res$unit) & res$exit == "completed", ]
if (nrow(draws)) {
    full <- res[grepl("^full-", res$unit) & res$exit == "completed", ]
    jac <- function(a, b) { x <- strsplit(a, ";")[[1L]]; y <- strsplit(b, ";")[[1L]]; length(intersect(x, y)) / length(union(x, y)) }
    draws$n_group <- as.integer(sub("^curve-[a-z]+-n([0-9]+)-.*$", "\\1", draws$unit))
    draws$jaccard_top20_vs_full <- vapply(seq_len(nrow(draws)), function(i) { f <- full$top20[full$ome == draws$ome[[i]]]; if (length(f)) jac(draws$top20[[i]], f[[1L]]) else NA_real_ }, numeric(1))
    out(aggregate(cbind(jaccard_top20_vs_full, n_bh_sig) ~ ome + n_group, draws, function(x) c(median = median(x), q25 = unname(quantile(x, .25)), q75 = unname(quantile(x, .75)), n = length(x))), "curve-summary.tsv")
}

# 4. time and memory per ome x step x size (the tree peak from the 1 s sampler; the figures include earlier steps' memory)
steps <- collect("measure/steps.tsv")
tree <- collect("measure/tree.tsv")
if (!is.null(steps)) {
    steps$tree_peak_mib <- NA_real_; steps$tree_samples <- 0L
    if (!is.null(tree)) for (i in seq_len(nrow(steps))) {
        r <- tree[tree$job == steps$job[[i]] & tree$label == paste0(steps$context[[i]], "|", steps$step[[i]]), ]
        steps$tree_samples[[i]] <- nrow(r); if (nrow(r)) steps$tree_peak_mib[[i]] <- max(r$tree_rss_mib)
    }
    out(steps, "measurement.tsv")
}
cat("report written\n")
