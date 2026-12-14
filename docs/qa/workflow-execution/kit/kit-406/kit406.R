# KIT-406 runs (tickets/kit/KIT-406.md, pre-registered): the transcriptomics default test on large groups, a measurement-only follow-up to KIT-362.
# Rscript kit406.R --mode lifecycle|check|run --work <dir with derived/samples.tsv, derived/rna.tsv> --out <dir> --inputs <kit-406/inputs>
#                  --yeast <dir with WT_countdata.tar.gz and exclude_badreps.lst> --pkg-root <checkout> --setup-s <seconds before the driver>
#                  --limit-s <seconds allowed from the start of the job; 0 = none> [--spec "A:0:1-100,B:6:1-100,..."] [--job <name>]
#   lifecycle: the pure self-test, the smoke, small cells of every part, one deliberately failing unit, the reproduction of the first 100
#              permutations, the reproduction of the 400 KIT-347 curve draws and the full-size count, the timings and the projection.
#   check:     the instrument checks only (the self-test, the smoke, the two reproductions).
#   run:       the units of --spec (a counted job): part:n:from-to, comma separated.
#              A:0:i-j  part A permutation i..j (four tests, share groups and deciles)       B:n:i-j  part B, n = 6, 10, 20 (drawn, then permuted;
#              each unit run as it is and with a known difference) or n = 50 (permutation i of part A, the difference only; the unit as it is
#              is part A's)   C:n:i-j  part C real labels, n = 0 (full size, i = 1), 3, 6, 10, 20 (KIT-347's curve draws)   D:n:i-j  part D yeast,
#              n = 21 (split 21 against 21) or n = 6, 10 (draws of 2n of the 42).
# Tests (KIT-362's arms): default = shipped (trxDaFit + trxDaApply), voom = A4a, weighted = A3, rank = wilcoxon (only where each group has 8 or more).
# The harness is KIT-347's lib.R (sourced unchanged); arm_fit and wilcox_rows are KIT-362's (kit362.R is a driver: parsed, only those two assignments
# are evaluated), da_summary is KIT-347's run-job.R (the same way). Nothing here is part of the package.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
T_START <- proc.time()[["elapsed"]]
source(file.path(here, "k362src", "common.R"))   # defines stop362, FORMULA, CONTRAST_ENTRY, GATE_MAX, read_stored; sources k347/lib.R
source(file.path(here, "rules.R"))
a <- k347_args()
mode <- a$mode
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
wr <- function(x, name) k347_write_tsv(x, file.path(a$out, name))
stop406 <- function(...) stop(structure(class = c("k406_stop", "error", "condition"), list(message = paste0("KIT-406 STOP: ", ...), call = NULL)))
SETUP_S <- as.numeric(a[["setup-s"]] %||% 0)
LIMIT_S <- as.numeric(a[["limit-s"]] %||% 0)
over_limit <- function() LIMIT_S > 0 && (SETUP_S + proc.time()[["elapsed"]] - T_START) > LIMIT_S
suppressPackageStartupMessages(library(MultiScholaR))
ns <- asNamespace("MultiScholaR")
for (pkg in c("edgeR", "limma", "data.table")) if (!requireNamespace(pkg, quietly = TRUE)) stop406(pkg, " is not installed")

# --- versions (an instrument stop on a mismatch) ----------------------------------------------------------------------------------
got <- c(R = paste(R.version$major, R.version$minor, sep = "."), edgeR = as.character(utils::packageVersion("edgeR")), limma = as.character(utils::packageVersion("limma")))
lock <- k347_sha256(file.path(a[["pkg-root"]], "packaging", "multischolar.lock.json"))
wr(data.frame(item = c("R", "platform", "edgeR", "limma", "MultiScholaR", "lockfile_sha256", "cores", "mode", "job"),
    value = c(R.version.string, R.version$platform, got[["edgeR"]], got[["limma"]], as.character(utils::packageVersion("MultiScholaR")), lock,
        as.character(parallel::detectCores()), mode, a$job %||% "")), "versions.tsv")
if (!identical(unname(got), c("4.6.1", "4.10.1", "3.68.4")) || !startsWith(lock, "648762a0")) {
    stop406("instrument stop: R ", got[["R"]], ", edgeR ", got[["edgeR"]], ", limma ", got[["limma"]], ", lockfile ", substr(lock, 1L, 8L), " (needed 4.6.1, 4.10.1, 3.68.4, 648762a0)")
}

# --- harness bindings (parse and evaluate only the named assignments) -------------------------------------------------------------
bind_from <- function(file, names) {
    for (e in parse(file)) {
        if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]]) && as.character(e[[2L]]) %in% names) eval(e, globalenv())
    }
    for (nm in names) if (!is.function(get0(nm, globalenv()))) stop406(nm, " was not found in ", basename(file))
}
bind_from(file.path(here, "k362src", "kit362.R"), c("wilcox_rows", "arm_fit"))
bind_from(file.path(here, "k347", "run-job.R"), "da_summary")
if (k347_gate_max(100L) != GATE_MAX) stop406("gate G is not 11 of 100")
TESTS <- c(default = "shipped", voom = "A4a", weighted = "A3", rank = "wilcoxon")

# --- inputs ----------------------------------------------------------------------------------------------------------------------
IN <- a$inputs
FROZEN <- c("stage1-gene-static.tsv" = "c341f672df93719226b3cd4ddc4ef6ea0d323f1b2aea5ba574d8169ece77c6de", "stored-summary.tsv" = "6a1abb110cdfaf4a290364bfa0c7528bc0e0bd186dd987f08b7a02e5bad1c632",
    "stored-others.tsv" = "db921c2c60abc8b8fc2864cc1dcb92df2dd851da47d7a6fd14a62d982057a8b8", "curve-counts.tsv" = "f1ec6d0b133ccb2d6a1b05053690fd4ab782fb8784a989a1162b112c00e98071")
hashes <- vapply(names(FROZEN), function(f) k347_sha256(file.path(IN, f)), "")
wr(data.frame(file = names(FROZEN), sha256 = hashes, expected = FROZEN, equal = hashes == FROZEN), "input-hashes.tsv")
if (!all(hashes == FROZEN)) stop406("an input file is not the one fixed before the run: ", paste(names(FROZEN)[hashes != FROZEN], collapse = ", "))
stored <- read_stored(file.path(IN, "stored-summary.tsv"))
stored_other <- k347_read_tsv(file.path(IN, "stored-others.tsv"))
curve_stored <- k347_read_tsv(file.path(IN, "curve-counts.tsv"))
static <- k347_read_tsv(file.path(IN, "stage1-gene-static.tsv"))
static$sg <- k406_share_group(static$max_share)
samples <- k347_read_tsv(file.path(a$work, "derived", "samples.tsv"))
rna <- data.table::fread(file.path(a$work, "derived", "rna.tsv"), sep = "\t", data.table = FALSE, check.names = FALSE)
counts <- as.matrix(rna[, setdiff(names(rna), c("GeneID", "GeneName")), drop = FALSE])
rownames(counts) <- rna$GeneID
storage.mode(counts) <- "double"
rm(rna)
if (!setequal(colnames(counts), samples$patient) || anyDuplicated(rownames(counts))) stop406("the count table does not match the sample key")
cat("KIT-406", mode, "| genes", nrow(counts), "| patients", ncol(counts), "| static genes", nrow(static), "\n")

# the yeast set (part D); loaded only when the mode needs it
YEAST <- NULL
load_yeast <- function() {
    tf <- file.path(a$yeast, "WT_countdata.tar.gz")
    ex <- readLines(file.path(a$yeast, "exclude_badreps.lst"))
    kept <- k406_yeast_members(utils::untar(tf, list = TRUE), ex, 42L)
    td <- file.path(tempdir(), "yeast-members"); dir.create(td, recursive = TRUE, showWarnings = FALSE)
    utils::untar(tf, files = kept, exdir = td)
    cols <- lapply(kept, function(f) utils::read.table(file.path(td, f), header = FALSE, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE, col.names = c("gene", "count")))
    genes <- cols[[1L]]$gene
    for (x in cols) if (!identical(x$gene, genes)) stop406("the yeast files do not share one gene list")
    drop <- grepl("^(__|ambiguous$|too_low_aQual$|not_aligned$|alignment_not_unique$|no_feature$)", genes)
    if (anyDuplicated(genes[!drop])) stop406("duplicated yeast gene names")
    m <- vapply(cols, function(x) as.numeric(x$count[!drop]), numeric(sum(!drop)))
    dimnames(m) <- list(genes[!drop], sub("^(WT_rep[0-9]+)_.*$", "\\1", kept))
    m <- m[rowSums(m) > 0, , drop = FALSE]
    # the share table of the 42 (largest sample's share of the gene's TMM-normalised CPM), as KIT-362's table for the human genes
    cp <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(m), method = "TMM"))
    ms <- apply(cp / rowSums(cp), 1L, max)
    st <- data.frame(gene = rownames(m), max_share = ms, decile = NA_integer_, isA = FALSE, sg = k406_share_group(ms), stringsAsFactors = FALSE)
    list(counts = m, static = st, members = kept)
}

# --- units -----------------------------------------------------------------------------------------------------------------------
set_seed <- function(seed) set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
grp_of <- function(s) ifelse(s$icu == 1L, "ICU", "nonICU")
mk_unit <- function(id, s, seed_draw = NA_integer_, seed_perm = NA_integer_, cnt = counts) {
    s <- s[order(s$patient), , drop = FALSE]
    list(id = id, cnt = cnt[, s$patient, drop = FALSE], group = grp_of(s), seed_draw = seed_draw, seed_perm = seed_perm)
}
unit_perm <- function(i, id = sprintf("A-perm-%03d", i)) {   # part A (and part B at 50 per group): kind 1, within-sex permutation of the 100 patients
    seed <- k406_seed("permutation", 0L, i); s <- samples; s$icu <- k347_permute_labels(s, seed)
    mk_unit(id, s, seed_perm = seed)
}
unit_draw <- function(n, i) {                                 # part B at 6, 10, 20: kind 2 draws the patients, kind 7 permutes the drawn labels (R1)
    sd <- k406_seed("draw", n, i); sp <- k406_seed("draw_perm", n, i)
    s <- samples[samples$patient %in% k347_draw(samples, n, sd), , drop = FALSE]
    s$icu <- k347_permute_labels(s, sp)
    mk_unit(sprintf("B-n%02d-draw-%03d", n, i), s, seed_draw = sd, seed_perm = sp)
}
unit_curve <- function(n, i) {                                 # part C: KIT-347's own seeds and draws, the real labels
    if (n == 0L) return(mk_unit("C-n00-full-001", samples))
    sd <- k347_unit_seed("draw", n, i)
    mk_unit(sprintf("C-n%02d-draw-%03d", n, i), samples[samples$patient %in% k347_draw(samples, n, sd), , drop = FALSE], seed_draw = sd)
}
unit_yeast <- function(n, i) {                                 # part D
    y <- YEAST$counts
    if (n == 21L) {
        sd <- k406_seed("yeast_split", 21L, i); set_seed(sd)
        g <- rep("nonICU", ncol(y)); g[sample.int(ncol(y), 21L)] <- "ICU"
        return(list(id = sprintf("D-split-%03d", i), cnt = y, group = g, seed_draw = NA_integer_, seed_perm = sd))
    }
    sd <- k406_seed("yeast_draw", n, i); sp <- k406_seed("yeast_draw_perm", n, i)
    set_seed(sd); idx <- sort(sample.int(ncol(y), 2L * n)); set_seed(sp)
    list(id = sprintf("D-n%02d-draw-%03d", n, i), cnt = y[, idx, drop = FALSE], group = sample(rep(c("ICU", "nonICU"), each = n)), seed_draw = sd, seed_perm = sp)
}

# --- the tests --------------------------------------------------------------------------------------------------------------------
tmp_root <- file.path(tempdir(), "k406-da"); dir.create(file.path(tmp_root, "tables"), recursive = TRUE, showWarnings = FALSE)
tests_for <- function(group) if (min(table(group)) >= 8L) names(TESTS) else setdiff(names(TESTS), "rank")   # never the rank test below 8 per group
# an error message may name a sample (a patient key): the key is masked before the message is kept, so the upload filter does not withhold the tables
clean_msg <- function(x) gsub("(^|[^a-z0-9])p[0-9]{3}(?=[^0-9]|$)", "\\1[sample]", k347_clean_message(x), perl = TRUE)
filt <- function(cnt, group) tryCatch(list(fc = ns$trxExpressionFilter(cnt, group)$filtered_counts), error = function(e) list(err = clean_msg(conditionMessage(e))))
fit_one <- function(test, fc, group) {
    t0 <- proc.time()[["elapsed"]]
    r <- tryCatch(arm_fit(TESTS[[test]], fc, group), error = function(e) e)
    secs <- round(proc.time()[["elapsed"]] - t0, 2)
    if (inherits(r, "error")) return(list(status = paste0("error: ", clean_msg(conditionMessage(r))), d = NULL, secs = secs))
    list(status = "ok", d = r[order(r$p), , drop = FALSE], secs = secs)
}
#' The summary row as KIT-347 / KIT-362 write it (da_summary on the table written and read back).
summ <- function(d, unit) {
    utils::write.table(data.frame(feature_id = d$gene, contrast = "ICU_vs_nonICU", assay = "transcriptomics", p = d$p, s_own = NA_real_),
        file.path(tmp_root, "tables", "da.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    da_summary(list(exit = "completed", wd = tmp_root), "transcriptomics", unit)
}
grp_counts <- function(d, st, part, unit, test) {
    m <- match(d$gene, st$gene); ok <- is.finite(d$p) & !is.na(m)
    rej <- d$p[ok] < K347$alpha; ia <- st$isA[m[ok]]
    mk <- function(set, key, ng) do.call(rbind, lapply(c(FALSE, TRUE), function(isA) data.frame(part = part, unit = unit, test = test, set = set, group = seq_len(ng), isA = isA,
        n_genes = vapply(seq_len(ng), function(g) sum(ia == isA & key == g, na.rm = TRUE), 0L), rej05 = vapply(seq_len(ng), function(g) sum(ia == isA & key == g & rej, na.rm = TRUE), 0L),
        n_unmatched = sum(is.na(m)), stringsAsFactors = FALSE)))
    out <- mk("share", st$sg[m[ok]], 5L)
    if (!all(is.na(st$decile))) out <- rbind(out, mk("decile", st$decile[m[ok]], 10L))
    out
}

# --- the accumulators ---------------------------------------------------------------------------------------------------------------
ACC <- new.env(); ACC$units <- ACC$grp <- ACC$chg <- ACC$thin <- ACC$curve <- ACC$secs <- list()
acc_add <- function(name, x) if (!is.null(x) && NROW(x)) ACC[[name]][[length(ACC[[name]]) + 1L]] <- x
acc_flush <- function() {
    for (nm in c("units", "grp", "chg", "thin", "curve", "secs")) if (length(ACC[[nm]])) wr(do.call(rbind, ACC[[nm]]), paste0(c(units = "units", grp = "grp-counts", chg = "changed", thin = "thin", curve = "curve", secs = "unit-secs")[[nm]], ".tsv"))
}
new_row <- function(part, unit, variant, test, group, u, status, secs, n_filtered) data.frame(part = part, unit = unit, variant = variant, test = test, n_per_group = min(table(group)),
    seed_draw = u$seed_draw, seed_perm = u$seed_perm, seed_thin = NA_integer_, status = status, n_genes_filtered = n_filtered, n_tested = NA_integer_, n_bh_sig = NA_integer_,
    n_calls = NA_integer_, share_p05 = NA_real_, top20 = NA_character_, n_changed = NA_integer_, calls_changed = NA_integer_, calls_unchanged = NA_integer_, secs = secs, stringsAsFactors = FALSE)

#' All tests on one unit's filtered counts; appends rows, group counts, changed-gene tallies and (part C) the curve row.
fit_unit <- function(u, part, variant, fc, st = NULL, thin = NULL, thin_seed = NA_integer_, flags = FALSE) {
    calls <- list(); ok_tests <- character()
    for (t in tests_for(u$group)) {
        r <- fit_one(t, fc, u$group)
        row <- new_row(part, u$id, variant, t, u$group, u, r$status, r$secs, nrow(fc)); row$seed_thin <- thin_seed
        if (identical(r$status, "ok")) {
            sm <- summ(r$d, u$id); cl <- k406_calls(r$d)
            row$n_tested <- as.integer(sm$n_tested); row$n_bh_sig <- as.integer(sm$n_bh_sig); row$share_p05 <- sm$share_p05; row$top20 <- sm$top20; row$n_calls <- length(cl)
            calls[[t]] <- cl; ok_tests <- c(ok_tests, t)
            if (!is.null(st)) acc_add("grp", grp_counts(r$d, st, part, u$id, t))
            if (!is.null(thin)) {
                ch <- thin$changed; inf <- ch$gene %in% rownames(fc)
                row$n_changed <- sum(inf); row$calls_changed <- sum(cl %in% ch$gene[inf]); row$calls_unchanged <- length(cl) - row$calls_changed
                acc_add("chg", data.frame(part = part, unit = u$id, test = t, fc = c(1.25, 1.5, 2), n_declared = vapply(c(1.25, 1.5, 2), function(f) sum(ch$fc == f), 0L),
                    n_in_filter = vapply(c(1.25, 1.5, 2), function(f) sum(ch$fc == f & inf), 0L), n_called = vapply(c(1.25, 1.5, 2), function(f) sum(cl %in% ch$gene[ch$fc == f & inf]), 0L)))
            }
        }
        acc_add("units", row)
    }
    if (flags && length(ok_tests)) {   # part C: calls per test, in common, by the default test only, and the flagged ones
        cp <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(fc), method = "TMM"))
        fl <- setNames(k406_flag(cp), rownames(fc))
        dflt <- calls[["default"]]; oth <- unique(unlist(calls[setdiff(ok_tests, "default")]))
        only <- if ("default" %in% ok_tests) setdiff(dflt, oth) else character()
        common <- if (length(ok_tests)) Reduce(intersect, calls[ok_tests]) else character()
        cr <- data.frame(unit = u$id, n_per_group = min(table(u$group)), tests_ok = paste(ok_tests, collapse = ","), n_genes_filtered = nrow(fc),
            calls_default = if ("default" %in% ok_tests) length(dflt) else NA_integer_, calls_voom = if ("voom" %in% ok_tests) length(calls$voom) else NA_integer_,
            calls_weighted = if ("weighted" %in% ok_tests) length(calls$weighted) else NA_integer_, calls_rank = if ("rank" %in% ok_tests) length(calls$rank) else NA_integer_,
            n_common = length(common), n_default_only = length(only), n_default_only_flag = sum(fl[only], na.rm = TRUE), n_default_flag = if ("default" %in% ok_tests) sum(fl[dflt], na.rm = TRUE) else NA_integer_)
        acc_add("curve", cr)
    }
    invisible(NULL)
}
err_rows <- function(u, part, variant, msg, secs) for (t in tests_for(u$group)) acc_add("units", new_row(part, u$id, variant, t, u$group, u, paste0("error: ", msg), secs, NA_integer_))

#' One unit: the filter, then the tests as it is (plain) and/or with the known difference added (added).
process_unit <- function(u, part, plain = TRUE, added = FALSE, thin_seed = NA_integer_, st = NULL, flags = FALSE) {
    t0 <- proc.time()[["elapsed"]]
    f0 <- filt(u$cnt, u$group)
    if (!is.null(f0$err)) {
        err_rows(u, part, if (plain) "plain" else "added", f0$err, round(proc.time()[["elapsed"]] - t0, 2))
    } else {
        if (plain) fit_unit(u, part, "plain", f0$fc, st, flags = flags)
        if (added) {
            th <- k406_thin(u$cnt, rownames(f0$fc), u$group == "ICU", thin_seed)
            ch <- th$changed
            acc_add("thin", data.frame(part = part, unit = u$id, n_eligible = nrow(f0$fc), n_changed = nrow(ch), n_up = sum(ch$dir == "up"), n_down = sum(ch$dir == "down"),
                fc = c(1.25, 1.5, 2), n_fc = vapply(c(1.25, 1.5, 2), function(f) sum(ch$fc == f), 0L),
                mean_realised_fc = vapply(c(1.25, 1.5, 2), function(f) mean(ch$realised_fc[ch$fc == f], na.rm = TRUE), 0),
                pooled_realised_fc = vapply(c(1.25, 1.5, 2), function(f) sum(ch$before[ch$fc == f]) / sum(ch$after[ch$fc == f]), 0), seed_thin = thin_seed))
            f1 <- filt(th$counts, u$group)
            if (!is.null(f1$err)) err_rows(u, part, "added", f1$err, 0) else fit_unit(u, part, "added", f1$fc, NULL, th, thin_seed)
        }
    }
    acc_add("secs", data.frame(part = part, cell = paste0(part, ":", ncol(u$cnt) %/% 2L), unit = u$id, secs = round(proc.time()[["elapsed"]] - t0, 2)))
}

# --- the spec ----------------------------------------------------------------------------------------------------------------------
parse_spec <- function(x) lapply(strsplit(x, ",", fixed = TRUE)[[1L]], function(p) { f <- strsplit(p, ":", fixed = TRUE)[[1L]]; ft <- as.integer(strsplit(f[3L], "-", fixed = TRUE)[[1L]])
    list(part = f[1L], n = as.integer(f[2L]), from = ft[1L], to = ft[2L]) })
cell_name <- function(part, n) paste0(part, ":", n)
run_spec <- function(spec) {
    done <- 0L
    for (sp in spec) for (i in sp$from:sp$to) {
        if (over_limit()) { cat("ceiling reached before", sp$part, sp$n, i, "\n"); acc_flush(); return(invisible(FALSE)) }
        t0 <- proc.time()[["elapsed"]]
        switch(sp$part,
            A = process_unit(unit_perm(i), "A", st = static),
            B = if (sp$n == 50L) process_unit(unit_perm(i), "B", plain = FALSE, added = TRUE, thin_seed = k406_seed("thinning", 50L, i)) else
                process_unit(unit_draw(sp$n, i), "B", plain = TRUE, added = TRUE, thin_seed = k406_seed("thinning", sp$n, i)),
            C = process_unit(unit_curve(sp$n, i), "C", flags = TRUE),
            D = { if (is.null(YEAST)) YEAST <<- load_yeast(); process_unit(unit_yeast(sp$n, i), "D", st = YEAST$static) },
            stop406("unknown part ", sp$part))
        # the timing cell is named by the spec, not by the width of the matrix
        k <- length(ACC$secs); ACC$secs[[k]]$cell <- cell_name(sp$part, sp$n)
        done <- done + 1L
        if (done %% 10L == 0L) { acc_flush(); cat(sp$part, sp$n, "unit", i, "done,", round(proc.time()[["elapsed"]] - t0, 1), "s\n") }
    }
    acc_flush()
    invisible(TRUE)
}

# --- the instrument checks ---------------------------------------------------------------------------------------------------------
CHK <- list()
add_check <- function(name, ok, detail = "") { CHK[[length(CHK) + 1L]] <<- data.frame(check = name, ok = isTRUE(ok), detail = as.character(detail), stringsAsFactors = FALSE)
    cat("check", name, if (isTRUE(ok)) "ok" else "FAILED", detail, "\n") }
STAGE <- list()
stage <- function(name, f) { t0 <- proc.time()[["elapsed"]]; f(); STAGE[[length(STAGE) + 1L]] <<- data.frame(stage = name, secs = round(proc.time()[["elapsed"]] - t0, 1)) }

compare_row <- function(r, s) {   # a row against a stored row (n_tested, n_bh_sig, share_p05 to 1e-9, top20)
    e <- identical(r$status, "ok")
    c(n_tested = e && isTRUE(r$n_tested == s$n_tested), n_bh_sig = e && isTRUE(r$n_bh_sig == s$n_bh_sig),
        share_p05 = e && isTRUE(abs(r$share_p05 - s$share_p05) < 1e-9), top20 = e && isTRUE(identical(r$top20, s$top20)))
}
#' KIT-347's permutation i (the stored first 100), or the wrong seed of the smoke (the seed of permutation i + 1).
unit_k347_perm <- function(i, wrong = FALSE) {
    s <- samples; s$icu <- k347_permute_labels(s, k347_unit_seed("perm", 0L, if (wrong) i + 1L else i))
    mk_unit(if (wrong) sprintf("S-wrongseed-%03d", i) else sprintf("R-perm-%03d", i), s, seed_perm = as.integer(k347_unit_seed("perm", 0L, if (wrong) i + 1L else i)))
}
#' The default test alone on a unit; returns the summary row (the reproduction checks).
default_row <- function(u) {
    fc <- filt(u$cnt, u$group)
    if (!is.null(fc$err)) return(list(status = paste0("error: ", fc$err), secs = NA))
    r <- fit_one("default", fc$fc, u$group)
    if (!identical(r$status, "ok")) return(list(status = r$status, secs = r$secs))
    sm <- summ(r$d, u$id)
    list(status = "ok", n_tested = as.integer(sm$n_tested), n_bh_sig = as.integer(sm$n_bh_sig), share_p05 = sm$share_p05, top20 = sm$top20, secs = r$secs)
}

do_selftest <- function() {
    k347_all <- unlist(lapply(c("draw", "perm", "full", "integration_draw", "integration_perm"), function(k) k347_unit_seed(k, rep(0:50, each = 999L), rep(1:999, times = 51L))))
    k362_all <- unlist(lapply(c("unstrat", "sub_draw", "sub_perm"), function(k) k362_seed(k, rep(0:50, each = 999L), rep(1:999, times = 51L))))
    st <- k406_selftest(unique(k347_all), unique(k362_all))
    for (k in seq_len(nrow(st))) add_check(paste("selftest:", st$check[k]), st$ok[k], st$detail[k])
    sd <- k406_all_seeds(); wr(sd, "seeds-all.tsv")
    add_check("seed disjointness: a counted run's seeds (part A, B, C-thinning, D, bootstrap) are all distinct and outside KIT-347 and KIT-362",
        !anyDuplicated(sd$seed) && !any(sd$seed %in% k347_all) && !any(sd$seed %in% k362_all), paste(nrow(sd), "seeds,", min(sd$seed), "to", max(sd$seed), "; KIT-347 range", min(k347_all), "to", max(k347_all)))
    # the 200 part A permutations: no two identical
    lab <- vapply(1:200, function(i) paste(k347_permute_labels(samples, k406_seed("permutation", 0L, i)), collapse = ""), "")
    add_check("no two of the 200 part A permutations are identical", !anyDuplicated(lab) && !any(lab == paste(samples$icu, collapse = "")), paste(length(unique(lab)), "distinct"))
    # the sample key and the frozen tables
    tab <- table(icu = samples$icu, sex = samples$sex)
    add_check("sample key: 100 patients, ICU 50/50, strata F 21/17 and M 29/33", nrow(samples) == 100L && sum(samples$icu == 1L) == 50L && identical(as.integer(tab["0", "female"]), 21L) &&
        identical(as.integer(tab["1", "female"]), 17L) && identical(as.integer(tab["0", "male"]), 29L) && identical(as.integer(tab["1", "male"]), 33L), paste(c(tab), collapse = "/"))
    add_check("share table: 12,934 genes, 16 recurrent genes, shares in 0..1, five groups all filled", nrow(static) == 12934L && sum(static$isA) == 16L && all(static$max_share > 0 & static$max_share <= 1) &&
        all(tabulate(static$sg, 5L) > 0L), paste(tabulate(static$sg, 5L), collapse = "/"))
    add_check("expression decile 1 of the frozen table has about a tenth of the genes", abs(sum(static$decile == 1L) - 1293.4) < 2, sum(static$decile == 1L))
    add_check("the stored curve counts have the medians 0, 1, 661 and 3335.5 of curve-summary.tsv", identical(as.numeric(tapply(curve_stored$n_bh_sig, curve_stored$n, stats::median)[c("3", "6", "10", "20")]), c(0, 1, 661, 3335.5)))
}

do_smoke <- function() {
    # (a) two permutations (the four tests, one row each), and one deliberately wrong seed that must be reported as a mismatch
    for (i in 1:2) process_unit(unit_k347_perm(i), "S")
    process_unit(unit_k347_perm(1L, wrong = TRUE), "S")
    u <- do.call(rbind, ACC$units); u <- u[u$part == "S", ]
    dr <- u[u$test == "default" & u$unit %in% c("R-perm-001", "R-perm-002"), ]
    cs <- do.call(rbind, lapply(1:2, function(i) { r <- dr[dr$unit == sprintf("R-perm-%03d", i), ]; s <- stored[stored$perm == i, ]; c(compare_row(r, s), stored = s$n_bh_sig, got = r$n_bh_sig) }))
    add_check("smoke: the default test reproduces the stored rows of permutations 1 and 2", all(cs[, 1:4] == 1), paste(cs[, "got"], "vs stored", cs[, "stored"], collapse = "; "))
    w <- u[u$test == "default" & u$unit == "S-wrongseed-001", ]; cw <- compare_row(w, stored[stored$perm == 1L, ])
    add_check("smoke: a deliberately wrong seed is reported as a mismatch, not a missing row (failure path)", nrow(w) == 1L && !all(cw), paste("wrong-seed", w$n_bh_sig, "vs stored", stored$n_bh_sig[1L]))
    # (b) the three other tests reproduce KIT-362's stored rows of permutations 1 and 2
    for (arm in c("wilcoxon", "A3", "A4a")) {
        t <- names(TESTS)[TESTS == arm]
        ok <- vapply(1:2, function(i) { r <- u[u$test == t & u$unit == sprintf("R-perm-%03d", i), ]; s <- stored_other[stored_other$arm == arm & stored_other$perm == i, ]; nrow(r) == 1L && nrow(s) == 1L && all(compare_row(r, s)) }, NA)
        add_check(paste("smoke:", t, "reproduces KIT-362's stored rows of permutations 1 and 2"), all(ok), paste(ok, collapse = "/"))
    }
    ex <- unique(u$unit[u$unit != "S-wrongseed-001"]); nt <- table(u$unit)
    add_check("smoke: all four tests write one row per unit with the unit id and the seed", all(nt == 4L) && !anyNA(u$unit) && !anyNA(u$seed_perm) && length(nt) == 3L, paste(names(nt), nt, collapse = " "))
    acc_flush()
}

do_error_unit <- function() {
    u <- unit_perm(1L, "E-error-001"); u$cnt[1L, 1L] <- -1   # a negative count: the filter refuses it
    process_unit(u, "E")
    ux <- do.call(rbind, ACC$units); ux <- ux[ux$unit == "E-error-001", ]
    add_check("the deliberately failing unit writes one error row per test, not a missing row", nrow(ux) == length(tests_for(u$group)) && all(startsWith(ux$status, "error: ")), paste(ux$test, collapse = ","))
}

do_repro100 <- function() {
    rows <- list()
    for (i in 1:100) {
        if (over_limit()) { add_check("reproduction of the first 100 permutations stopped at the ceiling", FALSE, paste("at", i)); break }
        r <- default_row(unit_k347_perm(i)); s <- stored[stored$perm == i, ]
        cmp <- if (identical(r$status, "ok")) compare_row(r, s) else c(n_tested = FALSE, n_bh_sig = FALSE, share_p05 = FALSE, top20 = FALSE)
        rows[[i]] <- data.frame(perm = i, status = r$status, stored_n_bh_sig = s$n_bh_sig, n_bh_sig = if (is.null(r$n_bh_sig)) NA_integer_ else r$n_bh_sig, t(cmp), all_equal = all(cmp), secs = r$secs, row.names = NULL)
        if (i %% 20L == 0L) { wr(do.call(rbind, rows), "reproduction-100.tsv"); cat("reproduction", i, "\n") }
    }
    cmp <- do.call(rbind, rows); wr(cmp, "reproduction-100.tsv")
    add_check("reproduction: the default test reproduces the stored counts of the first 100 permutations exactly (83 of 100 with a discovery)",
        nrow(cmp) == 100L && all(cmp$all_equal) && sum(cmp$n_bh_sig > 0, na.rm = TRUE) == 83L, paste(sum(cmp$all_equal), "of", nrow(cmp), "equal;", sum(cmp$n_bh_sig > 0, na.rm = TRUE), "with a discovery; stored", sum(stored$n_bh_sig > 0)))
}

do_curve_repro <- function() {
    rows <- list(); k <- 0L
    for (n in c(3L, 6L, 10L, 20L)) for (i in 1:100) {
        if (over_limit()) { add_check("reproduction of the KIT-347 curve draws stopped at the ceiling", FALSE, paste("at n", n, "draw", i)); wr(do.call(rbind, rows), "reproduction-curve.tsv"); return(invisible()) }
        s <- curve_stored[curve_stored$n == n & curve_stored$index == i, ]; u <- unit_curve(n, i)
        r <- default_row(u); k <- k + 1L
        rows[[k]] <- data.frame(n = n, index = i, seed_stored = s$seed, seed_here = u$seed_draw, stored_n_tested = s$n_tested, stored_n_bh_sig = s$n_bh_sig,
            n_tested = if (is.null(r$n_tested)) NA_integer_ else r$n_tested, n_bh_sig = if (is.null(r$n_bh_sig)) NA_integer_ else r$n_bh_sig, status = r$status, secs = r$secs)
        if (k %% 50L == 0L) { wr(do.call(rbind, rows), "reproduction-curve.tsv"); cat("curve reproduction", k, "\n") }
    }
    cmp <- do.call(rbind, rows); wr(cmp, "reproduction-curve.tsv")
    add_check("reproduction: the KIT-347 curve draws use KIT-347's stored seeds (400)", nrow(cmp) == 400L && all(cmp$seed_stored == cmp$seed_here))
    add_check("reproduction: the default test reproduces the stored n_bh_sig and n_tested of every curve draw exactly (400)",
        all(cmp$status == "ok") && all(cmp$n_bh_sig == cmp$stored_n_bh_sig) && all(cmp$n_tested == cmp$stored_n_tested), paste(sum(cmp$n_bh_sig == cmp$stored_n_bh_sig, na.rm = TRUE), "of", nrow(cmp), "equal"))
    # the full-size real-label count
    f <- default_row(unit_curve(0L, 1L))
    add_check("reproduction: the full-size real-label count is 6,987 of 12,934", identical(f$status, "ok") && f$n_bh_sig == 6987L && f$n_tested == 12934L, paste(f$n_bh_sig, "of", f$n_tested))
}

# --- the lifecycle cells ----------------------------------------------------------------------------------------------------------------
LIFECYCLE_SPEC <- "A:0:1-2,B:6:1-1,B:10:1-1,B:20:1-1,B:50:1-1,C:0:1-1,C:3:1-1,C:6:1-1,C:10:1-1,C:20:1-1,D:21:1-1,D:6:1-1,D:10:1-1"
do_cells_checks <- function() {
    u <- do.call(rbind, ACC$units); u <- u[u$part %in% c("A", "B", "C", "D"), ]
    # one row per unit, test and variant, with the unit id and seeds
    key <- paste(u$unit, u$variant, u$test)
    add_check("cells: all four tests write one row per unit and variant with the unit id and the seeds (rank only from 8 per group)", !anyDuplicated(key) && !anyNA(u$unit) &&
        all(!is.na(u$seed_perm) | !is.na(u$seed_draw) | u$unit == "C-n00-full-001") && all(u$test[u$n_per_group < 8L] != "rank") && all(vapply(split(u, paste(u$unit, u$variant)), function(x) nrow(x) == (if (min(x$n_per_group) >= 8L) 4L else 3L), NA)),
        paste(nrow(u), "rows,", length(unique(u$unit)), "units"))
    add_check("cells: every row is ok (a failure here is an instrument defect)", all(u$status == "ok"), paste(unique(u$status), collapse = " | "))
    th <- do.call(rbind, ACC$thin)
    per <- th[!duplicated(th$unit), ]
    add_check("thinning: the declared difference is added to about 10% of the genes that pass the filter, half up and half down", nrow(per) == 4L && all(per$n_changed == round(0.1 * per$n_eligible)) &&
        all(abs(per$n_up - per$n_down) <= 1L), paste(per$unit, per$n_changed, "of", per$n_eligible, "up", per$n_up, collapse = "; "))
    add_check("thinning: the realised fold changes are recorded (pooled per declared 1.25, 1.5, 2, within 10% of the declared)", all(is.finite(th$pooled_realised_fc)) && all(abs(th$pooled_realised_fc / th$fc - 1) < 0.10),
        paste(round(th$pooled_realised_fc, 3), collapse = " "))
    cv <- do.call(rbind, ACC$curve)
    add_check("part C rows: calls per test, in common, default-test only and the flagged ones are written for every unit", nrow(cv) == 5L && all(is.finite(cv$n_common)) && all(cv$n_default_only >= 0L) && all(cv$n_default_only_flag <= cv$n_default_only),
        paste(cv$unit, cv$n_common, cv$n_default_only, cv$n_default_only_flag, collapse = "; "))
    g <- do.call(rbind, ACC$grp)
    add_check("part A and D rows: share-group and decile counts are written (no unmatched genes in A beyond the permutation's filter)", nrow(g) > 0L && all(g$rej05 <= g$n_genes), paste(nrow(g), "group rows"))
    if (!is.null(YEAST)) add_check("yeast: exactly 42 wild-type replicates remain after matching on WT_repNN; a 21-against-21 split is made", ncol(YEAST$counts) == 42L && length(YEAST$members) == 42L &&
        { s <- unit_yeast(21L, 1L); sum(s$group == "ICU") == 21L && sum(s$group == "nonICU") == 21L }, paste(ncol(YEAST$counts), "replicates,", nrow(YEAST$counts), "genes"))
}

#' The counted run's runner-hours from the lifecycle's measured times (x 1.10): compute from the mean unit time of each cell, the check job from the
#' measured smoke and reproduction stages, one set-up per job.
do_projection <- function() {
    us <- do.call(rbind, ACC$secs); sec <- vapply(split(us$secs, us$cell), mean, 0)
    cell <- function(cl, n) { v <- unname(sec[cl]); if (is.na(v)) NA_real_ else v * n }
    st <- do.call(rbind, STAGE); stage_s <- setNames(st$secs, st$stage)
    jobs <- list(check = sum(stage_s[intersect(c("smoke", "repro100", "curve"), names(stage_s))]), A1 = cell("A:0", 100), A2 = cell("A:0", 100), B6 = cell("B:6", 100), B10 = cell("B:10", 100),
        B20 = cell("B:20", 100), B50 = cell("B:50", 100), C = cell("C:0", 1) + sum(vapply(c(3, 6, 10, 20), function(n) cell(paste0("C:", n), 100), 0)),
        D = sum(vapply(c("D:21", "D:6", "D:10"), function(cl) cell(cl, 100), 0)))
    pj <- data.frame(job = names(jobs), compute_s = round(unlist(jobs), 0), setup_s = SETUP_S, row.names = NULL)
    pj$hours_x1.10 <- round((pj$compute_s + pj$setup_s) * 1.10 / 3600, 2)
    tot <- data.frame(job = "TOTAL (runner-hours, x 1.10; the prefetch job is not included)", compute_s = sum(pj$compute_s), setup_s = sum(pj$setup_s), hours_x1.10 = round(sum(pj$hours_x1.10), 2))
    wr(rbind(pj, tot), "projection.tsv")
    cs <- aggregate(secs ~ part + cell, us, mean); wr(cs, "cell-timings.tsv")
    ts <- do.call(rbind, ACC$units); ts <- ts[ts$status == "ok" & ts$part %in% c("A", "B", "C", "D"), ]
    wr(aggregate(secs ~ part + n_per_group + variant + test, ts, mean), "test-timings.tsv")
    print(rbind(pj, tot))
}

finish <- function() {
    acc_flush()
    ck <- do.call(rbind, CHK); wr(ck, "checks.tsv")
    if (length(STAGE)) wr(do.call(rbind, STAGE), "stages.tsv")
    cat("checks:", sum(ck$ok), "ok of", nrow(ck), "; failed:", paste(ck$check[!ck$ok], collapse = " | "), "\n")
    cat("driver elapsed", round(proc.time()[["elapsed"]] - T_START), "s; job elapsed about", round(SETUP_S + proc.time()[["elapsed"]] - T_START), "s\n")
    quit(status = if (all(ck$ok)) 0L else 1L)
}

# =============================================================================================================================
if (mode == "lifecycle") {
    YEAST <- load_yeast()
    wr(data.frame(gene = YEAST$static$gene, max_share = YEAST$static$max_share, sg = YEAST$static$sg), "D-static.tsv")
    stage("selftest", do_selftest)
    stage("smoke", do_smoke)
    stage("error_unit", do_error_unit)
    stage("cells", function() run_spec(parse_spec(LIFECYCLE_SPEC)))
    do_cells_checks()
    stage("repro100", do_repro100)
    stage("curve", do_curve_repro)
    do_projection()
    finish()
}
if (mode == "check") {
    stage("selftest", do_selftest); stage("smoke", do_smoke); stage("repro100", do_repro100); stage("curve", do_curve_repro)
    finish()
}
if (mode == "run") {
    spec <- parse_spec(a$spec)
    if (any(vapply(spec, function(s) s$part == "D", NA))) { YEAST <- load_yeast(); wr(data.frame(gene = YEAST$static$gene, max_share = YEAST$static$max_share, sg = YEAST$static$sg), "D-static.tsv") }
    stage("selftest", do_selftest)
    ok <- NULL; stage("units", function() ok <<- run_spec(spec))
    add_check("the job ran every unit of its spec before the ceiling", isTRUE(ok))
    u <- do.call(rbind, ACC$units)
    add_check("every unit wrote its rows (no unit missing)", !is.null(u) && !anyNA(u$unit), paste(length(unique(u$unit)), "units,", nrow(u), "rows,", sum(!u$status == "ok"), "not ok"))
    finish()
}
stop406("unknown mode ", mode)
