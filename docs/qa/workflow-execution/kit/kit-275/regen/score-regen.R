# KIT-275 revision 2.2 (R3, VAL-406): the scorer of the regenerated pairs. Evidence code under docs/qa; base R and stats only (sources regen-core.R). Tables are read as TEXT.
# Usage:
#   Rscript score-regen.R <r2.1 dir> <regen dir> <out dir>        the scoring: the identity gate FIRST (R3.3), then B, B' and pi, opened once
#   Rscript score-regen.R --blind <pairs dir> <out dir> <job>      the rehearsal's blind mode: parse, coverage and bookkeeping counts; every B, B', pi estimand NA, none written
# <r2.1 dir>: r2.1's committed outputs (results-r2: the 38 jobs' rows and checks, library.tsv, score/ with cells.tsv). <regen dir>: the regeneration's committed outputs (one
# directory per job, each with rows/, pairs/, checks-*.tsv and library.tsv). Environment: K275_G1 (the G1 table, required by r2.1's scorer in the cell-level gate),
# K275_BOOT_B (r2.1's default 10,000), K275_LIBRARY_SHA16 (default 2fd05f08978203eb, r2.1's library.tsv).
# The gate: per regenerated data set and journey every row column but `seconds` and `warnings` equal to r2.1's committed row (the two LX rows included); the pair rows' tested
# sets tie to the gated rows; every unit's own checks pass; `library.tsv` equals r2.1's; and r2.1's own scorer, run on r2.1's rows with the regenerated rows substituted,
# reproduces r2.1's cells.tsv and decision.tsv. ANY difference voids: no B, B' or pi cell is written (a mismatch of the library is an environment defect, reported as such).
options(warnPartialMatchDollar = TRUE)
globalCallingHandlers(warning = function(w) {
    if (grepl("partial match of", tolower(conditionMessage(w)), fixed = TRUE)) stop(paste("partial-match guard:", conditionMessage(w)), call. = FALSE)
})
args <- commandArgs(TRUE)
score_file <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
regen_dir_scripts <- dirname(score_file)
kit_dir <- dirname(regen_dir_scripts)
source(file.path(regen_dir_scripts, "regen-core.R"), local = FALSE)
readText <- function(path) utils::read.delim(path, stringsAsFactors = FALSE, colClasses = "character", na.strings = "NA")
writeTsv <- function(x, path) utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
sha256 <- function(f) strsplit(system2("sha256sum", shQuote(f), stdout = TRUE), " ")[[1L]][[1L]]
readGz <- function(files) if (length(files)) do.call(rbind, lapply(files, function(f) readText(gzfile(f)))) else NULL
PAIR_ROWS <- list(LM2 = c("V1a|LM2", "VD|LM1"), GK2 = c("V1a|GK2", "VD|GK1"), LX = c("V1a|LX", "VD|LX"), LG2 = c("V1a|LG2", "VD|LG1"))
TIER_OF_PAIR <- c(LM2 = "D", GK2 = "D", LX = "D", LG2 = "K")
EXPECTED_KEYS <- list(D = c("V1a|LM2", "V1a|GK2", "VD|LM1", "VD|GK1", "V1a|LX", "VD|LX"), K = c("V1a|LG2", "VD|LG1"))
DATA_SETS <- c(D = 200L, K = 100L)
rowKeys <- function(x) paste(x$version, x$arm, sep = "|")

# ---- the blind mode (the rehearsal) ------------------------------------------------------------------------------------------------------------------------
if (identical(args[[1L]], "--blind")) {
    stopifnot(length(args) == 4L)
    pairs_dir <- args[[2L]]
    out_dir <- args[[3L]]
    job <- args[[4L]]
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    files <- c(list.files(pairs_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE), list.files(pairs_dir, pattern = "^part-.*\\.tsv$", full.names = TRUE, recursive = TRUE))
    pairs <- do.call(rbind, lapply(files, function(f) readText(if (grepl("\\.gz$", f)) gzfile(f) else f)))
    if (is.null(pairs) || !nrow(pairs)) stop("score-regen blind: no pair rows")
    need <- c("tier", "design", "r", "pair", PAIR_FIELDS)
    if (!all(need %in% names(pairs))) stop("score-regen blind: columns missing: ", paste(setdiff(need, names(pairs)), collapse = ","))
    by <- split(pairs, paste(pairs$tier, pairs$design, pairs$pair))
    out <- do.call(rbind, lapply(by, function(x) data.frame(item = paste("coverage", x$tier[[1L]], x$design[[1L]], x$pair[[1L]]),
        value = sprintf("%d pair rows, %d valid, %d invalid; |S| between %s and %s; reasons: %s", nrow(x), sum(x$valid == "TRUE"), sum(x$valid != "TRUE"),
            suppressWarnings(min(num(x$nS), na.rm = TRUE)), suppressWarnings(max(num(x$nS), na.rm = TRUE)), paste(sort(unique(x$reason)), collapse = "/")),
        pass = any(x$valid == "TRUE"), stringsAsFactors = FALSE)))
    out <- rbind(data.frame(item = "parse", value = sprintf("%d pair rows, %d columns, %d files", nrow(pairs), ncol(pairs), length(files)), pass = TRUE, stringsAsFactors = FALSE), out,
        data.frame(item = "estimands", value = "none written: every B, B', pi estimand is NA in the blind mode", pass = TRUE, stringsAsFactors = FALSE))
    writeTsv(out, file.path(out_dir, sprintf("scorer-%s.tsv", job)))
    quit(save = "no", status = 0L)
}

# ---- the scoring ---------------------------------------------------------------------------------------------------------------------------------------------------
stopifnot(length(args) == 3L)
r21_dir <- args[[1L]]
regen_dir <- args[[2L]]
out_dir <- args[[3L]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
gate <- list()
addGate <- function(item, unit, detail, pass) gate[[length(gate) + 1L]] <<- data.frame(item = item, unit = unit, detail = oneLine0(detail), pass = isTRUE(pass), stringsAsFactors = FALSE)
oneLine0 <- function(x, n = 300L) substr(gsub("[\r\n\t]+", " ", paste(x, collapse = " ")), 1L, n)
finish <- function(gate_ok, cells) {
    g <- do.call(rbind, gate)
    writeTsv(g, file.path(out_dir, "regen-gate.tsv"))
    if (!is.null(cells)) writeTsv(cells, file.path(out_dir, "regen-cells.tsv"))
    cat(sprintf("K275 regen scoring: gate %s (%d items, %d failing); %s\n", if (gate_ok) "PASSED" else "FAILED", nrow(g), sum(!g$pass), if (is.null(cells)) "NO B, B' or pi cell written" else sprintf("%d cells written", nrow(cells))))
    quit(save = "no", status = if (gate_ok) 0L else 1L)
}

# 1. the environment (Q3-3): library.tsv of every regeneration job equals r2.1's
lib_ref <- Sys.getenv("K275_LIBRARY_SHA16", "2fd05f08978203eb")
libs <- list.files(regen_dir, pattern = "^library\\.tsv$", recursive = TRUE, full.names = TRUE)
for (f in libs) addGate("library", basename(dirname(f)), paste("sha256", substr(sha256(f), 1L, 16L)), startsWith(sha256(f), lib_ref))
addGate("library", "all", sprintf("%d library.tsv files found", length(libs)), length(libs) > 0L)
if (!all(vapply(gate, function(x) x$pass, logical(1L)))) {
    addGate("environment", "all", "library.tsv differs from r2.1's: an environment defect, not a void of a result; stop before any request", FALSE)
    finish(FALSE, NULL)
}

# 2. the regenerated journey rows against r2.1's committed rows (R3.3)
r21_rows_files <- list.files(r21_dir, pattern = "^[A-Z]+-D[346]-[0-9]+-[0-9]+\\.tsv\\.gz$", recursive = TRUE, full.names = TRUE)
r21_rows_files <- r21_rows_files[grepl("/rows/", r21_rows_files, fixed = TRUE) & !grepl("/score/", r21_rows_files, fixed = TRUE)]
new_rows_files <- list.files(regen_dir, pattern = "^[DK]-D[346]-[0-9]+-[0-9]+\\.tsv\\.gz$", recursive = TRUE, full.names = TRUE)
new_rows_files <- new_rows_files[grepl("/rows/", new_rows_files, fixed = TRUE)]
pair_files <- list.files(regen_dir, pattern = "^[DK]-D[346]-[0-9]+-[0-9]+\\.tsv\\.gz$", recursive = TRUE, full.names = TRUE)
pair_files <- pair_files[grepl("/pairs/", pair_files, fixed = TRUE)]
old_all <- readGz(r21_rows_files)
new_all <- readGz(new_rows_files)
pairs <- readGz(pair_files)
if (is.null(old_all) || is.null(new_all) || is.null(pairs)) { addGate("inputs", "all", "r2.1's rows, the regenerated rows or the pair rows are missing", FALSE); finish(FALSE, NULL) }
new_all <- new_all[new_all$arm != "unit", , drop = FALSE]
# audit item 1: a duplicate journey key (in either set of rows) or a duplicate pair key is a named stop, before anything is compared
dup_new <- duplicateKeys(new_all, ROW_KEY)
dup_old <- duplicateKeys(old_all, ROW_KEY)
dup_pair <- duplicateKeys(pairs, c("tier", "design", "r", "pair"))
addGate("duplicate_keys", "regenerated journey rows", sprintf("%d duplicated keys; first: %s", length(dup_new), paste(utils::head(dup_new, 3L), collapse = " ; ")), !length(dup_new))
addGate("duplicate_keys", "r2.1's journey rows", sprintf("%d duplicated keys; first: %s", length(dup_old), paste(utils::head(dup_old, 3L), collapse = " ; ")), !length(dup_old))
addGate("duplicate_keys", "pair rows", sprintf("%d duplicated keys; first: %s", length(dup_pair), paste(utils::head(dup_pair, 3L), collapse = " ; ")), !length(dup_pair))
if (length(dup_new) || length(dup_old) || length(dup_pair)) finish(FALSE, NULL)
warn_rows <- list()
for (tier in c("D", "K")) for (design in DESIGNS) {
    rs <- 2000L + seq_len(DATA_SETS[[tier]])
    n <- new_all[new_all$tier == tier & new_all$design == design, , drop = FALSE]
    o <- old_all[old_all$tier == tier & old_all$design == design & old_all$r %in% as.character(rs) & rowKeys(old_all) %in% EXPECTED_KEYS[[tier]], , drop = FALSE]
    g <- gateCompare(n, o)
    # every data set of the range must be regenerated (a missing journey is "missing")
    have <- unique(n$r)
    addGate("rows", paste(tier, design), sprintf("%d data sets regenerated of %d; %d journey rows compared; %d not equal", length(have), length(rs), nrow(g), sum(g$status != "equal")),
        gatePasses(g) && length(have) == length(rs) && nrow(g) == length(rs) * length(EXPECTED_KEYS[[tier]]))
    bad <- g[g$status != "equal", , drop = FALSE]
    for (i in seq_len(min(nrow(bad), 20L))) addGate("rows_detail", bad$key[[i]], paste(bad$status[[i]], bad$differing[[i]]), FALSE)
    warn_rows[[length(warn_rows) + 1L]] <- data.frame(tier = tier, design = design, key = g$key, warnings_regenerated = g$warn_new, warnings_committed = g$warn_old, stringsAsFactors = FALSE)
}
writeTsv(do.call(rbind, warn_rows), file.path(out_dir, "regen-warnings.tsv"))   # printed per journey, not gated (Q3-1)

# 3. the tie-in: the pair rows' tested counts and signatures equal the gated journey rows'
for (pair in names(PAIR_ROWS)) {
    tier <- TIER_OF_PAIR[[pair]]
    pr <- pairs[pairs$pair == pair & pairs$tier == tier, , drop = FALSE]
    bad <- 0L
    for (i in seq_len(nrow(pr))) {
        ref <- new_all[new_all$tier == tier & new_all$design == pr$design[[i]] & new_all$r == pr$r[[i]], , drop = FALSE]
        kp <- strsplit(PAIR_ROWS[[pair]], "|", fixed = TRUE)
        rp <- ref[ref$version == kp[[1L]][[1L]] & ref$arm == kp[[1L]][[2L]], , drop = FALSE]
        rq <- ref[ref$version == kp[[2L]][[1L]] & ref$arm == kp[[2L]][[2L]], , drop = FALSE]
        if (nrow(rp) != 1L || nrow(rq) != 1L || !identical(pr$nT_P[[i]], rp$n_tested_y[[1L]]) || !identical(pr$nT_Q[[i]], rq$n_tested_y[[1L]]) ||
            !identical(pr$sigT_P[[i]], rp$tested_sig_y[[1L]]) || !identical(pr$sigT_Q[[i]], rq$tested_sig_y[[1L]])) bad <- bad + 1L
    }
    addGate("tie_in", pair, sprintf("%d pair rows, %d not tied to the gated rows' n_tested_y and tested_sig_y", nrow(pr), bad), bad == 0L && nrow(pr) == DATA_SETS[[tier]] * length(DESIGNS))
}

# 4. every unit's own checks (the in-unit gate, the tie-in, S's bounds)
chk_files <- list.files(regen_dir, pattern = "^checks-.*\\.tsv$", recursive = TRUE, full.names = TRUE)
chk_files <- chk_files[!grepl("/progress/", chk_files, fixed = TRUE)]
chk <- do.call(rbind, lapply(chk_files, readText))
failing <- if (is.null(chk)) NULL else chk[chk$pass != "TRUE", , drop = FALSE]
addGate("unit_checks", "all", sprintf("%d check rows in %d job files, %d failing", if (is.null(chk)) 0L else nrow(chk), length(chk_files), if (is.null(failing)) NA_integer_ else nrow(failing)),
    !is.null(chk) && nrow(failing) == 0L)

# 5. the cell-level gate: r2.1's own scorer, on r2.1's rows with the regenerated rows substituted, must reproduce r2.1's cells.tsv and decision.tsv
hyb <- file.path(tempdir(), "hybrid")
dir.create(hyb, recursive = TRUE, showWarnings = FALSE)
keep <- c(list.files(r21_dir, pattern = "\\.tsv\\.gz$", recursive = TRUE, full.names = TRUE), list.files(r21_dir, pattern = "^part-.*\\.tsv$", recursive = TRUE, full.names = TRUE),
    list.files(r21_dir, pattern = "^checks-.*\\.tsv$", recursive = TRUE, full.names = TRUE))
keep <- keep[!grepl("/(score|interim)/", keep)]
rel <- sub(paste0("^", normalizePath(r21_dir), "/?"), "", normalizePath(keep))
substituted <- 0L
new_key <- paste(new_all$tier, new_all$design, new_all$r, new_all$version, new_all$arm, sep = "|")
for (i in seq_along(keep)) {
    target <- file.path(hyb, rel[[i]])
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    if (grepl("\\.tsv\\.gz$", keep[[i]])) {
        x <- readText(gzfile(keep[[i]]))
        k <- paste(x$tier, x$design, x$r, x$version, x$arm, sep = "|")
        hit <- which(k %in% new_key)
        for (h in hit) {
            m <- match(k[[h]], new_key)
            for (cn in intersect(names(x), names(new_all))) x[[cn]][[h]] <- new_all[[cn]][[m]]
            substituted <- substituted + 1L
        }
        con <- gzfile(target, "w")
        writeTsv(x, con)
        close(con)
    } else file.copy(keep[[i]], target, overwrite = TRUE)
}
hyb_out <- file.path(tempdir(), "hybrid-score")
run <- system2("Rscript", c(shQuote(file.path(kit_dir, "score-k275.R")), shQuote(hyb), shQuote(hyb_out)), stdout = FALSE, stderr = FALSE)
r21_cells <- file.path(r21_dir, "score", "scripts", "1", "out", "cells.tsv")
r21_decision <- file.path(r21_dir, "score", "scripts", "1", "out", "decision.tsv")
same <- function(a, b) file.exists(a) && file.exists(b) && identical(readText(a), readText(b))
addGate("cell_level", "r2.1's scorer on the substituted rows", sprintf("%d rows substituted; scorer exit %d; cells.tsv equal %s; decision.tsv equal %s", substituted, run,
    same(file.path(hyb_out, "cells.tsv"), r21_cells), same(file.path(hyb_out, "decision.tsv"), r21_decision)),
    run == 0L && substituted > 0L && same(file.path(hyb_out, "cells.tsv"), r21_cells) && same(file.path(hyb_out, "decision.tsv"), r21_decision))

# 6. the verdict: ANY difference voids; only then are B, B' and pi opened (once)
gate_ok <- all(vapply(gate, function(x) x$pass, logical(1L)))
if (!gate_ok) finish(FALSE, NULL)
pairs$r <- as.character(as.integer(pairs$r) - 2000L)   # data set index 1..R (r2.1's bootstrap streams)
cells <- regenCells(pairs, TRUE)
# the counts beside the cells (bookkeeping): valid pairs and reasons, |S| range, by cell
counts <- do.call(rbind, lapply(split(pairs, paste(pairs$tier, pairs$design, pairs$pair)), function(x) data.frame(tier = x$tier[[1L]], design = x$design[[1L]], pair = x$pair[[1L]],
    pairs = nrow(x), valid = sum(x$valid == "TRUE"), invalid = sum(x$valid != "TRUE"), reasons = paste(sort(unique(x$reason)), collapse = "/"), nS_min = min(num(x$nS), na.rm = TRUE),
    nS_median = stats::median(num(x$nS), na.rm = TRUE), nS_max = max(num(x$nS), na.rm = TRUE), nT_P_median = stats::median(num(x$nT_P), na.rm = TRUE),
    nT_Q_median = stats::median(num(x$nT_Q), na.rm = TRUE), stringsAsFactors = FALSE)))
writeTsv(counts, file.path(out_dir, "regen-counts.tsv"))
finish(TRUE, cells)
