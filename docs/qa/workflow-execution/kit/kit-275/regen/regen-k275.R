# KIT-275 revision 2.2 (R3, VAL-406): the regeneration of the paired journeys with the sums over the features tested in both. A measurement's runner; evidence code under
# docs/qa: no package code. It SOURCES sim-k275.R (r2.1, SHA-256 first 16 hex d972252dee0bb81a, unchanged: its hash is checked below) as a library and re-uses its
# generator, plant, versions, requests, `runArm` and `journeyRow` exactly as r2.1's `runUnit` did, so that no journey's analysis or row changes (R3.2). Why a new script and
# not a mode of sim-k275.R: the sim stays at its audited and counted hash, so e0-r3 shows an empty diff for it and the identity gate is a comparison of the same code;
# the additions are this file and regen-core.R.
#
# Usage:
#   Rscript regen-k275.R <tier> <design> <first> <last> <out dir>      the counted job: tier D (r 2001 to 2200) or K (2001 to 2100), one design
#   Rscript regen-k275.R --rehearsal <out dir>                         R3-L1 (blind): every row, pair and estimand stays under tempdir(); only checks, counts and verdicts are written
#   Rscript regen-k275.R --unit <kind> <tier> <design> <r> <rds>       one data set (child process); kind `pair` (the regenerated subset) or `full` (r2.1's unit, rehearsal only)
# Environment: K275_WORKERS (4); K275_REGEN_JOB (job name); K275_REGEN_DECLARATION (its SHA-256 goes to the provenance); K275_R21_DIR (r2.1's committed outputs,
#   default docs/qa/workflow-execution/kit/kit-275/results-r2); K275_BOUND_COMMIT (sim's).
# A unit of tier D runs V1a LM2, V1a GK2, VD LM1, VD GK1 and the LX rows of V1a (from GK2) and of VD (from GK1); a unit of tier K runs V1a LG2 and VD LG1. It writes the
# journeys' rows (their schema), one PAIR row per pair, and the checks of the identity gate against r2.1's committed rows where those exist (R3.3).

regen_file <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
regen_dir <- dirname(regen_file)
kit_dir <- dirname(regen_dir)
sim_file <- file.path(kit_dir, "sim-k275.R")
SIM_SHA16 <- "d972252dee0bb81a"   # r2.1's counted sim-k275.R (declaration-r2.md section 1)
sim_sha <- strsplit(system2("sha256sum", shQuote(sim_file), stdout = TRUE), " ")[[1L]][[1L]]
if (!startsWith(sim_sha, SIM_SHA16)) stop("K275REGEN: sim-k275.R is not the counted script (SHA-256 ", sim_sha, ")")
options(k275.library = TRUE)
source(sim_file, local = FALSE)
source(file.path(regen_dir, "regen-core.R"), local = FALSE)
R21_DIR <- Sys.getenv("K275_R21_DIR", "docs/qa/workflow-execution/kit/kit-275/results-r2")
REGEN_PLAN <- list(D = list(c("V1a", "LM2"), c("V1a", "GK2"), c("VD", "LM1"), c("VD", "GK1")), K = list(c("V1a", "LG2"), c("VD", "LG1")))
REGEN_PAIRS <- list(D = list(c("LM2", "V1a LM2", "VD LM1"), c("GK2", "V1a GK2", "VD GK1"), c("LX", "V1a LX", "VD LX")), K = list(c("LG2", "V1a LG2", "VD LG1")))
EXPECTED_KEYS <- list(D = c("V1a|LM2", "V1a|GK2", "VD|LM1", "VD|GK1", "V1a|LX", "VD|LX"), K = c("V1a|LG2", "VD|LG1"))   # the journeys and the two LX rows the gate covers
PAIR_COLUMNS <- c("tier", "design", "r", "pair", PAIR_FIELDS)

# ---- the per-feature reads (copies of lines of sim-k275.R, kept per feature instead of summed) --------------------------------------------------------------
#' COPY of `unmoderatedReading` (sim-k275.R): the same fit per feature, returning the per-feature variances (named; NA where undefined) instead of their sum.
unmoderatedVector <- function(M, design, features, W = NULL) {
    if (is.null(M)) return(stats::setNames(numeric(), character()))
    samples <- intersect(colnames(M), design$Run)
    group <- factor(design$group[match(samples, design$Run)], levels = c("A", "B"))
    X <- stats::model.matrix(~ 0 + group)
    dimnames(X) <- list(samples, c("A", "B"))
    cc <- c(-1, 1)
    if (!is.null(W)) {
        X <- cbind(X, W[samples, , drop = FALSE])
        cc <- c(cc, rep(0, ncol(W)))
    }
    features <- intersect(features, rownames(M))
    v <- rep(NA_real_, length(features))
    for (i in seq_along(features)) {
        y <- M[features[[i]], samples]
        ok <- is.finite(y)
        Xo <- X[ok, , drop = FALSE]
        if (sum(ok) <= ncol(Xo)) next
        fit <- stats::lm.fit(Xo, y[ok])
        if (fit$rank < ncol(Xo)) next
        df <- sum(ok) - fit$rank
        v[[i]] <- sum(fit$residuals^2) / df * drop(crossprod(cc, solve(crossprod(Xo), cc)))
    }
    stats::setNames(v, features)
}
#' The Y assay's table of a journey (journeyRow's `daFamily(j, Y_ASSAY)`), reduced to the columns the pair needs; NULL when the journey has none.
journeyTable <- function(j) {
    d <- daFamily(j, Y_ASSAY)
    if (is.null(d) || !nrow(d)) return(NULL)
    data.frame(feature = as.character(d$feature), logFC = d$logFC, t = d$t, p = d$p, stringsAsFactors = FALSE)
}
#' The per-feature unmoderated variances of a journey, on the matrix and the model journeyRow reads (the removed samples masked; W for a declared arm).
journeyVariances <- function(j, sim, arm, tbl) {
    ruv <- TRUE
    mat <- if (isTRUE(ruv) && !isDeclared(arm)) j[["m_out"]][[Y_ASSAY]] else j[["m_in"]][[Y_ASSAY]]
    removed <- j[["corr_removed"]]
    if (!is.null(mat) && !is.null(removed)) mat[, intersect(removed[[Y_ASSAY]], colnames(mat))] <- NA_real_
    w <- if (isDeclared(arm)) j[["ruv_factors"]][[Y_ASSAY]][["W"]] else NULL
    unmoderatedVector(mat, sim$design, tbl$feature[is.finite(tbl$p)], w)
}
#' COPY of the fit of `lxRow` (sim-k275.R), keeping the table (lxRow reduces it to sums): the legacy test on a declared journey's corrected matrix; list(table, v) or NULL.
lxTable <- function(j, sim) {
    m <- j[["m_out"]][[Y_ASSAY]]
    if (is.null(m)) return(NULL)
    result <- tryCatch({
        fit <- quiet(fitLipidDaAssayModel(m, as.data.frame(sim$design), "~ 0 + group", "Run"))
        tab <- quiet(applyLipidDaContrasts(fit, "groupB-groupA", NA, TRUE, TRUE))$results[["groupB-groupA"]]
        data.frame(assay = Y_ASSAY, feature = rownames(tab), logFC = tab$logFC, t = tab$t, p = tab$P.Value, q = tab$fdr_qvalue, stringsAsFactors = FALSE)
    }, error = function(e) e)
    if (inherits(result, "error")) return(NULL)
    dy <- result[startsWith(result$feature, "F"), , drop = FALSE]
    list(table = data.frame(feature = as.character(dy$feature), logFC = dy$logFC, t = dy$t, p = dy$p, stringsAsFactors = FALSE),
        v = unmoderatedVector(m, sim$design, dy$feature[is.finite(dy$p)], NULL))
}

# ---- r2.1's committed rows --------------------------------------------------------------------------------------------------------------------------------------------
committed_cache <- new.env()
#' r2.1's committed journey rows of one tier and design (all jobs), read as text; NULL when none exist (the rehearsal's own data sets).
committedRows <- function(tier, design) {
    key <- paste(tier, design)
    if (!is.null(committed_cache[[key]])) return(committed_cache[[key]])
    files <- list.files(R21_DIR, pattern = sprintf("^%s-%s-[0-9]+-[0-9]+\\.tsv\\.gz$", tier, design), recursive = TRUE, full.names = TRUE)
    out <- if (length(files)) do.call(rbind, lapply(files, function(f) readText(gzfile(f)))) else NULL
    committed_cache[[key]] <- if (is.null(out)) FALSE else out
    committed_cache[[key]]
}
rowKeys <- function(x) paste(x$version, x$arm, sep = "|")

# ---- one data set: the regenerated subset ---------------------------------------------------------------------------------------------------------------------------
pairFrame <- function(tier, design, r, pair, row) {
    out <- c(list(tier = tier, design = design, r = r, pair = pair), row)
    out[] <- lapply(out, function(x) if (length(x) != 1L) paste(x, collapse = ";") else x)
    as.data.frame(out[PAIR_COLUMNS], stringsAsFactors = FALSE)
}
regenPairUnit <- function(tier, design, r, rows_path, pairs_path, checks_path) {
    p <- CELLS[[design]]
    defaults <- routeDefaults(p[["omic"]])
    ctx <- list(tier = tier, design = design, cell = design, omic = p[["omic"]], r = r, per = p[["per"]], smoke = FALSE, threshold = defaults[["correlation"]],
        defaults = defaults, shares = plantedShares(design, r))
    v0 <- makeVersion(design, r, "V0", "none")
    versions <- list(V0 = v0)
    getV <- function(version) {
        if (is.null(versions[[version]])) versions[[version]] <<- makeVersion(design, r, version, "none", v0)
        versions[[version]]
    }
    write <- function(row) {
        appendTable(rows_path, rowFrame(row))
        flushChecks(checks_path)
    }
    journeys <- list()
    rows <- list()
    for (step in REGEN_PLAN[[tier]]) {   # each journey exactly as r2.1's `runUnit` ran it (its own intensity filter, RUV and DA)
        one <- runArm(ctx, getV(step[[1L]]), step[[1L]], step[[2L]], FALSE, write)
        journeys[[paste(step[[1L]], step[[2L]])]] <- one$j
        rows[[paste(step[[1L]], step[[2L]])]] <- one$row
    }
    lx <- list()
    if (identical(tier, "D")) {
        for (step in list(c("V1a", "GK2"), c("VD", "GK1"))) {   # the two LX rows (r2.1's order and call)
            j <- journeys[[paste(step[[1L]], step[[2L]])]]
            if (is.null(j)) next
            row <- lxRow(ctx, j, getV(step[[1L]])[["sim"]], step[[1L]])
            write(row)
            rows[[paste(step[[1L]], "LX")]] <- row
            lx[[paste(step[[1L]], "LX")]] <- lxTable(j, getV(step[[1L]])[["sim"]])
        }
    }
    x <- ctx$shares[["g"]][["x"]]   # V1a's share (dot_g and den_g are V1a's)
    side <- function(name) {
        if (!is.null(lx[[name]])) return(list(table = lx[[name]]$table, v = lx[[name]]$v, status = rows[[name]][["status"]], row = rows[[name]]))
        j <- journeys[[name]]
        arm <- sub("^[A-Za-z0-9]+ ", "", name)
        tbl <- if (is.null(j)) NULL else journeyTable(j)
        list(table = tbl, v = if (is.null(tbl)) NULL else journeyVariances(j, getV(sub(" .*$", "", name))[["sim"]], arm, tbl), status = rows[[name]][["status"]], row = rows[[name]])
    }
    for (spec in REGEN_PAIRS[[tier]]) {
        P <- side(spec[[2L]])
        Q <- side(spec[[3L]])
        pr <- formPair(P, Q, x)
        appendTable(pairs_path, pairFrame(tier, design, r, spec[[1L]], pr))
        # the tie-in of the gate (Q3-2): the pair's tested counts and signatures, and the journeys' own sums, equal the journey rows' (which the gate holds to r2.1's)
        tie <- TRUE
        for (s in list(list(P, spec[[2L]]), list(Q, spec[[3L]]))) {
            if (is.null(s[[1L]]$table)) next
            tot <- journeyTotals(s[[1L]]$table, s[[1L]]$v)
            row <- s[[1L]]$row
            same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-9))
            tie <- tie && same(tot$n_tested, row[["n_tested_y"]]) && identical(tot$sig, as.character(row[["tested_sig_y"]])) && same(tot$n_se, row[["n_se_y"]]) &&
                same(tot$se2, row[["se2_mod_y"]]) && same(tot$n_unmod, row[["n_unmod_y"]]) && same(tot$unmod, row[["se2_unmod_y"]])
        }
        addCheck("G3_tie", design, r, spec[[1L]], NA, "the pair's T sets and the journeys' own sums equal the journey rows' (tested count and signature, SE sum and count, unmoderated sum and count)", tie)
        sets_ok <- is.na(pr$nS) || (pr$nS <= min(pr$nT_P, pr$nT_Q) && pr$nS >= pr$nT_P + pr$nT_Q - 250L && (is.na(pr$nSse) || pr$nSse <= pr$nS) && (is.na(pr$nSu) || pr$nSu <= pr$nS))
        addCheck("G3_S", design, r, spec[[1L]], NA, "S is within both tested sets, no larger than either, at least |T_P| + |T_Q| - 250; the SE and unmoderated sets within S", sets_ok)
        addCheck("G3_counts", design, r, spec[[1L]], sprintf("nT_P=%s;nT_Q=%s;nS=%s;nSse=%s;nSu=%s;valid=%s;reason=%s", pr$nT_P, pr$nT_Q, pr$nS, pr$nSse, pr$nSu, pr$valid, pr$reason), "counts (bookkeeping)", TRUE)
    }
    # the identity gate against r2.1's committed rows, where they exist (R3.3): every column but `seconds` and `warnings`, the two LX rows included
    old <- committedRows(tier, design)
    counted_seed <- r >= 2001L && r <= 2200L   # r2.1's counted data sets: their committed rows MUST exist (the rehearsal's own data sets have none)
    if (counted_seed && !is.data.frame(old)) addCheck("G3_unit", design, r, tier, NA, "r2.1's committed rows of this tier and design are readable", FALSE)
    if (counted_seed && is.data.frame(old)) {
        new <- readText(rows_path)
        new <- new[new$r == as.character(r), , drop = FALSE]
        old <- old[old$r == as.character(r) & rowKeys(old) %in% EXPECTED_KEYS[[tier]], , drop = FALSE]
        g <- gateCompare(new, old)
        for (i in seq_len(nrow(g))) {
            addCheck("G3_row", design, r, g$key[[i]], g$differing[[i]], "equal to r2.1's committed row except seconds and warnings", g$status[[i]] == "equal")
            addCheck("G3_warn", design, r, g$key[[i]], sprintf("%s (regenerated) against %s (committed)", g$warn_new[[i]], g$warn_old[[i]]), "printed, not gated", TRUE)
        }
        addCheck("G3_unit", design, r, tier, NA, "every expected row regenerated and equal (a missing row is not equal)", gatePasses(g) && nrow(g) == length(EXPECTED_KEYS[[tier]]))
    }
    flushChecks(checks_path)
    invisible(NULL)
}

# ---- the child ---------------------------------------------------------------------------------------------------------------------------------------------------------------
regenChildMain <- function() {
    stopifnot(length(args) == 6L)
    kind <- args[[2L]]
    tier <- args[[3L]]
    design <- args[[4L]]
    r <- as.integer(args[[5L]])
    rows_path <- Sys.getenv("K275_ROWS_PATH")
    pairs_path <- Sys.getenv("K275_PAIRS_PATH")
    checks_path <- Sys.getenv("K275_CHECKS_PATH")
    last_calls <- NULL
    result <- tryCatch(withCallingHandlers({
        if (identical(kind, "pair")) regenPairUnit(tier, design, r, rows_path, pairs_path, checks_path) else
            if (identical(kind, "full")) runUnit(tier, design, r, FALSE, FALSE, FALSE, FALSE, rows_path, checks_path) else stop("K275REGEN: unknown unit kind ", kind)
        list(ok = TRUE)
    }, warning = guardWarning, error = function(e) last_calls <<- paste(vapply(sys.calls(), function(cl) oneLine(deparse(cl)[[1L]], 80L), ""), collapse = " <- ")),
        error = function(e) list(error = oneLine(paste(class(e)[[1L]], conditionMessage(e))), trace = last_calls %||% getOption("k275.guard_trace", "")))
    flushChecks(checks_path)
    saveRDS(result, args[[6L]])
    quit(save = "no", status = 0L)
}

# ---- the job (parent) ------------------------------------------------------------------------------------------------------------------------------------------------------
regenUnitPlan <- function(rehearsal, tier, design, first, last) {
    if (!rehearsal) return(data.frame(kind = "pair", tier = tier, design = design, r = seq(first, last), rep = FALSE, stringsAsFactors = FALSE))
    do.call(rbind, lapply(DESIGNS, function(d) do.call(rbind, lapply(c("D", "K"), function(t) rbind(
        data.frame(kind = "full", tier = t, design = d, r = 9801:9803, rep = FALSE, stringsAsFactors = FALSE),
        data.frame(kind = "pair", tier = t, design = d, r = c(9801:9803, 9801L, 2001L), rep = c(FALSE, FALSE, FALSE, TRUE, FALSE), stringsAsFactors = FALSE))))))
}
regenParentMain <- function() {
    rehearsal <- identical(args[[1L]], "--rehearsal")
    if (rehearsal) stopifnot(length(args) == 2L) else stopifnot(length(args) == 5L)
    workers <- as.integer(Sys.getenv("K275_WORKERS", "4"))
    tier <- if (rehearsal) NA_character_ else args[[1L]]
    design <- if (rehearsal) NA_character_ else args[[2L]]
    first_r <- if (rehearsal) NA_integer_ else as.integer(args[[3L]])
    last_r <- if (rehearsal) NA_integer_ else as.integer(args[[4L]])
    if (!rehearsal) stopifnot(tier %in% c("D", "K"), design %in% DESIGNS, !is.na(first_r), !is.na(last_r), first_r >= 2001L, first_r <= last_r, last_r <= if (identical(tier, "D")) 2200L else 2100L)
    out_dir_arg <- if (rehearsal) args[[2L]] else args[[5L]]
    job_name <- Sys.getenv("K275_REGEN_JOB", if (rehearsal) "r3l1" else sprintf("R3-%s-%s-%d-%d", tier, design, first_r, last_r))
    dir.create(out_dir_arg, recursive = TRUE, showWarnings = FALSE)
    out_dir <- normalizePath(out_dir_arg)
    # the rehearsal is blind: every journey row, pair row and sum stays under tempdir(); only checks, counts, verdicts, timing and hashes are written
    rows_dir <- if (rehearsal) file.path(tempdir(), "rows") else file.path(out_dir, "rows")
    pairs_dir <- if (rehearsal) file.path(tempdir(), "pairs") else file.path(out_dir, "pairs")
    progress_dir <- file.path(out_dir, "progress")
    for (d in c(rows_dir, pairs_dir, progress_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    units <- regenUnitPlan(rehearsal, tier, design, first_r, last_r)
    units$tag <- sprintf("%s-%s-%s-%d%s", units$kind, units$tier, units$design, units$r, ifelse(units$rep, "-rep", ""))
    units <- units[order(units$kind != "full", units$tier, units$design, units$r), , drop = FALSE]
    cat(sprintf("K275REGEN %s: %d units, %d workers, rehearsal %s\n", job_name, nrow(units), workers, rehearsal))
    e3 <- checkE3("lipid")
    addCheck("E3", "lipid", 0L, "defaults", NA, "equal to 5.2", e3$pass, e3$note)
    flushChecks(file.path(out_dir, sprintf("checks-%s-start.tsv", job_name)))
    if (!e3$pass) stop("K275REGEN: E3 failed: the route defaults at the bound commit differ from section 5.2 (see checks-", job_name, "-start.tsv)")
    declaration <- Sys.getenv("K275_REGEN_DECLARATION")
    library_table <- utils::installed.packages()[, c("Package", "Version")]
    key_packages <- c("MultiScholaR", "RUVIIIC", "ruv", "limma", "qvalue", "duckdb", "dplyr")
    shaOrNA <- function(f) if (file.exists(f)) sha(f) else NA
    provenance <- function(final) {
        tables <- if (final) list.files(out_dir, recursive = TRUE, full.names = TRUE, pattern = "\\.(tsv|gz|json)$") else character()
        list(job = job_name, rehearsal = rehearsal, tier = tier, design = design, data_sets = c(first_r, last_r), workers = workers, units = nrow(units), final = final, counted = !rehearsal,
            commit = tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE), error = function(e) NA), bound_commit = BOUND_COMMIT, package_tree_vs_bound = treeVsBound(),
            package_paths_vs_bound = tryCatch({ o <- suppressWarnings(system2("git", c("diff", "--stat", BOUND_COMMIT, "HEAD", "--", "R/", "src/", "DESCRIPTION", "NAMESPACE", "inst/", "packaging/", ".github/actions/", "tests/"), stdout = TRUE, stderr = FALSE))
                list(git_status = if (is.null(attr(o, "status"))) 0L else as.integer(attr(o, "status")), diff_stat = paste(o, collapse = " | ")) }, error = function(e) list(git_status = 127L, diff_stat = "")),
            r_version = R.version.string, blas = extSoftVersion()[["BLAS"]], lapack = La_library(), omp_threads = Sys.getenv("OMP_NUM_THREADS"),
            runner_image = paste(Sys.getenv("ImageOS"), Sys.getenv("ImageVersion")),
            processor = tryCatch(sub("^model name\\s*:\\s*", "", grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[[1L]]), error = function(e) NA), cores = parallel::detectCores(),
            key_packages = as.list(stats::setNames(library_table[match(key_packages, library_table[, "Package"]), "Version"], key_packages)),
            script_sha256 = sha(regen_file), core_sha256 = sha(file.path(regen_dir, "regen-core.R")), sim_sha256 = sim_sha, score_k275_sha256 = shaOrNA(file.path(kit_dir, "score-k275.R")),
            scorer_regen_sha256 = shaOrNA(file.path(regen_dir, "score-regen.R")), declaration_file = declaration, declaration_sha256 = if (nzchar(declaration) && file.exists(declaration)) sha(declaration) else NA,
            r21_dir = R21_DIR, started = format(started_at, "%Y-%m-%dT%H:%M:%S%z"), finished = if (final) format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z") else NA,
            tables_sha256 = stats::setNames(as.list(vapply(tables, sha, character(1L))), sub(paste0("^", out_dir, "/?"), "", tables)))
    }
    jsonlite::write_json(provenance(FALSE), file.path(out_dir, sprintf("provenance-%s.json", job_name)), auto_unbox = TRUE, pretty = TRUE, digits = NA)
    runChild <- function(i) {
        u <- units[i, ]
        rds <- file.path(progress_dir, sprintf("unit-%s.rds", u$tag))
        env <- c(sprintf("K275_ROWS_PATH=%s", file.path(rows_dir, sprintf("part-%s.tsv", u$tag))), sprintf("K275_PAIRS_PATH=%s", file.path(pairs_dir, sprintf("part-%s.tsv", u$tag))),
            sprintf("K275_CHECKS_PATH=%s", file.path(progress_dir, sprintf("checks-%s.tsv", u$tag))), sprintf("K275_R21_DIR=%s", R21_DIR))
        t0 <- Sys.time()
        code <- system2("Rscript", c(shQuote(regen_file), "--unit", u$kind, u$tier, u$design, u$r, shQuote(rds)), env = env, stdout = FALSE, stderr = FALSE)
        seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        trace_file <- file.path(progress_dir, sprintf("unit-trace-%s.txt", u$tag))
        res <- if (file.exists(rds)) readRDS(rds) else list(error = paste(sprintf("child process exit %d, no result", code), if (file.exists(trace_file)) oneLine(paste(readLines(trace_file, n = 1L), collapse = " "), 200L) else ""))
        unlink(rds)
        if (!is.null(res[["trace"]])) writeLines(c(res[["error"]] %||% "", res[["trace"]]), trace_file)
        one <- data.frame(tag = u$tag, kind = u$kind, tier = u$tier, design = u$design, r = u$r, wall_seconds = round(seconds, 1), exit = code, error = res[["error"]] %||% "", stringsAsFactors = FALSE)
        utils::write.table(one, file.path(progress_dir, sprintf("done-%s.tsv", u$tag)), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
        cat(sprintf("K275REGEN %s: unit %s done, exit %d, %.0f s%s\n", job_name, u$tag, code, seconds, if (nzchar(one$error)) paste0(", ERROR ", substr(one$error, 1L, 120L)) else ""))
        one
    }
    results <- parallel::mclapply(seq_len(nrow(units)), runChild, mc.cores = workers, mc.preschedule = FALSE)
    timing <- do.call(rbind, lapply(seq_along(results), function(i) if (is.data.frame(results[[i]])) results[[i]] else
        data.frame(tag = units$tag[[i]], kind = units$kind[[i]], tier = units$tier[[i]], design = units$design[[i]], r = units$r[[i]], wall_seconds = NA, exit = NA,
            error = oneLine(paste("worker failed:", paste(as.character(results[[i]]), collapse = " "))), stringsAsFactors = FALSE)))
    # a unit that left no rows is recorded as a unit row (never a denominator; a unit with no result and no trace is an instrument row)
    for (i in seq_len(nrow(units))) {
        path <- file.path(rows_dir, sprintf("part-%s.tsv", units$tag[[i]]))
        if (!file.exists(path) || !nzchar(readLines(path, n = 1L))) {
            no_trace <- !nzchar(timing$error[[i]])
            appendTable(path, rowFrame(newRow(tier = units$tier[[i]], design = units$design[[i]], r = units$r[[i]], arm = "unit", smoke = FALSE,
                status = if (grepl("partial-match guard", timing$error[[i]], fixed = TRUE) || no_trace) "instrument" else "crashed",
                class = if (no_trace) "unit_incomplete_no_result_no_trace" else timing$error[[i]])))
        }
    }
    unit_checks <- lapply(list.files(progress_dir, pattern = "^checks-.*\\.tsv$", full.names = TRUE), readText)
    parent_checks <- if (length(checks_env$rows)) do.call(rbind, lapply(checks_env$rows, function(x) as.data.frame(lapply(x, as.character), stringsAsFactors = FALSE)))
    checks <- do.call(rbind, c(list(parent_checks), unit_checks))
    for (i in which(nzchar(timing$error))) checks <- rbind(checks, data.frame(check = "unit_completed", cell = timing$tier[[i]], rep = timing$r[[i]], condition = timing$design[[i]], value = NA,
        threshold = "ran to the end", pass = FALSE, note = timing$error[[i]], stringsAsFactors = FALSE))
    if (rehearsal) checks <- rbind(checks, regenRehearsalChecks(rows_dir, pairs_dir, units, out_dir, job_name))
    utils::write.table(checks, file.path(out_dir, sprintf("checks-%s.tsv", job_name)), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    utils::write.table(timing, file.path(out_dir, sprintf("timing-units-%s.tsv", job_name)), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    if (!rehearsal) {
        for (kind_dir in list(list(rows_dir, "rows"), list(pairs_dir, "pairs"))) {
            files <- list.files(kind_dir[[1L]], pattern = "^part-.*\\.tsv$", full.names = TRUE)
            if (!length(files)) next
            table <- do.call(rbind, lapply(files, readText))
            table <- table[order(as.integer(table$r)), , drop = FALSE]
            connection <- gzfile(file.path(kind_dir[[1L]], sprintf("%s-%s-%d-%d.tsv.gz", tier, design, first_r, last_r)), "w")
            utils::write.table(table, connection, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
            close(connection)
            unlink(files)
        }
    }
    failed <- checks[as.character(checks$pass) != "TRUE", , drop = FALSE]
    for (name in unique(failed$check)) {
        x <- failed[failed$check == name, , drop = FALSE]
        cat(sprintf("K275REGEN %s: FAILED check %s (%d); first: %s\n", job_name, name, nrow(x), oneLine(paste(x$condition[[1L]], x$note[[1L]]), 160L)))
    }
    if (rehearsal) {   # the blind scorer on the rehearsal's own pair rows: parse, coverage and counts only; no estimand
        blind <- system2("Rscript", c(shQuote(file.path(regen_dir, "score-regen.R")), "--blind", shQuote(pairs_dir), shQuote(out_dir), shQuote(job_name)), stdout = FALSE, stderr = FALSE)
        cat(sprintf("K275REGEN %s: blind scorer exit %d\n", job_name, blind))
    }
    jsonlite::write_json(provenance(TRUE), file.path(out_dir, sprintf("provenance-%s.json", job_name)), auto_unbox = TRUE, pretty = TRUE, digits = NA)
    cat(sprintf("K275REGEN %s finished: %d units (%d with an error), %d checks, %d failed, wall %.1f min\n", job_name, nrow(units), sum(nzchar(timing$error)), nrow(checks), nrow(failed),
        as.numeric(difftime(Sys.time(), started_at, units = "mins"))))
    if (nrow(failed) > 0L) quit(save = "no", status = 1L)   # a gate difference or an instrument failure: the run's status says so (nothing is repaired or re-run)
    invisible(NULL)
}

#' The rehearsal's own checks (R3.5): (ii) the pair subset's journey rows against the full r2.1 unit's on the same data sets (every column but seconds and warnings; the
#' warnings pattern printed), E9 (a repeated pair unit equal to the first, but for seconds), (iii) the gate fails when one value is perturbed and passes when not (on r2.1's
#' committed text, no estimand), the library precondition is checked from the run's library.tsv after the run. Verdicts only.
regenRehearsalChecks <- function(rows_dir, pairs_dir, units, out_dir, job_name) {
    out <- list()
    add <- function(check, cell, rep, condition, value, threshold, pass, note = "") out[[length(out) + 1L]] <<- data.frame(check = check, cell = cell, rep = rep, condition = condition,
        value = as.character(value), threshold = threshold, pass = isTRUE(pass), note = oneLine(note), stringsAsFactors = FALSE)
    part <- function(kind, t, d, r, rep = FALSE) {
        f <- file.path(rows_dir, sprintf("part-%s-%s-%s-%d%s.tsv", kind, t, d, r, if (rep) "-rep" else ""))
        if (file.exists(f)) readText(f) else NULL
    }
    for (t in c("D", "K")) for (d in DESIGNS) for (r in 9801:9803) {
        a <- part("pair", t, d, r)
        b <- part("full", t, d, r)
        if (is.null(a) || is.null(b)) { add("G3_side", d, r, t, NA, "pair subset and full unit both ran", FALSE); next }
        b <- b[rowKeys(b) %in% rowKeys(a), , drop = FALSE]
        g <- gateCompare(a, b)
        add("G3_side", d, r, t, paste(g$differing[g$differing != ""], collapse = ";"), "common journeys equal except seconds and warnings", gatePasses(g) && nrow(g) == nrow(a))
        w_new <- suppressWarnings(as.numeric(g$warn_new))
        w_old <- suppressWarnings(as.numeric(g$warn_old))
        diffs <- ifelse(is.na(w_new) & is.na(w_old), 0, w_new - w_old)
        first_ok <- length(diffs) > 0L && !is.na(diffs[[1L]]) && diffs[[1L]] %in% c(0, 1) && all(diffs[-1L] == 0, na.rm = TRUE)
        add("G3_warn_pattern", d, r, t, paste(diffs, collapse = ","), "warnings: +1 on the unit's first legacy journey (0 reported), 0 on the others", first_ok)
    }
    for (t in c("D", "K")) for (d in DESIGNS) {
        a <- part("pair", t, d, 9801L)
        b <- part("pair", t, d, 9801L, TRUE)
        if (is.null(a) || is.null(b)) { add("E9", d, 9801L, t, NA, "the repeated pair unit equals the first except seconds", FALSE); next }
        g <- gateCompare(a, b, skip = "seconds")
        add("E9", d, 9801L, t, paste(g$differing[g$differing != ""], collapse = ";"), "the repeated pair unit equals the first except seconds", gatePasses(g))
    }
    old <- committedRows("D", "D3")
    if (is.data.frame(old)) {
        a <- old[old$r == old$r[[1L]], , drop = FALSE]
        b <- a
        b[["se2_mod_y"]][[1L]] <- paste0(b[["se2_mod_y"]][[1L]], "1")
        c2 <- a
        c2[["warnings"]][[1L]] <- "999"
        c2[["seconds"]][[1L]] <- "999"
        add("G3_perturb", "D3", NA, "identical rows pass", NA, "gate passes on identical rows", gatePasses(gateCompare(a, a)))
        add("G3_perturb", "D3", NA, "one changed column fails", NA, "gate fails when one column differs", !gatePasses(gateCompare(a, b)))
        add("G3_perturb", "D3", NA, "seconds and warnings ignored", NA, "gate passes when only seconds and warnings differ", gatePasses(gateCompare(a, c2)))
    } else add("G3_perturb", "D3", NA, "committed rows", NA, "r2.1's committed rows are readable", FALSE)
    if (!length(out)) return(NULL)
    do.call(rbind, out)
}

if (!isTRUE(getOption("k275.regen.library"))) {
    if (child) regenChildMain() else regenParentMain()
}
