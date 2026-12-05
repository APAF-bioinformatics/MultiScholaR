# KIT-313 section 5.3 analysis: sets the first-pass limits from the setting runs of the four RUV simulators and accepts
# them on the acceptance runs. Evidence tooling only; reads simulator result files (s1-runs.tsv .. s4-runs.tsv), nothing else,
# and calls no package function. Base R plus digest (sha256). Written without being run on a laptop (runners only).
#
# Usage (one process per step; <dirs> is one request directory or several, separated by commas):
#   Rscript k313_limits.R set <out dir> <setting run id> <setting dirs> seeds=<seed table> [bound=shipped|pooled]
#       (AN3: the default `shipped` sets the bounds on the shipped share's runs only; `pooled` is the AN1/AN2 rule)
#   Rscript k313_limits.R accept <out dir> <acceptance run id> <limits file> <selection file> <acceptance dirs> seeds=<seed table>
#       meta=<k313-analysis-meta.txt of the set step> limits_sha=<sha256> selection_sha=<sha256>
# The seed table (committed, tab-separated: simulator, cell, S, A) gives each single-cell stratum (G4, G6, C1, C7) of each
# simulator its own S and A (:150, :156); its sha256 is written to both meta files and `accept` refuses a different table.
# `set` writes k313-limits.tsv (+ .sha256; the frozen limits, acceptance outcomes "pending"), k313-selection.tsv (share and floor
# per simulator), k313-strata.tsv, k313-share-rules.tsv, k313-share-qualification.tsv, k313-arm-measures.tsv, k313-floor.tsv,
# k313-null-quantiles.tsv, k313-mixed-k.tsv, k313-input-counts.tsv, k313-analysis-meta.txt (script sha256 and commit, seed table,
# limits and selection sha256). `accept` takes the sha256 of the limits and selection files from the limits commit (arguments),
# refuses a script, seed table, limits file or selection file that differs from the set step's, confirms the share, judges every
# bound on the acceptance runs and writes k313-limits-accepted.tsv (+ .sha256), k313-acceptance.tsv, k313-selection-final.tsv,
# k313-share-confirmation.tsv, k313-mixed-k.tsv, k313-input-counts.tsv.
#
# Every number below cites the line of tickets/kit/KIT-313.md revision 1.7 (sha256 K313_TICKET_SHA256). A change to a number
# is a new ticket revision, not an edit here. Where the ticket text does not decide a point, the reading used is marked
# "READING" and listed in the report; nothing is chosen silently.

K313_TICKET_SHA256 <- "f46d366148e51950b7f217c9519d14349b315aa688666f38fab57d7382435b89"

K313 <- list(
    fail_power_ratio = 0.5,         # :159 a run fails when the new arm's power is below half of arm 2's (arm 2 power > 0)
    min_failing_seeds = 100L,       # :159, :160 no warning domain below 100 failing seeds
    warn_detection = 0.80,          # :160 fires on at least 80 percent of failing share-runs
    warn_false_alarm = 0.10,        # :160 and on at most 10 percent of assumption-holding setting share-runs
    refuse_false_refusal = 0.025,   # :161 false refusals at most 2.5 percent on assumption-holding setting runs
    min_null_seeds = 1000L,         # :159, :161 no refusal domain below 1,000 assumption-holding seeds
    accept_false_refusal = 0.05,    # :163 refusal accepted at false refusals at most 5 percent
    min_accept_null_seeds = 500L,   # :159, :163 acceptance needs 500 assumption-holding seeds in the stratum
    accept_detection = 0.80,        # :163 warning accepted at M11's marks, 80 percent detection
    accept_false_alarm = 0.10,      # :163 and 10 percent false alarms
    share_grid = c(0.75, 0.50, 0.25, 0.10),  # :182
    floor_grid = c(20L, 50L, 100L), # :187
    floor_minimum = 20L,            # :187 never below 20 and the largest k + 1 seen
    floor_false_refusal = 0.025,    # :187 false refusals <= 2.5 percent (setting)
    floor_any_call_margin = 0.02,   # :183 rule 7 margin; :187 rule 7 (C4) met
    stress_fdp_margin = 0.02,       # :183 in S2, C5 and H65 mean FDP at most arm 7's plus 0.02
    stress_power_margin = 0.05,     # :183 and power at least arm 7's minus 0.05
    tol = 1e-9)                     # tolerance on comparisons of rates (the 1e-9 of :122)

# arms of the run copies (k313_common.R): 31..34 the new arm at the shares of the grid, 41..43 the floors at share 0.10
K313_SHARE_ARMS <- c("0.75" = "31", "0.5" = "32", "0.25" = "33", "0.1" = "34")
K313_FLOOR_ARMS <- c("20" = "41", "50" = "42", "100" = "43")
K313_TRUE_FACTOR_ARM <- "2"
K313_ALL_FEATURES_ARM <- "7"

# Share rules 1, 2, 3, 5, 6, 7 of KIT-124 W3 with the margins of :183 (rule 4 is reported, not a margin).
K313_SHARE_RULES <- data.frame(
    rule = c("1a", "1b", "2", "3", "5", "6", "7"),
    measure = c("null_p05", "null_p01", "fdp", "fdp_gt10", "power", "crash", "any_call"),
    margin = c(0.01, 0.002, 0.02, 0.05, 0.05, 0.01, 0.02),
    worse = c("up", "up", "up", "up", "down", "up", "up"),
    stringsAsFactors = FALSE)
K313_STRESS_CELLS <- c("S2", "C5", "H65")  # :183
K313_CORE_CELLS <- c("C0", "C1", "C2", "C3", "C4", "C5", "C7")  # :183 the core cells every simulator defines (C6 is not used)
K313_DECISIVE_REFS <- c("arm7", "arm0.75")  # the references a share is judged against; arm 23 is reported beside them
K313_FLOOR_CELLS <- c("C0", "C4", "S1")    # :187 (and predictions S5.4)
K313_FLOOR_SIMS <- c("S4", "S1")           # :187 evaluated on S4, and on S1 only where the floor binds

# Cell classes (predictions.md S5.2, from :159): assumption-holding, failing-eligible, not used. No cell is confounded in
# the run copies (the "S4 plate = group" cell of the class table is not in their cell tables: reported as a reading).
# samples_per_group and groups are the cells' own (n and groups of the cell tables of the four run copies).
K313_CELLS <- data.frame(
    cell = c("C0", "C1", "C2", "C3", "C4", "C7", "G4", "G6", "S1", "S4", "S5", "S6", "S7", "S9", "S10", "S12", "S13", "S14",
        "C5", "S2", "S3", "S8", "S11", "H65", "G4-H65", "G6-H65", "C6"),
    class = c(rep("assumption_holding", 18L), rep("failing_eligible", 8L), "not_used"),
    samples_per_group = c(6L, 12L, 6L, 6L, 6L, 6L, 3L, 3L, 3L, 6L, 6L, 6L, 6L, 6L, 6L, 3L, 3L, 6L,
        6L, 6L, 6L, 6L, 3L, 6L, 3L, 3L, NA),
    groups = c(2L, 2L, 2L, 2L, 2L, 3L, 4L, 6L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L,
        2L, 2L, 2L, 2L, 2L, 2L, 4L, 6L, NA),
    stringsAsFactors = FALSE)
K313_HELD_OUT_CELLS <- c("S5", "S6", "S7", "S9", "S10", "S14")  # :159 acceptance only
K313_SINGLE_CELL_STRATA <- c("G4", "G6", "C1", "C7")            # :156 seeds 1..S and S+1..S+A

# Simulator to omic and estimator of the limits table. READING: S4 simulates one class (lipid); its limits are written for
# both lipidomics and metabolomics (the ticket does not say which omic names S4's strata carry).
K313_OMICS <- list(
    S1 = list(omic = "proteomics", estimator = "RUV-III"),
    S2 = list(omic = "dia_limpa", estimator = "RUV-III"),
    S3 = list(omic = "transcriptomics", estimator = "RUVs"),
    S4 = list(omic = c("lipidomics", "metabolomics"), estimator = "RUV-III"))

K313_LIMITS_COLUMNS <- c("omic", "estimator", "samples_per_group", "groups", "k", "warn_above", "refuse_above", "basis",
    "setting_run", "acceptance_run", "warn_acceptance_outcome", "refuse_acceptance_outcome")

# --- small helpers ---------------------------------------------------------------------------------------------------

k313Abort <- function(message, class) {
    stop(structure(class = c(class, "k313_error", "error", "condition"), list(message = message, call = NULL)))
}

k313Bind <- function(parts) {
    parts <- Filter(Negate(is.null), parts)
    if (!length(parts)) return(NULL)
    do.call(rbind, parts)
}

k313Mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

# Number of values of the sorted vector `sorted` that are strictly above each of `at` (a bound fires on value > bound).
k313CountAbove <- function(sorted, at) length(sorted) - findInterval(at, sorted)

# Exact two-sided 95 percent bounds of a share x / n (reported beside the point estimate, :163).
k313ExactCi <- function(x, n) {
    if (n < 1L) return(c(NA_real_, NA_real_))
    as.numeric(stats::binom.test(x, n)$conf.int)
}

k313WriteTable <- function(x, path) {
    utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    invisible(path)
}

k313Sha256 <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)

k313WriteSha <- function(path) {
    hash <- k313Sha256(path)
    writeLines(sprintf("%s  %s", hash, basename(path)), paste0(path, ".sha256"))
    hash
}

k313MetaValue <- function(lines, key) {
    hit <- sub(paste0("^", key, " "), "", grep(paste0("^", key, " "), lines, value = TRUE))
    if (length(hit)) hit[[1L]] else NA_character_
}

# The script's own identity for the meta files (A4): its sha256 and the git commit and state of the tree it sits in.
k313ScriptIdentity <- function(script) {
    git <- \(...) tryCatch(suppressWarnings(system2("git", c("-C", shQuote(dirname(script)), ...), stdout = TRUE, stderr = FALSE)),
        error = function(e) character())
    commit <- git("rev-parse", "HEAD")
    dirty <- length(git("status", "--porcelain", "--", shQuote(basename(script))))
    list(sha256 = k313Sha256(script), commit = if (length(commit)) commit[[1L]] else "unknown",
        state = if (dirty) "modified" else "clean")
}

# --- reading and preparing the simulator output ----------------------------------------------------------------------

K313_READ_COLUMNS <- c("simulator", "cell", "run", "seed", "arm", "subset", "status", "k", "n_calls", "null_p05", "null_p01",
    "fdp", "power", "n_controls", "joint_corr", "check_bound")
# S4 only (A2): the k and the statistic of each assay; S4's `k` and `joint_corr` are the mean and the larger over the two assays.
K313_ASSAY_COLUMNS <- c("k_pos", "k_neg", "joint_corr_pos", "joint_corr_neg", "check_bound_pos", "check_bound_neg")
K313_KEY_COLUMNS <- c("sim", "cell", "run", "arm", "subset")

#' Reads the result files of the request directories (comma-separated; s1-runs.tsv .. s4-runs.tsv, the ones present). Stops on
#' a duplicate (simulator, cell, run, arm, subset) row (A8): a cell sent twice would count its runs twice.
k313ReadRuns <- function(dirs) {
    dirs <- strsplit(dirs, ",", fixed = TRUE)[[1L]]
    files <- unlist(lapply(dirs, \(dir) {
        found <- file.path(dir, sprintf("s%d-runs.tsv", 1:4))
        found <- found[file.exists(found)]
        if (!length(found)) k313Abort(sprintf("no s1-runs.tsv .. s4-runs.tsv in %s", dir), "k313_no_input")
        found
    }))
    parts <- lapply(files, \(f) {
        d <- utils::read.delim(f, stringsAsFactors = FALSE, na.strings = "NA")
        absent <- setdiff(K313_READ_COLUMNS, names(d))
        if (length(absent)) {
            k313Abort(sprintf("%s lacks the columns %s", f, paste(absent, collapse = ", ")), "k313_bad_input")
        }
        absent_assay <- setdiff(K313_ASSAY_COLUMNS, names(d))
        if (basename(f) == "s4-runs.tsv" && length(absent_assay)) {
            k313Abort(sprintf("%s lacks the per-assay columns %s (the S4 run copy amendment A4)", f, paste(absent_assay, collapse = ", ")),
                "k313_bad_input")
        }
        for (col in absent_assay) d[[col]] <- NA_real_
        d <- d[, c(K313_READ_COLUMNS, K313_ASSAY_COLUMNS)]
        for (col in c("simulator", "cell", "arm", "subset", "status")) d[[col]] <- as.character(d[[col]])
        for (col in c("k", "n_calls", "null_p05", "null_p01", "fdp", "power", "n_controls", "joint_corr", "check_bound",
            K313_ASSAY_COLUMNS)) {
            d[[col]] <- as.numeric(d[[col]])
        }
        d
    })
    out <- do.call(rbind, parts)
    names(out)[names(out) == "simulator"] <- "sim"
    duplicated_rows <- duplicated(out[, K313_KEY_COLUMNS])
    if (any(duplicated_rows)) {
        first <- out[which(duplicated_rows)[1L], K313_KEY_COLUMNS]
        k313Abort(sprintf("%d duplicate (simulator, cell, run, arm, subset) rows, the first: %s", sum(duplicated_rows),
            paste(unlist(first), collapse = " ")), "k313_duplicate_rows")
    }
    out
}

#' Rows per simulator, cell, arm, subset and status (A8): what the analysis was given, written beside the limits.
k313InputCounts <- function(raw) {
    key <- paste(raw$sim, raw$cell, raw$arm, raw$subset, raw$status, sep = "\t")
    counts <- as.data.frame(table(key), stringsAsFactors = FALSE)
    parts <- do.call(rbind, strsplit(counts$key, "\t", fixed = TRUE))
    out <- data.frame(parts, rows = counts$Freq, stringsAsFactors = FALSE)
    names(out) <- c("sim", "cell", "arm", "subset", "status", "rows")
    out[order(out$sim, out$cell, out$arm, out$subset, out$status), , drop = FALSE]
}

#' Classes the rows (:159) and keeps the `full` subset (the primary scoring of KIT-124: every other arm is scored on the full
#' set and again on the complete subset; S2 and S3 have `full` only). READING: `full` is the one scored subset used; the
#' statistic is identical on both rows of an arm. Cells the class table does not hold stop the analysis.
k313Prepare <- function(rows) {
    rows <- rows[rows$subset == "full", , drop = FALSE]
    at <- match(rows$cell, K313_CELLS$cell)
    if (anyNA(at)) {
        k313Abort(sprintf("cells with no class in the declared table: %s", paste(unique(rows$cell[is.na(at)]), collapse = ", ")),
            "k313_unknown_cell")
    }
    rows$class <- K313_CELLS$class[at]
    rows$samples_per_group <- K313_CELLS$samples_per_group[at]
    rows$groups <- K313_CELLS$groups[at]
    rows[rows$class != "not_used", , drop = FALSE]
}

#' Reads the committed seed table of the single-cell strata (:150, :156): one row (simulator, cell, S, A) per stratum, S and A
#' from that stratum's own pilot (V-01, V-02: S = max(1,500, ceiling(1,000 / L x 1.1)) rounded up to 100, A = max(500, ...),
#' S + A at most 9,000). Returns the table and its sha256.
k313ReadSeedTable <- function(path) {
    if (is.null(path) || is.na(path) || !file.exists(path)) {
        k313Abort("a seed table seeds=<file> (simulator, cell, S, A) is required", "k313_no_seed_table")
    }
    d <- utils::read.delim(path, stringsAsFactors = FALSE, na.strings = "NA")
    if (!identical(names(d), c("simulator", "cell", "S", "A"))) {
        k313Abort(sprintf("%s must have the columns simulator, cell, S, A", path), "k313_seed_table")
    }
    d$S <- suppressWarnings(as.integer(d$S))
    d$A <- suppressWarnings(as.integer(d$A))
    bad <- !d$simulator %in% names(K313_OMICS) | !d$cell %in% K313_SINGLE_CELL_STRATA | is.na(d$S) | is.na(d$A) |
        d$S < 1500L | d$S %% 100L != 0L | d$A < 500L | d$S + d$A > 9000L
    if (any(bad) || anyDuplicated(d[, c("simulator", "cell")])) {
        k313Abort("the seed table has a row outside the single-cell strata or the V-02 rules (S >= 1,500 in steps of 100, A >= 500, S + A <= 9,000) or a duplicate stratum",
            "k313_seed_table")
    }
    list(table = d, sha256 = k313Sha256(path))
}

#' Seed range of one cell (:150, :156): setting 1-1,000 and acceptance 1,001-1,500, held-out cells 1-500 (acceptance only),
#' the single-cell strata 1..S and S+1..S+A of the stratum's own row of the seed table.
k313SeedRange <- function(sim, cell, kind, seeds) {
    if (cell %in% K313_SINGLE_CELL_STRATA) {
        row <- if (is.null(seeds)) NULL else seeds[seeds$simulator == sim & seeds$cell == cell, , drop = FALSE]
        if (is.null(row) || nrow(row) != 1L) k313Abort(sprintf("the seed table has no row for %s %s", sim, cell), "k313_seed_range")
        return(if (kind == "setting") c(1L, row$S) else c(row$S + 1L, row$S + row$A))
    }
    if (kind == "setting") return(c(1L, 1000L))
    if (cell %in% K313_HELD_OUT_CELLS) c(1L, 500L) else c(1001L, 1500L)
}

#' Checks the runs against the seed table of :150 and :156 and the pilot range (nothing at or above 9,001). The ranges are
#' limits, not counts (the cut order of :193 may use fewer runs). `kind` is "setting" or "acceptance"; a held-out cell in
#' the setting input stops (acceptance only, :159). `seeds` is the table of k313ReadSeedTable (its `$table`).
k313CheckSeedRanges <- function(rows, kind, seeds = NULL) {
    if (kind == "setting" && any(rows$cell %in% K313_HELD_OUT_CELLS)) {
        k313Abort("a held-out cell is in the setting input (acceptance only, :159)", "k313_seed_range")
    }
    for (pair in unique(paste(rows$sim, rows$cell, sep = "|"))) {
        parts <- strsplit(pair, "|", fixed = TRUE)[[1L]]
        range <- k313SeedRange(parts[1L], parts[2L], kind, seeds)
        runs <- rows$run[rows$sim == parts[1L] & rows$cell == parts[2L]]
        if (any(runs < range[1L] | runs > range[2L] | runs >= 9001L)) {
            k313Abort(sprintf("%s rows of %s cell %s have runs outside %d-%d (:150, :156)", kind, parts[1L], parts[2L], range[1L], range[2L]),
                "k313_seed_range")
        }
    }
    invisible(TRUE)
}

#' The share-runs of the given arms (the limits are calibrated on arms 31 to 34; arm 23 is the comparator and is excluded, :159):
#' ok rows with a finite statistic and k at least 1; with the failing flag of :159 (power below half of arm 2's, arm 2 power > 0,
#' failing-eligible cells only). S4 (A2): each assay has its own k; a run is filed under k only when the two assays share it (the
#' statistic is the larger over the assays, so a run with different k has no single stratum; such runs are counted by
#' k313MixedK, not pooled). A k that is not a whole number stops the analysis (never truncated). An ok failing-eligible share-run
#' without an arm-2 row stops it (A8): it would otherwise count as not failing.
k313ArmRuns <- function(rows, arms = K313_SHARE_ARMS, check_arm2 = TRUE) {
    runs <- rows[rows$arm %in% arms & rows$status == "ok" & is.finite(rows$joint_corr), , drop = FALSE]
    s4 <- runs$sim == "S4"
    if (any(s4)) {
        shared <- is.finite(runs$k_pos) & is.finite(runs$k_neg) & runs$k_pos == runs$k_neg
        runs$k[s4] <- ifelse(shared[s4], runs$k_pos[s4], NA_real_)
    }
    runs <- runs[!is.na(runs$k) & runs$k >= 1, , drop = FALSE]
    if (any(runs$k != round(runs$k))) {
        k313Abort(sprintf("k is not a whole number in %d rows (first: %s)", sum(runs$k != round(runs$k)), runs$k[runs$k != round(runs$k)][1L]),
            "k313_bad_k")
    }
    reference <- rows[rows$arm == K313_TRUE_FACTOR_ARM, , drop = FALSE]
    key <- \(d) paste(d$sim, d$cell, d$run, sep = "|")
    at <- match(key(runs), key(reference))
    if (check_arm2 && any(is.na(at) & runs$class == "failing_eligible")) {
        k313Abort(sprintf("%d failing-eligible share-runs have no arm 2 row (they would count as not failing)",
            sum(is.na(at) & runs$class == "failing_eligible")), "k313_missing_arm2")
    }
    runs$arm2_power <- reference$power[at]
    runs$failing <- runs$class == "failing_eligible" & !is.na(runs$power) & !is.na(runs$arm2_power) & runs$arm2_power > 0 &
        runs$power < K313$fail_power_ratio * runs$arm2_power
    runs
}

k313ShareRuns <- function(rows) k313ArmRuns(rows, K313_SHARE_ARMS)

#' S4 share-runs with a statistic whose two assays have different k (A2): counted per cell and arm, not pooled into any stratum.
k313MixedK <- function(rows) {
    d <- rows[rows$sim == "S4" & rows$arm %in% K313_SHARE_ARMS & rows$status == "ok" & is.finite(rows$joint_corr), , drop = FALSE]
    d <- d[!(is.finite(d$k_pos) & is.finite(d$k_neg) & d$k_pos == d$k_neg), , drop = FALSE]
    if (!nrow(d)) return(data.frame(sim = character(), cell = character(), arm = character(), runs = integer(), seeds = integer()))
    out <- k313Bind(lapply(split(d, paste(d$cell, d$arm)), \(x) data.frame(sim = "S4", cell = x$cell[1L], arm = x$arm[1L],
        runs = nrow(x), seeds = length(unique(x$seed)), stringsAsFactors = FALSE)))
    rownames(out) <- NULL
    out
}

# --- the two bounds of one stratum (:160, :161) ----------------------------------------------------------------------

#' Warning bound (:160): the smallest value firing (value > bound) on at least 80 percent of the failing share-runs and on at
#' most 10 percent of the assumption-holding share-runs; none below 100 failing seeds. READING: the candidate bounds are the
#' observed values of the stratum (a rate changes only there); an empty assumption-holding pool gives no warning domain.
k313WarnBound <- function(null, failing, failing_seeds) {
    none <- \(reason) list(bound = NA_real_, reason = reason, false_alarm = NA_real_, detection = NA_real_)
    if (failing_seeds < K313$min_failing_seeds) return(none("fewer failing seeds than the minimum"))
    if (!length(null)) return(none("no assumption-holding runs"))
    candidates <- sort(unique(c(null, failing)))
    false_alarm <- k313CountAbove(sort(null), candidates) / length(null)
    detection <- k313CountAbove(sort(failing), candidates) / length(failing)
    ok <- false_alarm <= K313$warn_false_alarm + K313$tol & detection >= K313$warn_detection - K313$tol
    if (!any(ok)) return(none("no value meets both marks"))
    at <- which(ok)[1L]
    list(bound = candidates[at], reason = "set", false_alarm = false_alarm[at], detection = detection[at])
}

#' Refusal bound (:161): the smallest value at which false refusals (value > bound) on the assumption-holding runs are at most
#' 2.5 percent and, where a warning bound exists, at least that bound; none below 1,000 assumption-holding seeds.
k313RefuseBound <- function(null, null_seeds, warn_bound) {
    if (null_seeds < K313$min_null_seeds) {
        return(list(bound = NA_real_, reason = "fewer assumption-holding seeds than the minimum", false_refusal = NA_real_))
    }
    sorted <- sort(null)
    above <- k313CountAbove(sorted, sorted) / length(sorted)
    bound <- sorted[which(above <= K313$refuse_false_refusal + K313$tol)[1L]]
    if (!is.na(warn_bound)) bound <- max(bound, warn_bound)
    list(bound = bound, reason = "set", false_refusal = k313CountAbove(sorted, bound) / length(sorted))
}

#' One stratum's decision row (samples per group x groups x k of one simulator; pooled over cells and the four shares).
k313DecideStratum <- function(d) {
    null <- d[d$class == "assumption_holding", , drop = FALSE]
    failing <- d[d$failing, , drop = FALSE]
    failing_seeds <- length(unique(failing$seed))
    null_seeds <- length(unique(null$seed))
    warn <- k313WarnBound(null$joint_corr, failing$joint_corr, failing_seeds)
    refuse <- k313RefuseBound(null$joint_corr, null_seeds, warn$bound)
    share <- \(x, b) if (length(x) && !is.na(b)) mean(x > b) else NA_real_
    # A5 (VAL-605, 5.3 literally): a warning domain exists only in addition to a refusal domain. A warning bound found where no
    # refusal bound is set is reported (warn_would_be) and not shipped.
    warn_would_be <- warn$bound
    warn_outside <- !is.na(warn$bound) && is.na(refuse$bound)
    if (warn_outside) {
        warn$bound <- NA_real_
        warn$reason <- "a warning bound exists but the stratum has no refusal domain (5.3: the warning domain is in addition): not shipped"
    }
    domain <- if (!is.na(warn$bound) && !is.na(refuse$bound)) "warning_and_refusal" else if (!is.na(refuse$bound))
        "refusal_only" else "none"
    data.frame(sim = d$sim[1L], samples_per_group = d$samples_per_group[1L], groups = d$groups[1L], k = d$k[1L],
        null_seeds = null_seeds, null_runs = nrow(null), failing_seeds = failing_seeds, failing_runs = nrow(failing),
        nonfailing_failing_eligible_runs = sum(d$class == "failing_eligible" & !d$failing),
        nonfailing_above_warn = if (!is.na(warn$bound) && any(d$class == "failing_eligible" & !d$failing))
            mean(d$joint_corr[d$class == "failing_eligible" & !d$failing] > warn$bound) else NA_real_,
        warn_above = warn$bound, warn_reason = warn$reason, warn_would_be = warn_would_be, warn_outside_refusal_domain = warn_outside,
        warn_false_alarm = warn$false_alarm, warn_detection = warn$detection,
        refuse_above = refuse$bound, refuse_reason = refuse$reason, refuse_false_refusal = refuse$false_refusal,
        refuse_detection = share(failing$joint_corr, refuse$bound),
        reference_false_alarm = if (nrow(null)) mean(null$joint_corr > null$check_bound, na.rm = TRUE) else NA_real_,
        reference_detection = if (nrow(failing)) mean(failing$joint_corr > failing$check_bound, na.rm = TRUE) else NA_real_,
        domain = domain, stringsAsFactors = FALSE)
}

#' The decision table: one row per stratum of the setting share-runs (:159: per simulator, samples per group, groups, k).
#' `adjacent_rule_withheld` (A11, VAL-605): the stratum is a 2-group stratum of a simulator and k whose null quantile rises with
#' samples per group (k313NullQuantiles); no limits row is written for it.
k313Strata <- function(runs) {
    runs <- runs[runs$class %in% c("assumption_holding", "failing_eligible"), , drop = FALSE]
    if (!nrow(runs)) return(NULL)
    key <- paste(runs$sim, runs$samples_per_group, runs$groups, runs$k, sep = "|")
    out <- k313Bind(lapply(split(runs, key), k313DecideStratum))
    out <- out[order(out$sim, out$groups, out$samples_per_group, out$k), , drop = FALSE]
    quantiles <- k313NullQuantiles(runs)
    rising <- if (is.null(quantiles)) character() else unique(paste(quantiles$sim, quantiles$k)[quantiles$rises])
    out$adjacent_rule_withheld <- out$groups == 2L & paste(out$sim, out$k) %in% rising
    rownames(out) <- NULL
    out
}

#' Null quantile check (:159): the 97.5th percentile (type 1: an observed value) of the statistic in the assumption-holding
#' runs by samples per group at fixed groups = 2 and k, with the seeds behind each size; `rises` (VAL-614: any increase between sizes
#' with at least 1,000 assumption-holding seeds; none where fewer than two sizes qualify) is TRUE where it rises (the
#' adjacent-stratum rule is then not used there: k313Strata marks those strata and the limits table has no row for them).
k313NullQuantiles <- function(runs) {
    null <- runs[runs$class == "assumption_holding" & runs$groups == 2L, , drop = FALSE]
    if (!nrow(null)) return(NULL)
    out <- k313Bind(lapply(split(null, paste(null$sim, null$k, sep = "|")), \(d) {
        sizes <- sort(unique(d$samples_per_group))
        q <- vapply(sizes, \(n) as.numeric(stats::quantile(d$joint_corr[d$samples_per_group == n], probs = 0.975, type = 1)),
            numeric(1L))
        # B2 (VAL-614): only sizes with at least 1,000 assumption-holding seeds of this (simulator, k) are compared, and a rise is
        # any increase between two such sizes; with fewer than two such sizes nothing is withheld
        seeds <- vapply(sizes, \(n) length(unique(d$seed[d$samples_per_group == n])), integer(1L))
        counted <- seeds >= K313$min_null_seeds
        data.frame(sim = d$sim[1L], groups = 2L, k = d$k[1L], samples_per_group = sizes, quantile_975 = q, seeds = seeds,
            compared = counted, rises = sum(counted) >= 2L && any(diff(q[counted]) > 0), stringsAsFactors = FALSE)
    }))
    rownames(out) <- NULL
    out
}

# --- the limits table ------------------------------------------------------------------------------------------------

#' The limits table of 3.2 (U-04: one acceptance outcome per bound). Strata with neither bound are outside both domains and
#' carry no row. At the setting step the outcomes are "pending" (the package reads only "accepted" as inside a domain).
k313LimitsTable <- function(strata, setting_run) {
    empty <- stats::setNames(rep(list(character()), length(K313_LIMITS_COLUMNS)), K313_LIMITS_COLUMNS)
    empty <- as.data.frame(empty, stringsAsFactors = FALSE)
    if (is.null(strata)) return(empty)
    rows <- strata[(!is.na(strata$warn_above) | !is.na(strata$refuse_above)) & !strata$adjacent_rule_withheld, , drop = FALSE]
    if (any(rows$k != round(rows$k))) k313Abort("a stratum has a k that is not a whole number: it is never truncated", "k313_bad_k")
    if (anyDuplicated(rows[, c("sim", "samples_per_group", "groups", "k")])) {
        k313Abort("two strata have the same simulator, samples per group, groups and k", "k313_duplicate_stratum")
    }
    out <- k313Bind(lapply(seq_len(nrow(rows)), \(i) {
        r <- rows[i, ]
        map <- K313_OMICS[[r$sim]]
        data.frame(omic = map$omic, estimator = map$estimator, samples_per_group = as.integer(r$samples_per_group),
            groups = as.integer(r$groups), k = as.integer(r$k), warn_above = r$warn_above, refuse_above = r$refuse_above,
            basis = "simulator", setting_run = setting_run, acceptance_run = NA_character_,
            warn_acceptance_outcome = if (is.na(r$warn_above)) NA_character_ else "pending",
            refuse_acceptance_outcome = if (is.na(r$refuse_above)) NA_character_ else "pending", stringsAsFactors = FALSE)
    }))
    if (is.null(out)) return(empty)
    out <- out[order(out$omic, out$groups, out$samples_per_group, out$k), K313_LIMITS_COLUMNS, drop = FALSE]
    rownames(out) <- NULL
    out
}

# --- share selection (:183) and floor (:187) ------------------------------------------------------------------------

#' Measures of one simulator's arm per cell: the quantities of KIT-124 W3 rules 1, 2, 3, 5, 6, 7.
k313ArmMeasures <- function(rows, sim, arm) {
    d <- rows[rows$sim == sim & rows$arm == arm, , drop = FALSE]
    if (!nrow(d)) return(NULL)
    k313Bind(lapply(split(d, d$cell), \(x) data.frame(cell = x$cell[1L], runs = length(unique(x$run)),
        null_p05 = k313Mean(x$null_p05), null_p01 = k313Mean(x$null_p01), fdp = k313Mean(x$fdp),
        fdp_gt10 = k313Mean(as.numeric(x$fdp > 0.10)), power = k313Mean(x$power), crash = mean(x$status == "crashed"),
        any_call = k313Mean(as.numeric(x$n_calls > 0)), stringsAsFactors = FALSE)))
}

# Cells of a rule: rule 5 (cells without a factor, core): C3; rule 7 (global null): C4; the others every core cell present.
k313RuleCells <- function(rule, present) {
    if (rule == "5") return(intersect("C3", present))
    if (rule == "7") return(intersect("C4", present))
    present[grepl("^C[0-9]+$", present)]
}

#' Each W3 rule in the core cells of arm `a` against a reference arm: worse when the difference exceeds the rule's margin.
k313CompareArms <- function(a, ref, label) {
    if (is.null(a) || is.null(ref)) return(NULL)
    k313Bind(lapply(seq_len(nrow(K313_SHARE_RULES)), \(i) {
        r <- K313_SHARE_RULES[i, ]
        k313Bind(lapply(intersect(k313RuleCells(r$rule, a$cell), ref$cell), \(cell) {
            v <- a[[r$measure]][a$cell == cell]
            w <- ref[[r$measure]][ref$cell == cell]
            if (is.na(v) || is.na(w)) return(NULL)
            diff <- if (r$worse == "up") v - w else w - v
            data.frame(rule = r$rule, cell = cell, ref = label, value = v, ref_value = w, diff = diff, margin = r$margin,
                worse = diff > r$margin + K313$tol, stringsAsFactors = FALSE)
        }))
    }))
}

# In S2, C5 and H65: mean FDP at most arm 7's plus 0.02 and power at least arm 7's minus 0.05 (:183).
k313StressVersusSeven <- function(a, seven) {
    if (is.null(a) || is.null(seven)) return(NULL)
    k313Bind(lapply(intersect(K313_STRESS_CELLS, intersect(a$cell, seven$cell)), \(cell) {
        one <- \(rule, v, w, margin) if (is.na(v) || is.na(w)) NULL else
            data.frame(rule = rule, cell = cell, ref = "arm7", value = v, ref_value = w, diff = if (rule == "S-fdp") v - w else w - v,
                margin = margin, worse = (if (rule == "S-fdp") v - w else w - v) > margin + K313$tol, stringsAsFactors = FALSE)
        k313Bind(list(
            one("S-fdp", a$fdp[a$cell == cell], seven$fdp[seven$cell == cell], K313$stress_fdp_margin),
            one("S-power", a$power[a$cell == cell], seven$power[seven$cell == cell], K313$stress_power_margin)))
    }))
}

#' All rule comparisons of one share (arm number `arm`) of one simulator: against arm 7 and, for the lower shares, against
#' the same simulator's 0.75 new arm (:183). Returns the table; `qualifies` is read from it.
k313ShareComparisons <- function(rows, sim, share) {
    arm <- K313_SHARE_ARMS[[as.character(share)]]
    a <- k313ArmMeasures(rows, sim, arm)
    seven <- k313ArmMeasures(rows, sim, K313_ALL_FEATURES_ARM)
    base <- k313ArmMeasures(rows, sim, K313_SHARE_ARMS[["0.75"]])
    # arm 23 (the earlier first-pass arm) is reported beside the decisive references; it does not decide (5.5 item 3)
    out <- k313Bind(list(k313CompareArms(a, seven, "arm7"), if (share < 0.75) k313CompareArms(a, base, "arm0.75"),
        k313StressVersusSeven(a, seven), k313CompareArms(a, k313ArmMeasures(rows, sim, "23"), "arm23")))
    if (is.null(out)) return(NULL)
    cbind(sim = sim, share = share, out, stringsAsFactors = FALSE)
}

#' Every (rule, core cell, reference) comparison a share needs (A7): rules 1a, 1b, 2, 3 and 6 in each core cell, rule 5 in C3,
#' rule 7 in C4, each against arm 7 and, for a lower share, the 0.75 new arm; and the two stress terms in S2, C5 and H65 against
#' arm 7 (:183).
k313RequiredPairs <- function(share) {
    cells <- \(rule) if (rule == "5") "C3" else if (rule == "7") "C4" else K313_CORE_CELLS
    pairs <- k313Bind(lapply(K313_SHARE_RULES$rule, \(rule) data.frame(rule = rule, cell = cells(rule), stringsAsFactors = FALSE)))
    refs <- c("arm7", if (share < 0.75) "arm0.75")
    out <- k313Bind(lapply(refs, \(ref) cbind(pairs, ref = ref, stringsAsFactors = FALSE)))
    stress <- expand.grid(rule = c("S-fdp", "S-power"), cell = K313_STRESS_CELLS, ref = "arm7", stringsAsFactors = FALSE)
    rbind(out, stress)
}

#' The required pairs a share's comparison table does not hold (a missing cell, arm or measure).
k313MissingPairs <- function(comparisons, share) {
    required <- k313RequiredPairs(share)
    have <- if (is.null(comparisons)) character() else paste(comparisons$rule, comparisons$cell, comparisons$ref)
    required[!paste(required$rule, required$cell, required$ref) %in% have, , drop = FALSE]
}

# READING: a share qualifies when every required (rule, core cell, reference) pair was compared (k313RequiredPairs) and no
# comparison against arm 7 or the 0.75 new arm is worse by more than its margin; a share with a missing pair is not evaluable and
# does not qualify (the missing pairs are reported). Differences are point estimates (the ticket states no interval for the rule).
k313Qualifies <- function(comparisons, share) {
    if (is.null(comparisons) || !nrow(comparisons)) return(FALSE)
    decisive <- comparisons[comparisons$ref %in% K313_DECISIVE_REFS, , drop = FALSE]
    !nrow(k313MissingPairs(comparisons, share)) && !any(decisive$worse)
}

#' Share selection (:183, which holds the terminal outcome): the largest share of the grid that qualifies on the setting runs; none qualifying means the
#' omic ships 0.75 unchanged and the owner is told; if 0.75 itself qualifies the cap is not shipped. The public guard of 5.4 is
#' not evaluated (it needs the public sets, not simulator output).
k313SelectShare <- function(rows, sim) {
    comps <- lapply(K313$share_grid, \(s) k313ShareComparisons(rows, sim, s))
    table <- k313Bind(comps)
    qualifies <- vapply(seq_along(comps), \(i) k313Qualifies(comps[[i]], K313$share_grid[i]), logical(1L))
    qualification <- do.call(rbind, lapply(seq_along(comps), \(i) {
        missing <- k313MissingPairs(comps[[i]], K313$share_grid[i])
        decisive <- if (is.null(comps[[i]])) NULL else comps[[i]][comps[[i]]$ref %in% K313_DECISIVE_REFS, , drop = FALSE]
        data.frame(sim = sim, share = K313$share_grid[i], qualifies = qualifies[i], worse_pairs = sum(decisive$worse),
            missing_pairs = nrow(missing), missing_first = if (nrow(missing)) paste(missing$rule[1L], missing$cell[1L], missing$ref[1L]) else "",
            stringsAsFactors = FALSE)
    }))
    selected <- if (any(qualifies)) K313$share_grid[which(qualifies)[1L]] else NA_real_
    outcome <- if (is.na(selected)) "no share qualifies: ship 0.75 unchanged, tell the owner" else if (selected == 0.75)
        "0.75 qualifies: cap not shipped" else "lower share selected"
    list(table = table, selected = selected, outcome = outcome, qualification = qualification,
        summary = data.frame(sim = sim, share = selected, cap_shipped = !is.na(selected) && selected < 0.75, outcome = outcome,
            public_guard = "not evaluated here (public sets)", stringsAsFactors = FALSE))
}

#' Floor (:187): arms 41 to 43 (floors 20, 50, 100 at share 0.10) on the assumption-holding cells C0, C4, S1 of S4 and of S1.
#' The smallest floor not below 20 and the largest k + 1 seen with false refusals at most 2.5 percent (against the limits just
#' set: value above `refuse_above` of the stratum, strata without a limits row excluded) and rule 7 (C4 any-call share against
#' arm 7 and the 0.75 new arm, margin 0.02) met. READING (A6, VAL-605): in S1 a floor that binds in no run is the 0.10 arm (34)
#' itself and takes arm 34's false refusals and rule-7 gaps, so S1's non-binding floors stay eligible; S2 and S3 ship floor 0
#' (no floor). READING: a simulator with no stratum in a refusal domain has no false refusal (rate 0); the false-refusal rate is
#' over the floor runs inside a refusal domain (the all-runs rate is not computed; `refusal_domain_rows` shows the base).
k313SelectFloor <- function(rows, sim, strata) {
    result <- \(floor, outcome, table = NULL) list(floor = floor, outcome = outcome, table = table)
    if (!sim %in% K313_FLOOR_SIMS) return(result(0L, "not evaluated: floors are evaluated on S4 and S1 only (:187); floor 0 ships (no floor)"))
    d <- rows[rows$sim == sim, , drop = FALSE]
    seen <- d[d$arm %in% c(K313_SHARE_ARMS, K313_FLOOR_ARMS) & d$status == "ok" & !is.na(d$k), , drop = FALSE]
    seen_k <- ifelse(seen$sim == "S4", pmax(seen$k_pos, seen$k_neg, na.rm = TRUE), seen$k)
    need <- max(K313$floor_minimum, max(c(0, seen_k), na.rm = TRUE) + 1L)
    # B3 (VAL-605 A2): S4 floor rows are filed under the k their two assays share; a row whose assays differ in k has no single
    # stratum, is counted (mixed_k_rows) and never pooled.
    d$mixed_k <- FALSE
    if (sim == "S4") {
        shared <- is.finite(d$k_pos) & is.finite(d$k_neg) & d$k_pos == d$k_neg
        d$mixed_k <- !shared
        d$k <- ifelse(shared, d$k_pos, NA_real_)
    }
    usable <- \(x) x[x$status == "ok" & is.finite(x$joint_corr) & !is.na(x$k) & x$k >= 1 & x$cell %in% K313_FLOOR_CELLS, , drop = FALSE]
    floors <- usable(d[d$arm %in% K313_FLOOR_ARMS, , drop = FALSE])
    floors_all <- d[d$arm %in% K313_FLOOR_ARMS & d$status == "ok" & is.finite(d$joint_corr) & d$cell %in% K313_FLOOR_CELLS, , drop = FALSE]
    if (!nrow(floors)) return(result(NA_integer_, "no floor-arm rows"))
    narrow <- d[d$arm == K313_SHARE_ARMS[["0.1"]], , drop = FALSE]
    key <- \(x) paste(x$cell, x$run, sep = "|")
    withheld <- if (is.null(strata$adjacent_rule_withheld)) rep(FALSE, nrow(strata)) else strata$adjacent_rule_withheld %in% TRUE
    refuse <- strata[strata$sim == sim & !withheld, , drop = FALSE]
    seven <- k313ArmMeasures(rows, sim, K313_ALL_FEATURES_ARM)
    base <- k313ArmMeasures(rows, sim, K313_SHARE_ARMS[["0.75"]])
    table <- k313Bind(lapply(names(K313_FLOOR_ARMS), \(f) {
        x <- floors[floors$arm == K313_FLOOR_ARMS[[f]], , drop = FALSE]
        binds <- any(x$n_controls > narrow$n_controls[match(key(x), key(narrow))], na.rm = TRUE)
        arm <- K313_FLOOR_ARMS[[f]]
        if (sim == "S1" && !binds) {
            x <- usable(narrow)
            arm <- K313_SHARE_ARMS[["0.1"]]
        }
        bound <- refuse$refuse_above[match(paste(x$samples_per_group, x$groups, x$k), paste(refuse$samples_per_group, refuse$groups, refuse$k))]
        inside <- !is.na(bound)
        false_refusal <- if (any(inside)) mean(x$joint_corr[inside] > bound[inside]) else 0
        any_call <- k313ArmMeasures(rows, sim, arm)
        c4 <- \(m) if (is.null(m) || !"C4" %in% m$cell) NA_real_ else m$any_call[m$cell == "C4"]
        gap <- c(c4(any_call) - c4(seven), c4(any_call) - c4(base))
        data.frame(sim = sim, floor = as.integer(f), binds = binds, evidence_arm = arm, rows = nrow(x),
            mixed_k_rows = sum(floors_all$mixed_k[floors_all$arm == K313_FLOOR_ARMS[[f]]]), refusal_domain_rows = sum(inside),
            false_refusal = false_refusal, rule7_gap_arm7 = gap[1L], rule7_gap_arm0.75 = gap[2L],
            eligible_floor = as.integer(f) >= need,
            ok = as.integer(f) >= need && false_refusal <= K313$floor_false_refusal + K313$tol &&
                all(is.na(gap) | gap <= K313$floor_any_call_margin + K313$tol) && !all(is.na(gap)),
            stringsAsFactors = FALSE)
    }))
    chosen <- if (any(table$ok)) table$floor[which(table$ok)[1L]] else NA_integer_
    list(floor = chosen, table = table, outcome = if (is.na(chosen)) "no floor of the grid meets the rule" else "set")
}

# --- acceptance (:163) -----------------------------------------------------------------------------------------------

#' Confirms the selected share on the acceptance runs (Q-09, :156, :183): the same rules, that share only, against arm 7 and
#' the 0.75 arm. READING: a share the acceptance runs cannot evaluate is not confirmed (the omic then ships 0.75).
k313ConfirmShare <- function(rows, sim, share) {
    if (is.na(share) || share == 0.75) return(list(final = 0.75, confirmed = NA, table = NULL))
    comparisons <- k313ShareComparisons(rows, sim, share)
    ok <- k313Qualifies(comparisons, share)
    list(final = if (ok) share else 0.75, confirmed = ok, table = comparisons)
}

#' Acceptance of one limits row on the acceptance share-runs of its simulator, judged on the final share's arm; the pooled rate
#' over the four shares is reported beside it. The point estimate decides; exact 95 percent bounds are reported. A5 (VAL-605): a
#' warning whose own marks are met is "accepted" only when the same row's refusal is "accepted" (the warning domain lies inside
#' the refusal domain), else "withheld". `arm23` are the acceptance runs of arm 23, the only other arm whose statistic the run
#' copies record (5.5 item 8).
k313AcceptRow <- function(limit, runs, sim, final_share, arm23 = NULL) {
    arm <- K313_SHARE_ARMS[[as.character(final_share)]]
    inStratum <- \(d) d[d$sim == sim & d$samples_per_group == limit$samples_per_group & d$groups == limit$groups & d$k == limit$k, , drop = FALSE]
    stratum <- inStratum(runs)
    selected <- stratum[stratum$arm == arm, , drop = FALSE]
    null <- selected[selected$class == "assumption_holding", , drop = FALSE]
    failing <- selected[selected$failing, , drop = FALSE]
    pooled_null <- stratum[stratum$class == "assumption_holding", , drop = FALSE]
    null_seeds <- length(unique(null$seed))
    out <- list(warn = NA_character_, refuse = NA_character_)
    other <- if (is.null(arm23)) NULL else inStratum(arm23)
    if (!is.null(other)) other <- other[other$class == "assumption_holding", , drop = FALSE]
    detail <- data.frame(omic = limit$omic, samples_per_group = limit$samples_per_group, groups = limit$groups, k = limit$k,
        final_share = final_share, null_seeds = null_seeds, null_runs = nrow(null), failing_runs = nrow(failing),
        warn_false_alarm = NA_real_, warn_false_alarm_ci = NA_character_, warn_detection = NA_real_,
        warn_detection_ci = NA_character_, warn_false_alarm_pooled_shares = NA_real_, false_refusal = NA_real_,
        false_refusal_ci = NA_character_, false_refusal_pooled_shares = NA_real_,
        reference_false_alarm = if (nrow(null)) mean(null$joint_corr > null$check_bound, na.rm = TRUE) else NA_real_,
        arm23_runs = if (is.null(other)) 0L else nrow(other), arm23_above_refuse = NA_real_, stringsAsFactors = FALSE)
    if (!is.na(limit$warn_above)) {
        fa <- sum(null$joint_corr > limit$warn_above)
        det <- sum(failing$joint_corr > limit$warn_above)
        out$warn <- if (!nrow(null) || !nrow(failing)) "not_assessed" else if (det / nrow(failing) >= K313$accept_detection - K313$tol &&
            fa / nrow(null) <= K313$accept_false_alarm + K313$tol) "accepted" else "rejected"
        detail$warn_false_alarm <- if (nrow(null)) fa / nrow(null) else NA_real_
        detail$warn_false_alarm_ci <- paste(signif(k313ExactCi(fa, nrow(null)), 4L), collapse = " ")
        detail$warn_detection <- if (nrow(failing)) det / nrow(failing) else NA_real_
        detail$warn_detection_ci <- paste(signif(k313ExactCi(det, nrow(failing)), 4L), collapse = " ")
        detail$warn_false_alarm_pooled_shares <- if (nrow(pooled_null)) mean(pooled_null$joint_corr > limit$warn_above) else NA_real_
    }
    if (!is.na(limit$refuse_above)) {
        fr <- sum(null$joint_corr > limit$refuse_above)
        out$refuse <- if (null_seeds < K313$min_accept_null_seeds) "not_assessed" else if (fr / nrow(null) <=
            K313$accept_false_refusal + K313$tol) "accepted" else "rejected"
        detail$false_refusal <- if (nrow(null)) fr / nrow(null) else NA_real_
        detail$false_refusal_ci <- paste(signif(k313ExactCi(fr, nrow(null)), 4L), collapse = " ")
        detail$false_refusal_pooled_shares <- if (nrow(pooled_null)) mean(pooled_null$joint_corr > limit$refuse_above) else NA_real_
        if (!is.null(other) && nrow(other)) detail$arm23_above_refuse <- mean(other$joint_corr > limit$refuse_above)
    }
    detail$warn_marks_outcome <- out$warn
    if (identical(out$warn, "accepted") && !identical(out$refuse, "accepted")) out$warn <- "withheld"
    detail$warn_outcome <- out$warn
    detail$refuse_outcome <- out$refuse
    list(outcomes = out, detail = detail)
}

# --- the two steps ---------------------------------------------------------------------------------------------------

k313SimOfOmic <- function(omic) names(K313_OMICS)[vapply(K313_OMICS, \(m) omic %in% m$omic, logical(1L))][1L]

#' Rows common to the meta files of both steps: the ticket, the script's own sha256 and commit (A4), the seed table's sha256 (A1)
#' and the counts the readings need to be visible (mixed-k S4 runs, the classes of cells).
k313Meta <- function(path, lines, script, seed_sha) {
    id <- k313ScriptIdentity(script)
    writeLines(c(sprintf("ticket: tickets/kit/KIT-313.md r1.7 sha256 %s", K313_TICKET_SHA256),
        sprintf("script sha256 %s", id$sha256), sprintf("script git commit %s (%s)", id$commit, id$state),
        sprintf("seed table sha256 %s", seed_sha), sprintf("R: %s", R.version.string),
        "no simulator cell is confounded (the S4 plate = group class is empty in the run copies)", lines), path)
}

#' The setting step: strata, limits file with sha256, share and floor per simulator, null-quantile check.
#' AN3 (VAL-631 (2), provisional): `bound = "shipped"` (the primary rule) sets every stratum's bounds, floor evidence and
#' null-quantile check on the runs of the simulator's shipped share only (the selected share, else 0.75 = arm 31), the share
#' the acceptance runs judge (:163); `bound = "pooled"` is the rule of AN1/AN2 (the four shares pooled, :159) and stays
#' available so that `accept` can be run under both.
k313SetLimits <- function(setting_dirs, out_dir, setting_run, seed_file, script, bound = "shipped") {
    if (!bound %in% c("shipped", "pooled")) k313Abort("bound must be 'shipped' or 'pooled'", "k313_bad_bound")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    seeds <- k313ReadSeedTable(seed_file)
    raw <- k313ReadRuns(setting_dirs)
    rows <- k313Prepare(raw)
    k313CheckSeedRanges(rows, "setting", seeds$table)
    runs <- k313ShareRuns(rows)
    sims <- unique(rows$sim)
    shares <- stats::setNames(lapply(sims, \(sim) k313SelectShare(rows, sim)), sims)
    if (identical(bound, "shipped")) {
        shipped <- vapply(shares, \(s) if (is.na(s$selected)) 0.75 else s$selected, numeric(1L))
        runs <- runs[runs$arm == unname(K313_SHARE_ARMS[as.character(shipped[runs$sim])]), , drop = FALSE]
    }
    strata <- k313Strata(runs)
    limits <- k313LimitsTable(strata, setting_run)
    selection <- lapply(sims, \(sim) {
        share <- shares[[sim]]
        floor <- k313SelectFloor(rows, sim, if (is.null(strata)) data.frame(sim = character()) else strata)
        list(share = share, floor = floor, summary = cbind(share$summary, floor = floor$floor, floor_outcome = floor$outcome))
    })
    mixed <- k313MixedK(rows)
    k313WriteTable(limits, file.path(out_dir, "k313-limits.tsv"))
    hash <- k313WriteSha(file.path(out_dir, "k313-limits.tsv"))
    selection_path <- file.path(out_dir, "k313-selection.tsv")
    k313WriteTable(k313Bind(lapply(selection, `[[`, "summary")), selection_path)
    selection_hash <- k313WriteSha(selection_path)
    if (!is.null(strata)) k313WriteTable(strata, file.path(out_dir, "k313-strata.tsv"))
    k313WriteTable(k313Bind(lapply(selection, \(s) s$share$table)) %||% data.frame(), file.path(out_dir, "k313-share-rules.tsv"))
    k313WriteTable(k313Bind(lapply(selection, \(s) s$share$qualification)) %||% data.frame(), file.path(out_dir, "k313-share-qualification.tsv"))
    k313WriteTable(k313ArmMeasuresTable(rows), file.path(out_dir, "k313-arm-measures.tsv"))
    k313WriteTable(k313Bind(lapply(selection, \(s) s$floor$table)) %||% data.frame(), file.path(out_dir, "k313-floor.tsv"))
    k313WriteTable(k313NullQuantiles(runs) %||% data.frame(), file.path(out_dir, "k313-null-quantiles.tsv"))
    k313WriteTable(mixed, file.path(out_dir, "k313-mixed-k.tsv"))
    k313WriteTable(k313InputCounts(raw), file.path(out_dir, "k313-input-counts.tsv"))
    k313Meta(file.path(out_dir, "k313-analysis-meta.txt"), c(sprintf("mode: set; setting run %s", setting_run),
        sprintf("refusal bound rule %s", if (identical(bound, "shipped")) "shipped share only (VAL-631 (2), AN3)" else "pooled over the four shares (AN1, AN2)"),
        sprintf("input rows %d, share-runs used %d, limits rows %d", nrow(raw), nrow(runs), nrow(limits)),
        sprintf("S4 share-runs with different k in the two assays (not pooled): %d runs", sum(mixed$runs)),
        sprintf("strata with a warning bound outside a refusal domain (not shipped): %d", if (is.null(strata)) 0L else sum(strata$warn_outside_refusal_domain)),
        sprintf("strata with no limits row because the null quantile rises with samples per group: %d", if (is.null(strata)) 0L else sum(strata$adjacent_rule_withheld)),
        sprintf("limits sha256 %s", hash), sprintf("selection sha256 %s", selection_hash)), script, seeds$sha256)
    invisible(list(limits = limits, strata = strata, selection = selection, sha256 = hash, selection_sha256 = selection_hash))
}

#' Arms 1, 2, 7, 23 and 31 to 34 per cell with the measures of the W3 rules (rules 1 to 3, 5 to 7), and the gains of rule 4 (power
#' and share of runs with FDP above 0.10 against arm 1, in every cell; the cells with a factor are read from it). Arm 2's rows
#' show a void cell (KIT-124 W3: rules 1 or 2 failing for the true-factor arm).
k313ArmMeasuresTable <- function(rows) {
    out <- k313Bind(lapply(unique(rows$sim), \(sim) {
        none <- k313ArmMeasures(rows, sim, "1")
        k313Bind(lapply(c("1", "2", "7", "23", unname(K313_SHARE_ARMS)), \(arm) {
            m <- k313ArmMeasures(rows, sim, arm)
            if (is.null(m)) return(NULL)
            m$power_gain_vs_arm1 <- if (is.null(none)) NA_real_ else m$power - none$power[match(m$cell, none$cell)]
            m$fdp_gt10_reduction_vs_arm1 <- if (is.null(none)) NA_real_ else none$fdp_gt10[match(m$cell, none$cell)] - m$fdp_gt10
            cbind(sim = sim, arm = arm, m, stringsAsFactors = FALSE)
        }))
    }))
    if (is.null(out)) data.frame() else out
}

#' The acceptance step: verifies the frozen files and the setting step's script and seed table, confirms the share, judges each
#' bound on the acceptance runs. `limits_sha`, `selection_sha` come from the limits commit (A3); `meta_file` is the set step's.
k313AcceptLimits <- function(limits_file, selection_file, acceptance_dirs, out_dir, acceptance_run, seed_file, script, meta_file,
                             limits_sha, selection_sha) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    if (is.null(limits_sha) || is.null(selection_sha) || is.na(limits_sha) || is.na(selection_sha)) {
        k313Abort("limits_sha=<sha256> and selection_sha=<sha256> of the limits commit are required", "k313_limits_changed")
    }
    if (!identical(tolower(limits_sha), k313Sha256(limits_file))) {
        k313Abort("the limits file does not match the sha256 of the limits commit: the limits are frozen before acceptance", "k313_limits_changed")
    }
    if (!identical(tolower(selection_sha), k313Sha256(selection_file))) {
        k313Abort("the selection file does not match the sha256 of the limits commit: the share and floor are frozen before acceptance",
            "k313_selection_changed")
    }
    set_meta <- readLines(meta_file)
    id <- k313ScriptIdentity(script)
    if (!identical(k313MetaValue(set_meta, "script sha256"), id$sha256)) {
        k313Abort("this script differs from the one that set the limits (script sha256 of the set step's meta)", "k313_script_changed")
    }
    # B1: the set meta is tied to the limits commit through the two sha256 lines it holds
    if (!identical(k313MetaValue(set_meta, "limits sha256"), tolower(limits_sha)) ||
        !identical(k313MetaValue(set_meta, "selection sha256"), tolower(selection_sha))) {
        k313Abort("the set meta's limits or selection sha256 differs from the limits commit's", "k313_meta_changed")
    }
    seeds <- k313ReadSeedTable(seed_file)
    if (!identical(k313MetaValue(set_meta, "seed table sha256"), seeds$sha256)) {
        k313Abort("the seed table differs from the one the set step recorded", "k313_seeds_changed")
    }
    limits <- utils::read.delim(limits_file, stringsAsFactors = FALSE, na.strings = "NA")
    selection <- utils::read.delim(selection_file, stringsAsFactors = FALSE, na.strings = "NA")
    raw <- k313ReadRuns(acceptance_dirs)
    rows <- k313Prepare(raw)
    k313CheckSeedRanges(rows, "acceptance", seeds$table)
    runs <- k313ShareRuns(rows)
    arm23 <- k313ArmRuns(rows, "23", check_arm2 = FALSE)
    mixed <- k313MixedK(rows)
    confirmation <- lapply(selection$sim, \(sim) k313ConfirmShare(rows, sim, selection$share[selection$sim == sim]))
    names(confirmation) <- selection$sim
    final <- vapply(confirmation, `[[`, numeric(1L), "final")
    judged <- lapply(seq_len(nrow(limits)), \(i) k313AcceptRow(limits[i, ], runs, k313SimOfOmic(limits$omic[i]),
        final[[k313SimOfOmic(limits$omic[i])]], arm23))
    limits$acceptance_run <- rep(acceptance_run, nrow(limits))
    limits$warn_acceptance_outcome <- vapply(judged, \(j) j$outcomes$warn, "")
    limits$refuse_acceptance_outcome <- vapply(judged, \(j) j$outcomes$refuse, "")
    path <- file.path(out_dir, "k313-limits-accepted.tsv")
    k313WriteTable(limits[, K313_LIMITS_COLUMNS], path)
    hash <- k313WriteSha(path)
    k313WriteTable(k313Bind(lapply(judged, `[[`, "detail")) %||% data.frame(), file.path(out_dir, "k313-acceptance.tsv"))
    k313WriteTable(data.frame(sim = names(final), selected_share = selection$share, final_share = as.numeric(final),
        confirmed = vapply(confirmation, \(c) as.character(c$confirmed), ""), floor = selection$floor), file.path(out_dir, "k313-selection-final.tsv"))
    k313WriteTable(k313Bind(lapply(confirmation, `[[`, "table")) %||% data.frame(), file.path(out_dir, "k313-share-confirmation.tsv"))
    k313WriteTable(mixed, file.path(out_dir, "k313-mixed-k.tsv"))
    k313WriteTable(k313InputCounts(raw), file.path(out_dir, "k313-input-counts.tsv"))
    k313Meta(file.path(out_dir, "k313-analysis-meta.txt"), c(sprintf("mode: accept; acceptance run %s", acceptance_run),
        sprintf("S4 share-runs with different k in the two assays (not pooled): %d runs", sum(mixed$runs)),
        sprintf("refusal bound rule of the set step: %s", k313MetaValue(set_meta, "refusal bound rule")),
        sprintf("limits input sha256 %s; selection input sha256 %s; accepted limits sha256 %s", limits_sha, selection_sha, hash)),
        script, seeds$sha256)
    invisible(list(limits = limits, judged = judged, final = final, sha256 = hash))
}

k313Main <- function(args, script) {
    extra <- grep("=", args, fixed = TRUE, value = TRUE)
    args <- setdiff(args, extra)
    pick <- \(name) { hit <- sub(paste0("^", name, "="), "", grep(paste0("^", name, "="), extra, value = TRUE)); if (length(hit)) hit[[1L]] else NULL }
    if (identical(args[1L], "set") && length(args) == 4L) {
        k313SetLimits(args[4L], args[2L], args[3L], pick("seeds"), script, pick("bound") %||% "shipped")
    } else if (identical(args[1L], "accept") && length(args) == 6L) {
        k313AcceptLimits(args[4L], args[5L], args[6L], args[2L], args[3L], pick("seeds"), script, pick("meta"), pick("limits_sha"),
            pick("selection_sha"))
    } else {
        stop("usage: k313_limits.R set <out> <setting run id> <setting dirs> seeds=<file> | accept <out> <acceptance run id> <limits> <selection> <acceptance dirs> seeds=<file> meta=<set meta> limits_sha=<sha256> selection_sha=<sha256>")
    }
    invisible(NULL)
}

if (sys.nframe() == 0L) {
    k313Main(commandArgs(TRUE), sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
}
