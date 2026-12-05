# KIT-313 section 5.3 analysis: sets the first-pass limits from the setting runs of the four RUV simulators and accepts
# them on the acceptance runs. Evidence tooling only; reads simulator result files (s1-runs.tsv .. s4-runs.tsv), nothing else,
# and calls no package function. Base R plus digest (sha256). Written without being run on a laptop (runners only).
#
# Usage (one process per step):
#   Rscript k313_limits.R set <out dir> <setting run id> <setting dir> [single_s=<S>] [single_a=<A>]
#   Rscript k313_limits.R accept <out dir> <acceptance run id> <limits file> <selection file> <acceptance dir> [single_s=<S>] [single_a=<A>]
# `set` writes k313-limits.tsv (+ .sha256; the frozen limits, acceptance outcomes "pending"), k313-selection.tsv (share and floor
# per simulator), k313-strata.tsv, k313-share-rules.tsv, k313-floor.tsv, k313-null-quantiles.tsv, k313-analysis-meta.txt.
# `accept` verifies the limits file against its sha256, confirms the share, judges every bound on the acceptance runs and
# writes k313-limits-accepted.tsv (+ .sha256), k313-acceptance.tsv, k313-selection-final.tsv, k313-share-confirmation.tsv.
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

# --- reading and preparing the simulator output ----------------------------------------------------------------------

K313_READ_COLUMNS <- c("simulator", "cell", "run", "seed", "arm", "subset", "status", "k", "n_calls", "null_p05", "null_p01",
    "fdp", "power", "n_controls", "joint_corr", "check_bound")

#' Reads the result files of one request directory (s1-runs.tsv .. s4-runs.tsv; the ones present).
k313ReadRuns <- function(dir) {
    files <- file.path(dir, sprintf("s%d-runs.tsv", 1:4))
    files <- files[file.exists(files)]
    if (!length(files)) k313Abort(sprintf("no s1-runs.tsv .. s4-runs.tsv in %s", dir), "k313_no_input")
    parts <- lapply(files, \(f) {
        d <- utils::read.delim(f, stringsAsFactors = FALSE, na.strings = "NA")
        absent <- setdiff(K313_READ_COLUMNS, names(d))
        if (length(absent)) {
            k313Abort(sprintf("%s lacks the columns %s", f, paste(absent, collapse = ", ")), "k313_bad_input")
        }
        d <- d[, K313_READ_COLUMNS]
        for (col in c("simulator", "cell", "arm", "subset", "status")) d[[col]] <- as.character(d[[col]])
        for (col in c("k", "n_calls", "null_p05", "null_p01", "fdp", "power", "n_controls", "joint_corr", "check_bound")) {
            d[[col]] <- as.numeric(d[[col]])
        }
        d
    })
    out <- do.call(rbind, parts)
    names(out)[names(out) == "simulator"] <- "sim"
    out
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

#' Seed range of one cell (:150, :156): setting 1-1,000 and acceptance 1,001-1,500, held-out cells 1-500 (acceptance only),
#' the single-cell strata 1..S and S+1..S+A.
k313SeedRange <- function(cell, kind, single_s, single_a) {
    if (cell %in% K313_SINGLE_CELL_STRATA) {
        return(if (kind == "setting") c(1L, single_s) else c(single_s + 1L, single_s + single_a))
    }
    if (kind == "setting") return(c(1L, 1000L))
    if (cell %in% K313_HELD_OUT_CELLS) c(1L, 500L) else c(1001L, 1500L)
}

#' Checks the runs against the seed table of :150 and :156 and the pilot range (nothing at or above 9,001). The ranges are
#' limits, not counts (the cut order of :193 may use fewer runs). `kind` is "setting" or "acceptance"; a held-out cell in
#' the setting input stops (acceptance only, :159).
k313CheckSeedRanges <- function(rows, kind, single_s = NULL, single_a = NULL) {
    cells <- unique(rows$cell)
    if (any(cells %in% K313_SINGLE_CELL_STRATA) && (is.null(single_s) || is.null(single_a))) {
        k313Abort("the single-cell strata need single_s=<S> and single_a=<A> from the pilot", "k313_seed_range")
    }
    if (kind == "setting" && any(cells %in% K313_HELD_OUT_CELLS)) {
        k313Abort("a held-out cell is in the setting input (acceptance only, :159)", "k313_seed_range")
    }
    for (cell in cells) {
        range <- k313SeedRange(cell, kind, single_s, single_a)
        runs <- rows$run[rows$cell == cell]
        if (any(runs < range[1L] | runs > range[2L] | runs >= 9001L)) {
            k313Abort(sprintf("%s rows of cell %s have runs outside %d-%d (:150, :156)", kind, cell, range[1L], range[2L]),
                "k313_seed_range")
        }
    }
    invisible(TRUE)
}

#' The new-arm share-runs the limits are calibrated on (arms 31 to 34; arm 23 is the comparator and is excluded, :159): ok
#' rows with k at least 1 and a finite statistic; with the failing flag of :159 (power below half of arm 2's, arm 2 power > 0,
#' failing-eligible cells only).
k313ShareRuns <- function(rows) {
    runs <- rows[rows$arm %in% K313_SHARE_ARMS & rows$status == "ok" & !is.na(rows$k) & rows$k >= 1 &
        is.finite(rows$joint_corr), , drop = FALSE]
    reference <- rows[rows$arm == K313_TRUE_FACTOR_ARM, , drop = FALSE]
    key <- \(d) paste(d$sim, d$cell, d$run, sep = "|")
    runs$arm2_power <- reference$power[match(key(runs), key(reference))]
    runs$failing <- runs$class == "failing_eligible" & !is.na(runs$power) & !is.na(runs$arm2_power) & runs$arm2_power > 0 &
        runs$power < K313$fail_power_ratio * runs$arm2_power
    runs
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
    domain <- if (!is.na(warn$bound) && !is.na(refuse$bound)) "warning_and_refusal" else if (!is.na(refuse$bound))
        "refusal_only" else if (!is.na(warn$bound)) "warning_only" else "none"
    data.frame(sim = d$sim[1L], samples_per_group = d$samples_per_group[1L], groups = d$groups[1L], k = d$k[1L],
        null_seeds = null_seeds, null_runs = nrow(null), failing_seeds = failing_seeds, failing_runs = nrow(failing),
        nonfailing_failing_eligible_runs = sum(d$class == "failing_eligible" & !d$failing),
        warn_above = warn$bound, warn_reason = warn$reason, warn_false_alarm = warn$false_alarm, warn_detection = warn$detection,
        refuse_above = refuse$bound, refuse_reason = refuse$reason, refuse_false_refusal = refuse$false_refusal,
        refuse_detection = share(failing$joint_corr, refuse$bound),
        reference_false_alarm = if (nrow(null)) mean(null$joint_corr > null$check_bound, na.rm = TRUE) else NA_real_,
        reference_detection = if (nrow(failing)) mean(failing$joint_corr > failing$check_bound, na.rm = TRUE) else NA_real_,
        domain = domain, stringsAsFactors = FALSE)
}

#' The decision table: one row per stratum of the setting share-runs (:159: per simulator, samples per group, groups, k).
k313Strata <- function(runs) {
    runs <- runs[runs$class %in% c("assumption_holding", "failing_eligible"), , drop = FALSE]
    if (!nrow(runs)) return(NULL)
    key <- paste(runs$sim, runs$samples_per_group, runs$groups, runs$k, sep = "|")
    out <- k313Bind(lapply(split(runs, key), k313DecideStratum))
    out <- out[order(out$sim, out$groups, out$samples_per_group, out$k), , drop = FALSE]
    rownames(out) <- NULL
    out
}

#' Null quantile check (:159): the 97.5th percentile (type 1: an observed value) of the statistic in the assumption-holding
#' runs by samples per group at fixed groups = 2 and k; `rises` is TRUE where it rises with samples per group (the
#' adjacent-stratum rule is then not used there; reported, not applied to the table).
k313NullQuantiles <- function(runs) {
    null <- runs[runs$class == "assumption_holding" & runs$groups == 2L, , drop = FALSE]
    if (!nrow(null)) return(NULL)
    out <- k313Bind(lapply(split(null, paste(null$sim, null$k, sep = "|")), \(d) {
        sizes <- sort(unique(d$samples_per_group))
        q <- vapply(sizes, \(n) as.numeric(stats::quantile(d$joint_corr[d$samples_per_group == n], probs = 0.975, type = 1)),
            numeric(1L))
        data.frame(sim = d$sim[1L], groups = 2L, k = d$k[1L], samples_per_group = sizes, quantile_975 = q,
            rises = any(diff(q) > 0), stringsAsFactors = FALSE)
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
    rows <- strata[!is.na(strata$warn_above) | !is.na(strata$refuse_above), , drop = FALSE]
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
    out <- k313Bind(list(k313CompareArms(a, seven, "arm7"), if (share < 0.75) k313CompareArms(a, base, "arm0.75"),
        k313StressVersusSeven(a, seven)))
    if (is.null(out)) return(NULL)
    cbind(sim = sim, share = share, out, stringsAsFactors = FALSE)
}

# READING: a share qualifies when it was compared with each reference the rule names (arm 7 and, for a lower share, the 0.75
# new arm) and no comparison is worse by more than its margin; a share that cannot be compared does not qualify.
k313Qualifies <- function(comparisons, share) {
    if (is.null(comparisons) || !nrow(comparisons)) return(FALSE)
    required <- c("arm7", if (share < 0.75) "arm0.75")
    all(required %in% comparisons$ref) && !any(comparisons$worse)
}

#' Share selection (:183, :189): the largest share of the grid that qualifies on the setting runs; none qualifying means the
#' omic ships 0.75 unchanged and the owner is told; if 0.75 itself qualifies the cap is not shipped. The public guard of 5.4 is
#' not evaluated (it needs the public sets, not simulator output).
k313SelectShare <- function(rows, sim) {
    comps <- lapply(K313$share_grid, \(s) k313ShareComparisons(rows, sim, s))
    table <- k313Bind(comps)
    qualifies <- vapply(seq_along(comps), \(i) k313Qualifies(comps[[i]], K313$share_grid[i]), logical(1L))
    selected <- if (any(qualifies)) K313$share_grid[which(qualifies)[1L]] else NA_real_
    outcome <- if (is.na(selected)) "no share qualifies: ship 0.75 unchanged, tell the owner" else if (selected == 0.75)
        "0.75 qualifies: cap not shipped" else "lower share selected"
    list(table = table, selected = selected, outcome = outcome,
        summary = data.frame(sim = sim, share = selected, cap_shipped = !is.na(selected) && selected < 0.75, outcome = outcome,
            public_guard = "not evaluated here (public sets)", stringsAsFactors = FALSE))
}

#' Floor (:187): arms 41 to 43 (floors 20, 50, 100 at share 0.10) on the assumption-holding cells C0, C4, S1 of S4, and of S1
#' only for floors that bind (more controls than the 0.10 arm in some run). The smallest floor not below 20 and the largest
#' k + 1 seen with false refusals at most 2.5 percent (against the limits just set: value above `refuse_above` of the
#' stratum) and rule 7 (C4 any-call share against arm 7 and the 0.75 new arm, margin 0.02) met. READING: a simulator with no
#' stratum in a refusal domain has no false refusal (rate 0).
k313SelectFloor <- function(rows, sim, strata) {
    result <- \(floor, outcome, table = NULL) list(floor = floor, outcome = outcome, table = table)
    if (!sim %in% K313_FLOOR_SIMS) return(result(NA_integer_, "not evaluated: floors are evaluated on S4 and S1 only (:187)"))
    d <- rows[rows$sim == sim, , drop = FALSE]
    floors <- d[d$arm %in% K313_FLOOR_ARMS & d$status == "ok" & is.finite(d$joint_corr) & d$k >= 1 &
        d$cell %in% K313_FLOOR_CELLS, , drop = FALSE]
    if (!nrow(floors)) return(result(NA_integer_, "no floor-arm rows"))
    seen <- d[d$arm %in% c(K313_SHARE_ARMS, K313_FLOOR_ARMS) & d$status == "ok" & !is.na(d$k), , drop = FALSE]
    need <- max(K313$floor_minimum, max(seen$k) + 1L)
    narrow <- d[d$arm == K313_SHARE_ARMS[["0.1"]], , drop = FALSE]
    key <- \(x) paste(x$cell, x$run, sep = "|")
    refuse <- strata[strata$sim == sim, , drop = FALSE]
    seven <- k313ArmMeasures(rows, sim, K313_ALL_FEATURES_ARM)
    base <- k313ArmMeasures(rows, sim, K313_SHARE_ARMS[["0.75"]])
    table <- k313Bind(lapply(names(K313_FLOOR_ARMS), \(f) {
        x <- floors[floors$arm == K313_FLOOR_ARMS[[f]], , drop = FALSE]
        binds <- any(x$n_controls > narrow$n_controls[match(key(x), key(narrow))], na.rm = TRUE)
        bound <- refuse$refuse_above[match(paste(x$samples_per_group, x$groups, x$k), paste(refuse$samples_per_group, refuse$groups, refuse$k))]
        inside <- !is.na(bound)
        false_refusal <- if (any(inside)) mean(x$joint_corr[inside] > bound[inside]) else 0
        any_call <- k313ArmMeasures(rows, sim, K313_FLOOR_ARMS[[f]])
        c4 <- \(m) if (is.null(m) || !"C4" %in% m$cell) NA_real_ else m$any_call[m$cell == "C4"]
        gap <- c(c4(any_call) - c4(seven), c4(any_call) - c4(base))
        data.frame(sim = sim, floor = as.integer(f), binds = binds, rows = nrow(x), refusal_domain_rows = sum(inside),
            false_refusal = false_refusal, rule7_gap_arm7 = gap[1L], rule7_gap_arm0.75 = gap[2L],
            eligible_floor = as.integer(f) >= need,
            ok = (sim == "S4" || binds) && as.integer(f) >= need && false_refusal <= K313$floor_false_refusal + K313$tol &&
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
#' over the four shares is reported beside it. The point estimate decides; exact 95 percent bounds are reported.
k313AcceptRow <- function(limit, runs, sim, final_share) {
    arm <- K313_SHARE_ARMS[[as.character(final_share)]]
    stratum <- runs[runs$sim == sim & runs$samples_per_group == limit$samples_per_group & runs$groups == limit$groups &
        runs$k == limit$k, , drop = FALSE]
    selected <- stratum[stratum$arm == arm, , drop = FALSE]
    null <- selected[selected$class == "assumption_holding", , drop = FALSE]
    failing <- selected[selected$failing, , drop = FALSE]
    pooled_null <- stratum[stratum$class == "assumption_holding", , drop = FALSE]
    null_seeds <- length(unique(null$seed))
    out <- list(warn = NA_character_, refuse = NA_character_)
    detail <- data.frame(omic = limit$omic, samples_per_group = limit$samples_per_group, groups = limit$groups, k = limit$k,
        final_share = final_share, null_seeds = null_seeds, null_runs = nrow(null), failing_runs = nrow(failing),
        warn_false_alarm = NA_real_, warn_false_alarm_ci = NA_character_, warn_detection = NA_real_,
        warn_detection_ci = NA_character_, warn_false_alarm_pooled_shares = NA_real_, false_refusal = NA_real_,
        false_refusal_ci = NA_character_, false_refusal_pooled_shares = NA_real_, stringsAsFactors = FALSE)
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
    }
    detail$warn_outcome <- out$warn
    detail$refuse_outcome <- out$refuse
    list(outcomes = out, detail = detail)
}

# --- the two steps ---------------------------------------------------------------------------------------------------

k313SimOfOmic <- function(omic) names(K313_OMICS)[vapply(K313_OMICS, \(m) omic %in% m$omic, logical(1L))][1L]

k313Meta <- function(path, lines) writeLines(c(sprintf("ticket: tickets/kit/KIT-313.md r1.7 sha256 %s", K313_TICKET_SHA256),
    sprintf("R: %s", R.version.string), lines), path)

#' The setting step: strata, limits file with sha256, share and floor per simulator, null-quantile check.
k313SetLimits <- function(setting_dir, out_dir, setting_run, single_s = NULL, single_a = NULL) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    raw <- k313ReadRuns(setting_dir)
    rows <- k313Prepare(raw)
    k313CheckSeedRanges(rows, "setting", single_s, single_a)
    runs <- k313ShareRuns(rows)
    strata <- k313Strata(runs)
    limits <- k313LimitsTable(strata, setting_run)
    selection <- lapply(unique(rows$sim), \(sim) {
        share <- k313SelectShare(rows, sim)
        floor <- k313SelectFloor(rows, sim, if (is.null(strata)) data.frame(sim = character()) else strata)
        list(share = share, floor = floor, summary = cbind(share$summary, floor = floor$floor, floor_outcome = floor$outcome))
    })
    k313WriteTable(limits, file.path(out_dir, "k313-limits.tsv"))
    hash <- k313WriteSha(file.path(out_dir, "k313-limits.tsv"))
    k313WriteTable(k313Bind(lapply(selection, `[[`, "summary")), file.path(out_dir, "k313-selection.tsv"))
    if (!is.null(strata)) k313WriteTable(strata, file.path(out_dir, "k313-strata.tsv"))
    k313WriteTable(k313Bind(lapply(selection, \(s) s$share$table)) %||% data.frame(), file.path(out_dir, "k313-share-rules.tsv"))
    k313WriteTable(k313Bind(lapply(selection, \(s) s$floor$table)) %||% data.frame(), file.path(out_dir, "k313-floor.tsv"))
    k313WriteTable(k313NullQuantiles(runs) %||% data.frame(), file.path(out_dir, "k313-null-quantiles.tsv"))
    k313Meta(file.path(out_dir, "k313-analysis-meta.txt"), c(sprintf("mode: set; setting run %s", setting_run),
        sprintf("input rows %d, share-runs used %d, limits rows %d", nrow(raw), nrow(runs), nrow(limits)),
        sprintf("limits sha256 %s", hash)))
    invisible(list(limits = limits, strata = strata, selection = selection, sha256 = hash))
}

#' The acceptance step: verifies the frozen limits file, confirms the share, judges each bound on the acceptance runs.
k313AcceptLimits <- function(limits_file, selection_file, acceptance_dir, out_dir, acceptance_run, single_s = NULL, single_a = NULL) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    expected <- strsplit(readLines(paste0(limits_file, ".sha256"), n = 1L), " ", fixed = TRUE)[[1L]][1L]
    if (!identical(expected, k313Sha256(limits_file))) {
        k313Abort("the limits file does not match its sha256: the limits are frozen before acceptance", "k313_limits_changed")
    }
    limits <- utils::read.delim(limits_file, stringsAsFactors = FALSE, na.strings = "NA")
    selection <- utils::read.delim(selection_file, stringsAsFactors = FALSE, na.strings = "NA")
    rows <- k313Prepare(k313ReadRuns(acceptance_dir))
    k313CheckSeedRanges(rows, "acceptance", single_s, single_a)
    runs <- k313ShareRuns(rows)
    confirmation <- lapply(selection$sim, \(sim) k313ConfirmShare(rows, sim, selection$share[selection$sim == sim]))
    names(confirmation) <- selection$sim
    final <- vapply(confirmation, `[[`, numeric(1L), "final")
    judged <- lapply(seq_len(nrow(limits)), \(i) k313AcceptRow(limits[i, ], runs, k313SimOfOmic(limits$omic[i]),
        final[[k313SimOfOmic(limits$omic[i])]]))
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
    k313Meta(file.path(out_dir, "k313-analysis-meta.txt"), c(sprintf("mode: accept; acceptance run %s", acceptance_run),
        sprintf("limits input sha256 %s; accepted limits sha256 %s", expected, hash)))
    invisible(list(limits = limits, judged = judged, final = final, sha256 = hash))
}

k313Main <- function(args) {
    extra <- grep("=", args, fixed = TRUE, value = TRUE)
    args <- setdiff(args, extra)
    pick <- \(name) { hit <- sub(paste0("^", name, "="), "", grep(paste0("^", name, "="), extra, value = TRUE)); if (length(hit)) as.integer(hit[[1L]]) }
    if (identical(args[1L], "set") && length(args) == 4L) {
        k313SetLimits(args[4L], args[2L], args[3L], pick("single_s"), pick("single_a"))
    } else if (identical(args[1L], "accept") && length(args) == 6L) {
        k313AcceptLimits(args[4L], args[5L], args[6L], args[2L], args[3L], pick("single_s"), pick("single_a"))
    } else {
        stop("usage: k313_limits.R set <out> <setting run id> <setting dir> | accept <out> <acceptance run id> <limits> <selection> <acceptance dir> [single_s=S single_a=A]")
    }
    invisible(NULL)
}

if (sys.nframe() == 0L) k313Main(commandArgs(TRUE))
