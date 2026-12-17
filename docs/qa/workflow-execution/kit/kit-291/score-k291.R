# KIT-291 (VAL-448, VAL-449): the scoring of the guard arms G1 and G2 against G0 (GA with the guard's report) on KIT-188's harness.
# Evidence code under docs/qa: no package code. Derived from score-k188.R (ae666088981fb8c944c7c41cb32183f4546e4858b5f3f207e4a20ecec0acbe64);
# its declared diff from that file (K291-10):
#   kept: the per-data-set aggregation of one arm (the pooled S1, S2, S3, power and gross_common, the gate and has_da rules of 38.2 (2) and (3)),
#     the Clopper-Pearson and t limits, the failure edge at 0.025 / family, the 5 % gate.
#   replaced: the arms (G0, G1, G2 beside NO and OR), the family (288), the estimands (S5w; the paired margins of P4: S1, S2, S3 at +0.01, the power
#     loss at 0.02, gross1 at +0.005), the classification rules A1 to A3 and the cases M1 to M7 of 6.3 and 6.4, and the replay (X6) and tested-set (X9)
#     checks.
#   added: `calibrate` (the thresholds of 4.4 from the calibration's diagnostics) and `selftest` (X8: the scorer on constructed rows).
#
# Usage:
#   Rscript score-k291.R counted <k291 rows dir> <KIT-188 rows dir> <run set tsv> <out dir>
#   Rscript score-k291.R gate1 <k291 rows dir> <KIT-188 rows dir> <run set tsv> <out dir>   (stage 1: X6, X9, thresholds, futility, the P5 rule)
#   Rscript score-k291.R calibrate <calibration diag dir> <out dir>
#   Rscript score-k291.R selftest <out dir>
# A stop (stop()) from X6 or X9 is an instrument failure: nothing is scored around it.

options(warnPartialMatchDollar = TRUE)
globalCallingHandlers(warning = function(w) {
    if (grepl("partial match of", tolower(conditionMessage(w)), fixed = TRUE)) stop(paste("partial-match guard:", conditionMessage(w)), call. = FALSE)
})

FAMILY <- 288L
R_DECLARED <- 400L
EDGES <- c(S5w = 0.01, S1 = 0.01, S2 = 0.01, S3 = 0.01, power = 0.02, gross1 = 0.005)
GATE_EDGE <- 0.05
D_MIN_DECLARED <- 4 # the declaration's calibrated thresholds (K291C-03): a counted row at any other value stops the scoring
C_MAX_DECLARED <- 1.5
GUARDS <- c("G1", "G2")
SCENARIOS <- c("N0", "N1", "E0", "E1", "N2", "E2")
MASKS <- c("none", "vd5", "vd20")
CELLS <- c("L12", "M12")
GRID_D <- 1:4
GRID_C <- c(1.5, 2, 3, 5, 10, 30, 100, 300, 1000)
num <- function(x) suppressWarnings(as.numeric(x))
pooled <- function(num, den) if (sum(den, na.rm = TRUE) > 0) sum(num, na.rm = TRUE) / sum(den, na.rm = TRUE) else NA_real_
clopper <- function(x, n, level) c(lower = if (x == 0) 0 else stats::qbeta(1 - level, x, n - x + 1),
    upper = if (x == n) 1 else stats::qbeta(level, x + 1, n - x))
writeTable <- function(x, path) utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

NUMERIC_COLUMNS <- c("rep", "n_T", "n_tested", "lost", "n_null", "null_p05", "null_p01", "calls", "false_calls", "true_calls", "any_call", "fdp",
    "power", "n_planted", "gross1", "n_common", "s5", "or_s5", "gross1_common", "or_gross1_common", "err_max", "k", "w_features", "w_with", "w_off_df",
    "w_off_vif", "s5w", "da_seconds")

# ---- the per-data-set aggregation of one arm (score-k188.R's, restricted to what the margins and S5w need) --------------------------
datasetOf <- function(rows) {
    main <- rows[rows$scoreset %in% "T", , drop = FALSE]
    key <- c("cell", "scenario", "mask", "rep", "arm")
    groups <- split(main, main[key], drop = TRUE)
    do.call(rbind, lapply(groups, function(x) {
        has_da <- any(!x$status %in% c("crashed", "refused", "no_da", "not_run"))
        gate <- any(x$status %in% c("crashed", "refused", "no_da", "dropped"))
        data.frame(x[1L, key], has_da = has_da, gate = gate,
            S1 = pooled(x$null_p05 * x$n_null, x$n_null), S2 = mean(x$any_call, na.rm = TRUE),
            S3 = if (sum(x$calls, na.rm = TRUE) > 0) sum(x$false_calls, na.rm = TRUE) / sum(x$calls, na.rm = TRUE) else 0,
            power = pooled(x$true_calls, x$n_planted), gross_common = pooled(x$gross1_common * x$n_common, x$n_common),
            S5w = if (all(is.na(x$s5w))) 0 else suppressWarnings(max(x$s5w, na.rm = TRUE)),
            w_off = sum(x$w_off_df, x$w_off_vif, na.rm = TRUE), tested = paste(sort(unique(paste(x$assay, x$contrast, x$tested_hash))), collapse = "|"),
            stringsAsFactors = FALSE)
    }))
}

# ---- the classifications -----------------------------------------------------------------------------------------------------
#' S5w (6.1, 6.3): events in n data sets; meets when the one-sided 97.5 % Clopper-Pearson upper limit is below the edge, fails when the lower limit at
#' 0.025 / family is at or above it.
s5wClass <- function(events, n, no_result = FALSE) {
    if (no_result) return(list(class = "no result", mean = NA_real_, upper = NA_real_, lower = NA_real_, n = n, nonzero = events))
    upper <- clopper(events, n, 0.975)[["upper"]]
    lower <- clopper(events, n, 1 - 0.025 / FAMILY)[["lower"]]
    list(class = if (upper < EDGES[["S5w"]]) "meets" else if (lower >= EDGES[["S5w"]]) "fails" else "not determined", mean = events / n,
        upper = upper, lower = lower, n = n, nonzero = events)
}
#' A paired margin (6.1, 6.3): d is the worsening per data set (guard minus G0; for power G0 minus the guard).
marginClass <- function(d, margin, no_result = FALSE) {
    if (no_result) return(list(class = "no result", mean = NA_real_, upper = NA_real_, lower = NA_real_, n = 0L, nonzero = NA_integer_))
    d <- d[is.finite(d)]
    n <- length(d)
    if (n < 2L) return(list(class = "not determined", mean = NA_real_, upper = NA_real_, lower = NA_real_, n = n, nonzero = sum(d != 0)))
    se <- stats::sd(d) / sqrt(n)
    upper <- mean(d) + stats::qt(0.975, n - 1L) * se
    lower <- mean(d) - stats::qt(1 - 0.025 / FAMILY, n - 1L) * se
    list(class = if (upper < margin) "meets" else if (lower >= margin) "fails" else "not determined", mean = mean(d), upper = upper, lower = lower, n = n,
        nonzero = sum(d != 0))
}

#' The 288 classifications and the rules A1 to A3 over a data-set table (columns of `datasetOf`, with G0, G1, G2, OR arms).
classifyAll <- function(dataset) {
    conditions <- list()
    for (cell in CELLS) for (mask in MASKS) for (scenario in SCENARIOS) {
        g0 <- dataset[dataset$cell == cell & dataset$scenario == scenario & dataset$mask == mask & dataset$arm == "G0", , drop = FALSE]
        for (guard in GUARDS) {
            g <- dataset[dataset$cell == cell & dataset$scenario == scenario & dataset$mask == mask & dataset$arm == guard, , drop = FALSE]
            if (!nrow(g) || !nrow(g0)) next
            paired <- merge(g[c("rep", "has_da", "gate", "S1", "S2", "S3", "power", "gross_common", "S5w")],
                g0[c("rep", "has_da", "S1", "S2", "S3", "power", "gross_common")], by = "rep", suffixes = c("", "_g0"))
            both <- paired$has_da & paired$has_da_g0
            R <- nrow(g)
            no_result <- sum(g$gate) / R > GATE_EDGE
            base <- data.frame(cell = cell, mask = mask, scenario = scenario, guard = guard, R = R, n_gate = sum(g$gate), no_result = no_result,
                stringsAsFactors = FALSE)
            add <- function(estimand, cls) conditions[[length(conditions) + 1L]] <<- cbind(base, estimand = estimand, as.data.frame(cls, stringsAsFactors = FALSE))
            if (!identical(mask, "none")) {
                used <- g[g$has_da, , drop = FALSE]
                add("S5w", s5wClass(sum(used$S5w), nrow(used), no_result))
            } else {
                # the none mask is G0's own rows (5.2): no feature can fail the guard there
                add("S5w", s5wClass(0L, sum(g$has_da), no_result))
            }
            pick <- function(name, sign = 1) sign * (paired[[name]] - paired[[paste0(name, "_g0")]])[both]
            if (startsWith(scenario, "N")) {
                add("S1", marginClass(pick("S1"), EDGES[["S1"]], no_result))
                add("S2", marginClass(pick("S2"), EDGES[["S2"]], no_result))
            } else {
                add("S3", marginClass(pick("S3"), EDGES[["S3"]], no_result))
                add("power", marginClass(pick("power", -1), EDGES[["power"]], no_result))
            }
            add("gross1", marginClass(pick("gross_common"), EDGES[["gross1"]], no_result))
        }
    }
    conditions <- do.call(rbind, conditions)
    rownames(conditions) <- NULL
    conditions[, c("cell", "mask", "scenario", "guard", "estimand", "R", "n_gate", "no_result", "class", "mean", "upper", "lower", "n", "nonzero")]
}
#' A1 to A3 and the verdict per guard (6.3).
verdictOf <- function(conditions) {
    do.call(rbind, lapply(GUARDS, function(guard) {
        x <- conditions[conditions$guard == guard, , drop = FALSE]
        masked <- x$mask != "none"
        s5w <- x[x$estimand == "S5w" & masked, , drop = FALSE]
        margins <- x[x$estimand != "S5w", , drop = FALSE]
        a1 <- nrow(s5w) == 24L && all(s5w$class == "meets")
        a1_fails <- any(s5w$class == "fails")
        a2_fails <- any(margins$class == "fails")
        a2 <- nrow(margins) > 0L && all(margins$class == "meets")
        a3 <- !any(x$no_result)
        adoptable <- a1 && a2 && a3
        not_adoptable <- a1_fails || a2_fails
        data.frame(guard = guard, A1 = a1, A1_fails = a1_fails, A2 = a2, A2_fails = a2_fails, A3 = a3,
            S5w_events_not_determined = sum(s5w$class == "not determined"), margins_not_determined = sum(margins$class == "not determined"),
            verdict = if (adoptable) "adoptable" else if (not_adoptable) "not adoptable" else "inconclusive", stringsAsFactors = FALSE)
    }))
}
#' The case of 6.4 from the two verdicts (M1 to M5; M6 and M7 are reported beside it by the caller).
caseOf <- function(verdicts) {
    v <- stats::setNames(verdicts$verdict, verdicts$guard)
    if (v[["G1"]] == "adoptable" && v[["G2"]] == "adoptable") "M3"
    else if (v[["G1"]] == "adoptable") "M1"
    else if (v[["G2"]] == "adoptable") "M2"
    else if (v[["G1"]] == "not adoptable" && v[["G2"]] == "not adoptable") "M4"
    else "M5"
}

# ---- X6, X9 ---------------------------------------------------------------------------------------------------------------------
X6_DROP <- c("job", "seconds", "warnings", "warning_classes", "smoke", "arm", "mamp_sigma_min", "mamp_e_max", "mamp_planted_share", "mamp_slope",
    "mamp_cf_n", "mamp_cf_singular", "mamp_cf_log10kappa", "mdf_null05", "mdf_null05_reduced", "mdf_df_le_k", "mdf_tested", "guard", "guard_threshold",
    "call_order", "da_seconds", "da_warning_classes", "w_features", "w_with", "w_off_df", "w_off_vif", "s5w", "tested_hash")
#' G0's rows on the replay sample equal KIT-188's GA rows (and OR's and NO's equal KIT-188's), on the written columns.
replayCheck <- function(mine, kit188, arm_mine, arm_kit188, keys) {
    columns <- setdiff(intersect(names(mine), names(kit188)), X6_DROP)
    pick <- function(x, arm) {
        # K291C-01: the replay keys are the run set's (cell, scenario, mask, rep) keys with rep <= 20; KIT-188's `none` rows have no counterpart here
        x <- x[x$arm == arm & x$scoreset %in% "T" & paste(x$cell, x$scenario, x$mask, x$rep) %in% keys, columns, drop = FALSE]
        x[do.call(order, x[c("cell", "scenario", "mask", "rep", "assay", "contrast")]), , drop = FALSE]
    }
    a <- pick(mine, arm_mine)
    b <- pick(kit188, arm_kit188)
    rownames(a) <- rownames(b) <- NULL
    differ <- if (nrow(a) == nrow(b)) names(a)[!vapply(names(a), function(n) identical(as.character(a[[n]]), as.character(b[[n]])), NA)] else "rows"
    data.frame(check = "X6", arm = arm_mine, against = arm_kit188, rows = nrow(a), rows_kit188 = nrow(b), pass = nrow(a) > 0L && nrow(a) == nrow(b) && !length(differ),
        differ = paste(differ, collapse = ","), stringsAsFactors = FALSE)
}
#' K291C-03: every G1 row carries the declared d_min and every G2 row the declared c_max (the simulator's own defaults are the not-chosen P2 values).
thresholdCheck <- function(mine) {
    ok <- function(arm, declared) {
        v <- num(mine$guard_threshold[mine$arm == arm])
        length(v) > 0L && !anyNA(v) && all(v == declared)
    }
    data.frame(check = "threshold", arm = c("G1", "G2"), declared = c(D_MIN_DECLARED, C_MAX_DECLARED), pass = c(ok("G1", D_MIN_DECLARED), ok("G2", C_MAX_DECLARED)),
        stringsAsFactors = FALSE)
}
#' X9: the tested set of each guard arm equals G0's in every family of every data set.
testedCheck <- function(dataset) {
    g0 <- dataset[dataset$arm == "G0", c("cell", "scenario", "mask", "rep", "tested")]
    do.call(rbind, lapply(GUARDS, function(guard) {
        g <- dataset[dataset$arm == guard, c("cell", "scenario", "mask", "rep", "tested")]
        m <- merge(g, g0, by = c("cell", "scenario", "mask", "rep"), suffixes = c("", "_g0"))
        data.frame(check = "X9", arm = guard, data_sets = nrow(m), pass = all(m$tested == m$tested_g0), differ = sum(m$tested != m$tested_g0), stringsAsFactors = FALSE)
    }))
}

# ---- the calibration (4.4) ---------------------------------------------------------------------------------------------------------
#' The least restrictive grid value with zero S5w events in every calibration data set, per guard, from G0's per-feature table (the features with an
#' error above 5 log2, with their residual df and relative inflation) and the grid counts (the share moved off W).
calibrate <- function(diag_dir, out_dir) {
    read <- function(kind) {
        files <- list.files(diag_dir, pattern = sprintf("^%s-.*\\.tsv\\.gz$", kind), full.names = TRUE, recursive = TRUE)
        tables <- lapply(files, function(f) utils::read.delim(gzfile(f), stringsAsFactors = FALSE, na.strings = "NA", colClasses = "character"))
        # the cells' tables differ in their observed-count columns (obs_A to obs_E): the union of columns, missing ones NA
        every <- unique(unlist(lapply(tables, names)))
        do.call(rbind, lapply(tables, function(x) {
            for (missing in setdiff(every, names(x))) x[[missing]] <- NA_character_
            x[every]
        }))
    }
    extreme <- read("extreme")
    grid <- read("grid")
    extreme <- extreme[extreme$selected == "extreme", , drop = FALSE]
    for (column in c("rep", "resid_df", "vif_plain", "vif_rel", "err_G0")) extreme[[column]] <- num(extreme[[column]])
    sets <- unique(grid[c("cell", "scenario", "rep")])
    n_sets <- nrow(sets)
    events <- function(fails) {
        kept <- extreme[!(fails %in% TRUE), , drop = FALSE]
        nrow(unique(kept[c("cell", "scenario", "rep")]))
    }
    # IR1-01: not estimable is a missing inflation (the fit gives no coefficient); "Inf" is estimable and fails every c_max
    estimable <- !is.na(extreme$vif_plain)
    table <- rbind(
        data.frame(guard = "G1", value = GRID_D, events = vapply(GRID_D, function(d) events(estimable & extreme$resid_df < d), 0L), stringsAsFactors = FALSE),
        data.frame(guard = "G2", value = GRID_C, events = vapply(GRID_C, function(cm) events(estimable & !is.na(extreme$vif_rel) & extreme$vif_rel > cm), 0L),
            stringsAsFactors = FALSE))
    table$data_sets <- n_sets
    grid_numeric <- grid
    for (column in setdiff(names(grid_numeric), c("cell", "scenario", "mask", "assay", "comparison"))) grid_numeric[[column]] <- num(grid_numeric[[column]])
    share <- function(guard, value) {
        column <- if (identical(guard, "G1")) sprintf("df%d", value) else sprintf("vif%s", gsub(".", "p", format(value), fixed = TRUE))
        c(moved = sum(grid_numeric[[paste0(column, "_all")]]) / sum(grid_numeric$n_all),
            planted_moved = sum(grid_numeric[[paste0(column, "_planted")]]) / max(1, sum(grid_numeric$n_planted)))
    }
    shares <- t(mapply(share, table$guard, table$value))
    table$share_moved <- shares[, "moved"]
    table$share_planted_moved <- shares[, "planted_moved"]
    chosen <- do.call(rbind, lapply(GUARDS, function(guard) {
        x <- table[table$guard == guard & table$events == 0L, , drop = FALSE]
        # least restrictive: the smallest d_min, the largest c_max
        value <- if (nrow(x)) (if (identical(guard, "G1")) min(x$value) else max(x$value)) else
            (if (identical(guard, "G1")) max(table$value[table$guard == guard]) else min(table$value[table$guard == guard]))
        data.frame(guard = guard, threshold = value, reached_rule = nrow(x) > 0L, stringsAsFactors = FALSE)
    }))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    writeTable(table, file.path(out_dir, "calibration-grid.tsv"))
    writeTable(chosen, file.path(out_dir, "calibration-thresholds.tsv"))
    list(table = table, chosen = chosen)
}

# ---- the counted run ---------------------------------------------------------------------------------------------------------------
readRows <- function(dir, jobs = NULL) {
    files <- list.files(dir, pattern = "\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)
    rows <- do.call(rbind, lapply(files, function(f) utils::read.delim(gzfile(f), stringsAsFactors = FALSE, na.strings = "NA", colClasses = "character")))
    if (!is.null(jobs)) rows <- rows[rows$job %in% jobs, , drop = FALSE]
    for (column in intersect(NUMERIC_COLUMNS, names(rows))) rows[[column]] <- num(rows[[column]])
    rows
}
countedRun <- function(rows_dir, kit188_dir, runset_file, out_dir) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    mine <- readRows(rows_dir, "k291")
    if ("smoke" %in% names(mine) && any(mine$smoke %in% "1")) stop("KIT-291 scoring refuses: an input carries the smoke flag")
    if (any(mine$status %in% "instrument")) stop("KIT-291 scoring stops: an instrument row (an instrument defect, VAL-54)")
    kit188 <- readRows(kit188_dir, "deciding")
    kit188 <- kit188[kit188$cell %in% CELLS, , drop = FALSE]
    runset <- utils::read.delim(runset_file, stringsAsFactors = FALSE, colClasses = "character")
    ran <- paste(runset$cell, runset$scenario, runset$mask, runset$rep)
    # X6: the replay sample (data sets 1 to 20) of the re-run arms against KIT-188's rows; a failure is M7 and stops scoring
    replay_keys <- ran[as.integer(runset$rep) <= 20L]
    thresholds <- thresholdCheck(mine)
    writeTable(thresholds, file.path(out_dir, "checks-threshold.tsv"))
    if (any(!thresholds$pass)) stop("KIT-291 scoring stops: guard_threshold is not the declared value on every G1 and G2 row (an instrument defect)")
    replay <- rbind(replayCheck(mine, kit188, "G0", "GA", replay_keys), replayCheck(mine, kit188, "OR", "OR", replay_keys), replayCheck(mine, kit188, "NO", "NO", replay_keys))
    writeTable(replay, file.path(out_dir, "checks-x6.tsv"))
    if (any(!replay$pass)) stop(sprintf("KIT-291 scoring stops: X6 failed (%s): M7, return to the owner", paste(replay$arm[!replay$pass], collapse = ",")))
    # the skipped data sets (no re-run): KIT-188's GA rows stand for G0, G1 and G2 (5.2; declared), with no feature tested with W
    skipped <- kit188[kit188$arm == "GA" & kit188$scoreset %in% "T" & kit188$mask %in% MASKS &
        !paste(kit188$cell, kit188$scenario, kit188$mask, kit188$rep) %in% ran, , drop = FALSE]
    for (column in setdiff(names(mine), names(skipped))) skipped[[column]] <- NA
    skipped$s5w <- 0
    copies <- do.call(rbind, lapply(c("G0", "G1", "G2"), function(arm) {
        x <- skipped
        x$arm <- arm
        x$tested_hash <- x$n_tested
        x[names(mine)]
    }))
    all_rows <- rbind(mine[mine$arm %in% c("G0", "G1", "G2"), , drop = FALSE], copies)
    dataset <- datasetOf(all_rows)
    writeTable(dataset, file.path(out_dir, "dataset.tsv"))
    # R per condition: every declared data set of every arm is present
    counts <- stats::aggregate(rep ~ cell + scenario + mask + arm, dataset, function(x) length(unique(x)))
    if (any(counts$rep != R_DECLARED)) stop(sprintf("KIT-291 scoring stops: %d (cell, scenario, mask, arm) hold fewer than %d data sets", sum(counts$rep != R_DECLARED), R_DECLARED))
    x9 <- testedCheck(dataset)
    writeTable(x9, file.path(out_dir, "checks-x9.tsv"))
    if (any(!x9$pass)) stop("KIT-291 scoring stops: X9, a guard arm's tested set differs from G0's (an instrument defect)")
    conditions <- classifyAll(dataset)
    verdicts <- verdictOf(conditions)
    writeTable(conditions, file.path(out_dir, "conditions.tsv"))
    writeTable(verdicts, file.path(out_dir, "verdicts.tsv"))
    case <- caseOf(verdicts)
    writeLines(c(sprintf("case %s", case), sprintf("%s: %s", verdicts$guard, verdicts$verdict)), file.path(out_dir, "outcome-case.txt"))
    invisible(list(conditions = conditions, verdicts = verdicts, case = case))
}

# ---- gate 1 (K291C-02): X6, X9, the threshold check, the futility of each guard and the P5 rule on stage 1 (data sets 1 to 100) ---------------
#' Futility (section 10): a guard is futile when some masked condition has a W-kept S5w event among the data sets read (one event makes A1 false at R = 400).
futilityOf <- function(dataset) {
    x <- dataset[dataset$arm %in% GUARDS & dataset$mask != "none", , drop = FALSE]
    table <- stats::aggregate(S5w ~ arm + cell + scenario + mask, x, function(v) sum(v >= 1))
    names(table)[names(table) == "S5w"] <- "events"
    table
}
#' The P5 rule: stage 2 runs unless both guards are futile; only then does the owner decide.
p5Decision <- function(futility) {
    futile <- vapply(GUARDS, function(g) any(futility$events[futility$arm == g] > 0L), NA)
    list(futile = futile, decision = if (all(futile)) "OWNER DECIDES: both guards are futile at stage 1" else
        sprintf("STAGE 2 PROCEEDS (both arms run in the same units; futile: %s)", if (any(futile)) paste(names(futile)[futile], collapse = ",") else "none"))
}
gate1Run <- function(rows_dir, kit188_dir, runset_file, out_dir) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    mine <- readRows(rows_dir, "k291")
    if ("smoke" %in% names(mine) && any(mine$smoke %in% "1")) stop("KIT-291 gate 1 refuses: an input carries the smoke flag")
    if (any(mine$status %in% "instrument")) stop("KIT-291 gate 1 stops: an instrument row (an instrument defect, VAL-54)")
    kit188 <- readRows(kit188_dir, "deciding")
    kit188 <- kit188[kit188$cell %in% CELLS, , drop = FALSE]
    runset <- utils::read.delim(runset_file, stringsAsFactors = FALSE, colClasses = "character")
    runset <- runset[as.integer(runset$rep) <= 100L, , drop = FALSE]
    ran <- paste(runset$cell, runset$scenario, runset$mask, runset$rep)
    thresholds <- thresholdCheck(mine)
    writeTable(thresholds, file.path(out_dir, "checks-threshold.tsv"))
    if (any(!thresholds$pass)) stop("KIT-291 gate 1 stops: guard_threshold is not the declared value on every G1 and G2 row (an instrument defect)")
    replay_keys <- ran[as.integer(runset$rep) <= 20L]
    replay <- rbind(replayCheck(mine, kit188, "G0", "GA", replay_keys), replayCheck(mine, kit188, "OR", "OR", replay_keys), replayCheck(mine, kit188, "NO", "NO", replay_keys))
    writeTable(replay, file.path(out_dir, "checks-x6.tsv"))
    if (any(!replay$pass)) stop(sprintf("KIT-291 gate 1 stops: X6 failed (%s): M7, return to the owner", paste(replay$arm[!replay$pass], collapse = ",")))
    dataset <- datasetOf(mine[mine$arm %in% c("G0", "G1", "G2"), , drop = FALSE])
    have <- paste(dataset$cell, dataset$scenario, dataset$mask, dataset$rep)
    for (arm in c("G0", "G1", "G2")) {
        missing <- setdiff(ran, have[dataset$arm == arm])
        if (length(missing)) stop(sprintf("KIT-291 gate 1 stops: %d stage-1 data sets have no %s rows", length(missing), arm))
    }
    writeTable(dataset, file.path(out_dir, "dataset.tsv"))
    x9 <- testedCheck(dataset)
    writeTable(x9, file.path(out_dir, "checks-x9.tsv"))
    if (any(!x9$pass)) stop("KIT-291 gate 1 stops: X9, a guard arm's tested set differs from G0's (an instrument defect)")
    futility <- futilityOf(dataset)
    writeTable(futility, file.path(out_dir, "gate1-futility.tsv"))
    decision <- p5Decision(futility)
    writeLines(c(sprintf("%s futile: %s", GUARDS, decision$futile), decision$decision), file.path(out_dir, "gate1-decision.txt"))
    invisible(decision)
}

# ---- X8: the scorer on constructed rows --------------------------------------------------------------------------------------------
#' One constructed data-set table: R data sets per (cell, scenario, mask) for G0, G1, G2 with the stated per-arm event counts and shifts.
constructed <- function(s5w_events = 0L, shift = c(S1 = 0, S2 = 0, S3 = 0, power = 0, gross = 0), gate = 0L, n = R_DECLARED) {
    rows <- list()
    for (cell in CELLS) for (mask in MASKS) for (scenario in SCENARIOS) for (arm in c("G0", "G1", "G2")) {
        index <- seq_len(n)
        guarded <- arm != "G0"
        rows[[length(rows) + 1L]] <- data.frame(cell = cell, scenario = scenario, mask = mask, rep = index, arm = arm, has_da = TRUE,
            gate = guarded & index <= gate, S1 = 0.04 + (if (guarded) shift[["S1"]] else 0), S2 = 0.04 + (if (guarded) shift[["S2"]] else 0),
            S3 = 0.05 + (if (guarded) shift[["S3"]] else 0), power = 0.8 - (if (guarded) shift[["power"]] else 0),
            gross_common = 0.01 + (if (guarded) shift[["gross"]] else 0), S5w = as.numeric(guarded & mask != "none" & index <= s5w_events),
            w_off = 0, tested = "t", stringsAsFactors = FALSE)
    }
    do.call(rbind, rows)
}
selftest <- function(out_dir) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    results <- list()
    expectClass <- function(name, got, want) results[[length(results) + 1L]] <<- data.frame(check = "X8", case = name, got = got, want = want, pass = identical(got, want),
        stringsAsFactors = FALSE)
    # a constant paired difference has zero variance: its upper limit is the difference itself
    expectClass("A1 zero events", classifyAll(constructed())$class[[1L]], "meets")
    verdict <- function(...) verdictOf(classifyAll(constructed(...)))
    expectClass("adoptable", verdict()$verdict[[1L]], "adoptable")
    expectClass("S5w: one event is not determined", verdict(s5w_events = 1L)$verdict[[1L]], "inconclusive")
    expectClass("S5w: 13 events do not fail", verdict(s5w_events = 13L)$verdict[[1L]], "inconclusive")
    expectClass("S5w: 14 events fail", verdict(s5w_events = 14L)$verdict[[1L]], "not adoptable")
    expectClass("null rate margin fails", verdict(shift = c(S1 = 0.02, S2 = 0, S3 = 0, power = 0, gross = 0))$verdict[[1L]], "not adoptable")
    expectClass("null rate within the margin", verdict(shift = c(S1 = 0.005, S2 = 0.005, S3 = 0.005, power = 0.01, gross = 0.002))$verdict[[1L]], "adoptable")
    expectClass("power loss fails", verdict(shift = c(S1 = 0, S2 = 0, S3 = 0, power = 0.05, gross = 0))$verdict[[1L]], "not adoptable")
    expectClass("gross1 margin fails", verdict(shift = c(S1 = 0, S2 = 0, S3 = 0, power = 0, gross = 0.02))$verdict[[1L]], "not adoptable")
    expectClass("gate above 5 % is no result", verdict(gate = 30L)$A3[[1L]], FALSE)
    cond <- classifyAll(constructed())
    expectClass("288 classifications over the two guards", nrow(cond), FAMILY)
    expectClass("the none mask is structurally null", all(cond$class[cond$mask == "none"] == "meets"), TRUE)
    cases <- function(g1, g2) caseOf(data.frame(guard = GUARDS, verdict = c(g1, g2), stringsAsFactors = FALSE))
    expectClass("M1", cases("adoptable", "inconclusive"), "M1")
    expectClass("M2", cases("not adoptable", "adoptable"), "M2")
    expectClass("M3", cases("adoptable", "adoptable"), "M3")
    expectClass("M4", cases("not adoptable", "not adoptable"), "M4")
    expectClass("M5", cases("inconclusive", "not adoptable"), "M5")
    # the replay and tested-set checks on constructed rows (X9, E16's way)
    rows <- data.frame(arm = "G0", scoreset = "T", rep = 1L, cell = "L12", scenario = "N0", mask = "vd20", assay = "a", contrast = "B", k = 1, stringsAsFactors = FALSE)
    keys <- "L12 N0 vd20 1"
    same <- replayCheck(rows, transform(rows, arm = "GA"), "G0", "GA", keys)
    differ <- replayCheck(rows, transform(rows, arm = "GA", k = 2), "G0", "GA", keys)
    expectClass("X6 equal rows", same$pass, TRUE)
    expectClass("X6 differing rows", differ$pass, FALSE)
    # K291C-01: KIT-188's `none` row has no counterpart here and is outside the replay keys; a masked replay row that is missing is a failure
    kit188_rows <- transform(rbind(rows, transform(rows, mask = "none")), arm = "GA")
    expectClass("X6 a KIT-188 none row the run lacks passes", replayCheck(rows, kit188_rows, "G0", "GA", keys)$pass, TRUE)
    expectClass("X6 a missing masked replay row fails", replayCheck(rows[0, ], transform(rows, arm = "GA"), "G0", "GA", keys)$pass, FALSE)
    # K291C-03: the declared thresholds on every G1 and G2 row
    thr <- data.frame(arm = c("G0", "G1", "G2"), guard_threshold = c(NA, 4, 1.5), stringsAsFactors = FALSE)
    expectClass("threshold: declared values pass", all(thresholdCheck(thr)$pass), TRUE)
    expectClass("threshold: a G1 row at 3 stops", all(thresholdCheck(rbind(thr, data.frame(arm = "G1", guard_threshold = 3)))$pass), FALSE)
    expectClass("threshold: G2 at the old default 2 stops", all(thresholdCheck(transform(thr, guard_threshold = c(NA, 4, 2)))$pass), FALSE)
    # K291C-02: futility per guard and the P5 rule
    stage1 <- constructed(s5w_events = 0L, n = 3L)
    expectClass("gate 1: no event, stage 2 proceeds", startsWith(p5Decision(futilityOf(stage1))$decision, "STAGE 2 PROCEEDS"), TRUE)
    one <- stage1
    one$S5w[one$arm == "G1" & one$cell == "L12" & one$scenario == "N1" & one$mask == "vd20" & one$rep == 2L] <- 1
    expectClass("gate 1: one guard futile, stage 2 proceeds", p5Decision(futilityOf(one))$decision, "STAGE 2 PROCEEDS (both arms run in the same units; futile: G1)")
    both <- one
    both$S5w[both$arm == "G2" & both$cell == "M12" & both$scenario == "E0" & both$mask == "vd5" & both$rep == 1L] <- 1
    expectClass("gate 1: both guards futile, the owner decides", startsWith(p5Decision(futilityOf(both))$decision, "OWNER DECIDES"), TRUE)
    nonmasked <- stage1
    nonmasked$S5w[nonmasked$arm == "G1" & nonmasked$mask == "none"] <- 1
    expectClass("gate 1: a none-mask value is not futility", any(p5Decision(futilityOf(nonmasked))$futile), FALSE)
    data <- constructed(n = 3L)
    expectClass("X9 equal tested sets", all(testedCheck(data)$pass), TRUE)
    data$tested[data$arm == "G1" & data$rep == 1L] <- "other"
    expectClass("X9 a differing tested set", all(testedCheck(data)$pass), FALSE)
    results <- do.call(rbind, results)
    writeTable(results, file.path(out_dir, "checks-x8.tsv"))
    if (any(!results$pass)) stop(sprintf("KIT-291 selftest: %d case(s) failed: %s", sum(!results$pass), paste(results$case[!results$pass], collapse = "; ")))
    invisible(results)
}

args <- commandArgs(TRUE)
mode <- args[[1L]]
if (identical(mode, "counted")) {
    stopifnot(length(args) == 5L)
    countedRun(args[[2L]], args[[3L]], args[[4L]], args[[5L]])
} else if (identical(mode, "gate1")) {
    stopifnot(length(args) == 5L)
    gate1Run(args[[2L]], args[[3L]], args[[4L]], args[[5L]])
} else if (identical(mode, "calibrate")) {
    stopifnot(length(args) == 3L)
    calibrate(args[[2L]], args[[3L]])
} else if (identical(mode, "selftest")) {
    stopifnot(length(args) == 2L)
    selftest(args[[2L]])
} else stop("usage: Rscript score-k291.R counted|gate1|calibrate|selftest ...")
