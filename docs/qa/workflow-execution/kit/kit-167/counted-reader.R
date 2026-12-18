# KIT-167 counted reader (K167D-06): the one pinned procedure that turns the nine counted invocations' published
# tables into the D1 verdicts. Fail closed at every step: a problem stops with "no result", never a pass. Sourced beside
# plan-reader.R, gate-f7.R, gate-v9.R, checks.R and arms-k167.R. Pure over tables (`k167CountedDecide`); `k167ReadRun`
# and the command-line driver read the published run folders.
#
#   Rscript counted-reader.R <runs dir> <evidence dir> <package commit> <harness tree> <declaration commit> [<windows log>]
#
# F6 passed on all four references (feasibility.md), so V9 carries its criterion on every strain.

K167_V1_FIELDS <- c("self_missing", "group_not_tie", "unlisted_long")
K167_V9_FIELDS <- c("share", "control", sprintf("del_%02d", 1:20))
K167_V7_STAGE_LINUX <- "linux"

#' The published tables of one invocation folder (`runs/<label>`)
k167ReadRun <- function(dir) {
    rd <- function(f) utils::read.delim(file.path(dir, f), colClasses = "character", na.strings = character(),
                                        quote = "", stringsAsFactors = FALSE)
    prov <- jsonlite::fromJSON(file.path(dir, "provenance.json"), simplifyVector = FALSE)
    list(cells = rd("cells.tsv"), calls = rd("calls.tsv"), metrics = rd("metrics.tsv"),
         provenance = data.frame(request = basename(dir), phase = as.character(prov$phase),
                                 package_commit = as.character(prov$code$package_commit),
                                 harness_tree = as.character(prov$code$harness$tree),
                                 declaration_commit = as.character(prov$code$declaration$commit),
                                 stringsAsFactors = FALSE))
}

#' V7's Linux lines rendered from the eight V6 `map` units at threads 1 and 4 (route (i) of K167D-08): six lines per
#' cell in the grammar of `k167V7Lines`; the cell text carries the status counts with "," in place of ";"
k167V7LinuxLines <- function(calls, strains = K167_V7_STRAINS, threads = K167_V7_THREADS, stage = K167_V7_STAGE_LINUX) {
    units <- as.vector(outer(sprintf("v6_%s_map_t", strains), threads, paste0))
    f <- k167ReadCheckFields(calls, units, c("rows", K167_V7_FIELDS))
    unlist(lapply(units, function(u) {
        s <- sub("^v6_(.*)_map_t[14]$", "\\1", u)
        th <- sub("^.*_t([14])$", "\\1", u)
        v <- f[[u]][K167_V7_FIELDS]
        v[["status_counts"]] <- gsub(",", ";", v[["status_counts"]], fixed = TRUE)
        sprintf("KIT167 %s %s %s %s %s", stage, s, th, K167_V7_FIELDS, v)
    }), use.names = FALSE)
}

#' @param runs named list (names = plan requests) of `k167ReadRun` values
#' @param plan,expected,expect as `k167PlanCheck`
#' @param v4_expected data frame (item, expected): `expected-v4.tsv` and `expected-v4b.tsv` together (76 items)
#' @param regimes the classifier's regime table (`msrval::valClassifierRegimes()`)
#' @param windows_lines the Windows leg's `KIT167 win ...` lines (96 in all with Linux's); NULL means V7 is no result
#' @param v8_units data frame (unit, reference): the 40 counted V8 units
#' @return list(ok, lines, ...): `lines` is the text the results note carries; stops on any no-result condition
k167CountedDecide <- function(runs, plan, expected, expect, v4_expected, regimes, windows_lines = NULL, v8_units) {
    stopifnot(is.list(runs), !is.null(names(runs)))
    prov <- do.call(rbind, lapply(runs, `[[`, "provenance"))
    pc <- k167PlanCheck(plan, lapply(runs, `[[`, "cells"), prov, expected, expect)
    if (!pc$ok) stop("k167CountedDecide: the run does not match the plan; no result: ", paste(pc$problems, collapse = "; "), call. = FALSE)
    calls <- do.call(rbind, lapply(runs, function(r) r$calls[, c("unit", "call_statistic")]))
    metrics <- do.call(rbind, lapply(runs, `[[`, "metrics"))
    lines <- character()
    # ---- V8: E8a, E8c, E8b per reference, per-seed rates beside each verdict ----
    mpath <- tempfile(fileext = ".tsv")
    utils::write.table(metrics, mpath, sep = "\t", quote = FALSE, row.names = FALSE)
    e8 <- stats::setNames(lapply(unique(v8_units$reference), function(r) k167E8Decide(mpath, v8_units$unit[v8_units$reference == r])),
                          unique(v8_units$reference))
    for (r in names(e8)) lines <- c(lines, k167E8Note(e8[[r]])[1:3], k167E8PerSeedLines(e8[[r]], r))
    lines <- c(lines, "The harness's comparisons.tsv carries a run-level paired_t row per metric: informational, not the E8 interval.")
    # ---- V1 (i) to (iv) per reference ----
    refs <- unname(K167_STRAIN_REFERENCE)
    v1 <- k167ReadCheckFields(calls, paste0("v1_", refs), K167_V1_FIELDS)
    v1t <- do.call(rbind, lapply(names(v1), function(u) {
        n <- as.integer(v1[[u]][c("primary", K167_V1_FIELDS)])
        data.frame(unit = u, wrong_partner = n[[1L]], self_missing = n[[2L]], group_not_tie = n[[3L]], unlisted_long = n[[4L]])
    }))
    v1_pass <- all(rowSums(v1t[, -1L]) == 0L)
    lines <- c(lines, sprintf("V1 %s: (i) wrong partners %d, (ii) self missing %d, (iii) group not tie %d, (iv) unlisted long %d",
                              v1t$unit, v1t$wrong_partner, v1t$self_missing, v1t$group_not_tie, v1t$unlisted_long),
               sprintf("V1: %s", if (v1_pass) "pass (all four counts zero on every reference)" else "FAIL"))
    # ---- V2 ----
    v2_units <- c("v2_shuffle_B36", "v2_shuffle_BPH2900", "v2_reverse_B36", "v2_reverse_BPH2900")
    v2 <- k167ReadCheckCounts(calls, v2_units)
    lines <- c(lines, sprintf("V2 %s: %d one_to_one", v2_units, v2), sprintf("V2: %s", if (all(v2 == 0L)) "pass" else "FAIL"))
    # ---- V3, descriptive ----
    v3 <- k167ReadCheckCounts(calls, "v3_B36_NCTC8325")
    lines <- c(lines, sprintf("V3 (descriptive) B36 against NCTC 8325: %d one_to_one", v3))
    # ---- V5, descriptive: agreement with the authors' hits (no rule) ----
    v5 <- k167ReadCheckFields(calls, paste0("v5_", K167_STRAINS), c("evaluable", "same_share", "ci_low", "ci_high", "resolved_share"))
    lines <- c(lines, sprintf("V5 (descriptive) %s: population %s, same partner share %s (95%% interval %s to %s), authors' accessions resolved %s, %s",
                              names(v5), vapply(v5, `[[`, "", "primary"), vapply(v5, `[[`, "", "same_share"), vapply(v5, `[[`, "", "ci_low"),
                              vapply(v5, `[[`, "", "ci_high"), vapply(v5, `[[`, "", "resolved_share"),
                              ifelse(vapply(v5, `[[`, "", "evaluable") == "1", "evaluable", "not evaluable")))
    # ---- V4: all 76 items ----
    strains <- K167_STRAINS
    v4 <- k167ReadCheckFields(calls, paste0("v4_", strains))
    obs <- do.call(rbind, lapply(v4, function(f) {
        f <- f[names(f) != "primary"]
        data.frame(item = names(f), observed = suppressWarnings(as.integer(f)), stringsAsFactors = FALSE)
    }))
    exp4 <- v4_expected
    exp4$expected <- as.integer(exp4$expected)
    if (nrow(exp4) != 76L || anyDuplicated(exp4$item) || nrow(obs) != 76L || anyDuplicated(obs$item) || anyNA(obs$observed)) {
        stop("k167CountedDecide: V4 needs 76 expected and 76 observed items, each once and numeric; no result", call. = FALSE)
    }
    cmp <- k167V4(obs, exp4)
    v4_pass <- nrow(cmp) == 76L && all(cmp$equal)
    lines <- c(lines, sprintf("V4: %d of 76 items equal; %s", sum(cmp$equal), if (v4_pass) "pass" else "FAIL"),
               if (!v4_pass) sprintf("V4 differs: %s expected %s observed %s", cmp$item[!cmp$equal], cmp$expected[!cmp$equal],
                                     cmp$observed[!cmp$equal]))
    # ---- V6 descriptive, V7 across platforms, the determinism repeat ----
    lin <- k167V7Read(k167V7LinuxLines(calls), K167_V7_STAGE_LINUX)
    win <- if (is.null(windows_lines)) list(ok = FALSE, problems = "no Windows lines", table = NULL) else k167V7Read(windows_lines, "win")
    v7 <- k167V7Compare(lin, win)
    lines <- c(lines, sprintf("V7: %s", v7$result), if (!is.null(v7$cells)) sprintf("V7 %s: decision %s, full-text %s", v7$cells$cell,
               ifelse(v7$cells$decision_equal, "equal", "DIFFERENT"), ifelse(v7$cells$full_equal, "equal", "different")),
               if (length(v7$problems)) paste("V7 problem:", v7$problems))
    rep_units <- paste0("v6_", strains, "_map_t1_rep")
    one_units <- paste0("v6_", strains, "_map_t1")
    rep <- k167ReadCheckFields(calls, rep_units, c("decision_sha256", "full_sha256"))
    one <- k167ReadCheckFields(calls, one_units, c("decision_sha256", "full_sha256"))
    det <- vapply(seq_along(strains), function(i) identical(rep[[i]][["decision_sha256"]], one[[i]][["decision_sha256"]]) &&
                      identical(rep[[i]][["full_sha256"]], one[[i]][["full_sha256"]]), NA)
    lines <- c(lines, sprintf("Determinism %s: %s", strains, ifelse(det, "repeat identical to job 2", "DIFFERENT")))
    v6_units <- grep("^v6_[A-Za-z0-9]+_(map|tantan)_t4$", k167CountedCheckUnits()$unit, value = TRUE)
    v6 <- k167ReadCheckCounts(calls, v6_units)
    lines <- c(lines, sprintf("V6 (descriptive) %s: %d one_to_one", v6_units, v6))
    # ---- V9 per strain: jackknife lower limit >= 0.80 and the shuffled control <= 0.05 ----
    v9 <- k167ReadCheckFields(calls, paste0("v9_", strains), c("primary", K167_V9_FIELDS))
    v9t <- do.call(rbind, lapply(names(v9), function(u) {
        f <- v9[[u]]
        del <- suppressWarnings(as.numeric(f[sprintf("del_%02d", 1:20)]))
        dec <- if (anyNA(del) || is.na(suppressWarnings(as.numeric(f[["share"]])))) {
            list(decision = "no_decision", ci_low = NA_real_, reason = "an undefined deletion value or share")
        } else {
            k167V9Decide(list(share = as.numeric(f[["share"]]), deletions = del), regimes)
        }
        ctl <- as.numeric(f[["control"]])
        data.frame(unit = u, share = as.numeric(f[["share"]]), ci_low = dec$ci_low, control = ctl, decision = dec$decision,
                   verdict = if (dec$decision == "no_decision") "no_decision" else if (dec$decision == "pass" && !is.na(ctl) && ctl <= 0.05) "pass" else "fail",
                   stringsAsFactors = FALSE)
    }))
    lines <- c(lines, sprintf("%s: share %.4f, jackknife lower limit %s, shuffled control %.4f (limit 0.05): %s", v9t$unit,
                              v9t$share, format(v9t$ci_low, digits = 4), v9t$control, v9t$verdict))
    list(ok = TRUE, lines = lines, e8 = e8, v1 = v1t, v2 = v2, v4 = cmp, v7 = v7, determinism = stats::setNames(det, strains), v9 = v9t)
}

if (sys.nframe() == 0L && length(commandArgs(trailingOnly = TRUE)) >= 5L) {
    a <- commandArgs(trailingOnly = TRUE)
    kit <- "docs/qa/workflow-execution/kit/kit-167"
    for (f in c("plan-reader.R", "gate-f7.R", "gate-v9.R", "checks.R", "arms-k167.R", "construct-v8.R")) source(file.path(kit, f))
    ev <- a[[2L]]
    plan <- utils::read.delim(file.path(ev, "design-invocations.tsv"), colClasses = "character")
    expected <- utils::read.delim(file.path(ev, "expected-cells.tsv"), colClasses = "character")
    runs <- stats::setNames(lapply(plan$request, function(r) k167ReadRun(file.path(a[[1L]], r))), plan$request)
    v4 <- rbind(utils::read.delim(file.path(kit, "expected-v4.tsv"), colClasses = "character"),
                utils::read.delim(file.path(kit, "v4-retrieval", "expected-v4b.tsv"), colClasses = "character"))
    v8 <- do.call(rbind, lapply(K167_V8_REFERENCES, function(r) data.frame(
        unit = utils::read.delim(file.path(ev, sprintf("units-v8_%s.tsv", r)), colClasses = "character")$unit, reference = r)))
    win <- if (length(a) >= 6L) readLines(a[[6L]], warn = FALSE) else NULL
    if (!is.null(win)) win <- sub("^[^K]*(KIT167 )", "\\1", win)
    res <- k167CountedDecide(runs, plan, expected, list(phase = "counted", package_commit = a[[3L]], harness_tree = a[[4L]],
                             declaration_commit = a[[5L]]), v4, msrval::valClassifierRegimes(
                                 jsonlite::fromJSON(file.path(ev, "declaration.json"), simplifyVector = FALSE), ev), win, v8)
    cat(res$lines, sep = "\n")
}
