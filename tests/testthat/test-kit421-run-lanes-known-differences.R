# KIT-421: the lanes step of the installer compares the bundle's GUI-entry records with oracles frozen on the reference-BLAS
# Linux runner. packaging/verify/run-lanes.R passes a lane when its differences are exactly the known platform differences of
# the runner (counted, named steps, the oracle-side digest pinned) and fails on anything else. The classifier and the table are
# top-level definitions of that script; the script itself is never sourced (it reads the command line, loads the package and
# quits), so they are extracted by name. packaging/ is not in the built package (.Rbuildignore), hence the skip.
# On the base commit the classifier does not exist: every test_that block fails at its first assertion.

laneScriptPath <- testthat::test_path("..", "..", "packaging", "verify", "run-lanes.R")

laneFunctions <- function() {
    testthat::skip_if_not(file.exists(laneScriptPath), "packaging/ is not part of the built package")
    expressions <- as.list(parse(laneScriptPath, keep.source = FALSE))
    env <- new.env(parent = baseenv())
    for (name in c("knownPlatformDifferences", "detectLanePlatform", "classifyLanes")) {
        found <- Filter(function(e) is.call(e) && identical(e[[1L]], as.name("<-")) && identical(e[[2L]], as.name(name)), expressions)
        if (length(found) == 1L) assign(name, eval(found[[1L]][[3L]], envir = env), envir = env)
    }
    env
}

# The rows the script would write for `lane` on `platform` when only the known rows differ, and the matching failures.
plantedLane <- function(fns, platform, lane) {
    known <- Filter(function(entry) platform %in% entry$platforms && identical(entry$lane, lane), fns$knownPlatformDifferences())
    rows <- do.call(rbind, lapply(known, function(entry) data.frame(lane = lane, step = names(entry$oracle), field = entry$field,
        key = entry$key, kind = entry$kind, runner = "r", oracle = unname(entry$oracle), stringsAsFactors = FALSE)))
    steps <- unique(if (is.null(rows)) character() else rows$step)
    list(rows = rows, failures = failuresAt(lane, steps))
}

failuresAt <- function(lane, steps) {
    data.frame(lane = rep(lane, length(steps)), class = rep("expectation_failure", length(steps)),
        message = sprintf("Expected `steps[[id]]` to be identical to `oracle$steps[[id]]`. Differences: x %s at step '%s' (oracle abc123)", lane, steps),
        stringsAsFactors = FALSE)
}

summaryOf <- function(lanes, failed = 0L, errors = 0L, passed = 10L) {
    data.frame(lane = lanes, passed = passed, failed = failed, errors = errors, stringsAsFactors = FALSE)
}

# One platform's whole planted run: every lane that has a known row, plus a clean lane (prot_dia).
plantedRun <- function(fns, platform) {
    lanes <- c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq_fragpipe")
    parts <- lapply(lanes, function(lane) plantedLane(fns, platform, lane))
    rows <- do.call(rbind, lapply(parts, `[[`, "rows"))
    failures <- do.call(rbind, lapply(parts, `[[`, "failures"))
    list(lanes = lanes, rows = rows, failures = failures,
        summary = summaryOf(lanes, failed = vapply(parts, function(p) nrow(p$failures), 0L)))
}

verdictOf <- function(fns, platform, run) {
    fns$classifyLanes(platform, run$summary, run$rows, run$failures)
}

test_that("KIT-421: the classifier and the known table exist in run-lanes.R and use base R only", {
    fns <- laneFunctions()
    expect_true(is.function(fns$classifyLanes) && is.function(fns$detectLanePlatform) && is.function(fns$knownPlatformDifferences))
    if (!is.function(fns$classifyLanes)) return(invisible())
    table <- fns$knownPlatformDifferences()
    expect_length(table, 5L)
    pins <- unlist(lapply(table, function(entry) entry$oracle))
    expect_true(all(grepl("^[0-9a-f]{64}$", pins)))
    counts <- vapply(table, function(entry) length(entry$oracle), 0L)
    expect_identical(sort(counts), c(6L, 6L, 6L, 6L, 9L))
    # nothing but base R: the definitions are evaluated in an environment whose parent is baseenv()
    expect_identical(environmentName(parent.env(environment(fns$classifyLanes))), "base")
})

test_that("KIT-421: the platform comes from /etc/os-release or the OS type; anything else is unknown", {
    fns <- laneFunctions()
    expect_true(is.function(fns$detectLanePlatform))
    if (!is.function(fns$detectLanePlatform)) return(invisible())
    made <- character()
    on.exit(unlink(made), add = TRUE)
    release <- function(text) {
        path <- tempfile(fileext = ".release")
        writeLines(text, path)
        made <<- c(made, path)
        path
    }
    expect_identical(fns$detectLanePlatform("windows", "/nonexistent"), "windows")
    expect_identical(fns$detectLanePlatform("unix", release(c('NAME="Ubuntu"', 'VERSION_ID="22.04"', "ID=ubuntu"))), "ubuntu-22.04")
    expect_identical(fns$detectLanePlatform("unix", release(c("ID=ubuntu", 'VERSION_ID="24.04"'))), "ubuntu-24.04")
    expect_identical(fns$detectLanePlatform("unix", "/nonexistent/os-release"), "unknown")
    expect_identical(fns$detectLanePlatform("unix", release("NAME=something")), "unknown")
})

test_that("KIT-421: exactly the known rows of each platform pass, and are printed as KNOWN with FPRINT", {
    fns <- laneFunctions()
    expect_true(is.function(fns$classifyLanes))
    if (!is.function(fns$classifyLanes)) return(invisible())
    # KIT-440: the counts come from the table (the Linux rows change with the platforms the reference BLAS brings to the oracle)
    table <- fns$knownPlatformDifferences()
    expected_known <- vapply(c("ubuntu-22.04", "ubuntu-24.04", "windows"), function(platform) sum(vapply(table, function(entry) platform %in% entry$platforms, NA)), 0L)
    for (platform in names(expected_known)) {
        verdict <- verdictOf(fns, platform, plantedRun(fns, platform))
        expect_true(verdict$passed, info = platform)
        expect_identical(verdict$known, expected_known[[platform]], info = platform)
        expect_identical(verdict$unexpected, 0L, info = platform)
        expect_true(all(startsWith(verdict$lines, "FPRINT LANES ")), info = platform)
        expect_identical(sum(grepl("^FPRINT LANES KNOWN ", verdict$lines)), expected_known[[platform]], info = platform)
        expect_true(any(grepl("^FPRINT LANES VERDICT passed", verdict$lines)), info = platform)
    }
    windows <- plantedRun(fns, "windows")
    expect_identical(nrow(windows$failures), 9L)
    expect_identical(sum(windows$rows$field == "states"), 9L)
    # a lane with no difference and no failure still passes
    clean <- fns$classifyLanes("windows", summaryOf("metab_lc"), NULL, failuresAt("metab_lc", character()))
    expect_true(clean$passed)
})

test_that("KIT-421: a difference that is not a known row fails the step", {
    fns <- laneFunctions()
    expect_true(is.function(fns$classifyLanes))
    if (!is.function(fns$classifyLanes)) return(invisible())
    run <- plantedRun(fns, "windows") # KIT-440: the Windows limpa rows are non-optional on every table
    extra <- function(...) {
        row <- data.frame(lane = "prot_dia", step = "da", field = "states", key = "x", kind = "digest", runner = "r", oracle = "o", stringsAsFactors = FALSE)
        for (name in names(list(...))) row[[name]] <- list(...)[[name]]
        row
    }
    other <- run
    other$rows <- rbind(run$rows, extra())
    other$failures <- rbind(run$failures, failuresAt("prot_dia", "da"))
    other$summary$failed[other$summary$lane == "prot_dia"] <- 1L
    verdict <- verdictOf(fns, "windows", other)
    expect_false(verdict$passed)
    expect_true(any(grepl("^FPRINT LANES UNEXPECTED prot_dia ", verdict$lines)))
    expect_true(any(grepl("^FPRINT LANES VERDICT failed", verdict$lines)))
    # kind discrete is never known, even on a known key
    discrete <- run
    discrete$rows$kind[[1L]] <- "discrete"
    expect_false(verdictOf(fns, "windows", discrete)$passed)
    # another key of a known lane
    key <- run
    key$rows$key[[1L]] <- "results/proteomics/da_proteins/other.tsv"
    expect_false(verdictOf(fns, "windows", key)$passed)
})

test_that("KIT-421: a known row that is missing, counted 5 or 7, on other steps or against another oracle digest fails", {
    fns <- laneFunctions()
    expect_true(is.function(fns$classifyLanes))
    if (!is.function(fns$classifyLanes)) return(invisible())
    # KIT-440: the non-optional row exercised is the Windows limpa artifacts row (6 steps); its states row (9 steps) keeps the
    # failure steps, so only the artifacts row changes in each case
    run <- plantedRun(fns, "windows")
    artifacts <- which(run$rows$lane == "prot_dia_limpa" & run$rows$field == "artifacts")
    expect_length(artifacts, 6L)
    drop_steps <- function(run, steps) {
        run$rows <- run$rows[!(run$rows$lane == "prot_dia_limpa" & run$rows$field == "artifacts" & run$rows$step %in% steps), , drop = FALSE]
        run
    }
    # all six missing: the runner agrees with the oracle, the table is stale
    none <- drop_steps(run, run$rows$step[artifacts])
    verdict <- verdictOf(fns, "windows", none)
    expect_false(verdict$passed)
    expect_true(any(grepl("known row absent", verdict$lines)))
    # five of six
    expect_false(verdictOf(fns, "windows", drop_steps(run, "summary_export"))$passed)
    # seven: one more step with the same key
    seven <- run
    seven$rows <- rbind(run$rows, transform(run$rows[artifacts[[1L]], ], step = "summary_extra"))
    seven$failures <- rbind(run$failures, failuresAt("prot_dia_limpa", "summary_extra"))
    seven$summary$failed[seven$summary$lane == "prot_dia_limpa"] <- nrow(seven$failures)
    expect_false(verdictOf(fns, "windows", seven)$passed)
    # the same key and the right number of rows, one step renamed
    renamed <- run
    renamed$rows$step[artifacts[[1L]]] <- "summary_other"
    expect_false(verdictOf(fns, "windows", renamed)$passed)
    # the right steps against another oracle digest (a re-freeze moved the oracle)
    refrozen <- run
    refrozen$rows$oracle[artifacts[[1L]]] <- strrep("0", 64L)
    expect_false(verdictOf(fns, "windows", refrozen)$passed)
})

test_that("KIT-421: the known rows of another platform, and an unknown platform, fail", {
    fns <- laneFunctions()
    expect_true(is.function(fns$classifyLanes))
    if (!is.function(fns$classifyLanes)) return(invisible())
    windows <- plantedRun(fns, "windows")
    expect_false(verdictOf(fns, "ubuntu-22.04", windows)$passed)
    expect_false(verdictOf(fns, "ubuntu-24.04", windows)$passed)
    linux24 <- plantedRun(fns, "ubuntu-24.04")
    expect_false(verdictOf(fns, "windows", linux24)$passed)
    for (platform in c("unknown", "ubuntu-26.04", "debian-12")) {
        expect_false(verdictOf(fns, platform, windows)$passed, info = platform) # KIT-440: rows that exist on every table
    }
    # an unknown platform with no difference at all is still a clean pass
    expect_true(fns$classifyLanes("unknown", summaryOf("prot_dia"), NULL, failuresAt("prot_dia", character()))$passed)
})

test_that("KIT-421: a failure that is not one of the known differences fails the lane, even when the known rows are exact", {
    fns <- laneFunctions()
    expect_true(is.function(fns$classifyLanes))
    if (!is.function(fns$classifyLanes)) return(invisible())
    run <- plantedRun(fns, "windows") # KIT-440: the Windows limpa rows (9 known steps) exist on every table
    limpa <- run$summary$lane == "prot_dia_limpa"
    # the 900 second ceiling (no difference row behind it)
    ceiling <- run
    ceiling$failures <- rbind(run$failures, data.frame(lane = "prot_dia_limpa", class = "expectation_failure",
        message = "Expected `record$seconds` to be less than 900.", stringsAsFactors = FALSE))
    ceiling$summary$failed[limpa] <- ceiling$summary$failed[limpa] + 1L
    expect_false(verdictOf(fns, "windows", ceiling)$passed)
    # an expectation error
    errored <- run
    errored$summary$errors[limpa] <- 1L
    errored$failures <- rbind(run$failures, data.frame(lane = "prot_dia_limpa", class = "expectation_error",
        message = "boom", stringsAsFactors = FALSE))
    expect_false(verdictOf(fns, "windows", errored)$passed)
    # a lane that passed nothing
    nothing <- run
    nothing$summary$passed[nothing$summary$lane == "prot_dia"] <- 0L
    expect_false(verdictOf(fns, "windows", nothing)$passed)
    # the failure count does not match the known steps (one failure fewer, one more)
    fewer <- run
    fewer$failures <- fewer$failures[-1L, ]
    fewer$summary$failed[limpa] <- 8L
    expect_false(verdictOf(fns, "windows", fewer)$passed)
    # a failure that names another step than a known one
    wrong <- run
    wrong$failures$message[[1L]] <- sub("at step '[a-z_]+'", "at step 'summary_other'", wrong$failures$message[[1L]])
    expect_false(verdictOf(fns, "windows", wrong)$passed)
    # two failures naming the same step
    twice <- run
    twice$failures$message[[2L]] <- twice$failures$message[[1L]]
    expect_false(verdictOf(fns, "windows", twice)$passed)
})

test_that("KIT-421: the two host-dependent Linux rows may be absent, and when present must match exactly; the Windows limpa row may not be absent", {
    fns <- laneFunctions()
    expect_true(is.function(fns$classifyLanes))
    if (!is.function(fns$classifyLanes)) return(invisible())
    for (platform in c("ubuntu-22.04", "ubuntu-24.04")) {
        run <- plantedRun(fns, platform)
        absent <- run
        host <- absent$rows$lane %in% c("prot_tmt", "prot_lfq_fragpipe")
        absent$rows <- absent$rows[!host, , drop = FALSE]
        absent$failures <- absent$failures[!absent$failures$lane %in% c("prot_tmt", "prot_lfq_fragpipe"), , drop = FALSE]
        absent$summary$failed[absent$summary$lane %in% c("prot_tmt", "prot_lfq_fragpipe")] <- 0L
        verdict <- verdictOf(fns, platform, absent)
        expect_true(verdict$passed, info = platform)
        # KIT-440: the known rows that are not optional on this platform, from the table
        expect_identical(verdict$known, sum(vapply(fns$knownPlatformDifferences(), function(entry) platform %in% entry$platforms && !isTRUE(entry$optional), NA)), info = platform)
        expect_identical(sum(grepl("^FPRINT LANES OPTIONAL-ABSENT ", verdict$lines)), 2L, info = platform)
        # present but with one step missing, or another oracle digest: not absent, not exact
        partial <- run
        row <- which(partial$rows$lane == "prot_tmt")[[1L]]
        partial$rows <- partial$rows[-row, , drop = FALSE]
        expect_false(verdictOf(fns, platform, partial)$passed, info = platform)
        digest <- run
        digest$rows$oracle[which(digest$rows$lane == "prot_lfq_fragpipe")[[1L]]] <- strrep("0", 64L)
        expect_false(verdictOf(fns, platform, digest)$passed, info = platform)
    }
    # the limpa row is not optional (KIT-440: shown on Windows, whose row exists on every table)
    windows <- plantedRun(fns, "windows")
    nolimpa <- windows
    nolimpa$rows <- nolimpa$rows[nolimpa$rows$field != "artifacts", , drop = FALSE]
    expect_false(verdictOf(fns, "windows", nolimpa)$passed)
    # Windows has no optional row: a prot_tmt difference there is not known
    expect_false(verdictOf(fns, "windows", plantedRun(fns, "ubuntu-22.04"))$passed)
})

test_that("KIT-421: the helper extraction of the fingerprint diagnostic reads the mask's helpers and cannot stop the step", {
    testthat::skip_if_not(file.exists(laneScriptPath), "packaging/ is not part of the built package")
    text <- paste(readLines(laneScriptPath, warn = FALSE), collapse = "\n")
    expect_true(grepl("fingerprint helpers unavailable", text, fixed = TRUE))
    expect_true(grepl("guiEntryRootForms", text, fixed = TRUE))
    expect_true(grepl("guiEntryLearnedIds", text, fixed = TRUE))
    # the script runs top to bottom: each definition comes before its first top-level use (run 49251751579 stopped on this)
    lines <- readLines(laneScriptPath, warn = FALSE)
    defined <- function(name) grep(paste0("^", name, " <- function"), lines)[1L]
    used <- function(pattern) grep(pattern, lines)[1L]
    expect_true(defined("detectLanePlatform") < used("^lane_platform <- detectLanePlatform\\("))
    expect_true(defined("classifyLanes") < used("^verdict <- classifyLanes\\("))
})
