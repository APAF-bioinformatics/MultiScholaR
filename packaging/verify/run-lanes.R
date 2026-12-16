# KIT-134 P5 step 3 (the token build): GUI-entry lanes of tests/testthat/test-gui-entry-<omic>.R,
# in process, against the bundle's installed MultiScholaR and library, with the test tools in a
# separate library after the bundle's. Build-time verification, not package code.
#
# Usage: Rscript --vanilla run-lanes.R <checkout> <test-tool library> <output directory> <lane id>...
# Run with the bundle's launcher (bin/Rscript), so R, its home and its library are the bundle's.
#
# Each lane runs as the test file runs it (testthat::test_file, the installed package, the lane's
# test_that block only), against its frozen oracle (tests/testdata/gui-entry/<lane>.json, recorded
# on the laptop). The lane's record (MULTISCHOLAR_GUI_ENTRY_RECORD_DIR) is then compared with the
# oracle step by step and key by key, and every difference is written with its kind:
#   discrete  a head, history, tab status, notification, refusal check or text value: compared
#             exactly under revision 1.2's rule;
#   digest    a sha256 the record holds instead of values (state contents rounded to 10 significant
#             digits, tables, widgets, long text, artifacts): the rule's tolerance (relative 1e-6,
#             absolute 1e-9) cannot be applied to a digest; the values are needed on both machines.
# Writes lane-summary.tsv, lane-differences.tsv and lane-failures.tsv (text only). Exits 1 when a
# lane does not pass, after writing them; 2 when the lanes could not be run.
#
# With MSR_REPORT_CHECK=1 (the installer stage; W1 in outcome.md) the question is another one: does a
# Summary report render to .docx with every Chrome-type browser hidden? The caller hides them
# (none on the PATH, CHROMOTE_CHROME at a path that does not exist); this script refuses to start
# (2) if one can still be found, prints every rmarkdown render with its output's size, and reads
# each lane's record at the step summary_report: the report's .docx among the artifacts and the
# application's own "Report generated successfully!". It then exits 0 when at least one lane
# rendered its report and 1 when none did; the lanes' comparison with their oracles is still
# written and printed, and does not decide the exit status in this mode (that is P5's).
#
# KIT-421: outside that mode a lane passes when its differences are exactly the known platform differences of the runner
# (knownPlatformDifferences, classifyLanes below) and nothing else; the FPRINT LANES lines say which.

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) < 4L) stop("usage: Rscript --vanilla run-lanes.R <checkout> <test-tool library> <output directory> <lane id>...")
checkout <- normalizePath(arguments[[1L]], mustWork = TRUE)
tools_lib <- normalizePath(arguments[[2L]], mustWork = TRUE)
out_dir <- arguments[[3L]]
lanes <- arguments[-(1:3)]
dir.create(file.path(out_dir, "records"), recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir)

bundle_libs <- .libPaths()
.libPaths(c(bundle_libs, tools_lib))
shadowing <- intersect(rownames(utils::installed.packages(tools_lib)), rownames(utils::installed.packages(bundle_libs)))
cat(sprintf("library paths: %s\n", paste(.libPaths(), collapse = " | ")))
if (length(shadowing)) {
    cat("the test-tool library holds packages the bundle also has:", paste(shadowing, collapse = ", "), "\n")
    quit(save = "no", status = 2L)
}
cat(sprintf("test-tool library: %s\n", paste(sort(rownames(utils::installed.packages(tools_lib))), collapse = ", ")))
suppressPackageStartupMessages(library(MultiScholaR))
versions <- vapply(c("MultiScholaR", "testthat", "fastduckdb", "fastlimpadpc", "limpa", "duckdb"), function(package) {
    path <- find.package(package, quiet = TRUE)
    if (length(path)) sprintf("%s %s (%s)", package, utils::packageVersion(package), dirname(path)) else paste(package, "absent")
}, character(1))
cat(versions, sep = "\n")
cat(sprintf("locale: %s\n", Sys.getlocale()))
reached <- tryCatch({
    close(socketConnection("cran.r-project.org", 80L, open = "r+", blocking = TRUE, timeout = 10))
    TRUE
}, error = function(e) FALSE, warning = function(w) FALSE)
cat(sprintf("network: %s\n", if (reached) "OPEN (cran.r-project.org reached)" else "closed (cran.r-project.org not reached)"))
cat(sprintf("DPC engine resolved by default: %s\n", tryCatch(MultiScholaR:::resolveLimpaDpcEngine(), error = conditionMessage)))

report_check <- identical(Sys.getenv("MSR_REPORT_CHECK"), "1")
if (report_check) {
    browsers <- c("google-chrome", "google-chrome-stable", "chrome", "chromium", "chromium-browser", "chrome-headless-shell",
        "microsoft-edge", "microsoft-edge-stable", "msedge")
    on_path <- Sys.which(browsers)
    chromote_chrome <- Sys.getenv("CHROMOTE_CHROME")
    found <- tryCatch(as.character(chromote::find_chrome()), error = function(e) paste("error:", conditionMessage(e)))
    cat(sprintf("BROWSERS PATH: %s\n", Sys.getenv("PATH")))
    cat(sprintf("BROWSERS on the PATH: %s\n", if (any(nzchar(on_path))) paste(on_path[nzchar(on_path)], collapse = ", ") else "none"))
    cat(sprintf("BROWSERS CHROMOTE_CHROME: '%s' (exists: %s); chromote::find_chrome(): '%s'\n", chromote_chrome,
        file.exists(chromote_chrome), paste(found, collapse = " ")))
    if (any(nzchar(on_path)) || !nzchar(chromote_chrome) || file.exists(chromote_chrome) || !identical(found, chromote_chrome)) {
        cat("a browser can still be found: the report check does not start\n")
        quit(save = "no", status = 2L)
    }
    # Every rmarkdown render of the lanes, with what it wrote (the lane's folder is removed when the lane ends).
    traced <- tryCatch({
        suppressMessages(trace("render", where = asNamespace("rmarkdown"), print = FALSE, exit = quote(try({
            written <- returnValue()
            if (is.character(written) && length(written) == 1L && file.exists(written)) {
                cat(sprintf("RENDER %s: %.0f bytes, zip container %s, %s\n", basename(written), file.size(written),
                    identical(readBin(written, "raw", 2L), charToRaw("PK")), format(Sys.time(), "%H:%M:%S")), file = stderr())
            } else cat("RENDER returned no file\n", file = stderr())
        }, silent = TRUE))))
        TRUE
    }, error = function(e) {
        cat("rmarkdown::render is not traced:", conditionMessage(e), "\n")
        FALSE
    })
    cat(sprintf("rmarkdown::render traced: %s\n", traced))
}

test_files <- list.files(file.path(checkout, "tests", "testthat"), pattern = "^test-gui-entry-.*\\.R$", full.names = TRUE)
blocks <- unlist(lapply(test_files, function(file) {
    found <- regmatches(readLines(file), regexpr("test_that\\(\"KIT-101 entry lane [^\"]+\"", readLines(file)))
    stats::setNames(gsub("^test_that\\(\"|\"$", "", found), rep(file, length(found)))
}))
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_RECORD_DIR = file.path(out_dir, "records"), NOT_CRAN = "true")
truncate <- function(x, n = 160L) {
    x <- gsub("[\t\r\n]+", " ", paste(as.character(unlist(x)), collapse = " "))
    if (nchar(x) > n) paste0(substr(x, 1L, n), "...") else x
}

#' The differences between a lane's recorded steps and its oracle's, one row per differing key.
compareLane <- function(lane, recorded, frozen) {
    isDigest <- function(value) is.character(value) && length(value) == 1L &&
        grepl("^((<table>|<widget>|<text>|<ui>) )?[0-9a-f]{64}$", value)
    rows <- list()
    for (step in union(names(frozen), names(recorded))) {
        ours <- recorded[[step]]
        theirs <- frozen[[step]]
        if (is.null(ours) || is.null(theirs)) {
            rows[[length(rows) + 1L]] <- data.frame(lane = lane, step = step, field = "<step>", key = "", kind = "discrete",
                runner = if (is.null(ours)) "<absent>" else "<present>", oracle = if (is.null(theirs)) "<absent>" else "<present>",
                stringsAsFactors = FALSE)
            next
        }
        for (field in union(names(ours), names(theirs))) {
            a <- ours[[field]]
            b <- theirs[[field]]
            if (identical(a, b)) next
            keyed <- is.list(a) && is.list(b) && !is.null(names(a)) && !is.null(names(b))
            for (key in if (keyed) union(names(a), names(b)) else "") {
                x <- if (keyed) a[[key]] else a
                y <- if (keyed) b[[key]] else b
                if (identical(x, y)) next
                rows[[length(rows) + 1L]] <- data.frame(lane = lane, step = step, field = field, key = truncate(key, 200L),
                    kind = if (isDigest(x) && isDigest(y)) "digest" else "discrete",
                    runner = if (is.null(x)) "<absent>" else truncate(x), oracle = if (is.null(y)) "<absent>" else truncate(y),
                    stringsAsFactors = FALSE)
            }
        }
    }
    do.call(rbind, rows)
}

# KIT-421: the known platform differences of the bundle's lanes. The oracles are frozen on the reference-BLAS Linux runner
# (ubuntu-22.04, run-tests); the installed bundle differs from them at the keys below, and nowhere else is a difference accepted.
# A known row names its platforms, lane, field, key, kind, the exact steps and the oracle-side digest at each step (the frozen
# file's, 64 characters). The runner-side digest is not pinned. A re-freeze of one of these oracles therefore makes its row
# unexpected until the table is re-read from a bundle run. Inside a known key the content is not compared on that platform.
# Authorities: VAL-133 (exclusion by name) and VAL-136 D6 (long_annot: at most 5.2e-11 relative, no call changes), VAL-478
# (Windows RUV covariates, 6.58e-10 relative); the Windows long_annot rows and the ubuntu-24.04 prot_tmt and
# prot_lfq_fragpipe rows are KIT-421's extension (coordinator, 2026-12-14). Those two rows are `optional`: run 49256782853 found
# them on ubuntu-22.04 (AMD EPYC 7763) and not on ubuntu-24.04 (Xeon Platinum 8573C), against the 24.04 runs 49218242301 and
# before, so they depend on the host CPU; an optional row may be absent, but when present it must match exactly.
# Top-level definitions use base R only (tests/testthat/test-kit421-run-lanes-known-differences.R extracts them by name).
knownPlatformDifferences <- function() {
    annot <- "results/proteomics/da_proteins/da_proteins_groupKO-groupWT_long_annot.tsv"
    annot_steps <- c("da", "summary_refusal", "summary_save", "summary_copy", "summary_report", "summary_export")
    pin <- function(steps, digest) structure(rep(digest, length(steps)), names = steps)
    ruv_early <- c("ruv_covariates", "session_export", "da_load")
    list(
        list(platforms = c("ubuntu-22.04", "ubuntu-24.04"), lane = "prot_dia_limpa", field = "artifacts", key = annot, kind = "digest",
            oracle = pin(annot_steps, "b4255c8722aa357c916a7cfadac10a2e468f7ba7ec6c9b0bd82805e8bfed43d2"),
            authority = "VAL-133, VAL-136 D6"),
        list(platforms = "windows", lane = "prot_dia_limpa", field = "artifacts", key = annot, kind = "digest",
            oracle = pin(annot_steps, "b4255c8722aa357c916a7cfadac10a2e468f7ba7ec6c9b0bd82805e8bfed43d2"),
            authority = "VAL-136 D6 mechanism, KIT-421 extension of VAL-133"),
        list(platforms = "windows", lane = "prot_dia_limpa", field = "states", key = "ruv_covariates", kind = "digest",
            oracle = c(pin(ruv_early, "d10c9f4e994636372f7d3e616525bb8866bdad7413fb8b3c78a055c1416755ac"),
                pin(c("da", "summary_refusal", "summary_save", "summary_copy", "summary_report", "summary_export"),
                    "5496400672868af07bc252c0eded3a3efd6607b9fba6214a5301b9b153f106ab")),
            authority = "VAL-478"),
        list(platforms = c("ubuntu-22.04", "ubuntu-24.04"), lane = "prot_tmt", field = "artifacts", key = annot, kind = "digest",
            oracle = pin(annot_steps, "00f71c38ecc5faca64a16c7da9788492b52525a3e7a1b7cb764ba221350bdaf1"), optional = TRUE,
            authority = "host-dependent difference (CPU model), KIT-421 extension of VAL-133"),
        list(platforms = c("ubuntu-22.04", "ubuntu-24.04"), lane = "prot_lfq_fragpipe", field = "artifacts", key = annot, kind = "digest",
            oracle = pin(annot_steps, "3b79cbd51b0f6ca7c0c24f86d84be0ab17b25f73f09c3154c1143f2becd79ac6"), optional = TRUE,
            authority = "host-dependent difference (CPU model), KIT-421 extension of VAL-133")
    )
}

# The platform key of the runner: "windows", or "<ID>-<VERSION_ID>" from /etc/os-release (ubuntu-22.04, ubuntu-24.04), else "unknown".
# An unknown platform has no known rows, so every difference there fails the step.
detectLanePlatform <- function(os_type = .Platform$OS.type, os_release = "/etc/os-release") {
    if (identical(os_type, "windows")) return("windows")
    if (!identical(os_type, "unix") || !file.exists(os_release)) return("unknown")
    lines <- readLines(os_release, warn = FALSE)
    field <- function(name) {
        hit <- grep(paste0("^", name, "="), lines, value = TRUE)
        if (length(hit)) gsub("[\"']", "", sub(paste0("^", name, "="), "", hit[[1L]])) else ""
    }
    id <- field("ID")
    version <- field("VERSION_ID")
    if (nzchar(id) && nzchar(version)) paste0(id, "-", version) else "unknown"
}

# The verdict of the lanes step. `summary` (lane, passed, failed, errors), `differences` (lane, step, field, key, kind, oracle;
# NULL when there is none) and `failures` (lane, class, message: the FULL message, not the 2,000 character one) are what the
# script writes; `known` is knownPlatformDifferences(). A lane passes only when it has no errors, at least one passed
# expectation, every difference row is a known row of this platform (exact steps, exact oracle digests, kind digest), and its
# expectation failures are exactly one per known step, each naming `<lane> at step '<step>' (oracle`. Returns the log lines
# (all FPRINT-prefixed), the counts and `passed`.
classifyLanes <- function(platform, summary, differences, failures, known = knownPlatformDifferences()) {
    if (is.null(differences)) differences <- data.frame(lane = character(), step = character(), field = character(),
        key = character(), kind = character(), oracle = character(), stringsAsFactors = FALSE)
    lines <- character()
    n_known <- 0L
    n_unexpected <- 0L
    bad_lanes <- character()
    unexpected <- function(lane, text) {
        n_unexpected <<- n_unexpected + 1L
        lines <<- c(lines, sprintf("FPRINT LANES UNEXPECTED %s %s", lane, text))
    }
    for (i in seq_len(nrow(summary))) {
        lane <- summary$lane[[i]]
        base <- sub("_r[0-9]+$", "", lane)
        rows <- differences[differences$lane == lane, , drop = FALSE]
        claimed <- rep(FALSE, nrow(rows))
        known_steps <- character()
        before <- n_unexpected
        for (entry in known) {
            if (!(platform %in% entry$platforms) || !identical(entry$lane, base)) next
            hit <- rows$field == entry$field & rows$key == entry$key & rows$kind == entry$kind
            steps <- rows$step[hit]
            wanted <- names(entry$oracle)
            exact <- sum(hit) == length(wanted) && !anyDuplicated(steps) && setequal(steps, wanted) &&
                identical(unname(rows$oracle[hit][match(wanted, steps)]), unname(entry$oracle))
            if (exact) {
                claimed <- claimed | hit
                known_steps <- c(known_steps, wanted)
                n_known <- n_known + 1L
                lines <- c(lines, sprintf("FPRINT LANES KNOWN %s %s %s %s: %d steps (%s); known platform difference on %s (%s)",
                    lane, entry$field, entry$key, entry$kind, length(wanted), paste(wanted, collapse = ","), platform, entry$authority))
            } else if (!any(hit) && isTRUE(entry$optional)) {
                lines <- c(lines, sprintf("FPRINT LANES OPTIONAL-ABSENT %s %s %s: the runner agrees with the oracle on this host (the difference depends on the CPU model)",
                    lane, entry$field, entry$key))
            } else if (!any(hit)) {
                unexpected(lane, sprintf("%s %s: known row absent (agrees with the oracle; table stale) on %s", entry$field, entry$key, platform))
            } else {
                unexpected(lane, sprintf("%s %s: does not match the known row on %s (%d rows against %d known steps, or other steps or oracle digests)",
                    entry$field, entry$key, platform, sum(hit), length(wanted)))
            }
        }
        for (r in which(!claimed)) unexpected(lane, sprintf("step %s %s %s kind %s on %s (not a known row)", rows$step[[r]], rows$field[[r]],
            rows$key[[r]], rows$kind[[r]], platform))
        known_steps <- unique(known_steps)
        lane_failures <- failures[failures$lane == lane & failures$class == "expectation_failure", , drop = FALSE]
        named <- vapply(lane_failures$message, function(text) {
            at <- known_steps[vapply(known_steps, function(step) grepl(sprintf("%s at step '%s' (oracle ", base, step), text, fixed = TRUE), NA)]
            if (length(at) == 1L) at else NA_character_
        }, "", USE.NAMES = FALSE)
        failures_ok <- nrow(lane_failures) == length(known_steps) && !anyNA(named) && !anyDuplicated(named) && setequal(named, known_steps)
        if (!failures_ok) unexpected(lane, sprintf("expectation failures: %d, known steps %d, each failure must name one known step once", nrow(lane_failures), length(known_steps)))
        if (summary$errors[[i]] > 0L || summary$passed[[i]] <= 0L) unexpected(lane, sprintf("errors %d, passed expectations %d", summary$errors[[i]], summary$passed[[i]]))
        if (n_unexpected > before) bad_lanes <- c(bad_lanes, lane)
    }
    passed <- n_unexpected == 0L
    lines <- c(lines, sprintf("FPRINT LANES VERDICT %s (platform %s; %d known rows, %d unexpected; known rows do not make the lanes identical to their oracles)",
        if (passed) "passed" else "failed", platform, n_known, n_unexpected))
    list(passed = passed, lines = lines, known = n_known, unexpected = n_unexpected, lanes = bad_lanes)
}

# KIT-134 open items. Run 44241609555: prot_lfq_fragpipe's da_proteins_groupKO-groupWT_long_annot.tsv (classified in
# run 44275615462). Run 44275615462: trx_screen's top_de_genes.tsv differed from its oracle by digest in 7 steps on
# ubuntu-22.04. Each copy of the table named below that the recorder reads (helper-gui-entry.R reads every .tsv with
# readLines) is kept in the output folder, which never leaves the job, and only fingerprints are printed (FPRINT
# lines): the bytes, line endings, the header, the shape, row order, per column its kind, a digest of its text and, for
# numbers, digests of the values rounded to 15 down to 6 significant digits, two sample cells, so two platforms'
# tables can be compared from the logs. The oracle's form is reproduced exactly: the recorder's guiEntryMask (parsed
# from the helper, not copied) over the table's lines, then sha256 of the masked text; it is compared with the oracle's
# stored digests, and given per column (the masked cells) and over the sorted lines, so a difference the oracle sees
# can be placed in a column or in the row order.
capture_name <- "top_de_genes.tsv"
capture <- new.env()
capture$lane <- ""
capture$n <- 0L
dir.create(file.path(out_dir, "captured"), showWarnings = FALSE)
captureTable <- function(con) {
    if (is.character(con) && length(con) == 1L && identical(basename(con), capture_name) && file.exists(con)) {
        capture$n <- capture$n + 1L
        file.copy(con, file.path(out_dir, "captured", sprintf("%s-%02d.tsv", capture$lane, capture$n)))
    }
    invisible()
}
invisible(suppressMessages(trace("readLines", tracer = quote(captureTable(con)), where = baseenv(), print = FALSE)))
# KIT-421: the mask and its helpers are evaluated into one private environment (guiEntryMask calls guiEntryRootForms, and
# guiEntryLearnedIds where the helper has it). A failure here is a diagnostic's, never the step's: it prints one line and
# switches the fingerprints off.
guiEntryMaskOf <- tryCatch(local({
    helper <- as.list(parse(file.path(checkout, "tests", "testthat", "helper-gui-entry.R"), keep.source = FALSE))
    assigned <- function(name) Filter(function(e) is.call(e) && identical(e[[1L]], as.name("<-")) && identical(e[[2L]], as.name(name)), helper)
    env <- new.env(parent = globalenv())
    for (name in c("guiEntryRootForms", "guiEntryLearnedIds", "guiEntryMask")) {
        found <- assigned(name)
        if (length(found) == 1L) assign(name, eval(found[[1L]][[3L]], envir = env), envir = env)
        else if (identical(name, "guiEntryMask")) stop("guiEntryMask not found once in helper-gui-entry.R")
    }
    missing <- setdiff(grep("^guiEntry", all.names(body(env$guiEntryMask)), value = TRUE), ls(env))
    if (length(missing)) stop(sprintf("guiEntryMask needs %s, which was not extracted", paste(missing, collapse = ", ")))
    env$guiEntryMask
}), error = function(e) {
    cat(sprintf("FPRINT LANES fingerprint helpers unavailable: %s\n", conditionMessage(e)))
    NULL
})

fingerprintTables <- function(lane, oracle) {
    files <- sort(list.files(file.path(out_dir, "captured"), pattern = paste0("^", lane, "-[0-9]+\\.tsv$"), full.names = TRUE))
    if (!length(files)) return(invisible())
    stored <- unique(unlist(lapply(oracle$steps, function(step) step$artifacts[endsWith(names(step$artifacts), paste0("/", capture_name))])))
    hashes <- vapply(files, function(file) digest::digest(file = file, algo = "sha256"), "")
    cat(sprintf("FPRINT %s copies read by the recorder: %d; distinct contents: %d; the oracle's digests: %s\n", lane, length(files),
        length(unique(hashes)), paste(substr(stored, 1L, 16L), collapse = ", ")))
    short <- function(x) substr(x, 1L, 16L)
    masked <- function(x) digest::digest(guiEntryMaskOf(x), algo = "sha256", serialize = FALSE)
    for (file in files[!duplicated(hashes)]) {
        label <- sprintf("%s %s", lane, sub("\\.tsv$", "", basename(file)))
        raw <- readBin(file, "raw", file.size(file))
        lf <- which(raw == as.raw(10L))
        crlf <- sum(lf > 1L & raw[pmax(lf - 1L, 1L)] == as.raw(13L))
        lines <- readLines(file, warn = FALSE)
        form <- masked(lines)
        cat(sprintf("FPRINT %s: bytes %d, sha256 %s; lines %d, LF %d, CRLF %d, UTF-8 BOM %s; masked form %s (the oracle's: %s)\n",
            label, length(raw), short(hashes[[file]]), length(lines), length(lf), crlf,
            identical(raw[1:3], as.raw(c(0xef, 0xbb, 0xbf))), short(form), if (form %in% stored) "EQUAL" else "differs"))
        cat(sprintf("FPRINT %s lines: header %s; body in order %s, body sorted %s; masked body in order %s, masked body sorted %s\n",
            label, short(digest::digest(lines[[1L]])), short(digest::digest(lines[-1L])), short(digest::digest(sort(lines[-1L], method = "radix"))),
            short(masked(lines[-1L])), short(masked(sort(vapply(lines[-1L], guiEntryMaskOf, "", USE.NAMES = FALSE), method = "radix")))))
        cat(sprintf("FPRINT %s header: %s\n", label, substr(lines[[1L]], 1L, 1500L)))
        table <- utils::read.delim(file, colClasses = "character", check.names = FALSE, na.strings = character(), quote = "\"",
            comment.char = "")
        cat(sprintf("FPRINT %s shape: %d rows, %d columns; first column order %s, sorted %s; row-text digest %s\n", label, nrow(table),
            ncol(table), short(digest::digest(table[[1L]])), short(digest::digest(sort(table[[1L]], method = "radix"))),
            short(digest::digest(unname(as.list(table))))))
        for (j in seq_along(table)) {
            text <- table[[j]]
            value <- suppressWarnings(as.numeric(text))
            numeric <- any(!is.na(value)) && all(!is.na(value) | text %in% c("", "NA", "NaN", "Inf", "-Inf"))
            levels <- c(15L, 13L, 12L, 11L, 10L, 9L, 8L, 7L, 6L)
            rounded <- if (numeric) vapply(levels, function(s)
                substr(digest::digest(formatC(signif(value, s), digits = s, format = "g")), 1L, 8L), "") else character()
            mantissa <- function(x) sub("^0+", "", gsub("[.]", "", sub("[eE].*$", "", sub("^[-+]", "", x))))
            digits <- if (numeric) range(nchar(mantissa(text[!is.na(value)]))) else c(NA, NA)
            cat(sprintf("FPRINT %s col %d %s: %s; text %s; masked cells %s%s; sample %s\n", label, j, names(table)[[j]],
                if (numeric) sprintf("numeric (%d NA; %d to %d printed digits; %d zero)", sum(is.na(value)), digits[[1L]], digits[[2L]],
                    sum(value == 0, na.rm = TRUE)) else "text",
                short(digest::digest(text)), short(digest::digest(vapply(text, guiEntryMaskOf, "", USE.NAMES = FALSE))),
                if (numeric) paste0("; rounded 15/13/12/11/10/9/8/7/6 ", paste(rounded, collapse = "/")) else "",
                paste(substr(utils::head(text, 2L), 1L, 40L), collapse = " | ")))
        }
    }
    invisible()
}

# KIT-285 (K285I-03, ticket section 7.2): the lane record's leaves as printed lines for the cross-platform comparison
# (packaging/verify/compare-platforms.py). The lines start with FPRINT so the workflow's existing filter prints them (no workflow edit).
# Exact leaves (text, integers, logicals) as text, longer than 200 characters as sha256 and length; doubles as %.17g, NA kinds spelled out.
# One leaf per line, `FPRINT <lane> LEAF <kind> <path> <payload>`, kinds x (exact text), h (sha256 and length), d (double), null, empty.
printRecordLeaves <- function(label, node, path = "") {
    emit <- function(kind, payload) cat(sprintf("FPRINT %s LEAF %s %s %s\n", label, kind, substr(path, 1L, 400L), payload))
    if (is.null(node)) return(emit("null", ""))
    if (is.list(node)) {
        if (!length(node)) return(emit("empty", ""))
        keys <- if (is.null(names(node))) sprintf("[%d]", seq_along(node)) else paste0("$", names(node))
        for (i in seq_along(node)) printRecordLeaves(label, node[[i]], paste0(path, keys[[i]]))
        return(invisible())
    }
    if (is.double(node)) {
        text <- if (is.nan(node)) "NaN" else if (is.na(node)) "NA" else if (is.infinite(node)) (if (node > 0) "Inf" else "-Inf") else sprintf("%.17g", node)
        return(emit("d", text))
    }
    text <- gsub("[\r\n]+", " ", as.character(node))
    # KIT-285 diagnostic: the session summary's masked text, uncapped, in chunks under 1,600 characters (a masking check; text only).
    if (nchar(text) > 200L && grepl("session_summary-session_summary", path, fixed = TRUE)) {
        pieces <- substring(text, seq(1L, nchar(text), by = 1200L), pmin(nchar(text), seq(1200L, by = 1200L, length.out = ceiling(nchar(text) / 1200L))))
        for (k in seq_along(pieces)) cat(sprintf("FPRINT %s TEXT %s chunk=%d/%d %s\n", label, substr(path, 1L, 300L), k, length(pieces), pieces[[k]]))
    }
    if (nchar(text) > 200L) emit("h", sprintf("sha256:%s len:%d", digest::digest(text, algo = "sha256", serialize = FALSE), nchar(text))) else emit("x", text)
}

# KIT-421: the runner's platform key and host, printed once before the lanes run (after the definitions above).
lane_platform <- detectLanePlatform()
cat(sprintf("FPRINT LANES HOST platform=%s; cpu=%s; BLAS=%s; LAPACK=%s; openblas_mapped=%s\n", lane_platform, tryCatch({
    model <- if (identical(.Platform$OS.type, "windows")) Sys.getenv("PROCESSOR_IDENTIFIER") else
        sub("^[^:]*:[ \t]*", "", grep("^model name", readLines("/proc/cpuinfo", warn = FALSE), value = TRUE)[[1L]])
    if (nzchar(model)) model else "unknown"
}, error = function(e) "unknown"), tryCatch(extSoftVersion()[["BLAS"]], error = function(e) "unknown"),
    tryCatch(La_library(), error = function(e) "unknown"),
    # KIT-440: on Linux whether any OpenBLAS library is mapped in this process (the bundle's R uses the reference libraries)
    tryCatch(any(grepl("openblas", readLines("/proc/self/maps", warn = FALSE), ignore.case = TRUE)), error = function(e) "unknown")))
summaries <- list()
reports <- list()
# A lane named more than once (the trx_screen repeats of KIT-134's correction pass) is labelled <lane>_r<n> from its second run.
runs <- integer()
failures <- list()
full_failures <- list()
differences <- list()
for (lane in lanes) {
    block <- blocks[startsWith(blocks, sprintf("KIT-101 entry lane %s:", lane))]
    if (length(block) != 1L) {
        cat("no single test_that block for lane", lane, "\n")
        quit(save = "no", status = 2L)
    }
    test_file <- names(block)
    block <- unname(block)
    runs[[lane]] <- if (is.na(runs[lane])) 1L else runs[[lane]] + 1L
    label <- if (runs[[lane]] == 1L) lane else sprintf("%s_r%d", lane, runs[[lane]])
    if (report_check) reports[[lane]] <- FALSE
    unlink(file.path(out_dir, "records", paste0(lane, ".json")))
    capture$lane <- label
    capture$n <- 0L
    started <- Sys.time()
    reporter <- testthat::ListReporter$new()
    outcome <- tryCatch({
        testthat::test_file(test_file, desc = block, reporter = reporter, stop_on_failure = FALSE,
            package = "MultiScholaR", load_package = "installed")
        ""
    }, error = function(e) conditionMessage(e))
    expectations <- unlist(lapply(reporter$get_results(), function(test) test$results), recursive = FALSE)
    classes <- vapply(expectations, function(x) class(x)[[1L]], character(1))
    for (x in expectations[!classes %in% "expectation_success"]) {
        failures[[length(failures) + 1L]] <- data.frame(lane = label, class = class(x)[[1L]],
            message = truncate(conditionMessage(x), 2000L), stringsAsFactors = FALSE)
        full_failures[[length(full_failures) + 1L]] <- data.frame(lane = label, class = class(x)[[1L]],
            message = gsub("[\t\r\n]+", " ", conditionMessage(x)), stringsAsFactors = FALSE)
    }
    record_path <- file.path(out_dir, "records", paste0(lane, ".json"))
    oracle <- jsonlite::read_json(file.path(checkout, "tests", "testdata", "gui-entry", paste0(lane, ".json")), simplifyVector = FALSE)
    lane_differences <- NULL
    if (file.exists(record_path) && report_check) {
        step <- jsonlite::read_json(record_path, simplifyVector = FALSE)$steps$summary_report
        documents <- grep("_report_[^/]*\\.docx$", names(step$artifacts), value = TRUE)
        notes <- vapply(step$notifications, function(note) paste0(note$type, ": ", note$message), character(1))
        reports[[lane]] <- length(documents) > 0L && any(grepl("Report generated successfully", notes, fixed = TRUE))
        cat(sprintf("REPORT %s: %s; .docx: %s; notifications: %s\n", lane, if (reports[[lane]]) "rendered" else "NOT rendered",
            if (length(documents)) paste(documents, collapse = ", ") else "none", truncate(paste(notes, collapse = " | "), 600L)))
    }
    if (file.exists(record_path)) {
        lane_differences <- tryCatch(compareLane(label, jsonlite::read_json(record_path, simplifyVector = FALSE)$steps, oracle$steps),
            error = function(e) data.frame(lane = label, step = "<comparison failed>", field = "", key = "", kind = "discrete",
                runner = truncate(conditionMessage(e)), oracle = "", stringsAsFactors = FALSE))
    }
    if (is.function(guiEntryMaskOf)) tryCatch(fingerprintTables(label, oracle), error = function(e) cat(sprintf("FPRINT %s failed: %s\n", label, conditionMessage(e))))
    # KIT-285 diagnostics written by the recorder during the lane (DIAG and ROLLUP lines): printed here, where the log reaches them.
    diag_file <- file.path(out_dir, "records", paste0(lane, ".diag"))
    if (file.exists(diag_file)) { writeLines(readLines(diag_file, warn = FALSE)); unlink(diag_file) }
    if (lane %in% c("prot_dia", "prot_dia_limpa") && file.exists(record_path)) tryCatch(
        printRecordLeaves(label, jsonlite::read_json(record_path, simplifyVector = FALSE)$steps),
        error = function(e) cat(sprintf("FPRINT %s LEAF failed %s\n", label, conditionMessage(e))))
    differences <- c(differences, list(lane_differences))
    kinds <- if (is.null(lane_differences)) character() else lane_differences$kind
    summaries[[label]] <- data.frame(lane = label,
        passed = sum(classes == "expectation_success"), failed = sum(classes == "expectation_failure"),
        errors = sum(classes == "expectation_error"), skipped = sum(classes == "expectation_skip"),
        record = file.exists(record_path), oracle_steps = length(oracle$steps),
        steps_differing = if (is.null(lane_differences)) 0L else length(unique(lane_differences$step)),
        discrete_differences = sum(kinds == "discrete"), digest_differences = sum(kinds == "digest"),
        seconds = round(as.numeric(difftime(Sys.time(), started, units = "secs")), 1),
        run_error = truncate(outcome, 300L), stringsAsFactors = FALSE)
    cat(sprintf("LANE %s: pass %d fail %d error %d skip %d; record %s; differing steps %d (discrete %d, digest %d); %.0f s\n",
        label, summaries[[label]]$passed, summaries[[label]]$failed, summaries[[label]]$errors, summaries[[label]]$skipped,
        summaries[[label]]$record, summaries[[label]]$steps_differing, summaries[[label]]$discrete_differences,
        summaries[[label]]$digest_differences, summaries[[label]]$seconds))
}

summary <- do.call(rbind, summaries)
utils::write.table(summary, file.path(out_dir, "lane-summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(if (length(failures)) do.call(rbind, failures) else data.frame(lane = character(), class = character(), message = character()),
    file.path(out_dir, "lane-failures.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
differences <- do.call(rbind, differences)
utils::write.table(if (is.null(differences)) data.frame(lane = character(), step = character(), field = character(), key = character(),
    kind = character(), runner = character(), oracle = character()) else differences,
    file.path(out_dir, "lane-differences.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (row in seq_len(nrow(summary))) if (summary$failed[[row]] + summary$errors[[row]] > 0L || !summary$record[[row]]) {
    cat(sprintf("first problems of %s:\n", summary$lane[[row]]))
    messages <- Filter(function(x) identical(x$lane, summary$lane[[row]]), failures)
    for (x in utils::head(messages, 5L)) cat("  ", x$class, ":", substr(x$message, 1L, 600L), "\n")
}
# KIT-421: the lanes pass when every difference is a known platform difference of this runner (classifyLanes), or none.
verdict <- classifyLanes(lane_platform, summary, differences, if (length(full_failures)) do.call(rbind, full_failures) else
    data.frame(lane = character(), class = character(), message = character(), stringsAsFactors = FALSE))
cat(paste0(verdict$lines, "\n"), sep = "")
passed <- verdict$passed
cat(if (passed) "KIT-134 LANES PASSED" else "KIT-134 LANES FAILED", "\n")
if (report_check) {
    rendered <- names(reports)[vapply(reports, isTRUE, logical(1))]
    cat(if (length(rendered)) sprintf("KIT-134 REPORT CHECK PASSED: rendered to .docx with no browser to be found (%s)\n",
        paste(rendered, collapse = ", ")) else "KIT-134 REPORT CHECK FAILED: no lane rendered its report\n")
    quit(save = "no", status = if (length(rendered)) 0L else 1L)
}
quit(save = "no", status = if (passed) 0L else 1L)
