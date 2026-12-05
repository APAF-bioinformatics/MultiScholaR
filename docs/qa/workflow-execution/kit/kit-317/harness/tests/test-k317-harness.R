# KIT-317 harness fixtures: F-02, 8.1 (i), S15 blind-compare, 7.4 plan check, S8 artifact checker.
# Synthetic inputs only. Every hash below is made up on the spot; none is a real value.
root <- Sys.getenv("K317_ROOT", normalizePath("."))
kit <- file.path(root, "docs/qa/workflow-execution/kit/kit-317")
lib_path <- file.path(kit, "harness", "k317-harness-lib.R")

test_that("the harness library and its scripts exist", {
    expect_true(file.exists(lib_path))
    for (f in c("k317-blind-compare.R", "k317-plan-check.R", "k317-check-artifacts.R")) expect_true(file.exists(file.path(kit, "harness", f)), info = f)
})
if (file.exists(lib_path)) {
    source(file.path(kit, "k317-cache-lib.R"))
    source(lib_path)
}

rscript <- file.path(R.home("bin"), "Rscript")
run_script <- function(script, args) {
    out <- withr::with_dir(root, suppressWarnings(system2(rscript, c("--vanilla", shQuote(file.path(kit, "harness", script)), args), stdout = TRUE, stderr = TRUE)))
    list(status = { s <- attr(out, "status"); if (is.null(s)) 0L else as.integer(s) }, out = out)
}
refusal_class <- function(expr) tryCatch({ expr; "no error" }, error = function(e) class(e)[[1L]])
refusal_message <- function(expr) tryCatch({ expr; "" }, error = function(e) conditionMessage(e))
sha <- function(x) digest::digest(x, algo = "sha256", serialize = FALSE)

# ---- F-02: the set-up refusal and the routing through the cache -------------------------------------------------------------
make_cache <- function(dir, complete = TRUE, drop_blob = FALSE) {
    contents <- c(a = "synthetic file a", b = "synthetic file b, longer")
    m <- data.frame(ticket = c("101", "102"), role = c("r1", "r2"), kind = "whole", name = c("a.txt", "b.txt"),
                    url = c("https://example.invalid/a.txt", "https://example.invalid/b.txt"),
                    sha256 = vapply(contents, sha, ""), bytes = nchar(contents), source_bytes = nchar(contents), stringsAsFactors = FALSE)
    mp <- file.path(dir, "input-manifest.tsv")
    dir.create(file.path(dir, "cache", "blobs"), recursive = TRUE)
    utils::write.table(m, mp, sep = "\t", quote = FALSE, row.names = FALSE)
    for (i in seq_len(nrow(m))) writeBin(charToRaw(contents[[i]]), file.path(dir, "cache", "blobs", m$sha256[[i]]))
    if (drop_blob) unlink(file.path(dir, "cache", "blobs", m$sha256[[1L]]))
    if (complete) writeLines(paste0("manifest_sha256=", digest::digest(file = mp, algo = "sha256")), file.path(dir, "cache", "COMPLETE"))
    list(manifest = mp, cache = file.path(dir, "cache"), m = m)
}

test_that("F-02: the set-up check refuses a missed restore before any cell and accepts a complete cache", {
    withr::local_envvar(c(K317_ALLOW_DOWNLOAD = NA, K317_RESTORE_HIT = NA))
    d1 <- withr::local_tempdir(); ok <- make_cache(d1)
    expect_true(k317SetupCheck(ok$cache, ok$manifest))
    d2 <- withr::local_tempdir(); absent <- make_cache(d2, complete = FALSE)
    expect_identical(refusal_class(k317SetupCheck(absent$cache, absent$manifest)), "k317_cache_absent")
    expect_identical(refusal_class(k317SetupCheck(file.path(d2, "nowhere"), absent$manifest)), "k317_cache_absent")
    d3 <- withr::local_tempdir(); partial <- make_cache(d3, drop_blob = TRUE)
    expect_identical(refusal_class(k317SetupCheck(partial$cache, partial$manifest)), "k317_cache_incomplete")
    withr::with_envvar(c(K317_RESTORE_HIT = "false"), expect_identical(refusal_class(k317SetupCheck(ok$cache, ok$manifest)), "k317_cache_absent"))
    withr::with_envvar(c(K317_ALLOW_DOWNLOAD = "1"), expect_identical(refusal_class(k317SetupCheck(ok$cache, ok$manifest)), "k317_download_allowed"))
})

test_that("F-02: a miss through k317Download() refuses; there is no download and no fallback", {
    withr::local_envvar(c(K317_ALLOW_DOWNLOAD = NA))
    d <- withr::local_tempdir(); ok <- make_cache(d)
    dl <- k317Download(ok$cache, ok$manifest)
    dest <- file.path(d, "dest", "a.txt")
    dl("https://example.invalid/a.txt", dest)
    expect_identical(readLines(dest, warn = FALSE), "synthetic file a")
    expect_identical(refusal_class(dl("https://example.invalid/other.txt", file.path(d, "x"))), "k317_cache_miss")
    expect_false(file.exists(file.path(d, "x")))
    unlink(file.path(ok$cache, "blobs", ok$m$sha256[[2L]]))
    expect_identical(refusal_class(dl("https://example.invalid/b.txt", file.path(d, "y"))), "k317_cache_miss")
})

test_that("F-02: k295FetchTicket and the two ERCC fetches go through the cache, not through k295Download", {
    lib <- readLines(file.path(kit, "..", "kit-295", "k295-lib.R"), warn = FALSE)
    s <- grep("^k295FetchTicket <- function", lib)
    body <- lib[s:(s + 22L)]
    expect_true(any(grepl("k317Download()", body, fixed = TRUE)))
    expect_true(any(grepl("k317RestoreMembers(161L", body, fixed = TRUE)))
    expect_false(any(grepl("k295Download|k295FetchZipMembers", body)))
    counted <- readLines(file.path(kit, "..", "kit-295", "counted.R"), warn = FALSE)
    expect_false(any(grepl("k295Download(", counted, fixed = TRUE)))
    expect_equal(sum(grepl("k317Download()(\"https://assets.thermofisher.com", counted, fixed = TRUE)), 2L)
    expect_true(any(grepl("^k317SetupCheck()", counted)))
    first_cell <- grep("k295FetchTicket|run_cells\\(", counted)[[1L]]
    expect_lt(grep("^k317SetupCheck()", counted)[[1L]], first_cell)
})

# ---- S8: the artifact checker -----------------------------------------------------------------------------------------------
cache_txt <- function(m, ...) {
    b <- k317Blobs(k317ReadManifest(m$manifest))
    base <- c(key = "k317-inputs-v1-x", restore_hit = "true", will_save = "false", save_refused = "none", blobs = as.character(nrow(b)),
              bytes = as.character(sum(b$bytes)), marker_manifest_sha256 = digest::digest(file = m$manifest, algo = "sha256"))
    over <- list(...)
    for (n in names(over)) base[[n]] <- over[[n]]
    paste0(names(base), "=", base)
}

test_that("S8: input-cache.txt checks: a missing or failed file is a failure", {
    d <- withr::local_tempdir(); m <- make_cache(d)
    expect_true(all(k317CheckInputCache(cache_txt(m), m$manifest)$ok))
    expect_false(any(k317CheckInputCache(NULL, m$manifest)$ok))
    expect_false(k317CheckInputCache(cache_txt(m, restore_hit = "false"), m$manifest)$ok[2L])
    expect_false(k317CheckInputCache(cache_txt(m, will_save = "true"), m$manifest)$ok[3L])
    expect_false(k317CheckInputCache(cache_txt(m, blobs = "1"), m$manifest)$ok[5L])
    expect_false(k317CheckInputCache(cache_txt(m, bytes = "1"), m$manifest)$ok[6L])
    expect_false(k317CheckInputCache(cache_txt(m, marker_manifest_sha256 = strrep("0", 64L)), m$manifest)$ok[7L])
    expect_false(k317CheckInputCache(cache_txt(m, save_refused = "folder listing"), m$manifest)$ok[4L])
})

test_that("S8: the checker script exits 1 for a job folder without input-cache.txt, a failed file, or too few jobs", {
    d <- withr::local_tempdir(); m <- make_cache(d)
    arts <- file.path(d, "arts")
    for (j in c("job1", "job2")) { dir.create(file.path(arts, j), recursive = TRUE); writeLines(cache_txt(m), file.path(arts, j, "input-cache.txt")) }
    expect_identical(run_script("k317-check-artifacts.R", c(shQuote(arts), shQuote(m$manifest), "2"))$status, 0L)
    expect_identical(run_script("k317-check-artifacts.R", c(shQuote(arts), shQuote(m$manifest), "3"))$status, 1L)
    dir.create(file.path(arts, "job3"))
    expect_identical(run_script("k317-check-artifacts.R", c(shQuote(arts), shQuote(m$manifest)))$status, 1L)
    writeLines(cache_txt(m, restore_hit = "false"), file.path(arts, "job3", "input-cache.txt"))
    expect_identical(run_script("k317-check-artifacts.R", c(shQuote(arts), shQuote(m$manifest)))$status, 1L)
    writeLines(cache_txt(m), file.path(arts, "job3", "input-cache.txt"))
    expect_identical(run_script("k317-check-artifacts.R", c(shQuote(arts), shQuote(m$manifest)))$status, 0L)
})

# ---- 8.1 (i): L0 export mode and the fail-closed assertion ------------------------------------------------------------------
plant <- function(path, text = "run\tpre_sha256\nu@none\tdeadbeef") { dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); writeLines(text, path) }

test_that("8.1 (i) fixture 1: a planted non-allowlisted file is withheld, the folder is emptied and the guard halts", {
    out <- file.path(withr::local_tempdir(), "scripts-out-1")
    plant(file.path(out, "started.txt"), "2026-12-05")
    plant(file.path(out, "unit1", "schema-check.tsv"), "run\tdesign_n\nu@none\t6")
    plant(file.path(out, "unit1", "records-summary.tsv"))
    msg <- refusal_message(k317L0Guard(out))
    expect_match(msg, "^k317_export_violation")
    expect_false(grepl("records-summary|deadbeef", msg))
    expect_length(list.files(out, recursive = TRUE, all.files = TRUE, no.. = TRUE), 0L)
    for (bad in c("console-tail.txt", file.path("unit1", "records", "u@none", "record.json"), file.path("unit1", "cells.tsv"), "da-counts.tsv", file.path("a", "b", "schema-check.tsv"))) {
        o <- file.path(withr::local_tempdir(), "o"); plant(file.path(o, "started.txt")); plant(file.path(o, bad))
        expect_identical(refusal_class(k317L0Guard(o)), "k317_export_violation", info = bad)
        expect_length(list.files(o, recursive = TRUE, all.files = TRUE, no.. = TRUE), 0L)
    }
})

test_that("8.1 (i) fixture 2: only allowlisted files pass", {
    out <- file.path(withr::local_tempdir(), "scripts-out-2")
    for (f in c(K317_L0_ALLOW_ROOT)) plant(file.path(out, f), "x")
    plant(file.path(out, "unit1", "schema-check.tsv"), "x")
    expect_identical(k317L0Guard(out), length(K317_L0_ALLOW_ROOT) + 1L)
    expect_identical(sort(list.files(out, recursive = TRUE)), sort(c(K317_L0_ALLOW_ROOT, "unit1/schema-check.tsv")))
})

test_that("8.1 (i): as a script step the guard makes the script exit non-zero with nothing left to upload; the clean fixture exits 0", {
    d <- withr::local_tempdir()
    script <- file.path(d, "step.R")
    writeLines(c(sprintf("source(%s); source(%s)", shQuote(file.path(kit, "k317-cache-lib.R")), shQuote(lib_path)),
                 "out <- commandArgs(trailingOnly = TRUE)[[1L]]",
                 "dir.create(file.path(out, 'u'), recursive = TRUE)",
                 "writeLines('x', file.path(out, 'started.txt'))",
                 "if (identical(Sys.getenv('PLANT'), '1')) writeLines('deadbeef', file.path(out, 'u', 'records-summary.tsv'))",
                 "k317L0Guard(out)", "cat('guard passed\\n')"), script)
    bad <- file.path(d, "bad"); good <- file.path(d, "good")
    rb <- withr::with_envvar(c(PLANT = "1"), suppressWarnings(system2(rscript, c("--vanilla", shQuote(script), shQuote(bad)), stdout = TRUE, stderr = TRUE)))
    expect_false(is.null(attr(rb, "status")))
    expect_true(attr(rb, "status") != 0L)
    expect_length(list.files(bad, recursive = TRUE, all.files = TRUE, no.. = TRUE), 0L)
    expect_false(any(grepl("deadbeef|records-summary", rb)))
    rg <- withr::with_envvar(c(PLANT = "0"), suppressWarnings(system2(rscript, c("--vanilla", shQuote(script), shQuote(good)), stdout = TRUE, stderr = TRUE)))
    expect_null(attr(rg, "status"))
    expect_identical(sort(list.files(good, recursive = TRUE)), c("started.txt"))
})

write_record <- function(unit_out, run, option, set = "s1", unit = "u1", fp = NULL, extra = list(), induced = "", variant = "N1", design = "A", outcome = "completed", parts = NULL) {
    rec <- c(list(run = run, set = set, unit = unit, option = option, route = "prot_x", induced = induced, variant = variant, design = design,
                  refusal_class = NA, outcome = outcome,
                  pre_ruv = list(sha256 = fp %||% sha(paste(run, "fp")), parts = parts %||% list(partA = sha(paste(run, "A")), partB = sha(paste(run, "B")))),
                  matrix_pre_ruv_sha256 = sha(paste(run, "mat"))), extra)
    dir.create(file.path(unit_out, "records", run), recursive = TRUE, showWarnings = FALSE)
    jsonlite::write_json(rec, file.path(unit_out, "records", run, "record.json"), auto_unbox = TRUE, null = "null", na = "string")
    rec
}
`%||%` <- function(a, b) if (is.null(a)) b else a

test_that("8.1 (i): L0 finish exports the allowlist only, keeps hashes and counts private, and runs the guard", {
    tmp <- withr::local_tempdir()
    withr::local_envvar(c(RUNNER_TEMP = tmp))
    priv <- k317L0Private(file.path(tmp, "scripts-out", "k317-l0-1"))
    uo <- file.path(priv, "u1")
    dir.create(uo, recursive = TRUE)
    writeLines(c("2026-12-05", "arg"), file.path(priv, "started.txt"))
    plant(file.path(priv, "units-of-request.tsv"), "unit\nu1")
    plant(file.path(uo, "schema-check.tsv"), "run\tdesign_n\nu1@none\t6")
    plant(file.path(uo, "records-summary.tsv"), "run\tpre_sha256\nu1@none\tSECRETFP")
    plant(file.path(uo, "console-tail.txt"), "SECRETTAIL")
    plant(file.path(uo, "cells.tsv"), "cell\texit\nu1@none\tcompleted\nu1@supplied_controls\tcompleted\nu1@lost\tfailed")
    plant(file.path(uo, "controls-record.tsv"), "matched\tshare\tlist_sha256\n3\t0.5\tSECRETLIST")
    plant(file.path(uo, "controls-list.txt"), "c1\nc2\nc3")
    cells <- file.path(tmp, "val-private", "cells")
    plant(file.path(cells, "u1@none", "matrix_pre_ruv.tsv"), "feature_id\ts1\nf1\t1\nf2\t2\nc1\t3")
    plant(file.path(cells, "u1@supplied_controls", "matrix_pre_ruv.tsv"), "feature_id\ts1\nf1\t1\nf2\t2\nc1\t3\nc2\t4")
    plant(file.path(cells, "u1@none", "private", "da-counts.tsv"), "run\tassay\tcontrast\ttested\tsignificant\tup\tdown\tk\nu1@none\ta1\tg1-g2\t100\t7\t4\t3\t2")
    write_record(uo, "u1@none", "none", unit = "u1")
    write_record(uo, "u1@supplied_controls", "supplied_controls", unit = "u1", extra = list(ruv_control_count_kept_by_exemption = 1, ruv_batch_column = "batch", ruv_batch_levels = 5))
    out_pub <- file.path(tmp, "scripts-out", "k317-l0-1")
    k317L0Finish(priv, out_pub)
    got <- sort(list.files(out_pub, recursive = TRUE))
    expect_identical(got, sort(c("started.txt", "units-of-request.tsv", "l0-status.tsv", "u1/schema-check.tsv")))
    st <- utils::read.delim(file.path(out_pub, "l0-status.tsv"), colClasses = "character", na.strings = character())
    expect_identical(nrow(st), 3L)
    sup <- st[grepl("supplied_controls", st$cell_key), ]
    expect_identical(sup$supplied_check_a, "TRUE")
    expect_identical(sup$supplied_check_b, "TRUE")
    expect_identical(sup$ruv_batch_column, "batch")
    expect_identical(sup$ruv_batch_levels, "5")
    expect_identical(sup$has_ruv_control_count_kept_by_exemption, "TRUE")
    expect_identical(st$outcome[st$cell_key == "u1@lost"], "failed")
    all_pub <- unlist(lapply(list.files(out_pub, recursive = TRUE, full.names = TRUE), readLines, warn = FALSE))
    expect_false(any(grepl("SECRETFP|SECRETTAIL|SECRETLIST", all_pub)))
    expect_false(any(grepl(sha("u1@none fp"), all_pub, fixed = TRUE)))
    id <- utils::read.delim(k317L0IdentityPath(), colClasses = "character", na.strings = character())
    expect_identical(sort(id$cell_key), sort(c("s1|u1|prot_x|none|N1|A", "s1|u1|prot_x|supplied_controls|N1|A")))
    expect_identical(id$call_counts[id$run == "u1@none"], "a1:g1-g2=7")
    expect_identical(id$n_controls_matched[id$run == "u1@supplied_controls"], "3")
    # the supplied check (b) fails when the extra rows are not the controls kept by exemption
    expect_false(k317SuppliedChecks(c("f1", "f2"), c("f1", "f2", "c1", "c2"), c("c1", "c2"), 1L)[["b"]])
    expect_false(k317SuppliedChecks(c("f1", "f2"), c("f1", "c1"), c("c1"), 0L)[["a"]])
    # a failed script: only the class is written, still guarded
    unlink(out_pub, recursive = TRUE)
    k317L0Finish(priv, out_pub, failed = TRUE, error_class = "k317_cache_absent")
    expect_identical(readLines(file.path(out_pub, "error-class.txt")), "k317_cache_absent")
    # a stray file in the public folder fails closed
    plant(file.path(out_pub, "records-summary.tsv"))
    expect_identical(refusal_class(k317L0Finish(priv, out_pub)), "k317_export_violation")
    expect_length(list.files(out_pub, recursive = TRUE, all.files = TRUE, no.. = TRUE), 0L)
})

# ---- S15: blind-compare -----------------------------------------------------------------------------------------------------
tsv <- function(df, path) { dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE) }

make_baseline <- function(root_dir, fp_a = "FPA1", fp_b = "FPB1", part_b = "PB1") {
    # one 0.9.1 unit folder: runs a@none and a@groups (and nothing for a@absent)
    rel <- "47000000001/1/unitA"
    tsv(data.frame(run = c("unitA@none", "unitA@groups"), option = c("none", "groups"), induced = "", variant = "N1", design = "A", outcome = "completed",
                   pre_state = "s", pre_sha256 = c(fp_a, fp_b), matrix_pre_sha256 = c("MA1", "MB1"), samples_retained = 6, seconds = 1),
        file.path(root_dir, rel, "records-summary.tsv"))
    tsv(data.frame(run = rep(c("unitA@none", "unitA@groups"), each = 2), part = rep(c("partA", "partB"), 2), sha256 = c("PA1", "PB1", "PA1", part_b)),
        file.path(root_dir, rel, "pre-ruv-parts.tsv"))
    tsv(data.frame(run = rep(c("unitA@none", "unitA@groups"), each = 2), assay = "a1", contrast = rep(c("g1-g2", "g1-g3"), 2), tested = 10, significant = c(5, 6, 5, 6), up = 1, down = 1, k = 2),
        file.path(root_dir, rel, "da-counts.tsv"))
    tsv(data.frame(matched = 4, share = 0.5, list_sha256 = "LL"), file.path(root_dir, rel, "controls-record.tsv"))
    files <- list.files(root_dir, recursive = TRUE)
    man <- data.frame(run_id = "47000000001", artifact = "scripts", source_path = files, dest_path = paste0("docs/qa/kit-317/baseline-091/", files), bytes = 1,
                      sha256 = vapply(files, function(f) digest::digest(file = file.path(root_dir, f), algo = "sha256"), ""), stringsAsFactors = FALSE)
    tsv(man, file.path(root_dir, "manifest.tsv"))
    digest::digest(file = file.path(root_dir, "manifest.tsv"), algo = "sha256")
}

l0_rows <- function(...) {
    base <- data.frame(cell_key = c("s|unitA|r|none|N1|A", "s|unitA|r|groups|N1|A", "s|unitA|r|supplied|N1|A"), run = c("unitA@none", "unitA@groups", "unitA@supplied"),
                       fingerprint = c("FPA1", "FPB1", "FPS"), matrix_pre_ruv_sha256 = c("MA1", "MB1", "MS"),
                       call_counts = c("a1:g1-g2=5;a1:g1-g3=6", "a1:g1-g2=5;a1:g1-g3=6", ""),
                       parts = c("partA=PA1;partB=PB1", "partA=PA1;partB=PB1", ""), n_controls_matched = c("", "", "4"), n_controls_unmatched = c("", "", "1"), stringsAsFactors = FALSE)
    over <- list(...)
    for (n in names(over)) base[[n]] <- over[[n]]
    base
}
bmap <- data.frame(pair_id = c("p1", "p2", "p3", "p4", "p5"), kind = c("baseline", "baseline", "baseline", "within", "baseline"),
                   l0_key = c("s|unitA|r|none|N1|A", "s|unitA|r|groups|N1|A", "s|unitA|r|supplied|N1|A", "s|unitA|r|groups|N1|A", "s|unitA|r|absent|N1|A"),
                   ref_key = c("47000000001/1/unitA#unitA@none", "47000000001/1/unitA#unitA@groups", "47000000001/1/unitA#unitA@supplied", "s|unitA|r|none|N1|A", "47000000001/1/unitA#unitA@absent"),
                   fields = c("fingerprint;matrix_pre_ruv;call_counts", "fingerprint;matrix_pre_ruv;call_counts", "controls_matched", "matrix_pre_ruv", "fingerprint"), stringsAsFactors = FALSE)

test_that("S15: equal, not equal (part names only, no hash) and missing", {
    d <- withr::local_tempdir(); bl <- file.path(d, "baseline"); msha <- make_baseline(bl, part_b = "PB-CHANGED")
    reader <- k317BaselineReader(bl, msha)
    res <- k317BlindCompare(l0_rows(), bmap, reader)
    get <- function(p, f) res[res$pair_id == p & res$field == f, ]
    expect_identical(get("p1", "fingerprint")$result, "equal")
    expect_identical(get("p1", "matrix_pre_ruv")$result, "equal")
    expect_identical(get("p1", "call_counts")$result, "equal")
    expect_identical(get("p2", "matrix_pre_ruv")$result, "equal")
    expect_identical(get("p2", "fingerprint")$result, "equal")              # same fingerprint, part hash differs only in the baseline's parts file: not read
    expect_identical(get("p3", "controls_matched")$result, "missing")       # the baseline has no record for the supplied run
    expect_identical(get("p5", "fingerprint")$result, "missing")            # no L0 cell and no baseline run
    expect_identical(get("p4", "matrix_pre_ruv")$result, "not equal")       # within pair: groups vs none matrices differ
    res2 <- k317BlindCompare(l0_rows(fingerprint = c("FPA1", "FPX", "FPS")), bmap, reader)
    r <- res2[res2$pair_id == "p2" & res2$field == "fingerprint", ]
    expect_identical(r$result, "not equal")
    expect_identical(r$parts_differing, "partB")
    expect_identical(res2$parts_differing[res2$field != "fingerprint"], rep("", sum(res2$field != "fingerprint")))
    txt <- paste(unlist(res2), collapse = " ")
    expect_false(grepl("FPX|FPB1|PB1|PB-CHANGED|PA1|MB1", txt))
    res3 <- k317BlindCompare(l0_rows(call_counts = c("a1:g1-g2=5;a1:g1-g3=7", "a1:g1-g2=5;a1:g1-g3=6", "")), bmap, reader)
    expect_identical(res3$result[res3$pair_id == "p1" & res3$field == "call_counts"], "not equal")
    expect_identical(res3$parts_differing[res3$pair_id == "p1" & res3$field == "call_counts"], "")
    expect_match(k317BlindCountLine(res2), "^n_pairs=\\d+ n_equal=\\d+ n_not_equal=\\d+ n_missing=\\d+$")
    expect_identical(k317BlindCountLine(res), sprintf("n_pairs=%d n_equal=%d n_not_equal=%d n_missing=%d", nrow(res), sum(res$result == "equal"), sum(res$result == "not equal"), sum(res$result == "missing")))
})

test_that("S15: a changed manifest or baseline file halts with a class and no value", {
    d <- withr::local_tempdir(); bl <- file.path(d, "baseline"); msha <- make_baseline(bl)
    m1 <- refusal_message(k317BaselineReader(bl, strrep("0", 64L)))
    expect_match(m1, "^k317_baseline_manifest_differs")
    expect_false(grepl(msha, m1, fixed = TRUE))
    expect_identical(refusal_class(k317BaselineReader(bl, strrep("0", 64L))), "k317_baseline_manifest_differs")
    reader <- k317BaselineReader(bl, msha)
    writeLines("tampered FPA1", file.path(bl, "47000000001/1/unitA/records-summary.tsv"))
    cls <- refusal_class(k317BlindCompare(l0_rows(), bmap, reader))
    expect_identical(cls, "k317_baseline_hash_mismatch")
    expect_false(grepl("FPA1|tampered", refusal_message(k317BlindCompare(l0_rows(), bmap, reader))))
})

test_that("S15: the baseline can be read from a git ref", {
    skip_if(Sys.which("git") == "")
    d <- withr::local_tempdir(); repo <- file.path(d, "repo"); dir.create(repo)
    bl <- file.path(repo, "docs", "bl"); msha <- make_baseline(bl)
    g <- function(...) withr::with_dir(repo, system2("git", c("-c", "user.name=t", "-c", "user.email=t@example.invalid", ...), stdout = FALSE, stderr = FALSE))
    g("init", "-q"); g("add", "-A"); g("commit", "-q", "-m", "fixture")
    res <- withr::with_dir(repo, k317BlindCompare(l0_rows(), bmap, k317BaselineReader("git:HEAD:docs/bl", msha)))
    expect_identical(res$result[res$pair_id == "p1" & res$field == "fingerprint"], "equal")
})

test_that("S15: the script writes blind-compare.tsv with one count line, prints that line only, and exits 2 on missing", {
    d <- withr::local_tempdir(); bl <- file.path(d, "baseline"); msha <- make_baseline(bl, part_b = "PB-CHANGED")
    ident <- file.path(d, "l0-identity.tsv"); tsv(l0_rows(fingerprint = c("FPA1", "FPX", "FPS")), ident)
    mp <- file.path(d, "l0-map.tsv"); ok_map <- bmap[bmap$pair_id %in% c("p1", "p2", "p4"), ]; tsv(ok_map, mp)
    out <- file.path(d, "out")
    r <- run_script("k317-blind-compare.R", c(shQuote(out), shQuote(bl), msha, shQuote(mp), shQuote(ident)))
    expect_identical(r$status, 0L)
    expect_length(r$out, 1L)
    expect_match(r$out, "^n_pairs=\\d+ n_equal=\\d+ n_not_equal=\\d+ n_missing=0")
    lines <- readLines(file.path(out, "blind-compare.tsv"))
    expect_identical(lines[[1L]], "pair_id\tfield\tresult\tparts_differing")
    expect_match(lines[[length(lines)]], "^n_pairs=")
    expect_true(any(grepl("p2\tfingerprint\tnot equal\tpartB", lines, fixed = TRUE)))
    expect_false(any(grepl("FPX|FPB1|PB1|MB1", c(lines, r$out))))
    expect_identical(sort(list.files(out)), "blind-compare.tsv")
    tsv(bmap, mp)
    out2 <- file.path(d, "out2")
    r2 <- run_script("k317-blind-compare.R", c(shQuote(out2), shQuote(bl), msha, shQuote(mp), shQuote(ident)))
    expect_identical(r2$status, 2L)
    r3 <- run_script("k317-blind-compare.R", c(shQuote(file.path(d, "out3")), shQuote(bl), strrep("0", 64L), shQuote(mp), shQuote(ident)))
    expect_identical(r3$status, 1L)
    expect_identical(readLines(file.path(d, "out3", "error-class.txt")), "k317_baseline_manifest_differs")
    expect_false(any(grepl(msha, r3$out, fixed = TRUE)))
    expect_false(file.exists(file.path(d, "out3", "blind-compare.tsv")))
})

# ---- 7.4: request-generation check ------------------------------------------------------------------------------------------
test_that("7.4: a plan whose option cell has no `none` baseline of its own set, unit, variant and design is refused", {
    plan <- data.frame(run = c("u@none", "u@a", "u@none@N2", "u@a@N2"), set = "s", unit = "u", option = c("none", "a", "none", "a"),
                       variant = c("", "", "N2", "N2"), design = "", baseline_run = c("u@none", "u@none", "u@none@N2", "u@none@N2"), stringsAsFactors = FALSE)
    expect_true(k317CheckBaselineInPlan(plan))
    p1 <- plan; p1$baseline_run[2] <- "u@absent"
    expect_identical(refusal_class(k317CheckBaselineInPlan(p1)), "k317_baseline_not_in_plan")
    p2 <- plan; p2$baseline_run[2] <- NA
    expect_identical(refusal_class(k317CheckBaselineInPlan(p2)), "k317_baseline_not_in_plan")
    p3 <- plan; p3$baseline_run[4] <- "u@none"                  # the N2 cell pointing at the N1 baseline
    expect_identical(refusal_class(k317CheckBaselineInPlan(p3)), "k317_baseline_not_in_plan")
    p4 <- plan[plan$run != "u@none@N2", ]                       # N2 group without its none
    expect_identical(refusal_class(k317CheckBaselineInPlan(p4)), "k317_baseline_not_in_plan")
})

test_that("7.4: a request whose design group holds no `none` is refused by the generator check; the CLI exits 1", {
    script <- function(only) list(path = "docs/qa/workflow-execution/kit/kit-295/counted.R", args = list("metabolomics", "166", "metab_lc", "-", "sets=H", "o-1", only))
    good <- list(scripts = list(script("counted;units=re:^H;opts=legacy_automatic,none;designb=technical_replicates,none;bd=groups_all_features_batch,none"),
                                list(path = "docs/qa/workflow-execution/kit/kit-295/score-job.R", args = list("o-score"))))
    expect_true(k317CheckRequestBaselines(good))
    bad_bd <- good; bad_bd$scripts[[1L]] <- script("counted;units=re:^H;opts=legacy_automatic,none;bd=groups_all_features_batch,batch_in_model")
    expect_identical(refusal_class(k317CheckRequestBaselines(bad_bd)), "k317_baseline_not_in_plan")
    bad_b <- good; bad_b$scripts[[1L]] <- script("counted;units=re:^H;opts=legacy_automatic;designb=technical_replicates")
    expect_identical(refusal_class(k317CheckRequestBaselines(bad_b)), "k317_baseline_not_in_plan")
    only_opts <- good; only_opts$scripts[[1L]] <- script("counted;units=re:^H;opts=legacy_automatic,supplied_controls")      # opts always gets its none
    expect_true(k317CheckRequestBaselines(only_opts))
    d <- withr::local_tempdir()
    jsonlite::write_json(good, file.path(d, "good.json"), auto_unbox = TRUE)
    jsonlite::write_json(bad_bd, file.path(d, "bad.json"), auto_unbox = TRUE)
    expect_identical(run_script("k317-plan-check.R", c("requests", shQuote(file.path(d, "good.json"))))$status, 0L)
    r <- run_script("k317-plan-check.R", c("requests", shQuote(file.path(d, "good.json")), shQuote(file.path(d, "bad.json"))))
    expect_identical(r$status, 1L)
    expect_true(any(grepl("REFUSED bad.json k317_baseline_not_in_plan", r$out, fixed = TRUE)))
    tsv(data.frame(run = c("u@none", "u@a"), option = c("none", "a"), baseline_run = c("u@none", "u@missing")), file.path(d, "plan.tsv"))
    expect_identical(run_script("k317-plan-check.R", c("plan", shQuote(file.path(d, "plan.tsv"))))$status, 1L)
})

# ---- runner side of the scorer interface (KIT-317 plan columns, option classes) --------------------------------------------
test_that("the plan carries the KIT-317 columns and the batch options have their classes", {
    withr::local_envvar(c(K295_ROOT = NA))
    withr::with_dir(root, {
        source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
        source("docs/qa/workflow-execution/kit/kit-295/plan-writer.R")
        source("docs/qa/workflow-execution/kit/kit-295/k295-cell.R")
    })
    expect_identical(k295OptionClass("prot_dia", "batch_in_model"), "batch_in_model")
    expect_identical(k295OptionClass("prot_dia", "groups_all_features_batch"), "w_in_model")
    expect_identical(k295OptionClass("trx_screen", "groups_all_features_batch"), "w_in_model")
    expect_identical(k295CellRuv("prot_dia", "batch_in_model"), "off")
    expect_identical(k295CellRuv("trx_screen", "groups_all_features_batch"), "factors_in_model")
    expect_identical(k295CellRuv("prot_dia", "none"), "off")
    cfg <- k295PlanConfig(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"))
    opts <- c("none", "supplied_controls", "batch_in_model", "groups_all_features_batch")
    cells <- data.frame(run = paste0("H01a@", opts), unit = "H01a", option = opts, route = "metab_lc", set = "H", variant = "N1", design = "A", induced = "", exit = "completed", stringsAsFactors = FALSE)
    plan <- k295BuildPlan(cells, cfg, design_file_of = function(r) NA_character_, primary_of = function(r) "", controls_keys_of = function(r) paste0("keys-", r))
    expect_identical(plan$batch_in_model, c("FALSE", "FALSE", "TRUE", "TRUE"))
    expect_identical(plan$option_class, c("none", "w_in_model", "batch_in_model", "w_in_model"))
    expect_identical(plan$supplied_controls_file, c("", "keys-H01a@supplied_controls", "", ""))
    expect_identical(unique(plan$split_pair), "H01")
    expect_identical(unique(plan$null_error_summary), "TRUE")
    expect_true(all(plan$baseline_run == "H01a@none"))
})
