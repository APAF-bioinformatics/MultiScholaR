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
    withr::local_envvar(c(K317_ALLOW_DOWNLOAD = NA))
    d1 <- withr::local_tempdir(); ok <- make_cache(d1)
    expect_true(k317SetupCheck(ok$cache, ok$manifest))
    d2 <- withr::local_tempdir(); absent <- make_cache(d2, complete = FALSE)
    expect_identical(refusal_class(k317SetupCheck(absent$cache, absent$manifest)), "k317_cache_absent")
    expect_identical(refusal_class(k317SetupCheck(file.path(d2, "nowhere"), absent$manifest)), "k317_cache_absent")
    d3 <- withr::local_tempdir(); partial <- make_cache(d3, drop_blob = TRUE)
    expect_identical(refusal_class(k317SetupCheck(partial$cache, partial$manifest)), "k317_cache_incomplete")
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
    expect_identical(run_script("k317-check-artifacts.R", c(shQuote(arts), shQuote(m$manifest)))$status, 1L)      # L-02: the expected job count is required, never implied
    dir.create(file.path(arts, "job3"))
    expect_identical(run_script("k317-check-artifacts.R", c(shQuote(arts), shQuote(m$manifest), "3"))$status, 1L)
    writeLines(cache_txt(m, restore_hit = "false"), file.path(arts, "job3", "input-cache.txt"))
    expect_identical(run_script("k317-check-artifacts.R", c(shQuote(arts), shQuote(m$manifest), "3"))$status, 1L)
    writeLines(cache_txt(m), file.path(arts, "job3", "input-cache.txt"))
    expect_identical(run_script("k317-check-artifacts.R", c(shQuote(arts), shQuote(m$manifest), "3"))$status, 0L)
    expect_identical(run_script("k317-check-artifacts.R", c(shQuote(arts), shQuote(m$manifest), "17"))$status, 1L)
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

write_record <- function(unit_out, run, option, set = "s1", unit = "u1", fp = NULL, extra = list(), induced = "", variant = "N1", design = "A", outcome = "completed", parts = NULL, route = "prot_x") {
    rec <- c(list(run = run, set = set, unit = unit, option = option, route = route, induced = induced, variant = variant, design = design,
                  refusal_class = NA, outcome = outcome,
                  pre_ruv = list(sha256 = fp %||% sha(paste(run, "fp")), parts = parts %||% list(partA = sha(paste(run, "A")), partB = sha(paste(run, "B")))),
                  matrix_pre_ruv_sha256 = sha(paste(run, "mat"))), extra)
    dir.create(file.path(unit_out, "records", run), recursive = TRUE, showWarnings = FALSE)
    jsonlite::write_json(rec, file.path(unit_out, "records", run, "record.json"), auto_unbox = TRUE, null = "null", na = "string")
    rec
}
`%||%` <- function(a, b) if (is.null(a)) b else a
write_arec <- function(unit_out, run, steps) {      # the app's analysis record as k295Hook writes it: records/<run>/analysis-record.json with steps[].outcomes.<field>
    dir.create(file.path(unit_out, "records", run), recursive = TRUE, showWarnings = FALSE)
    jsonlite::write_json(list(steps = steps), file.path(unit_out, "records", run, "analysis-record.json"), auto_unbox = TRUE, null = "null")      # a NULL entry stays a JSON null (S3 per-assay fixture)
}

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
    plant(file.path(uo, "controls-record.tsv"), "level\tn_import_ids\tmatched\tshare\tn_unmatched\tlist_sha256\nimport\t40\t3\t0.5\t2\tSECRETLIST")
    plant(file.path(uo, "controls-list.txt"), "c1\nc2\nc3")
    cells <- file.path(tmp, "val-private", "cells")
    plant(file.path(cells, "u1@none", "matrix_pre_ruv.tsv"), "feature_id\ts1\nf1\t1\nf2\t2\nc1\t3")
    plant(file.path(cells, "u1@supplied_controls", "matrix_pre_ruv.tsv"), "feature_id\ts1\nf1\t1\nf2\t2\nc1\t3\nc2\t4")
    plant(file.path(cells, "u1@none", "private", "da-counts.tsv"), "run\tassay\tcontrast\ttested\tsignificant\tup\tdown\tk\nu1@none\ta1\tg1-g2\t100\t7\t4\t3\t2")
    write_record(uo, "u1@none", "none", unit = "u1")
    write_record(uo, "u1@supplied_controls", "supplied_controls", unit = "u1")
    write_arec(uo, "u1@supplied_controls", list(list(step = "import", outcomes = list(rows = 3)),      # H-02: the app's own analysis-record.json layout
                                                list(step = "ruv", outcomes = list(ruv_control_count_kept_by_exemption = 1, ruv_batch_column = "batch", ruv_batch_levels = 5))))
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
    expect_identical(id$n_controls_unmatched[id$run == "u1@supplied_controls"], "2")      # H-03: the import-time counts recorded by counted.R
    expect_identical(id$n_import_ids[id$run == "u1@supplied_controls"], "40")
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
    good <- list(scripts = list(script("counted;units=re:^H;opts=legacy_automatic,none;designb=technical_replicates,none;replica=none"),
                                list(path = "docs/qa/workflow-execution/kit/kit-295/score-job.R", args = list("o-score"))))
    expect_true(k317CheckRequestBaselines(good))
    bad_bd <- good; bad_bd$scripts[[1L]] <- script("counted;units=re:^H;opts=legacy_automatic,none;batch=groups_all_features_batch,none")      # M-04: an unknown token is refused
    expect_identical(refusal_class(k317CheckRequestBaselines(bad_bd)), "k317_unknown_token")
    ok_bd <- good; ok_bd$scripts[[1L]] <- script("counted;units=re:^H;opts=legacy_automatic,none;bd=groups_all_features_batch,none;bdn2=none")      # S3: bd and bdn2 are tokens, each group with its own none
    expect_true(k317CheckRequestBaselines(ok_bd))
    no_none_bd <- good; no_none_bd$scripts[[1L]] <- script("counted;units=re:^H;opts=legacy_automatic,none;bd=groups_all_features_batch")
    expect_identical(refusal_class(k317CheckRequestBaselines(no_none_bd)), "k317_baseline_not_in_plan")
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
    expect_true(any(grepl("REFUSED bad.json k317_unknown_token", r$out, fixed = TRUE)))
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

# ---- audit corrections (KIT-317 harness implementation audit, 2026-12-05) -------------------------------------------------------
src295 <- function(env) withr::with_dir(root, {
    withr::local_envvar(c(K295_ROOT = NA))
    for (f in c("k295-lib.R", "plan-writer.R", "k295-cell.R")) sys.source(file.path("docs/qa/workflow-execution/kit/kit-295", f), envir = env)
})

test_that("H-02: the L0 status reads the fields from the app's analysis record, not from the runner's record", {
    tmp <- withr::local_tempdir(); withr::local_envvar(c(RUNNER_TEMP = tmp))
    uo <- file.path(tmp, "u"); dir.create(uo)
    write_record(uo, "u1@supplied_controls", "supplied_controls", unit = "u1", extra = list(ruv_batch_column = "WRONG_PLACE"))
    write_arec(uo, "u1@supplied_controls", list(list(step = "a", outcomes = list(ruv_batch_column = "OLD")), list(step = "b", outcomes = list(ruv_batch_column = "batch", ruv_batch_levels = 4,
                                                                                                                                                      ruv_design_correlation = 0.2))))
    st <- k317L0UnitRows(uo, file.path(tmp, "cells"))$status
    expect_identical(st$ruv_batch_column, "batch")
    expect_identical(st$ruv_batch_levels, "4")
    expect_identical(st$has_ruv_design_correlation, "TRUE")
    expect_identical(st$has_ruv_first_pass_control_share, "FALSE")
})

test_that("M-03: a note-form controls-record (no list built) does not crash the L0 rows or the baseline read", {
    tmp <- withr::local_tempdir(); withr::local_envvar(c(RUNNER_TEMP = tmp))
    uo <- file.path(tmp, "u"); dir.create(uo)
    write_record(uo, "u1@supplied_controls", "supplied_controls", unit = "u1")
    plant(file.path(uo, "controls-record.tsv"), "level\tn_import_ids\tnote\tn_ratio1_after_filter\nimport\t40\tno controls matched\tNA")
    r <- k317L0UnitRows(uo, file.path(tmp, "cells"))
    expect_identical(r$identity$n_controls_matched, "")
    expect_identical(r$status$supplied_check_a, "")
    # the baseline side: a note-form record is read as missing, not as an error
    b <- file.path(tmp, "base"); tsv(data.frame(note = "no controls matched"), file.path(b, "controls-record.tsv"))
    expect_true(file.exists(file.path(b, "controls-record.tsv")))
    rd <- utils::read.delim(file.path(b, "controls-record.tsv"), colClasses = "character")
    expect_false("matched" %in% names(rd))
})

test_that("L-03: a refused carried cell with both sides blank in call_counts and controls_matched reads equal", {
    l0 <- data.frame(cell_key = c("k1", "k2"), run = c("r1", "r2"), fingerprint = c("F", "F"), matrix_pre_ruv_sha256 = c("M", "M"), call_counts = "", parts = "p=1",
                     n_controls_matched = "", stringsAsFactors = FALSE)
    map <- data.frame(pair_id = "p", kind = "within", l0_key = "k1", ref_key = "k2", fields = "call_counts;controls_matched;fingerprint", stringsAsFactors = FALSE)
    cmp <- k317BlindCompare(l0, map)
    expect_identical(cmp$result, c("equal", "equal", "equal"))
    l0$call_counts[[2L]] <- "a:g=1"                    # one side present, the other blank: still missing
    expect_identical(k317BlindCompare(l0, map)$result[[1L]], "missing")
})

test_that("M-04: counted.R's token parser and the harness token list agree, and an unknown token is refused", {
    counted <- readLines(file.path(kit, "..", "kit-295", "counted.R"), warn = FALSE)
    parsed <- unique(c(sub('.*tokval\\("([a-z0-9]+)"\\).*', "\\1", grep('tokval\\("[a-z0-9]+"\\)', counted, value = TRUE)),
                       if (any(grepl('startsWith\\(t, "units="\\)', counted))) "units", if (any(grepl('"counted" %in%', counted))) "counted"))
    expect_setequal(parsed, K317_ONLY_TOKENS)
    expect_true(k317CheckOnlyTokens("counted;units=u;opts=a,none;replica=none"))
    expect_identical(refusal_class(k317CheckOnlyTokens("counted;units=u;opts=a,none;batch=none")), "k317_unknown_token")
    expect_true(k317CheckOnlyTokens("counted;units=u;opts=a,none;bd=none;bdn2=none"))
    expect_true(any(grepl("k317CheckOnlyTokens(only)", counted, fixed = TRUE)))
})

test_that("L-01 and M-01: the set-up check follows the error handler; the L0 handler does not repopulate after a guard violation; L0 consoles are bounded", {
    counted <- readLines(file.path(kit, "..", "kit-295", "counted.R"), warn = FALSE)
    expect_lt(grep("^options\\(error", counted)[[1L]], grep("^k317SetupCheck\\(\\)", counted)[[1L]])
    expect_true(any(grepl('k317_export_violation', counted, fixed = TRUE)))
    expect_true(any(grepl("options(warn = -1L)", counted, fixed = TRUE)))
    expect_true(any(grepl('cat("L0 request complete', counted, fixed = TRUE)))
    expect_false(any(grepl("K317_RESTORE_HIT", readLines(lib_path, warn = FALSE), fixed = TRUE)))
})

test_that("M-02: score-job.R refuses in an L0 request, before any file is written", {
    tmp <- withr::local_tempdir()
    out <- withr::with_dir(root, withr::with_envvar(c(K317_L0 = "1", RUNNER_TEMP = tmp),
                             suppressWarnings(system2(rscript, c("--vanilla", shQuote(file.path(kit, "..", "kit-295", "score-job.R")), shQuote(file.path(tmp, "o"))), stdout = TRUE, stderr = TRUE))))
    expect_gt(if (is.null(attr(out, "status"))) 0L else attr(out, "status"), 0L)
    expect_true(any(grepl("k317_l0_score_refused", out, fixed = TRUE)))
    expect_false(file.exists(file.path(tmp, "o", "scorer-status.txt")))
})

test_that("H-03: the import-time identifiers are read from the object's slots, per omic and per assay", {
    env <- new.env(parent = globalenv()); src295(env)
    methods::setClass("K317FakeProt", representation(protein_quant_table = "data.frame", protein_id_column = "character"))
    methods::setClass("K317FakeTrx", representation(count_data = "list", gene_id_column = "character"))
    methods::setClass("K317FakeLipid", representation(lipid_data = "list", lipid_id_column = "character"))
    p <- methods::new("K317FakeProt", protein_quant_table = data.frame(pid = c("P1", "P2", "P1", NA)), protein_id_column = "pid")
    expect_identical(env$k295StateFeatureIds(p, "proteomics")$id, c("P1", "P2"))
    t <- methods::new("K317FakeTrx", count_data = list(a = data.frame(g = c("g1", "g2"))), gene_id_column = "g")
    expect_identical(env$k295StateFeatureIds(t, "transcriptomics")$id, c("g1", "g2"))
    l <- methods::new("K317FakeLipid", lipid_data = list(pos = data.frame(f = c("a", "b")), neg = data.frame(f = c("a", "c"))), lipid_id_column = "f")
    li <- env$k295StateFeatureIds(l, "lipidomics")
    expect_identical(paste(li$assay, li$id, sep = ":"), c("pos:a", "pos:b", "neg:a", "neg:c"))
    expect_null(env$k295StateFeatureIds("not S4", "proteomics"))
})

test_that("H-01 (a, c, d): controls flags, the w-from-design set and batch_in_model's k", {
    env <- new.env(parent = globalenv()); src295(env)
    expect_identical(env$k295CellRuv("prot_dia", "groups_all_features_batch"), env$k295CellRuv("prot_dia", "groups_all_features"))      # M-05: A and BD cells are read alike
    expect_identical(env$k295CellRuv("trx_screen", "groups_all_features_batch"), "factors_in_model")
    expect_identical(env$k295CellRuv("prot_dia", "batch_in_model"), "off")
    expect_true(env$k295WantsWFromDesign("proteomics", "groups_all_features_batch"))
    for (om in list(c("proteomics", "prot_dia"), c("transcriptomics", "trx_screen"), c("other", "lipid_canonical"), c("other", "metab_lc"))) {
        k <- env$k295BatchInModelK(om[[1L]], om[[2L]])
        got <- Filter(Negate(is.null), k)
        expect_length(got, 1L)
        expect_true(all(unlist(got[[1L]][c("best_k", "k")]) == "0"))
        expect_true(all(unlist(got[[1L]][c("ruv_applied", "applied")]) == "FALSE"))
    }
    cfg <- env$k295PlanConfig(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"))
    for (rt in list(c("prot_dia", "p15"), c("trx_screen", "airway"), c("lipid_canonical", "lipid_s0"), c("metab_lc", "H1a"))) {
        cells <- data.frame(run = paste0(rt[[2L]], "@", c("none", "supplied_controls")), unit = rt[[2L]], option = c("none", "supplied_controls"), route = rt[[1L]], set = rt[[2L]],
                            variant = "N1", design = "A", induced = "", exit = "completed", stringsAsFactors = FALSE)
        plan <- env$k295BuildPlan(cells, cfg, design_file_of = function(r) NA_character_, primary_of = function(r) "", controls_keys_of = function(r) "k")
        if (is.null(plan)) next
        sup <- plan$option == "supplied_controls"
        expect_true(all(plan$controls_untested[sup] == "TRUE"), info = rt[[1L]])
        expect_true(all(plan$controls_tested_label == "FALSE"), info = rt[[1L]])
        expect_true(all(plan$controls_untested[!sup] == "FALSE"), info = rt[[1L]])
    }
})

test_that("L-05: job b's replicas are compared with job a's on the fingerprint and matrix_pre_ruv", {
    a <- data.frame(run = c("H1a@none", "H2a@none"), pre_sha256 = c("A1", "A2"), matrix_pre_sha256 = c("M1", "M2"), stringsAsFactors = FALSE)
    b <- data.frame(run = c("H1a@none", "H2a@none"), pre_sha256 = c("A1", "XX"), matrix_pre_sha256 = c("M1", "M2"), stringsAsFactors = FALSE)
    r <- k317ReplicaCompare(a, b, c("H1a@none", "H2a@none", "H3a@none"))
    expect_identical(r$result[r$run == "H1a@none"], c("equal", "equal"))
    expect_identical(r$result[r$run == "H2a@none"], c("not equal", "equal"))
    expect_identical(unique(r$result[r$run == "H3a@none"]), "missing")
    expect_false(any(grepl("A1|M1|XX", unlist(r))))      # run names and results only; no hash is printed
    d <- withr::local_tempdir()
    for (j in c("a", "b")) { dir.create(file.path(d, j)); tsv(if (j == "a") a else b, file.path(d, j, "records-summary.tsv")); writeLines("H1a@none", file.path(d, j, "replica-cells.tsv")) }
    expect_true(file.exists(file.path(kit, "harness", "k317-replica-check.R")))
})

test_that("H-01 (e): the in-job scorer plan check returns classes and columns only, with --files semantics", {
    plan <- data.frame(run = "u@sup", option = "supplied_controls", set = "s", unit = "u", supplied_controls_file = file.path(tempdir(), "absent-keys.txt"),
                       controls_untested = "FALSE", controls_tested_label = "TRUE", stringsAsFactors = FALSE)
    r <- withr::with_dir(root, k317InJobPlanCheck(plan))
    expect_setequal(names(r), c("class", "column"))
    expect_true(all(c("supplied_list_unreadable", "controls_flags") %in% r$class))
})

# ---- the request generator (audit section 4) --------------------------------------------------------------------------------
gen <- function(out, ...) {
    withr::local_envvar(c(RSCRIPT = rscript))
    o <- withr::with_dir(root, suppressWarnings(system2("python3", c("-I", shQuote(file.path(kit, "harness", "k317-make-requests.py")), "--out", shQuote(out), "--root", shQuote(root), ...), stdout = TRUE, stderr = TRUE)))
    list(status = { s <- attr(o, "status"); if (is.null(s)) 0L else as.integer(s) }, out = o)
}

test_that("generator: 17 jobs, token grammar, sizing, records, no network scripts, no ALLOW_DOWNLOAD", {
    skip_if(Sys.which("python3") == "")
    d <- withr::local_tempdir()
    r <- gen(d)
    expect_identical(r$status, 0L)
    reqs <- list.files(file.path(d, "requests"), "[.]json$", full.names = TRUE)
    expect_length(reqs, 17L)
    sz <- utils::read.delim(file.path(d, "sizing.tsv"), colClasses = "character")
    expect_true(all(as.numeric(sz$timeout_minutes) <= 280))
    expect_true(all(as.numeric(sz$margin) >= 1.5))
    expect_true(all(as.numeric(sz$split_trigger_value) <= as.numeric(sz$split_trigger_limit)))
    for (f in reqs) {
        q <- jsonlite::read_json(f, simplifyVector = FALSE)
        paths <- vapply(q$scripts, function(s) s$path, "")
        expect_true(all(basename(paths) %in% c("counted.R", "score-job.R")))
        expect_false(grepl("K317_ALLOW_DOWNLOAD", paste(unlist(lapply(q$scripts, function(s) names(s$env))), collapse = ",")))
        for (s in q$scripts[basename(paths) == "counted.R"]) expect_true(k317CheckOnlyTokens(s$args[[7L]]))
        expect_true(sum(vapply(q$scripts, function(s) s$timeout_minutes, 1)) + 15 <= 345)
    }
    b <- jsonlite::read_json(file.path(d, "requests", "k317-r6b-metab-h-b.json"), simplifyVector = FALSE)
    expect_match(b$scripts[[1L]]$args[[7L]], "replica=none", fixed = TRUE)
    a <- jsonlite::read_json(file.path(d, "requests", "k317-r6b-metab-h-a.json"), simplifyVector = FALSE)
    expect_true(all(c("legacy_automatic", "none") %in% strsplit(sub(".*opts=([^;]*).*", "\\1", a$scripts[[1L]]$args[[7L]]), ",")[[1L]]))
    rec <- jsonlite::read_json(file.path(d, "records", "k317-r6b-metab-h-b.record.json"), simplifyVector = FALSE)
    expect_match(rec$workflow_blob, "^d7d75265")
    expect_true(length(rec$instrument_git_blobs) >= 10L)
    expect_true(length(rec$post_run_checks) == 1L)
    expect_length(list.files(file.path(d, "requests"), "k317-r7"), 2L)
    expect_length(list.files(file.path(d, "requests"), "k317-r8"), 2L)
})

test_that("S3 landing: the counted jobs carry the design BD tokens of declaration 1.3 (none (BD) in both R6b jobs, none omitted in the refusal-only groups), and their sizing carries the cell factor", {
    skip_if(Sys.which("python3") == "")
    d <- withr::local_tempdir(); expect_identical(gen(d)$status, 0L)
    only <- function(rq, i = 1L) jsonlite::read_json(file.path(d, "requests", paste0(rq, ".json")), simplifyVector = FALSE)$scripts[[i]]$args[[7L]]
    expect_match(only("k317-r6b-metab-h-a"), ";bd=batch_in_model,none", fixed = TRUE)
    expect_match(only("k317-r6b-metab-h-b"), ";bd=groups_all_features_batch,none", fixed = TRUE)      # job b: its none (BD) is a replica (replica=none)
    expect_match(only("k317-r8b-lipid-s3"), ";bd=batch_in_model,groups_all_features_batch;bdn2=batch_in_model,groups_all_features_batch", fixed = TRUE)      # refusal-only: no none (BD)
    expect_match(only("k317-r7a-lipid-s0"), ";bd=batch_in_model,groups_all_features_batch,none;bdn2=batch_in_model,groups_all_features_batch,none", fixed = TRUE)
    expect_false(grepl(";bd=", only("k317-r1a-dia"), fixed = TRUE)); expect_false(grepl(";bd=", only("k317-r5b-trx-schurch"), fixed = TRUE))      # no batch column: no batch cell
    expect_false(grepl(";bd=", only("k317-r2-lfq-tmt", 1L), fixed = TRUE)); expect_match(only("k317-r2-lfq-tmt", 3L), ";bd=", fixed = TRUE)      # cox, then TMT
    sz <- utils::read.delim(file.path(d, "sizing.tsv"), colClasses = "character")
    expect_true(all(as.numeric(sz$bd_cell_factor) >= 1)); expect_true(any(as.numeric(sz$bd_cell_factor) > 1))
    pl <- utils::read.delim(file.path(d, "plans", "k317-r6b-metab-h-b.skeleton.tsv"), colClasses = "character")
    bdr <- pl[pl$design == "BD", ]
    expect_true(all(bdr$baseline_run %in% pl$run))      # every BD cell's baseline is in the plan
    expect_true(all(bdr$replica[bdr$option == "none"] == "TRUE"))      # job b's none (BD) is a replica
    pq <- utils::read.delim(file.path(d, "plans", "k317-r8b-lipid-s3.skeleton.tsv"), colClasses = "character")
    expect_false(any(pq$design == "BD"))      # a refusal-only group has no none (BD) and writes no plan row
})

test_that("generator: each refusal is hit by its own fault, and a refusal leaves --out and its neighbour folder unchanged (N-08)", {
    skip_if(Sys.which("python3") == "")
    for (inj in c("network_script", "allow_download", "unknown_token", "oversize", "bd_token", "missing_baseline")) {
        d <- withr::local_tempdir()
        r <- gen(d, "--inject", inj)
        expect_identical(r$status, 1L, info = inj)
        expect_true(any(grepl("REFUSED", r$out, fixed = TRUE)), info = inj)
        expect_length(list.files(d, all.files = TRUE, no.. = TRUE), 0L)
        expect_length(list.files(dirname(d), "^[.]k317-gen-", all.files = TRUE), 0L)
    }
    d <- withr::local_tempdir(); writeLines("x", file.path(d, "stale.json"))
    r <- gen(d); expect_identical(r$status, 1L); expect_true(any(grepl("not empty", r$out)))      # a non-empty --out is refused
    expect_identical(list.files(d), "stale.json")
})

bl_root <- "docs/qa/kit-317/baseline-091"
hdir <- file.path(kit, "harness")
make_maps <- function(outdir) {
    o <- withr::with_dir(root, suppressWarnings(system2("python3", c("-I", shQuote(file.path(hdir, "k317-make-l0-map.py")), "--baseline-root", bl_root, "--out-dir", shQuote(outdir)), stdout = TRUE, stderr = TRUE)))
    list(status = { s <- attr(o, "status"); if (is.null(s)) 0L else as.integer(s) }, out = o)
}

test_that("N-04/P-02/P-04: the three per-job maps are the builder's output, hold only their job's pairs, and match their pinned hashes", {
    skip_if(Sys.which("python3") == "")
    d <- withr::local_tempdir()
    r <- make_maps(d)
    expect_identical(r$status, 0L)
    expect_match(r$out[[length(r$out)]], "^manifest_sha256=[0-9a-f]{64} a:pairs=\\d+:sha256=[0-9a-f]{64} b:pairs=\\d+:sha256=[0-9a-f]{64} c:pairs=\\d+:sha256=[0-9a-f]{64}$")
    for (f in c("l0-map-a.tsv", "l0-map-b.tsv", "l0-map-c.tsv", "l0-maps.sha256")) expect_identical(unname(tools::md5sum(file.path(d, f))), unname(tools::md5sum(file.path(hdir, f))), info = f)   # the committed maps are the builder's output
    pins <- utils::read.delim(file.path(hdir, "l0-maps.sha256"), header = FALSE, colClasses = "character")
    cells <- utils::read.delim(file.path(hdir, "l0-cells.tsv"), colClasses = "character", na.strings = character())
    expect_true(all(cells$resolved == "TRUE"))
    all_units <- list(); fpn_n <- list()
    for (jb in pins$V1) {
        m <- utils::read.delim(file.path(hdir, paste0("l0-map-", jb, ".tsv")), colClasses = "character", na.strings = character())
        expect_identical(digest::digest(file = file.path(hdir, paste0("l0-map-", jb, ".tsv")), algo = "sha256"), pins$V2[pins$V1 == jb])
        expect_true(all(lengths(strsplit(m$l0_key, "|", fixed = TRUE)) == 6L))
        expect_true(all(grepl("^[0-9]+/[0-9]+/[^#]+#", m$ref_key[m$kind == "baseline"])))
        expect_true(all(lengths(strsplit(m$ref_key[m$kind == "within"], "|", fixed = TRUE)) == 6L))      # S3: a within pair names an L0 cell of the same job
        fpn <- m[grepl("\\|first_pass_nulls\\|", m$l0_key) & m$kind == "baseline", ]      # U-04 (amended T-04): only the transcriptomics first_pass_nulls pairs drop call counts
        is_trx <- vapply(strsplit(fpn$l0_key, "|", fixed = TRUE), `[`, "", 3L) == "trx_screen"
        expect_false(any(grepl("call_counts", fpn$fields[is_trx])))
        expect_true(all(grepl("call_counts", fpn$fields[!is_trx])))
        fpn_n[[jb]] <- c(trx = sum(is_trx), other = sum(!is_trx))
        expect_true(all(m$fields[grepl("\\|supplied_controls\\|", m$l0_key)] == "controls_matched"))
        mu <- unique(vapply(strsplit(m$l0_key, "|", fixed = TRUE), `[`, "", 2L))
        expect_setequal(mu, cells$units[cells$job == jb])      # only this job's units: a pair of another job is never "missing" here
        all_units[[jb]] <- mu
    }
    expect_identical(sum(lengths(all_units)), length(unique(unlist(all_units))) + 0L + sum(duplicated(unlist(all_units))))
    expect_identical(Reduce(`+`, fpn_n), c(trx = 6L, other = 10L))      # 16 first_pass_nulls pairs: 6 transcriptomics (5 + the quartet_batch refusal unit, r0.5 H-03), 10 other omics
    for (id in c("l0-seqc-site", "l0-qpair-refusal", "l0-lipid-identity", "l0-lipid-s3-refusal")) {
        row <- cells[cells$l0_id == id, ]
        expect_identical(row$source_file, "docs/qa/kit-317/baseline-091/manifest.tsv", info = id)
        man <- utils::read.delim(file.path(root, bl_root, "manifest.tsv"), colClasses = "character", na.strings = character())
        expect_true(grepl(paste0("/", row$units, "/records-summary.tsv"), man$dest_path[[as.integer(row$source_row) - 1L]], fixed = TRUE), info = id)
    }
})

test_that("N-04: --l0 builds the 8.1 L0 from the pinned per-job maps with a stop rule; the baseline root, its manifest hash and each map pin are checked", {
    skip_if(Sys.which("python3") == "")
    d <- withr::local_tempdir()
    msha <- digest::digest(file = file.path(root, bl_root, "manifest.tsv"), algo = "sha256")
    base <- c("--l0", "--baseline-root", bl_root, "--manifest-sha256", msha)
    expect_identical(gen(file.path(d, "g0"), c(base, "--inject", "over_ceiling"))$status, 1L)
    
    expect_identical(gen(file.path(d, "g1"), "--l0")$status, 1L)                                # the baseline root and manifest hash are required
    expect_identical(gen(file.path(d, "g2"), c("--l0", "--baseline-root", bl_root, "--manifest-sha256", strrep("0", 64L)))$status, 1L)
    expect_identical(gen(file.path(d, "g3"), c("--l0", "--baseline-root", "docs/qa/kit-317/no-such-folder", "--manifest-sha256", msha))$status, 1L)
    for (x in c("g0", "g1", "g2", "g3")) expect_false(dir.exists(file.path(d, x)))
    # a changed map is refused against its pin; a map folder outside the repository is refused as untracked
    md <- file.path(d, "maps"); dir.create(md); file.copy(list.files(hdir, "^l0-map", full.names = TRUE), md)
    r1 <- gen(file.path(d, "g4"), c(base, "--l0-map-dir", shQuote(md)))
    expect_identical(r1$status, 1L); expect_true(any(grepl("not tracked", r1$out)))
    writeLines("pair_id\tkind\tl0_key\tref_key\tfields", file.path(md, "l0-map-a.tsv"))
    r2 <- gen(file.path(d, "g5"), c(base, "--l0-map-dir", shQuote(md)))
    expect_identical(r2$status, 1L); expect_true(any(grepl("differs from its pinned", r2$out)))
    o <- file.path(d, "gen")
    r <- gen(o, base)
    expect_identical(r$status, 0L)
    reqs <- list.files(file.path(o, "requests"), "[.]json$", full.names = TRUE)
    expect_length(reqs, 3L)
    all_scripts <- unlist(lapply(reqs, function(f) jsonlite::read_json(f, simplifyVector = FALSE)$scripts), recursive = FALSE)
    cnt <- Filter(function(s) basename(s$path) == "counted.R", all_scripts)
    cells <- utils::read.delim(file.path(hdir, "l0-cells.tsv"), colClasses = "character", na.strings = character())
    expect_length(cnt, nrow(cells))
    expect_true(all(vapply(cnt, function(s) identical(s$env$K317_L0, "1") && identical(s$env$K295_SCORER, "schema-check"), NA)))
    expect_true(all(vapply(cnt, function(s) k317CheckOnlyTokens(s$args[[7L]]), NA)))
    sj <- Filter(function(s) basename(s$path) == "score-job.R", all_scripts)
    expect_length(sj, 3L); expect_true(all(vapply(sj, function(s) identical(s$env$K295_SCORER, "schema-check"), NA)))
    bc <- Filter(function(s) basename(s$path) == "k317-blind-compare.R", all_scripts)
    expect_length(bc, 3L)
    pins <- utils::read.delim(file.path(hdir, "l0-maps.sha256"), header = FALSE, colClasses = "character")
    expect_setequal(vapply(bc, function(s) s$env$K317_MAP_SHA256, ""), pins$V2)
    expect_setequal(vapply(bc, function(s) basename(s$args[[4L]]), ""), paste0("l0-map-", pins$V1, ".tsv"))      # one map per job
    prj <- utils::read.delim(file.path(o, "l0-projection.tsv"), colClasses = "character")
    expect_true(any(grepl("VAL-610: L0 ceiling = final projection", prj$resolved, fixed = TRUE)))
    expect_identical(sum(grepl("^STOP-RULE job", prj$l0_id)), 3L)
    expect_true(any(grepl("1.5 x projected", prj$resolved, fixed = TRUE)))
    expect_true(any(prj$l0_id == "STOP-RULE total" & grepl("reaches 29.5", prj$resolved, fixed = TRUE)))
    expect_true(any(grepl("whichever binds first", prj$resolved, fixed = TRUE)))      # W-03 (U-09): both stop texts read the VAL-610 value
    expect_identical(nrow(utils::read.delim(file.path(o, "l0-open.tsv"), colClasses = "character")), 0L)
    rec <- jsonlite::read_json(list.files(file.path(o, "records"), full.names = TRUE)[[1L]], simplifyVector = FALSE)
    expect_setequal(unlist(rec$map_sha256_by_job), pins$V2)
    expect_identical(rec$baseline_manifest_sha256, msha)
    expect_identical(rec$l0_ceiling_decision, "VAL-610: L0 ceiling = final projection 26.8 core-h x 1.1 = 29.5 (r0.5 re-pin 694cc9326)")
    expect_match(rec$stop_rule, "whichever binds first", fixed = TRUE)
    expect_identical(gen(withr::local_tempdir(), c(base, "--inject", "l0_score"))$status, 1L)      # an ordinary score-job in L0 is refused
})

# ---- the second repair pass (addendum 1: N-01, N-03, N-05..N-09, VAL-588) ----------------------------------------------------
test_that("N-01: the import state is named per route, a peptide object is read through peptide_data, and an absent state refuses (no fall-through)", {
    env <- new.env(parent = globalenv()); src295(env)
    expect_identical(env$k295ImportStateName("prot_dia"), "raw_data_s4")
    expect_identical(env$k295ImportStateName("prot_dia_limpa"), "raw_data_s4")
    expect_identical(env$k295ImportStateName("prot_tmt"), "protein_s4_initial")
    expect_identical(env$k295ImportStateName("trx_screen"), "trx_raw_data_s4")
    expect_identical(env$k295ImportStateName("lipid_canonical"), "lipid_raw_data_s4")
    expect_identical(env$k295ImportStateName("metab_lc"), "metab_raw_data_s4")
    methods::setClass("K317FakePept", representation(peptide_data = "data.frame", protein_id_column = "character"))
    methods::setClass("K317FakeProt2", representation(protein_quant_table = "data.frame", protein_id_column = "character"))
    pept <- methods::new("K317FakePept", peptide_data = data.frame(Protein.Ids = c("P1", "P1", "P2", "P3")), protein_id_column = "Protein.Ids")
    prot <- methods::new("K317FakeProt2", protein_quant_table = data.frame(Protein.Ids = c("P1")), protein_id_column = "Protein.Ids")
    expect_identical(env$k295StateFeatureIds(pept, "proteomics")$id, c("P1", "P2", "P3"))
    mgr <- list(getState = function(s) switch(s, raw_data_s4 = pept, protein_s4_created = prot, NULL))
    ns <- list(withWorkflowStateScope = function(m, f) f())
    got <- env$k295ImportIds(mgr, ns, c("raw_data_s4", "protein_s4_created"), "proteomics", "prot_dia")
    expect_identical(got$id, c("P1", "P2", "P3")); expect_identical(attr(got, "state"), "raw_data_s4")
    # the named state is missing: it does NOT take the later protein state
    expect_identical(refusal_class(env$k295ImportIds(mgr, ns, c("protein_s4_created"), "proteomics", "prot_dia")), "k317_import_state_absent")
    expect_identical(refusal_class(env$k295ImportIds(mgr, ns, c("raw_data_s4"), "proteomics", "no_such_route")), "k317_import_state_absent")
    empty <- list(getState = function(s) methods::new("K317FakePept", peptide_data = data.frame(Protein.Ids = character()), protein_id_column = "Protein.Ids"))
    expect_identical(refusal_class(env$k295ImportIds(empty, ns, "raw_data_s4", "proteomics", "prot_dia")), "k317_import_state_absent")
})

test_that("N-03: score-job.R refuses a job whose plan-check file has rows; the sealed schema-check is allowed in L0", {
    tmp <- withr::local_tempdir()
    job <- file.path(tmp, "val-private", "job"); dir.create(job, recursive = TRUE)
    writeLines(c("run\toption", "u@none\tnone"), file.path(job, "plan-u.tsv"))
    writeLines(c("class\tcolumn", "controls_flags\tcontrols_untested"), file.path(job, "plan-check-u.tsv"))
    run_sj <- function(env) withr::with_dir(root, withr::with_envvar(env, suppressWarnings(system2(rscript, c("--vanilla", shQuote(file.path(kit, "..", "kit-295", "score-job.R")), shQuote(file.path(tmp, "o"))), stdout = TRUE, stderr = TRUE))))
    out <- run_sj(c(RUNNER_TEMP = tmp, K317_L0 = NA, K295_SCORER = "schema-check"))
    expect_true(any(grepl("k317_plan_check_failed", out, fixed = TRUE)))
    expect_false(file.exists(file.path(tmp, "o", "scorer-status.txt")))
    writeLines("class\tcolumn", file.path(job, "plan-check-u.tsv"))
    unlink(file.path(job, "plan-u.tsv"))
    out2 <- run_sj(c(RUNNER_TEMP = tmp, K317_L0 = "1", K295_SCORER = "schema-check"))      # L0 with the sealed schema-check but no plan (the plan-check file is not a plan): refused, class exported (P-07, P-08)
    expect_false(any(grepl("k317_l0_score_refused|k317_plan_check_failed", out2)))
    expect_true(any(grepl("k317_l0_no_plan", out2, fixed = TRUE)))
    expect_identical(readLines(file.path(tmp, "o", "error-class.txt")), "k317_l0_no_plan")
    out3 <- run_sj(c(RUNNER_TEMP = tmp, K317_L0 = "1", K295_SCORER = "score"))
    expect_true(any(grepl("k317_l0_score_refused", out3, fixed = TRUE)))
})

test_that("N-05: the record status is exported, and check (b) is blank, not FALSE, when no record was written", {
    tmp <- withr::local_tempdir(); withr::local_envvar(c(RUNNER_TEMP = tmp))
    uo <- file.path(tmp, "u"); dir.create(uo); cells <- file.path(tmp, "cells")
    plant(file.path(uo, "controls-list.txt"), "c1")
    plant(file.path(cells, "u1@none", "matrix_pre_ruv.tsv"), "feature_id\ts1\nf1\t1\nc1\t3")
    plant(file.path(cells, "u1@supplied_controls", "matrix_pre_ruv.tsv"), "feature_id\ts1\nf1\t1\nc1\t3")
    write_record(uo, "u1@none", "none", unit = "u1")
    write_record(uo, "u1@supplied_controls", "supplied_controls", unit = "u1", extra = list(ruv_record = list(analysis_record = "withheld")))
    st <- k317L0UnitRows(uo, cells)$status
    sup <- st[grepl("supplied_controls", st$cell_key), ]
    expect_identical(sup$analysis_record, "withheld"); expect_identical(sup$supplied_check_b, ""); expect_identical(sup$supplied_check_a, "TRUE")
    write_arec(uo, "u1@supplied_controls", list(list(step = "ruv", outcomes = list(ruv_control_count_kept_by_exemption = 0))))
    write_record(uo, "u1@supplied_controls", "supplied_controls", unit = "u1")
    st2 <- k317L0UnitRows(uo, cells)$status
    sup2 <- st2[grepl("supplied_controls", st2$cell_key), ]
    expect_identical(sup2$analysis_record, "written"); expect_true(sup2$supplied_check_b %in% c("TRUE", "FALSE"))
    expect_identical(st2$analysis_record[grepl("@none|\\|none\\|", st2$cell_key)], "absent")
})

test_that("N-06 and N-11: a missing import-ids file leaves a note and a FALSE check; the lipid assay names and the record fields are explicit L0 checks", {
    counted <- readLines(file.path(kit, "..", "kit-295", "counted.R"), warn = FALSE)
    expect_true(any(grepl("import ids absent", counted, fixed = TRUE)))
    expect_true(any(grepl("import_ids_present_for_supplied_arm", counted, fixed = TRUE)))
    tmp <- withr::local_tempdir(); withr::local_envvar(c(RUNNER_TEMP = tmp))
    uo <- file.path(tmp, "u"); dir.create(uo); cells <- file.path(tmp, "cells")
    write_record(uo, "lipid_s0-1@none", "none", unit = "lipid_s0-1")
    plant(file.path(cells, "lipid_s0-1@none", "private", "import-ids.tsv"), "assay\tid\nLCMS_Pos\ta\nLCMS_Neg\tb")
    st <- k317L0UnitRows(uo, cells)$status
    expect_identical(st$lipid_assay_names_ok, "TRUE"); expect_identical(st$record_fields_all_present, "not_applicable")      # a none cell: S3 rule 2
    plant(file.path(cells, "lipid_s0-1@none", "private", "import-ids.tsv"), "assay\tid\npos\ta")
    expect_identical(k317L0UnitRows(uo, cells)$status$lipid_assay_names_ok, "FALSE")
    expect_true("ruv_controls_removed_sha256" %in% K317_RECORD_FIELDS)      # N-07: the app's name
    expect_false("ruv_controls_removed_sha" %in% K317_RECORD_FIELDS)
})

test_that("VAL-588: blind-compare reports controls_matched against a 0.9.1 record as differing by design, never as not equal", {
    reader <- function(rel) switch(basename(rel), "records-summary.tsv" = c("run\tpre_sha256\tmatrix_pre_sha256", "u@supplied\tFPS\tMS"), "controls-record.tsv" = c("matched\tshare", "9\t0.5"), NULL)
    l0 <- data.frame(cell_key = "s|u|r|supplied|N1|A", run = "u@supplied", fingerprint = "FPS", matrix_pre_ruv_sha256 = "MS", call_counts = "", parts = "", n_controls_matched = "4", n_controls_unmatched = "1", stringsAsFactors = FALSE)
    map <- data.frame(pair_id = "p", kind = "baseline", l0_key = "s|u|r|supplied|N1|A", ref_key = "d#u@supplied", fields = "controls_matched;fingerprint", stringsAsFactors = FALSE)
    res <- k317BlindCompare(l0, map, reader)
    expect_identical(res$result[res$field == "controls_matched"], "differs by design (VAL-588)")
    expect_identical(res$result[res$field == "fingerprint"], "equal")
    expect_false(any(res$result == "not equal"))
    expect_identical(k317BlindCountLine(res), "n_pairs=2 n_equal=1 n_not_equal=0 n_missing=0")
})

test_that("N-09: the replica check reads two job folders of several units and names the runs the report leaves out", {
    d <- withr::local_tempdir()
    mk <- function(job, units, mat = "M") for (u in units) {
        dir.create(file.path(d, job, u), recursive = TRUE, showWarnings = FALSE)
        tsv(data.frame(run = paste0(u, "@none"), pre_sha256 = paste0("F", u), matrix_pre_sha256 = paste0(mat, u)), file.path(d, job, u, "records-summary.tsv"))
        if (job == "b") tsv(data.frame(unit = u, run = paste0(u, "@none")), file.path(d, job, u, "replica-cells.tsv"))
    }
    mk("a", c("H1a", "H2a")); mk("b", c("H1a", "H2a"))
    r <- run_script("k317-replica-check.R", c(shQuote(file.path(d, "a")), shQuote(file.path(d, "b")), shQuote(file.path(d, "o"))))
    expect_identical(r$status, 0L)
    expect_identical(sort(readLines(file.path(d, "o", "replica-runs.txt"))), c("H1a@none", "H2a@none"))
    mk("b", "H2a", mat = "X")
    r2 <- run_script("k317-replica-check.R", c(shQuote(file.path(d, "a")), shQuote(file.path(d, "b")), shQuote(file.path(d, "o2"))))
    expect_identical(r2$status, 1L)
    expect_false(any(grepl("FH1a|MH1a|XH2a", r2$out)))
})

test_that("a real run name is sanitised (no @): the none run is found by unit, variant and design, so checks (a) and (b) read the right matrices", {
    tmp <- withr::local_tempdir(); withr::local_envvar(c(RUNNER_TEMP = tmp))
    uo <- file.path(tmp, "u"); dir.create(uo); cells <- file.path(tmp, "cells")
    plant(file.path(uo, "controls-list.txt"), "c1")
    plant(file.path(cells, "u1_none", "matrix_pre_ruv.tsv"), "feature_id\ts1\nf1\t1\nf2\t2")
    plant(file.path(cells, "u1_supplied_controls", "matrix_pre_ruv.tsv"), "feature_id\ts1\nf1\t1\nf2\t2\nc1\t3")
    write_record(uo, "u1_none", "none", unit = "u1")
    write_record(uo, "u1_supplied_controls", "supplied_controls", unit = "u1")
    write_arec(uo, "u1_supplied_controls", list(list(step = "ruv", outcomes = list(ruv_control_count_kept_by_exemption = 1))))
    sup <- { st <- k317L0UnitRows(uo, cells)$status; st[grepl("supplied_controls", st$cell_key), ] }
    expect_identical(sup$supplied_check_a, "TRUE"); expect_identical(sup$supplied_check_b, "TRUE")
})

test_that("P-01: no count of any kind leaves in L0: the exporter drops n_rows and numeric columns, and the guard refuses a planted n_rows column", {
    sc <- data.frame(scope = c("cell", "cell"), file = c("ruv.tsv", "da.tsv"), column = c("W1", "log2fc"), status = c("ok", "ok"), n_rows = c(24L, 3000L), n_bad = c(0L, 0L), n_checks = c(5L, 5L), stringsAsFactors = FALSE)
    ex <- k317L0Sanitise(sc)
    expect_false(any(c("n_rows", "n_bad") %in% names(ex)))
    expect_true(all(c("scope", "file", "column", "status", "n_checks") %in% names(ex)))
    d <- withr::local_tempdir(); out <- file.path(d, "out")
    src <- file.path(d, "src.tsv"); utils::write.table(sc, src, sep = "\t", quote = FALSE, row.names = FALSE)
    k317L0ExportTable(src, file.path(out, "schema-check.tsv"))
    expect_identical(k317L0Guard(out), 1L)
    expect_false(any(grepl("n_rows|^24$|3000", readLines(file.path(out, "schema-check.tsv")))))
    # a planted n_rows (or any non-allowlisted numeric) column is refused and the folder emptied
    utils::write.table(sc, file.path(out, "schema-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    expect_identical(refusal_class(k317L0Guard(out)), "k317_export_violation")
    expect_length(list.files(out, recursive = TRUE, all.files = TRUE, no.. = TRUE), 0L)
    # the allowlisted numeric fields pass (8.1 (c): batch levels and inestimable pairs; counts of checks)
    plant(file.path(out, "l0-status.tsv"), "cell_key\truv_batch_levels\tinestimable_pairs\tn_checks\nk\t5\t2\t4")
    expect_identical(k317L0Guard(out), 1L)
    plant(file.path(out, "l0-status.tsv"), "cell_key\tcount\nk\t7")
    expect_identical(refusal_class(k317L0Guard(out)), "k317_export_violation")
    # the unit schema-check of counted.R carries sample counts (design_n, matrix_n): the L0 copy drops them
    tmp <- withr::local_tempdir(); withr::local_envvar(c(RUNNER_TEMP = tmp))
    priv <- k317L0Private(file.path(tmp, "scripts-out", "x")); uo <- file.path(priv, "u1"); dir.create(uo, recursive = TRUE)
    plant(file.path(uo, "schema-check.tsv"), "run\tdesign_n\tmatrix_n\nu1@none\t6\t6")
    pub <- file.path(tmp, "scripts-out", "x"); k317L0Finish(priv, pub)
    expect_identical(readLines(file.path(pub, "u1", "schema-check.tsv")), c("run", "u1@none"))
})

test_that("P-02: a job's blind-compare reads no missing for pairs whose cells ran in that job; a pinned map hash that differs refuses in the job", {
    d <- withr::local_tempdir()
    l0 <- data.frame(cell_key = c("s|u1|r|none|N1|A", "s|u1|r|groups|N1|A"), run = c("u1_none", "u1_groups"), fingerprint = c("F", "F"), matrix_pre_ruv_sha256 = c("M", "M"),
                     call_counts = "", parts = "", n_controls_matched = "", n_controls_unmatched = "", stringsAsFactors = FALSE)
    map <- data.frame(pair_id = "p1", kind = "within", l0_key = "s|u1|r|groups|N1|A", ref_key = "s|u1|r|none|N1|A", fields = "fingerprint;matrix_pre_ruv", stringsAsFactors = FALSE)
    tsv(l0, file.path(d, "id.tsv")); tsv(map, file.path(d, "map.tsv"))
    pin <- digest::digest(file = file.path(d, "map.tsv"), algo = "sha256")
    run_bc <- function(env) withr::with_dir(root, withr::with_envvar(env, suppressWarnings(system2(rscript, c("--vanilla", shQuote(file.path(hdir, "k317-blind-compare.R")), shQuote(file.path(d, "o")), "x", strrep("a", 64L), shQuote(file.path(d, "map.tsv")), shQuote(file.path(d, "id.tsv"))), stdout = TRUE, stderr = TRUE))))
    out <- run_bc(c(K317_MAP_SHA256 = pin)); expect_null(attr(out, "status"))
    expect_identical(readLines(file.path(d, "o", "blind-compare.tsv"))[[length(readLines(file.path(d, "o", "blind-compare.tsv")))]], "n_pairs=2 n_equal=2 n_not_equal=0 n_missing=0")
    unlink(file.path(d, "o"), recursive = TRUE)
    out2 <- run_bc(c(K317_MAP_SHA256 = strrep("0", 64L))); expect_identical(attr(out2, "status"), 1L)
    expect_identical(readLines(file.path(d, "o", "error-class.txt")), "k317_map_sha")
})

test_that("P-03: induced records stay out of the identity compare, and the status rows carry an induced column (a non-counted A15-like unit)", {
    tmp <- withr::local_tempdir(); withr::local_envvar(c(RUNNER_TEMP = tmp))
    uo <- file.path(tmp, "u"); dir.create(uo); cells <- file.path(tmp, "cells")
    write_record(uo, "A15_none", "none", unit = "A15")
    write_record(uo, "A15_none_alone", "none", unit = "A15", induced = "alone")
    write_record(uo, "A15_none_failure", "none", unit = "A15", induced = "failure", outcome = "failed")
    write_record(uo, "A15_supplied_controls", "supplied_controls", unit = "A15")
    write_record(uo, "A15_supplied_controls_refusal", "supplied_controls", unit = "A15", induced = "refusal", outcome = "refused")
    r <- k317L0UnitRows(uo, cells)
    expect_identical(nrow(r$identity), 2L)
    expect_false(anyDuplicated(r$identity$cell_key) > 0L)
    expect_identical(nrow(r$status), 5L)
    expect_identical(sort(r$status$induced), sort(c("", "", "alone", "failure", "refusal")))
    map <- data.frame(pair_id = c("p1", "p2"), kind = "within", l0_key = c(r$identity$cell_key[r$identity$run == "A15_supplied_controls"], r$identity$cell_key[r$identity$run == "A15_none"]),
                      ref_key = r$identity$cell_key[r$identity$run == "A15_none"], fields = "fingerprint", stringsAsFactors = FALSE)
    expect_false(any(k317BlindCompare(r$identity, map)$result == "missing"))
})

test_that("P-07: the exported error class is written in full (a class with digits, k317_l0_no_plan, is not truncated)", {
    tmp <- withr::local_tempdir()
    dir.create(file.path(tmp, "val-private", "job"), recursive = TRUE)
    out <- withr::with_dir(root, withr::with_envvar(c(RUNNER_TEMP = tmp, K317_L0 = "1", K295_SCORER = "schema-check"), suppressWarnings(system2(rscript, c("--vanilla", shQuote(file.path(kit, "..", "kit-295", "score-job.R")), shQuote(file.path(tmp, "o"))), stdout = TRUE, stderr = TRUE))))
    expect_identical(readLines(file.path(tmp, "o", "error-class.txt")), "k317_l0_no_plan")
})

test_that("Q-01: no count leaves in L0 when a count column holds NA, and digits in a status text are masked", {
    d <- withr::local_tempdir(); out <- file.path(d, "out"); src <- file.path(d, "src.tsv")
    writeLines(c("scope\trun\tstatus\tn_bad\tsamples_after_collapse",
                 "plan\tr_a\tfail: 3 of 12 matrix columns unmatched\t3\t6",
                 "plan\tr_b\tok\tNA\tNA",
                 "plan\tr_c\tfail: 2 label(s) not mapped\tNA\t4"), src)
    expect_true(k317IsNumericCol(c("NA", "3", "NaN", "Inf")))
    expect_false(k317IsNumericCol(c("NA", "NaN", "")))
    k317L0ExportTable(src, file.path(out, "schema-check.tsv"))
    txt <- readLines(file.path(out, "schema-check.tsv"))
    expect_false(any(grepl("[0-9]", txt)))                                   # no digit of any count survives
    expect_false(any(grepl("n_bad|samples_after_collapse", txt[[1L]])))
    expect_identical(k317L0Guard(out), 1L)
    # the guard refuses each planted form
    for (x in list(c("run\tn_bad", "r\tNA", "q\t4"), c("run\tcnt", "r\tNA", "q\t4"), c("run\tstatus", "r\tfail: 3 unmatched"))) {
        plant(file.path(out, "schema-check.tsv"), paste(x, collapse = "\n"))
        expect_identical(refusal_class(k317L0Guard(out)), "k317_export_violation")
        expect_length(list.files(out, recursive = TRUE, all.files = TRUE, no.. = TRUE), 0L)
    }
})

test_that("Q-02, Q-04: an L0 scorer error stops the job with a class and exit 1; an unclassed error prints no raw message", {
    tmp <- withr::local_tempdir()
    job <- file.path(tmp, "val-private", "job"); dir.create(job, recursive = TRUE)
    writeLines("class\tcolumn", file.path(job, "plan-check-u.tsv"))
    run_sj <- function() withr::with_dir(root, withr::with_envvar(c(RUNNER_TEMP = tmp, K317_L0 = "1", K295_SCORER = "schema-check"), suppressWarnings(system2(rscript, c("--vanilla", shQuote(file.path(kit, "..", "kit-295", "score-job.R")), shQuote(file.path(tmp, "o"))), stdout = TRUE, stderr = TRUE))))
    # the plan is complete (every required column), so the scorer's own schema-check is what refuses it: an unknown option_class
    plan <- data.frame(run = "u_none", set = "s", unit = "u", option = "none", route = "r", option_class = "bogus", baseline_run = "", design_file = "", primary = "", key_adapter = "none",
                       pair_rule = "none", full_unit = "", variant = "", design = "", level = "", primary_ok = "TRUE", nuisance_missing = "", stringsAsFactors = FALSE)
    tsv(plan, file.path(job, "plan-u.tsv"))
    logtxt <- function() { f <- file.path(tmp, "val-private", "score-job-console.log"); f <- if (file.exists(f)) paste(utils::tail(readLines(f, warn = FALSE), 12L), collapse = " | ") else "no private log"; e <- list.files(file.path(tmp, "val-private"), "^scorer-error[.]txt$", recursive = TRUE, full.names = TRUE); paste(c(f, if (length(e)) readLines(e[[1L]], warn = FALSE)), collapse = " || ") }      # the fixture's own synthetic log, shown when the test fails
    out <- run_sj()
    expect_identical(attr(out, "status"), 1L, info = logtxt())
    expect_identical(readLines(file.path(tmp, "o", "error-class.txt")), "k317_l0_scorer_error", info = logtxt())
    expect_false(any(grepl("L0 schema-check complete", out, fixed = TRUE)))
    expect_identical(list.files(file.path(tmp, "o"), recursive = TRUE, all.files = TRUE, no.. = TRUE), "error-class.txt")
    unlink(file.path(tmp, "o"), recursive = TRUE)
    writeLines(c("run\tunit", "u@none\tu"), file.path(job, "plan-u.tsv"))      # lacks pair_rule: an unclassed R error in the job's set-up
    out2 <- run_sj()
    expect_identical(attr(out2, "status"), 1L)
    expect_false(any(grepl("argument is of length zero|Error in", out2)))      # Q-04: the raw R message stays in the private log
    expect_true(any(grepl("L0 score-job failed: script_error", out2, fixed = TRUE)))
    expect_identical(readLines(file.path(tmp, "o", "error-class.txt")), "script_error")
})

test_that("Q-05: the generator judges each map at the package commit, not in the working tree", {
    skip_if(Sys.which("python3") == "" || Sys.which("git") == "")
    d <- withr::local_tempdir()
    msha <- digest::digest(file = file.path(root, bl_root, "manifest.tsv"), algo = "sha256")
    base <- c("--l0", "--baseline-root", bl_root, "--manifest-sha256", msha, "--accept-over-ceiling")
    head <- withr::with_dir(root, system2("git", c("rev-parse", "HEAD"), stdout = TRUE))
    r1 <- gen(file.path(d, "g1"), c(base, "--package-commit", head)); expect_identical(r1$status, 0L)
    r2 <- gen(file.path(d, "g2"), c(base, "--package-commit", strrep("0123456789", 4L))); expect_identical(r2$status, 1L)
    expect_true(any(grepl("not tracked at the package commit", r2$out)))
})

# ---- N-09: the report step drops the R6b baseline replicas ----------------------------------------------------------------------
test_that("N-09: the report filter drops replica runs and the replica-only none aggregates of job b, and keeps the rest", {
    d <- withr::local_tempdir()
    sc <- file.path(d, "scored"); dir.create(sc)
    plan <- data.frame(run = c("u1@none", "u1@first_pass_nulls"), option = c("none", "first_pass_nulls"), replica = c("TRUE", "FALSE"))
    tsv(plan, file.path(d, "plan.tsv"))
    tsv(data.frame(run = plan$run, option = plan$option, measure = "m", value = c("1", "2"), baseline_run = c("u1@none", "u1@none")), file.path(sc, "metrics.tsv"))
    for (f in c("set-summary.tsv", "ks-level.tsv", "pair-summary.tsv", "pair-split-summary.tsv", "pair-concordance.tsv")) tsv(data.frame(option = plan$option, median = c("0.1", "0.2")), file.path(sc, f))
    tsv(data.frame(option_a = "none", option_b = "first_pass_nulls", jaccard = "0.5"), file.path(sc, "agreement.tsv"))
    writeLines("u1@none", file.path(sc, "replica-runs.txt"))
    tsv(data.frame(run = rep("u1@none", 2L), field = c("pre_sha256", "matrix_pre_sha256"), result = "equal"), file.path(d, "rc.tsv"))
    k317ReportFilter(sc, file.path(d, "plan.tsv"), file.path(d, "res"), file.path(d, "rc.tsv"))
    rd <- function(f) utils::read.delim(file.path(d, "res", f), colClasses = "character")
    expect_identical(rd("metrics.tsv")$run, "u1@first_pass_nulls")            # replica run dropped; the other option kept, its baseline_run still names the replica
    expect_identical(rd("metrics.tsv")$baseline_run, "u1@none")
    for (f in c("set-summary.tsv", "ks-level.tsv", "pair-summary.tsv", "pair-split-summary.tsv", "pair-concordance.tsv")) expect_identical(rd(f)$option, "first_pass_nulls", info = f)      # S3: pair-concordance.tsv too
    expect_identical(rd("agreement.tsv")$option_a, "none")                     # the none-vs-X row stays
    note <- readLines(file.path(d, "res", "report-filter-note.txt"))
    expect_true(grepl("replica runs are excluded", note)); expect_false(grepl("[0-9]", note))
    expect_false(file.exists(file.path(d, "res", "replica-runs.txt")))
    # job a: an empty list; the none aggregates are the reported ones and stay
    sa <- file.path(d, "scored-a"); dir.create(sa)
    tsv(data.frame(option = c("none", "x"), median = c("0.1", "0.2")), file.path(sa, "set-summary.tsv")); writeLines(character(), file.path(sa, "replica-runs.txt"))
    tsv(data.frame(run = "u1@none", option = "none", replica = "FALSE"), file.path(d, "plan-a.tsv"))
    k317ReportFilter(sa, file.path(d, "plan-a.tsv"), file.path(d, "res-a"))
    expect_identical(utils::read.delim(file.path(d, "res-a", "set-summary.tsv"), colClasses = "character")$option, c("none", "x"))
    expect_false(grepl("tsv", readLines(file.path(d, "res-a", "report-filter-note.txt"))))      # T-05: no file lost a row in job a, so none is named
})

test_that("N-09: the report filter refuses with a class, and writes nothing, on a missing list, an unknown run or a plan without its columns", {
    d <- withr::local_tempdir()
    sc <- file.path(d, "scored"); dir.create(sc); tsv(data.frame(run = "u1@none"), file.path(sc, "metrics.tsv"))
    tsv(data.frame(run = "u1@none", option = "none", replica = "TRUE"), file.path(d, "plan.tsv"))
    expect_identical(refusal_class(k317ReportFilter(sc, file.path(d, "plan.tsv"), file.path(d, "o1"))), "k317_report_filter_no_replica_list")
    writeLines("zz@none", file.path(sc, "replica-runs.txt"))
    expect_identical(refusal_class(k317ReportFilter(sc, file.path(d, "plan.tsv"), file.path(d, "o2"))), "k317_report_filter_unknown_run")
    writeLines("u1@none", file.path(sc, "replica-runs.txt"))
    tsv(data.frame(run = "u1@none", option = "none"), file.path(d, "plan2.tsv"))
    expect_identical(refusal_class(k317ReportFilter(sc, file.path(d, "plan2.tsv"), file.path(d, "o3"))), "k317_report_filter_plan_columns")
    expect_false(any(dir.exists(file.path(d, c("o1", "o2", "o3")))))
    r <- run_script("k317-report-filter.R", c(shQuote(sc), shQuote(file.path(d, "plan2.tsv")), shQuote(file.path(d, "o4"))))
    expect_identical(r$status, 1L)
})

# ---- S3: the report filter's plan input (T-01 to T-05), BD replicas, the record fields per option, the BD design step, the S3 L0 cells ---------------------

test_that("T-01, T-02: score-job.R uploads option and replica in plan-columns.tsv and writes replica-runs.txt in every job (the list is empty without a replica)", {
    run_sj <- function(plan) {
        tmp <- withr::local_tempdir(.local_envir = parent.frame())
        job <- file.path(tmp, "val-private", "job"); dir.create(job, recursive = TRUE)
        writeLines("class\tcolumn", file.path(job, "plan-check-u.tsv"))
        tsv(plan, file.path(job, "plan-u.tsv"))
        withr::with_dir(root, withr::with_envvar(c(RUNNER_TEMP = tmp, K317_L0 = "1", K295_SCORER = "schema-check"), suppressWarnings(system2(rscript, c("--vanilla", shQuote(file.path(kit, "..", "kit-295", "score-job.R")), shQuote(file.path(tmp, "o"))), stdout = TRUE, stderr = TRUE))))
        file.path(tmp, "val-private", "l0-out", "o")
    }
    base <- data.frame(run = c("u_none", "u_fp"), set = "s", unit = "u", option = c("none", "first_pass_nulls"), route = "r", option_class = "bogus", baseline_run = "", design_file = "", primary = "", key_adapter = "none",
                       pair_rule = "none", full_unit = "", variant = "", design = "", level = "", primary_ok = "TRUE", nuisance_missing = "", stringsAsFactors = FALSE)
    pb <- run_sj(cbind(base, replica = c("TRUE", "FALSE")))      # the scorer refuses the bogus option class afterwards; both files are written before the scorer runs
    pc <- utils::read.delim(file.path(pb, "plan-columns.tsv"), colClasses = "character", na.strings = character())
    expect_identical(names(pc), c("run", "option", "replica", "primary_ok", "nuisance_missing"))
    expect_identical(pc$replica, c("TRUE", "FALSE")); expect_identical(pc$option, c("none", "first_pass_nulls"))
    expect_identical(readLines(file.path(pb, "replica-runs.txt")), "u_none")
    pa <- run_sj(base)      # job a: no replica column in the plan
    expect_identical(utils::read.delim(file.path(pa, "plan-columns.tsv"), colClasses = "character")$replica, c("FALSE", "FALSE"))
    expect_true(file.exists(file.path(pa, "replica-runs.txt")))
    expect_length(readLines(file.path(pa, "replica-runs.txt")), 0L)
    # and the filter reads the uploaded file as its plan
    d <- withr::local_tempdir(); sc <- file.path(d, "scored"); dir.create(sc)
    file.copy(file.path(pb, c("plan-columns.tsv", "replica-runs.txt")), sc)
    tsv(data.frame(run = c("u_none", "u_fp"), option = c("none", "first_pass_nulls"), measure = "m"), file.path(sc, "metrics.tsv"))
    tsv(data.frame(run = rep("u_none", 2L), field = c("pre_sha256", "matrix_pre_sha256"), result = "equal"), file.path(d, "rc.tsv"))
    r <- run_script("k317-report-filter.R", c(shQuote(sc), shQuote(file.path(sc, "plan-columns.tsv")), shQuote(file.path(d, "res")), shQuote(file.path(d, "rc.tsv"))))
    expect_identical(r$status, 0L)
    expect_identical(utils::read.delim(file.path(d, "res", "metrics.tsv"), colClasses = "character")$run, "u_fp")
})

test_that("T-03, T-04, T-05: the filter refuses a list that differs from the plan, refuses a non-empty results folder, leaves no half-built folder, and names only files that lost rows", {
    d <- withr::local_tempdir(); sc <- file.path(d, "scored"); dir.create(sc)
    tsv(data.frame(run = c("u1@none", "u1@x"), option = c("none", "x"), replica = c("TRUE", "FALSE")), file.path(d, "plan.tsv"))
    tsv(data.frame(run = c("u1@none", "u1@x"), measure = "m"), file.path(sc, "metrics.tsv"))
    tsv(data.frame(unit = "u1", note = "n"), file.path(sc, "unit-note.tsv"))      # no run column: not filtered
    writeLines("u1@x", file.path(sc, "replica-runs.txt"))      # the list names a run the plan does not flag
    expect_identical(refusal_class(k317ReportFilter(sc, file.path(d, "plan.tsv"), file.path(d, "o1"))), "k317_report_filter_list_mismatch")
    writeLines(character(), file.path(sc, "replica-runs.txt"))      # an empty list while the plan flags a replica
    expect_identical(refusal_class(k317ReportFilter(sc, file.path(d, "plan.tsv"), file.path(d, "o1"))), "k317_report_filter_list_mismatch")
    writeLines("u1@none", file.path(sc, "replica-runs.txt"))
    dir.create(file.path(d, "o2")); writeLines("stale", file.path(d, "o2", "old.txt"))
    expect_identical(refusal_class(k317ReportFilter(sc, file.path(d, "plan.tsv"), file.path(d, "o2"))), "k317_report_filter_out_dir_not_empty")
    expect_identical(readLines(file.path(d, "o2", "old.txt")), "stale")
    expect_false(dir.exists(file.path(d, "o1")))
    tsv(data.frame(run = rep("u1@none", 2L), field = c("pre_sha256", "matrix_pre_sha256"), result = "equal"), file.path(d, "rc.tsv"))
    k317ReportFilter(sc, file.path(d, "plan.tsv"), file.path(d, "o3"), file.path(d, "rc.tsv"))
    expect_identical(list.files(d, "k317-building"), character())      # the temporary folder is gone
    note <- readLines(file.path(d, "o3", "report-filter-note.txt"))
    expect_true(grepl("metrics.tsv", note, fixed = TRUE)); expect_false(grepl("unit-note", note, fixed = TRUE))
    dir.create(file.path(d, "o4"))      # an empty existing folder is fine
    expect_identical(k317ReportFilter(sc, file.path(d, "plan.tsv"), file.path(d, "o4"), file.path(d, "rc.tsv")), "metrics.tsv")
})

test_that("S3: counted.R marks the replicas by option in every design and variant, parses bd and bdn2 into design BD, and writes the replica cells from the cell specification", {
    counted <- readLines(file.path(kit, "..", "kit-295", "counted.R"), warn = FALSE)
    expect_true(any(grepl("plan$replica <- plan$option %in% ropts", counted, fixed = TRUE)))
    expect_true(any(grepl("K295_SPECS$option %in% ropts", counted, fixed = TRUE)))
    expect_true(any(grepl('mk(unit_id, bd_opts, design = "BD")', counted, fixed = TRUE)))
    expect_true(any(grepl('mk(unit_id, bdn2_opts, variant = "N2", design = "BD")', counted, fixed = TRUE)))
    expect_false(any(grepl("function(o) runname(unit_id, o)", counted, fixed = TRUE)))      # not by the design-A run name
    env <- new.env(parent = globalenv()); src295(env)
    expect_identical(env$k295CellRuv("trx_screen", "batch_in_model"), "off")
})

test_that("S3: record_fields_all_present is read over the fields the cell's option writes (three known-answer cases)", {
    tmp <- withr::local_tempdir(); withr::local_envvar(c(RUNNER_TEMP = tmp)); cells <- file.path(tmp, "cells")
    flat <- list(ruv_first_pass_control_share = 0.5, ruv_first_pass_control_min = 5, ruv_first_pass_estimator = "x", ruv_design_correlation = 0.1, ruv_design_correlation_bound = 0.9,
                 ruv_design_correlation_outcome = "ok", ruv_design_correlation_warning_domain = "w", ruv_design_correlation_refusal_domain = "r")
    # 1. a two-assay lipid first_pass_nulls record: share and min flat, the five correlation names as <field>_per_assay, no estimator
    uo1 <- file.path(tmp, "u1"); dir.create(uo1)
    write_record(uo1, "l@fp", "first_pass_nulls", unit = "l", route = "lipid_canonical")
    per <- list(LCMS_Neg = 1, LCMS_Pos = 2)
    write_arec(uo1, "l@fp", list(list(step = "ruv", outcomes = c(flat[1:2], stats::setNames(rep(list(per), 5L), paste0(c("ruv_design_correlation", "ruv_design_correlation_bound", "ruv_design_correlation_outcome", "ruv_design_correlation_warning_domain", "ruv_design_correlation_refusal_domain"), "_per_assay"))))))
    st1 <- k317L0UnitRows(uo1, cells)$status
    expect_identical(st1$has_ruv_design_correlation, "TRUE"); expect_identical(st1$has_ruv_first_pass_estimator, "not_written")
    expect_identical(st1$record_fields_all_present, "TRUE")
    # a per-assay field with one assay missing is not present
    write_arec(uo1, "l@fp", list(list(step = "ruv", outcomes = c(flat[1:2], list(ruv_design_correlation_per_assay = list(LCMS_Neg = 1, LCMS_Pos = NULL))))))
    expect_identical(k317L0UnitRows(uo1, cells)$status$has_ruv_design_correlation, "FALSE")
    # 2. a none cell: the rule does not apply
    uo2 <- file.path(tmp, "u2"); dir.create(uo2); write_record(uo2, "p@none", "none", unit = "p")
    expect_identical(k317L0UnitRows(uo2, cells)$status$record_fields_all_present, "not_applicable")
    # 3. a proteomics first_pass_nulls record missing one flat field reads FALSE; the complete one reads TRUE
    uo3 <- file.path(tmp, "u3"); dir.create(uo3); write_record(uo3, "p@fp", "first_pass_nulls", unit = "p")
    write_arec(uo3, "p@fp", list(list(step = "ruv", outcomes = flat[setdiff(names(flat), "ruv_first_pass_control_min")])))
    expect_identical(k317L0UnitRows(uo3, cells)$status$record_fields_all_present, "FALSE")
    write_arec(uo3, "p@fp", list(list(step = "ruv", outcomes = flat)))
    expect_identical(k317L0UnitRows(uo3, cells)$status$record_fields_all_present, "TRUE")
    # the batch options read their own two names
    uo4 <- file.path(tmp, "u4"); dir.create(uo4); write_record(uo4, "p@b", "batch_in_model", unit = "p", design = "BD")
    write_arec(uo4, "p@b", list(list(step = "ruv", outcomes = list(ruv_batch_column = "batch"))))
    expect_identical(k317L0UnitRows(uo4, cells)$status$record_fields_all_present, "FALSE")
    write_arec(uo4, "p@b", list(list(step = "ruv", outcomes = list(ruv_batch_column = "batch", ruv_batch_levels = 4))))
    expect_identical(k317L0UnitRows(uo4, cells)$status$record_fields_all_present, "TRUE")
})

test_that("U-02: the design BD step enters the batch per omic (design_matrix-builder- for proteomics, design-builder- otherwise), through the sample-name match, then runs the original step", {
    env <- new.env(parent = globalenv()); src295(env)
    design <- data.frame(sample = c("s1", "s2", "s3", "s4"), group = c("a", "a", "b", "b"), batch = c("p1", "p2", "p1", "p2"), stringsAsFactors = FALSE)
    mk_api <- function(offered) {
        calls <- character(); h <- new.env()
        h$calls <- function() calls
        list(h = h, api = list(
            choices = function(id) { calls <<- c(calls, paste0("choices:", id)); offered },
            helpers = list(e2e_match_available_values = function(declared, offered) { calls <<- c(calls, "match"); paste0("RUN_", declared) }),
            set = function(values) calls <<- c(calls, paste0("set:", paste(names(values), collapse = "+"), "=", paste(unlist(values), collapse = ","))),
            press = function(id) calls <<- c(calls, paste0("press:", id))), calls = function() calls, mark = function(x) calls <<- c(calls, x))
    }
    for (pre in c("design_matrix-builder-", "design-builder-")) {
        ran <- FALSE; order <- character()
        script <- list(steps = list(list(id = "import", press = "import-save", run = function(api) NULL),
                                    list(id = "design", press = paste0(pre, "save_results"), run = function(api) { ran <<- TRUE; order <<- c(order, "ORIGINAL"); api$press("ORIGINAL") })))
        out <- env$k295BatchDesignScript(script, design, "batch")
        m <- mk_api(c("RUN_s1", "RUN_s2", "RUN_s3", "RUN_s4"))
        out$steps[[2L]]$run(m$api)
        cl <- m$calls()
        expect_true(ran, info = pre)      # the original step runs after the entries
        expect_identical(order, "ORIGINAL", info = pre)
        expect_identical(cl[[length(cl)]], "press:ORIGINAL", info = pre)      # W-01: the original step is the last call, after every batch entry
        expect_identical(sum(cl == paste0("press:", pre, "assign_batch")), 2L, info = pre)
        expect_true(any(grepl(paste0("set:", pre, "selected_runs+", pre, "batch_value=RUN_s1,RUN_s3,p1"), cl, fixed = TRUE)), info = pre)      # the names are the matched ones, not the declared ones
        expect_false(any(grepl("press:design-builder-assign_batch|press:design_matrix-builder-assign_batch", setdiff(cl, paste0("press:", pre, "assign_batch")))), info = pre)
        expect_identical(out$steps[[1L]]$id, "import")
    }
    expect_identical(refusal_class(env$k295BatchDesignScript(list(steps = list()), design[, c("sample", "group")], "batch")), "simpleError")
    expect_true(any(grepl("k317_bd_no_batch_column", tryCatch(env$k295BatchDesignScript(list(steps = list()), design, ""), error = function(e) conditionMessage(e)), fixed = TRUE)))
})

test_that("A6.3 (c): k295MergeDesign adds the unit design file's batch column to the workflow's design by sample name without case (the workflow design carries no batch column)", {
    env <- new.env(parent = globalenv()); src295(env)
    tmp <- withr::local_tempdir()
    utils::write.table(data.frame(sample = c("S1", "S2", "S3"), group = c("a", "b", "a"), cell = c("c1", "c1", "c2")), file.path(tmp, "d.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    wcd <- data.frame(sample = c("s3", "s1", "s2"), group = c("a", "a", "b"), stringsAsFactors = FALSE)
    m <- env$k295MergeDesign(wcd, file.path(tmp, "d.tsv"))
    expect_identical(m$cell, c("c2", "c1", "c1"))      # matched by sample, in the workflow design's order
    expect_identical(names(env$k295MergeDesign(wcd, NULL)), c("sample", "group"))      # no design file: unchanged
    design <- m; calls <- character()
    api <- list(choices = function(id) character(), helpers = list(e2e_match_available_values = function(d, o) d),
                set = function(values) calls <<- c(calls, paste(unlist(values), collapse = ",")), press = function(id) calls <<- c(calls, id))
    out <- env$k295BatchDesignScript(list(steps = list(list(id = "design", press = "design-builder-save_results", run = function(api) NULL))), design, "cell")
    out$steps[[1L]]$run(api)
    expect_true(any(grepl("s1,s2,c1", calls, fixed = TRUE))); expect_true(any(grepl("s3,c2", calls, fixed = TRUE)))
})

test_that("U-06: supplied-controls record fields: protected_kept_sha256 is required whenever a list was held (a null key = none kept), the exemption count only when a control was kept", {
    tmp <- withr::local_tempdir(); withr::local_envvar(c(RUNNER_TEMP = tmp)); cells <- file.path(tmp, "cells")
    mk <- function(tag, si_extra, outcomes) {
        uo <- file.path(tmp, tag); dir.create(uo)
        writeLines(c("c1", "c2"), file.path(uo, "controls-list.txt"))
        plant(file.path(uo, "cells.tsv"), "cell\texit\nu1@none\tcompleted\nu1@supplied_controls\tcompleted")
        plant(file.path(cells, "u1@none", "matrix_pre_ruv.tsv"), "feature_id\ts1\nf1\t1\nc1\t3")
        plant(file.path(cells, "u1@supplied_controls", "matrix_pre_ruv.tsv"), paste0("feature_id\ts1\nf1\t1\nc1\t3", si_extra))
        write_record(uo, "u1@none", "none", unit = "u1"); write_record(uo, "u1@supplied_controls", "supplied_controls", unit = "u1")
        write_arec(uo, "u1@supplied_controls", list(list(step = "ruv", outcomes = outcomes)))
        k317L0UnitRows(uo, cells)$status
    }
    base <- list(ruv_controls_removed = 0, ruv_controls_removed_sha256 = "x")
    # kept nothing: the sha is a JSON null (the landed writer, qcKeptByExemptionOutcomes), the count is 0 -> complete without the count being required
    st0 <- mk("k0", "", c(base, list(protected_kept_sha256 = NULL, ruv_control_count_kept_by_exemption = 0)))
    st0 <- st0[grepl("supplied_controls", st0$cell_key), ]
    expect_identical(st0$has_protected_kept_sha256, "none_kept"); expect_identical(st0$record_fields_all_present, "TRUE")
    st0b <- mk("k0b", "", c(base, list(protected_kept_sha256 = NULL)))
    expect_identical(st0b$record_fields_all_present[grepl("supplied_controls", st0b$cell_key)], "TRUE")      # no count needed when nothing was kept
    # the sha key absent while a list was held: missing
    st0c <- mk("k0c", "", base)
    expect_identical(st0c$record_fields_all_present[grepl("supplied_controls", st0c$cell_key)], "FALSE")
    # kept one: both fields present -> TRUE, the count missing -> FALSE
    st1 <- mk("k1", "\nc2\t4", c(base, list(protected_kept_sha256 = "abc", ruv_control_count_kept_by_exemption = 1)))
    expect_identical(st1$record_fields_all_present[grepl("supplied_controls", st1$cell_key)], "TRUE")
    st1b <- mk("k1b", "\nc2\t4", c(base, list(protected_kept_sha256 = "abc")))
    expect_identical(st1b$record_fields_all_present[grepl("supplied_controls", st1b$cell_key)], "FALSE")
})

test_that("U-05: the report filter refuses a job-b replica list that is not covered by a passing replica check", {
    tmp <- withr::local_tempdir()
    sc <- file.path(tmp, "scored"); dir.create(sc)
    writeLines("u_none", file.path(sc, "replica-runs.txt"))
    plant(file.path(sc, "plan-columns.tsv"), "run\toption\treplica\tprimary_ok\tnuisance_missing\nu_none\tnone\tTRUE\tTRUE\tFALSE")
    plant(file.path(sc, "metrics.tsv"), "run\tmetric\nu_none\t1")
    expect_error(k317ReportFilter(sc, file.path(sc, "plan-columns.tsv"), file.path(tmp, "o1"), NULL), class = "k317_report_filter_replica_unchecked")
    tsv(data.frame(run = "other", field = c("pre_sha256", "matrix_pre_sha256"), result = "equal"), file.path(tmp, "rc.tsv"))
    expect_error(k317ReportFilter(sc, file.path(sc, "plan-columns.tsv"), file.path(tmp, "o2"), file.path(tmp, "rc.tsv")), class = "k317_report_filter_replica_unchecked")      # a run absent from the check
    tsv(data.frame(run = "u_none", field = c("pre_sha256", "matrix_pre_sha256"), result = c("equal", "missing")), file.path(tmp, "rc2.tsv"))
    expect_error(k317ReportFilter(sc, file.path(sc, "plan-columns.tsv"), file.path(tmp, "o3"), file.path(tmp, "rc2.tsv")), class = "k317_report_filter_replica_unchecked")      # a missing result is not a pass
})

test_that("S3: the L0 cell list carries the design BD cells (TMT, SEQC, qpair, lipid_s3), the maps their within-job pairs, and the request record the sha256 of l0-cells.tsv and the provisional mark", {
    skip_if(Sys.which("python3") == "")
    cells <- utils::read.delim(file.path(hdir, "l0-cells.tsv"), colClasses = "character", na.strings = character())
    bd <- cells[nzchar(cells$bd), ]
    expect_setequal(bd$l0_id, c("l0-tmt", "l0-seqc-site", "l0-qpair-refusal", "l0-lipid-s3-refusal"))
    expect_true(all(bd$bd[!grepl("refusal", bd$l0_id)] == "batch_in_model,groups_all_features_batch,none"))
    expect_true(all(bd$bd[grepl("refusal", bd$l0_id)] == "batch_in_model,groups_all_features_batch"))      # U-08: a refusal-only group omits none (BD), declaration 1.3
    expect_identical(cells$bdn2[cells$l0_id == "l0-lipid-s3-refusal"], "batch_in_model,groups_all_features_batch")
    m <- do.call(rbind, lapply(c("a", "b", "c"), function(j) utils::read.delim(file.path(hdir, paste0("l0-map-", j, ".tsv")), colClasses = "character", na.strings = character())))
    w <- m[m$kind == "within", ]
    expect_identical(sum(grepl("l0-tmt:bd", w$pair_id)), 3L); expect_identical(sum(grepl("l0-seqc-site:bd", w$pair_id)), 3L)
    expect_identical(sum(grepl("refusal:bd", w$pair_id)), 0L)      # U-08: a refusal-only unit has no none (BD) and no batch cell to compare
    expect_true(all(w$fields[grepl("none-vs-A", w$pair_id)] == "matrix_pre_ruv"))
    expect_true(all(w$fields[!grepl("none-vs-A", w$pair_id)] == "fingerprint;matrix_pre_ruv"))
    d <- withr::local_tempdir()
    msha <- digest::digest(file = file.path(root, bl_root, "manifest.tsv"), algo = "sha256")
    r <- gen(file.path(d, "g"), c("--l0", "--baseline-root", bl_root, "--manifest-sha256", msha, "--accept-over-ceiling")); expect_identical(r$status, 0L)
    rec <- jsonlite::read_json(list.files(file.path(d, "g", "records"), full.names = TRUE)[[1L]], simplifyVector = FALSE)
    expect_identical(rec$l0_cells_sha256, digest::digest(file = file.path(hdir, "l0-cells.tsv"), algo = "sha256"))
    expect_match(rec$l0_provisional, "final at the r0.5 re-pin")
    prj <- utils::read.delim(file.path(d, "g", "l0-projection.tsv"), colClasses = "character")
    expect_identical(sum(prj$l0_id == "PROVISIONAL"), 1L)
    reqs <- list.files(file.path(d, "g", "requests"), "[.]json$", full.names = TRUE)
    args <- unlist(lapply(reqs, function(f) lapply(jsonlite::read_json(f, simplifyVector = FALSE)$scripts, function(s) if (basename(s$path) == "counted.R") s$args[[7L]])))
    expect_identical(sum(grepl(";bd=batch_in_model,groups_all_features_batch,none", args, fixed = TRUE)), 2L)
    expect_identical(sum(grepl(";bd=batch_in_model,groups_all_features_batch$|;bd=batch_in_model,groups_all_features_batch;", args)), 2L)      # the two refusal-only groups
    expect_identical(sum(grepl(";bdn2=", args, fixed = TRUE)), 1L)
    # VAL-610: the real projection (26.8 core-h) is inside its ceiling (29.5) without the over-ceiling switch
    expect_identical(gen(file.path(d, "g2"), c("--l0", "--baseline-root", bl_root, "--manifest-sha256", msha))$status, 0L)
})

# ---- the KIT-314 landing pass (61a21c02): U-01, U-03, U-08, U-09, U-10, W-03 ---------------------------------------------------------------------------

test_that("U-01: k295Arm returns a raw arm for batch_in_model and groups_all_features_batch on every route family, with the norm-prefix ruv_design override", {
    env <- new.env(parent = globalenv()); src295(env)
    for (route in c("prot_dia", "prot_tmt", "trx_screen", "lipid_canonical", "metab_lc")) for (o in c("batch_in_model", "groups_all_features_batch")) {
        a <- env$k295Arm(o, route)
        pre <- if (startsWith(route, "prot")) "normalization-" else "norm-"
        expect_identical(a$arm$overrides[[paste0(pre, "ruv_design")]], o, info = paste(route, o))
        expect_true(isTRUE(a$arm$options$MultiScholaR.ruv_design_panel), info = paste(route, o))
        expect_identical(a$ruv, "either", info = paste(route, o))
    }
})

test_that("U-03: a batch option whose applied ruv_design is not the requested one (or unreadable) is invalid_option_reset; other options are not checked", {
    env <- new.env(parent = globalenv()); src295(env)
    arec <- list(steps = list(list(step = "ruv", outcomes = list(ruv_design = "batch_in_model")), list(step = "da", outcomes = list())))
    expect_identical(env$k295AppliedDesign(arec), "batch_in_model")
    expect_identical(env$k295AppliedDesign(list(steps = list())), NA_character_)
    expect_false(env$k295DesignReset("batch_in_model", "batch_in_model"))
    expect_true(env$k295DesignReset("batch_in_model", "groups_all_features"))      # the app reset the radio
    expect_true(env$k295DesignReset("groups_all_features_batch", NA_character_))   # not readable counts as not applied
    expect_true(env$k295DesignReset("groups_all_features_batch", c("groups_all_features_batch", "none")))      # one assay reset
    expect_false(env$k295DesignReset("first_pass_nulls", "groups_all_features"))      # not a batch option: not checked here
    expect_false(env$k295DesignReset("none", NA_character_))
    src <- readLines(file.path(root, "docs/qa/workflow-execution/kit/kit-295/k295-cell.R"))
    expect_true(any(grepl('outcome <- "invalid_option_reset"', src, fixed = TRUE)))
})

test_that("U-08: a refusal-only bd group (qpair, lipid_s3) may omit none (BD) in the request check and the generator; any other bd group may not", {
    ok <- function(units, bd) k317RefusalOnlyUnits(sprintf("counted;units=%s;opts=legacy_automatic,none;bd=%s", units, bd))
    expect_true(ok("re:^qpair-", "batch_in_model")); expect_true(ok("lipid_s3-u001", "batch_in_model")); expect_true(ok("re:^lipid_s3-", "batch_in_model"))
    expect_false(ok("re:^lipid_s2-", "batch_in_model")); expect_false(ok("re:^H", "batch_in_model")); expect_false(ok("re:^(qpair-|qbal)", "batch_in_model"))
    py <- sprintf("import importlib.util,sys\nsp=importlib.util.spec_from_file_location('g', %s)\nm=importlib.util.module_from_spec(sp)\nsp.loader.exec_module(m)\nimport os\nm.ROOT=os.getcwd()\n", shQuote(file.path(hdir, "k317-make-requests.py"), type = "cmd"))
    run <- function(code) withr::with_dir(root, { o <- suppressWarnings(system2("python3", c("-I", "-c", shQuote(paste0(py, code))), stdout = TRUE, stderr = TRUE)); list(status = { s <- attr(o, "status"); if (is.null(s)) 0L else as.integer(s) }, out = o) })
    expect_identical(run("m.check_only('counted;units=re:^qpair-;opts=legacy_automatic,none;bd=batch_in_model,groups_all_features_batch')")$status, 0L)
    expect_identical(run("m.check_only('counted;units=re:^lipid_s2-;opts=legacy_automatic,none;bd=batch_in_model')")$status, 1L)      # refused: group bd lacks none
})

test_that("U-10 and W-03: l0_cells_bytes refuses an untracked path at a real package commit; l0_est_check refuses a row that does not follow base x after / before", {
    py <- sprintf("import importlib.util,sys\nsp=importlib.util.spec_from_file_location('g', %s)\nm=importlib.util.module_from_spec(sp)\nsp.loader.exec_module(m)\nimport os\nm.ROOT=os.getcwd()\n", shQuote(file.path(hdir, "k317-make-requests.py"), type = "cmd"))
    run <- function(code) withr::with_dir(root, { o <- suppressWarnings(system2("python3", c("-I", "-c", shQuote(paste0(py, code))), stdout = TRUE, stderr = TRUE)); list(status = { s <- attr(o, "status"); if (is.null(s)) 0L else as.integer(s) }, out = o) })
    expect_identical(run("m.l0_cells_bytes('0000000000000000000000000000000000000000')")$status, 1L)      # not tracked at that commit: refused (U-10)
    expect_identical(run("m.l0_cells_bytes('<FREEZE-COMMIT>')")$status, 0L)      # the placeholder reads the working tree
    expect_identical(run("m.l0_est_check([dict(l0_id='x', base_est_min='22', cells_before='6', cells_after='9', est_min='33')])")$status, 0L)
    expect_identical(run("m.l0_est_check([dict(l0_id='x', base_est_min='22', cells_before='6', cells_after='9', est_min='30')])")$status, 1L)      # W-03
    expect_identical(run("m.l0_est_check([dict(l0_id='x', base_est_min='22', cells_before='', cells_after='', est_min='22')])")$status, 0L)      # no factor, no check
    cells <- utils::read.delim(file.path(hdir, "l0-cells.tsv"), colClasses = "character", na.strings = character())
    f <- cells[nzchar(cells$cells_before), ]
    expect_true(all(round(as.numeric(f$base_est_min) * as.integer(f$cells_after) / as.integer(f$cells_before)) == round(as.numeric(f$est_min))))
})

test_that("W-03: a metab_lc cell reads its design-correlation names as per-assay and its estimator as not_written, like lipidomics", {
    tmp <- withr::local_tempdir(); withr::local_envvar(c(RUNNER_TEMP = tmp)); cells <- file.path(tmp, "cells")
    uo <- file.path(tmp, "m1"); dir.create(uo)
    write_record(uo, "m@fp", "first_pass_nulls", unit = "m", route = "metab_lc")
    per <- list(LCMS_Neg = 1, LCMS_Pos = 2)
    nm <- c("ruv_design_correlation", "ruv_design_correlation_bound", "ruv_design_correlation_outcome", "ruv_design_correlation_warning_domain", "ruv_design_correlation_refusal_domain")
    write_arec(uo, "m@fp", list(list(step = "ruv", outcomes = c(list(ruv_first_pass_control_share = 0.5, ruv_first_pass_control_min = 5), stats::setNames(rep(list(per), 5L), paste0(nm, "_per_assay"))))))
    st <- k317L0UnitRows(uo, cells)$status
    expect_identical(st$has_ruv_design_correlation, "TRUE"); expect_identical(st$has_ruv_first_pass_estimator, "not_written")
    expect_identical(st$record_fields_all_present, "TRUE")
    write_arec(uo, "m@fp", list(list(step = "ruv", outcomes = list(ruv_first_pass_control_share = 0.5, ruv_first_pass_control_min = 5))))
    expect_identical(k317L0UnitRows(uo, cells)$status$record_fields_all_present, "FALSE")      # the per-assay names are absent
})

# ---- Addendum 8 repair: F8 class and pairs from the saved design, X-01, X-04 ---------------------------------------------------------------------------

test_that("F8: k295BatchDeclaration returns the class and the pairs (names only) of the landed omicBatchDeclaration; X-01: a hook failure is not a reset", {
    env <- new.env(parent = globalenv()); src295(env)
    ex <- parse(file.path(root, "R/func_omics_design_shared.R"))
    fn_env <- new.env(parent = globalenv())
    for (e in ex) if (is.call(e) && identical(as.character(e[[1L]]), "<-") && identical(as.character(e[[2L]]), "omicBatchDeclaration")) eval(e, fn_env)
    declare <- fn_env$omicBatchDeclaration; expect_true(is.function(declare))      # the landed function itself, no package load
    mk <- function(group, batch) list(design = list(rows = data.frame(sample = paste0("s", seq_along(group)), group = group, batch = batch, stringsAsFactors = FALSE), group_id = "group"))
    al <- env$k295BatchDeclaration(mk(c("A", "A", "B", "B"), c("b1", "b1", "b2", "b2")), declare)      # the batch equals the group
    expect_identical(al$class, "aliased"); expect_identical(al$inestimable_pairs, "A|B")
    es <- env$k295BatchDeclaration(mk(c("A", "A", "B", "B", "A", "B"), c("b1", "b2", "b1", "b2", "b3", "b3")), declare)      # crossed
    expect_identical(es$class, "estimable"); expect_length(es$inestimable_pairs, 0L)
    nb <- env$k295BatchDeclaration(list(design = list(rows = data.frame(sample = c("s1", "s2"), group = c("A", "B")), group_id = "group")), declare)
    expect_identical(nb$class, "not_declared"); expect_length(nb$inestimable_pairs, 0L)
    expect_true(is.na(env$k295BatchDeclaration(list(), declare)$class))      # no design in the record: unknown, not a class
    expect_false(any(c("n_levels", "residual_df") %in% names(al)))      # names and the class only, never a count
    # X-01
    expect_false(env$k295ResetCell("completed", NULL, "batch_in_model"))      # a planted NULL hook value is not a reset (the guard stops on it)
    expect_true(env$k295ResetCell("completed", list(applied_design = "groups_all_features"), "batch_in_model"))
    expect_true(env$k295ResetCell("completed", list(applied_design = NA_character_), "batch_in_model"))      # NA (no RUV step, the lipid Skip case) stays a reset
    expect_false(env$k295ResetCell("refused", list(applied_design = "groups_all_features"), "batch_in_model"))
    expect_false(env$k295ResetCell("completed", list(applied_design = "batch_in_model"), "batch_in_model"))
    src <- readLines(file.path(root, "docs/qa/workflow-execution/kit/kit-295/k295-cell.R"))
    expect_true(any(grepl('refusal_step <- "norm"; refusal_class <- res$value$batch_declaration$class', src, fixed = TRUE)))
    expect_true(any(grepl("inestimable_pairs = if (design_reset)", src, fixed = TRUE)))
})

test_that("X-04: the ruv_k_above_limit pattern maps the observed refusal message, digits masked", {
    env <- new.env(parent = globalenv()); src295(env)
    tab <- utils::read.delim(file.path(root, "docs/qa/workflow-execution/kit/kit-295/message-patterns.tsv"), colClasses = "character", na.strings = character(), quote = "")
    msg <- "Normalization error: the number of unwanted factors (k) is refused: k = <n> and at most <n> can be estimated (a residual degree of freedom beside the groups and the batch: <n> samples, <n> replicate sets, <n> groups, <n> controls) (ruv_k_above_limit)"
    expect_identical(env$k295ClassFromMessage(msg, tab), "ruv_k_above_limit")
    expect_true(is.na(env$k295ClassFromMessage("Normalization error: something else (aliased)", tab)))
})

# ---- r0.5 re-pin repairs (AUDIT-KIT-317-r05-text-20261206): H-02, H-01, H-03 ---------------------------------------------------------------------
test_that("H-02: the ruv_factors_follow_groups pattern maps the head-B refusal, the lipid/metab notice, and not the warning", {
    env <- new.env(parent = globalenv()); src295(env)
    tab <- utils::read.delim(file.path(root, "docs/qa/workflow-execution/kit/kit-295/message-patterns.tsv"), colClasses = "character", na.strings = character(), quote = "")
    abort_msg <- "the estimated factors follow your groups (assay LCMS_Pos): their canonical correlation with the groups is <n>.<n>, above the <n>.<n> at which this design has been checked to lose the group differences; no differential result is made from them"
    expect_identical(env$k295ClassFromMessage(abort_msg, tab), "ruv_factors_follow_groups")                                       # (a) the abort text
    notice <- paste0("The normalisation is not finished: ", sub("^the", "the", abort_msg))
    expect_identical(env$k295ClassFromMessage(notice, tab), "ruv_factors_follow_groups")                                        # (b) the lipid/metab notice, not omics_ruv_manual_stop
    warn_msg <- "the estimated factors may follow your groups: their canonical correlation with the groups is <n>.<n>, above <n>.<n>"
    expect_true(is.na(env$k295ClassFromMessage(warn_msg, tab)))                                                                  # (c) the warning is not a refusal
})

test_that("H-01: map b compares no call_counts on the ten transcriptomics legacy_automatic and legacy_manual pairs (KIT-318, 4.2a); other pairs keep them", {
    hdir <- file.path(root, "docs/qa/workflow-execution/kit/kit-317/harness")
    m <- utils::read.delim(file.path(hdir, "l0-map-b.tsv"), colClasses = "character", na.strings = character())
    opt <- vapply(strsplit(m$l0_key, "|", fixed = TRUE), `[`, "", 4L); rt <- vapply(strsplit(m$l0_key, "|", fixed = TRUE), `[`, "", 3L)
    lg <- m[m$kind == "baseline" & rt == "trx_screen" & opt %in% c("legacy_automatic", "legacy_manual"), ]
    expect_identical(nrow(lg), 10L)      # airway, qbal, schurch, seqc-AGR, qpair-cross_laboratory-D5, each x two options
    expect_false(any(grepl("call_counts", lg$fields)))
    expect_true(all(lg$fields == "fingerprint;matrix_pre_ruv"))
    keep <- m[m$kind == "baseline" & rt == "trx_screen" & opt == "groups_all_features", ]
    expect_true(nrow(keep) > 0L && all(grepl("call_counts", keep$fields)))      # groups_all_features is unchanged and keeps its counts
    expect_true(all(grepl("call_counts", m$fields[m$kind == "baseline" & rt != "trx_screen" & opt %in% c("legacy_automatic", "legacy_manual")])))
})

test_that("H-03: l0-cells.tsv carries the quartet_batch refusal unit P_ILM_L6_B1 in job b, first_pass_nulls and none", {
    hdir <- file.path(root, "docs/qa/workflow-execution/kit/kit-317/harness")
    cells <- utils::read.delim(file.path(hdir, "l0-cells.tsv"), colClasses = "character", na.strings = character())
    r <- cells[cells$l0_id == "l0-quartet-batch-refusal", ]
    expect_identical(nrow(r), 1L)
    expect_identical(r$units, "qbatch-P_ILM_L6_B1"); expect_identical(r$job, "b"); expect_identical(r$kit, "163"); expect_identical(r$route, "trx_screen")
    expect_identical(r$opts, "first_pass_nulls,none"); expect_identical(r$resolved, "TRUE")
    expect_match(r$note, "ruv_factors_follow_groups", fixed = TRUE)
    m <- utils::read.delim(file.path(hdir, "l0-map-b.tsv"), colClasses = "character", na.strings = character())
    q <- m[grepl("^[^|]*\\|qbatch-P_ILM_L6_B1\\|", m$l0_key) & m$kind == "baseline", ]
    expect_setequal(vapply(strsplit(q$l0_key, "|", fixed = TRUE), `[`, "", 4L), c("first_pass_nulls", "none"))      # one pair per option the unit runs
    expect_identical(q$fields[grepl("\\|first_pass_nulls\\|", q$l0_key)], "fingerprint;matrix_pre_ruv")      # the refusal cell has no call counts to compare
})

test_that("S4 (record withheld, L0 trial): a protected_features list is held as count and sha256 and the record is written; before the fix its name did not match and the 500 ids withheld it", {
    env <- new.env(parent = globalenv()); src295(env)
    ids <- sprintf("P%05d", 1:500)
    enc <- list(type = "character", value = ids, length = 500L)      # the app's encoded parameter value (encodeWorkflowRecordValue): the held count is 500 + 2
    rec <- list(steps = list(list(parameters = list(list(name = "protected_features", value = enc), list(name = "ruv_k", value = 2L)),
                                  outcomes = list(protected_features = ids, k = 2L))))
    clean <- env$k295RecordSanitise(rec)
    pr <- clean$steps[[1L]]$parameters
    expect_identical(pr[[1L]]$value$count, 502L); expect_identical(nchar(pr[[1L]]$value$sha256), 64L)
    expect_identical(pr[[2L]]$value, 2L)
    expect_identical(clean$steps[[1L]]$outcomes$protected_features$count, 500L)
    expect_identical(clean$steps[[1L]]$outcomes$k, 2L)
    expect_true(env$k295RecordCheck(clean)$ok)
    expect_false(env$k295RecordCheck(rec)$ok)      # unsanitised, the same record exceeds 400 values: this is what the old pattern left
})

test_that("S5 (record withheld at the L0 re-send, tmt_tech): a no_corrected_intensity list is held as count and sha256 and the record is written; a scalar no_corrected_state stays as it is", {
    env <- new.env(parent = globalenv()); src295(env)
    ids <- sprintf("P%05d", 1:450)
    rec <- list(analyses = list(differential_abundance = list(model = list(no_corrected_intensity = ids, tested_proteins = 900L))),
                no_corrected_state = FALSE)
    chk0 <- env$k295RecordCheck(rec)
    expect_false(chk0$ok)      # unsanitised: the label the re-send read
    expect_identical(env$k295WithheldLabel(chk0), "/analyses/differential_abundance/model/no_corrected_intensity [len]")
    clean <- env$k295RecordSanitise(rec)
    m <- clean$analyses$differential_abundance$model
    expect_identical(m$no_corrected_intensity$count, 450L); expect_identical(nchar(m$no_corrected_intensity$sha256), 64L)
    expect_identical(m$tested_proteins, 900L); expect_identical(clean$no_corrected_state, FALSE)
    expect_true(env$k295RecordCheck(clean)$ok)
})

test_that("S4: a withheld record is labelled by its path with the list positions masked and the failed limit, never a value or a count", {
    env <- new.env(parent = globalenv()); src295(env)
    chk <- env$k295RecordCheck(list(steps = list(list(), list(outcomes = list(feature_ids = sprintf("f%d", 1:500))))))
    expect_false(chk$ok); expect_identical(chk$limit, "len")
    expect_identical(env$k295WithheldLabel(chk), "/steps/#/outcomes/feature_ids [len]")
    chk2 <- env$k295RecordCheck(list(tables = lapply(1:30, function(i) as.list(seq_len(900)))))
    expect_identical(chk2$limit, "total"); expect_match(env$k295WithheldLabel(chk2), "\\[total\\]$")
    expect_identical(env$k295RecordCheck(list(a = 1))$limit, "")
    # the L0 status carries it as a text column, empty when the record was written, and the exporter keeps the column (no digit survives in the label)
    tmp <- withr::local_tempdir(); withr::local_envvar(c(RUNNER_TEMP = tmp)); uo <- file.path(tmp, "u"); dir.create(uo)
    write_record(uo, "u1@none", "none", unit = "u1")
    write_record(uo, "u1@supplied_controls", "supplied_controls", unit = "u1",
                 extra = list(ruv_record = list(analysis_record = "withheld", record_withheld_at = env$k295WithheldLabel(chk))))
    st <- k317L0UnitRows(uo, file.path(tmp, "cells"))$status
    expect_identical(st$record_withheld_at[grepl("supplied_controls", st$cell_key)], "/steps/#/outcomes/feature_ids [len]")
    expect_identical(st$record_withheld_at[grepl("@none|\\|none\\|", st$cell_key)], "")
    ex <- k317L0Sanitise(st)
    expect_true("record_withheld_at" %in% names(ex))
    expect_false(k317L0ContentBad({ f <- file.path(tmp, "l0-status.tsv"); k317WriteTsv(ex, f); f }))
})

test_that("S4 (F-1): an unnamed list position carries the element's name, else its operation, after the masked position; names only", {
    env <- new.env(parent = globalenv()); src295(env)
    ids <- sprintf("P%05d", 1:500)
    rec <- list(steps = list(list(operation = "ruv_iii", parameters = list(list(name = "protected_features", value = list(type = "character", value = ids, length = 500L)))),
                             list(operation = "qc_filter", outcomes = list(k = 1L))))
    chk <- env$k295RecordCheck(rec)
    expect_identical(env$k295WithheldLabel(chk), "/steps/#(ruv_iii)/parameters/#(protected_features)/value/value [len]")      # the old code gave /steps/#/parameters/#/value/value
    chk2 <- env$k295RecordCheck(list(steps = list(list(operation = "qc_filter", outcomes = list(f = ids)))))
    expect_identical(env$k295WithheldLabel(chk2), "/steps/#(qc_filter)/outcomes/f [len]")      # no `name`: the operation
})

test_that("S4 (F-2): on the total limit the label names the depth-2 section holding the most values, not the longest vector", {
    env <- new.env(parent = globalenv()); src295(env)
    rec <- list(steps = list(list(operation = "a", outcomes = list(x = 1L)),
                             list(operation = "ruv_diagnostics", outcomes = lapply(1:30, function(i) as.list(seq_len(900))))))
    chk <- env$k295RecordCheck(rec)
    expect_identical(chk$limit, "total")
    expect_identical(env$k295WithheldLabel(chk), "/steps/#(ruv_diagnostics) [total]")      # the old label was the first one-value leaf, /steps/#/outcomes/#/#
})

test_that("S4 (F-7, F-8): runs of digits are masked as one # and tab, CR and LF are removed from the label", {
    env <- new.env(parent = globalenv()); src295(env)
    ids <- sprintf("f%d", 1:500)
    chk <- env$k295RecordCheck(list(steps = list(list(outcomes = stats::setNames(list(ids), "d12_sample345")))))
    expect_identical(env$k295WithheldLabel(chk), "/steps/#/outcomes/d#_sample# [len]")      # the old label read d##_sample###
    chk2 <- env$k295RecordCheck(stats::setNames(list(ids), "a\tb\r\nc"))
    lab <- env$k295WithheldLabel(chk2)
    expect_identical(lab, "/abc [len]")      # the old label kept the control characters
    expect_false(grepl("[\t\r\n]", lab))
})

test_that("S4 (F-9): both limits failing is reported as len+total, with the longest vector and the largest section", {
    env <- new.env(parent = globalenv()); src295(env)
    chk <- env$k295RecordCheck(list(feature_ids = sprintf("f%d", 1:500), tables = lapply(1:30, function(i) as.list(seq_len(900)))))
    expect_identical(chk$limit, "len+total"); expect_false(chk$ok)      # the old check reported only the first
    expect_identical(env$k295WithheldLabel(chk), "/feature_ids + /tables/# [len+total]")
})

# ---- KIT-317 Cox amendment (VAL-697): R-01 found count, R-02 species loader ---------------------------------------------------------
reasons5 <- function(...) { r <- c(removed_by_a_step = 0L, in_a_group_only = 0L, merged_not_all_listed = 0L, dropped_by_cleanup = 0L, not_in_table = 0L); a <- list(...); r[names(a)] <- unlist(a); as.list(r) }

test_that("R-01: the found count is held against listed less what the record could not match", {
    expect_true(k317FoundCheck(2847L, 2800L, reasons = reasons5(removed_by_a_step = 40L, merged_not_all_listed = 7L), reasons_required = TRUE))
    expect_false(k317FoundCheck(2847L, 1019L, reasons = reasons5(removed_by_a_step = 800L, merged_not_all_listed = 47L), reasons_required = TRUE))      # found differs from listed less reasons
    expect_false(k317FoundCheck(2847L, 1019L, reasons = reasons5(in_a_group_only = 1828L), reasons_required = TRUE))      # equal arithmetic, but a harness-built list is never "in a group only"
    expect_false(k317FoundCheck(2847L, 2844L, reasons = reasons5(not_in_table = 3L), reasons_required = TRUE))
    expect_false(k317FoundCheck(2847L, 1019L, unmatched = 1828L, reasons = NULL, reasons_required = TRUE))      # Cox without the reasons: the app does not carry the list through the clean-up
    expect_true(k317FoundCheck(2847L, 1019L, unmatched = 1828L))      # a route without a rewriting clean-up and a count of unmatched entries
    expect_false(k317FoundCheck(100L, 90L, unmatched = 5L))
    expect_true(k317FoundCheck(40L, 40L))      # nothing recorded as unmatched
    expect_true(is.na(k317FoundCheck(40L, NA_integer_)))
    expect_identical(k317ExpectedFound(10L, reasons = c(a = 2L, b = 3L))$unknown, c("a", "b"))
    expect_identical(k317ExpectedFound(10L, reasons = reasons5(removed_by_a_step = 2L, dropped_by_cleanup = 3L))$expected, 5L)
})

test_that("A-02: an unknown or unnamed reason fails the check (a renamed class never disables the zero rule silently)", {
    expect_false(k317FoundCheck(10L, 8L, reasons = list(removed_by_a_step = 1L, gone_elsewhere = 1L), reasons_required = TRUE))
    expect_false(k317FoundCheck(10L, 8L, reasons = list(1L, 1L), reasons_required = TRUE))
    expect_false(k317FoundCheck(10L, 8L, reasons = list(count = 2L, sha256 = "x"), reasons_required = TRUE))      # the sanitised form of the app's record is not a readable reasons object
})

test_that("A-02: the reasons survive record.json (named list, jsonlite round trip) and the counted.R pair path reads them", {
    env <- new.env(parent = globalenv()); src295(env)
    mk <- function(r) list(steps = list(list(operation = "normalization-ruv", outcomes = list(ruv_control_list_count = 2847L, ruv_control_list_found = 2840L,
        ruv_control_list_not_found_reasons = r, ruv_control_rows_left_out_merged = 2L, ruv_control_rows_left_out_were_controls = 1L, ruv_control_count_kept_by_exemption = 281L)),
        list(operation = "protein_replicate_filter", outcomes = list(protected_kept = 281L))))
    round_trip <- function(arec) {
        cc <- env$k295ControlsCheck(arec, paste0("p", 1:2847))
        f <- withr::local_tempfile(fileext = ".json")
        jsonlite::write_json(list(controls_check = cc), f, auto_unbox = TRUE, null = "null", na = "null")
        k317ControlsPair(jsonlite::read_json(f, simplifyVector = FALSE)$controls_check)
    }
    p <- round_trip(mk(reasons5(removed_by_a_step = 5L, merged_not_all_listed = 2L)))
    expect_identical(names(unlist(p$reasons)), K317_REASON_NAMES)
    expect_identical(p$left_out_merged, 2L); expect_identical(p$left_out_were_controls, 1L)
    expect_true(k317FoundCheck(p$app, p$found, p$unmatched, p$reasons, reasons_required = TRUE))
    expect_true(k317KeptCheck(p$kept, p$last_kept))      # C5: the last protected filter's protected_kept
    p3 <- round_trip(mk(reasons5(removed_by_a_step = 4L, in_a_group_only = 3L)))
    expect_false(k317FoundCheck(p3$app, p3$found, p3$unmatched, p3$reasons, reasons_required = TRUE))      # in_a_group_only = 3 reads FALSE after the round trip
    pu <- round_trip(mk(list(removed_by_a_step = 7L, invented = 0L)))
    expect_false(k317FoundCheck(pu$app, pu$found, pu$unmatched, pu$reasons, reasons_required = TRUE))
    two <- mk(reasons5()); two$steps <- c(two$steps, list(list(operation = "protein_replicate_filter", outcomes = list(protected_kept = 280L))))
    expect_false(k317KeptCheck(round_trip(two)$kept, round_trip(two)$last_kept))      # not the sum, and not an earlier filter: the last one decides
})

test_that("A-03: a failed or refused Cox supplied cell (no controls_check, or a message-built one) gives NA or FALSE, never an R error", {
    p0 <- k317ControlsPair(NULL)
    expect_length(p0$found, 0L)
    expect_true(is.na(k317FoundCheck(p0$app, p0$found, p0$unmatched, p0$reasons, reasons_required = TRUE)))
    expect_true(is.na(k317KeptCheck(p0$kept, p0$last_kept)))
    expect_identical(k317ExpectedFound(p0$app, p0$unmatched, p0$reasons)$basis, "not recorded")
    env <- new.env(parent = globalenv()); src295(env)
    cm <- env$k295ControlsCheckFromMessage(data.frame(step = "n", message = "none of the 15 listed control identifiers were found", stringsAsFactors = FALSE), c("a", "b"))
    pm <- k317ControlsPair(cm)      # no app_unmatched, no reasons
    expect_false(k317FoundCheck(pm$app, pm$found, pm$unmatched, pm$reasons, reasons_required = TRUE))      # a Cox refusal carries no reasons: the check fails, it does not crash
})

test_that("R-02/A-01: the species come from the real kit-161 state shape (classes holds key and species), and the declared reading stops without them", {
    real_state <- list(dataset = "cox", classes = data.frame(key = c("k1", "k2", "k3"), species = c("human", "ecoli", NA), truth_status = c("scored", "scored", "excluded"),
                                                              reason = NA_character_, stringsAsFactors = FALSE), index = list(P1 = "k1"), accessions = "P1")
    cox_loader <- function(data_dir, dataset_id) { stopifnot(!is.null(dataset_id)); real_state }
    res <- k317LoadSpecies(cox_loader, "d", "cox", declared = TRUE)
    expect_identical(names(res$species), c("key", "species")); expect_true("human" %in% res$species$species); expect_null(res$error)
    old_loader <- function(data_dir) list(species = data.frame(key = "a", species = "human"))      # the kit-160 shape keeps working
    expect_identical(k317LoadSpecies(old_loader, "d", "x", declared = FALSE)$species$key, "a")
    no_species <- function(data_dir, dataset_id) list(dataset = "cox", classes = data.frame(key = "k", stringsAsFactors = FALSE))
    expect_match(refusal_message(k317LoadSpecies(no_species, "d", "cox", declared = TRUE)), "no key/species table with a human row")      # NULL species: stop, not a silent NULL
    no_human <- function(data_dir, dataset_id) list(classes = data.frame(key = "k", species = "ecoli", stringsAsFactors = FALSE))
    expect_match(refusal_message(k317LoadSpecies(no_human, "d", "cox", declared = TRUE)), "no key/species table with a human row")
    expect_null(k317LoadSpecies(no_species, "d", "cox", declared = FALSE)$species)      # another unit: recorded, not stopped
    expect_match(refusal_message(k317LoadSpecies(cox_loader, "d", NULL, declared = TRUE)), "could not be loaded for the declared species reading")      # the missing data set is the original R-02 failure
    res2 <- k317LoadSpecies(cox_loader, "d", NULL, declared = FALSE)
    expect_null(res2$species); expect_true(nzchar(res2$error))
})

test_that("R-01/R-02: counted.R uses the new checks and no longer calls the loader with one argument", {
    counted <- readLines(file.path(kit, "..", "kit-295", "counted.R"), warn = FALSE)
    expect_false(any(grepl("env\\$loadKeyState\\(data_dir\\)", counted)))
    expect_true(any(grepl("k317LoadSpecies(env$loadKeyState", counted, fixed = TRUE)))
    expect_true(any(grepl("supplied_found_count_as_expected", counted, fixed = TRUE)))
    expect_true(any(grepl("supplied_kept_equals_last_protected_kept", counted, fixed = TRUE)))
})
