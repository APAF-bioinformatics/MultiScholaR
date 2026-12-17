# KIT-167: range-read members of a remote zip (helpers in helper-range.R).

test_that("T-RANGE-1: a member is read by range requests and matches the member's own hash", {
    wanted <- charToRaw(paste(rep("proteinGroups line", 40), collapse = "\n"))
    filler <- as.raw(rep(c(1:250), length.out = 3e6))      # 3 MB that must not be read
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"),
                  list("txt/allPeptides.txt" = filler, "txt/proteinGroups.txt" = wanted,
                       "txt/summary.txt" = charToRaw("s")))
    f <- fileFetch(zp)
    reads <- 0; read_bytes <- 0
    counted <- list(size = f$size, get = function(url, from, to) {
        reads <<- reads + 1; read_bytes <<- read_bytes + (to - from + 1); f$get(url, from, to) })
    res <- valRangeMembers("https://x.org/a.zip", "txt/proteinGroups.txt", withr::local_tempfile(),
                           withr::local_tempdir(), counted)
    expect_identical(res$zip_bytes, file.size(zp))
    expect_identical(digest::digest(res$paths, algo = "sha256", file = TRUE),
                     digest::digest(wanted, algo = "sha256", serialize = FALSE))
    expect_equal(res$entries$uncompressed_bytes, length(wanted))
    expect_lt(read_bytes, 1e5)                              # not the 3 MB entry
    expect_identical(res$entries$crc32, valHex32(crc_of(wanted)))
})

test_that("T-RANGE-2: a member absent from the central directory is refused", {
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"), list("a.txt" = charToRaw("x")))
    expect_error(valRangeMembers("https://x.org/a.zip", "b.txt", withr::local_tempfile(),
                                 withr::local_tempdir(), fileFetch(zp)), "b.txt", class = "val_error")
})

test_that("T-RANGE-3: the record phase records the member hash and the zip size, default stays whole-file", {
    wanted <- charToRaw("A\tB\n1\t2\n")
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"), list("txt/pg.txt" = wanted))
    draft <- data.frame(dataset = "d", role = "dda_x", url = "https://x.org/x_MQtxt.zip",
                        members = "txt/pg.txt", licence = "CC0", kind = "data",
                        redistribution = "permitted", citation = "c", source_note = "n", truth = "FALSE",
                        stringsAsFactors = FALSE)
    out <- withr::local_tempdir()
    m <- valRecordInputs(draft, withr::local_tempdir(), out, range_members = TRUE,
                         range_fetch = fileFetch(zp))
    expect_identical(m$sha256, digest::digest(wanted, algo = "sha256", serialize = FALSE))
    expect_identical(as.numeric(m$bytes), as.numeric(file.size(zp)))
    mem <- utils::read.delim(file.path(out, "members-dda_x.tsv"), colClasses = "character")
    expect_identical(mem$sha256, m$sha256)
    expect_identical(mem$zip_bytes, as.character(file.size(zp)))
    # the default fetches the whole file: an unreachable URL with range_members FALSE is not range-read
    expect_error(valRecordInputs(draft, withr::local_tempdir(), withr::local_tempdir(),
                                 download = function(url, destfile) stop("whole-file path"), backoff = 0),
                 "could not be fetched", class = "val_error")
})

test_that("T-RANGE-4: valFetchInputs fetches and verifies a range-recorded row, the zip is not downloaded", {
    wanted <- charToRaw("A\tB\n1\t2\n")
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"),
                  list("txt/big.txt" = as.raw(rep(1:200, length.out = 2e6)), "txt/pg.txt" = wanted))
    out <- recordRange(zp)
    dest <- withr::local_tempdir()
    res <- valFetchInputs(file.path(out, "inputs.tsv"), dest, range_fetch = fileFetch(zp),
                          download = function(url, destfile) stop("whole file requested"))
    expect_identical(res$status, "verified")
    expect_identical(res$member, "txt/pg.txt")
    expect_identical(valSha256(valInputPath("dda_x", "txt/pg.txt")), digest::digest(wanted, algo = "sha256", serialize = FALSE))
    expect_false(any(grepl("\\.zip", list.files(dest, recursive = TRUE))))
})

test_that("T-RANGE-5: a changed zip size, central-directory entry or member is refused", {
    wanted <- charToRaw("A\tB\n1\t2\n")
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"), list("txt/pg.txt" = wanted))
    out <- recordRange(zp)
    other <- makeZip(withr::local_tempfile(fileext = ".zip"),
                     list("txt/x.txt" = charToRaw("first"), "txt/pg.txt" = wanted))   # same member, other offset and size
    expect_error(valFetchInputs(file.path(out, "inputs.tsv"), withr::local_tempdir(),
                                range_fetch = fileFetch(other)), class = "val_input_size_mismatch")
    same_size_other_bytes <- makeZip(withr::local_tempfile(fileext = ".zip"),
                                     list("txt/pg.txt" = charToRaw("A\tB\n1\t3\n")))   # same size, entry and offset, other content
    expect_error(valFetchInputs(file.path(out, "inputs.tsv"), withr::local_tempdir(),
                                range_fetch = fileFetch(same_size_other_bytes)),
                 class = "val_input_size_mismatch")
})

test_that("T-RANGE-6: a range read is retried at most 5 times, each attempt logged; then no result", {
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"), list("a.txt" = charToRaw("x")))
    f <- fileFetch(zp)
    calls <- 0
    flaky <- list(size = f$size, get = function(url, from, to) {
        calls <<- calls + 1; if (calls <= 2) stop("Failure when receiving data from the peer"); f$get(url, from, to) })
    out <- utils::capture.output(res <- valRangeMembers("https://x.org/a.zip", "a.txt", withr::local_tempfile(),
                                                        withr::local_tempdir(), flaky, backoff = 0),
                                 type = "message")
    expect_identical(res$entries$member, "a.txt")
    expect_length(grep("ok=FALSE.*Failure when receiving", out), 2L)
    expect_true(any(grepl("attempt 3 of 5 \\| ok=TRUE", out)))
    always <- list(size = f$size, get = function(url, from, to) { calls <<- calls + 1; stop("down") })
    calls <- 0
    out2 <- utils::capture.output(expect_error(valRangeMembers("https://x.org/a.zip", "a.txt", withr::local_tempfile(),
                                                               withr::local_tempdir(), always, backoff = 0),
                                               class = "val_input_unavailable"), type = "message")
    expect_identical(calls, 5)
})

test_that("T-RANGE-7: the real curl range path reads a member from a local HTTP server, with a retry", {
    wanted <- charToRaw("A\tB\n1\t2\n3\t4\n")
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"),
                  list("txt/big.txt" = as.raw(rep(1:100, length.out = 1e6)), "txt/pg.txt" = wanted))
    url <- serveRange(zp, fail_first = 1L)
    out <- utils::capture.output(res <- valRangeMembers(url, "txt/pg.txt", withr::local_tempfile(),
                                                        withr::local_tempdir(), NULL, backoff = 0),
                                 type = "message")
    expect_identical(res$zip_bytes, file.size(zp))
    expect_identical(digest::digest(res$paths, algo = "sha256", file = TRUE),
                     digest::digest(wanted, algo = "sha256", serialize = FALSE))
    expect_lt(res$bytes_read, 1e5)
    expect_true(any(grepl("ok=FALSE.*HTTP 503", out)))       # the first range was refused once and retried
})

test_that("T-RANGE-8: the range back-off and pause settings reach valRangeMembers; defaults are 5 and 0", {
    seen <- list()
    testthat::local_mocked_bindings(valRangeMembers = function(url, members, sparse_path, exdir, fetch = NULL,
                                                                attempts = 5L, backoff = 5, pause = 0) {
        seen[[length(seen) + 1L]] <<- list(backoff = backoff, pause = pause)
        stop("stop after capture")
    })
    draft <- data.frame(dataset = "d", role = "dda_x", url = "https://x.org/x_MQtxt.zip", members = "txt/pg.txt",
                        licence = "CC0", kind = "data", redistribution = "permitted", citation = "c",
                        source_note = "n", truth = "FALSE", stringsAsFactors = FALSE)
    rec <- function(...) try(valRecordInputs(draft, withr::local_tempdir(), withr::local_tempdir(),
                                             range_members = TRUE, ...), silent = TRUE)
    rec()
    rec(range_backoff = 30, range_pause = 20)
    expect_identical(seen[[1L]], list(backoff = 5, pause = 0))
    expect_identical(seen[[2L]], list(backoff = 30, pause = 20))
})

test_that("T-RANGE-9: PRIDE requests are 12 s apart with 120/240/480 s back-offs; other hosts 3 x 30 s", {
    rm(list = ls(.val_pace), envir = .val_pace)
    now <- 1000
    slept <- numeric()
    clock <- function() as.POSIXct(now, origin = "1970-01-01", tz = "UTC")
    sleep <- function(s) { slept <<- c(slept, s); now <<- now + s }
    calls <- 0
    failing <- function(url, tmp) { calls <<- calls + 1; stop("HTTP 403") }
    pride <- "https://ftp.pride.ebi.ac.uk/pride/data/archive/x/a.fasta"
    # four failed attempts: paced requests, then 120, 240, 480 s back-offs, no fifth attempt
    expect_false(valObtain(pride, withr::local_tempfile(), ".", failing, 3L, 30,
                           clock = clock, sleep = sleep))
    expect_identical(calls, 4)
    expect_identical(slept, c(120, 240, 480))
    # a success right after another request waits out the 12 s gap
    slept <- numeric()
    ok <- function(url, tmp) { file.create(tmp); invisible(tmp) }
    expect_true(valObtain(pride, withr::local_tempfile(), ".", ok, 3L, 30, clock = clock, sleep = sleep))
    expect_true(valObtain(pride, withr::local_tempfile(), ".", ok, 3L, 30, clock = clock, sleep = sleep))
    expect_identical(slept, c(12, 12))
    # another host: 3 attempts, 30 s apart, no pacing
    slept <- numeric()
    calls <- 0
    expect_false(valObtain("https://example.org/a.txt", withr::local_tempfile(), ".", failing, 3L, 30,
                           clock = clock, sleep = sleep))
    expect_identical(calls, 3)
    expect_identical(slept, c(30, 30))
})
