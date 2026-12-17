# KIT-167 audit fold-ins K167R-01 to K167R-07 for the range mode (audits/KIT-167-range-impl-audit.md).

sha_raw <- function(x) digest::digest(x, algo = "sha256", serialize = FALSE)
readMember <- function(zp, member, fetch, ...) {
    env <- parent.frame()
    valRangeMembers("https://x.org/a.zip", member, withr::local_tempfile(.local_envir = env),
                    withr::local_tempdir(.local_envir = env), fetch, backoff = 0, ...)
}
filler <- function(n) as.raw(rep(1:250, length.out = n))

test_that("T-FOLD-1 (K167R-01): a CRC-32 in the central directory that is not the member's is refused", {
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"), list("txt/pg.txt" = charToRaw("A\tB\n1\t2\n")),
                  crc_override = list("txt/pg.txt" = 12345))
    out <- utils::capture.output(
        expect_error(readMember(zp, "txt/pg.txt", fileFetch(zp)), class = "val_input_unavailable"),
        type = "message")
    expect_true(TRUE)
})

test_that("T-FOLD-2 (K167R-01): one flipped byte of the member's data is refused", {
    wanted <- charToRaw(paste(rep("proteinGroups line", 30), collapse = "\n"))
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"),
                  list("txt/pg.txt" = wanted, "txt/big.txt" = filler(1e5)))
    f <- fileFetch(zp)
    flipping <- list(size = f$size, get = function(url, from, to) {
        x <- f$get(url, from, to)
        if (from == 0 && to > 29 && to < 5000) x[[40]] <- as.raw(bitwXor(as.integer(x[[40]]), 1L))
        x
    })
    out <- utils::capture.output(
        expect_error(readMember(zp, "txt/pg.txt", flipping), class = "val_input_unavailable"),
        type = "message")
    expect_true(TRUE)
})

test_that("T-FOLD-3 (K167R-02): a member before 100 KB of filler is read by its exact ranges", {
    wanted <- charToRaw(paste(rep("proteinGroups line", 30), collapse = "\n"))
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"),
                  list("txt/pg.txt" = wanted, "txt/big.txt" = filler(1e5)))
    rec <- new.env()
    res <- readMember(zp, "txt/pg.txt", fileFetch(zp, rec))
    size <- file.size(zp)
    n <- nchar("txt/pg.txt")
    expect_identical(rec$gets, list(c(size - 70000, size - 1), c(0, 29), c(0, 30 + n + length(wanted) - 1)))
    expect_identical(sha_raw(readBin(res$paths, "raw", 1e4)), sha_raw(wanted))
})

test_that("T-FOLD-4 (K167R-02): a deflated member with bit 3 set reads by its central-directory sizes", {
    wanted <- charToRaw(paste(rep("abc def ", 4000), collapse = ""))
    attr(wanted, "deflate") <- TRUE
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"),
                  list("txt/pg.txt" = wanted, "txt/big.txt" = filler(1e5)))
    rec <- new.env()
    res <- readMember(zp, "txt/pg.txt", fileFetch(zp, rec))
    expect_identical(res$entries$method, 8)
    expect_lt(res$entries$compressed_bytes, length(wanted))
    expect_identical(rec$gets[[3L]][[2L]], 30 + nchar("txt/pg.txt") + res$entries$compressed_bytes - 1)
    expect_identical(sha_raw(readBin(res$paths, "raw", 1e5)), sha_raw(unclass(wanted)[seq_along(wanted)]))
})

test_that("T-FOLD-5 (K167R-02): a central directory larger than the tail is read by its exact range", {
    names_m <- sprintf("dir/%s_%04d.txt", strrep("n", 60), 1:1000)
    entries <- stats::setNames(rep(list(charToRaw("x")), 1000L), names_m)
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"), entries)
    size <- file.size(zp)
    con <- file(zp, "rb")
    seek(con, size - 22, rw = "read")
    e <- readBin(con, "raw", 22)
    close(con)
    cd_size <- sum(as.numeric(as.integer(e[13:16])) * 256^(0:3))
    cd_off <- sum(as.numeric(as.integer(e[17:20])) * 256^(0:3))
    expect_gt(cd_size, 70000)
    rec <- new.env()
    res <- readMember(zp, names_m[[3L]], fileFetch(zp, rec))
    expect_identical(rec$gets[[2L]], c(cd_off, cd_off + cd_size - 1))
    expect_identical(readBin(res$paths, "raw", 10), charToRaw("x"))
})

test_that("T-FOLD-6 (K167R-03): a server that ignores Range (200, full body) is refused in seconds", {
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"),
                  list("txt/big.txt" = filler(2e5), "txt/pg.txt" = charToRaw("A\tB\n1\t2\n")))
    url <- serveRange(zp, mode = "ignore")
    t0 <- Sys.time()
    out <- utils::capture.output(
        expect_error(valRangeMembers(url, "txt/pg.txt", withr::local_tempfile(), withr::local_tempdir(),
                                     NULL, backoff = 0), class = "val_input_unavailable"),
        type = "message")
    expect_lt(as.numeric(difftime(Sys.time(), t0, units = "secs")), 30)
    expect_true(any(grepl("attempt 5 of 5", out)))
})

test_that("T-FOLD-7 (K167R-03): a 206 whose Content-Range is not the range asked for is refused", {
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"),
                  list("txt/pg.txt" = charToRaw("A\tB\n1\t2\n")))
    url <- serveRange(zp, mode = "shift")
    out <- utils::capture.output(
        expect_error(valRangeMembers(url, "txt/pg.txt", withr::local_tempfile(), withr::local_tempdir(),
                                     NULL, backoff = 0), class = "val_input_unavailable"),
        type = "message")
    expect_true(any(grepl("Content-Range is", out)))
})

test_that("T-FOLD-8 (K167R-04): a zip64 entry is refused before any member is read", {
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"), list("txt/pg.txt" = charToRaw("x")),
                  offset_override = list("txt/pg.txt" = 4294967295))
    rec <- new.env()
    expect_error(readMember(zp, "txt/pg.txt", fileFetch(zp, rec)), class = "val_input_unavailable")
    expect_length(rec$gets, 1L)                       # the tail only
})

test_that("T-FOLD-9 (K167R-05): the back-off is 5 s doubled, on the record path too", {
    slept <- numeric()
    always <- list(size = function(url) 10, get = function(url, from, to) stop("down"))
    out <- utils::capture.output(
        expect_error(valRangeRetries(always, 5L, 5, sleep = function(s) slept <<- c(slept, s))$get("u", 0, 9),
                     class = "val_input_unavailable"), type = "message")
    expect_identical(slept, c(5, 10, 20, 40))
    expect_identical(formals(valRecordRangeRow)$backoff, 5)
})

test_that("T-FOLD-10 (K167R-06): CRC-32 hex against literals, including values from 2^31", {
    expect_identical(valHex32(c(0, 2^31 - 1, 2^31, 2^32 - 1)),
                     c("00000000", "7fffffff", "80000000", "ffffffff"))
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"), list("txt/pg.txt" = charToRaw("123456789")))
    res <- readMember(zp, "txt/pg.txt", fileFetch(zp))
    expect_identical(res$entries$crc32, "cbf43926")         # the standard CRC-32 check value
})

test_that("T-FOLD-11 (K167R-07): a recorded member hash that is wrong in both files reaches the fetch-side check", {
    zp <- makeZip(withr::local_tempfile(fileext = ".zip"),
                  list("txt/pg.txt" = charToRaw("A\tB\n1\t2\n")))
    out <- recordRange(zp)
    good <- utils::read.delim(file.path(out, "inputs.tsv"), colClasses = "character")$sha256
    bad <- strrep("0", 64)
    for (f in c("inputs.tsv", "members-dda_x.tsv")) {
        p <- file.path(out, f)
        writeLines(gsub(good, bad, readLines(p), fixed = TRUE), p)
    }
    expect_error(valFetchInputs(file.path(out, "inputs.tsv"), withr::local_tempdir(),
                                range_fetch = fileFetch(zp)), class = "val_input_hash_mismatch")
})
