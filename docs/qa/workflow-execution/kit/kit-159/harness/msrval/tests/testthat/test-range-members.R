# KIT-167 (coordinator ruling on the record twin): range-read members of a remote zip. The remote is
# a local file behind injected size/get functions; the zip is built by hand (stored entries).

le32 <- function(x) writeBin(as.integer(ifelse(x > 2147483647, x - 2^32, x)), raw(), size = 4L,
                             endian = "little")
le16 <- function(x) writeBin(as.integer(x), raw(), size = 2L, endian = "little")
crc_of <- function(bytes) {
    as.numeric(paste0("0x", digest::digest(bytes, algo = "crc32", serialize = FALSE)))
}
makeZip <- function(path, entries) {
    out <- raw(); cen <- raw(); offs <- numeric()
    for (nm in names(entries)) {
        d <- entries[[nm]]; n <- charToRaw(nm)
        offs <- c(offs, length(out))
        hdr <- c(as.raw(c(0x50, 0x4b, 0x03, 0x04)), le16(20), le16(0), le16(0), le16(0), le16(0x21),
                 le32(crc_of(d)), le32(length(d)), le32(length(d)), le16(length(n)), le16(0), n)
        cen <- c(cen, as.raw(c(0x50, 0x4b, 0x01, 0x02)), le16(20), le16(20), le16(0), le16(0), le16(0),
                 le16(0x21), le32(crc_of(d)), le32(length(d)), le32(length(d)), le16(length(n)), le16(0),
                 le16(0), le16(0), le16(0), le32(0), le32(length(out)), n)
        out <- c(out, hdr, d)
    }
    cd_off <- length(out)
    out <- c(out, cen, as.raw(c(0x50, 0x4b, 0x05, 0x06)), le16(0), le16(0), le16(length(entries)),
             le16(length(entries)), le32(length(cen)), le32(cd_off), le16(0))
    writeBin(out, path)
    invisible(path)
}
fileFetch <- function(path) {
    list(size = function(url) file.size(path),
         get = function(url, from, to) {
             con <- file(path, "rb"); on.exit(close(con))
             seek(con, from, rw = "read"); readBin(con, "raw", to - from + 1)
         })
}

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

recordRange <- function(zp, member = "txt/pg.txt") {
    draft <- data.frame(dataset = "d", role = "dda_x", url = "https://x.org/x_MQtxt.zip", members = member,
                        licence = "CC0", kind = "data", redistribution = "permitted", citation = "c",
                        source_note = "n", truth = "FALSE", stringsAsFactors = FALSE)
    out <- withr::local_tempdir(.local_envir = parent.frame())
    valRecordInputs(draft, withr::local_tempdir(.local_envir = parent.frame()), out, range_members = TRUE,
                    range_fetch = fileFetch(zp))
    out
}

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

serveRange <- function(path, fail_first = 0L) {
    py <- Sys.which("python3")
    skip_if(!nzchar(py), "no python3")
    script <- withr::local_tempfile(fileext = ".py", .local_envir = parent.frame())
    writeLines(c(
        "import sys, http.server",
        "path, fail = sys.argv[1], int(sys.argv[2])",
        "data = open(path, 'rb').read()",
        "state = {'n': 0}",
        "class H(http.server.BaseHTTPRequestHandler):",
        "    def log_message(self, *a): pass",
        "    def do_HEAD(self):",
        "        self.send_response(200); self.send_header('Content-Length', str(len(data))); self.end_headers()",
        "    def do_GET(self):",
        "        state['n'] += 1",
        "        if state['n'] <= fail:",
        "            self.send_response(503); self.send_header('Content-Length', '0'); self.end_headers(); return",
        "        r = self.headers.get('Range')",
        "        a, b = r.split('=')[1].split('-'); a, b = int(a), int(b)",
        "        body = data[a:b + 1]",
        "        self.send_response(206); self.send_header('Content-Length', str(len(body)))",
        "        self.send_header('Content-Range', 'bytes %d-%d/%d' % (a, b, len(data))); self.end_headers()",
        "        self.wfile.write(body)",
        "s = http.server.HTTPServer(('127.0.0.1', 0), H)",
        "print(s.server_address[1], flush=True)",
        "s.serve_forever()"), script)
    p <- processx::process$new(py, c(script, path, as.character(fail_first)), stdout = "|", stderr = "|")
    withr::defer(p$kill(), envir = parent.frame())
    for (i in 1:100) { if (p$is_alive() && p$poll_io(100)[["output"]] == "ready") break }
    port <- as.integer(p$read_output_lines()[[1L]])
    sprintf("http://127.0.0.1:%d/a.zip", port)
}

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
