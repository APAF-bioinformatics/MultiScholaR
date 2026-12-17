# Helpers of the range-read tests (KIT-167): a hand-built zip writer, a strict local range reader
# that records every range asked for, and a local HTTP server that answers Range.

le32 <- function(x) {
    writeBin(as.integer(ifelse(x > 2147483647, x - 2^32, x)), raw(), size = 4L, endian = "little")
}
le16 <- function(x) writeBin(as.integer(x), raw(), size = 2L, endian = "little")
crc_of <- function(bytes) {
    as.numeric(paste0("0x", digest::digest(bytes, algo = "crc32", serialize = FALSE)))
}

# `entries`: named list of raw vectors; an entry with attribute `deflate` is stored deflated with
# general-purpose bit 3 (sizes and CRC in a data descriptor, zero in the local header).
# `crc_override`: named list of CRC-32 values written to the central directory; `offset_override`:
# the same for the local-header offset.
makeZip <- function(path, entries, crc_override = list(), offset_override = list()) {
    out <- raw()
    cen <- raw()
    for (nm in names(entries)) {
        d <- entries[[nm]]
        n <- charToRaw(nm)
        deflate <- isTRUE(attr(d, "deflate"))
        data <- if (deflate) {
            z <- memCompress(d, "gzip")
            z[3:(length(z) - 4L)]
        } else {
            d
        }
        flags <- if (deflate) 8L else 0L
        method <- if (deflate) 8L else 0L
        crc <- crc_of(d)
        cd_crc <- crc_override[[nm]] %||% crc
        off <- offset_override[[nm]] %||% length(out)
        sizes <- if (deflate) c(0, 0, 0) else c(crc, length(data), length(d))
        hdr <- c(as.raw(c(0x50, 0x4b, 0x03, 0x04)), le16(20), le16(flags), le16(method), le16(0),
                 le16(0x21), le32(sizes[[1L]]), le32(sizes[[2L]]), le32(sizes[[3L]]),
                 le16(length(n)), le16(0), n)
        desc <- if (deflate) {
            c(as.raw(c(0x50, 0x4b, 0x07, 0x08)), le32(crc), le32(length(data)), le32(length(d)))
        } else {
            raw()
        }
        cen <- c(cen, as.raw(c(0x50, 0x4b, 0x01, 0x02)), le16(20), le16(20), le16(flags),
                 le16(method), le16(0), le16(0x21), le32(cd_crc), le32(length(data)),
                 le32(length(d)), le16(length(n)), le16(0), le16(0), le16(0), le16(0), le32(0),
                 le32(off), n)
        out <- c(out, hdr, data, desc)
    }
    cd_off <- length(out)
    out <- c(out, cen, as.raw(c(0x50, 0x4b, 0x05, 0x06)), le16(0), le16(0), le16(length(entries)),
             le16(length(entries)), le32(length(cen)), le32(cd_off), le16(0))
    writeBin(out, path)
    invisible(path)
}

# A strict reader: a range outside the file or a short read is an error; `rec$gets` lists every
# (from, to) asked for, `rec$sizes` the number of size requests.
fileFetch <- function(path, rec = new.env()) {
    rec$gets <- list()
    list(size = function(url) file.size(path),
         get = function(url, from, to) {
             if (from < 0 || to < from || to >= file.size(path)) stop("range outside the file")
             rec$gets[[length(rec$gets) + 1L]] <- c(from, to)
             con <- file(path, "rb")
             on.exit(close(con))
             seek(con, from, rw = "read")
             out <- readBin(con, "raw", to - from + 1)
             if (length(out) != to - from + 1) stop("short read")
             out
         })
}

SERVE_PY <- c(
    "import sys, http.server",
    "path, fail, mode = sys.argv[1], int(sys.argv[2]), sys.argv[3]",
    "data = open(path, 'rb').read()",
    "state = {'n': 0}",
    "class H(http.server.BaseHTTPRequestHandler):",
    "    def log_message(self, *a): pass",
    "    def do_HEAD(self):",
    "        self.send_response(200); self.send_header('Content-Length', str(len(data)))",
    "        self.end_headers()",
    "    def do_GET(self):",
    "        state['n'] += 1",
    "        if state['n'] <= fail:",
    "            self.send_response(503); self.send_header('Content-Length', '0')",
    "            self.end_headers(); return",
    "        if mode == 'ignore':",
    "            self.send_response(200); self.send_header('Content-Length', str(len(data)))",
    "            self.end_headers(); self.wfile.write(data); return",
    "        a, b = self.headers.get('Range').split('=')[1].split('-'); a, b = int(a), int(b)",
    "        body = data[a:b + 1]",
    "        shift = 1 if mode == 'shift' else 0",
    "        self.send_response(206); self.send_header('Content-Length', str(len(body)))",
    "        self.send_header('Content-Range', 'bytes %d-%d/%d' % (a + shift, b + shift, len(data)))",
    "        self.end_headers(); self.wfile.write(body)",
    "s = http.server.HTTPServer(('127.0.0.1', 0), H)",
    "print(s.server_address[1], flush=True)",
    "s.serve_forever()")

serveRange <- function(path, fail_first = 0L, mode = "normal") {
    py <- Sys.which("python3")
    testthat::skip_if(!nzchar(py), "no python3")
    script <- withr::local_tempfile(fileext = ".py", .local_envir = parent.frame())
    writeLines(SERVE_PY, script)
    p <- processx::process$new(py, c(script, path, as.character(fail_first), mode),
                               stdout = "|", stderr = "|")
    withr::defer(p$kill(), envir = parent.frame())
    for (i in 1:100) {
        if (p$is_alive() && p$poll_io(100)[["output"]] == "ready") break
    }
    port <- as.integer(p$read_output_lines()[[1L]])
    sprintf("http://127.0.0.1:%d/a.zip", port)
}
recordRange <- function(zp, member = "txt/pg.txt") {
    draft <- data.frame(dataset = "d", role = "dda_x", url = "https://x.org/x_MQtxt.zip", members = member,
                        licence = "CC0", kind = "data", redistribution = "permitted", citation = "c",
                        source_note = "n", truth = "FALSE", stringsAsFactors = FALSE)
    out <- withr::local_tempdir(.local_envir = parent.frame())
    valRecordInputs(draft, withr::local_tempdir(.local_envir = parent.frame()), out, range_members = TRUE,
                    range_fetch = fileFetch(zp))
    out
}

