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
    expect_identical(res$entries$uncompressed_bytes, length(wanted))
    expect_lt(read_bytes, 1e5)                              # not the 3 MB entry
    expect_identical(res$entries$crc32, sprintf("%08x", as.numeric(crc_of(wanted))))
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
