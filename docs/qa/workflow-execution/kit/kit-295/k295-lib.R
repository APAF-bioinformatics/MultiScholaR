# KIT-295 ticket-side runner library: sourced by the scripts of this folder on a runner.
# Reuses msrval through exported functions only (nothing under tools/profiling or in msrval is edited).

K295_DIR <- "docs/qa/workflow-execution/kit/kit-295"
K295_KIT <- "docs/qa/workflow-execution/kit"
K295_HARNESS <- file.path(K295_KIT, "kit-159", "harness")
K295_UA <- "data-fetch/1.0"
K317_DIR <- "docs/qa/workflow-execution/kit/kit-317"       # the fetch-once cache library and the 0.9.2 harness files (KIT-317 section 6)

#' Install msrval from this checkout into the runner temp folder and attach it
k295Prelude <- function() {
    tmp <- Sys.getenv("RUNNER_TEMP", tempdir())
    val_lib <- file.path(tmp, "val-lib")
    if (!requireNamespace("msrval", lib.loc = val_lib, quietly = TRUE)) {
        dir.create(val_lib, recursive = TRUE, showWarnings = FALSE)
        status <- system2(file.path(R.home("bin"), "R"),
                          c("CMD", "INSTALL", paste0("--library=", val_lib),
                            file.path(K295_HARNESS, "msrval")),
                          stdout = FALSE, stderr = FALSE)
        if (!identical(as.integer(status), 0L)) stop("msrval did not install", call. = FALSE)
    }
    .libPaths(c(val_lib, .libPaths()))
    Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
    invisible(val_lib)
}

k295Tmp <- function() Sys.getenv("RUNNER_TEMP", tempdir())

k295Sha256 <- function(path) digest::digest(file = path, algo = "sha256")

# Transport fallback (amendment-fetchfix): HTTPS on ftp.pride.ebi.ac.uk refused connections while HTTP and FTP on
# the same host and path served the bytes. Declared URL first, then http://, then ftp://, same host and path, for that
# host only. The bytes are verified by size and SHA-256 against the declared files, so the transport cannot change them.
K295_STATE <- new.env()
K295_STATE$scheme <- NA_character_
k295Candidates <- function(url) {
    if (!grepl("^https://ftp[.]pride[.]ebi[.]ac[.]uk/", url)) return(url)
    c(url, sub("^https://", "http://", url), sub("^https://", "ftp://", url))
}
k295Scheme <- function(url) sub("^([a-z]+)://.*", "\\1", url)
k295LogFile <- function() Sys.getenv("K295_DL_LOG", file.path(k295Tmp(), "dl.log"))
k295Log <- function(...) cat(k295Now(), sprintf(...), "\n", file = k295LogFile(), append = TRUE)

#' One curl call; the status line and the headers come back, the body goes to `dest` or nowhere
k295Curl <- function(args, dest = NULL) {
    out <- system2("curl", c("-sS", "-A", K295_UA, args, if (!is.null(dest)) c("-o", shQuote(dest))),
                   stdout = TRUE, stderr = TRUE)
    status <- attr(out, "status")
    list(status = if (is.null(status)) 0L else as.integer(status), out = out)
}

#' Download with resume: bytes already received are kept and continued with an HTTP Range request
#' (the README records that PRIDE and NGDC dropped connections many times). Passed to
#' `msrval::valFetchInputs(download = )`. When `options(k295.expected = c(<url> = <sha256>))` names the
#' file, the result is hashed here: a resumed file that does not match is deleted and fetched again
#' without resume (instrument defect found at request P1: SHA-256 differed after a resumed download);
#' every attempt is logged to `K295_DL_LOG`.
k295Download <- function(url, destfile) {
    want <- getOption("k295.expected")[url]
    if (!length(want)) want <- NA_character_      # no declared hash: no check
    log_to <- Sys.getenv("K295_DL_LOG", file.path(k295Tmp(), "dl.log"))
    say <- function(...) cat(k295Now(), basename(destfile), sprintf(...), "\n", file = log_to, append = TRUE)
    resume_ok <- TRUE
    fresh_bad <- 0L
    for (i in 1:8) {
        have <- if (file.exists(destfile)) file.size(destfile) else 0
        use_resume <- resume_ok && have > 0
        served <- url
        for (cand in k295Candidates(url)) {          # declared scheme first, then http, then ftp (same host and path)
            have <- if (file.exists(destfile)) file.size(destfile) else 0
            use_resume <- resume_ok && have > 0
            served <- cand
            r <- k295Curl(c("-L", "--fail", "--connect-timeout", "30", "--max-time", "3300",
                            if (use_resume) c("-C", "-"), cand), destfile)
            if (length(k295Candidates(url)) > 1L) say("scheme %s curl_exit=%d", k295Scheme(cand), r$status)
            if (r$status == 0L || r$status == 33L) break
        }
        K295_STATE$scheme <- k295Scheme(served)
        got <- if (file.exists(destfile)) file.size(destfile) else 0
        say("attempt %d resume=%s from=%.0f curl_exit=%d now=%.0f", i, use_resume, have, r$status, got)
        if (r$status == 33L && have > 0) {          # range not satisfiable: complete, or no resume support
            h <- k295Head(served)
            if (is.na(h$length) || got != h$length) { unlink(destfile); resume_ok <- FALSE; next }
        } else if (r$status != 0L) {
            Sys.sleep(15 * i)
            next
        }
        if (is.na(want)) return(invisible(TRUE))
        sha <- k295Sha256(destfile)
        say("sha256 %s expected %s", substr(sha, 1L, 12L), substr(want, 1L, 12L))
        if (identical(unname(want), sha)) return(invisible(TRUE))
        unlink(destfile)                             # a bad resume: fetch again from zero
        if (!use_resume) {                           # LC-11: a fresh, non-resumed mismatch twice is a stop, not a retry loop
            fresh_bad <- fresh_bad + 1L
            if (fresh_bad >= 2L) stop("two fresh downloads differ from the manifest SHA-256 (see the download log)", call. = FALSE)
        }
        resume_ok <- FALSE
    }
    stop("download failed after the attempts (see the download log)", call. = FALSE)
}

#' HEAD (or a one-byte range GET where HEAD is refused): status, length, ranges
k295Head <- function(url) {
    one <- function(args) {
        r <- k295Curl(c("-L", "-I", "--max-time", "60", args, url))
        lines <- r$out
        codes <- as.integer(sub("^HTTP/[0-9.]+ ([0-9]+).*", "\\1", grep("^HTTP/", lines, value = TRUE)))
        len <- grep("^content-length:", lines, ignore.case = TRUE, value = TRUE)
        rng <- grep("^accept-ranges:", lines, ignore.case = TRUE, value = TRUE)
        list(code = if (length(codes)) codes[[length(codes)]] else NA_integer_,
             length = if (length(len)) as.numeric(sub("^[^:]*:\\s*([0-9]+).*", "\\1", len[[length(len)]]))
                      else NA_real_,
             ranges = if (length(rng)) tolower(trimws(sub("^[^:]*:", "", rng[[length(rng)]])))
                      else NA_character_, curl = r$status)
    }
    h <- one(character())
    if (is.na(h$code) || h$code >= 400L) {
        g <- k295Curl(c("-L", "-s", "-o", "/dev/null", "-r", "0-0", "-w", "%{http_code} %{size_download}",
                        "--max-time", "60", url))
        parts <- strsplit(trimws(paste(g$out, collapse = " ")), " ")[[1L]]
        h$code_get <- suppressWarnings(as.integer(parts[[1L]]))
    }
    h
}

u16 <- function(b, i) sum(as.numeric(b[i + 0:1]) * 256^(0:1))
u32 <- function(b, i) sum(as.numeric(b[i + 0:3]) * 256^(0:3))

#' Bytes `from` to `to` (inclusive) of a URL by a Range request; checks the 206
k295RangeBytes <- function(url, from, to, attempts = 5L) {
    tmp <- tempfile("range-")
    on.exit(unlink(tmp), add = TRUE)
    want <- to - from + 1
    for (i in seq_len(attempts)) {
        for (cand in k295Candidates(url)) {          # declared scheme first, then http, then ftp (same host and path)
            sch <- k295Scheme(cand)
            unlink(tmp)
            r <- k295Curl(c("-L", "--fail", "--connect-timeout", "30", "-r", sprintf("%.0f-%.0f", from, to),
                            "--max-time", "600", "-w", "%{http_code}", cand), tmp)
            code <- suppressWarnings(as.integer(sub(".*?([0-9]{3})$", "\\1", paste(r$out, collapse = ""))))
            size_ok <- file.exists(tmp) && file.size(tmp) == want
            # ftp answers with FTP codes, not 206: exit 0 and the exact requested length is the acceptance
            ok <- if (sch == "ftp") r$status == 0L && size_ok else r$status == 0L && identical(code, 206L) && size_ok
            if (length(k295Candidates(url)) > 1L) {
                k295Log("range %s curl_exit=%d ok=%s", sch, r$status, ok)
            }
            if (ok) {
                K295_STATE$scheme <- sch
                return(readBin(tmp, "raw", file.size(tmp)))
            }
            if (sch != "ftp" && identical(code, 200L)) stop("the server ignored the Range request (HTTP 200)", call. = FALSE)
        }
        Sys.sleep(10 * i)
    }
    stop("range request failed", call. = FALSE)
}

#' The central directory of a zip by byte range: data.frame name, method, crc, csize, usize, offset
k295ZipDirectory <- function(url, zip_bytes) {
    tail_n <- min(65557, zip_bytes)
    tl <- k295RangeBytes(url, zip_bytes - tail_n, zip_bytes - 1)
    sig <- as.raw(c(0x50, 0x4b, 0x05, 0x06))
    pos <- NA_integer_
    for (i in seq(length(tl) - 21L, 1L)) if (identical(tl[i + 0:3], sig)) { pos <- i; break }
    if (is.na(pos)) stop("no end-of-central-directory record in the last 64 KiB", call. = FALSE)
    if (pos > 20L && identical(tl[pos - 20L + 0:3], as.raw(c(0x50, 0x4b, 0x06, 0x07)))) {
        stop("ZIP64 locator found: stop (KIT-161 PREP-NOTES)", call. = FALSE)
    }
    n <- u16(tl, pos + 10L)
    cd_size <- u32(tl, pos + 12L)
    cd_off <- u32(tl, pos + 16L)
    cd <- k295RangeBytes(url, cd_off, cd_off + cd_size - 1)
    rows <- vector("list", n)
    p <- 1L
    for (k in seq_len(n)) {
        if (!identical(cd[p + 0:3], as.raw(c(0x50, 0x4b, 0x01, 0x02)))) {
            stop("central directory entry not found", call. = FALSE)
        }
        nl <- u16(cd, p + 28L); el <- u16(cd, p + 30L); cl <- u16(cd, p + 32L)
        rows[[k]] <- data.frame(
            name = rawToChar(cd[p + 46L + seq_len(nl) - 1L]), method = u16(cd, p + 10L),
            crc = u32(cd, p + 16L), csize = u32(cd, p + 20L), usize = u32(cd, p + 24L),
            offset = u32(cd, p + 42L), stringsAsFactors = FALSE)
        p <- p + 46L + nl + el + cl
    }
    do.call(rbind, rows)
}

#' Read one member of a remote zip by range, inflate it, check its CRC and size (zlib checks the
#' CRC through a gzip wrapper), write it to `dest`
k295ZipMember <- function(url, entry, dest) {
    lh <- k295RangeBytes(url, entry$offset, entry$offset + 29)
    start <- entry$offset + 30 + u16(lh, 27L) + u16(lh, 29L)
    comp <- if (entry$csize > 0) k295RangeBytes(url, start, start + entry$csize - 1) else raw()
    if (entry$method == 0) {
        data <- comp
    } else if (entry$method == 8) {
        le <- function(x, n) as.raw((x %/% 256^(0:(n - 1))) %% 256)
        wrapped <- c(as.raw(c(0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255)), comp,
                     le(entry$crc, 4), le(entry$usize %% 2^32, 4))
        data <- memDecompress(wrapped, type = "gzip", asChar = FALSE)
    } else {
        stop(sprintf("zip method %d is not supported", entry$method), call. = FALSE)
    }
    if (length(data) != entry$usize) stop("inflated size differs from the central directory", call. = FALSE)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    writeBin(data, dest)
    invisible(dest)
}

#' Fetch the declared members of a remote zip by range into `exdir` and check each one's size and
#' SHA-256 against the members file (member, sha256, bytes); returns a status table
k295FetchZipMembers <- function(url, zip_bytes, members_file, exdir) {
    mm <- utils::read.delim(members_file, colClasses = "character", stringsAsFactors = FALSE)
    cdir <- k295ZipDirectory(url, zip_bytes)
    rows <- lapply(seq_len(nrow(mm)), function(i) {
        e <- cdir[cdir$name == mm$member[[i]], , drop = FALSE]
        if (nrow(e) != 1L) return(data.frame(member = mm$member[[i]], status = "absent_in_zip",
                                             bytes = NA_real_, sha_ok = NA))
        dest <- file.path(exdir, mm$member[[i]])
        k295ZipMember(url, e, dest)
        ok <- file.size(dest) == as.numeric(mm$bytes[[i]]) && identical(k295Sha256(dest), mm$sha256[[i]])
        if (!ok) unlink(dest)
        data.frame(member = mm$member[[i]], status = if (ok) "verified" else "hash_mismatch",
                   bytes = e$usize, sha_ok = ok)
    })
    do.call(rbind, rows)
}

k295Write <- function(df, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
    invisible(path)
}

k295Now <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")

#' Fetch the declared inputs of one benchmark ticket's inputs.tsv into RUNNER_TEMP (resume, MANIFEST
#' SHA-256 through msrval::valFetchInputs); IonStar's zip by range. Returns the data folder.
k295FetchTicket <- function(n, roles = NULL) {
    kit <- sprintf("%s/kit-%d", K295_KIT, n)
    dest <- file.path(k295Tmp(), "val-data", n)
    dir.create(dest, recursive = TRUE, showWarnings = FALSE)
    m <- utils::read.delim(file.path(kit, "inputs.tsv"), colClasses = "character",
                           na.strings = character(), quote = "")
    man <- m[!(n == 161L & m$role == "ionstar_zip"), ]
    if (!is.null(roles)) man <- man[man$role %in% roles, ]
    for (i in seq_len(nrow(man))) {
        if (nzchar(man$members[[i]]) && !file.exists(file.path(kit, man$members[[i]]))) man$members[[i]] <- ""
    }
    # KIT-317 F-02: every input comes out of the restored cache, size and SHA-256 checked; no download function, no fallback
    # (a miss refuses with k317_cache_miss; K317_ALLOW_DOWNLOAD is refused at set-up by k317SetupCheck)
    if (!exists("k317Download", mode = "function")) source(file.path(K317_DIR, "k317-cache-lib.R"))
    msrval::valFetchInputs(man, dest, members_dir = kit, download = k317Download(), attempts = 1L, backoff = 0)   # a cache copy is deterministic: no retry
    if (n == 161L && (is.null(roles) || "ionstar_zip" %in% roles)) {
        got <- k317RestoreMembers(161L, "ionstar_zip", file.path(dest, "pxd057758", "ionstar_zip-members"))
        if (!length(got) || !all(file.exists(got))) stop("IonStar members not restored from the cache", call. = FALSE)
    }
    dest
}

# ---- KIT-295 restart (VAL-967, D5): the differential-expression test of a transcriptomics cell ---------------------------------------
# In the two large-group sets (`quartet_bal`, unit `qbal`, 63 against 63; `schurch_full`, unit `schurch-full`, 42 against 44) every option, `none`
# included, runs limma-voom, so only the RUV option changes between the rows; the supplementary cells (variant `WX`, option `none`) run the Wilcoxon
# rank-sum test, the app's pre-selection for no RUV there (VAL-958). Every other transcriptomics unit keeps the edgeR quasi-likelihood F-test. The
# value is the app's own `da_test` input of the DA step (KIT-407); other omics have no such input and return "".
K295_DA_TEST_LARGE_UNITS <- "^(qbal|schurch-full)$"
K295_DA_TEST_WX_UNITS <- K295_DA_TEST_LARGE_UNITS
k295DaTestFor <- function(route, unit, variant = "N1") {
    if (!identical(route, "trx_screen")) return("")
    if (identical(variant, "WX")) {
        if (!grepl(K295_DA_TEST_WX_UNITS, unit)) stop("k295_wx_unit: the Wilcoxon cells run only on the large-group sets, not on ", unit, call. = FALSE)
        return("wilcoxon")
    }
    if (grepl(K295_DA_TEST_LARGE_UNITS, unit)) "limma_voom" else "edgeR_QL"
}

#' The test the app recorded for a cell's DA (the `model` of the analysis record's differential abundance entry, KIT-407), NA when unreadable
#' KIT-435 D-05: the formula and group id the DA step recorded (NA formula when none is readable; group id defaults to "group")
k295AppliedDaFormula <- function(arec) {
    f <- tryCatch(unlist(arec$analyses$differential_abundance$model$formula_used), error = function(e) NULL)
    g <- tryCatch(unlist(arec$analyses$differential_abundance$model$group_id), error = function(e) NULL)
    list(formula = if (length(f) && !is.na(f[[1L]]) && nzchar(as.character(f[[1L]]))) as.character(f[[1L]]) else NA_character_,
         group_id = if (length(g) && !is.na(g[[1L]]) && nzchar(as.character(g[[1L]]))) as.character(g[[1L]]) else "group")
}

k295AppliedDaTest <- function(arec) {
    v <- tryCatch(unlist(arec$analyses$differential_abundance$model$model), error = function(e) NULL)
    if (length(v) && !is.na(v[[1L]]) && nzchar(as.character(v[[1L]]))) as.character(v[[1L]]) else NA_character_
}
