# The input manifest, the record phase, retrieval and phase pre (KIT-159 section 5.1).

MANIFEST_COLUMNS <- c(
    "dataset", "role", "file", "url", "accession", "licence", "kind", "redistribution", "citation",
    "sha256", "bytes", "members", "keep_archive", "optional", "commit", "retrieved", "source_note"
)
DRAFT_COLUMNS <- c("dataset", "role", "url", "members", "licence", "kind", "redistribution",
                   "citation", "source_note", "truth")
USER_AGENT <- "data-fetch/1.0"
# KIT-167: ftp.pride.ebi.ac.uk refuses (HTTP 403, then refused connections) after about 10 requests
# in 100 s. Requests to it are at least 12 s apart (range reads and downloads alike) and a failed
# download is retried 4 times with back-offs of 120, 240 and 480 s. Other hosts: 3 attempts, 30 s.
PACED_HOSTS <- "ftp.pride.ebi.ac.uk"
PACE_GAP <- 12
PACED_ATTEMPTS <- 4L
PACED_BACKOFF <- c(120, 240, 480)

# The one registry of verified inputs of this process (valInputPath reads it).
.val_inputs <- new.env(parent = emptyenv())
.val_pace <- new.env(parent = emptyenv())

#' SHA-256 of a file, streamed
#' @noRd
valSha256 <- function(path) digest::digest(file = path, algo = "sha256")

#' Validate a manifest table (section 5.1, retrieval step 1)
#' @noRd
valValidateManifest <- function(m) {
    missing <- setdiff(MANIFEST_COLUMNS, names(m))
    bad <- function(what) valAbort("manifest: {what}", "val_manifest_invalid")
    if (length(missing) > 0L) bad(paste("missing column", paste(missing, collapse = ", ")))
    if (!all(grepl("^(https://|repo://)", m$url))) bad("a URL is neither https:// nor repo://")
    if (!all(grepl("^[0-9a-f]{64}$", m$sha256))) bad("a hash is not 64 hexadecimal characters")
    if (!all(grepl("^[0-9]+$", m$bytes)) || any(as.numeric(m$bytes) <= 0)) {
        bad("bytes is not a positive integer")
    }
    if (anyDuplicated(m$role)) bad("a duplicate role")
    if (!all(m$kind %in% c("data", "program"))) bad("kind is not data or program")
    if (!all(m$redistribution %in% c("permitted", "not_permitted"))) {
        bad("redistribution is not permitted or not_permitted")
    }
    if (any(!nzchar(trimws(m$citation)))) bad("an input row without a citation")
    for (col in c("keep_archive", "optional", "commit")) {
        m[[col]] <- toupper(as.character(m[[col]])) %in% "TRUE"
    }
    if (any(m$commit & !(m$kind == "data" & m$redistribution == "permitted"))) {
        bad("commit = TRUE for an input that is not permitted data")
    }
    m$bytes <- as.numeric(m$bytes)
    m$members[is.na(m$members)] <- ""
    m
}

#' Read and validate an input manifest (`inputs.tsv`)
#'
#' @param path Path of `inputs.tsv`.
#' @return The manifest as a data frame.
#' @export
valReadManifest <- function(path) {
    if (!file.exists(path)) valAbort("manifest {path} does not exist", "val_manifest_invalid")
    m <- utils::read.delim(path, colClasses = "character", na.strings = character(),
                           quote = "", stringsAsFactors = FALSE)
    valValidateManifest(m)
}

#' Free bytes of the file system holding `dir` (its nearest existing parent)
#' @noRd
valFreeBytes <- function(dir) {
    d <- dir
    while (!dir.exists(d)) d <- dirname(d)
    out <- system2("df", c("-B1", "--output=avail", shQuote(d)), stdout = TRUE)
    as.numeric(trimws(out[[length(out)]]))
}

#' Download with the harness's settings (3,600 s, user agent `data-fetch/1.0`, no credentials)
#' @noRd
valDownload <- function(url, destfile) {
    h <- curl::new_handle(useragent = USER_AGENT, timeout = 3600)
    curl::curl_download(url, destfile, handle = h, quiet = TRUE)
}

#' The host of an https URL
#' @noRd
valHost <- function(url) sub("^https?://([^/:]+).*$", "\\1", url)

#' Wait until the host's last request is at least `PACE_GAP` seconds old (paced hosts only)
#'
#' `clock` and `sleep` are the time source and the wait (replaced by a mocked clock in tests).
#' @noRd
valPace <- function(url, clock = Sys.time, sleep = Sys.sleep) {
    host <- valHost(url)
    if (!host %in% PACED_HOSTS) return(invisible(0))
    last <- .val_pace[[host]]
    wait <- 0
    if (!is.null(last)) {
        age <- as.numeric(difftime(clock(), last, units = "secs"))
        wait <- max(0, PACE_GAP - age)
    }
    if (wait > 0) sleep(wait)
    .val_pace[[host]] <- clock()
    invisible(wait)
}

#' Obtain one file to `tmp`: a repo:// copy or an https download with retries; TRUE on success
#'
#' A paced host (PRIDE) gets 4 attempts with back-offs of 120, 240 and 480 s; every request to it is
#' paced ([valPace()]). Other hosts get `attempts` attempts, `backoff` seconds apart.
#' @noRd
valObtain <- function(url, tmp, repo_root, download, attempts, backoff, clock = Sys.time,
                      sleep = Sys.sleep) {
    if (startsWith(url, "repo://")) {
        src <- file.path(repo_root, sub("^repo://", "", url))
        return(file.exists(src) && file.copy(src, tmp, overwrite = TRUE))
    }
    waits <- rep(backoff, max(attempts - 1L, 0L))
    if (valHost(url) %in% PACED_HOSTS) {
        attempts <- PACED_ATTEMPTS
        waits <- PACED_BACKOFF
    }
    for (i in seq_len(attempts)) {
        valPace(url, clock, sleep)
        ok <- tryCatch({
            download(url, tmp)
            file.exists(tmp)
        }, error = function(e) FALSE)
        if (ok) return(TRUE)
        if (i < attempts) sleep(waits[[i]])
    }
    FALSE
}

#' Check a file's size, then its hash; on mismatch delete it and refuse
#' @noRd
valVerifyFile <- function(path, bytes, sha256, what) {
    if (file.size(path) != bytes) {
        unlink(path)
        valAbort("{what}: size differs from the manifest", "val_input_size_mismatch")
    }
    if (!identical(valSha256(path), sha256)) {
        unlink(path)
        valAbort("{what}: SHA-256 differs from the manifest", "val_input_hash_mismatch")
    }
    invisible(TRUE)
}

#' Read a members file (`members-<role>.tsv`: member, sha256, bytes)
#' @noRd
valReadMembers <- function(members_dir, name) {
    path <- file.path(members_dir, name)
    if (!file.exists(path)) valAbort("members file {name} does not exist", "val_manifest_invalid")
    mm <- utils::read.delim(path, colClasses = "character", stringsAsFactors = FALSE)
    if (!all(c("member", "sha256", "bytes") %in% names(mm)) ||
            !all(grepl("^[0-9a-f]{64}$", mm$sha256))) {
        valAbort("members file {name} is not valid", "val_manifest_invalid")
    }
    mm$bytes <- as.numeric(mm$bytes)
    mm
}

#' Extract and verify the declared members of an archive
#' @noRd
valExtractMembers <- function(archive, mm, exdir, role) {
    dir.create(exdir, recursive = TRUE, showWarnings = FALSE)
    if (grepl("\\.zip$", archive, ignore.case = TRUE)) {
        utils::unzip(archive, files = mm$member, exdir = exdir)
    } else {
        utils::untar(archive, files = mm$member, exdir = exdir, tar = "internal")
    }
    paths <- file.path(exdir, mm$member)
    for (i in seq_len(nrow(mm))) {
        if (!file.exists(paths[[i]])) {
            valAbort("{role}: member {mm$member[[i]]} is absent", "val_input_hash_mismatch")
        }
        valVerifyFile(paths[[i]], mm$bytes[[i]], mm$sha256[[i]],
                      paste0(role, ":", mm$member[[i]]))
    }
    paths
}

#' Fetch and verify the declared inputs (section 5.1, retrieval)
#'
#' Validates the manifest; refuses when 2.5 x the bytes to fetch (archives plus members) exceed the
#' free space of `dest`; downloads each file once (or copies a `repo://` file), checks size then
#' SHA-256, extracts and verifies every declared member. An optional role that cannot be fetched is
#' recorded `input_unavailable`. Verified paths are then reached only through [valInputPath()].
#'
#' @param manifest Path of `inputs.tsv`, or a manifest data frame.
#' @param dest Folder for the verified files (`$RUNNER_TEMP/val-data`).
#' @param roles Roles to fetch, or `NULL` for all.
#' @param repo_root Root that `repo://` paths are relative to.
#' @param members_dir Folder of the `members-*.tsv` files (default: the manifest's folder).
#' @param free_bytes Free space override (tests).
#' @param download Download function `(url, destfile)` (default: curl with the harness settings).
#' @param attempts,backoff Download attempts and the back-off in seconds.
#' @param truth_roles Roles only the ticket's truth code reads (refused in phase `pre`).
#' @param range_fetch `NULL` (curl), or `list(size, get)` for range-recorded rows (tests).
#' @details A row whose members file has a `zip_bytes` column was recorded with
#'   `valRecordInputs(range_members = TRUE)`: its `sha256` is the single member's, its `bytes` the
#'   zip's. It is fetched by range reads ([valRangeMembers()], 5 attempts per range) and
#'   verified against the zip size, the central-directory entry (CRC-32, compressed size, local
#'   offset) and the member's SHA-256 and size; the zip itself is not downloaded.
#' @return A data frame: `role`, `member`, `path`, `status`.
#' @export
valFetchInputs <- function(manifest, dest, roles = NULL, repo_root = ".", members_dir = NULL,
                           free_bytes = NULL, download = NULL, attempts = 3L, backoff = 30,
                           truth_roles = character(), range_fetch = NULL) {
    if (is.character(manifest)) {
        members_dir <- members_dir %||% dirname(manifest)
        m <- valReadManifest(manifest)
    } else {
        m <- valValidateManifest(manifest)
    }
    if (!is.null(roles)) m <- m[m$role %in% roles, , drop = FALSE]
    download <- download %||% valDownload
    members <- lapply(m$members, function(x) if (nzchar(x)) valReadMembers(members_dir, x))
    is_range <- vapply(members, function(x) !is.null(x) && "zip_bytes" %in% names(x), NA)
    need <- sum(m$bytes[!is_range]) +
        sum(vapply(members, function(x) sum(x$bytes %||% 0), numeric(1)))
    free <- free_bytes %||% valFreeBytes(dest)
    if (2.5 * need > free) {
        valAbort("2.5 x {need} bytes to fetch exceed the {free} bytes free",
                 "val_disk_insufficient")
    }
    rows <- list()
    for (i in seq_len(nrow(m))) {
        r <- m[i, ]
        dir.create(file.path(dest, r$dataset), recursive = TRUE, showWarnings = FALSE)
        target <- file.path(dest, r$dataset, r$file)
        tmp <- paste0(target, ".part")
        if (is_range[[i]]) {
            exdir <- file.path(dest, r$dataset, paste0(r$role, "-members"))
            res <- valRangeMembers(r$url, members[[i]]$member, paste0(target, ".sparse"), exdir,
                                   range_fetch, attempts = 5L, backoff = 5)
            unlink(paste0(target, ".sparse"))
            mm <- members[[i]]
            ok <- identical(as.numeric(res$zip_bytes), r$bytes) &&
                identical(as.numeric(res$zip_bytes), as.numeric(mm$zip_bytes)) &&
                identical(res$entries$crc32, mm$crc32) &&
                identical(as.numeric(res$entries$compressed_bytes),
                          as.numeric(mm$compressed_bytes)) &&
                identical(as.numeric(res$entries$local_offset),
                          as.numeric(mm$local_offset))
            ok <- ok && identical(mm$sha256[[1L]], r$sha256)
            if (!ok) {
                valAbort("{r$role}: zip size or central-directory entry differs from the record",
                         "val_input_size_mismatch")
            }
            valVerifyFile(res$paths, mm$bytes, mm$sha256, r$role)
            rows[[length(rows) + 1L]] <- data.frame(role = r$role, member = mm$member,
                                                    path = res$paths, status = "verified")
            next
        }
        if (!valObtain(r$url, tmp, repo_root, download, attempts, backoff)) {
            unlink(tmp)
            if (!r$optional) {
                valAbort("{r$role}: the input could not be fetched", "val_input_unavailable")
            }
            rows[[length(rows) + 1L]] <- data.frame(role = r$role, member = "",
                                                    path = NA_character_,
                                                    status = "input_unavailable")
            next
        }
        valVerifyFile(tmp, r$bytes, r$sha256, r$role)
        file.rename(tmp, target)
        rows[[length(rows) + 1L]] <- data.frame(role = r$role, member = "", path = target,
                                                status = "verified")
        if (!is.null(members[[i]])) {
            exdir <- file.path(dest, r$dataset, paste0(r$role, "-members"))
            paths <- valExtractMembers(target, members[[i]], exdir, r$role)
            rows[[length(rows) + 1L]] <- data.frame(role = r$role, member = members[[i]]$member,
                                                    path = paths, status = "verified")
        }
    }
    out <- do.call(rbind, rows)
    .val_inputs$paths <- out
    .val_inputs$truth_roles <- truth_roles
    out
}

#' The path of a verified input (the only way the harness reaches an input)
#'
#' @param role Declared role.
#' @param member Archive member, or `NULL` for the file itself.
#' @return The verified path.
#' @export
valInputPath <- function(role, member = NULL) {
    reg <- .val_inputs$paths
    if (identical(.val_inputs$phase, "pre") && role %in% .val_inputs$truth_roles) {
        valAbort("phase pre may not read the truth role {role}", "val_spec_invalid")
    }
    want <- member %||% ""
    hit <- if (is.null(reg)) integer() else which(reg$role == role & reg$member == want &
                                                      reg$status == "verified")
    if (length(hit) != 1L) valAbort("input {role} {want} is not declared and verified",
                                    "val_input_undeclared")
    reg$path[[hit]]
}

#' Record inputs from a draft (the record phase, section 5.1)
#'
#' Downloads each draft row, hashes it, lists the declared archive members (semicolon-separated
#' names in `members`) with their hashes, and writes `inputs.tsv` and `members-<role>.tsv` into
#' `out_dir` (hashes and sizes only).
#'
#' @param draft `draft-inputs.tsv` path or data frame.
#' @param dest Download folder (private).
#' @param out_dir Output folder.
#' @param repo_root Root of `repo://` paths.
#' @param download,backoff As [valFetchInputs()].
#' @param range_members If `TRUE`, a draft row with `members` whose URL is an https `.zip` is not
#'   downloaded whole: the zip's central directory and the named members are read by HTTP range
#'   requests ([valRangeMembers()]) and the row records the member's SHA-256 in `sha256` and the
#'   zip's size in `bytes` (the zip's own hash is then not known). Default `FALSE`: the whole file.
#' @param range_fetch `NULL`, or `list(size = function(url), get = function(url, from, to))`
#'   replacing the curl range reads (tests).
#' @param range_backoff,range_pause The first back-off in seconds of a failed range read (doubled
#'   each time, default 5) and the pause in seconds before each member's read (default 0).
#' @return The recorded manifest.
#' @export
valRecordInputs <- function(draft, dest, out_dir, repo_root = ".", download = NULL, backoff = 30,
                            range_members = FALSE, range_fetch = NULL, range_backoff = 5,
                            range_pause = 0) {
    if (is.character(draft)) {
        draft <- utils::read.delim(draft, colClasses = "character", na.strings = character(),
                                   stringsAsFactors = FALSE)
    }
    missing <- setdiff(DRAFT_COLUMNS, names(draft))
    if (length(missing) > 0L) {
        valAbort("draft-inputs: missing column {paste(missing, collapse = ', ')}",
                 "val_manifest_invalid")
    }
    download <- download %||% valDownload
    dir.create(dest, recursive = TRUE, showWarnings = FALSE)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    rows <- lapply(seq_len(nrow(draft)), function(i) {
        r <- draft[i, ]
        file <- basename(sub("[?#].*$", "", r$url))
        path <- file.path(dest, r$dataset, file)
        dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
        if (isTRUE(range_members) && nzchar(r$members) && grepl("^https://.*\\.zip$", r$url)) {
            return(valRecordRangeRow(
                r, path, out_dir, dest, range_fetch, backoff = range_backoff, pause = range_pause
            ))
        }
        if (!valObtain(r$url, path, repo_root, download, 3L, backoff)) {
            valAbort("{r$role}: the input could not be fetched", "val_input_unavailable")
        }
        members_file <- ""
        if (nzchar(r$members)) {
            names_m <- trimws(strsplit(r$members, ";", fixed = TRUE)[[1L]])
            exdir <- file.path(dest, r$dataset, paste0(r$role, "-members"))
            mm <- data.frame(member = names_m, sha256 = NA_character_, bytes = NA_real_)
            valExtractMembersUnverified(path, names_m, exdir)
            mm$sha256 <- vapply(file.path(exdir, names_m), valSha256, character(1))
            mm$bytes <- file.size(file.path(exdir, names_m))
            members_file <- paste0("members-", r$role, ".tsv")
            utils::write.table(mm, file.path(out_dir, members_file), sep = "\t", quote = FALSE,
                               row.names = FALSE)
        }
        data.frame(dataset = r$dataset, role = r$role, file = file, url = r$url, accession = "",
                   licence = r$licence, kind = r$kind, redistribution = r$redistribution,
                   citation = r$citation, sha256 = valSha256(path),
                   bytes = format(file.size(path), scientific = FALSE), members = members_file,
                   keep_archive = FALSE, optional = FALSE, commit = FALSE,
                   retrieved = format(Sys.Date()), source_note = r$source_note,
                   stringsAsFactors = FALSE)
    })
    m <- do.call(rbind, rows)
    utils::write.table(m, file.path(out_dir, "inputs.tsv"), sep = "\t", quote = FALSE,
                       row.names = FALSE)
    valValidateManifest(m)
}

#' Extract named members without verification (the record phase computes their hashes)
#' @noRd
valExtractMembersUnverified <- function(archive, names_m, exdir) {
    dir.create(exdir, recursive = TRUE, showWarnings = FALSE)
    if (grepl("\\.zip$", archive, ignore.case = TRUE)) {
        utils::unzip(archive, files = names_m, exdir = exdir)
    } else {
        utils::untar(archive, files = names_m, exdir = exdir, tar = "internal")
    }
    invisible(file.path(exdir, names_m))
}

#' Compare the twin records of one draft (ENG-13)
#'
#' @param dir_a,dir_b Record output folders.
#' @param listed_sizes Named sizes the source lists (role = bytes), or `NULL`.
#' @return A list: `identical` (hashes, sizes and members equal, and equal to listed sizes) and
#'   `rows` (per role).
#' @export
valCompareRecords <- function(dir_a, dir_b, listed_sizes = NULL) {
    read <- function(d) {
        utils::read.delim(file.path(d, "inputs.tsv"), colClasses = "character",
                          na.strings = character(), stringsAsFactors = FALSE)
    }
    a <- read(dir_a)
    b <- read(dir_b)
    m <- merge(a[, c("role", "sha256", "bytes", "members")],
               b[, c("role", "sha256", "bytes", "members")], by = "role", all = TRUE,
               suffixes = c("_a", "_b"))
    m$equal <- m$sha256_a %in% m$sha256_b & m$sha256_a == m$sha256_b & m$bytes_a == m$bytes_b
    m$equal[is.na(m$equal)] <- FALSE
    for (i in which(nzchar(m$members_a %||% ""))) {
        fa <- file.path(dir_a, m$members_a[[i]])
        fb <- file.path(dir_b, m$members_b[[i]])
        same <- file.exists(fa) && file.exists(fb) && identical(valSha256(fa), valSha256(fb))
        m$equal[[i]] <- m$equal[[i]] && same
    }
    if (!is.null(listed_sizes)) {
        lst <- listed_sizes[m$role]
        m$listed_equal <- is.na(lst) | as.character(lst) == m$bytes_a
        m$equal <- m$equal & m$listed_equal
    }
    list(identical = all(m$equal), rows = m)
}

#' The UniProt release from a response header (x-uniprot-release), or NA
#' @noRd
valUniprotRelease <- function() {
    url <- paste0("https://rest.uniprot.org/uniprotkb/search?",
                  "query=accession:P69905&fields=accession&size=1")
    res <- tryCatch(curl::curl_fetch_memory(url, handle = curl::new_handle(useragent = USER_AGENT)),
                    error = function(e) NULL)
    if (is.null(res)) return(NA_character_)
    h <- curl::parse_headers_list(res$headers)
    h[["x-uniprot-release"]] %||% NA_character_
}

#' Record the UniProt cache of a proteomics data set (section 5.1, G6, pool row T3)
#'
#' Runs the package's own `getUniprotAnnotationsFull` (network open) into `cache_dir`, catching the
#' classed conditions of KIT-175: `prot_annotation_uniprot_incomplete` refuses with
#' `val_annotation_incomplete`; `prot_annotation_uniprot_empty` or no rows with
#' `val_annotation_empty`. Records the UniProt release from the response header and the SHA-256 of
#' the cache table sorted by its first column.
#'
#' @param data_tbl The data set's protein table.
#' @param protein_id_column Its protein identifier column.
#' @param taxon_id The declared taxon (the query is restricted to it).
#' @param cache_dir Cache folder.
#' @param annotate Annotation function (default: the package's `getUniprotAnnotationsFull`).
#' @param release Function returning the UniProt release (default: one header request).
#' @return A list: `table`, `release`, `release_source`, `sha256`, `path`.
#' @export
valRecordUniprotCache <- function(data_tbl, protein_id_column, taxon_id, cache_dir,
                                  annotate = NULL, release = NULL) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    annotate <- annotate %||% function(data_tbl, protein_id_column, taxon_id, cache_dir) {
        fun <- getExportedValue("MultiScholaR", "getUniprotAnnotationsFull")
        fun(data_tbl = data_tbl, protein_id_column = protein_id_column, cache_dir = cache_dir,
            taxon_id = taxon_id)
    }
    seen <- character()
    tbl <- withCallingHandlers(
        annotate(data_tbl, protein_id_column, taxon_id, cache_dir),
        condition = function(cnd) {
            if (inherits(cnd, "prot_annotation_uniprot_incomplete")) seen <<- c(seen, "incomplete")
            if (inherits(cnd, "prot_annotation_uniprot_empty")) seen <<- c(seen, "empty")
        }
    )
    if ("incomplete" %in% seen) {
        valAbort("UniProt answered incompletely; the cache is not recorded",
                 "val_annotation_incomplete")
    }
    if ("empty" %in% seen || is.null(tbl) || nrow(tbl) == 0L) {
        valAbort("UniProt returned no annotation; the cache is not recorded",
                 "val_annotation_empty")
    }
    rel <- (release %||% valUniprotRelease)()
    sorted <- tbl[order(as.character(tbl[[1L]]), method = "radix"), , drop = FALSE]
    text <- utils::capture.output(utils::write.table(sorted, sep = "\t", quote = FALSE,
                                                     row.names = FALSE))
    path <- file.path(cache_dir, "uniprot_annotations.RDS")
    saveRDS(tbl, path)
    list(table = tbl, release = if (is.na(rel)) format(Sys.Date()) else rel,
         release_source = if (is.na(rel)) "retrieval date" else "x-uniprot-release",
         sha256 = digest::digest(paste(text, collapse = "\n"), algo = "sha256", serialize = FALSE),
         path = path)
}

#' Phase pre: run a ticket's pre-declaration script and admit only its listed typed tables
#'
#' The script is evaluated in an environment holding `out_dir`, with [valInputPath()] refusing
#' truth roles. Every file it writes must be a `.tsv` listed in `pre-outputs.tsv` (file, column,
#' type, labels), with exactly its columns and types, label values from the declared vocabulary and
#' at most 1,000 rows; anything else is `val_publish_forbidden`.
#'
#' @param script Path of the ticket's script.
#' @param pre_outputs Path of `pre-outputs.tsv`.
#' @param out_dir Output folder.
#' @return `TRUE` when every output is admitted.
#' @export
valRunPre <- function(script, pre_outputs, out_dir) {
    spec <- utils::read.delim(pre_outputs, colClasses = "character", na.strings = character(),
                              stringsAsFactors = FALSE)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    old <- .val_inputs$phase
    .val_inputs$phase <- "pre"
    on.exit(.val_inputs$phase <- old, add = TRUE)
    env <- new.env(parent = asNamespace("msrval"))
    env$out_dir <- out_dir
    sys.source(script, envir = env)
    files <- list.files(out_dir, recursive = TRUE)
    for (f in files) {
        s <- spec[spec$file == f, , drop = FALSE]
        if (nrow(s) == 0L || !grepl("\\.tsv$", f)) {
            valAbort("phase pre wrote an unlisted file {f}", "val_publish_forbidden")
        }
        labels <- lapply(stats::setNames(s$labels, s$column), function(x) {
            if (nzchar(x)) strsplit(x, ",", fixed = TRUE)[[1L]] else character()
        })
        valCheckResultTable(file.path(out_dir, f), f, columns = stats::setNames(s$type, s$column),
                            labels = labels[s$type == "label"], max_rows = 1000L)
    }
    TRUE
}

#' R1: record a UniProt cache from a committed accession list (10.4 R1, r1.12)
#'
#' Reads `accession` and `taxon` (one taxon) from the list, calls [valRecordUniprotCache()] into the
#' private `cache_dir`, and writes `uniprot.tsv` (taxon, accessions, rows, release,
#' release_source, sha256) into `out_dir`; the cache itself never enters `out_dir`. Refusals
#' (`val_annotation_incomplete`, `val_annotation_empty`) pass through and nothing is written.
#'
#' @param accessions Path of the accession list (`accession`, `taxon`).
#' @param out_dir The record folder.
#' @param cache_dir Private cache folder.
#' @param annotate,release As [valRecordUniprotCache()].
#' @return The record's row (a data frame), invisibly.
#' @export
valRecordUniprot <- function(accessions, out_dir, cache_dir, annotate = NULL, release = NULL) {
    acc <- utils::read.delim(accessions, colClasses = "character", stringsAsFactors = FALSE)
    taxon <- unique(acc$taxon)
    if (length(taxon) != 1L || !all(nzchar(acc$accession))) {
        valAbort("the accession list must name one taxon and no empty accession",
                 "val_manifest_invalid")
    }
    # the product's annotation call formats the taxon as an integer (R1 runs 45268141191 and
    # 45268145400 stopped on a character taxon)
    res <- valRecordUniprotCache(data.frame(Protein.Ids = acc$accession), "Protein.Ids",
                                 as.integer(taxon),
                                 cache_dir, annotate = annotate, release = release)
    row <- data.frame(taxon = taxon, accessions = nrow(acc), rows = nrow(res$table),
                      release = res$release, release_source = res$release_source,
                      sha256 = res$sha256, stringsAsFactors = FALSE)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.table(row, file.path(out_dir, "uniprot.tsv"), sep = "\t", quote = FALSE,
                       row.names = FALSE)
    invisible(row)
}


#' Remote size and range reads with curl
#'
#' The size comes from a HEAD that must answer 200. A range read must answer 206 with a
#' `Content-Range` equal to the range asked for and to the size from the HEAD (a 200 is accepted
#' only when the whole file was asked for); the body is capped at the size of the range and a
#' connection
#' slower than 1 KiB/s for 60 s is dropped, so a stall or a server that ignores `Range` becomes an
#' error in seconds, not a buffered download.
#' @noRd
valCurlRange <- function() {
    sizes <- new.env(parent = emptyenv())
    handle <- function(...) {
        curl::new_handle(
            useragent = USER_AGENT, timeout = 600, low_speed_limit = 1024, low_speed_time = 60, ...
        )
    }
    size <- function(url) {
        valPace(url)
        r <- curl::curl_fetch_memory(url, handle(nobody = TRUE))
        if (r$status_code != 200L) {
            valAbort("size of {url} failed (HTTP {r$status_code})", "val_input_unavailable")
        }
        hd <- curl::parse_headers_list(r$headers)
        sizes[[url]] <- as.numeric(hd[["content-length"]])
        sizes[[url]]
    }
    get <- function(url, from, to) {
        valPace(url)
        h <- handle(maxfilesize = min(to - from + 1, 2147483647))
        curl::handle_setheaders(h, Range = sprintf("bytes=%.0f-%.0f", from, to))
        r <- curl::curl_fetch_memory(url, h)
        total <- sizes[[url]] %||% NA_real_
        whole <- from == 0 && !is.na(total) && to == total - 1
        if (!(r$status_code == 206L || (r$status_code == 200L && whole))) {
            valAbort(
                "range read {from}-{to} of {url} failed (HTTP {r$status_code})",
                "val_input_unavailable"
            )
        }
        if (r$status_code == 206L) {
            cr <- curl::parse_headers_list(r$headers)[["content-range"]] %||% ""
            p <- regmatches(cr, regexec("^bytes ([0-9]+)-([0-9]+)/([0-9]+)$", cr))[[1L]]
            bad_cr <- length(p) != 4L
            if (!bad_cr) {
                bad_cr <- as.numeric(p[[2L]]) != from || as.numeric(p[[3L]]) != to
            }
            if (!bad_cr && !is.na(total)) bad_cr <- as.numeric(p[[4L]]) != total
            if (bad_cr) {
                valAbort(
                    "range read {from}-{to} of {url}: Content-Range is '{cr}'",
                    "val_input_unavailable"
                )
            }
        }
        if (length(r$content) != to - from + 1) {
            valAbort(
                "range read {from}-{to} of {url} returned {length(r$content)} bytes",
                "val_input_unavailable"
            )
        }
        r$content
    }
    list(size = size, get = get)
}

#' Wrap range-read functions with bounded retries and a log line per attempt
#'
#' Each attempt prints `KIT167-RANGE <what> | attempt i of n | ok | bytes | seconds | error` to
#' stderr. After `attempts` failures the read is an instrument failure with no result
#' (`val_input_unavailable`). The back-off is `backoff` seconds, doubled after each failure.
#' @noRd
valRangeRetries <- function(fetch, attempts = 5L, backoff = 5, sleep = Sys.sleep) {
    force(fetch)
    once <- function(what, f) {
        err <- NA_character_
        for (i in seq_len(attempts)) {
            t0 <- Sys.time()
            res <- tryCatch(f(), error = function(e) {
                err <<- conditionMessage(e)
                NULL
            })
            ok <- !is.null(res)
            secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
            nbytes <- if (ok) format(length(res)) else "NA"
            errtxt <- if (ok) "NA" else gsub("[\r\n]+", " ", err)
            line <- sprintf(
                "KIT167-RANGE %s | attempt %d of %d | ok=%s | bytes=%s | seconds=%.1f | error=%s\n",
                what, i, attempts, ok, nbytes, secs, errtxt
            )
            cat(line, file = stderr())
            if (ok) return(res)
            if (i < attempts) sleep(backoff * 2^(i - 1))
        }
        valAbort(
            "range read {what} failed after {attempts} attempts: {err}",
            "val_input_unavailable"
        )
    }
    size <- function(url) {
        once(paste("size", basename(url)), function() {
            z <- fetch$size(url)
            if (is.finite(z)) z else NULL
        })
    }
    get <- function(url, from, to) {
        what <- sprintf("%s %.0f-%.0f", basename(url), from, to)
        once(what, function() fetch$get(url, from, to))
    }
    list(size = size, get = get)
}

#' An unsigned 32-bit number as eight hexadecimal digits
#' @noRd
valHex32 <- function(v) sprintf("%04x%04x", as.integer(v %/% 65536), as.integer(v %% 65536))

#' Read named members of a remote zip by HTTP range requests
#'
#' Reads the end of the zip (end-of-central-directory record, then the central directory) and, for
#' each member, its local header and compressed bytes. The pieces are written at their own offsets
#' into a sparse file of the zip's full size, from which `utils::unzip()` extracts the members. An
#' extraction warning, an extracted size that differs from the central directory's, or an extracted
#' CRC-32 that differs from it is `val_input_unavailable`. Zip64 archives and zip64 entries are
#' refused. Nothing else of the zip is downloaded.
#'
#' @param url https URL of the zip.
#' @param members Member names.
#' @param sparse_path Where to write the sparse reconstruction.
#' @param exdir Where to extract the members.
#' @param fetch `list(size, get)` as [valRecordInputs()]'s `range_fetch`; default curl.
#' @param attempts,backoff Attempts per range read (5 is the rule of use) and the first back-off in
#'   seconds (doubled each time); every attempt is logged ([valRangeRetries()]).
#' @param pause Seconds to wait before each member's read (default 0).
#' @return A list: `zip_bytes`, `entries` (data frame: member, crc32, compressed_bytes,
#'   uncompressed_bytes, method, local_offset), `paths` (the extracted files), `bytes_read`.
#' @noRd
valRangeMembers <- function(
    url, members, sparse_path, exdir, fetch = NULL, attempts = 5L, backoff = 5, pause = 0
) {
    fetch <- valRangeRetries(fetch %||% valCurlRange(), attempts, backoff)
    refuse <- function(msg, .envir = parent.frame()) {
        valAbort(msg, "val_input_unavailable", .envir = .envir)
    }
    size <- fetch$size(url)
    le <- function(x, n) sum(as.numeric(as.integer(x[seq_len(n)])) * 256^(seq_len(n) - 1))
    tail_n <- min(size, 70000)
    tail_from <- size - tail_n
    tail <- fetch$get(url, tail_from, size - 1)
    bytes_read <- length(tail)
    sig <- as.raw(c(0x50, 0x4b, 0x05, 0x06))
    at <- which(vapply(seq_len(length(tail) - 21L), function(i) all(tail[i:(i + 3L)] == sig), NA))
    if (length(at) == 0L) refuse("no end-of-central-directory record in {url}")
    end_at <- at[[length(at)]]
    loc_sig <- as.raw(c(0x50, 0x4b, 0x06, 0x07))
    if (end_at > 20L && all(tail[(end_at - 20L):(end_at - 17L)] == loc_sig)) {
        refuse("{url} is a zip64 archive (zip64 locator)")
    }
    e <- tail[end_at:length(tail)]
    cd_size <- le(e[13:16], 4)
    cd_off <- le(e[17:20], 4)
    if (cd_size == 4294967295 || cd_off == 4294967295 || le(e[11:12], 2) == 65535) {
        refuse("{url} is a zip64 archive")
    }
    cd <- if (cd_off >= tail_from) {
        tail[(cd_off - tail_from + 1):(cd_off - tail_from + cd_size)]
    } else {
        bytes_read <- bytes_read + cd_size
        fetch$get(url, cd_off, cd_off + cd_size - 1)
    }
    entries <- list()
    pos <- 1L
    cd_sig <- as.raw(c(0x50, 0x4b, 0x01, 0x02))
    while (pos + 45L <= length(cd) && all(cd[pos:(pos + 3L)] == cd_sig)) {
        n <- le(cd[(pos + 28L):(pos + 29L)], 2)
        m <- le(cd[(pos + 30L):(pos + 31L)], 2)
        k <- le(cd[(pos + 32L):(pos + 33L)], 2)
        nm <- rawToChar(cd[(pos + 46L):(pos + 45L + n)])
        row <- data.frame(
            member = nm,
            crc32 = valHex32(le(cd[(pos + 16L):(pos + 19L)], 4)),
            compressed_bytes = le(cd[(pos + 20L):(pos + 23L)], 4),
            uncompressed_bytes = le(cd[(pos + 24L):(pos + 27L)], 4),
            method = le(cd[(pos + 10L):(pos + 11L)], 2),
            local_offset = le(cd[(pos + 42L):(pos + 45L)], 4),
            stringsAsFactors = FALSE
        )
        entries[[nm]] <- row
        pos <- pos + 46L + n + m + k
    }
    missing <- setdiff(members, names(entries))
    if (length(missing) > 0L) {
        refuse("{url}: no central-directory entry for {paste(missing, collapse = ', ')}")
    }
    for (nm in members) {
        en <- entries[[nm]]
        if (any(c(en$compressed_bytes, en$uncompressed_bytes, en$local_offset) == 4294967295)) {
            refuse("{url}: {nm} is a zip64 entry")
        }
    }
    dir.create(dirname(sparse_path), recursive = TRUE, showWarnings = FALSE)
    con <- file(sparse_path, "w+b")
    on.exit(close(con), add = TRUE)
    put <- function(offset, bytes) {
        seek(con, offset, rw = "write")
        writeBin(bytes, con)
    }
    seek(con, size - 1, rw = "write")
    writeBin(as.raw(0), con)
    put(tail_from, tail)
    if (cd_off < tail_from) put(cd_off, cd)
    for (nm in members) {
        en <- entries[[nm]]
        if (pause > 0) Sys.sleep(pause)
        lh <- fetch$get(url, en$local_offset, en$local_offset + 29)
        total <- 30 + le(lh[27:28], 2) + le(lh[29:30], 2) + en$compressed_bytes
        put(en$local_offset, fetch$get(url, en$local_offset, en$local_offset + total - 1))
        bytes_read <- bytes_read + total
    }
    flush(con)
    paths <- file.path(exdir, members)
    unlink(paths)
    on_warning <- function(w) {
        refuse("{url}: extraction failed: {conditionMessage(w)}")
    }
    withCallingHandlers(
        utils::unzip(sparse_path, files = members, exdir = exdir),
        warning = on_warning
    )
    for (i in seq_along(members)) {
        en <- entries[[members[[i]]]]
        got_crc <- if (file.exists(paths[[i]])) {
            h <- digest::digest(paths[[i]], algo = "crc32", file = TRUE)
            valHex32(as.numeric(paste0("0x", h)))
        } else {
            NA_character_
        }
        size_ok <- identical(as.numeric(file.size(paths[[i]])), en$uncompressed_bytes)
        if (!size_ok || !identical(got_crc, en$crc32)) {
            nm <- members[[i]]
            refuse("{url}: {nm} extracted with a size or CRC-32 differing from the central dir.")
        }
    }
    list(
        zip_bytes = size, entries = do.call(rbind, unname(entries[members])),
        paths = paths, bytes_read = bytes_read
    )
}

#' One range-recorded draft row (see [valRecordInputs()], `range_members`)
#' @noRd
valRecordRangeRow <- function(r, path, out_dir, dest, range_fetch, backoff = 5, pause = 0) {
    names_m <- trimws(strsplit(r$members, ";", fixed = TRUE)[[1L]])
    if (length(names_m) != 1L) {
        valAbort("{r$role}: a range-recorded row names exactly one member", "val_spec_invalid")
    }
    exdir <- file.path(dest, r$dataset, paste0(r$role, "-members"))
    res <- valRangeMembers(
        r$url, names_m, paste0(path, ".sparse"), exdir, range_fetch, backoff = backoff,
        pause = pause
    )
    mm <- data.frame(
        member = names_m,
        sha256 = vapply(res$paths, valSha256, character(1)),
        bytes = file.size(res$paths),
        crc32 = res$entries$crc32,
        compressed_bytes = res$entries$compressed_bytes,
        local_offset = res$entries$local_offset,
        zip_bytes = res$zip_bytes,
        stringsAsFactors = FALSE
    )
    members_file <- paste0("members-", r$role, ".tsv")
    members_path <- file.path(out_dir, members_file)
    utils::write.table(mm, members_path, sep = "\t", quote = FALSE, row.names = FALSE)
    unlink(paste0(path, ".sparse"))
    note <- paste0(r$source_note, "; range-read member (sha256 is the member's, bytes the zip's)")
    data.frame(
        dataset = r$dataset, role = r$role, file = basename(path), url = r$url,
        accession = "", licence = r$licence, kind = r$kind,
        redistribution = r$redistribution, citation = r$citation, sha256 = mm$sha256[[1L]],
        bytes = format(res$zip_bytes, scientific = FALSE), members = members_file,
        keep_archive = FALSE, optional = FALSE, commit = FALSE,
        retrieved = format(Sys.Date()), source_note = note,
        stringsAsFactors = FALSE
    )
}
