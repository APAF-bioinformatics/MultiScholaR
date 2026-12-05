# KIT-317 0.9.2 re-cut harness (slots S10-harness and S15): helpers sourced by counted.R and by the scripts of this folder.
# Nothing here prints a value, a hash or a count of any cell. Errors are classed and carry no value.
#   F-02       k317SetupCheck()            refuses before the first cell when the cache restore missed (no silent download)
#   8.1 (i)    k317L0Mode(), k317L0Private(), k317L0Guard(), k317L0UnitRows(), k317L0Finish()    L0 export mode and the pre-upload assertion
#   8.1 (d)    k317BlindCompare(), k317BaselineReader()                                          S15 blind-compare
#   7.4        k317CheckBaselineInPlan(), k317CheckRequestBaselines()                            request-generation check
#   S8         k317CheckInputCache()                                                             artifact checker (input-cache.txt)

K317_HARNESS_KIT <- "docs/qa/workflow-execution/kit/kit-317"

k317Halt <- function(class, message) {
    stop(structure(class = c(class, "k317_harness_error", "error", "condition"), list(message = message, call = NULL)))
}

if (!exists("k317CacheStatus", mode = "function")) source(file.path(K317_HARNESS_KIT, "k317-cache-lib.R"))

# ---- F-02: the set-up refusal ---------------------------------------------------------------------------------------------

#' Before the first cell of a counted script. Refuses (classed, no cell runs, no download):
#'  - k317_download_allowed   a request declared K317_ALLOW_DOWNLOAD (counted requests must not)
#'  - k317_cache_absent       the restore missed: env K317_RESTORE_HIT=false, or no COMPLETE marker in the cache folder
#'  - k317_cache_manifest_differs, k317_cache_incomplete   (from k317CacheStatus)
k317SetupCheck <- function(cache = k317CacheDir(), manifest_path = K317_MANIFEST) {
    if (nzchar(Sys.getenv("K317_ALLOW_DOWNLOAD"))) k317Halt("k317_download_allowed", "k317_download_allowed: a counted request must not set K317_ALLOW_DOWNLOAD")
    if (identical(Sys.getenv("K317_RESTORE_HIT"), "false")) k317Halt("k317_cache_absent", "k317_cache_absent: the cache restore missed (K317_RESTORE_HIT=false)")
    tryCatch(k317CacheStatus(cache, manifest_path),
             k317_refusal = function(e) k317Halt(class(e)[[1L]], paste0(class(e)[[1L]], ": ", conditionMessage(e))))
    invisible(TRUE)
}

# ---- 8.1 (i): L0 export mode and the fail-closed assertion -----------------------------------------------------------------

# The allowlist of what may be in a script's output folder (and so in scripts-out). Anything else is a violation.
# At the top of the folder:
K317_L0_ALLOW_ROOT <- c("started.txt", "units-of-request.tsv", "l0-status.tsv", "blind-compare.tsv", "error-class.txt")
# At the top or one folder down (the unit folder):
K317_L0_ALLOW_UNIT <- c("schema-check.tsv")
# `input-cache.txt` is written by the workflow, not by a script, and is checked by k317-check-artifacts.R.
# The request's out_pattern repeats this list as a second filter: (^|/)(schema-check|l0-status|blind-compare)\.tsv$|started\.txt$|units-of-request\.tsv$|error-class\.txt$

k317L0Mode <- function() identical(Sys.getenv("K317_L0"), "1")

#' Where a script's output goes in L0 mode: private, under RUNNER_TEMP/val-private (never uploaded)
k317L0Private <- function(out_public) {
    file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "val-private", "l0-out", gsub("[^A-Za-z0-9_.-]", "_", basename(out_public)))
}

k317L0Allowed <- function(rel) {
    p <- strsplit(rel, "/", fixed = TRUE)[[1L]]
    (length(p) == 1L && p %in% c(K317_L0_ALLOW_ROOT, K317_L0_ALLOW_UNIT)) || (length(p) == 2L && p[[2L]] %in% K317_L0_ALLOW_UNIT)
}

#' Fail closed: any file outside the allowlist in `out` empties `out` and halts (class k317_export_violation; the message holds a count only).
#' The script then exits non-zero, so run-tests records the script as failed and the run is red; what is uploaded is the emptied folder.
k317L0Guard <- function(out) {
    if (!dir.exists(out)) return(invisible(0L))
    files <- list.files(out, recursive = TRUE, all.files = TRUE, include.dirs = FALSE, no.. = TRUE)
    bad <- files[!vapply(files, k317L0Allowed, logical(1L))]
    if (length(bad)) {
        unlink(list.files(out, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)
        k317Halt("k317_export_violation", sprintf("k317_export_violation: %d file(s) outside the L0 allowlist; the output folder was emptied", length(bad)))
    }
    invisible(length(files))
}

k317One <- function(x, default = NA) if (is.null(x) || !length(x)) default else unlist(x)[[1L]]

# The records of 3.1 item 4 whose PRESENCE (never content) the status table reports. Names as the record carries them (top level or ruv_record);
# fixed when KIT-312, 313 and 314 land (slots S1 to S3).
K317_RECORD_FIELDS <- c("ruv_control_count_kept_by_exemption", "protected_kept_sha256", "ruv_controls_removed",
                        "ruv_first_pass_control_share", "ruv_first_pass_control_min", "ruv_design_correlation",
                        "ruv_design_correlation_bound", "ruv_design_correlation_outcome", "ruv_design_correlation_domain",
                        "ruv_batch_column", "ruv_batch_levels")

k317RecField <- function(r, name) {
    v <- r[[name]]
    if (is.null(v)) v <- r$ruv_record[[name]]
    v
}

k317Flat <- function(v) if (is.null(v) || !length(v)) "" else paste(as.character(unlist(v)), collapse = ";")

#' The supplied check of 1.4, (a) and (b), on the row identifiers of two pre-RUV matrices.
#' (a) the non-control rows of the supplied cell equal those of `none`; (b) the extra rows are exactly `n_exempt` controls.
k317SuppliedChecks <- function(none_ids, sup_ids, controls, n_exempt) {
    a <- setequal(setdiff(sup_ids, controls), setdiff(none_ids, controls))
    extra <- setdiff(sup_ids, none_ids)
    b <- !is.na(n_exempt) && all(extra %in% controls) && length(extra) == as.integer(n_exempt)
    c(a = isTRUE(a), b = isTRUE(b))
}

k317ReadIds <- function(path) {
    if (!file.exists(path)) return(NULL)
    utils::read.delim(path, colClasses = "character", na.strings = character(), quote = "", comment.char = "", check.names = FALSE)[[1L]]
}

k317DaCountsOf <- function(run, rec_out, cells_work) {
    for (f in c(file.path(rec_out, run, "da-counts.tsv"), file.path(cells_work, run, "private", "da-counts.tsv"))) {
        if (file.exists(f)) {
            d <- utils::read.delim(f, colClasses = "character", na.strings = character(), quote = "")
            if (all(c("assay", "contrast", "significant") %in% names(d))) {
                v <- paste0(d$assay, ":", d$contrast, "=", d$significant)
                return(paste(sort(v), collapse = ";"))
            }
        }
    }
    ""
}

#' One unit's rows, from the unit's private records: the status rows (exported) and the identity rows (private, for blind-compare).
#' `unit_out` is the unit's private folder (records/, cells.tsv, controls-record.tsv ...); `cells_work` the private cell folders.
k317L0UnitRows <- function(unit_out, cells_work) {
    rec_out <- file.path(unit_out, "records")
    files <- list.files(rec_out, "^record[.]json$", recursive = TRUE, full.names = TRUE)
    recs <- lapply(files, jsonlite::read_json, simplifyVector = FALSE)
    cells <- if (file.exists(file.path(unit_out, "cells.tsv"))) utils::read.delim(file.path(unit_out, "cells.tsv"), colClasses = "character", na.strings = character(), quote = "") else NULL
    key_of <- function(r) paste(k317One(r$set, ""), k317One(r$unit, ""), k317One(r$route, ""), k317One(r$option, ""), k317One(r$variant, "N1"), k317One(r$design, "A"), sep = "|")
    ctl_rec <- file.path(unit_out, "controls-record.tsv")
    n_matched <- if (file.exists(ctl_rec)) as.character(utils::read.delim(ctl_rec, colClasses = "character", quote = "")$matched[[1L]]) else ""
    ctl_un <- file.path(unit_out, "controls-unmatched.tsv")
    n_unmatched <- if (file.exists(ctl_un)) as.character(sum(!is.na(utils::read.delim(ctl_un, colClasses = "character", quote = "")$unmatched))) else ""
    ctl_list <- { f <- file.path(unit_out, "controls-list.txt"); if (file.exists(f)) readLines(f, warn = FALSE) else NULL }   # copied here by counted.R at the end of the unit
    by_key <- list()
    status <- lapply(recs, function(r) {
        run <- as.character(k317One(r$run, ""))
        unit <- as.character(k317One(r$unit, ""))
        opt <- as.character(k317One(r$option, ""))
        sa <- sb <- ""
        if (identical(opt, "supplied_controls") && identical(as.character(k317One(r$induced, "")), "")) {
            none_run <- sub("@supplied_controls", "@none", run, fixed = TRUE)
            ni <- k317ReadIds(file.path(cells_work, none_run, "matrix_pre_ruv.tsv"))
            si <- k317ReadIds(file.path(cells_work, run, "matrix_pre_ruv.tsv"))
            if (!is.null(ni) && !is.null(si) && !is.null(ctl_list)) {
                ck <- k317SuppliedChecks(ni, si, ctl_list, suppressWarnings(as.integer(k317One(k317RecField(r, "ruv_control_count_kept_by_exemption"), NA))))
                sa <- as.character(ck[["a"]]); sb <- as.character(ck[["b"]])
            }
        }
        present <- vapply(K317_RECORD_FIELDS, function(f) !is.null(k317RecField(r, f)), logical(1L))
        row <- data.frame(cell_key = key_of(r), outcome = as.character(k317One(r$outcome, "")), refusal_class = sub("^NA$", "", as.character(k317One(r$refusal_class, ""))),
                          inestimable_pairs = if (grepl("^(qpair|lipid_s3)", unit)) k317Flat(k317RecField(r, "inestimable_pairs")) else "",
                          ruv_batch_column = k317Flat(k317RecField(r, "ruv_batch_column")), ruv_batch_levels = k317Flat(k317RecField(r, "ruv_batch_levels")),
                          stringsAsFactors = FALSE)
        for (f in K317_RECORD_FIELDS) row[[paste0("has_", f)]] <- as.character(present[[f]])
        row$supplied_check_a <- sa; row$supplied_check_b <- sb
        row
    })
    status <- if (length(status)) do.call(rbind, status) else NULL
    # a cell with no record at all (the process died): status failed, from cells.tsv
    if (!is.null(cells) && "cell" %in% names(cells)) {
        have <- vapply(recs, function(r) as.character(k317One(r$run, "")), "")
        lost <- cells[!(cells$cell %in% have), , drop = FALSE]
        if (nrow(lost)) {
            blank <- if (!is.null(status)) status[0, , drop = FALSE] else NULL
            add <- do.call(rbind, lapply(lost$cell, function(cl) {
                row <- if (!is.null(status)) status[1, , drop = FALSE] else data.frame(cell_key = "", outcome = "", stringsAsFactors = FALSE)
                row[1, ] <- ""; row$cell_key <- cl; row$outcome <- "failed"; row
            }))
            status <- if (is.null(status)) add else rbind(status, add)
        }
    }
    ident <- lapply(recs, function(r) {
        run <- as.character(k317One(r$run, ""))
        parts <- r$pre_ruv$parts
        sup <- identical(as.character(k317One(r$option, "")), "supplied_controls") && identical(as.character(k317One(r$induced, "")), "")
        data.frame(cell_key = key_of(r), run = run, fingerprint = as.character(k317One(r$pre_ruv$sha256, "")),
                   matrix_pre_ruv_sha256 = as.character(k317One(r$matrix_pre_ruv_sha256, "")),
                   call_counts = k317DaCountsOf(run, rec_out, cells_work),
                   parts = if (length(parts)) paste(paste0(names(parts), "=", vapply(parts, function(x) paste(unlist(x), collapse = ","), "")), collapse = ";") else "",
                   n_controls_matched = if (sup) n_matched else "", n_controls_unmatched = if (sup) n_unmatched else "", stringsAsFactors = FALSE)
    })
    list(status = status, identity = if (length(ident)) do.call(rbind, ident) else NULL)
}

k317WriteTsv <- function(df, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
    invisible(path)
}

#' The private identity file the blind-compare script reads (shared by every script of the job; rows are unique by cell_key)
k317L0IdentityPath <- function() file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "val-private", "l0-identity.tsv")

#' End of a counted script in L0 mode (success or failure). Merges the unit rows, writes the allowlisted files to `out_public`,
#' appends the private identity file, then runs the guard on `out_public`. Never writes a record, hash, count or console line there.
k317L0Finish <- function(out_private, out_public, failed = FALSE, error_class = "") {
    dir.create(out_public, recursive = TRUE, showWarnings = FALSE)
    if (!is.null(out_private) && dir.exists(out_private)) {
        for (f in c("started.txt", "units-of-request.tsv")) if (file.exists(file.path(out_private, f))) file.copy(file.path(out_private, f), file.path(out_public, f), overwrite = TRUE)
        units <- list.dirs(out_private, recursive = FALSE, full.names = TRUE)
        st <- list(); id <- list()
        cells_work <- file.path(dirname(dirname(out_private)), "cells")
        for (u in units) {
            sc <- file.path(u, "schema-check.tsv")
            if (file.exists(sc)) { dir.create(file.path(out_public, basename(u)), showWarnings = FALSE); file.copy(sc, file.path(out_public, basename(u), "schema-check.tsv"), overwrite = TRUE) }
            rows <- tryCatch(k317L0UnitRows(u, cells_work), error = function(e) NULL)
            if (!is.null(rows)) { st[[length(st) + 1L]] <- rows$status; id[[length(id) + 1L]] <- rows$identity }
        }
        st <- Filter(Negate(is.null), st); id <- Filter(Negate(is.null), id)
        if (length(st)) {
            cols <- Reduce(union, lapply(st, names))
            st <- lapply(st, function(d) { for (m in setdiff(cols, names(d))) d[[m]] <- ""; d[, cols, drop = FALSE] })
            k317WriteTsv(do.call(rbind, st), file.path(out_public, "l0-status.tsv"))
        }
        if (length(id)) {
            ip <- k317L0IdentityPath()
            new <- do.call(rbind, id)
            old <- if (file.exists(ip)) utils::read.delim(ip, colClasses = "character", na.strings = character(), quote = "") else NULL
            k317WriteTsv(if (is.null(old)) new else rbind(old[!(old$cell_key %in% new$cell_key), , drop = FALSE], new), ip)
        }
    }
    if (failed) writeLines(if (nzchar(error_class)) error_class else "script_error", file.path(out_public, "error-class.txt"))
    k317L0Guard(out_public)
}

# ---- 8.1 (d): blind-compare (S15) -----------------------------------------------------------------------------------------

K317_BC_FIELDS <- c("fingerprint", "matrix_pre_ruv", "call_counts", "controls_matched")

k317Sha256File <- function(path) digest::digest(file = path, algo = "sha256")

#' Reads the committed 0.9.1 baseline folder and checks every file it uses against the folder's manifest.tsv.
#' `root`: a directory, or "git:<ref>:<folder in the repository>" (read with `git show`, for a runner with fetch_refs).
#' The manifest itself must hash to `manifest_sha256` (pinned with the script). Returns a function(rel) -> character lines, or NULL when absent.
k317BaselineReader <- function(root, manifest_sha256) {
    git <- startsWith(root, "git:")
    if (git) { spec <- strsplit(sub("^git:", "", root), ":", fixed = TRUE)[[1L]]; if (length(spec) != 2L) k317Halt("k317_baseline_unreadable", "k317_baseline_unreadable: git root is git:<ref>:<folder>") }
    fetch <- function(rel) {
        tmp <- tempfile("k317bl")
        if (git) {
            st <- suppressWarnings(system2("git", c("show", shQuote(paste0(spec[[1L]], ":", spec[[2L]], "/", rel))), stdout = tmp, stderr = FALSE))
            if (!identical(as.integer(st), 0L)) { unlink(tmp); return(NULL) }
        } else {
            p <- file.path(root, rel)
            if (!file.exists(p)) return(NULL)
            file.copy(p, tmp)
        }
        tmp
    }
    mf <- fetch("manifest.tsv")
    if (is.null(mf)) k317Halt("k317_baseline_unreadable", "k317_baseline_unreadable: manifest.tsv is not in the baseline folder")
    if (!identical(k317Sha256File(mf), manifest_sha256)) k317Halt("k317_baseline_manifest_differs", "k317_baseline_manifest_differs: manifest.tsv is not the pinned one")
    man <- utils::read.delim(mf, colClasses = "character", na.strings = character(), quote = "")
    function(rel) {
        f <- fetch(rel)
        if (is.null(f)) return(NULL)
        on.exit(unlink(f))
        i <- which(endsWith(man$dest_path, paste0("/", rel)))
        if (length(i) != 1L) k317Halt("k317_baseline_file_unlisted", "k317_baseline_file_unlisted: a baseline file is not (or twice) in the manifest")
        if (!identical(k317Sha256File(f), man$sha256[[i]])) k317Halt("k317_baseline_hash_mismatch", "k317_baseline_hash_mismatch: a baseline file differs from the manifest")
        readLines(f, warn = FALSE)
    }
}

k317ReadTsvLines <- function(lines) {
    if (is.null(lines) || !length(lines)) return(NULL)
    utils::read.delim(text = lines, colClasses = "character", na.strings = character(), quote = "", comment.char = "", check.names = FALSE)
}

#' The 0.9.1 identity record of one cell: ref_key = "<run id>/<script>/<unit>#<run name>"; fields as the l0-identity columns
k317BaselineRecord <- function(reader, ref_key) {
    kk <- strsplit(ref_key, "#", fixed = TRUE)[[1L]]
    if (length(kk) != 2L) return(NULL)
    dir <- kk[[1L]]; run <- kk[[2L]]
    rs <- k317ReadTsvLines(reader(file.path(dir, "records-summary.tsv")))
    if (is.null(rs) || !run %in% rs$run) return(NULL)
    rs <- rs[rs$run == run, , drop = FALSE][1L, ]
    pp <- k317ReadTsvLines(reader(file.path(dir, "pre-ruv-parts.tsv")))
    da <- k317ReadTsvLines(reader(file.path(dir, "da-counts.tsv")))
    cr <- k317ReadTsvLines(reader(file.path(dir, "controls-record.tsv")))
    list(fingerprint = rs$pre_sha256, matrix_pre_ruv = rs$matrix_pre_sha256,
         call_counts = if (!is.null(da) && any(da$run == run)) { d <- da[da$run == run, ]; paste(sort(paste0(d$assay, ":", d$contrast, "=", d$significant)), collapse = ";") } else "",
         parts = if (!is.null(pp) && any(pp$run == run)) { d <- pp[pp$run == run, ]; paste0(d$part, "=", d$sha256) } else character(),
         controls_matched = if (!is.null(cr) && nrow(cr)) cr$matched[[1L]] else "")
}

k317PartsOf <- function(s) {
    if (is.null(s) || length(s) == 0L || !nzchar(paste(s, collapse = ""))) return(NULL)
    x <- if (length(s) == 1L) strsplit(s, ";", fixed = TRUE)[[1L]] else s
    stats::setNames(sub("^[^=]*=", "", x), sub("=.*$", "", x))
}

k317L0Record <- function(l0, key) {
    i <- which(l0$cell_key == key)
    if (length(i) != 1L) return(NULL)
    r <- l0[i, ]
    list(fingerprint = r$fingerprint, matrix_pre_ruv = r$matrix_pre_ruv_sha256, call_counts = r$call_counts,
         parts = if (nzchar(r$parts)) strsplit(r$parts, ";", fixed = TRUE)[[1L]] else character(), controls_matched = r$n_controls_matched)
}

#' blind-compare. `l0` is l0-identity.tsv as a data frame; `map` is l0-map.tsv (pair_id, kind, l0_key, ref_key, fields);
#' kind "baseline": ref_key names a 0.9.1 cell (`reader` is k317BaselineReader's function); kind "within": ref_key is another L0 cell key.
#' Returns the rows of blind-compare.tsv (pair_id, field, result, parts_differing). No value, hash or count is returned.
k317BlindCompare <- function(l0, map, reader = NULL) {
    need <- c("pair_id", "kind", "l0_key", "ref_key", "fields")
    if (!all(need %in% names(map))) k317Halt("k317_map_columns", "k317_map_columns: l0-map.tsv lacks a required column")
    rows <- list()
    for (i in seq_len(nrow(map))) {
        a <- k317L0Record(l0, map$l0_key[[i]])
        b <- if (identical(map$kind[[i]], "baseline")) { if (is.null(reader)) k317Halt("k317_baseline_unreadable", "k317_baseline_unreadable: no baseline reader"); k317BaselineRecord(reader, map$ref_key[[i]]) } else if (identical(map$kind[[i]], "within")) k317L0Record(l0, map$ref_key[[i]]) else k317Halt("k317_map_kind", "k317_map_kind: kind must be baseline or within")
        fields <- trimws(strsplit(map$fields[[i]], ";", fixed = TRUE)[[1L]])
        if (!all(fields %in% K317_BC_FIELDS)) k317Halt("k317_map_field", "k317_map_field: a field of l0-map.tsv is not one of the four")
        for (f in fields) {
            va <- if (is.null(a)) "" else as.character(a[[f]]); vb <- if (is.null(b)) "" else as.character(b[[f]])
            va <- if (length(va)) va[[1L]] else ""; vb <- if (length(vb)) vb[[1L]] else ""
            if (!nzchar(va) || is.na(va) || !nzchar(vb) || is.na(vb)) { res <- "missing"; pd <- "" }
            else if (identical(va, vb)) { res <- "equal"; pd <- "" }
            else {
                res <- "not equal"; pd <- ""
                if (identical(f, "fingerprint")) {
                    pa <- k317PartsOf(a$parts); pb <- k317PartsOf(b$parts)
                    if (!is.null(pa) && !is.null(pb)) {
                        nm <- union(names(pa), names(pb))
                        diff <- nm[vapply(nm, function(n) !identical(unname(pa[n]), unname(pb[n])) || !(n %in% names(pa)) || !(n %in% names(pb)), logical(1L))]
                        pd <- paste(sort(diff), collapse = ";")
                    }
                }
            }
            rows[[length(rows) + 1L]] <- data.frame(pair_id = map$pair_id[[i]], field = f, result = res, parts_differing = pd, stringsAsFactors = FALSE)
        }
    }
    if (length(rows)) do.call(rbind, rows) else data.frame(pair_id = character(), field = character(), result = character(), parts_differing = character())
}

#' The count line of blind-compare.tsv. A row is one pair and field; n_pairs is the number of rows.
k317BlindCountLine <- function(res) sprintf("n_pairs=%d n_equal=%d n_not_equal=%d n_missing=%d", nrow(res), sum(res$result == "equal"), sum(res$result == "not equal"), sum(res$result == "missing"))

#' Write blind-compare.tsv: the rows, then the one count line.
k317WriteBlind <- function(res, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    con <- file(path, "w"); on.exit(close(con))
    writeLines(paste(names(res), collapse = "\t"), con)
    if (nrow(res)) writeLines(apply(res, 1L, paste, collapse = "\t"), con)
    writeLines(k317BlindCountLine(res), con)
    invisible(path)
}

# ---- 7.4: request-generation check: every option cell's baseline `none` is in the same generated plan -----------------------

#' The cell plan (plan-format.md): columns run, option, baseline_run, and set, unit, variant, design (blank = N1 and A).
#' Refuses (k317_baseline_not_in_plan) when an option cell's baseline_run is blank, NA, not a run of the plan, or not the `none` cell of the
#' same set, unit, variant and design. The message names the cells (run names are not values) and counts only otherwise.
k317CheckBaselineInPlan <- function(plan) {
    for (nm in c("run", "option", "baseline_run")) if (!nm %in% names(plan)) k317Halt("k317_plan_columns", paste0("k317_plan_columns: the plan lacks ", nm))
    blank <- function(x) is.na(x) | !nzchar(as.character(x))
    key <- function(d) paste(if ("set" %in% names(d)) d$set else "", if ("unit" %in% names(d)) d$unit else "", if ("variant" %in% names(d)) d$variant else "", if ("design" %in% names(d)) d$design else "", sep = "|")
    bad <- blank(plan$baseline_run) | !(plan$baseline_run %in% plan$run)
    i <- match(plan$baseline_run, plan$run)
    wrong <- !bad & !(plan$option[i] %in% "none" & key(plan) == key(plan)[i])
    bad <- bad | wrong
    if (any(bad)) k317Halt("k317_baseline_not_in_plan", sprintf("k317_baseline_not_in_plan: %d cell(s) have no `none` baseline of the same set, unit, variant and design in the plan: %s",
                                                              sum(bad), paste(utils::head(plan$run[bad], 5L), collapse = ", ")))
    invisible(TRUE)
}

# Option groups a request token declares; each group is one (variant, design) and needs its own `none`. `opts` (N1, design A) always gets `none`
# from counted.R; every other token is a list of options of its own group (n2 = N2, designb = design B, bd = design BD, bdn2 = BD under N2).
K317_GROUP_TOKENS <- c("n2", "designb", "bd", "bdn2")

#' The groups of one script's `only` token: a named list group -> options (`none` added for `opts`)
k317TokenGroups <- function(only) {
    tok <- strsplit(only, ";", fixed = TRUE)[[1L]]
    val <- function(key) { t <- tok[startsWith(tok, paste0(key, "="))]; if (length(t)) strsplit(sub("^[a-z0-9]+=", "", t[[1L]]), ",", fixed = TRUE)[[1L]] else character() }
    g <- list()
    o <- val("opts")
    if (length(o)) g[["opts"]] <- union(setdiff(o, "supplied_controls"), "none")
    for (k in K317_GROUP_TOKENS) if (length(val(k))) g[[k]] <- val(k)
    g
}

#' One request JSON (a list from jsonlite): every counted.R script's groups must hold `none`; supplied_controls in a group needs it too.
#' Refuses with k317_baseline_not_in_plan naming the script index and group.
k317CheckRequestBaselines <- function(req) {
    bad <- character()
    for (i in seq_along(req$scripts)) {
        s <- req$scripts[[i]]
        if (!grepl("counted[.]R$", s$path)) next
        args <- unlist(s$args)
        if (length(args) < 7L) next
        for (g in names(gr <- k317TokenGroups(args[[7L]]))) if (!"none" %in% gr[[g]]) bad <- c(bad, sprintf("script %d group %s", i, g))
    }
    if (length(bad)) k317Halt("k317_baseline_not_in_plan", sprintf("k317_baseline_not_in_plan: no baseline `none` in the generated plan of %s", paste(bad, collapse = "; ")))
    invisible(TRUE)
}

# ---- S8: the artifact checker -----------------------------------------------------------------------------------------------

#' The checks on one job's input-cache.txt (character lines, or NULL when the file is absent) against the manifest.
#' Returns check, ok. A missing file fails every check.
k317CheckInputCache <- function(lines, manifest_path) {
    chk <- c("input-cache.txt present", "restore_hit=true", "will_save=false", "save_refused=none", "blob count equals the manifest", "bytes equal the manifest", "marker manifest hash equals the manifest")
    if (is.null(lines)) return(data.frame(check = chk, ok = FALSE, stringsAsFactors = FALSE))
    kv <- function(k) { x <- sub(paste0("^", k, "="), "", grep(paste0("^", k, "="), lines, value = TRUE)); if (length(x)) x[[1L]] else NA_character_ }
    m <- k317ReadManifest(manifest_path)
    b <- k317Blobs(m)
    ok <- c(TRUE, identical(kv("restore_hit"), "true"), identical(kv("will_save"), "false"), identical(kv("save_refused"), "none"),
            identical(kv("blobs"), as.character(nrow(b))), { v <- kv("bytes"); isTRUE(suppressWarnings(as.numeric(v)) == sum(b$bytes)) || identical(v, sprintf("%.6g", sum(b$bytes))) },   # the workflow's awk may print a large sum in %.6g
            identical(kv("marker_manifest_sha256"), k317Sha256(manifest_path)))
    data.frame(check = chk, ok = ok, stringsAsFactors = FALSE)
}
