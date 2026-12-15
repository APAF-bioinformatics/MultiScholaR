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
#'  - k317_cache_absent       the restore missed: no COMPLETE marker in the cache folder (the workflow passes no hit flag; the marker is the proxy)
#'  - k317_cache_manifest_differs, k317_cache_incomplete   (from k317CacheStatus)
k317SetupCheck <- function(cache = k317CacheDir(), manifest_path = K317_MANIFEST) {
    if (nzchar(Sys.getenv("K317_ALLOW_DOWNLOAD"))) k317Halt("k317_download_allowed", "k317_download_allowed: a counted request must not set K317_ALLOW_DOWNLOAD")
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

# P-01: no count of any kind leaves in an exported table. A numeric column is allowed only if it is one of these status or count-of-checks fields
# (`ruv_batch_levels` and `inestimable_pairs` are named in 8.1 (c); `n_checks` and `n_not_ok` count checks, not rows or features).
K317_L0_NUMERIC_OK <- c("ruv_batch_levels", "inestimable_pairs", "n_checks", "n_not_ok")

k317IsNumericCol <- function(x) { x <- as.character(x); x <- x[!is.na(x) & nzchar(x) & !(x %in% c("NA", "NaN", "Inf", "-Inf"))]; length(x) > 0L && all(grepl("^-?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$", x)) }      # Q-01: the scorer's text NA is missing, not a value

K317_L0_NEVER <- c("n_rows", "n_bad")      # row counts and truth-coverage counts: dropped by name in L0 (Q-01)

#' The exported form of a table: every numeric column outside the allowlist is dropped, `n_rows` and `n_bad` always, and every digit of a `status` column is masked as `#` (Q-01).
k317L0Sanitise <- function(df) {
    keep <- vapply(names(df), function(n) !(n %in% K317_L0_NEVER) && (n %in% K317_L0_NUMERIC_OK || !k317IsNumericCol(df[[n]])), logical(1L))
    df <- df[, keep, drop = FALSE]
    if ("status" %in% names(df)) df$status <- gsub("[0-9]", "#", as.character(df$status))
    df
}

#' The content check of the guard: a tsv in the export that holds a numeric column outside the allowlist (an `n_rows` or `n_bad` column, or a digit in a `status` column) is a violation.
#' blind-compare.tsv is exempt: its fixed contract (8.1 (d)) ends in the one count line.
k317L0ContentBad <- function(path) {
    if (!grepl("[.]tsv$", path) || identical(basename(path), "blind-compare.tsv")) return(FALSE)
    d <- tryCatch(utils::read.delim(path, colClasses = "character", na.strings = character(), quote = "", comment.char = "", check.names = FALSE), error = function(e) NULL)
    if (is.null(d)) return(TRUE)
    any(vapply(names(d), function(n) n %in% K317_L0_NEVER || (!(n %in% K317_L0_NUMERIC_OK) && k317IsNumericCol(d[[n]])) || (identical(n, "status") && any(grepl("[0-9]", d[[n]]))), logical(1L)))
}

#' Copies a table to the export through the sanitiser
k317L0ExportTable <- function(from, to) {
    d <- utils::read.delim(from, colClasses = "character", na.strings = character(), quote = "", comment.char = "", check.names = FALSE)
    dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(k317L0Sanitise(d), to, sep = "\t", quote = FALSE, row.names = FALSE)
}

#' Fail closed: any file outside the allowlist in `out` empties `out` and halts (class k317_export_violation; the message holds a count only).
#' The script then exits non-zero, so run-tests records the script as failed and the run is red; what is uploaded is the emptied folder.
k317L0Guard <- function(out) {
    if (!dir.exists(out)) return(invisible(0L))
    files <- list.files(out, recursive = TRUE, all.files = TRUE, include.dirs = FALSE, no.. = TRUE)
    bad <- files[!vapply(files, k317L0Allowed, logical(1L))]
    bad <- c(bad, files[!(files %in% bad) & vapply(files, function(f) k317L0ContentBad(file.path(out, f)), logical(1L))])
    if (length(bad)) {
        unlink(list.files(out, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)
        k317Halt("k317_export_violation", sprintf("k317_export_violation: %d file(s) outside the L0 allowlist; the output folder was emptied", length(bad)))
    }
    invisible(length(files))
}

k317One <- function(x, default = NA) if (is.null(x) || !length(x)) default else unlist(x)[[1L]]

# The records of 3.1 item 4 whose PRESENCE (never content) the status table reports. Names as the app's analysis record writes them in the
# outcomes of its steps (KIT-312: R/utils_workflow_analysis_record.R and R/func_general_ruv_factor_count.R on v0.9-staging; KIT-313: branch kit-313
# e6e1cbad; KIT-314: branch kit-314). The runner's own `ruv_record` does not carry them: the cell writes the app's record as
# records/<run>/analysis-record.json (k295Hook), and that file is what is read.
K317_RECORD_FIELDS <- c("ruv_control_count_kept_by_exemption", "protected_kept_sha256", "ruv_controls_removed", "ruv_controls_removed_sha256",
                        "ruv_first_pass_control_share", "ruv_first_pass_control_min", "ruv_first_pass_estimator",
                        "ruv_design_correlation", "ruv_design_correlation_bound", "ruv_design_correlation_outcome",
                        "ruv_design_correlation_warning_domain", "ruv_design_correlation_refusal_domain",
                        "ruv_batch_column", "ruv_batch_levels")

#' A field of a cell: the last step of the app's analysis record `arec` that holds it (steps[].outcomes), then the record's top level,
#' then the runner's record `r` (top level, then ruv_record). NULL when absent.
k317RecField <- function(r, name, arec = NULL) {
    if (!is.null(arec)) {
        for (st in rev(arec$steps)) { v <- st$outcomes[[name]]; if (!is.null(v)) return(v) }
        if (!is.null(arec[[name]])) return(arec[[name]])
    }
    v <- r[[name]]
    if (is.null(v)) v <- r$ruv_record[[name]]
    v
}

#' S3 / predictions-092 section 7: the five design-correlation names of lipidomics and metabolomics reach the step's outcomes as `<field>_per_assay`
#' (a list by assay: present when every assay of the step has a non-NULL entry); their `ruv_first_pass_estimator` is not written to the outcomes at
#' b51b7ba1, so it is labelled `not_written`, which is neither present nor missing.
K317_PER_ASSAY_FIELDS <- c("ruv_design_correlation", "ruv_design_correlation_bound", "ruv_design_correlation_outcome", "ruv_design_correlation_warning_domain", "ruv_design_correlation_refusal_domain")
K317_PER_ASSAY_ROUTES <- c("lipid_canonical", "metab_lc")

#' Is the key `name` written in the cell's record (any value, a JSON null included)? `k317RecField` cannot tell a null from an absent key.
k317RecKey <- function(r, name, arec = NULL) {
    if (!is.null(arec)) {
        for (st in arec$steps) if (name %in% names(st$outcomes)) return(TRUE)
        if (name %in% names(arec)) return(TRUE)
    }
    name %in% names(r) || name %in% names(r$ruv_record)
}

#' "TRUE", "FALSE", "none_kept" or "not_written" for one field of one cell (presence only, never content). `none_kept` is the landed writer's form for a
#' filter that kept no supplied control: `protected_kept_sha256` is written as NA (`qcKeptByExemptionOutcomes`, R/func_general_ruv_factor_count.R:827-832 on
#' v0.9-staging 0ff3ca69d), which the record carries as a null; the key is there, so the field is written, not absent (U-06).
k317FieldState <- function(r, f, ar = NULL) {
    route <- as.character(k317One(r$route, ""))
    if (!is.null(k317RecField(r, f, ar))) return("TRUE")
    if (identical(f, "protected_kept_sha256") && k317RecKey(r, f, ar)) return("none_kept")
    if (route %in% K317_PER_ASSAY_ROUTES) {
        if (identical(f, "ruv_first_pass_estimator")) return("not_written")
        if (f %in% K317_PER_ASSAY_FIELDS) { v <- k317RecField(r, paste0(f, "_per_assay"), ar); return(as.character(is.list(v) && length(v) > 0L && !any(vapply(v, is.null, NA)))) }
    }
    "FALSE"
}

#' The fields an option writes (S3, predictions-092 section 7 rule 2): the eight KIT-313 names for `first_pass_nulls`; the KIT-312 names for
#' `supplied_controls` (`protected_kept_sha256` is required whenever a list was held, and `none_kept` satisfies it; the exemption count only where the held
#' list kept a control the filters would remove: `extra_kept`; the landed writer cited at `k317FieldState`); the two KIT-314 names for the batch options.
#' NULL for any other option (record_fields_all_present reads `not_applicable`).
k317RequiredFields <- function(option, extra_kept = FALSE) {
    switch(option,
        first_pass_nulls = c("ruv_first_pass_control_share", "ruv_first_pass_control_min", "ruv_first_pass_estimator", K317_PER_ASSAY_FIELDS),
        supplied_controls = c("protected_kept_sha256", "ruv_controls_removed", "ruv_controls_removed_sha256", if (isTRUE(extra_kept)) "ruv_control_count_kept_by_exemption"),
        batch_in_model = , groups_all_features_batch = c("ruv_batch_column", "ruv_batch_levels"),
        NULL)
}

#' record_fields_all_present of one cell: over the fields its option writes; `not_written` fields are left out of the count.
k317AllPresent <- function(option, state, extra_kept = FALSE) {
    req <- k317RequiredFields(option, extra_kept)
    if (is.null(req)) return("not_applicable")
    x <- state[req]; x <- x[x != "not_written"]
    as.character(all(x %in% c("TRUE", "none_kept")))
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

#' KIT-317 amendment (R-01): the found count of a supplied cell against the count it should have. The listed entries minus the entries the
#' record says it could not match (its not-found reasons when the clean-up map was in force, else its unmatched entries). A list the harness
#' builds from the import identifiers can never be "in a group only" or "not in the table", so those two reasons must read 0.
#' `reasons_required`: a route that rewrites keys (Cox) must carry the reasons; their absence means the app does not carry the list through
#' the clean-up, and the cell check fails. A reason name outside the five of KIT-322 (or a reasons object without names) fails the check:
#' a renamed class must never disable the zero rule silently. Every input is read with a length guard (a failed or refused cell has none).
K317_REASON_NAMES <- c("removed_by_a_step", "in_a_group_only", "merged_not_all_listed", "dropped_by_cleanup", "not_in_table")
K317_REASONS_NEVER <- c("in_a_group_only", "not_in_table")
k317Int1 <- function(x) if (length(x) != 1L) NA_integer_ else suppressWarnings(as.integer(x))
k317ExpectedFound <- function(listed, unmatched = NA_integer_, reasons = NULL) {
    listed <- k317Int1(listed); unmatched <- k317Int1(unmatched)
    if (length(reasons)) {
        r <- unlist(reasons)
        nm <- names(r); if (is.null(nm)) nm <- rep("", length(r))
        unknown <- unique(nm[!(nm %in% K317_REASON_NAMES)])
        v <- suppressWarnings(as.integer(r))
        return(list(expected = if (length(unknown) || anyNA(v)) NA_integer_ else listed - sum(v), basis = "reasons", unknown = unknown,
                    never_seen = sum(v[nm %in% K317_REASONS_NEVER], na.rm = TRUE)))
    }
    if (!is.na(unmatched) && !is.na(listed)) return(list(expected = listed - unmatched, basis = "unmatched", unknown = character(), never_seen = 0L))
    list(expected = NA_integer_, basis = "not recorded", unknown = character(), never_seen = 0L)
}
k317FoundCheck <- function(listed, found, unmatched = NA_integer_, reasons = NULL, reasons_required = FALSE) {
    listed <- k317Int1(listed); found <- k317Int1(found)
    if (is.na(found)) return(NA)
    if (isTRUE(reasons_required) && !length(reasons)) return(FALSE)
    e <- k317ExpectedFound(listed, unmatched, reasons)
    if (length(e$unknown) || (identical(e$basis, "reasons") && is.na(e$expected))) return(FALSE)      # an unreadable reasons object is a failed check, not a skipped one
    if (is.na(e$expected)) return(if (!is.na(listed) && identical(found, listed)) TRUE else NA)      # nothing unmatched recorded: found must be the listed count
    identical(found, e$expected) && e$never_seen == 0L
}
#' C5 (VAL-699 M8): the count kept by exemption equals the protected_kept of the LAST protected filter (not the sum of the filters').
k317KeptCheck <- function(kept, last_protected_kept) {
    kept <- k317Int1(kept); last <- k317Int1(last_protected_kept)
    if (is.na(kept) || is.na(last)) return(NA)
    identical(kept, last)
}

#' The controls_check of one supplied cell (as read back from record.json, `simplifyVector = FALSE`) as integers; absent fields are integer(0).
k317ControlsPair <- function(cc) {
    as_int <- function(x) suppressWarnings(as.integer(as.character(x)))
    list(runner = as_int(cc$runner_listed), app = as_int(cc$app_listed), found = as_int(cc$app_found), unmatched = as_int(cc$app_unmatched),
         reasons = cc$app_reasons, left_out_merged = as_int(cc$app_left_out_merged), left_out_were_controls = as_int(cc$app_left_out_were_controls),
         kept = as_int(cc$app_kept_by_exemption), last_kept = as_int(cc$app_last_protected_kept))
}

#' KIT-317 amendment (R-02): the species table of a data set for the truth tables, from the key state the loader returns. The Cox state
#' (kit-161 `buildKeyState`) is `list(dataset, classes, index, accessions)` with the species as a column of `classes`; the kit-160 state has a
#' `species` element. The Cox loader takes the data set; the others take the data directory only. For a unit whose declared reading needs the
#' species (Cox, `k295FrameRules`) a failure, a state without a key/species table, or a table without a "human" value stops the unit's scorer
#' wiring, which writes scorer-error.txt. For any other unit it returns NULL and the error text.
k317SpeciesOf <- function(state) {
    if (!is.null(state$species)) return(state$species)
    cl <- state$classes
    if (is.data.frame(cl) && all(c("key", "species") %in% names(cl))) return(cl[, c("key", "species")])
    NULL
}
k317LoadSpecies <- function(loader, data_dir, dataset = NULL, declared = FALSE) {
    err <- NULL
    sp <- tryCatch(
        k317SpeciesOf(if ("dataset_id" %in% names(formals(loader))) loader(data_dir, dataset) else loader(data_dir)),
        error = function(e) { err <<- paste(class(e)[[1L]], substr(conditionMessage(e), 1L, 200L)); NULL })
    if (is.null(err) && isTRUE(declared) && !(is.data.frame(sp) && all(c("key", "species") %in% names(sp)) && any(sp$species %in% "human")))
        err <- "the key state holds no key/species table with a human row"
    if (!is.null(err) && isTRUE(declared)) stop("the species table of the data set could not be loaded for the declared species reading: ", err, call. = FALSE)
    list(species = sp, error = err)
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
    arecs <- lapply(files, function(f) {
        a <- file.path(dirname(f), "analysis-record.json")
        if (file.exists(a)) tryCatch(jsonlite::read_json(a, simplifyVector = FALSE), error = function(e) NULL)
    })
    names(arecs) <- vapply(recs, function(r) as.character(k317One(r$run, "")), "")
    cells <- if (file.exists(file.path(unit_out, "cells.tsv"))) utils::read.delim(file.path(unit_out, "cells.tsv"), colClasses = "character", na.strings = character(), quote = "") else NULL
    key_of <- function(r) paste(k317One(r$set, ""), k317One(r$unit, ""), k317One(r$route, ""), k317One(r$option, ""), k317One(r$variant, "N1"), k317One(r$design, "A"), sep = "|")
    ctl_rec <- file.path(unit_out, "controls-record.tsv")
    ctl_tab <- if (file.exists(ctl_rec)) utils::read.delim(ctl_rec, colClasses = "character", quote = "") else NULL
    n_matched <- if (!is.null(ctl_tab) && "matched" %in% names(ctl_tab) && nrow(ctl_tab)) as.character(ctl_tab$matched[[1L]]) else ""     # a note-form record (no list built) has no matched column
    ctl_un <- file.path(unit_out, "controls-unmatched.tsv")
    un_tab <- if (file.exists(ctl_un)) utils::read.delim(ctl_un, colClasses = "character", quote = "") else NULL
    n_unmatched <- if (!is.null(ctl_tab) && "n_unmatched" %in% names(ctl_tab) && nrow(ctl_tab)) as.character(ctl_tab$n_unmatched[[1L]])      # H-03: the import-time count recorded by counted.R
                   else if (!is.null(un_tab) && "unmatched" %in% names(un_tab)) as.character(sum(!is.na(un_tab$unmatched) & nzchar(un_tab$unmatched) & un_tab$unmatched != "NA")) else ""
    n_import <- if (!is.null(ctl_tab) && "n_import_ids" %in% names(ctl_tab) && nrow(ctl_tab)) as.character(ctl_tab$n_import_ids[[1L]]) else ""
    ctl_list <- { f <- file.path(unit_out, "controls-list.txt"); if (file.exists(f)) readLines(f, warn = FALSE) else NULL }   # copied here by counted.R at the end of the unit
    by_key <- list()
    none_run_of <- function(r) {
        i <- which(vapply(recs, function(x) identical(as.character(k317One(x$option, "")), "none") && identical(as.character(k317One(x$induced, "")), "") &&
                             identical(as.character(k317One(x$unit, "")), as.character(k317One(r$unit, ""))) && identical(as.character(k317One(x$variant, "N1")), as.character(k317One(r$variant, "N1"))) &&
                             identical(as.character(k317One(x$design, "A")), as.character(k317One(r$design, "A"))), NA))
        if (length(i)) as.character(k317One(recs[[i[[1L]]]]$run, "")) else ""
    }
    status <- lapply(recs, function(r) {
        run <- as.character(k317One(r$run, ""))
        ar <- arecs[[run]]
        unit <- as.character(k317One(r$unit, ""))
        opt <- as.character(k317One(r$option, ""))
        sa <- sb <- ""; extra_kept <- FALSE
        arstat <- as.character(k317One(r$ruv_record$analysis_record, if (is.null(ar)) "absent" else "written"))      # written, withheld or absent
        if (identical(opt, "supplied_controls") && identical(as.character(k317One(r$induced, "")), "")) {
            none_run <- none_run_of(r)      # by the record's unit, variant and design: a real run name is sanitised ("@" is "_"), so it is never derived by string
            ni <- k317ReadIds(file.path(cells_work, none_run, "matrix_pre_ruv.tsv"))
            si <- k317ReadIds(file.path(cells_work, run, "matrix_pre_ruv.tsv"))
            if (!is.null(ni) && !is.null(si) && !is.null(ctl_list)) {
                ck <- k317SuppliedChecks(ni, si, ctl_list, suppressWarnings(as.integer(k317One(k317RecField(r, "ruv_control_count_kept_by_exemption", ar), NA))))
                sa <- as.character(ck[["a"]]); sb <- as.character(ck[["b"]]); extra_kept <- length(setdiff(si, ni)) > 0L
                if (!identical(arstat, "written")) sb <- ""      # N-05: check (b) reads the app's record; without it the check is not computable, not FALSE
            }
        }
        present <- vapply(K317_RECORD_FIELDS, function(f) k317FieldState(r, f, ar), "")      # "TRUE", "FALSE" or "not_written"
        row <- data.frame(cell_key = key_of(r), outcome = as.character(k317One(r$outcome, "")), refusal_class = sub("^NA$", "", as.character(k317One(r$refusal_class, ""))),
                          inestimable_pairs = if (grepl("^(qpair|lipid_s3)", unit)) k317Flat(k317RecField(r, "inestimable_pairs", ar)) else "",
                          ruv_batch_column = k317Flat(k317RecField(r, "ruv_batch_column", ar)), ruv_batch_levels = k317Flat(k317RecField(r, "ruv_batch_levels", ar)),
                          stringsAsFactors = FALSE)
        for (f in K317_RECORD_FIELDS) row[[paste0("has_", f)]] <- present[[f]]
        row$supplied_check_a <- sa; row$supplied_check_b <- sb
        row$induced <- as.character(k317One(r$induced, ""))      # P-03: the induced cells (alone, failure, refusal, trace) are distinguishable
        row$analysis_record <- arstat
        # KIT-295 run 3 (D5): the test the cell asked for and the test the app recorded (names only: edgeR_QL, limma_voom, wilcoxon; blank for an omic with no choice)
        row$da_test_requested <- sub("^NA$", "", as.character(k317One(r$da_test_requested, "")))
        row$da_test_applied <- sub("^NA$", "", as.character(k317One(r$da_test_applied, "")))
        row$da_test_applied_equals_requested <- if (nzchar(row$da_test_requested)) as.character(identical(row$da_test_requested, row$da_test_applied)) else ""
        row$record_withheld_at <- as.character(k317One(r$ruv_record$record_withheld_at, ""))      # the path (digits masked) and the failed limit of a withheld record; empty otherwise
        # N-11 (explicit checks of the L0 lifecycle): (1) the lipid assay names of the import ids are the truth's (LCMS_Neg, LCMS_Pos); (2) every record field of K317_RECORD_FIELDS
        # the option writes is present (true only when the counted package commit carries the KIT-313 and KIT-314 branches that write them)
        row$lipid_assay_names_ok <- ""
        if (grepl("^lipid_", unit)) {
            ip <- file.path(cells_work, none_run_of(r), "private", "import-ids.tsv")
            if (file.exists(ip)) { ia <- unique(utils::read.delim(ip, colClasses = "character", quote = "")$assay); row$lipid_assay_names_ok <- as.character(length(ia) > 0L && all(ia %in% c("LCMS_Neg", "LCMS_Pos"))) }
        }
        row$record_fields_all_present <- k317AllPresent(opt, present, extra_kept)      # over the fields the cell's option writes; any other option reads not_applicable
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
    ident <- lapply(Filter(function(r) !nzchar(as.character(k317One(r$induced, ""))), recs), function(r) {      # P-03: induced records never enter the identity compare
        run <- as.character(k317One(r$run, ""))
        parts <- r$pre_ruv$parts
        sup <- identical(as.character(k317One(r$option, "")), "supplied_controls") && identical(as.character(k317One(r$induced, "")), "")
        data.frame(cell_key = key_of(r), run = run, fingerprint = as.character(k317One(r$pre_ruv$sha256, "")),
                   matrix_pre_ruv_sha256 = as.character(k317One(r$matrix_pre_ruv_sha256, "")),
                   call_counts = k317DaCountsOf(run, rec_out, cells_work),
                   parts = if (length(parts)) paste(paste0(names(parts), "=", vapply(parts, function(x) paste(unlist(x), collapse = ","), "")), collapse = ";") else "",
                   n_controls_matched = if (sup) n_matched else "", n_controls_unmatched = if (sup) n_unmatched else "", n_import_ids = if (sup) n_import else "", stringsAsFactors = FALSE)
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
            if (file.exists(sc)) tryCatch(k317L0ExportTable(sc, file.path(out_public, basename(u), "schema-check.tsv")), error = function(e) NULL)      # P-01: no count column leaves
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
         controls_matched = if (!is.null(cr) && nrow(cr) && "matched" %in% names(cr)) cr$matched[[1L]] else "")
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
            both_blank <- !is.null(a) && !is.null(b) && f %in% c("call_counts", "controls_matched") && !nzchar(va) && !nzchar(vb)    # a refused carried cell has no call counts on either side
            if (both_blank) { res <- "equal"; pd <- "" }
            else if (!nzchar(va) || is.na(va) || !nzchar(vb) || is.na(vb)) { res <- "missing"; pd <- "" }
            else if (identical(f, "controls_matched") && identical(map$kind[[i]], "baseline")) { res <- "differs by design (VAL-588)"; pd <- "" }   # the 0.9.2 list is built at import; the 0.9.1 count is not comparable, never "not equal"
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

# The tokens of a counted script's `only` argument that counted.R parses. A token outside this list is refused by counted.R (k317_unknown_token)
# and by the request check. bd and bdn2 (the batch design cells, design BD with variant N1 and N2) are parsed since S3 (provisional until KIT-314 lands).
K317_ONLY_TOKENS <- c("counted", "units", "opts", "n2", "designb", "replica", "bd", "bdn2", "wx")      # wx (KIT-295 restart D5): the Wilcoxon supplementary cells (variant WX)
K317_ONLY_WHOLE <- c("", "-", "core", "supplied")

#' Refuses (k317_unknown_token) an `only` argument with a token counted.R does not parse
k317CheckOnlyTokens <- function(only) {
    if (only %in% K317_ONLY_WHOLE) return(invisible(TRUE))
    keys <- sub("=.*$", "", strsplit(only, ";", fixed = TRUE)[[1L]])
    if (length(setdiff(keys, K317_ONLY_TOKENS))) k317Halt("k317_unknown_token", "k317_unknown_token: the `only` argument holds a token counted.R does not parse")
    invisible(TRUE)
}

# Option groups a request token declares; each group is one (variant, design) and needs its own `none`. `opts` (N1, design A) always gets `none`
# from counted.R; n2 = N2, designb = design B, bd = design BD, bdn2 = design BD under N2.
K317_GROUP_TOKENS <- c("n2", "designb", "bd", "bdn2", "wx")

#' U-08 (declaration 1.3): a refusal-only batch group (qpair, lipid_s3: the options are expected to be refused) runs its two batch options and no `none` (BD).
k317RefusalOnlyUnits <- function(only) {
    t <- strsplit(only, ";", fixed = TRUE)[[1L]]; u <- sub("^units=", "", t[startsWith(t, "units=")])
    length(u) == 1L && grepl("^(re:\\^)?(qpair|lipid_s3)-", u)
}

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
        k317CheckOnlyTokens(args[[7L]])
        for (g in names(gr <- k317TokenGroups(args[[7L]]))) if (!"none" %in% gr[[g]] && !(g %in% c("bd", "bdn2") && k317RefusalOnlyUnits(args[[7L]]))) bad <- c(bad, sprintf("script %d group %s", i, g))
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
            identical(kv("blobs"), as.character(nrow(b))), identical(kv("bytes"), format(sum(b$bytes), scientific = FALSE, trim = TRUE)),
            identical(kv("marker_manifest_sha256"), k317Sha256(manifest_path)))
    data.frame(check = chk, ok = ok, stringsAsFactors = FALSE)
}

# ---- H-01 e: the scorer's no-compute plan check, run in the job on the plan the writer produced -----------------------------------

#' The classes and columns (no run id, no value) that the scorer's `k317PlanCheck` (kit-317/scorer/k317-plan-check.R) finds in a plan, with
#' the supplied-control files read (`--files`). Evaluated in its own environment so the scorer's functions do not enter the caller's.
k317InJobPlanCheck <- function(plan, root = ".") {
    e <- new.env(parent = globalenv())
    for (f in c("scorer-lib.R", "scorer-cell.R", "scorer-set.R")) sys.source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer", f), envir = e)
    sys.source(file.path(root, K317_HARNESS_KIT, "scorer", "k317-plan-check.R"), envir = e)
    v <- e$k317PlanCheck(plan, check_files = TRUE)
    unique(v[, c("class", "column"), drop = FALSE])
}

# ---- L-05: the R6b job-b baseline replicas must equal job a's ---------------------------------------------------------------------

#' Compare the `none` replicas of job b with job a's cells of the same run name: pre-RUV fingerprint (`pre_sha256`) and `matrix_pre_sha256`
#' of two `records-summary.tsv` tables. Returns run, field, result (equal, not equal, missing); no hash.
k317ReplicaCompare <- function(a, b, replica_runs) {
    rows <- list()
    for (run in replica_runs) {
        ra <- a[a$run == run, , drop = FALSE]; rb <- b[b$run == run, , drop = FALSE]
        for (f in c("pre_sha256", "matrix_pre_sha256")) {
            va <- if (nrow(ra) == 1L) as.character(ra[[f]]) else ""; vb <- if (nrow(rb) == 1L) as.character(rb[[f]]) else ""
            res <- if (!nzchar(va) || is.na(va) || !nzchar(vb) || is.na(vb)) "missing" else if (identical(va, vb)) "equal" else "not equal"
            rows[[length(rows) + 1L]] <- data.frame(run = run, field = f, result = res, stringsAsFactors = FALSE)
        }
    }
    if (length(rows)) do.call(rbind, rows) else data.frame(run = character(), field = character(), result = character())
}

# ---- N-09: the report step (replica-runs.txt consumer) -----------------------------------------------------------------------

K317_REPORT_SET_FILES <- c("set-summary.tsv", "ks-level.tsv", "pair-summary.tsv", "pair-split-summary.tsv", "pair-concordance.tsv")      # S3: pair-concordance.tsv has no run column and one row per option, so job b's `none` rows are replica-only too

#' Copy the scored outputs of one job into the results folder without the R6b baseline replicas (7.4, A2-02). Run-keyed files (a `run`
#' column) lose the rows of the runs in `replica-runs.txt`. In a job that has replica runs (job b), the set-level files that aggregate by
#' `option` also lose the rows of option `none`, which in that job are replica-only (job a carries the reported none aggregates).
#' `agreement.tsv` and the metrics rows that name a replica as `baseline_run` are kept. The plan is the job's uploaded `plan-columns.tsv` (T-01):
#' it needs `run`, `option` and `replica`, and the list must equal the plan's replica runs (T-03).
#' Refuses (classed, nothing written) when `replica-runs.txt` is missing (the file is written, possibly empty, in every job: T-02), the plan lacks a column,
#' a listed run is not a plan run, the list differs from the plan's replica runs, or `out_dir` is not empty (T-04). The copy is built in a temporary
#' folder beside `out_dir` and renamed at the end. A job with replica runs also needs the passing result of `k317-replica-check.R` (`replica_check`,
#' its `replica-check.tsv`: every listed run `equal` in both fields), else it refuses with `k317_report_filter_replica_unchecked` (U-05). Writes `report-filter-note.txt`: the files that lost rows (names only, no count; T-05).
k317ReportFilter <- function(scored_dir, plan_file, out_dir, replica_check = NULL) {
    rf <- file.path(scored_dir, "replica-runs.txt")
    if (!file.exists(rf)) k317Halt("k317_report_filter_no_replica_list", "replica-runs.txt is missing from the scored folder; nothing is copied")
    rd <- function(f) utils::read.delim(f, colClasses = "character", na.strings = character(), quote = "", comment.char = "", check.names = FALSE)
    plan <- rd(plan_file)
    miss <- setdiff(c("run", "option", "replica"), names(plan))
    if (length(miss)) k317Halt("k317_report_filter_plan_columns", paste("the plan lacks the column(s):", paste(miss, collapse = ", ")))
    replicas <- trimws(readLines(rf, warn = FALSE)); replicas <- replicas[nzchar(replicas)]
    if (length(setdiff(replicas, plan$run))) k317Halt("k317_report_filter_unknown_run", "replica-runs.txt lists a run that is not in the plan; nothing is copied")
    if (!identical(sort(unique(replicas)), sort(unique(plan$run[plan$replica %in% "TRUE"])))) k317Halt("k317_report_filter_list_mismatch", "replica-runs.txt differs from the plan's replica runs; nothing is copied")
    if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE))) k317Halt("k317_report_filter_out_dir_not_empty", "the results folder is not empty; nothing is copied")
    job_b <- length(replicas) > 0L
    # U-05: a job-b replica is dropped only when `k317-replica-check.R` found it equal to job a's twin (both fields, no `missing`); without that result the filter refuses
    if (job_b) {
        rc <- if (!is.null(replica_check) && file.exists(replica_check)) rd(replica_check) else NULL
        need <- expand.grid(run = unique(replicas), field = c("pre_sha256", "matrix_pre_sha256"), stringsAsFactors = FALSE)
        ok_rc <- !is.null(rc) && all(c("run", "field", "result") %in% names(rc)) &&
            all(vapply(seq_len(nrow(need)), function(i) { x <- rc$result[rc$run == need$run[[i]] & rc$field == need$field[[i]]]; length(x) >= 1L && all(x == "equal") }, NA))
        if (!ok_rc) k317Halt("k317_report_filter_replica_unchecked", "job b's replica runs are not all equal to job a's in the replica check; nothing is copied")
    }
    tmp <- paste0(sub("/+$", "", out_dir), ".k317-building")
    unlink(tmp, recursive = TRUE, force = TRUE); dir.create(tmp, recursive = TRUE)
    ok <- FALSE; on.exit(if (!ok) unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
    filtered <- character()
    for (f in setdiff(list.files(scored_dir), "replica-runs.txt")) {
        src <- file.path(scored_dir, f)
        if (dir.exists(src)) next
        if (!grepl("[.]tsv$", f)) { file.copy(src, file.path(tmp, f), overwrite = TRUE); next }
        d <- rd(src); n0 <- nrow(d)
        if ("run" %in% names(d)) d <- d[!d$run %in% replicas, , drop = FALSE]
        if (job_b && f %in% K317_REPORT_SET_FILES && "option" %in% names(d)) d <- d[d$option != "none", , drop = FALSE]
        utils::write.table(d, file.path(tmp, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
        if (nrow(d) < n0) filtered <- c(filtered, f)      # T-05: a file is named only if it lost rows
    }
    writeLines(paste0("replica runs are excluded from: ", paste(filtered, collapse = ", ")), file.path(tmp, "report-filter-note.txt"))
    if (dir.exists(out_dir)) unlink(out_dir, recursive = TRUE)
    if (!file.rename(tmp, out_dir)) k317Halt("k317_report_filter_rename", "the results folder could not be created from the temporary one")
    ok <- TRUE
    invisible(filtered)
}

# ---- KIT-295 restart rule R2: the refused-cells list of the report step ---------------------------------------------------------

K317_REFUSED_COLS <- c("run", "set", "unit", "option", "outcome", "condition_class", "reason_class", "message_sha256")

#' Every planned cell of the counted scripts' output folders that did not complete, from the files the harness already writes: `cells.tsv` of each unit
#' folder (the planned cells and the harness exit) and `records/<run>/record.json`. Nothing is re-run and no value of a table is read.
#' Columns (K317_REFUSED_COLS): `run` (the cell's run id), `set`, `unit`, `option`; `outcome` is `refused` (the record's outcome, or the harness exit when there is no
#' record), `reset` (the record's `invalid_option_reset`: the app reset a batch option) or `failed`; `condition_class` is the record's refusal class, else the class of the
#' last step that did not end ok, else the `class` of cells.tsv, else `unclassed`; `reason_class` is the harness's stop reason when the record names one (`error`,
#' `timeout`, ...), else the step where the cell stopped, else cells.tsv's `stop_reason`, else `unrecorded`; `message_sha256` is the masked-message SHA-256 of the last step that did not end ok,
#' for `failed` cells only (blank otherwise). A cell absent from this list and from the completed rows is not in the plan of its set. Refuses (`k317_refused_cells_no_cells`)
#' when the folders hold no cells.tsv: an empty list must mean "nothing did not complete", never "nothing was read". A replica cell (R6b job b) is left out when its run is in `exclude`.
#' @param folders The counted scripts' output folders (each holds one folder per unit).
#' @param exclude Run ids to leave out (the replica runs of `replica-runs.txt`).
k317RefusedCells <- function(folders, exclude = character()) {
    rd <- function(f) utils::read.delim(f, colClasses = "character", na.strings = character(), quote = "", comment.char = "", check.names = FALSE)
    one <- function(x) { x <- if (is.null(x) || !length(x)) NA_character_ else as.character(unlist(x)[[1L]]); if (is.na(x) || x %in% c("NA", "")) NA_character_ else x }
    cell_files <- unlist(lapply(folders, function(fo) list.files(fo, "^cells[.]tsv$", recursive = TRUE, full.names = TRUE)))
    if (!length(cell_files)) k317Halt("k317_refused_cells_no_cells", "k317_refused_cells_no_cells: the folders hold no cells.tsv; nothing is listed")
    rows <- list()
    for (f in cell_files) {
        cells <- rd(f)
        col <- function(nm, i) if (nm %in% names(cells)) one(cells[[nm]][[i]]) else NA_character_
        for (i in seq_len(nrow(cells))) {
            run <- cells$run[[i]]
            if (run %in% exclude) next
            exit <- col("exit", i)
            rf <- file.path(dirname(f), "records", run, "record.json")
            rec <- if (file.exists(rf)) jsonlite::read_json(rf, simplifyVector = FALSE) else NULL
            rec_out <- one(rec$outcome)
            if (identical(exit, "completed") && (is.na(rec_out) || identical(rec_out, "completed"))) next
            if (identical(rec_out, "completed")) next
            outcome <- if (identical(rec_out, "invalid_option_reset") || (is.na(rec_out) && identical(exit, "invalid_option_reset"))) "reset" else if (identical(rec_out, "refused") || (is.na(rec_out) && identical(exit, "refused"))) "refused" else "failed"
            st <- rec$steps
            bad <- Filter(function(s) !identical(one(s$outcome), "ok"), if (length(st)) st else list())
            last_bad <- if (length(bad)) bad[[length(bad)]] else NULL
            cond <- one(rec$refusal_class); if (is.na(cond)) cond <- one(last_bad$class); if (is.na(cond)) cond <- col("class", i); if (is.na(cond)) cond <- if (identical(outcome, "reset")) "reset, class in plan 13.t" else "unclassed"   # a reset without its record (inputs committed without record.json)
            why <- one(rec$reason); if (is.na(why)) why <- one(rec$refusal_step); if (is.na(why)) why <- col("stop_reason", i); if (is.na(why)) why <- col("step", i); if (is.na(why)) why <- "unrecorded"
            sha <- if (identical(outcome, "failed")) { x <- one(last_bad$message_sha256); if (is.na(x) && length(st)) x <- one(st[[length(st)]]$message_sha256); if (is.na(x)) "" else x } else ""
            rows[[length(rows) + 1L]] <- data.frame(run = run, set = if (is.na(one(rec$set))) { x <- col("set", i); if (is.na(x)) "" else x } else one(rec$set), unit = if (is.na(one(rec$unit))) col("unit", i) else one(rec$unit),
                                                    option = if (is.na(one(rec$option))) col("arm", i) else one(rec$option), outcome = outcome, condition_class = cond, reason_class = why,
                                                    message_sha256 = sha, stringsAsFactors = FALSE)
        }
    }
    out <- if (length(rows)) do.call(rbind, rows) else data.frame(run = character(), set = character(), unit = character(), option = character(), outcome = character(),
                                                                  condition_class = character(), reason_class = character(), message_sha256 = character(), stringsAsFactors = FALSE)
    out <- out[order(out$run), K317_REFUSED_COLS, drop = FALSE]
    rownames(out) <- NULL
    out
}

# ---- KIT-295 run 3: the checks of every unit, collated for the figure reader (coordinator ruling for P2-1) ---------------------

K317_CHECKS_COLS <- c("unit", "check", "result", "n_cells_compared")

#' One table of the per-unit `checks.tsv` files the counted script wrote (`<script out>/<unit>/checks.tsv`: check, result, n_cells_compared). The unit is the
#' folder name; the rows are kept in the order of the unit folders and of the checks; `result` is the text the unit wrote (TRUE or FALSE; `NA` stays `NA`: a check that
#' compared no cell). Refuses (`k317_collate_checks_none`) when the folders hold no checks.tsv: an empty table must never mean "nothing was read".
#' @param folders The counted scripts' output folders (each holds one folder per unit).
k317CollateChecks <- function(folders) {
    files <- sort(unlist(lapply(folders, function(fo) list.files(fo, "^checks[.]tsv$", recursive = TRUE, full.names = TRUE))))
    if (!length(files)) k317Halt("k317_collate_checks_none", "k317_collate_checks_none: the folders hold no checks.tsv; nothing is collated")
    rows <- lapply(files, function(f) {
        d <- utils::read.delim(f, colClasses = "character", na.strings = character(), quote = "", comment.char = "", check.names = FALSE)
        miss <- setdiff(c("check", "result", "n_cells_compared"), names(d))
        if (length(miss)) k317Halt("k317_collate_checks_columns", paste("a checks.tsv lacks the column(s):", paste(miss, collapse = ", ")))
        data.frame(unit = rep(basename(dirname(f)), nrow(d)), d[, c("check", "result", "n_cells_compared"), drop = FALSE], stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out[, K317_CHECKS_COLS, drop = FALSE]
}
