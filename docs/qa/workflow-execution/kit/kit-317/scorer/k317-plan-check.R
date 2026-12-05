# KIT-317 (audit I-01): the no-compute check of a generated 0.9.2 plan, run before the request commit.
# Usage: Rscript k317-plan-check.R <plan.tsv> [--files]
#   Exit 0 and print nothing when the plan is acceptable; exit 1 and print only `<class> <column>` lines (no run id, no value).
#   --files: also read the supplied-control lists and check them against the truth tables of the plan (needs the files on disk).
# Classes: truth_list_length, cox_frame_unexpected, option_class_mismatch, supplied_list_missing, supplied_list_unreadable, supplied_list_empty, supplied_list_miskeyed,
#   controls_flags, null_error_summary_missing, cox_frame_missing, batch_flag_missing, split_pair_layout.
# The scorer's own refusals (`sc_plan_inconsistent`) cover the class and flag rules at score time; this check covers the silent
# 0.9.1 fallbacks the scorer cannot see (a blank column reads as the 0.9.1 behaviour).

K317_NULL_MODES <- c("standard", "tl4", "all_null")   # truth modes whose truth has a null class (SC-4)
# VAL-589 (owner VAL-560 G): the Cox species:human frame belongs on exactly the Cox rows with these options (none, the shipped
# default groups_all_features, legacy Automatic) and on no other Cox row (supplied_controls, first_pass_nulls, legacy_manual, ...)
K317_COX_FRAME_OPTIONS <- c("none", "groups_all_features", "legacy_automatic")

k317PlanCheck <- function(plan, check_files = FALSE) {
    p <- if (is.data.frame(plan)) plan else utils::read.delim(plan, colClasses = "character", na.strings = character(), quote = "",
                                                            comment.char = "", check.names = FALSE, stringsAsFactors = FALSE)
    col <- function(nm) if (nm %in% names(p)) as.character(p[[nm]]) else rep("", nrow(p))
    out <- list()
    bad <- function(i, class, column) out[[length(out) + 1L]] <<- data.frame(class = class, column = column, run = col("run")[[i]], stringsAsFactors = FALSE)
    spl <- function(x) { x <- trimws(strsplit(x, ",", fixed = TRUE)[[1L]]); x[nzchar(x)] }
    # the per-truth lists as the scorer reads them (scPlanRun): ids default "truth"; modes "standard" and frames "uncentred" are
    # padded to the number of ids; entries beyond the ids are dropped there, so here they are refused
    pad <- function(v, n, default) c(v, rep(default, max(0L, n - length(v))))[seq_len(n)]
    for (i in seq_len(nrow(p))) {
        opt <- col("option")[[i]]
        ids <- spl(col("truth_ids")[[i]])
        if (!length(ids)) ids <- "truth"
        modes_raw <- spl(col("truth_modes")[[i]]); frames_raw <- spl(col("truth_frame_rules")[[i]])
        if (length(modes_raw) > length(ids)) bad(i, "truth_list_length", "truth_modes")
        if (length(frames_raw) > length(ids)) bad(i, "truth_list_length", "truth_frame_rules")
        modes <- pad(modes_raw, length(ids), "standard"); frames <- pad(frames_raw, length(ids), "uncentred")
        if (identical(opt, "batch_in_model") && !identical(col("option_class")[[i]], "batch_in_model")) bad(i, "option_class_mismatch", "option_class")
        if (identical(opt, "groups_all_features_batch")) {
            if (!identical(col("option_class")[[i]], "w_in_model")) bad(i, "option_class_mismatch", "option_class")
            if (!identical(col("batch_in_model")[[i]], "TRUE")) bad(i, "batch_flag_missing", "batch_in_model")
        }
        if (identical(opt, "supplied_controls")) {
            f <- col("supplied_controls_file")[[i]]
            if (!nzchar(f)) {
                bad(i, "supplied_list_missing", "supplied_controls_file")
            } else if (check_files) {
                if (!file.exists(f)) {
                    bad(i, "supplied_list_unreadable", "supplied_controls_file")
                } else {
                    keys <- readLines(f, warn = FALSE)
                    keys <- keys[nzchar(keys)]
                    if (!length(keys)) {
                        bad(i, "supplied_list_empty", "supplied_controls_file")
                    } else {
                        td <- col("truth_dir")[[i]]
                        tf <- if (nzchar(td)) unlist(lapply(ids, function(id) list.files(file.path(td, id), "[.]tsv$", full.names = TRUE)))
                        if (length(tf)) {
                            # the key space: every truth key of any role (null, positive, excluded) of every truth of the row. The lipid
                            # controls (LBL_ standards) are `excluded` rows of the truth, not nulls, so a null-only intersection would refuse them
                            tn <- unique(unlist(lapply(tf, function(f2) as.character(scReadTsv(f2, id_cols = "key")$key))))
                            if (length(tn) && !any(keys %in% tn)) bad(i, "supplied_list_miskeyed", "supplied_controls_file")
                        }
                    }
                }
            }
            if (!identical(col("controls_untested")[[i]], "TRUE")) bad(i, "controls_flags", "controls_untested")
            if (!identical(col("controls_tested_label")[[i]], "FALSE")) bad(i, "controls_flags", "controls_tested_label")
        }
        if (any(modes %in% K317_NULL_MODES) && !identical(col("null_error_summary")[[i]], "TRUE")) {
            bad(i, "null_error_summary_missing", "null_error_summary")
        }
        if (grepl("^cox", col("set")[[i]], ignore.case = TRUE)) {
            pos <- if ("k161" %in% ids) match("k161", ids) else 1L
            if (opt %in% K317_COX_FRAME_OPTIONS) {
                if (!identical(frames[[pos]], "species:human")) bad(i, "cox_frame_missing", "truth_frame_rules")
            } else if ("species:human" %in% frames) bad(i, "cox_frame_unexpected", "truth_frame_rules")
        }
        u <- col("unit")[[i]]
        if (grepl("^H[0-9]+[ab]$", u) || startsWith(col("pair_group")[[i]], "split:")) {
            if (!identical(col("split_pair")[[i]], sub("[ab]$", "", u))) bad(i, "split_pair_layout", "split_pair")
        }
    }
    if (length(out)) do.call(rbind, out) else data.frame(class = character(), column = character(), run = character(), stringsAsFactors = FALSE)
}

k317PlanCheckMain <- function(args) {
    if (!length(args)) { cat("usage: Rscript k317-plan-check.R <plan.tsv> [--files]\n"); quit(status = 2L) }
    here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[[1L]])))
    sc <- normalizePath(file.path(here, "../../kit-295/scorer"))
    for (f in c("scorer-lib.R", "scorer-cell.R", "scorer-set.R")) source(file.path(sc, f))
    v <- k317PlanCheck(args[[1L]], check_files = "--files" %in% args)
    if (nrow(v)) {
        u <- unique(v[, c("class", "column")])
        cat(paste(u$class, u$column), sep = "\n")
        quit(status = 1L)
    }
    invisible(0L)
}

if (any(grepl("k317-plan-check[.]R$", grep("^--file=", commandArgs(), value = TRUE)))) k317PlanCheckMain(commandArgs(trailingOnly = TRUE))
