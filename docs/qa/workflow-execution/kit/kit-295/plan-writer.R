# KIT-295: the scorer's plan file, written by the runner (plan-format.md of kit-295-scorer), and the job-level scorer call.
# Option class by route x option (KIT-295 6.1), the plan rows, the key remap, the truth files and `k295ScoreJob`.

#' `none`, `correcting` or `w_in_model` (6.1): the legacy cells of classic proteomics, of lipidomics and of metabolomics, and
#' the limpa correction, correct the matrix; the designs and limpa covariates keep W in the model; every transcriptomics
#' option but `none` keeps the data uncorrected with W in the model.
k295OptionClass <- function(route, option) {
    if (identical(option, "none")) return("none")
    if (route %in% c("trx_screen")) return("w_in_model")
    if (identical(option, "legacy_correction")) return("correcting")
    if (option %in% c("legacy_automatic", "legacy_manual")) return("correcting")
    "w_in_model"
}

k295PlanConfig <- function(path) utils::read.delim(path, colClasses = "character", na.strings = character(), quote = "", check.names = FALSE)

#' The config row of a unit (the first whose `unit_regex` matches), or NULL.
k295ConfigFor <- function(config, unit) {
    hit <- which(vapply(config$unit_regex, function(r) grepl(r, unit), logical(1)))
    if (length(hit)) config[hit[[1L]], , drop = FALSE] else NULL
}

#' Resolve a comma list of candidate design columns against the design file's columns; the types follow.
k295ResolveNuisance <- function(cands, types, design_cols) {
    cs <- if (nzchar(cands)) trimws(strsplit(cands, ",", fixed = TRUE)[[1L]]) else character()
    ts <- if (nzchar(types)) trimws(strsplit(types, ",", fixed = TRUE)[[1L]]) else character()
    keep <- cs %in% design_cols
    list(cols = cs[keep], types = ts[keep][seq_len(sum(keep))])
}

#' One plan row per scored cell. `cells` has run, unit, option, route, set, variant, design, induced; `design_file_of(run)` and
#' `primary_of(run)` give each run's design file and primary groups; `config` is `plan-config.tsv`.
k295BuildPlan <- function(cells, config, design_file_of, primary_of, truth_dir = "", contrast_map = "", records_dir = NULL) {
    keep <- cells[!(cells$induced %in% c("failure", "refusal", "trace", "alone")), , drop = FALSE]
    if (!nrow(keep)) return(NULL)
    rows <- lapply(seq_len(nrow(keep)), function(i) {
        r <- keep[i, , drop = FALSE]
        cf <- k295ConfigFor(config, r$unit)
        if (is.null(cf)) return(NULL)
        dfile <- design_file_of(r$run)
        dcols <- if (!is.na(dfile) && file.exists(dfile)) names(utils::read.delim(dfile, nrows = 1L, check.names = FALSE)) else character()
        nz <- k295ResolveNuisance(cf$nuisance_cols, cf$nuisance_types, dcols)
        bm <- if (nzchar(cf$batch_main) && cf$batch_main %in% nz$cols) cf$batch_main else ""
        rep_col <- if (nzchar(cf$rep_col) && cf$rep_col %in% dcols) cf$rep_col else ""
        none_run <- keep$run[keep$unit == r$unit & keep$option == "none" & keep$variant == r$variant & keep$design == r$design][1L]
        data.frame(run = r$run, set = r$set, unit = r$unit, option = r$option, route = r$route,
                   option_class = k295OptionClass(r$route, r$option), baseline_run = if (identical(r$option, "none")) r$run else none_run,
                   design_file = dfile, primary = primary_of(r$run), key_adapter = if (cf$key_adapter == "featureKey") "identity" else cf$key_adapter,
                   variant = if (r$variant == "N1") "" else r$variant, design = if (r$design == "A") "" else r$design,
                   level = if (nzchar(cf$level_regex) && grepl(cf$level_regex, r$unit)) sub("-u[0-9]+$", "", r$unit) else "",
                   band = cf$band, exemplar_candidate = cf$exemplar_candidate,
                   nuisance_cols = paste(nz$cols, collapse = ","), nuisance_types = paste(nz$types, collapse = ","), batch_main = bm,
                   rep_col = rep_col, truth_dir = truth_dir, truth_ids = cf$truth_ids, truth_modes = cf$truth_modes,
                   truth_frame_rules = cf$truth_frame_rules, truth_complete_null = cf$truth_complete_null, contrast_map = contrast_map,
                   controls_untested = if (r$route %in% c("lipid_canonical", "metab_lc") && identical(r$option, "supplied_controls")) "TRUE" else "FALSE",
                   controls_tested_label = if (!(r$route %in% c("lipid_canonical", "metab_lc")) && identical(r$option, "supplied_controls")) "TRUE" else "FALSE",
                   linear_label = if (identical(cf$linear_label, "TRUE") || r$route == "prot_dia_limpa" || identical(r$design, "B")) "TRUE" else "FALSE",
                   sens_exact = cf$sens_exact, stringsAsFactors = FALSE)
    })
    rows <- Filter(Negate(is.null), rows)
    if (length(rows)) do.call(rbind, rows) else NULL
}

#' Replace the DA's and the feature table's feature ids by the preparation's truth keys (private tables, in the job), keeping
#' the app's files as `*-app.tsv`. `key_of(ids)` returns the keys. Counts only are returned.
k295RemapKeys <- function(cells_dir, runs, key_of) {
    n <- 0L
    for (run in runs) {
        for (f in c("da.tsv", "features.tsv")) {
            p <- file.path(cells_dir, run, f)
            if (!file.exists(p) || file.exists(file.path(cells_dir, run, sub("[.]tsv$", "-app.tsv", f)))) next
            tb <- utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE, quote = "", na.strings = character())
            file.copy(p, file.path(cells_dir, run, sub("[.]tsv$", "-app.tsv", f)))
            keys <- key_of(as.character(tb$feature_id))
            tb$feature_id <- ifelse(is.na(keys) | !nzchar(keys), as.character(tb$feature_id), keys)
            k295Write(tb, p)
            n <- n + 1L
        }
    }
    n
}

#' Write the scorer's truth files `<truth_dir>/<truth_id>/<contrast>.tsv` from a named list of tables (one per contrast); when a
#' species table (`key`, `species`) is given, the tables gain a `species` column (the frame of KIT-160 needs it).
k295WriteTruth <- function(tables, truth_dir, truth_id, species = NULL) {
    n <- 0L
    for (nm in names(tables)) {
        tb <- tables[[nm]]
        if (!is.data.frame(tb) || !"key" %in% names(tb)) next
        if (!is.null(species) && !"species" %in% names(tb)) tb$species <- species$species[match(tb$key, species$key)]
        k295Write(tb, file.path(truth_dir, truth_id, paste0(nm, ".tsv")))
        n <- n + 1L
    }
    n
}

#' The job-level scorer call (SC-10): `mode` is "score" (metrics and the set-level files) or "schema-check" (counts only).
k295ScoreJob <- function(plan, records_dir, cells_dir, out_dir, mode = "score", root = Sys.getenv("K295_ROOT"), truth_fn = NULL, key_fn = NULL) {
    sdir <- file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer")
    for (f in c("scorer-lib.R", "scorer-cell.R", "scorer-set.R")) source(file.path(sdir, f), local = FALSE)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    if (identical(mode, "schema-check")) {
        pl <- if (is.data.frame(plan)) { tf <- tempfile(fileext = ".tsv"); utils::write.table(plan, tf, sep = "\t", quote = FALSE, row.names = FALSE); tf } else plan
        res <- scSchemaCheck(records_dir, cells_dir)
        res <- rbind(res, scPlanChecks(pl, records_dir, cells_dir, key_fn))
        scWriteTsv(res, file.path(out_dir, "scorer-schema-check.tsv"))
        return(invisible(res))
    }
    scScoreRuns(plan, records_dir, cells_dir, out_dir, truth_fn = truth_fn, key_fn = key_fn)
}
