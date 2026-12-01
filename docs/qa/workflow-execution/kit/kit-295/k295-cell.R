# KIT-295 cell runner: the file msrval::valRunCells sources in each chunk process (defines runCell).
# One cell = one option of one unit run straight through the existing route (design A, 4.2).
# Environment (set by the parent): K295_ROOT (package root), K295_UNITS (rds of the prepared units),
# K295_PREP (the preparation's prepare.R), K295_WORK (private cell folders), K295_OUT (records).
root <- Sys.getenv("K295_ROOT")
setwd(root)
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/k295-lib.R"))

K295_PRE_STATE <- c(prot_dia = "protein_replicate_filtered", prot_dia_limpa = "correlation_filtered",
                    prot_lfq = "protein_replicate_filtered", prot_lfq_fragpipe = "protein_replicate_filtered",
                    prot_tmt = "protein_replicate_filtered", lipid_canonical = "lipid_qc_complete",
                    metab_lc = "metab_qc_complete", trx_screen = "trx_qc_complete")

#' The arm of an option (KIT-295 4.4) and the arm's RUV run for the action script
k295Arm <- function(option, route) {
    prefix <- if (startsWith(route, "prot")) "normalization-" else "norm-"
    switch(option,
        legacy_automatic = , legacy_covariates = list(arm = msrval::valArmRuvLegacy(), ruv = "applied"),
        legacy_manual = list(arm = list(id = "ruv_legacy_manual", kind = "workflow",
                                        options = list(MultiScholaR.ruv_design_panel = FALSE),
                                        overrides = stats::setNames(list("manual"), paste0(prefix, "ruv_mode"))),
                             ruv = "applied"),
        legacy_correction = list(arm = msrval::valArmRuvDesign("legacy_correction"), ruv = "either"),
        groups_all_features = , technical_replicates = , first_pass_nulls = {
            a <- msrval::valArmRuvDesign(option)
            list(arm = a, ruv = msrval::valArmRuvRun(a))
        },
        supplied_controls = {
            a <- msrval::valArmRuvSupplied("controls")
            list(arm = a, ruv = msrval::valArmRuvRun(a))
        },
        none = {
            a <- msrval::valArmRuvOff()
            list(arm = a, ruv = msrval::valArmRuvRun(a))
        },
        stop(sprintf("unknown option %s", option), call. = FALSE))
}

#' The pre-RUV state's fingerprint (the package's own, extracted by name, never edited)
k295PreRuv <- function(work_dir, route) {
    store <- list.files(file.path(work_dir, "project"), "^store[.]json$", recursive = TRUE,
                        all.files = TRUE, full.names = TRUE)
    if (!length(store)) return(list(state = NA_character_, sha256 = NA_character_, note = "no store"))
    kit <- msrval::valReplayKit(".")
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    fp <- kit$fingerprint(dirname(dirname(store[[1L]])), api)
    st <- K295_PRE_STATE[[route]]
    list(state = st, held = names(fp$states),
         sha256 = if (st %in% names(fp$states)) digest::digest(fp$states[[st]], algo = "sha256") else NA_character_)
}

runCell <- function(cell) {
    withCallingHandlers(k295RunCell(cell), error = function(e) {
        d <- file.path(Sys.getenv("K295_OUT"), cell$run)
        dir.create(d, recursive = TRUE, showWarnings = FALSE)
        tr <- paste(utils::head(vapply(sys.calls(), function(cl) substr(paste(deparse(cl)[[1L]], collapse = ""), 1L, 100L), ""), 25L), collapse = " <- ")
        writeLines(c(paste(class(e), collapse = " "), substr(gsub("[\r\n]+", " ", conditionMessage(e)), 1L, 400L), tr),
                   file.path(d, "error.txt"))
    })
}

k295RunCell <- function(cell) {
    t0 <- Sys.time()
    run <- cell$run
    cell_dir <- file.path(Sys.getenv("K295_WORK"), run)
    rec_dir <- file.path(Sys.getenv("K295_OUT"), run)
    dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(rec_dir, recursive = TRUE, showWarnings = FALSE)
    env <- msrval::valTicketEnv(Sys.getenv("K295_PREP"))
    units <- readRDS(Sys.getenv("K295_UNITS"))
    unit <- units[[cell$unit]]
    if (is.null(unit)) stop(sprintf("unit %s is not prepared", cell$unit), call. = FALSE)
    wc <- env$workflowCall(unit, route = cell$route)
    if (nzchar(cell$absent_group)) {                      # the induced failure: a contrast naming an absent group
        wc$script_args$contrasts <- list(c(cell$absent_group, wc$script_args$contrasts[[1L]][[2L]]))
    }
    built <- k295Arm(cell$option, cell$route)
    roles <- list()
    if (nzchar(cell$controls_file)) roles$controls <- readLines(cell$controls_file)
    forced <- wc$forced_inputs %||% list()
    if (identical(cell$route, "metab_lc")) {        # KIT-166 G-M6: ITSD refusing with no match -> ITSD normalisation off, every arm
        why <- attr(forced, "reason")
        forced[["norm-apply_itsd"]] <- FALSE
        attr(forced, "reason") <- paste(c(why, "KIT-166 G-M6: the data set declares no internal standard; ITSD normalisation off"), collapse = "; ")
    }
    script <- do.call(msrval::valActionScript, c(wc$script_args, list(ruv = built$ruv)))
    warn <- character()
    res <- withCallingHandlers(
        msrval::valRunWorkflow(script, wc$files, wc$design, arm = built$arm,
                               helpers = msrval::valGuiHelpers("."), forced_inputs = forced,
                               seed = as.integer(cell$seed), annotation = list(expected = "none"),
                               tables_dir = cell_dir, work_dir = file.path(cell_dir, "work"), roles = roles,
                               pkg_root = ".", record_messages = nzchar(Sys.getenv("K295_MESSAGES"))),
        warning = function(w) { warn <<- c(warn, class(w)[[1L]]); invokeRestart("muffleWarning") })
    outcome <- switch(res$exit, completed = "completed", refused = "refused", "failed")
    steps <- if (is.data.frame(res$steps)) res$steps[, intersect(c("step", "outcome", "class", "message_sha256", "message"), names(res$steps))] else NULL
    tabs <- list.files(cell_dir, "[.]tsv$", full.names = TRUE)
    tinfo <- do.call(rbind, c(list(data.frame(table = character(), columns = character(), rows = integer(),
                                              sha256 = character())), lapply(tabs, function(f) {
        h <- utils::read.delim(f, nrows = 2L, check.names = FALSE, stringsAsFactors = FALSE)
        data.frame(table = basename(f), columns = paste(names(h), collapse = ","),
                   rows = length(readLines(f)) - 1L, sha256 = k295Sha256(f), stringsAsFactors = FALSE)
    })))
    fp <- tryCatch(k295PreRuv(file.path(cell_dir, "work"), cell$route),
                   error = function(e) list(state = NA_character_, sha256 = NA_character_, note = class(e)[[1L]]))
    led <- if (!is.null(res$ledger_path) && file.exists(res$ledger_path)) {
        l <- utils::read.delim(res$ledger_path, stringsAsFactors = FALSE)
        rows <- apply(l, 1L, paste, collapse = " ")
        rows[grepl("treat|lfc", rows, ignore.case = TRUE)]
    }
    ruv <- if (file.exists(file.path(cell_dir, "ruv.tsv"))) utils::read.delim(file.path(cell_dir, "ruv.tsv"),
                                                                              stringsAsFactors = FALSE)
    samples <- if (file.exists(file.path(cell_dir, "matrix.tsv"))) {
        length(setdiff(names(utils::read.delim(file.path(cell_dir, "matrix.tsv"), nrows = 1L,
                                               check.names = FALSE)), c("feature_id", "assay")))
    } else NA_integer_
    rec <- list(run = run, set = cell$set, unit = cell$unit, option = cell$option, route = cell$route,
                induced = cell$induced, seed = as.integer(cell$seed), outcome = outcome,
                exit = res$exit, reason = res$reason, steps = steps,
                warning_classes = as.list(table(warn)), pre_ruv = fp,
                matrix_pre_ruv_sha256 = tinfo$sha256[tinfo$table == "matrix_pre_ruv.tsv"],
                samples_retained = samples, tables = tinfo, ruv = ruv, treat_ledger = as.list(led),
                controls_sha256 = if (nzchar(cell$controls_file)) k295Sha256(cell$controls_file) else NA_character_,
                seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
    jsonlite::write_json(rec, file.path(rec_dir, "record.json"), auto_unbox = TRUE, null = "null",
                         na = "string", digits = NA)
    if (identical(outcome, "refused")) {
        s <- res$steps[res$steps$outcome == "refused", , drop = FALSE]
        msrval::valArmRefused(s$step[[nrow(s)]] %||% "unknown", s$class[[nrow(s)]] %||% "unclassed")
    }
    if (!identical(outcome, "completed")) stop(sprintf("did_not_complete (%s)", res$reason %||% res$exit), call. = FALSE)
    list(ok = TRUE)
}
