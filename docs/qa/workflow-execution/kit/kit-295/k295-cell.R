# KIT-295 cell runner: the file msrval::valRunCells sources in each chunk process (defines runCell).
# One cell = one option of one unit run straight through the existing route (design A, 4.2).
# Environment (set by the parent): K295_ROOT (package root), K295_UNITS (rds of the prepared units),
# K295_PREP (the preparation's prepare.R), K295_WORK (private cell folders), K295_OUT (records).
root <- Sys.getenv("K295_ROOT")
if (nzchar(root)) setwd(root)            # unset in the fixture test, which runs from the package root
source(file.path(if (nzchar(root)) root else ".", "docs/qa/workflow-execution/kit/kit-295/k295-lib.R"))

K295_PRE_STATE <- c(prot_dia = "protein_replicate_filtered", prot_dia_limpa = "correlation_filtered",
                    prot_lfq = "protein_replicate_filtered", prot_lfq_fragpipe = "protein_replicate_filtered",
                    prot_tmt = "protein_replicate_filtered", lipid_canonical = "lipid_qc_complete",
                    metab_lc = "metab_qc_complete", trx_screen = "trx_qc_complete")

#' The arm of an option (KIT-295 4.4) and the arm's RUV run for the action script
k295Arm <- function(option, route) {
    prefix <- if (startsWith(route, "prot")) "normalization-" else "norm-"
    # LC-06: the legacy route on lipidomics and metabolomics may keep an assay without RUV (a notice);
    # "applied" would turn that valid outcome into did_not_complete
    legacy_ruv <- if (route %in% c("lipid_canonical", "metab_lc")) "either" else "applied"
    switch(option,
        legacy_automatic = , legacy_covariates = list(arm = msrval::valArmRuvLegacy(), ruv = legacy_ruv),
        legacy_manual = list(arm = list(id = "ruv_legacy_manual", kind = "workflow",
                                        options = list(MultiScholaR.ruv_design_panel = FALSE),
                                        overrides = stats::setNames(list("manual"), paste0(prefix, "ruv_mode"))),
                             ruv = legacy_ruv),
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

#' How the harness reads the tables of a cell (the logic of msrval's valCellRuv, written out because that
#' function is not exported)
k295CellRuv <- function(route, option) {
    omic <- if (startsWith(route, "prot")) "proteomics" else if (route == "trx_screen") "transcriptomics" else
        if (route == "lipid_canonical") "lipidomics" else "metabolomics"
    if (option == "none") return("off")
    if (omic == "transcriptomics") return("factors_in_model")
    if (route == "prot_dia_limpa") return(if (option == "legacy_correction") "correction" else "factors_in_model")
    if (omic %in% c("lipidomics", "metabolomics")) {
        return(if (option %in% c("groups_all_features", "technical_replicates", "supplied_controls",
                                 "first_pass_nulls")) "factors_in_model" else "correction")
    }
    "correction"
}

#' Transcriptomics: the app's own RUV state reader for the integration input (`trxIntegrationRuvState`), whose
#' `ruvs` carries k and the design record
k295TrxRuv <- function(manager) {
    ns <- asNamespace("MultiScholaR")
    st <- ns$withWorkflowStateScope(manager, function() ns$trxIntegrationRuvState(manager))
    if (is.null(st)) return(list(note = "no trx_ruvs state"))
    o <- st$ruvs$outcomes
    f <- function(v) paste(format(v), collapse = ",")
    c(list(k = f(st$ruvs$k), applied = f(st$applied)),
      lapply(o[intersect(c("ruv_design", "ruv_k_rule", "ruv_k", "ruv_k_estimate", "ruv_applied", "ruv_control_count",
                           "ruv_not_applied_reason", "reason"), names(o))], f),
      list(reason = f(o[["ruv_not_applied_reason"]] %||% o[["reason"]])))
}

#' Proteomics: the RUV step's saved value, read directly (the read `workflowRecordStepOutcomes` makes). Classic
#' proteomics: `normalization_science` (R/utils_workflow_dia_products.R:455-527); DIA with limpa: the covariates
#' step's own product `ruv_covariates_science` on `ruv_covariates` (covariates mode) or `ruv_corrected` (correction
#' mode), R/utils_workflow_analysis_record.R:202-221. `best_k`, the k rule and estimate, whether RUV was applied.
k295ProtRuv <- function(manager) {
    ns <- asNamespace("MultiScholaR")
    f <- function(v) if (is.null(v)) NA_character_ else paste(format(v), collapse = ",")
    ns$withWorkflowStateScope(manager, function() {
        for (st in c("ruv_covariates", "ruv_corrected", "normalized")) {
            ref <- tryCatch(ns$getWorkflowStateReference(manager, st), error = function(e) NULL)
            if (is.null(ref)) next
            rec <- tryCatch(ns$readWorkflowStateMetadata(manager, ref), error = function(e) NULL)
            products <- rec$data$products
            product_name <- if (!is.null(products$ruv_covariates_science)) "ruv_covariates_science" else "normalization_science"
            product <- products[[product_name]]
            if (is.null(product) || !isTRUE(ns$isSavedWorkflowReference(product))) next
            hyd <- ns$hydrateSavedWorkflowEntity(manager$.context$store, product)
            saved <- if (is.list(hyd$value)) hyd$value else hyd
            r <- saved$ruv_result
            ctl <- saved$controls
            return(list(state = st, product = product_name, best_k = f(saved$best_k), percentage = f(saved$percentage),
                        ruv_mode = f(saved$parameters$ruv_mode %||% saved$ruv_mode),
                        ruv_design = f(saved$parameters$ruv_design %||% saved$ruv_control_rule),
                        ruv_k_rule = f(r$ruv_k_rule %||% saved$ruv_k_rule),
                        ruv_k_estimate = f(r$ruv_k_estimate %||% saved$ruv_k_estimate),
                        ruv_applied = f(r$ruv_applied %||% saved$ruv_applied),
                        ruv_not_applied_reason = f(r$ruv_not_applied_reason),
                        control_count = if (!is.null(saved$control_count)) f(saved$control_count) else
                            if (is.logical(ctl)) f(sum(ctl, na.rm = TRUE)) else f(length(ctl))))
        }
        list(note = "no RUV product found")
    })
}

#' DIA with limpa, correction mode: the app commits `ruv_corrected` after the RUV step, but msrval's action script
#' declares `ruv_covariates` as that step's head for every mode but skip (scripts.R:244), so the cell ended
#' `did_not_complete / unexpected_state` with no message (FT-3, lifecycle read 4 (B)). The ticket-side runner sets
#' the declared head to `ruv_corrected` for that option (the LC-01 pattern: the script is plain data; msrval unedited).
k295AdjustScript <- function(script, route, option) {
    if (identical(route, "prot_dia_limpa") && identical(option, "legacy_correction")) {
        for (i in seq_along(script$steps)) {
            if (identical(script$steps[[i]]$id, "ruv_covariates")) script$steps[[i]]$declared$head <- "ruv_corrected"
        }
    }
    script
}

k295IsNa <- function(x) is.null(x) || !length(x) || all(is.na(x) | x %in% c("NA", ""))
k295AllFalse <- function(x) !k295IsNa(x) && all(trimws(strsplit(paste(x, collapse = ","), ",", fixed = TRUE)[[1L]]) == "FALSE")

#' Lipidomics and metabolomics legacy arms: the step value's `best_k` (R/utils_workflow_omics_declarations.R:928-931),
#' read from the product of the state `<prefix>_ruv_corrected`; the designs read `ruv.tsv` (see `k295Hook`).
k295OmicsK <- function(manager, route) {
    ns <- asNamespace("MultiScholaR")
    prefix <- if (route == "lipid_canonical") "lipid" else "metab"
    f <- function(v) if (is.null(v)) NA_character_ else paste(format(unlist(v)), collapse = ",")
    ns$withWorkflowStateScope(manager, function() {
        ref <- tryCatch(ns$getWorkflowStateReference(manager, paste0(prefix, "_ruv_corrected")), error = function(e) NULL)
        if (is.null(ref)) {      # no corrected state: the legacy arm applied no RUV (Z168 legacy Manual, L-metab-5); the norm step's message is in the record
            return(list(source = "state", k = "NA", applied = "FALSE",
                        reason = paste0("no ", prefix, "_ruv_corrected state: RUV not applied; the norm step's message is in the record")))
        }
        rec <- tryCatch(ns$readWorkflowStateMetadata(manager, ref), error = function(e) NULL)
        for (nm in names(rec$data$products)) {
            p <- rec$data$products[[nm]]
            if (!isTRUE(ns$isSavedWorkflowReference(p))) next
            hyd <- tryCatch(ns$hydrateSavedWorkflowEntity(manager$.context$store, p), error = function(e) NULL)
            v <- if (is.list(hyd$value)) hyd$value else hyd
            if (is.list(v) && "best_k" %in% names(v)) {
                return(list(source = "step value", product = nm, k = f(v$best_k), applied = f(v$ruv_applied),
                            reason = f(v$ruv_not_applied_reason)))
            }
        }
        list(note = "no product with best_k")
    })
}

#' The counted-request guard (lifecycle read 3 point 4, tightened in read 4): was the k of a completed RUV cell read?
#' `value` is the hook's value. k passes only when its VALUE is not NA, or RUV is recorded as not applied with a
#' reason. Proteomics: `best_k` of the saved value (or `ruv_applied` FALSE with `ruv_not_applied_reason`);
#' transcriptomics: `k` (or `applied` FALSE with a reason); lipidomics and metabolomics: `ruv.tsv`'s k for the
#' designs, the step value's `best_k` for the legacy arms, or an assay the kernel refused (read as `off`, the refusal
#' recorded). A note, an error or a missing record never passes.
k295KFound <- function(value, route) {
    if (is.null(value)) return(FALSE)
    if (route %in% c("lipid_canonical", "metab_lc")) {
        if (isTRUE(value$assay_without_factors)) return(TRUE)
        ko <- value$k_omics
        if (is.null(ko) || !is.null(ko$note) || !is.null(ko$error)) return(FALSE)
        return(!k295IsNa(ko$k) || (k295AllFalse(ko$applied) && !k295IsNa(ko$reason)))
    }
    if (startsWith(route, "prot")) {
        rec <- value$k_proteomics
        if (is.null(rec) || !is.null(rec$note) || !is.null(rec$error)) return(FALSE)
        return(!k295IsNa(rec$best_k) || (k295AllFalse(rec$ruv_applied) && !k295IsNa(rec$ruv_not_applied_reason)))
    }
    rec <- value$k_trx
    if (is.null(rec) || !is.null(rec$note) || !is.null(rec$error)) return(FALSE)
    !k295IsNa(rec$k) || (k295AllFalse(rec$applied) && !k295IsNa(rec$reason))
}

#' Record a guard stop: the first completed RUV cell without a readable k stops the request (the sentinel is read
#' at the start of every later cell and by the request's driver)
k295GuardStop <- function(run, route, option, value) {
    path <- file.path(Sys.getenv("K295_OUT"), "guard-stop.txt")
    if (!file.exists(path)) {
        writeLines(c(k295Now(), paste("run", run), paste("route", route), paste("option", option),
                     "the first completed RUV cell has no readable k: the request is stopped (lifecycle read 3, point 4)",
                     utils::capture.output(utils::str(value$k_proteomics %||% value$k_trx))), path)
    }
    invisible(path)
}

#' The completion hook of a cell (runs inside the session): reads the tables the way the harness would, except
#' that an assay the kernel refused is read as "off" (LC-02), and records the k fields (LC-05).
k295Hook <- function(ctx, route, option, cell_dir) {
    omic_tag <- if (startsWith(route, "prot")) "proteomics" else if (route == "trx_screen") "transcriptomics" else "other"
    want <- k295CellRuv(route, option)
    used <- want
    head <- ctx$observe()$head
    ns <- asNamespace("MultiScholaR")
    obj <- tryCatch(ns$withWorkflowStateScope(ctx$manager, function() ctx$manager$getState(head)),
                    error = function(e) NULL)
    no_factors <- FALSE
    if (want == "factors_in_model" && route %in% c("lipid_canonical", "metab_lc")) {
        unc <- tryCatch(obj@args$ruv_uncorrected_assays, error = function(e) NULL)
        if (is.null(unc)) { used <- "off"; no_factors <- TRUE }   # an assay the kernel refused keeps no factors
    }
    vals <- ctx$inputs$values
    num <- function(suffix, default) {
        id <- names(vals)[endsWith(names(vals), suffix)]
        v <- if (length(id)) suppressWarnings(as.numeric(vals[[id[[1L]]]])) else NA
        if (length(v) != 1L || is.na(v)) default else v
    }
    itsd <- names(vals)[endsWith(names(vals), "-apply_itsd")]
    tabs <- msrval::valReadArmTables(ctx$manager, ctx$paths, route, cell_dir, ruv = used,
                                     q_thresh = num("-da_q_val_thresh", 0.05),
                                     lfc_cutoff = num("-treat_lfc_cutoff", 0), model_state = head,
                                     itsd_applied = if (length(itsd)) isTRUE(vals[[itsd[[1L]]]]) else NA)
    k_omics <- if (route %in% c("lipid_canonical", "metab_lc") && !identical(used, "off")) {
        tryCatch({
            if (identical(used, "factors_in_model")) {
                r <- utils::read.delim(file.path(cell_dir, "ruv.tsv"), stringsAsFactors = FALSE)
                list(source = "ruv.tsv", k = paste(unique(as.character(r$k)), collapse = ","))
            } else {
                k295OmicsK(ctx$manager, route)
            }
        }, error = function(e) list(error = class(e)[[1L]], message = substr(conditionMessage(e), 1L, 200L)))
    }
    k_prot <- if (omic_tag == "proteomics") tryCatch(k295ProtRuv(ctx$manager),
        error = function(e) list(error = class(e)[[1L]], message = substr(conditionMessage(e), 1L, 200L)))
    k_trx <- if (omic_tag == "transcriptomics") tryCatch(k295TrxRuv(ctx$manager),
        error = function(e) list(error = class(e)[[1L]], message = substr(conditionMessage(e), 1L, 200L)))
    list(ruv_wanted = want, ruv_read_as = used, assay_without_factors = no_factors,
         k_proteomics = k_prot, k_trx = k_trx, k_omics = k_omics, tables = names(tabs))
}

k295RunCell <- function(cell) {
    t0 <- Sys.time()
    if (file.exists(file.path(Sys.getenv("K295_OUT"), "guard-stop.txt"))) {
        stop("k295_guard_stopped: an earlier cell of this request had no readable k", call. = FALSE)
    }
    run <- cell$run
    cell_dir <- file.path(Sys.getenv("K295_WORK"), run)
    rec_dir <- file.path(Sys.getenv("K295_OUT"), run)
    dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(rec_dir, recursive = TRUE, showWarnings = FALSE)
    env <- msrval::valTicketEnv(Sys.getenv("K295_PREP"))
    units <- readRDS(Sys.getenv("K295_UNITS"))
    unit <- units[[cell$unit]]
    if (is.null(unit)) stop(sprintf("unit %s is not prepared", cell$unit), call. = FALSE)
    variant <- cell[["variant"]] %||% "N1"
    design_id <- cell[["design"]] %||% "A"
    wc <- if (identical(design_id, "B")) env$workflowCall(unit, route = cell$route, design = "B") else
        env$workflowCall(unit, route = cell$route)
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
    if (identical(variant, "N2")) {       # N2: internal standards alone, between-sample normalisation "None" (VAL-457, 459, 460)
        why <- attr(forced, "reason")
        forced[["norm_method"]] <- "none"
        attr(forced, "reason") <- paste(c(why, "N2: between-sample normalisation None (internal standards alone)"), collapse = "; ")
    }
    script <- do.call(msrval::valActionScript, c(wc$script_args, list(ruv = built$ruv)))
    script <- k295AdjustScript(script, cell$route, cell$option)
    warn <- character()
    hook <- function(ctx) k295Hook(ctx, cell$route, cell$option, cell_dir)
    res <- withCallingHandlers(
        msrval::valRunWorkflow(script, wc$files, wc$design, arm = built$arm,
                               helpers = msrval::valGuiHelpers("."), forced_inputs = forced,
                               seed = as.integer(cell$seed), annotation = list(expected = "none"),
                               tables_dir = NULL, on_complete = hook, work_dir = file.path(cell_dir, "work"),
                               roles = roles, pkg_root = ".", record_messages = TRUE,
                               technical_replicates = isTRUE(wc$technical_replicates)),
        warning = function(w) { warn <<- c(warn, class(w)[[1L]]); invokeRestart("muffleWarning") })
    outcome <- switch(res$exit, completed = "completed", refused = "refused", "failed")
    if (identical(res$exit, "completed") && cell$option != "none" && !is.null(res$value) &&
            !isTRUE(res$value$assay_without_factors) && !k295KFound(res$value, cell$route)) {
        k295GuardStop(run, cell$route, cell$option, res$value)
    }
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
                induced = cell$induced, variant = variant, design = design_id, seed = as.integer(cell$seed), outcome = outcome,
                exit = res$exit, reason = res$reason, steps = steps, hook = res$hook, ruv_record = res$value,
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
