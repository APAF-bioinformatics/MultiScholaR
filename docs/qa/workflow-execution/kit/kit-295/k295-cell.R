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
        batch_in_model = , groups_all_features_batch = {      # U-01: the panel's design, set by the norm step's ruv_design input; msrval::valArmRuvDesign refuses both ids. The batch is entered in the design tab (k295BatchDesignScript); U-03 checks that the app applied it.
            a <- list(id = paste0("ruv_", option), kind = "workflow", options = list(MultiScholaR.ruv_design_panel = TRUE),
                      overrides = stats::setNames(list(option), paste0(prefix, "ruv_design")))
            list(arm = a, ruv = "either")
        },
        none = {
            a <- msrval::valArmRuvOff()
            list(arm = a, ruv = msrval::valArmRuvRun(a))
        },
        stop(sprintf("unknown option %s", option), call. = FALSE))
}

#' U-03: the two batch options, whose applied design is checked against the requested one
K295_BATCH_OPTIONS <- c("batch_in_model", "groups_all_features_batch")

#' The RUV design the app applied: `ruv_design` of the last step of the analysis record that holds it (NA when none)
k295AppliedDesign <- function(arec) {
    for (st in rev(arec$steps)) {
        v <- st$outcomes[["ruv_design"]]
        if (!is.null(v)) return(as.character(unlist(v)))
    }
    NA_character_
}

#' X-01: a completed batch cell is a reset only when the hook returned a value; a hook failure (no value) is not a reset, and the guard stops on it
k295ResetCell <- function(exit, value, option) identical(exit, "completed") && !is.null(value) && k295DesignReset(option, value$applied_design)

#' F8 (Addendum 8): the batch declaration of the saved design, by the landed `omicBatchDeclaration(design, group_column)` (passed in as `declare`):
#' the class (`not_declared` when no batch was entered) and the inestimable group pairs as "A|B" names. Never a count (`n_levels`, `residual_df`).
k295BatchDeclaration <- function(arec, declare) {
    none <- list(class = NA_character_, inestimable_pairs = character())
    d <- arec$design
    rows <- tryCatch(as.data.frame(d$rows, stringsAsFactors = FALSE), error = function(e) NULL)
    if (is.null(rows) || !is.data.frame(rows) || !nrow(rows)) return(none)
    bd <- tryCatch(declare(rows, d$group_id), error = function(e) NULL)
    if (is.null(bd)) return(none)
    list(class = if (isTRUE(bd$declared)) as.character(bd$class) else "not_declared",
         inestimable_pairs = paste(bd$inestimable_pairs$group_a, bd$inestimable_pairs$group_b, sep = "|")[seq_len(nrow(bd$inestimable_pairs))])
}

#' KIT-295 run 3 (VAL-982, R3-03): the design options that apply the design they name. A completed cell of one of them whose applied design is not that
#' design (or is not readable) did not apply what was asked: the cell fails visibly (`k295_design_not_applied`), it is never counted as completed with k = 0.
K295_DESIGN_ARMS <- c("first_pass_nulls", "groups_all_features", "supplied_controls", "technical_replicates")
k295DesignDegraded <- function(option, applied) {
    option %in% K295_DESIGN_ARMS && (!length(applied) || all(is.na(applied)) || any(applied != option, na.rm = TRUE))
}

#' KIT-435 D-05 (KIT-441 bound builds): a `none` cell applies no design: a recorded applied design other than absent/NA/"none", or a DA formula with a term
#' beyond the group id, means a batch was applied to a cell that must not have one; the cell fails visibly (`k295_design_not_applied`).
k295NoneBatchApplied <- function(option, applied, formula, group_id = "group") {
    if (!identical(option, "none")) return(FALSE)
    design_set <- length(applied) && any(!is.na(applied) & nzchar(applied) & applied != "none")
    extra <- length(formula) == 1L && !is.na(formula) && nzchar(formula) &&
        length(setdiff(tryCatch(all.vars(stats::as.formula(formula)), error = function(e) character()), group_id)) > 0L
    isTRUE(design_set) || isTRUE(extra)
}

#' U-03: a batch option whose applied design is not the requested one (or is not readable) was reset by the app; the cell is
#' `invalid_option_reset`, never scored and reported. Any other option is not checked here.
k295DesignReset <- function(option, applied) {
    option %in% K295_BATCH_OPTIONS && (!length(applied) || all(is.na(applied)) || any(applied != option, na.rm = TRUE))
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
    obj <- fp$states[[st]]
    h <- function(x) digest::digest(x, algo = "sha256")
    sub <- function(label, x) if (is.list(x) && length(x)) stats::setNames(lapply(x, h), paste0(label, ":", names(x) %||% seq_along(x))) else list()
    parts <- if (is.null(obj)) list() else c(list(class = h(obj$class), rows = h(obj$rows), summary = h(obj$summary_sha256),
                                                  fasta = h(obj$fasta_sha256)),
                                              sub("components", obj$components), sub("support", obj$support), sub("products", obj$products))
    list(state = st, held = names(fp$states), parts = parts,
         sha256 = if (st %in% names(fp$states)) h(obj) else NA_character_)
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
    # KIT-317 (KIT-314 arms): the batch term alone leaves no W and the matrix is the pre-RUV one; the groups design with the batch keeps W in the model.
    # Provisional until KIT-314 lands and the cell tables are read once (slot S3).
    if (option == "batch_in_model") return("off")
    if (option == "groups_all_features_batch") option <- "groups_all_features"      # the same read as the groups design of the route (M-05), so A and BD cells are read alike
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

#' KIT-317 S3 (PROVISIONAL until KIT-314 lands and one L0 run reads it): the design step of a design BD cell enters the declared batch (the unit's
#' `batch_main` column of plan-config.tsv) through the design tab's own input, as KIT-314's tests do (`batch_value`, `assign_batch`; origin/kit-314
#' `R/mod_omic_design_builder.R`), one level at a time, and then runs the route's own design step unchanged (its prefix, `tech_rep` and `match` stay the
#' route's: U-02). The builder prefix is the step's own (`design-builder-` for DIA, trx, lipid and metabolomics; `design_matrix-builder-` for the
#' proteomics LFQ and TMT routes: msrval `scripts.R`), read from the step's save button. The declared sample names are mapped to the names the builder
#' offers (`e2e_match_available_values`, as the design step's `match` does) before they are entered. An unnamed batch column or one the design lacks stops
#' the cell with a classed message (nothing is run on an invented batch).
#' The workflow's design plus the unit's own design file's other columns (the nuisance and batch columns), matched on the sample name without case
k295MergeDesign <- function(design, design_path) {
    base <- as.data.frame(design, stringsAsFactors = FALSE)
    full <- if (!is.null(design_path) && file.exists(design_path)) utils::read.delim(design_path, check.names = FALSE, stringsAsFactors = FALSE, quote = "") else NULL
    if (!is.null(full) && "sample" %in% names(full) && "sample" %in% names(base)) {
        extra <- setdiff(names(full), names(base))
        at <- match(tolower(as.character(base$sample)), tolower(as.character(full$sample)))
        for (e in extra) base[[e]] <- full[[e]][at]
    }
    base
}

k295BatchDesignScript <- function(script, design, batch_col) {
    if (is.null(batch_col) || is.na(batch_col) || !nzchar(batch_col) || !(batch_col %in% names(design)))
        stop("k317_bd_no_batch_column: design BD needs the declared batch column of the unit's design", call. = FALSE)
    for (i in seq_along(script$steps)) {
        if (!identical(script$steps[[i]]$id, "design")) next
        pre <- sub("save_results$", "", script$steps[[i]]$press[[1L]])
        script$steps[[i]]$run <- local({
            run0 <- script$steps[[i]]$run; pre <- pre
            function(api) {
                offered <- api$choices(paste0(pre, "selected_runs"))
                samples <- as.character(design$sample)
                if (length(offered)) samples <- as.character(api$helpers$e2e_match_available_values(samples, offered))
                by_batch <- split(samples, as.character(design[[batch_col]]))
                for (k in seq_along(by_batch)) {
                    api$set(stats::setNames(list(by_batch[[k]], names(by_batch)[[k]]), paste0(pre, c("selected_runs", "batch_value"))))
                    api$press(paste0(pre, "assign_batch"))
                }
                run0(api)
            }
        })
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
        if (is.null(ref)) {      # no corrected state on a completed cell: never accepted as "not applied" (KIT-305: a failed RUV stops the journey, so the cell ends refused)
            return(list(note = paste0("no ", prefix, "_ruv_corrected state"), no_corrected_state = TRUE))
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

#' The class of an app message by the pattern table (`message-patterns.tsv`; the runner maps messages to classes by
#' pattern, so the table is rechecked against the final wording before the declaration; rows with an empty pattern are
#' still to be filled and never match). Returns NA when no pattern matches.
k295ClassFromMessage <- function(message, table = NULL) {
    if (is.null(table)) {
        root <- Sys.getenv("K295_ROOT"); root <- if (nzchar(root)) root else "."
        table <- utils::read.delim(file.path(root, "docs/qa/workflow-execution/kit/kit-295/message-patterns.tsv"),
                                   colClasses = "character", na.strings = character(), quote = "")
    }
    message <- as.character(message)
    if (!length(message) || all(is.na(message))) return(NA_character_)
    msg <- paste(message[!is.na(message)], collapse = " ")
    for (i in seq_len(nrow(table))) {
        if (nzchar(table$pattern[[i]]) && grepl(table$pattern[[i]], msg)) return(table$class[[i]])
    }
    NA_character_
}

#' The refusal of a cell that did not complete, from its steps (lifecycle read 7): the LAST step whose message matches the
#' pattern table, whatever that step's outcome (the app shows its KIT-305 stop as a notice from a step that reports ok),
#' excluding the ITSD step (`qc_itsd`, whose refusal is forced off by the runner on metabolomics, KIT-166 G-M6). When no
#' message matches, a step the harness marked refused still gives the step, with class NA.
k295MapRefusal <- function(steps, table = NULL) {
    none <- list(step = NA_character_, class = NA_character_)
    if (!is.data.frame(steps) || !nrow(steps) || !"message" %in% names(steps)) return(none)
    for (i in rev(seq_len(nrow(steps)))) {
        if (identical(as.character(steps$step[[i]]), "qc_itsd")) next
        cls <- k295ClassFromMessage(steps$message[[i]], table)
        if (!is.na(cls)) return(list(step = as.character(steps$step[[i]]), class = cls))
    }
    refused <- which(steps$outcome == "refused" & steps$step != "qc_itsd")
    if (length(refused)) return(list(step = as.character(steps$step[[max(refused)]]), class = NA_character_))
    none
}

#' Lifecycle read 7: the supplied list as the runner holds it against the app's own count of what it listed and found
#' (the analysis record's `ruv_control_list_count` and `ruv_control_list_found`). A mismatch is the app splitting or
#' dropping entries; the check is made on every supplied cell and never changes the cell's outcome.
k295ControlsCheck <- function(arec, runner_ids = NULL) {
    if (is.null(runner_ids)) return(NULL)
    first <- function(name) {
        for (st in arec$steps) { v <- st$outcomes[[name]]; if (!is.null(v) && length(v)) return(suppressWarnings(as.integer(v[[1L]]))) }
        NA_integer_
    }
    raw <- function(name) { for (st in arec$steps) { v <- st$outcomes[[name]]; if (!is.null(v) && length(v)) return(v) }; NULL }
    um <- raw("ruv_control_list_unmatched")      # KIT-317 amendment (R-01): counts only; the entries stay in the job
    n_um <- if (is.null(um)) NA_integer_ else if (is.list(um) && !is.null(um$count)) as.integer(um$count) else length(unlist(um))
    rs <- raw("ruv_control_list_not_found_reasons")
    kept_last <- NA_integer_      # C5: the protected_kept of the LAST protected filter in the record
    for (st in arec$steps) { v <- st$outcomes[["protected_kept"]]; if (length(v) == 1L) kept_last <- suppressWarnings(as.integer(v)) }
    list(runner_listed = length(unique(runner_ids)), app_listed = first("ruv_control_list_count"),
         app_found = first("ruv_control_list_found"), app_unmatched = n_um,
         app_reasons = if (is.null(rs)) NULL else as.list(unlist(rs)),      # a named list: jsonlite writes an object, an atomic vector would lose its names
         app_left_out_merged = first("ruv_control_rows_left_out_merged"), app_left_out_were_controls = first("ruv_control_rows_left_out_were_controls"),
         app_kept_by_exemption = first("ruv_control_count_kept_by_exemption"), app_last_protected_kept = kept_last)
}

#' The same check for a cell that stopped at the app's declaration check: the app's own count is in its message
#' ("none of the N listed control identifiers ..."; found 0).
k295ControlsCheckFromMessage <- function(steps, runner_ids = NULL, log_lines = NULL) {
    if (is.null(runner_ids)) return(NULL)
    pat <- "none of the [0-9]+ listed control identifiers"
    m <- character()
    if (length(log_lines)) m <- regmatches(log_lines, regexpr(pat, log_lines))
    if (!length(m) && is.data.frame(steps) && "message" %in% names(steps)) m <- regmatches(steps$message, regexpr(pat, steps$message))
    if (!length(m)) return(NULL)
    n <- as.integer(sub("none of the ([0-9]+) .*", "\\1", m[[length(m)]]))
    list(runner_listed = length(unique(runner_ids)), app_listed = n, app_found = 0L)
}

#' The cell's k as one string, whichever reader gave it (proteomics `best_k`, transcriptomics `k`, omics `k`); NA for none.
k295KValue <- function(value) {
    for (v in list(value$k_proteomics$best_k, value$k_trx$k, value$k_omics$k)) {
        if (!is.null(v) && length(v) && !is.na(v[[1L]])) return(paste(unlist(v), collapse = ","))
    }
    NA_character_
}

#' Counts of a cell's differential-abundance table for the owner (`da.tsv` of the harness: assay, contrast, log2fc, p,
#' called_own, the app's own call at its own q and lfc): one row per assay and contrast with the features tested
#' (non-NA p), those called, the up and the down among them, and k. Counts only: no identifier, no value.
k295DaCounts <- function(da, k = NA_character_) {
    key <- paste(da$assay, da$contrast, sep = "\r")
    called <- as.character(da$called_own) %in% c("TRUE", "T", "true")
    lfc <- suppressWarnings(as.numeric(da$log2fc))
    rows <- lapply(unique(key), function(g) {
        i <- key == g
        data.frame(assay = as.character(da$assay[i][[1L]]), contrast = as.character(da$contrast[i][[1L]]),
                   tested = sum(!is.na(suppressWarnings(as.numeric(da$p[i])))), significant = sum(called[i]),
                   up = sum(called[i] & !is.na(lfc[i]) & lfc[i] > 0), down = sum(called[i] & !is.na(lfc[i]) & lfc[i] < 0),
                   k = as.character(k), stringsAsFactors = FALSE)
    })
    if (length(rows)) do.call(rbind, rows) else data.frame(assay = character(), contrast = character(), tested = integer(),
        significant = integer(), up = integer(), down = integer(), k = character(), stringsAsFactors = FALSE)
}

#' Is each control name among the identifiers of a state? Compared case-insensitively: the table's spelling of a control (Table S1: "Glycocholic acid") is
#' capitalised while the data's identifier is lowercase ("glycocholic acid"); an exact comparison reported a control as absent from every state (KIT-295 redo, found
#' by the names-only investigation). Names only.
k295PresentCaseless <- function(names, have) tolower(as.character(names)) %in% tolower(as.character(have))

#' Names-only trace of a supplied control list through the states of the journey (KIT-298, the 7 of 11 controls that are not
#' in `metab_qc_complete`): for each state the history holds, which control names are among the metabolite identifiers of the
#' state's assays. Names and TRUE or FALSE only; the names are the public tables' (KIT-166 Table S1).
k295ControlsTrace <- function(manager, ns, ids, history) {
    rows <- list()
    for (s in unique(history)) {
        obj <- tryCatch(ns$withWorkflowStateScope(manager, function() manager$getState(s)), error = function(e) NULL)
        if (!isS4(obj) || !methods::.hasSlot(obj, "metabolite_data")) next
        col <- obj@metabolite_id_column
        have <- unique(unlist(lapply(obj@metabolite_data, function(d) {
            if (is.data.frame(d) && col %in% names(d)) as.character(d[[col]]) else character()
        })))
        rows[[length(rows) + 1L]] <- data.frame(control = ids, state = s, present = k295PresentCaseless(ids, have), stringsAsFactors = FALSE)
    }
    if (length(rows)) do.call(rbind, rows) else NULL
}

#' Whether the cell's W is read from the head state's design matrix (D4-01): the W-in-model options of proteomics and transcriptomics, and the
#' transcriptomics legacy cells (the RUVs state keeps W_1..W_k in its design, R/utils_workflow_trx_declarations.R:498).
k295WantsWFromDesign <- function(omic_tag, option) {
    omic_tag %in% c("proteomics", "transcriptomics") &&
        (option %in% c("groups_all_features", "groups_all_features_batch", "first_pass_nulls", "supplied_controls", "technical_replicates", "legacy_covariates") ||
             (identical(omic_tag, "transcriptomics") && option %in% c("legacy_automatic", "legacy_manual")))
}

#' The factors W of the head state (Declaration read 2, SC-02): `W1..Wk` (proteomics, limpa; transcriptomics `W_1..W_k`) in the
#' state's design matrix, as a long table: sample, factor, w (sample x factor; never feature-level). NULL when the design holds none.
k295WFromDesign <- function(design_matrix, sample_id = NULL) {
    if (!is.data.frame(design_matrix)) return(NULL)
    wc <- grep("^W_?[0-9]+$", names(design_matrix), value = TRUE)
    if (!length(wc)) return(NULL)
    sid <- if (!is.null(sample_id) && length(sample_id) == 1L && sample_id %in% names(design_matrix)) sample_id else names(design_matrix)[[1L]]
    samples <- as.character(design_matrix[[sid]])
    do.call(rbind, lapply(wc, function(w) data.frame(sample = samples, factor = w, w = as.numeric(design_matrix[[w]]),
                                                     stringsAsFactors = FALSE)))
}

#' Append the W rows to the cell's `ruv.tsv` (columns of the file kept; the other cells of a row NA) and return a count record.
k295AppendW <- function(w_long, cell_dir, design, k) {
    if (is.null(w_long) || !nrow(w_long)) return(list(n_factors = 0L, n_samples = 0L))
    path <- file.path(cell_dir, "ruv.tsv")
    old <- if (file.exists(path)) utils::read.delim(path, stringsAsFactors = FALSE) else NULL
    add <- data.frame(assay = "all", design = design, k = k, controls_n = NA, controls_share = NA, features_tested = NA,
                      fallback = "w_from_design_matrix", w_long, stringsAsFactors = FALSE)
    cols <- union(names(old %||% add), names(add))
    fill <- function(d) { for (m in setdiff(cols, names(d))) d[[m]] <- NA; d[, cols, drop = FALSE] }
    out <- if (is.null(old)) fill(add) else rbind(fill(old), fill(add))
    k295Write(out, path)
    list(n_factors = length(unique(w_long$factor)), n_samples = length(unique(w_long$sample)))
}

#' The design the scorer reads when the workflow sums technical libraries (R3-09). The collapse takes the DECLARED unit column
#' (`unit_col`, the plan config's `rep_col`), never a column found by search. It is refused (the design is returned unchanged, with the
#' reason in `attr(, "diag")`) when the keys (lowercased, the leading zeros of a number removed: `A_01` and `A_1` agree) of the unit values or of
#' the matrix columns are not injective (`A_01` and `A_1`, `0.05` and `0.5` would merge), or when `group` or a plan column varies
#' within a unit. `matrix_columns` should be the superset (`matrix_pre_ruv.tsv`'s columns plus `matrix.tsv`'s). The diag holds the
#' counts: `key_collisions`, `nonconstant_units`, and `na_cells` per column of `group` and `plan_cols`.
k295CollapseDesign <- function(design, matrix_columns, unit_col = NULL, plan_cols = character()) {
    mc <- setdiff(as.character(matrix_columns), c("feature_id", "assay"))
    key <- function(x) gsub("(^|[^0-9])0+([0-9])", "\\1\\2", tolower(as.character(x)))
    hit <- function(v) all(key(mc) %in% key(v))
    diag <- list(refused = FALSE, reason = NA_character_, key_collisions = 0L, nonconstant_units = 0L, na_cells = integer())
    ret <- function(d, ...) { attr(d, "diag") <- utils::modifyList(diag, list(...)); d }
    if (!length(mc) || !is.data.frame(design) || !"sample" %in% names(design)) return(ret(design))
    cols <- intersect(c("group", plan_cols), names(design))
    na <- vapply(cols, function(cc) sum(is.na(design[[cc]]) | !nzchar(as.character(design[[cc]]))), 1L)
    diag$na_cells <- stats::setNames(as.integer(na), cols)
    if (hit(design$sample)) return(ret(design))
    if (is.null(unit_col) || !nzchar(unit_col)) return(ret(design))                      # no declared unit column: nothing is searched
    if (!unit_col %in% names(design)) return(ret(design, refused = TRUE, reason = "the declared unit column is not in the design"))
    v <- as.character(design[[unit_col]])
    uv <- unique(v)
    coll <- (length(uv) - length(unique(key(uv)))) + (length(mc) - length(unique(key(mc))))
    if (coll > 0L) return(ret(design, refused = TRUE, reason = "keys are not injective", key_collisions = as.integer(coll)))
    if (!hit(uv)) return(ret(design, refused = TRUE, reason = "the declared unit column does not cover the matrix columns"))
    nonconst <- 0L
    for (cc in cols) nonconst <- nonconst + sum(vapply(split(as.character(design[[cc]]), v), function(x) length(unique(x[!is.na(x)])) > 1L, logical(1)))
    if (nonconst > 0L) return(ret(design, refused = TRUE, reason = "a column varies within a unit", nonconstant_units = as.integer(nonconst)))
    d <- design[!duplicated(v), , drop = FALSE]
    d$sample <- mc[match(key(d[[unit_col]]), key(mc))]
    ret(d[!is.na(d$sample), , drop = FALSE])
}

#' Declaration read 2, schema check (counts only): the design's samples against the matrix's columns, with and without case.
k295SchemaCheck <- function(design_samples, matrix_columns) {
    d <- as.character(design_samples); m <- setdiff(as.character(matrix_columns), c("feature_id", "assay"))
    exact <- sum(d %in% m); lower <- sum(tolower(d) %in% tolower(m))
    list(design_n = length(d), matrix_n = length(m), matched_exact = exact, matched_lowercased = lower,
         unmatched_design = length(d) - lower, unmatched_matrix = length(m) - sum(tolower(m) %in% tolower(d)),
         case_only = lower - exact)
}

#' The map of the app's contrast labels to the declared pairs (names only): a label belongs to a pair when both groups' names
#' occur in it.
k295ContrastLabels <- function(app_labels, declared_pairs) {
    labs <- unique(as.character(app_labels))
    rows <- lapply(labs, function(l) {
        hit <- Filter(function(p) all(vapply(as.character(p), function(g) grepl(g, l, fixed = TRUE), logical(1))), declared_pairs)
        p <- if (length(hit)) as.character(hit[[1L]]) else NULL
        # R3-11 (writer side): orientation of the app's label against the declared pair: the first declared group precedes the second
        ori <- if (is.null(p)) NA_character_ else if (as.integer(regexpr(p[[1L]], l, fixed = TRUE)) < as.integer(regexpr(p[[2L]], l, fixed = TRUE))) "same" else "reversed"
        data.frame(app_label = l, declared = if (length(hit)) paste(p, collapse = "|") else NA_character_,
                   matched = length(hit) > 0L, orientation = ori, stringsAsFactors = FALSE)
    })
    if (length(rows)) do.call(rbind, rows) else data.frame(app_label = character(), declared = character(), matched = logical(), orientation = character())
}

#' Where a cell's `da-counts.tsv` goes (R3-12): the output folder only in `score` mode; otherwise the cell's private folder, so the counts
#' stay sealed until the declaration is committed.
k295DaCountsPath <- function(mode, rec_dir, cell_dir) {
    if (identical(mode, "score")) file.path(rec_dir, "da-counts.tsv") else file.path(cell_dir, "private", "da-counts.tsv")
}

#' Counts of the tested ids by the preparation's own `featureKey` status (ok, unmapped, ambiguous): how many reach a truth key.
#' Counts only; best effort (a preparation whose key state is not loaded gives a note).
k295TruthCoverage <- function(env, ids, dataset = NULL) {
    ids <- unique(as.character(ids))
    res <- tryCatch({
        f <- env$featureKey
        r <- if (!is.null(dataset) && "dataset" %in% names(formals(f))) f(ids, "app", dataset) else f(ids, "app")
        tb <- table(factor(as.character(r$status), levels = c("ok", "unmapped", "ambiguous")))
        list(n_tested = length(ids), ok = unname(tb[["ok"]]), unmapped = unname(tb[["unmapped"]]), ambiguous = unname(tb[["ambiguous"]]),
             note = NA_character_)
    }, error = function(e) list(n_tested = length(ids), ok = NA_integer_, unmapped = NA_integer_, ambiguous = NA_integer_,
                                note = paste("featureKey:", class(e)[[1L]])))
    res
}

#' Mask the digits of any log line that could carry a call count (P2-09): a line naming significance, a volcano highlight or an up and down pair has every digit
#' replaced by `<n>`; the other lines are returned unchanged. GitHub Actions logs of a public repository are public.
#' One `key=value` extra argument of a preparation: a comma list of integers becomes an integer vector (KIT-166 `c_levels = 0,2` must be numeric), anything else a character vector.
k295ParseExtraValue <- function(v) {
    parts <- strsplit(v, ",", fixed = TRUE)[[1L]]
    if (length(parts) && all(grepl("^[0-9]+$", parts))) as.integer(parts) else parts
}

k295MaskLines <- function(lines) {
    lines <- as.character(lines)
    hit <- grepl("significant|glimma|highlight|differentially|[( ]up[, ].*down|[0-9] up\\b", lines, ignore.case = TRUE)
    lines[hit] <- gsub("[0-9]+", "<n>", lines[hit])
    lines
}

#' The kernel's factor record per assay as atomic fields, with `k` forced (R3-01): an assay whose record holds no finite k (refused or
#' without factors) gets k "0" and keeps its `status`, so a mixed-refusal cell scores each assay with its own k.
k295FactorsPerAssay <- function(fa) {
    if (!is.list(fa)) return(NULL)
    lapply(fa, function(a) {
        o <- lapply(a[vapply(a, function(x) is.atomic(x) && length(x) <= 3L, logical(1))], function(x) paste(format(x), collapse = ","))
        kk <- suppressWarnings(as.numeric(o$k %||% NA))
        if (length(kk) != 1L || !is.finite(kk)) o$k <- "0"
        # P2-04: a refused assay carries a note, so a k of 0 is never read as a chosen RUV-off
        if (grepl("refus", paste(o$status %||% ""), ignore.case = TRUE))
            o$note <- "assay refused by the kernel: no factors; k recorded as 0 (the assay is scored as RUV off), not a chosen k"
        o
    })
}

#' Limpa correction mode (lifecycle read 5, point 3a): the RUV step's outcomes as the analysis record reads them
#' (R/utils_workflow_analysis_record.R:201-224, the operation `protein_ruv_covariates`), not a product lookup.
k295LimpaFromRecord <- function(record) {
    f <- function(v) if (is.null(v)) NA_character_ else paste(format(unlist(v)), collapse = ",")
    if (is.null(record) || !is.list(record$steps)) return(list(note = "no analysis record"))
    for (st in record$steps) {
        if (identical(st$operation, "protein_ruv_covariates")) {
            o <- st$outcomes
            return(list(state = "analysis record: protein_ruv_covariates", product = "step outcomes",
                        best_k = f(o$k %||% o$ruv_k), ruv_k_rule = f(o$ruv_k_rule), ruv_k_estimate = f(o$ruv_k_estimate),
                        ruv_applied = f(o$ruv_applied), ruv_not_applied_reason = f(o$ruv_not_applied_reason),
                        ruv_mode = f(o$ruv_mode),
                        # M2's W-group association: the off read path writes no ruv.tsv, so it comes from the record (R/utils_workflow_analysis_record.R:224)
                        ruv_group_association = if (any(grepl("association", names(o)))) paste(
                            sprintf("%s=%s", names(o)[grepl("association", names(o))], vapply(o[grepl("association", names(o))], f, "")),
                            collapse = "; ") else NA_character_))
        }
    }
    list(note = "no protein_ruv_covariates step in the record")
}

#' The analysis record's check before it is written (lifecycle read 5, point 3c): no feature-level values. Control
#' identifier lists (a name containing control, protected, not_tested or no_corrected_intensity) are replaced by their count and sha256; no atomic vector may hold more than `max_len` values and the record
#' no more than `max_values` in all (a feature table holds thousands). `ok` FALSE: the record is withheld.
k295RecordSanitise <- function(x) {
    if (is.list(x) && !is.data.frame(x)) {
        nm <- names(x)
        # the app's parameter records are `{name, value}`: a record whose `name` carries control, protected, not_tested or no_corrected_intensity has its `value` held as count and sha256
        pn <- x[["name"]]
        if (is.character(pn) && length(pn) == 1L && grepl("control|protected|not_tested|no_corrected_intensity", pn, ignore.case = TRUE) && !is.null(x[["value"]]) && length(unlist(x[["value"]])) > 1L) {
            vals <- sort(unique(as.character(unlist(x[["value"]]))))
            x["value"] <- list(list(count = length(unlist(x[["value"]])), sha256 = digest::digest(vals, algo = "sha256")))
            return(x)
        }
        for (i in seq_along(x)) {
            # `x[i] <- list(...)`, not `x[[i]] <- ...`: assigning NULL with [[<- deletes the element and shifts the
            # indices (the subscript-out-of-bounds that ended every hook of the first preview runs)
            # lifecycle read 7: ANY element whose name contains "control", "protected", "not_tested" or "no_corrected_intensity", at any depth, with more than one value, is held as
            # its count and the sha256 of its sorted unique values (a scalar, such as a control count or rule, stays as it is)
            if (!is.null(nm) && nzchar(nm[[i]]) && grepl("control|protected|not_tested|no_corrected_intensity", nm[[i]], ignore.case = TRUE) && length(x[[i]]) > 1L) {
                vals <- sort(unique(as.character(unlist(x[[i]]))))
                x[i] <- list(list(count = length(unlist(x[[i]])), sha256 = digest::digest(vals, algo = "sha256")))
            } else {
                x[i] <- list(k295RecordSanitise(x[[i]]))
            }
        }
    }
    x
}
k295RecordCheck <- function(record, max_len = 400L, max_values = 20000L) {
    n <- 0L; longest <- 0L; where <- NA_character_; by_section <- numeric(0)
    # an unnamed list position carries the element's own `name`, else its `operation` (a schema or registry name, never a value)
    tag <- function(e) {
        if (!is.list(e) || is.null(names(e))) return("")
        for (f in c("name", "operation")) {
            v <- e[[f]]
            if (is.character(v) && length(v) == 1L && !is.na(v) && nzchar(v)) return(paste0("(", v, ")"))
        }
        ""
    }
    walk <- function(x, path = "", depth = 0L, section = "") {
        if (is.list(x)) {
            nm <- names(x)
            for (i in seq_along(x)) {
                np <- paste0(path, "/", if (!is.null(nm) && nzchar(nm[[i]])) nm[[i]] else paste0("#", tag(x[[i]])))
                walk(x[[i]], np, depth + 1L, if (depth < 2L) np else section)
            }
        } else {
            n <<- n + length(x)
            if (length(x) > longest) { longest <<- length(x); where <<- path }
            key <- if (nzchar(section)) section else path
            by_section[key] <<- (if (key %in% names(by_section)) by_section[[key]] else 0) + length(x)
        }
    }
    walk(record)
    len_bad <- longest > max_len; tot_bad <- n > max_values
    list(ok = is.list(record) && !len_bad && !tot_bad, longest = longest, values = n, where = where,
         where_total = if (length(by_section)) names(by_section)[which.max(by_section)] else NA_character_,      # the section (depth 2) holding the most values
         limit = if (len_bad && tot_bad) "len+total" else if (len_bad) "len" else if (tot_bad) "total" else "")
}

#' KIT-317: the label of a withheld record for l0-status.tsv: for `len` the path of the longest vector, for `total` the depth-2 section holding the most
#' values, for both the two joined; an unnamed position shows `#(name or operation)`; tab, CR and LF removed, each run of digits masked as one `#`;
#' then the limit that failed (`len`, `total` or `len+total`). Never a value or a count.
k295WithheldLabel <- function(chk) {
    p <- switch(chk$limit, len = chk$where, total = chk$where_total, `len+total` = paste0(chk$where, " + ", chk$where_total), chk$where)
    paste0(gsub("[0-9]+", "#", gsub("[\t\r\n]", "", as.character(p))), " [", chk$limit, "]")
}

#' KIT-317 SC-7 (H-01 d): a `batch_in_model` cell applies no RUV, so every omic records k = 0 and not applied, in the shape the scorer reads
#' (`scKFromRecord`: k_proteomics$best_k and ruv_applied, k_trx$k and applied, k_omics$k and applied).
k295BatchInModelK <- function(omic_tag, route) {
    list(k_prot = if (identical(omic_tag, "proteomics")) list(best_k = "0", ruv_applied = "FALSE"),
         k_trx = if (identical(omic_tag, "transcriptomics")) list(k = "0", applied = "FALSE"),
         k_omics = if (route %in% c("lipid_canonical", "metab_lc")) list(source = "batch_in_model", k = "0", applied = "FALSE"))
}

#' KIT-317 S5 (VAL-588): the feature identifiers of a state's object at import level, by omic: proteomics protein_quant_table (protein_id_column),
#' transcriptomics count_data (gene_id_column), lipidomics lipid_data and metabolomics metabolite_data (their id columns, per assay). Returns a
#' data frame (assay, id) of the unique identifiers, or NULL when the object holds none.
k295StateFeatureIds <- function(obj, omic) {
    if (!isS4(obj)) return(NULL)
    get <- function(slot) if (methods::.hasSlot(obj, slot)) methods::slot(obj, slot) else NULL
    one <- function(tab, col) if (is.data.frame(tab) && is.character(col) && length(col) == 1L && col %in% names(tab)) unique(as.character(tab[[col]][!is.na(tab[[col]])])) else NULL
    per_assay <- function(lst, col) {
        if (!is.list(lst) || is.data.frame(lst) || !length(lst)) return(NULL)
        rows <- lapply(seq_along(lst), function(i) { v <- one(lst[[i]], col); if (length(v)) data.frame(assay = if (is.null(names(lst))) as.character(i) else names(lst)[[i]], id = v, stringsAsFactors = FALSE) })
        rows <- Filter(Negate(is.null), rows)
        if (length(rows)) do.call(rbind, rows)
    }
    switch(omic,
           proteomics = {      # a protein object (LFQ, TMT import) holds protein_quant_table; the DIA and limpa import state is a peptide object (peptide_data[[protein_id_column]])
               v <- if (methods::.hasSlot(obj, "protein_quant_table")) one(get("protein_quant_table"), get("protein_id_column")) else one(get("peptide_data"), get("protein_id_column"))
               if (length(v)) data.frame(assay = "", id = v, stringsAsFactors = FALSE)
           },
           transcriptomics = { cd <- get("count_data"); v <- one(if (is.list(cd) && !is.data.frame(cd)) cd[[1L]] else cd, get("gene_id_column")); if (length(v)) data.frame(assay = "", id = v, stringsAsFactors = FALSE) },
           lipidomics = per_assay(get("lipid_data"), get("lipid_id_column")),
           metabolomics = per_assay(get("metabolite_data"), get("metabolite_id_column")))
}

#' KIT-317 N-01: the import state of each route, by name (R/utils_omic_gui_config.R `state_name`): DIA and limpa import a peptide object (raw_data_s4),
#' LFQ and TMT a protein object (protein_s4_initial), the others their own raw state.
k295ImportStateName <- function(route) {
    switch(route, prot_dia = , prot_dia_limpa = "raw_data_s4", prot_lfq = , prot_lfq_fragpipe = , prot_tmt = "protein_s4_initial",
           trx_screen = "trx_raw_data_s4", lipid_canonical = "lipid_raw_data_s4", metab_lc = "metab_raw_data_s4", NULL)
}

#' The identifiers of the route's named import state, as a data frame (assay, id), with attribute `state` (the name found). Refuses with a class
#' (k317_import_state_absent) when the state is not in the history or holds no identifiers: it never falls through to a later state.
k295ImportIds <- function(manager, ns, history, omic, route) {
    nm <- k295ImportStateName(route)
    refuse <- function(why) stop(structure(class = c("k317_import_state_absent", "error", "condition"), list(message = paste0("k317_import_state_absent: ", why), call = NULL)))
    if (is.null(nm)) refuse("no import state is named for the route")
    hist <- as.character(history)
    hit <- hist[hist == nm]
    if (!length(hit)) hit <- hist[endsWith(hist, paste0("_", nm))]
    if (length(unique(hit)) != 1L) refuse("the named import state is not in the history")
    obj <- ns$withWorkflowStateScope(manager, function() manager$getState(hit[[1L]]))
    ids <- k295StateFeatureIds(obj, omic)
    if (is.null(ids) || !nrow(ids)) refuse("the named import state holds no identifiers")
    attr(ids, "state") <- hit[[1L]]
    ids
}


# ---- KIT-448: the capture of the application's moderated fit inside the cell session (VAL-1125 (a), VAL-1126 D8) -----------------------------------------
# Under `K448_FIT_CAPTURE=1`, on proteomics routes only. The package is not changed. Two sources, both read inside the session's own process:
#   store_fit  the moderated fit the DA step saves per contrast in the workflow store as a scientific product (`public_result$fit.eb`), read by the hook;
#   kernel_fit a recorder that wraps the two moderation kernels (`applyProtDaContrastModel`, `moderateDpcDaContrastFit`) in the package namespace for the duration of
#              the cell and keeps what they return (the limpa route's fit is returned and dropped, so the store holds none).
# Everything goes to one private file of the cell folder, `fit-stats.tsv`, and a counts-only `fit-capture.tsv`; neither is in an artifact or a commit. A capture that
# fails never touches the cell: the hook's value is unchanged and the failure is a row of `fit-capture.tsv`.
K448_REC <- new.env()
K448_REC$fits <- list()
K448_REC$orig <- list()
K448_KERNELS <- list(applyProtDaContrastModel = c("moderated_fit", "public_fit"), moderateDpcDaContrastFit = "fit.eb")      # the public fit is the TREAT fit the table is read from

k448CaptureOn <- function(route = "prot") identical(Sys.getenv("K448_FIT_CAPTURE"), "1") && startsWith(route, "prot")

#' A wrapper that calls `orig` and keeps the fits of its value named by `fields` (one candidate each; a field equal to an earlier one is not kept twice),
#' returning the value unchanged
k448Recorder <- function(orig, name, fields, rec = K448_REC) {
    force(orig); force(name); force(fields); force(rec)
    function(...) {
        val <- orig(...)
        kept <- list()
        for (fl in fields) {
            fit <- tryCatch(val[[fl]], error = function(e) NULL)
            if (is.null(fit) || any(vapply(kept, function(k) identical(k, fit), NA))) next
            kept[[length(kept) + 1L]] <- fit
            rec$fits[[length(rec$fits) + 1L]] <- list(source = "kernel_fit", kernel = name, fit = fit)
        }
        val
    }
}

#' Wrap the kernels of the namespace `ns` (a test passes an environment of toy kernels); the earlier functions are kept for `k448CaptureRemove`
k448CaptureInstall <- function(ns = asNamespace("MultiScholaR"), rec = K448_REC, kernels = K448_KERNELS) {
    rec$fits <- list(); rec$orig <- list()
    for (nm in names(kernels)) {
        if (!exists(nm, envir = ns, inherits = FALSE)) next
        orig <- get(nm, envir = ns, inherits = FALSE)
        locked <- bindingIsLocked(nm, ns)
        if (locked) unlockBinding(nm, ns)
        assign(nm, k448Recorder(orig, nm, kernels[[nm]], rec), envir = ns)
        if (locked) lockBinding(nm, ns)
        rec$orig[[nm]] <- orig
    }
    invisible(names(rec$orig))
}

k448CaptureRemove <- function(ns = asNamespace("MultiScholaR"), rec = K448_REC) {
    for (nm in names(rec$orig)) {
        locked <- bindingIsLocked(nm, ns)
        if (locked) unlockBinding(nm, ns)
        assign(nm, rec$orig[[nm]], envir = ns)
        if (locked) lockBinding(nm, ns)
    }
    rec$orig <- list()
    invisible(NULL)
}

#' The moderated fits the DA step saved in the workflow store (`dia_contrast_results` products), each as `list(source = "store_fit", fit)`
k448StoreFits <- function(manager, ns) {
    ns$withWorkflowStateScope(manager, function() {
        store <- manager$.context$store
        found <- ns$findSavedWorkflowEntities(store, list(kind = "scientific_product"), max_matches = 1000L)
        out <- list()
        for (rec in found$matches) {
            val <- tryCatch(ns$hydrateSavedWorkflowEntity(store, rec), error = function(e) NULL)
            if (is.list(val) && identical(val$product_type, "dia_contrast_results")) {
                fit <- tryCatch(val$value$public_result$fit.eb, error = function(e) NULL)
                # the saving kernel is read from the entity's request id where the record carries it (`dia-contrasted-fit-` or `dia-ruv-model-result-`), else the product type
                ids <- tryCatch(as.character(unlist(rec)), error = function(e) character())
                kid <- sub("-[A-Za-z0-9]+$", "", ids[grepl("^dia-(contrasted-fit|ruv-model-result)-", ids)][1L])
                if (!is.null(fit)) out[[length(out) + 1L]] <- list(source = "store_fit", fit = fit, kernel = if (is.na(kid)) "dia_contrast_results" else kid)
            }
        }
        out
    })
}

#' One fit as rows: per feature and coefficient the estimate, the standard error `stdev.unscaled x sqrt(s2.post)`, the total degrees of freedom and the fit's t.
#' A fit with no standard error or no degrees of freedom (a model with no residual degree of freedom) has `status` "no_df" and NA there.
k448FitRows <- function(fit, cand, source, saved_by = "") {
    co <- tryCatch(as.matrix(fit$coefficients), error = function(e) NULL)
    if (is.null(co) || is.null(rownames(co)) || !ncol(co)) return(NULL)
    n <- nrow(co); k <- ncol(co)
    su <- fit$stdev.unscaled; s2 <- fit$s2.post; dfv <- fit$df.total
    has <- is.matrix(su) && all(dim(su) == dim(co)) && !is.null(s2) && length(s2) %in% c(1L, n) && !is.null(dfv) && length(dfv) %in% c(1L, n)
    se <- if (has) su * sqrt(rep_len(s2, n)) else matrix(NA_real_, n, k)
    df <- if (has) rep_len(as.numeric(dfv), n) else rep(NA_real_, n)
    tt <- if (!is.null(fit$t) && all(dim(as.matrix(fit$t)) == dim(co))) as.matrix(fit$t) else matrix(NA_real_, n, k)
    cn <- if (is.null(colnames(co))) paste0("coef", seq_len(k)) else colnames(co)
    data.frame(feature_id = rep(rownames(co), k), assay = "all", contrast = rep(cn, each = n), coef = paste(cand, source, rep(cn, each = n), sep = "|"),
               est = as.vector(co), se = as.vector(se), df = rep(df, k), t_fit = as.vector(tt), t_table = NA_real_, source = source, saved_by = saved_by,
               status = if (has && any(is.finite(df))) "ok" else "no_df", stringsAsFactors = FALSE)
}

#' The test switch of the lifecycle (K448_TEST_CAPTURE = "absent=<run>;no_df=<run>"): the capture of the named cell is withheld ("absent": no file) or written
#' without degrees of freedom ("no_df"); the cell itself is unchanged. Returns "" for every other cell.
k448TestSwitch <- function(run, spec = Sys.getenv("K448_TEST_CAPTURE")) {
    if (!nzchar(spec)) return("")
    for (kv in strsplit(spec, ";", fixed = TRUE)[[1L]]) {
        p <- strsplit(kv, "=", fixed = TRUE)[[1L]]
        if (length(p) == 2L && identical(p[[2L]], run) && p[[1L]] %in% c("absent", "no_df")) return(p[[1L]])
    }
    ""
}

#' The source and model each route is declared to use (K448D-16): the limma cells save their moderated fit in the workflow store (`store_fit`); the limpa route runs
#' `moderateDpcDaContrastFit` and drops the fit, so only the recorder sees it (`kernel_fit`). `da_model$model` of the analysis record names the kernel that ran.
k448Expected <- function(route) if (identical(route, "prot_dia_limpa")) list(source = "kernel_fit", model = "dpcDE") else list(source = "store_fit", model = "limma")

#' The capture of one completed cell, called by the hook: the fits of the declared source to `<cell_dir>/fit-stats.tsv`, one status row to `<cell_dir>/fit-capture.tsv`
#' (status, the declared and the read source, the declared and the recorded `da_model$model`). A fit from another source, or a record naming another model, is
#' "source_mismatch", an instrument failure; no fit at all is "no_fit". Never signals.
k448CaptureFits <- function(manager, ns, cell_dir, route = "prot_dia", da_model = NA_character_, rec = K448_REC) {
    run <- basename(cell_dir)
    ex <- k448Expected(route)
    status <- function(st, n_fits = 0L, n_rows = 0L, note = "", read = "") {
        k295Write(data.frame(run = run, status = st, n_fits = n_fits, n_rows = n_rows, note = note, expected_source = ex$source, source_read = read,
                             da_model = as.character(da_model), expected_model = ex$model, stringsAsFactors = FALSE), file.path(cell_dir, "fit-capture.tsv"))
        invisible(st)
    }
    tryCatch({
        sw <- k448TestSwitch(run)
        stored <- tryCatch(k448StoreFits(manager, ns), error = function(e) list())
        cands <- c(stored, rec$fits)
        read <- paste(sort(unique(vapply(cands, function(x) x$source, ""))), collapse = ",")
        if (!identical(as.character(da_model), ex$model)) return(status("source_mismatch", length(cands), 0L, "da_model", read))
        use <- Filter(function(x) identical(x$source, ex$source), cands)
        if (!length(use)) return(status(if (length(cands)) "source_mismatch" else "no_fit", length(cands), 0L, "", read))
        rows <- lapply(seq_along(use), function(i) k448FitRows(use[[i]]$fit, i, use[[i]]$source, use[[i]]$kernel %||% "dia_contrast_results"))
        rows <- Filter(Negate(is.null), rows)
        if (!length(rows)) return(status("no_fit", length(use), 0L, "", read))
        x <- do.call(rbind, rows)
        x$da_model <- as.character(da_model)       # rev 2.1: the cell's `da_model$model`; `saved_by` (the kernel or store product that saved the fit) is set by k448FitRows
        if (identical(sw, "absent")) return(status("test_switch_absent", length(use), nrow(x), "", read))
        if (identical(sw, "no_df")) { x$df <- NA_real_; x$status <- "no_df" }
        num <- c("est", "se", "df", "t_fit", "t_table")
        for (nm in num) x[[nm]] <- ifelse(is.finite(x[[nm]]), format(x[[nm]], digits = 17, scientific = TRUE, trim = TRUE), NA_character_)
        k295Write(x, file.path(cell_dir, "fit-stats.tsv"))
        status(if (identical(sw, "no_df")) "test_switch_no_df" else if (any(x$status == "ok")) "ok" else "no_df", length(use), nrow(x), "", ex$source)
    }, error = function(e) status("capture_error", 0L, 0L, class(e)[[1L]]))
}

#' KS-paper (R2.3), built in the Cox request from the deposited table: the rows with none of the three MaxQuant flags marked (the key state's scored rows, which
#' already exclude them and the ambiguous species), human or E. coli by KIT-161 5.3.3, and a non-zero `LFQ intensity` in at least 2 of 3 replicates in each
#' condition (H1 to H3, L1 to L3). Returns `key, species` (private to the job; only the two counts are written).
k448CoxPaperKeys <- function(env, data_dir, dataset = "cox") {
    tbl <- env$readDatasetTable(data_dir, dataset)
    cl <- env$loadKeyState(data_dir, dataset)$classes
    pos <- function(prefix) {
        cols <- paste0("LFQ intensity ", prefix, 1:3)
        if (!all(cols %in% names(tbl))) stop("the LFQ intensity columns of the Cox table are not those the paper's rule reads", call. = FALSE)
        rowSums(vapply(cols, function(cn) suppressWarnings(as.numeric(tbl[[cn]])) > 0, logical(nrow(tbl))) , na.rm = TRUE)
    }
    ok <- cl$truth_status %in% "scored" & cl$species %in% c("human", "ecoli") & pos("H") >= 2L & pos("L") >= 2L
    data.frame(key = as.character(cl$key[ok]), species = as.character(cl$species[ok]), stringsAsFactors = FALSE)
}

#' The completion hook of a cell (runs inside the session): reads the tables the way the harness would, except
#' that an assay the kernel refused is read as "off" (LC-02), and records the k fields (LC-05).
k295Hook <- function(ctx, route, option, cell_dir, rec_dir = NULL, runner_ids = NULL) {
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
    # lifecycle read 5, point 2: with no corrected state the tables are read as "off" (the matrix is the normalised one)
    no_corrected_state <- FALSE
    history <- tryCatch(as.character(ctx$manager$getHistory()), error = function(e) character())
    if (identical(want, "correction") && route %in% c("lipid_canonical", "metab_lc")) {
        pref <- if (route == "lipid_canonical") "lipid" else "metab"
        cref <- tryCatch(ns$withWorkflowStateScope(ctx$manager, function() ns$getWorkflowStateReference(ctx$manager, paste0(pref, "_ruv_corrected"))),
                         error = function(e) NULL)
        if (is.null(cref)) { used <- "off"; no_corrected_state <- TRUE }
    }
    vals <- ctx$inputs$values
    num <- function(suffix, default) {
        id <- names(vals)[endsWith(names(vals), suffix)]
        v <- if (length(id)) suppressWarnings(as.numeric(vals[[id[[1L]]]])) else NA
        if (length(v) != 1L || is.na(v)) default else v
    }
    itsd <- names(vals)[endsWith(names(vals), "-apply_itsd")]
    # Limpa: the off read takes the pre-RUV matrix from `correlation_filtered`, the declared pre-RUV state on this route
    # (KIT-295 4.3), not from msrval's default `peptide_count_filtered` (which precedes the correlation filter).
    limpa_reader <- function(name) {
        nm <- if (identical(name, "peptide_count_filtered")) "correlation_filtered" else name
        ns$withWorkflowStateScope(ctx$manager, function() ctx$manager$getState(nm))
    }
    read_tables <- function(ruv_arg) msrval::valReadArmTables(ctx$manager, ctx$paths, route, cell_dir, ruv = ruv_arg,
                                     q_thresh = num("-da_q_val_thresh", 0.05),
                                     lfc_cutoff = num("-treat_lfc_cutoff", 0), model_state = head,
                                     itsd_applied = if (length(itsd)) isTRUE(vals[[itsd[[1L]]]]) else NA,
                                     state_reader = if (identical(route, "prot_dia_limpa") && identical(ruv_arg, "off")) limpa_reader)
    # Limpa correction mode (preview request 46746789606): the harness reads the matrix that entered RUV from the
    # `ruv_covariates` state's own record (valProtRuvInput), a state that does not exist in correction mode
    # (the app commits `ruv_corrected`), so the read refused (val_spec_invalid). The tables are then read as "off":
    # the matrix is the corrected one (model_state = head) and matrix_pre_ruv comes from `peptide_count_filtered`
    # (the state before the correlation filter), recorded as `pre_matrix_source`.
    pre_matrix_source <- if (identical(route, "prot_dia_limpa") && identical(used, "off")) "correlation_filtered" else "harness default"
    read_path <- used
    tabs <- tryCatch(read_tables(used), error = function(e) {
        if (identical(route, "prot_dia_limpa") && identical(option, "legacy_correction") && inherits(e, "val_spec_invalid")) {
            pre_matrix_source <<- "correlation_filtered (the harness' ruv_covariates read is absent in correction mode)"
            read_path <<- "off"
            read_tables("off")
        } else {
            stop(e)
        }
    })
    k_omics <- if (route %in% c("lipid_canonical", "metab_lc") && (!identical(used, "off") || identical(want, "factors_in_model"))) {
        tryCatch({
            if (identical(want, "factors_in_model")) {
                r <- if (file.exists(file.path(cell_dir, "ruv.tsv"))) utils::read.delim(file.path(cell_dir, "ruv.tsv"), stringsAsFactors = FALSE) else data.frame(k = NA)
                # the factors record per assay (the estimate, the limits and the binding one), for "k 0 equals RUV off" (T-L4 design B);
                # R3-01: an assay the kernel refused keeps its entry with k "0" (a mixed-refusal cell scores each assay with its own k)
                fa <- tryCatch(obj@args$ruv_factors, error = function(e) NULL)
                fo <- k295FactorsPerAssay(fa)
                list(source = "ruv.tsv", k = paste(unique(as.character(r$k)), collapse = ","), factors = fo)
            } else {
                k295OmicsK(ctx$manager, route)
            }
        }, error = function(e) list(error = class(e)[[1L]], message = substr(conditionMessage(e), 1L, 200L)))
    }
    k_prot <- if (omic_tag == "proteomics") tryCatch(k295ProtRuv(ctx$manager),
        error = function(e) list(error = class(e)[[1L]], message = substr(conditionMessage(e), 1L, 200L)))
    k_trx <- if (omic_tag == "transcriptomics") tryCatch(k295TrxRuv(ctx$manager),
        error = function(e) list(error = class(e)[[1L]], message = substr(conditionMessage(e), 1L, 200L)))
    # the app's own analysis record (R/utils_workflow_analysis_record.R): the limpa correction read and the record itself
    arec <- tryCatch(ns$withWorkflowStateScope(ctx$manager, function() ns$buildWorkflowAnalysisRecord(ctx$manager, Sys.time())),
                     error = function(e) NULL)
    if (identical(route, "prot_dia_limpa") && identical(option, "legacy_correction")) {
        k_prot <- k295LimpaFromRecord(arec)
    }
    record_status <- "none"; record_withheld_at <- ""
    if (!is.null(arec) && !is.null(rec_dir)) {
        clean <- k295RecordSanitise(arec)
        chk <- k295RecordCheck(clean)
        if (isTRUE(chk$ok)) {
            jsonlite::write_json(clean, file.path(rec_dir, "analysis-record.json"), auto_unbox = TRUE, digits = I(17),
                                 null = "null", na = "null", pretty = TRUE)
            record_status <- "written"
        } else {
            writeLines(sprintf("analysis record withheld: longest vector %d (at %s), values %d", chk$longest, chk$where, chk$values),
                       file.path(rec_dir, "analysis-record.withheld.txt"))
            record_status <- "withheld"
            record_withheld_at <- k295WithheldLabel(chk)
        }
    }
    # Declaration read 2 (SC-02): W from the head state's design matrix into ruv.tsv for the designs (proteomics, limpa, transcriptomics)
    w_from_design <- list(n_factors = 0L, n_samples = 0L)
    if (k295WantsWFromDesign(omic_tag, option)) {
        w_from_design <- tryCatch({
            # the W columns are in the design of the corrected object; a later state (the correlation filter) may not hold them
            wl <- NULL
            for (s in rev(unique(history))) {
                st <- tryCatch(ns$withWorkflowStateScope(ctx$manager, function() ctx$manager$getState(s)), error = function(e) NULL)
                if (!isS4(st) || !methods::.hasSlot(st, "design_matrix")) next
                wl <- k295WFromDesign(st@design_matrix, tryCatch(st@sample_id, error = function(e) NULL))
                if (!is.null(wl)) break
            }
            k295AppendW(wl, cell_dir, option, k295KValue(list(k_proteomics = k_prot, k_trx = k_trx)))
        }, error = function(e) list(n_factors = NA_integer_, n_samples = NA_integer_, note = paste("W:", class(e)[[1L]])))
    }
    uncorrected_quant_present <- tryCatch(!is.null(obj@args$ruv_uncorrected_quant), error = function(e) NA)
    controls_check <- k295ControlsCheck(arec, runner_ids)
    if (!is.null(runner_ids) && identical(route, "metab_lc") && identical(option, "none") && !is.null(rec_dir)) {
        tr <- tryCatch(k295ControlsTrace(ctx$manager, ns, unique(runner_ids), history), error = function(e) NULL)
        if (!is.null(tr)) k295Write(tr, file.path(rec_dir, "controls-trace.tsv"))
    }
    if (identical(option, "batch_in_model")) {      # KIT-317 SC-7: no RUV is applied, k = 0 in every omic
        bk <- k295BatchInModelK(omic_tag, route)
        if (!is.null(bk$k_prot)) k_prot <- bk$k_prot
        if (!is.null(bk$k_trx)) k_trx <- bk$k_trx
        if (!is.null(bk$k_omics)) k_omics <- bk$k_omics
    }
    if (identical(option, "none")) {      # KIT-317 S5 (VAL-588): the import-time identifiers of the unit, private; the supplied list is built from them
        omic_full <- if (startsWith(route, "prot")) "proteomics" else if (route == "trx_screen") "transcriptomics" else if (route == "lipid_canonical") "lipidomics" else "metabolomics"
        tryCatch({
            ii <- k295ImportIds(ctx$manager, ns, history, omic_full, route)
            k295Write(ii, file.path(cell_dir, "private", "import-ids.tsv"))
            k295Write(data.frame(state = attr(ii, "state"), level = "import", n_ids = length(unique(ii$id)), stringsAsFactors = FALSE), file.path(cell_dir, "private", "import-state.tsv"))   # counts only
        }, error = function(e) k295Write(data.frame(state = NA_character_, level = "absent", n_ids = NA_integer_, class = class(e)[[1L]], stringsAsFactors = FALSE), file.path(cell_dir, "private", "import-state.tsv")))
    }
    if (k448CaptureOn(route)) k448CaptureFits(ctx$manager, ns, cell_dir, route, k295AppliedDaTest(arec))      # KIT-448: a failure is a row of fit-capture.tsv; the hook's value below is unchanged
    list(da_test_applied = k295AppliedDaTest(arec), ruv_wanted = want, ruv_read_as = used, controls_check = controls_check, w_from_design = w_from_design,
         uncorrected_quant_present = uncorrected_quant_present, assay_without_factors = no_factors, applied_design = k295AppliedDesign(arec), da_formula = k295AppliedDaFormula(arec)$formula, da_group_id = k295AppliedDaFormula(arec)$group_id,
         batch_declaration = if (option %in% K295_BATCH_OPTIONS) k295BatchDeclaration(arec, ns$omicBatchDeclaration),
         no_corrected_state = no_corrected_state, history = history, analysis_record = record_status, record_withheld_at = record_withheld_at,
         pre_matrix_source = pre_matrix_source, read_path = read_path,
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
    if (nzchar(cell[["da_test"]] %||% "")) forced[["da_test"]] <- cell[["da_test"]]   # KIT-295 restart D5 (VAL-967): the DA step's own `da_test` input, set like the other forced inputs; the record names the test that ran
    script <- do.call(msrval::valActionScript, c(wc$script_args, list(ruv = built$ruv)))
    script <- k295AdjustScript(script, cell$route, cell$option)
    if (identical(design_id, "BD")) {      # KIT-317 S3: design BD = design A with the declared batch entered in the design tab (provisional until KIT-314 lands)
        if (!exists("k295ConfigFor", mode = "function")) source("docs/qa/workflow-execution/kit/kit-295/plan-writer.R")
        bcol <- k295ConfigFor(k295PlanConfig("docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"), cell$unit)$batch_main
        script <- k295BatchDesignScript(script, k295MergeDesign(wc$design, unit$design_path), bcol)      # the batch column is in the unit's design file, not in the workflow's design (GUI check, A6.3 (c))
    }
    warn <- character()
    if (k448CaptureOn(cell$route)) { k448CaptureInstall(); on.exit(k448CaptureRemove(), add = TRUE) }      # KIT-448: the recorder of the moderation kernels, for this cell only
    hook <- function(ctx) k295Hook(ctx, cell$route, cell$option, cell_dir, rec_dir, runner_ids = roles$controls)
    # FT-7 (lifecycle read 7): the harness replaces digits in step messages by <n>, so the app's own count of the listed
    # controls is read from the app's log lines (stdout), which are written back unchanged
    app_lines <- utils::capture.output(res <- withCallingHandlers(
        msrval::valRunWorkflow(script, wc$files, wc$design, arm = built$arm,
                               helpers = msrval::valGuiHelpers("."), forced_inputs = forced,
                               seed = as.integer(cell$seed), annotation = list(expected = "none"),
                               tables_dir = NULL, on_complete = hook, work_dir = file.path(cell_dir, "work"),
                               roles = roles, pkg_root = ".", record_messages = TRUE,
                               technical_replicates = isTRUE(wc$technical_replicates)),
        warning = function(w) { warn <<- c(warn, class(w)[[1L]]); invokeRestart("muffleWarning") }))
    writeLines(k295MaskLines(app_lines))      # P2-09: no call-count line leaves in a public log (digits of significance and highlight lines are masked)
    outcome <- switch(res$exit, completed = "completed", refused = "refused", "failed")
    # diagnostic for a cell that did not complete (mechanics): the first error-like app lines, digits masked, 200 characters each
    if (!identical(res$exit, "completed") && !is.null(rec_dir)) {
        if (exists("k295_sink", inherits = TRUE)) try(flush(k295_sink), silent = TRUE)
        plog <- if (exists("k295_private_log", inherits = TRUE) && file.exists(k295_private_log)) utils::tail(readLines(k295_private_log, warn = FALSE), 300L) else character()
        el <- grep("rror|annot|nvalid|not found|unused|subscript", c(app_lines, plog), value = TRUE)
        el <- gsub("[0-9]+", "<n>", substr(el, 1L, 200L))
        dir.create(rec_dir, recursive = TRUE, showWarnings = FALSE)
        writeLines(utils::head(el, 6L), file.path(rec_dir, "failure-text.txt"))
        # the harness result's own fields (names), and any short text field about an error or reason, digits masked
        flds <- names(res)
        txt <- unlist(lapply(flds, function(f) { v <- res[[f]]; if (is.character(v) && length(v) >= 1L && grepl("err|reason|stop|session|log", f, ignore.case = TRUE)) paste0(f, ": ", gsub("[0-9]+", "<n>", substr(paste(utils::head(v, 5L), collapse = " | "), 1L, 400L))) else if (inherits(v, "condition")) paste0(f, ": ", gsub("[0-9]+", "<n>", substr(conditionMessage(v), 1L, 400L))) else NULL }))
        writeLines(c(paste("fields:", paste(flds, collapse = ",")), txt), file.path(rec_dir, "result-fields.txt"))
    }
    # a cell that did not complete: the refusal step and class mapped from the steps' messages by the pattern table
    # (KIT-305, KIT-306; lifecycle read 7: the last matching step whatever its outcome, the ITSD step excluded). The
    # app's stop is a notice from a step the harness reports as ok, so a mapped class makes the cell `refused`.
    refusal_step <- NA_character_; refusal_class <- NA_character_
    if (!identical(res$exit, "completed")) {
        mapped <- k295MapRefusal(res$steps)
        refusal_step <- mapped$step; refusal_class <- mapped$class
        if (!is.na(refusal_class)) outcome <- "refused"
    }
    design_reset <- k295ResetCell(res$exit, res$value, cell$option)
    if (design_reset) {
        outcome <- "invalid_option_reset"      # U-03: never scored; the stop below reports it
        refusal_step <- "norm"; refusal_class <- res$value$batch_declaration$class %||% NA_character_      # F8: the class read from the saved design
    }
    design_degraded <- !design_reset && identical(res$exit, "completed") && !is.null(res$value) && (k295DesignDegraded(cell$option, res$value$applied_design) ||
        k295NoneBatchApplied(cell$option, res$value$applied_design, res$value$da_formula, res$value$da_group_id))
    if (design_degraded) {
        outcome <- "failed"      # VAL-982: a requested design that was not applied is a visible failure, not a completed cell with no k
        refusal_step <- "norm"; refusal_class <- "k295_design_not_applied"
    }
    if (!design_reset && !design_degraded && identical(res$exit, "completed") && cell$option != "none" && is.null(res$value)) {
        # a completed RUV cell whose hook failed has no readable k either: the request stops (preview runs: the hook error was silent)
        k295GuardStop(run, cell$route, cell$option, list(k_proteomics = list(error = paste("hook", res$hook$class %||% "no value"))))
    }
    if (!design_reset && !design_degraded && identical(res$exit, "completed") && cell$option != "none" && !is.null(res$value) &&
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
    if (is.data.frame(ruv) && "fallback" %in% names(ruv)) ruv <- ruv[!(ruv$fallback %in% "w_from_design_matrix"), , drop = FALSE]   # W stays in ruv.tsv, not in the record
    # Declaration read 2 and Declaration read 3 (R3-09): the schema check of the design against the matrix (the superset of matrix.tsv and
    # matrix_pre_ruv.tsv) with the collapse on the DECLARED unit column; counts only
    cfg_row <- tryCatch({
        if (!exists("k295ConfigFor", mode = "function")) source("docs/qa/workflow-execution/kit/kit-295/plan-writer.R")
        k295ConfigFor(k295PlanConfig("docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"), cell$unit)
    }, error = function(e) NULL)
    unit_col <- if (!is.null(cfg_row)) cfg_row$rep_col else ""
    plan_cols <- if (!is.null(cfg_row) && nzchar(cfg_row$nuisance_cols)) trimws(strsplit(cfg_row$nuisance_cols, ",", fixed = TRUE)[[1L]]) else character()
    mh_all <- tryCatch(unique(c(names(utils::read.delim(file.path(cell_dir, "matrix.tsv"), nrows = 1L, check.names = FALSE)),
                                if (file.exists(file.path(cell_dir, "matrix_pre_ruv.tsv"))) names(utils::read.delim(file.path(cell_dir, "matrix_pre_ruv.tsv"), nrows = 1L, check.names = FALSE)))),
                       error = function(e) character())
    design_full <- tryCatch({
        base <- k295MergeDesign(wc$design, unit$design_path)
        if (all(c("mixture", "channel") %in% names(base))) base$tech_unit <- paste(base$mixture, base$channel, sep = "_")
        # SEQC: the app names a summed library `<group>_<replicates>` (R/func_omics_design_shared.R:717), not the preparation's site-prefixed tech_rep_group
        if (all(c("group", "replicates", "tech_rep_group") %in% names(base))) base$app_key <- paste(base$group, base$replicates, sep = "_")
        base
    }, error = function(e) NULL)
    collapsed <- if (!is.null(design_full)) k295CollapseDesign(design_full, mh_all, unit_col, plan_cols) else NULL
    cdiag <- if (!is.null(collapsed)) attr(collapsed, "diag") else NULL
    schema_check <- tryCatch({
        sc0 <- k295SchemaCheck(design_full$sample, mh_all)
        sc1 <- k295SchemaCheck(collapsed$sample, mh_all)
        c(sc0, list(matched_after_collapse = sc1$matched_lowercased, unmatched_after_collapse = sc1$unmatched_design,
                    unmatched_matrix_after_collapse = sc1$unmatched_matrix,
                    key_collisions = cdiag$key_collisions, nonconstant_units = cdiag$nonconstant_units,
                    na_cells = sum(cdiag$na_cells), collapse_refused = isTRUE(cdiag$refused), collapse_reason = cdiag$reason %||% NA_character_))
    }, error = function(e) list(note = paste("schema:", class(e)[[1L]])))
    # the design file the scorer reads and the primary groups
    tryCatch({
        k295Write(collapsed, file.path(cell_dir, "design.tsv"))
        writeLines(paste(as.character(wc$script_args$contrasts[[1L]]), collapse = "-"), file.path(cell_dir, "primary.txt"))       # the scorer reads an app contrast label `g1-g2`
        writeLines(paste(as.character(wc$script_args$contrasts[[1L]]), collapse = ","), file.path(cell_dir, "primary-groups.txt"))
    }, error = function(e) NULL)
    contrast_map <- tryCatch({
        if (file.exists(file.path(cell_dir, "da.tsv"))) {
            cm <- k295ContrastLabels(utils::read.delim(file.path(cell_dir, "da.tsv"), stringsAsFactors = FALSE, check.names = FALSE)$contrast,
                                     wc$script_args$contrasts)
            k295Write(cbind(data.frame(run = rep(run, nrow(cm)), stringsAsFactors = FALSE), cm), file.path(rec_dir, "contrast-labels.tsv"))
            list(n_labels = nrow(cm), n_matched = sum(cm$matched))
        }
    }, error = function(e) list(note = paste("contrast map:", class(e)[[1L]])))
    samples <- if (file.exists(file.path(cell_dir, "matrix.tsv"))) {
        length(setdiff(names(utils::read.delim(file.path(cell_dir, "matrix.tsv"), nrows = 1L,
                                               check.names = FALSE)), c("feature_id", "assay")))
    } else NA_integer_
    da_path <- file.path(cell_dir, "da.tsv")
    if (identical(outcome, "completed") && file.exists(da_path)) {
        counts <- k295DaCounts(utils::read.delim(da_path, stringsAsFactors = FALSE, check.names = FALSE), k295KValue(res$value))
        k295Write(cbind(data.frame(run = rep(run, nrow(counts)), stringsAsFactors = FALSE), counts), k295DaCountsPath(Sys.getenv("K295_SCORER"), rec_dir, cell_dir))
    }
    rec <- list(run = run, set = cell$set, unit = cell$unit, option = cell$option, route = cell$route,
                induced = cell$induced, variant = variant, design = design_id, da_test_requested = cell[["da_test"]] %||% "", da_test_applied = as.character(res$value$da_test_applied %||% NA_character_), refusal_step = refusal_step, refusal_class = refusal_class, inestimable_pairs = if (design_reset) as.list(res$value$batch_declaration$inestimable_pairs), seed = as.integer(cell$seed), outcome = outcome,
                exit = if (design_reset) "invalid_option_reset" else if (design_degraded) "design_not_applied" else res$exit, reason = res$reason, steps = steps, hook = res$hook, ruv_record = k295RecordSanitise(res$value), schema_check = schema_check, contrast_map = contrast_map,
                warning_classes = as.list(table(warn)), pre_ruv = fp,
                matrix_pre_ruv_sha256 = tinfo$sha256[tinfo$table == "matrix_pre_ruv.tsv"],
                samples_retained = samples, tables = tinfo, ruv = ruv, treat_ledger = as.list(led),
                controls_check = if (!is.null(res$value$controls_check)) res$value$controls_check else k295ControlsCheckFromMessage(res$steps, roles$controls, app_lines),
                controls_sha256 = if (nzchar(cell$controls_file)) k295Sha256(cell$controls_file) else NA_character_,
                seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
    jsonlite::write_json(rec, file.path(rec_dir, "record.json"), auto_unbox = TRUE, null = "null",
                         na = "string", digits = NA)
    if (identical(outcome, "refused")) {
        s <- res$steps[res$steps$outcome == "refused", , drop = FALSE]
        msrval::valArmRefused(if (!is.na(refusal_step)) refusal_step else "unknown",
                              if (!is.na(refusal_class)) refusal_class else (if (nrow(s)) s$class[[nrow(s)]] else "unclassed"))
    }
    if (!identical(outcome, "completed")) stop(sprintf("did_not_complete (%s)", if (design_reset) "invalid_option_reset" else if (design_degraded) "k295_design_not_applied" else res$reason %||% res$exit), call. = FALSE)
    list(ok = TRUE)
}
