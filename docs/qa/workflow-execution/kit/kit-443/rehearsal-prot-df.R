# KIT-443 section 7 step 3, the proteomics residual-degrees-of-freedom rehearsal (owner runbook step 23-C.7; the BIND's "I3 at P3 is the first
# check" gap). Synthetic data only: a 12-sample DIA-NN report (RPMI_1..6, Sera_1..6) made from the repository's committed synthetic
# prot_dia_limpa fixture, with the preparation-day batch day1..day6 (two per day, one per medium). It drives the proteomics module's own
# server under shiny::testServer, through its namespaced inputs, as the GUI-entry lanes do (tests/testthat/helper-gui-entry.R): import,
# design (formula `~ 0 + group + batch`, contrast Sera minus RPMI), the QC steps, the normalisation with "Use the batch you entered in
# the model" (`batch_in_model`), the correlation filter, the covariates step, the session export and the differential analysis.
#
# What it checks: (1) the planned residual degrees of freedom the normalisation result shows (`omicNormRuvPlannedDfTags`) is 5; (2) the same
# function on the app's own head design (a second read); (3) the DA record's model formula holds batch and its residual df is 5. A 9 or an 8
# is a STOP: the script reports it and does not work around it.
# Usage (run-tests `scripts`, cwd = package root, MultiScholaR installed): Rscript rehearsal-prot-df.R <out dir>
argv <- commandArgs(trailingOnly = TRUE)
out_dir <- argv[[1L]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_dir <- normalizePath(out_dir)
suppressPackageStartupMessages(library(MultiScholaR))
ns <- asNamespace("MultiScholaR")
steps_log <- file.path(out_dir, "steps.log")
say <- function(...) { line <- paste0(format(Sys.time(), "%H:%M:%S "), sprintf(...)); cat(line, "\n"); cat(line, "\n", file = steps_log, append = TRUE) }
checks <- list()
note <- function(name, ok, detail = "") {
    checks[[length(checks) + 1L]] <<- data.frame(check = name, ok = isTRUE(ok), detail = as.character(detail)[[1L]], stringsAsFactors = FALSE)
    say("%s %s %s", if (isTRUE(ok)) "PASS" else "FAIL", name, detail)
}
write_checks <- function() if (length(checks)) utils::write.table(do.call(rbind, checks), file.path(out_dir, "checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ERRS <- new.env(); ERRS$n <- 0L; ERRS$texts <- character()

# --- the repository's own test helpers (the GUI-entry lanes' machinery), loaded into an environment under the package namespace ----------------
HENV <- new.env(parent = ns)
sys.source("tests/testthat/helper-workflow-omics-residency.R", envir = HENV)
sys.source("tests/testthat/helper-gui-entry.R", envir = HENV)
load_helper <- function(file, names, envir) {
    for (e in as.list(parse(file, keep.source = FALSE))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-")) && as.character(e[[2L]])[[1L]] %in% names) eval(e, envir)
    }
}
load_helper("tests/testthat/helper-e2e-browser.R", "e2e_match_available_values", HENV)

# the browser double, as the P2 driver installs it (the helper's own bindings, without testthat's mocking)
install_doubles <- function(log) {
    fenv <- new.env(parent = HENV); fenv$log <- log
    b <- body(HENV$guiEntryInstallBrowserDouble)
    for (k in 2:length(b)) {
        e <- b[[k]]
        if (is.call(e) && any(grepl("local_mocked_bindings|getNamespaceImports|imported", deparse(e)))) next
        eval(e, fenv)
    }
    bindings <- fenv$bindings
    put <- function(where, name, fn) if (exists(name, envir = where, inherits = FALSE)) {
        unlockBinding(name, where); assign(name, fn, envir = where); lockBinding(name, where)
    }
    shns <- asNamespace("shiny"); imp <- parent.env(ns)
    for (n in names(bindings)) { put(shns, n, bindings[[n]]); put(imp, n, bindings[[n]]) }
    if ("package:shiny" %in% search()) for (n in names(bindings)) put(as.environment("package:shiny"), n, bindings[[n]])
}

# --- the synthetic 12-sample fixture ---------------------------------------------------------------------------------------------------
fixture_dir <- file.path(out_dir, "fixture")
dir.create(fixture_dir, showWarnings = FALSE)
src <- "tests/testdata/e2e/prot_dia_limpa"
report <- utils::read.delim(file.path(src, "report.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
design8 <- utils::read.delim(file.path(src, "design.tsv"), stringsAsFactors = FALSE)
runs_of <- function(prefix, from) paste0(prefix, "_", from)
make_fixture <- function() {
    # the committed fixture holds WT_1..4 and KO_1..4; WT is RPMI and KO is Sera here; runs 5 and 6 of each medium are copies of runs 1 and 2
    # with a per-precursor log2 perturbation (SD 0.15), a fixed seed
    set.seed(20261217L)
    rename <- c(WT = "RPMI", KO = "Sera")
    base <- report
    base$Run <- paste0(rename[sub("_.*", "", base$Run)], "_", sub(".*_", "", base$Run))
    extra <- lapply(c("RPMI", "Sera"), function(medium) lapply(1:2, function(i) {
        copy <- base[base$Run == paste0(medium, "_", i), , drop = FALSE]
        copy$Run <- paste0(medium, "_", i + 4L)
        shift <- 2^stats::rnorm(nrow(copy), 0, 0.15)
        copy$Precursor.Quantity <- round(copy$Precursor.Quantity * shift, 1)
        copy$Precursor.Normalised <- round(copy$Precursor.Normalised * shift, 1)
        copy
    }))
    full <- do.call(rbind, c(list(base), unlist(extra, recursive = FALSE)))
    utils::write.table(full, file.path(fixture_dir, "report.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    file.copy(file.path(src, "proteins.fasta"), file.path(fixture_dir, "proteins.fasta"), overwrite = TRUE)
    design <- data.frame(sample = c(paste0("RPMI_", 1:6), paste0("Sera_", 1:6)), group = rep(c("RPMI", "Sera"), each = 6L), stringsAsFactors = FALSE)
    design$batch <- paste0("day", rep(1:6, 2L))
    utils::write.table(design, file.path(fixture_dir, "design.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    design
}
DESIGN <- make_fixture()
say("fixture: %d runs, %d report rows; groups %s; batch %s", length(unique(utils::read.delim(file.path(fixture_dir, "report.tsv"))$Run)),
    nrow(utils::read.delim(file.path(fixture_dir, "report.tsv"))), paste(table(DESIGN$group), collapse = "+"), paste(unique(DESIGN$batch), collapse = ","))

# --- the lane, its steps (the helper's own), with the design, normalisation and DA steps replaced --------------------------------------------
lane <- jsonlite::read_json("tests/testdata/e2e/manifest.json", simplifyVector = FALSE)$lanes
lane <- lane[[which(vapply(lane, function(l) identical(l$lane_id, "prot_dia_limpa"), NA))]]
LAST_STEP <- "da"
steps <- HENV$guiEntryProtSteps(lane)
steps <- Filter(function(s) identical(s$kind, "action"), steps)
keep <- seq_len(which(vapply(steps, function(s) identical(s$id, LAST_STEP), NA)))
steps <- steps[keep]
GATE <- new.env(); GATE$planned_text <- NA_character_; GATE$planned_df <- NA_integer_; GATE$by_step <- list(); GATE$df_outputs <- list(); GATE$planned_step <- NA_character_

batch_design_step <- function(api) {
    prefix <- "design_matrix-builder-"
    bn <- function(n) paste0(prefix, n)
    set <- function(values) api$set(values)
    available <- api$choices(bn("selected_runs"))
    samples <- HENV$e2e_match_available_values(DESIGN$sample, available)
    say("design: runs offered by the builder (%d): %s", length(available), paste(available, collapse = ", "))
    groups <- unique(DESIGN$group)
    for (i in seq_along(groups)) { set(stats::setNames(list(groups[[i]]), bn("new_factor"))); set(stats::setNames(list(i), bn("add_factor"))) }
    for (i in seq_along(groups)) {
        set(stats::setNames(list(samples[DESIGN$group == groups[[i]]], groups[[i]], "", "", 1L),
            bn(c("selected_runs", "factor1_select", "factor2_select", "factor3_select", "replicate_start"))))
        set(stats::setNames(list(i), bn("assign_metadata")))
    }
    for (r in 1:6) {
        set(stats::setNames(list(samples[match(paste0(c("RPMI", "Sera"), "_", r), DESIGN$sample)], paste0("day", r)), bn(c("selected_runs", "batch_value"))))
        set(stats::setNames(list(r), bn("assign_batch")))
    }
    set(stats::setNames(list("Sera", "RPMI", "~ 0 + group + batch"), bn(c("contrast_group1", "contrast_group2", "formula_string"))))
    set(stats::setNames(list(1L), bn("add_contrast")))
    set(stats::setNames(list(1L), bn("save_results")))
}
read_planned <- function(api, root_session, prefix, step_id = "?") {
    # The result block the normalisation tab shows (output ruv_design_summary). The DIA with limpa route sets the result at its RUV covariates
    # step (diaRuvDesignResult), not at the normalisation run, so it is read after each of the steps that can set it (run 50032888650 read it only
    # after the normalisation run: the output existed and was empty, no result then).
    outs <- tryCatch(names(root_session$.__enclos_env__$private$outs), error = function(e) character())
    name <- grep("ruv_design_summary", outs, value = TRUE)
    html <- NA_character_
    state <- "no such output"
    if (length(name)) {
        value <- tryCatch(root_session$getOutput(name[[1L]]), error = function(e) e)
        if (is.list(value) && !is.null(value$html)) { html <- paste(as.character(value$html), collapse = " "); state <- "rendered" }
        else state <- if (inherits(value, "error")) paste("error:", conditionMessage(value)) else if (is.null(value)) "empty (NULL)" else class(value)[[1L]]
    }
    text <- if (is.na(html)) NA_character_ else gsub("\\s+", " ", gsub("<[^>]+>", " ", html))
    df <- NA_integer_
    if (!is.na(text)) {
        m <- regmatches(text, regexpr("Residual degrees of freedom of the differential model: [0-9]+", text))
        if (length(m)) df <- as.integer(sub(".*: ", "", m))
        say("result block after %s: %s", step_id, substr(text, 1L, 900L))
    }
    say("ruv_design_summary after %s: %s; planned residual df line: %s", step_id, state, if (is.na(df)) "none" else df)
    GATE$by_step[[step_id]] <- list(state = state, df = df)
    if (!is.na(df)) { GATE$planned_df <- df; GATE$planned_text <- text; GATE$planned_step <- step_id }
    invisible(df)
}
# Where else the tabs show the residual degrees of freedom (run 50036886286: the normalisation result block names the approach but holds no planned-df line
# for batch_in_model; this read is added, the check above is unchanged): every rendered output whose name has `residual_df` or `da_df`.
read_df_outputs <- function(root_session, step_id) {
    outs <- tryCatch(names(root_session$.__enclos_env__$private$outs), error = function(e) character())
    for (name in grep("residual_df|da_df", outs, value = TRUE)) {
        value <- tryCatch(root_session$getOutput(name), error = function(e) e)
        text <- if (is.list(value) && !is.null(value$html)) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(as.character(value$html), collapse = " "))) else NA_character_
        m <- if (is.na(text)) character() else regmatches(text, regexpr("Residual degrees of freedom of the differential model: [0-9]+", text))
        say("df output %s after %s: %s", name, step_id, if (is.na(text)) "empty" else substr(text, 1L, 700L))
        GATE$df_outputs[[paste(step_id, name, sep = " | ")]] <- if (length(m)) as.integer(sub(".*: ", "", m)) else NA_integer_
    }
}
replace_step <- function(id, fn) {
    at <- which(vapply(steps, function(s) identical(s$id, id), NA))
    if (length(at) != 1L) stop("no step ", id)
    steps[[at]]$run <<- fn
}
replace_step("design", batch_design_step)
# normalisation: "Use the batch you entered in the model", then the planned df as the result block shows it (read inside the session, below)
replace_step("norm", function(api) {
    api$defaults(ns$mod_prot_norm_ui, "normalization")
    api$set(list(`normalization-ruv_design` = "batch_in_model"))
    say("normalisation: ruv_design input now %s", paste(api$input("normalization-ruv_design"), collapse = ","))
    api$set(list(`normalization-run_normalization` = 1L))
})
replace_step("da", function(api) {
    api$set(list(`differential_expression-formula_string` = "~ 0 + group + batch", `differential_expression-da_q_val_thresh` = 0.05,
        `differential_expression-treat_lfc_cutoff` = 0))
    api$set(list(`differential_expression-run_da_analysis` = 1L))
    if (length(api$modals())) api$set(list(`differential_expression-acknowledge_qvalue_warning` = 1L))
})

# --- the session (as guiEntryRunLane and the P2 driver run one) -------------------------------------------------------------------------------
run_lane <- function() {
    root <- file.path(tempfile("k443-prot-df-")); dir.create(root, recursive = TRUE)
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true", http_proxy = "http://127.0.0.1:9", https_proxy = "http://127.0.0.1:9",
        HTTP_PROXY = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", no_proxy = "", NO_PROXY = "")
    withr::local_options(warn = 1, MultiScholaR.ruv_design_panel = TRUE)  # as MULTISCHOLAR_TEST_FEATURES=1 sets it
    withr::local_seed(20261217L)
    project_dirs <- suppressMessages(ns$setupDirectories(base_dir = file.path(root, "project"), omic_types = "proteomics", label = NULL, force = TRUE, reuse_existing = TRUE))
    paths <- project_dirs[["proteomics"]]
    old <- get0("project_dirs", envir = globalenv(), inherits = FALSE)
    assign("project_dirs", project_dirs, envir = globalenv())
    on.exit(if (is.null(old)) rm("project_dirs", envir = globalenv()) else assign("project_dirs", old, envir = globalenv()), add = TRUE)
    cache <- readRDS("tests/testdata/gui-entry/uniprot/uniprot_annotations.RDS")
    attr(cache, "organism_term") <- "taxonomy_id"  # as helper-gui-entry.R's guiEntryInstallUniprotCache does (KIT-444)
    target <- file.path(paths$results_dir, "cache", "uniprot_annotations")
    dir.create(target, recursive = TRUE, showWarnings = FALSE)
    saveRDS(cache, file.path(target, "uniprot_annotations.RDS"))
    LOG <- new.env(parent = emptyenv()); LOG$updates <- list(); LOG$notes <- list(); LOG$modals <- integer(); LOG$choices <- list()
    install_doubles(LOG)
    inputs <- list(dir = fixture_dir, scratch = file.path(root, "inputs"), root = root, lane = lane, paths = paths)
    dir.create(inputs$scratch, showWarnings = FALSE)
    drop <- shiny::onUnhandledError(function(e) say("UNHANDLED app error: %s", conditionMessage(e)))
    on.exit(drop(), add = TRUE)
    shiny::testServer(ns$mod_proteomics_server, args = list(id = "proteomics_workflow", project_dirs = project_dirs, omic_type = "proteomics",
        experiment_label = "k443-prot-df"), {
        rootSession <- session$rootScope()
        prefix <- "proteomics_workflow-"
        apply_updates <- function() for (n in seq_len(50L)) {
            if (!length(LOG$updates)) return(invisible())
            pending <- LOG$updates; LOG$updates <- list()
            values <- stats::setNames(lapply(pending, `[[`, "value"), vapply(pending, `[[`, "", "id"))
            do.call(rootSession$setInputs, values[!duplicated(names(values), fromLast = TRUE)])
        }
        api <- list(
            set = function(values) { names(values) <- paste0(prefix, names(values)); do.call(rootSession$setInputs, values); apply_updates() },
            defaults = function(ui_fn, id) {
                values <- HENV$omicsUiInputDefaults(ui_fn(id))
                if (length(values)) { names(values) <- paste0(prefix, names(values)); do.call(rootSession$setInputs, values); apply_updates() }
            },
            upload = function(id, path) {
                copy <- file.path(inputs$scratch, basename(path)); file.copy(path, copy, overwrite = TRUE)
                value <- data.frame(name = basename(path), size = file.size(copy), type = "", datapath = copy, stringsAsFactors = FALSE)
                do.call(rootSession$setInputs, stats::setNames(list(value), paste0(prefix, id))); apply_updates()
            },
            input = function(id) shiny::isolate(rootSession$input[[paste0(prefix, id)]]),
            choices = function(id) LOG$choices[[paste0(prefix, id)]] %||% character(),
            modals = function() LOG$modals,
            workflow_data = workflow_data, session = session, inputs = inputs, tabs = "workflow_tabs")
        api$.read_planned <- function(id) { session$flushReact(); read_planned(api, rootSession, prefix, id); read_df_outputs(rootSession, id) }
        manager <- function() shiny::isolate(workflow_data$state_manager)
        describe <- function(id) {
            session$flushReact()
            head <- tryCatch(shiny::isolate(manager()$current_state), error = function(e) NULL) %||% "<none>"
            notes <- vapply(LOG$notes, function(n) paste0("[", n$type %||% "", "] ", gsub("\\s+", " ", gsub("<[^>]+>", " ", n$message))), ""); LOG$notes <- list()
            errors <- grep("^\\[error\\]", notes, value = TRUE)
            ERRS$n <- ERRS$n + length(errors); ERRS$texts <- c(ERRS$texts, substr(errors, 1, 200))
            say("STEP %s -> head %s; notes: %s", id, head, if (length(notes)) paste(substr(notes, 1, 400), collapse = " || ") else "none")
        }
        for (step in steps) {
            t0 <- Sys.time()
            if (!is.null(step$tab)) api$set(list(workflow_tabs = step$tab))
            r <- tryCatch({ step$run(api); NULL }, error = function(e) e)
            if (!is.null(r)) { say("STEP %s ERROR: %s | call %s", step$id, conditionMessage(r), paste(deparse(conditionCall(r), nlines = 2L), collapse = " ")); note(paste0("step_", step$id), FALSE, conditionMessage(r)) }
            describe(step$id); say("   %.1f s", as.numeric(difftime(Sys.time(), t0, units = "secs")))
            if (step$id %in% c("design", "norm", "correlation", "ruv_covariates", "session_export", "da_load", "da")) api$.read_planned(step$id)
            if (!is.null(r)) break
        }
        # the second read of the planned df: the function on the app's own head design (the state manager's), with the run's own result shape
        head_design <- tryCatch(shiny::isolate(ns$omicNormRuvHeadDesign(manager())), error = function(e) e)
        if (!inherits(head_design, "error") && !is.null(head_design)) {
            res <- list(design = "batch_in_model", legacy = FALSE, assays = list(all = list(applied = TRUE, k = 0L)))
            tags <- tryCatch(as.character(ns$omicNormRuvPlannedDfTags(res, head_design, ns$omicGuiRuvTexts("proteins"), "proteins")), error = function(e) conditionMessage(e))
            txt <- gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(tags, collapse = " ")))
            say("omicNormRuvPlannedDfTags on the app's head design: %s", substr(txt, 1L, 400L))
            m <- regmatches(txt, regexpr("Residual degrees of freedom of the differential model: [0-9]+", txt))
            GATE$direct_df <- if (length(m)) as.integer(sub(".*: ", "", m)) else NA_integer_
            GATE$direct_text <- txt
        } else say("omicNormRuvHeadDesign: %s", if (inherits(head_design, "error")) conditionMessage(head_design) else "NULL")
        # the DA record: formula and residual df (the P2 driver's gate)
        record <- tryCatch(shiny::isolate(ns$buildWorkflowAnalysisRecord(manager())), error = function(e) { say("record failed: %s", conditionMessage(e)); NULL })
        model <- record$analyses$differential_abundance$model
        entries <- tryCatch(ns$daResidualDfEntries(model), error = function(e) list())
        GATE$da_df <- vapply(entries, function(e) as.integer(e$residual_df %||% NA_integer_), integer(1))
        GATE$formula <- paste(unlist(model$formula_used %||% NA_character_), collapse = " ; ")
        say("DA record: formula_used %s; residual_df %s", GATE$formula, paste(GATE$da_df, collapse = ","))
        tryCatch(shiny::isolate(ns$closeDIAStateAdapter(workflow_data$state_manager)), error = function(e) say("(close adapter: %s)", conditionMessage(e)))
    })
    invisible(TRUE)
}
res <- tryCatch(run_lane(), error = function(e) { say("SESSION ERROR: %s", conditionMessage(e)); note("session_completed", FALSE, conditionMessage(e)); FALSE })

# --- the checks -------------------------------------------------------------------------------------------------------------------------
note("fixture_12_samples_6_and_6", nrow(DESIGN) == 12L && all(table(DESIGN$group) == 6L) && length(unique(DESIGN$batch)) == 6L, "RPMI 6, Sera 6, day1..day6 two per day")
note("no_error_notifications", ERRS$n == 0L, if (ERRS$n) paste(ERRS$texts, collapse = " || ") else "0 error notifications")
note("planned_df_shown_by_the_normalisation_result_is_5", identical(GATE$planned_df, 5L),
    sprintf("shown %s%s; per step: %s (a 9 or an 8 is a STOP: report, do not work around)", if (is.na(GATE$planned_df)) "NOT FOUND" else GATE$planned_df,
        if (is.na(GATE$planned_step)) "" else paste0(" after step ", GATE$planned_step),
        paste(vapply(names(GATE$by_step), function(n) sprintf("%s=%s/%s", n, GATE$by_step[[n]]$state, if (is.na(GATE$by_step[[n]]$df)) "-" else GATE$by_step[[n]]$df), ""), collapse = "; ")))
note("planned_df_function_on_the_app_head_design_is_5", identical(GATE$direct_df %||% NA_integer_, 5L),
    sprintf("omicNormRuvPlannedDfTags %s", if (is.null(GATE$direct_df) || is.na(GATE$direct_df)) "NOT READ" else GATE$direct_df))
shown <- unlist(GATE$df_outputs)
note("residual_df_lines_other_tabs_report", TRUE, if (length(shown)) paste(sprintf("%s = %s", names(shown), ifelse(is.na(shown), "no df line", shown)), collapse = "; ") else "REPORTED: no residual_df output was readable")
note("residual_df_lines_other_tabs_none_is_9_or_8", !any(shown %in% c(9L, 8L), na.rm = TRUE), "REPORTED: a 9 or an 8 in any tab line would be a STOP")
note("da_formula_holds_batch", !is.null(GATE$formula) && grepl("batch", GATE$formula, fixed = TRUE), GATE$formula %||% "none")
note("da_residual_df_is_5", length(GATE$da_df) > 0L && all(GATE$da_df == 5L), sprintf("DA record residual_df %s", paste(GATE$da_df, collapse = ",")))
write_checks()
all <- do.call(rbind, checks)
say("RESULT %s: %d of %d checks pass", if (all(all$ok)) "PASS" else "FAIL", sum(all$ok), nrow(all))
quit(status = if (all(all$ok)) 0L else 1L)
