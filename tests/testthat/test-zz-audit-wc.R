# Audit probe (not to be merged): which step counts the session holds after every step, Undo, repeat, normalisation,
# new import and load; beside them the number of proteins in the table itself. Made-up data only.
library(testthat)

aw_engine <- identical(Sys.getenv("AUDIT_ENGINE", "on"), "on")
aw_case <- Sys.getenv("AUDIT_CASE", "dia")
aw_log <- tempfile("audit-log-", fileext = ".txt")
file.create(aw_log)
aw_say <- function(...) { line <- paste0(...); cat(line, "\n", file = aw_log, append = TRUE); cat("AUDIT ", line, "\n", sep = "") }

aw_driver <- function(name) {
    project <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    app <- local({
        app_project_dir <- project; engine <- aw_engine; log_path <- aw_log
        function() {
            setwd(app_project_dir)
            options(multischolar.test_mode = TRUE, MultiScholaR.ruv_design_panel = TRUE)
            if (engine) options(multischolar.workflow_launcher = "process")
            library(MultiScholaR)
            ns <- asNamespace("MultiScholaR")
            seen <- new.env()
            assign(".auditCounts", function(owner, progress) tryCatch({
                bus <- shiny::getDefaultReactiveDomain()$userData$workflow_data
                manager <- if (is.null(bus)) NULL else shiny::isolate(bus$state_manager)
                history <- if (is.null(manager)) character() else ns$diaStateHistory(manager)
                key <- if (is.null(manager)) "none" else tryCatch(ns$getDIAStateReference(manager)$entity_id, error = function(e) "none")
                if (is.null(seen[[key]])) seen[[key]] <- tryCatch({
                    object <- ns$readDIAStateObject(manager)
                    if ("protein_quant_table" %in% methods::slotNames(object)) {
                        table <- object@protein_quant_table
                        runs <- setdiff(names(table)[vapply(table, is.numeric, logical(1))], object@protein_id_column)
                        paste0(length(unique(table[[object@protein_id_column]])), " proteins, ",
                            sum(!is.na(as.matrix(table[runs]))), " values")
                    } else {
                        table <- object@peptide_data
                        paste0(length(unique(table[["Protein.Ids"]])), " proteins, ", nrow(unique(table[c("Protein.Ids", "Stripped.Sequence")])), " peptides")
                    }
                }, error = function(e) paste("unreadable:", conditionMessage(e)))
                context <- if (is.null(bus)) NA else as.numeric(utils::object.size(ns$workflowCompletionContext(bus)))
                steps <- if (is.null(progress)) "(emptied)" else if (!length(progress@steps)) "(none)" else
                    paste0(progress@steps, "=", progress@proteins, "/", vapply(progress@proteins_per_run, \(x) sum(x$n_proteins), 0),
                        "/", progress@total_peptides, collapse = " ")
                cat(sprintf("  [%s] at %s | %s | table: %s | session context %.2f MiB\n", if (identical(class(owner), class(bus))) "session" else "figure",
                    if (length(history)) paste(utils::tail(history, 1L), collapse = "") else "-", steps, seen[[key]], context / 1048576),
                    file = log_path, append = TRUE)
            }, error = function(e) cat("  hook failed:", conditionMessage(e), "\n", file = log_path, append = TRUE)), envir = globalenv())
            suppressMessages(trace("writeWorkflowFilteringProgress", tracer = quote(get(".auditCounts", globalenv())(owner, progress)),
                print = FALSE, where = ns))
            if (!engine) return(run_app(test_mode = TRUE))
            application <- MultiScholaR:::WorkflowExecutionApplication$new()
            directory <- tempfile("application-")
            dir.create(directory)
            application$config <- MultiScholaR:::workflowProcessApplicationConfig(directory, FALSE, 0L)
            application$pid <- Sys.getpid()
            run_app(test_mode = TRUE, workflow_execution = application)
        }
    })
    shinytest2::AppDriver$new(app_dir = app, name = name, seed = 20260428L, timeout = 90000L, load_timeout = 180000L,
        width = 1366L, height = 900L, options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))
}

aw_tools <- function(driver) {
    qc <- function(input) e2e_input_id("proteomics", "qc", input)
    said <- function() paste(unlist(driver$get_js("(window.__noted || [])")), collapse = " // ")
    ready <- function(id) try(driver$wait_for_js(sprintf(paste0("(function() { var e = document.getElementById('%s');",
        " var said = Array.from(document.querySelectorAll('.shiny-notification')).some(function(n) {",
        " return /^Applying /.test(n.innerText); }); var a = window.MultiScholaRPerf107AckState;",
        " return !!e && !e.disabled && !e.classList.contains('disabled') && !said && (!a || !a.received || a.sent); })()"), id),
        timeout = 180000L), silent = TRUE)
    lines <- function() length(readLines(aw_log, warn = FALSE))
    history <- function() e2e_digest_r6_state_history(e2e_state_digest(driver, timeout = 60000L), "proteomics")
    settle <- function(from, wait = 300) {
        until <- Sys.time() + wait
        while (lines() == from && Sys.time() < until) Sys.sleep(1)
        repeat { now <- lines(); Sys.sleep(6); if (lines() == now || Sys.time() > until) break }
        e2e_wait_for_idle(driver, timeout = 240000L)
    }
    show_tab <- function(group, tab) {
        e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
        e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 120000L)
        box <- if (isTRUE(driver$get_js(sprintf("!!document.getElementById('%s')", qc("qc_tabs_lfq"))))) "qc_tabs_lfq" else "qc_tabs_tmt"
        e2e_set_input_and_idle(driver, qc(box), if (group == "peptide_qc") "Peptide QC" else "Protein QC", timeout = 120000L)
        e2e_set_input_and_idle(driver, qc(paste0(group, "-", if (group == "peptide_qc") "peptide" else "protein", "_filter_tabs")), tab, timeout = 120000L)
    }
    run <- function(group, tab, action, set = list(), wait = 300) {
        aw_say("== ", tab, if (length(set)) paste0(" (", paste(names(set), unlist(set), sep = "=", collapse = ", "), ")"))
        show_tab(group, tab)
        module <- sub("-[^-]*$", "", action)
        for (name in names(set)) e2e_set_input_and_idle(driver, qc(paste0(module, "-", name)), set[[name]], timeout = 120000L)
        Sys.sleep(2); ready(qc(action))
        e2e_note_notices(driver)
        from <- lines()
        e2e_call_driver_method(driver, "click", selector = e2e_input_selector(qc(action)))
        settle(from, wait)
        new <- readLines(aw_log, warn = FALSE)[-seq_len(from)]
        aw_say("   notices: ", said())
        aw_say("   history: ", paste(history(), collapse = " > "))
        cat(new, sep = "\n")
        invisible(new)
    }
    undo <- function(group, tab, button, times = 1L) for (i in seq_len(times)) {
        show_tab(group, tab)
        ready(qc(button))
        before <- history()
        e2e_note_notices(driver)
        e2e_call_driver_method(driver, "click", selector = e2e_input_selector(qc(button)))
        Sys.sleep(2)
        asked <- as.character(driver$get_js("Array.from(document.querySelectorAll('.modal-body')).map(function(e){return e.innerText;}).join(' | ')"))
        driver$get_js(sprintf("(function(){var b=document.getElementById('%s'); if (b) b.click(); return !!b;})()", qc(paste0(button, "_confirm"))))
        until <- Sys.time() + 60
        while (identical(history(), before) && Sys.time() < until) Sys.sleep(1)
        Sys.sleep(3); e2e_wait_for_idle(driver, timeout = 120000L)
        aw_say("== Undo: asked '", asked, "'; history now ", paste(history(), collapse = " > "), "; notices: ", said())
    }
    normalise <- function(k = 1) {
        aw_say("== Normalise with RUV, k = ", k, ", then skip the correlation filter, then export the session")
        from <- lines()
        e2e_run_prot_normalization_export(driver, timeout = 600000L, ruv_design = "groups_all_features", ruv_k = k)
        settle(from, 60)
        cat(readLines(aw_log, warn = FALSE)[-seq_len(from)], sep = "\n")
        aw_say("   history: ", paste(history(), collapse = " > "))
    }
    list(run = run, undo = undo, normalise = normalise, history = history, lines = lines, settle = settle, said = said)
}

aw_window <- function(name, lane, seed = NULL, fasta = NULL, limpa = FALSE) {
    root <- tempfile("audit-")
    dir.create(root)
    paths <- e2e_proteomics_project_paths(root, name)
    driver <- aw_driver(name)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, name, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    list(driver = driver, paths = paths, root = root, import = function(again = FALSE) {
        aw_say("== Import ", lane$lane_id, if (again) " again in the same window")
        e2e_switch_workflow_tab(driver, "proteomics", "setup_import")
        if (is.null(seed)) e2e_upload_lane_inputs(driver, lane) else {
            e2e_upload_file(driver, e2e_input_id("proteomics", "import", "search_results_standard"), seed)
            e2e_upload_file(driver, e2e_input_id("proteomics", "import", "fasta_file_standard"), fasta)
            e2e_set_input(driver, e2e_input_id("proteomics", "import", "format_override"), lane$import_tool)
        }
        if (limpa) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
        e2e_click_process_import(driver, "proteomics")
        if (again) e2e_answer_start_again(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 300000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 300000L)
    })
}

aw_protein <- list(
    cleanup = list("protein_qc", "Accession Cleanup", "protein_qc-cleanup-apply_accession_cleanup"),
    intensity = list("protein_qc", "Protein Intensity Filter", "protein_qc-intensity_filter-apply_protein_intensity_filter"),
    duplicates = list("protein_qc", "Duplicate Removal", "protein_qc-duplicate_removal-apply_duplicate_removal"),
    replicate = list("protein_qc", "Protein Replicate Filter", "protein_qc-replicate_filter-apply_protein_replicate_filter"))
aw_do <- function(tools, step, ...) do.call(tools$run, c(aw_protein[[step]], list(...)))
aw_undo <- function(tools, times = 1L) tools$undo("protein_qc", "Protein Replicate Filter", "protein_qc-replicate_filter-revert_protein_replicate_filter", times)
aw_strict <- function(percentile, reps = 3) list(use_strict_mode = FALSE, min_reps_per_group = reps, min_groups = 2, proteins_intensity_cutoff_percentile = percentile)

aw_peptide_steps <- function(tools, evidence = 2, percentile = 10) {
    tools$run("peptide_qc", "Q-Value Filter", "peptide_qc-qvalue_filter-apply_qvalue_filter")
    tools$run("peptide_qc", "Precursor Rollup", "peptide_qc-rollup-apply_rollup")
    tools$run("peptide_qc", "Intensity Filter", "peptide_qc-intensity_filter-apply_intensity_filter",
        list(use_strict_mode = FALSE, min_reps_per_group = 2, min_groups = 2, intensity_cutoff_percentile = percentile))
    tools$run("peptide_qc", "Protein Peptides", "peptide_qc-protein_peptide_filter-apply_protein_peptide_filter",
        list(min_peptides_per_protein = evidence, min_peptidoforms_per_protein = evidence))
    tools$run("peptide_qc", "Sample Quality", "peptide_qc-sample_filter-apply_sample_filter", list(min_peptides_per_sample = 1))
    tools$run("peptide_qc", "Replicate Filter", "peptide_qc-replicate_filter-apply_replicate_filter")
    tools$run("peptide_qc", "Imputation", "peptide_qc-imputation-apply_imputation", list(proportion_missing_values = 1))
    tools$run("protein_qc", "IQ Protein Rollup", "protein_qc-rollup-apply_iq_rollup")
}

aw_guard <- function(window, code) tryCatch(code, error = function(e) {
    aw_say("STOPPED: ", conditionMessage(e))
    cat("page says: ", as.character(window$driver$get_js("document.body.innerText.slice(0, 3000)")), "\n")
    cat(utils::tail(utils::capture.output(print(window$driver$get_logs())), 80L), sep = "\n")
    testthat::fail(conditionMessage(e))
})

if (aw_case == "dia") test_that("DIA: steps, Undo, another order, a repeat, normalisation, a new import, a load", {
    window <- aw_window("aw-dia", read_e2e_manifest()[["prot_dia"]])
    on.exit(e2e_stop_driver(window$driver), add = TRUE)
    tools <- aw_tools(window$driver)
    aw_guard(window, {
        window$import()
        aw_peptide_steps(tools)
        aw_do(tools, "cleanup")
        aw_do(tools, "intensity", set = aw_strict(15))
        aw_do(tools, "duplicates")
        aw_do(tools, "replicate")
        aw_undo(tools, 2L)
        aw_do(tools, "replicate"); aw_do(tools, "duplicates")          # the other order
        aw_undo(tools, 3L)
        aw_do(tools, "intensity", set = aw_strict(40, 4))               # Undo, a stricter cutoff, applied again
        aw_do(tools, "replicate"); aw_do(tools, "duplicates")
        aw_undo(tools, 1L)                                            # one step undone, then on to normalisation
        tools$normalise()
        aw_undo(tools, 3L)                                            # back over the normalisation
        aw_do(tools, "duplicates")
        tools$run("peptide_qc", "Q-Value Filter", "peptide_qc-qvalue_filter-apply_qvalue_filter")
        aw_say("== Load the exported session")
        e2e_switch_workflow_tab(window$driver, "proteomics", "differential_expression")
        from <- tools$lines()
        e2e_note_notices(window$driver)
        e2e_click_da_load_session(window$driver, "proteomics", timeout = 120000L)
        Sys.sleep(10); e2e_wait_for_idle(window$driver, timeout = 240000L)
        aw_say("   history: ", paste(tools$history(), collapse = " > "), "; notices: ", tools$said())
        aw_undo(tools, 3L)
        aw_do(tools, "duplicates")
        window$import(again = TRUE)
        tools$run("peptide_qc", "Q-Value Filter", "peptide_qc-qvalue_filter-apply_qvalue_filter")
    })
    succeed()
})

if (aw_case == "lfq") test_that("LFQ: steps, normalisation, a new import in the same window", {
    window <- aw_window("aw-lfq", read_e2e_manifest()[["prot_lfq"]])
    on.exit(e2e_stop_driver(window$driver), add = TRUE)
    tools <- aw_tools(window$driver)
    aw_guard(window, {
        window$import()
        aw_do(tools, "cleanup"); aw_do(tools, "intensity", set = aw_strict(15, 4)); aw_do(tools, "duplicates"); aw_do(tools, "replicate")
        tools$normalise()
        window$import(again = TRUE)
        aw_do(tools, "cleanup"); aw_do(tools, "intensity", set = aw_strict(5, 2))
    })
    succeed()
})

if (aw_case == "limpa") test_that("DIA with limpa: the steps", {
    window <- aw_window("aw-limpa", read_e2e_manifest()[["prot_dia_limpa"]], limpa = TRUE)
    on.exit(e2e_stop_driver(window$driver), add = TRUE)
    tools <- aw_tools(window$driver)
    aw_guard(window, {
        window$import()
        tools$run("peptide_qc", "Q-Value Filter", "peptide_qc-qvalue_filter-apply_qvalue_filter")
        tools$run("peptide_qc", "Precursor Rollup", "peptide_qc-rollup-apply_rollup")
        tools$run("peptide_qc", "Log2 Matrix", "peptide_qc-log2_matrix-apply_log2_matrix")
        tools$run("peptide_qc", "Peptide Accession Cleanup", "peptide_qc-accession_cleanup-apply_peptide_accession")
        tools$run("protein_qc", "DPC Quantification", "protein_qc-dpc_quant-apply_dpc_quant")
        tools$run("protein_qc", "Between-Sample Normalisation", "protein_qc-normalisation-apply_protein_normalisation")
        tools$run("protein_qc", "Peptide Count Filter", "protein_qc-peptide_count-apply_peptide_count")
    })
    succeed()
})

if (aw_case == "big") test_that("DIA with 6,400 proteins: back to the peptide steps after the protein steps", {
    lane <- read_e2e_manifest()[["prot_dia"]]
    folder <- file.path(.e2e_fixture_root(), lane$fixture_dir)
    rows <- utils::read.delim(file.path(folder, lane$seed_file), check.names = FALSE, stringsAsFactors = FALSE)
    fasta <- readLines(file.path(folder, lane$fasta_file))
    set.seed(1)
    copies <- 16L
    number <- function(x, copy) sprintf("P%05d", as.integer(sub("^P", "", x)) + 400L * copy)
    tag <- function(copy) paste0("AV", c("A", "G", "S", "T", "V", "L", "I", "P", "F", "Y", "W", "H", "N", "Q", "D", "E")[[copy + 1L]], "S")
    big <- do.call(rbind, lapply(seq_len(copies) - 1L, function(copy) {
        part <- rows
        if (copy) {
            part$Protein.Group <- number(part$Protein.Group, copy); part$Protein.Ids <- number(part$Protein.Ids, copy)
            digits <- as.integer(sub("^P", "", part$Protein.Group))
            part$Protein.Names <- sprintf("SYN%d_HUMAN", digits); part$Genes <- sprintf("GENE%d", digits)
            for (name in c("Modified.Sequence", "Stripped.Sequence", "Precursor.Id")) part[[name]] <- paste0(tag(copy), part[[name]])
            factor <- stats::ave(numeric(nrow(part)), part$Protein.Group, FUN = function(x) rep(exp(stats::rnorm(1)), length(x)))
            for (name in c("Precursor.Quantity", "Precursor.Normalised")) part[[name]] <- round(part[[name]] * factor * exp(stats::rnorm(nrow(part), 0, .05)), 1)
        }
        part
    }))
    heads <- grepl("^>", fasta)
    text <- unlist(lapply(seq_len(copies) - 1L, function(copy) {
        lines <- fasta
        digits <- as.integer(sub("^>sp[|]P(\\d+)[|].*", "\\1", lines[heads])) + 400L * copy
        lines[heads] <- sprintf(">sp|P%05d|SYN%d_HUMAN Synthetic protein %d OS=Homo sapiens OX=9606 GN=GENE%d PE=1 SV=1", digits, digits, digits, digits)
        lines
    }))
    seed <- file.path(tempdir(), "report-big.tsv"); fasta_big <- file.path(tempdir(), "proteins-big.fasta")
    utils::write.table(big, seed, sep = "\t", quote = FALSE, row.names = FALSE)
    writeLines(text, fasta_big)
    aw_say("big table: ", nrow(big), " rows, ", length(unique(big$Protein.Group)), " protein groups, 8 runs")
    window <- aw_window("aw-big", lane, seed = seed, fasta = fasta_big)
    on.exit(e2e_stop_driver(window$driver), add = TRUE)
    tools <- aw_tools(window$driver)
    aw_guard(window, {
        window$import()
        aw_peptide_steps(tools, evidence = 1, percentile = 0.1)
        aw_do(tools, "cleanup"); aw_do(tools, "intensity", set = aw_strict(0.1, 1)); aw_do(tools, "duplicates"); aw_do(tools, "replicate")
        aw_undo(tools, 6L)
        tools$run("peptide_qc", "Imputation", "peptide_qc-imputation-apply_imputation", list(proportion_missing_values = 0.5), wait = 90)
        aw_say("RESULT imputation applied again: ", "imputed" %in% tools$history())
        tools$run("peptide_qc", "Imputation", "peptide_qc-imputation-apply_imputation", list(proportion_missing_values = 0.5), wait = 90)
        aw_say("RESULT imputation, a second press: ", "imputed" %in% tools$history())
    })
    succeed()
})

if (aw_case == "load") test_that("LFQ: the exported session is loaded in the same window, then a step is applied again", {
    window <- aw_window("aw-load", read_e2e_manifest()[["prot_lfq"]])
    on.exit(e2e_stop_driver(window$driver), add = TRUE)
    tools <- aw_tools(window$driver)
    aw_guard(window, {
        window$import()
        aw_do(tools, "cleanup"); aw_do(tools, "intensity", set = aw_strict(15, 4)); aw_do(tools, "duplicates"); aw_do(tools, "replicate")
        tools$normalise()
        aw_say("== Load the exported session")
        e2e_switch_workflow_tab(window$driver, "proteomics", "differential_expression")
        e2e_note_notices(window$driver)
        from <- tools$lines()
        e2e_click_da_load_session(window$driver, "proteomics", timeout = 120000L)
        Sys.sleep(20); e2e_wait_for_idle(window$driver, timeout = 240000L)
        aw_say("   history: ", paste(tools$history(), collapse = " > "), "; notices: ", tools$said())
        aw_undo(tools, 3L)
        aw_do(tools, "replicate")
    })
    succeed()
})

if (aw_case == "loadfile") test_that("LFQ: a chosen session file is loaded over an open analysis, then a step is applied again", {
    window <- aw_window("aw-loadfile", read_e2e_manifest()[["prot_lfq"]])
    on.exit(e2e_stop_driver(window$driver), add = TRUE)
    tools <- aw_tools(window$driver)
    driver <- window$driver
    aw_guard(window, {
        window$import()
        aw_do(tools, "cleanup"); aw_do(tools, "intensity", set = aw_strict(15, 4)); aw_do(tools, "duplicates"); aw_do(tools, "replicate")
        tools$normalise()
        Sys.sleep(5)
        saved <- list.files(window$root, "[.]msdia.*[.]tar$", recursive = TRUE, full.names = TRUE)
        file <- file.path(tempdir(), basename(saved[[1L]]))
        file.copy(saved[[1L]], file)
        aw_say("== Load the chosen file ", basename(file))
        e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
        e2e_wait_for_idle(driver, timeout = 240000L)
        e2e_note_notices(driver)
        e2e_upload_file(driver, e2e_input_id("proteomics", "da", "session_archive_standard"), file)
        Sys.sleep(5)
        e2e_click_da_load_session(driver, "proteomics", timeout = 120000L)
        Sys.sleep(10); e2e_wait_for_idle(driver, timeout = 240000L)
        aw_say("   asked: ", as.character(driver$get_js("Array.from(document.querySelectorAll('.modal-content')).map(function(e){return e.innerText;}).join(' | ')")))
        driver$get_js("(function(){var b=Array.from(document.querySelectorAll('.modal-footer button')).filter(function(e){return !/cancel|keep/i.test(e.innerText);})[0]; if (b) b.click(); return !!b;})()")
        Sys.sleep(20); e2e_wait_for_idle(driver, timeout = 240000L)
        aw_say("   history: ", paste(tools$history(), collapse = " > "), "; notices: ", tools$said())
        aw_undo(tools, 3L)
        aw_do(tools, "replicate")
        tools$normalise()
    })
    succeed()
})
