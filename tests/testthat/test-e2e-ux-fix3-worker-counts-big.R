# The counts of the Quality control steps in the running app, synthetic data. COUNTS_BIG_CASE "trim" (DIA, LFQ, TMT;
# engine on or off by COUNTS_ENGINE): what every figure holds after Undo, a step applied again, Normalisation and a new
# import. The other cases use a large DIA table with the background worker: the peptide steps still run when the session
# holds the counts of many steps. "straight" and "workaround": the same steps without and with a restart through a saved
# peptide checkpoint, each printing the tables and the analysis record. "first": a first pass to Imputation, 10,800 protein groups. "back": 6,000 protein
# groups, all steps, Undo to the peptide Replicate Filter, then Imputation again.
library(testthat)

wcb_case <- Sys.getenv("COUNTS_BIG_CASE", "")

wcb_engine <- identical(Sys.getenv("COUNTS_ENGINE", "on"), "on")
wcb_log <- tempfile("wcb-counts-", fileext = ".tsv")
wcb_dump <- tempfile("wcb-dump-")

# The session's counts at every write: steps, proteins, total peptides.
wcb_driver <- function(name) {
    project <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    app <- local({
        app_project_dir <- project
        engine <- wcb_engine
        log_path <- wcb_log
        dump <- if (wcb_case %in% c("straight", "workaround")) wcb_dump else ""
        if (nzchar(dump)) dir.create(dump, showWarnings = FALSE)
        function() {
            setwd(app_project_dir)
            options(multischolar.test_mode = TRUE, MultiScholaR.ruv_design_panel = TRUE)
            if (engine) options(multischolar.workflow_launcher = "process")
            library(MultiScholaR)
            assign(".wcbCounts", function(owner, progress) if (inherits(owner, "reactivevalues")) cat(
                paste(progress@steps, collapse = " "), "\t", paste(progress@proteins, collapse = " "), "\t",
                paste(progress@total_peptides, collapse = " "), "\n", sep = "", file = log_path, append = TRUE),
                envir = globalenv())
            # each state's table as first counted, and the analysis record as it now is
            assign(".wcbDump", function(owner) if (nzchar(dump) && inherits(owner, "reactivevalues")) tryCatch({
                ns <- asNamespace("MultiScholaR")
                manager <- shiny::isolate(owner$state_manager)
                state <- manager$current_state
                path <- file.path(dump, paste0(state, ".rds"))
                if (!file.exists(path)) {
                    object <- ns$readDIAStateObject(manager)
                    saveRDS(as.data.frame(if ("protein_quant_table" %in% methods::slotNames(object))
                        object@protein_quant_table else object@peptide_data), path)
                }
                ns$writeWorkflowAnalysisRecord(manager, file.path(dump, "record.json"))
            }, error = function(e) cat("WCB dump failed:", conditionMessage(e), "\n",
                file = file.path(dump, "failed.txt"), append = TRUE)), envir = globalenv())
            suppressMessages(trace("writeWorkflowFilteringProgress", print = FALSE, where = asNamespace("MultiScholaR"),
                tracer = quote({
                    get(".wcbCounts", globalenv())(owner, progress)
                    get(".wcbDump", globalenv())(owner)
                })))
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

# The made-up DIA lane copied `copies` times (400 protein groups each), every copy with its own names and sequences.
wcb_tables <- function(lane, copies) {
    folder <- file.path(.e2e_fixture_root(), lane$fixture_dir)
    rows <- utils::read.delim(file.path(folder, lane$seed_file), check.names = FALSE, stringsAsFactors = FALSE)
    fasta <- readLines(file.path(folder, lane$fasta_file))
    set.seed(1)
    letters20 <- c("A", "G", "S", "T", "V", "L", "I", "P", "F", "Y", "W", "H", "N", "Q", "D", "E")
    tag <- function(copy) paste0("AV", letters20[[copy %/% 16L + 1L]], letters20[[copy %% 16L + 1L]], "S")
    number <- function(x, copy) sprintf("P%05d", as.integer(sub("^P", "", x)) + 400L * copy)
    big <- do.call(rbind, lapply(seq_len(copies) - 1L, function(copy) {
        part <- rows
        if (copy) {
            part$Protein.Group <- number(part$Protein.Group, copy)
            part$Protein.Ids <- number(part$Protein.Ids, copy)
            digits <- as.integer(sub("^P", "", part$Protein.Group))
            part$Protein.Names <- sprintf("SYN%d_HUMAN", digits)
            part$Genes <- sprintf("GENE%d", digits)
            for (name in c("Modified.Sequence", "Stripped.Sequence", "Precursor.Id"))
                part[[name]] <- paste0(tag(copy), part[[name]])
            factor <- stats::ave(numeric(nrow(part)), part$Protein.Group,
                FUN = function(x) rep(exp(stats::rnorm(1)), length(x)))
            for (name in c("Precursor.Quantity", "Precursor.Normalised"))
                part[[name]] <- round(part[[name]] * factor * exp(stats::rnorm(nrow(part), 0, .05)), 1)
        }
        part
    }))
    heads <- grepl("^>", fasta)
    text <- unlist(lapply(seq_len(copies) - 1L, function(copy) {
        lines <- fasta
        digits <- as.integer(sub("^>sp[|]P(\\d+)[|].*", "\\1", lines[heads])) + 400L * copy
        lines[heads] <- sprintf(paste0(">sp|P%05d|SYN%d_HUMAN Synthetic protein %d OS=Homo sapiens OX=9606 ",
            "GN=GENE%d PE=1 SV=1"), digits, digits, digits, digits)
        lines
    }))
    seed <- file.path(tempdir(), "report-big.tsv")
    fasta_big <- file.path(tempdir(), "proteins-big.fasta")
    utils::write.table(big, seed, sep = "\t", quote = FALSE, row.names = FALSE)
    writeLines(text, fasta_big)
    message("WCB table: ", nrow(big), " rows, ", length(unique(big$Protein.Group)), " protein groups, 8 runs")
    list(seed = seed, fasta = fasta_big)
}

# The session's writes of the counts since line `from`, each a list of steps, proteins and totals.
wcb_writes <- function(from = 0L) {
    lines <- if (file.exists(wcb_log)) readLines(wcb_log) else character()
    lapply(strsplit(utils::tail(lines, length(lines) - from), "\t"), function(x) {
        part <- function(i) if (length(x) >= i) strsplit(x[[i]], " ")[[1L]] else character()
        list(steps = part(1L), proteins = part(2L), total = part(3L))
    })
}
wcb_written <- function() if (file.exists(wcb_log)) length(readLines(wcb_log)) else 0L

wcb_window <- function(name, lane, tables = NULL) {
    root <- tempfile("wcb-")
    dir.create(root)
    paths <- e2e_proteomics_project_paths(root, name)
    driver <- wcb_driver(name)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, name, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    wcb_import(driver, lane, tables)
    driver
}

wcb_import <- function(driver, lane, tables = NULL, again = FALSE) {
    e2e_switch_workflow_tab(driver, "proteomics", "setup_import")
    if (is.null(tables)) e2e_upload_lane_inputs(driver, lane) else {
        e2e_upload_file(driver, e2e_input_id("proteomics", "import", "search_results_standard"), tables$seed)
        e2e_upload_file(driver, e2e_input_id("proteomics", "import", "fasta_file_standard"), tables$fasta)
        e2e_set_input(driver, e2e_input_id("proteomics", "import", "format_override"), lane$import_tool)
    }
    e2e_click_process_import(driver, "proteomics")
    if (again) e2e_answer_start_again(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 900000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 600000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 900000L)
}

wcb_tools <- function(driver) {
    qc <- function(input) e2e_input_id("proteomics", "qc", input)
    js <- function(script) e2e_call_driver_method(driver, "get_js", script = script)
    note <- function() js(paste0("window.__noted = []; clearInterval(window.__noting); window.__noting = ",
        "setInterval(function() { document.querySelectorAll('.shiny-notification-content-text').forEach(function(c) {",
        " if (c.textContent && window.__noted.indexOf(c.textContent) < 0) window.__noted.push(c.textContent); }); },",
        " 50); true"))
    said <- function() paste(unlist(js("(window.__noted || [])")), collapse = " // ")
    history <- function() e2e_digest_r6_state_history(e2e_state_digest(driver, timeout = 120000L), "proteomics")
    ready <- function(id) try(driver$wait_for_js(sprintf(paste0("(function() { var e = document.getElementById('%s');",
        " var said = Array.from(document.querySelectorAll('.shiny-notification')).some(function(n) {",
        " return /^Applying /.test(n.innerText); }); var a = window.MultiScholaRPerf107AckState;",
        " return !!e && !e.disabled && !e.classList.contains('disabled') && !said && (!a || !a.received || a.sent); })()"),
        id), timeout = 600000L), silent = TRUE)
    show_tab <- function(group, tab) {
        e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
        e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 120000L)
        # the route's tabset is drawn after the page: asked too early, neither is there
        driver$wait_for_js(sprintf("!!(document.getElementById('%s') || document.getElementById('%s'))",
            qc("qc_tabs_lfq"), qc("qc_tabs_tmt")), timeout = 120000L)
        box <- if (isTRUE(js(sprintf("!!document.getElementById('%s')", qc("qc_tabs_lfq"))))) "qc_tabs_lfq" else
            "qc_tabs_tmt"
        e2e_set_input_and_idle(driver, qc(box), if (group == "peptide_qc") "Peptide QC" else "Protein QC",
            timeout = 600000L)
        e2e_set_input_and_idle(driver, qc(paste0(group, "-", if (group == "peptide_qc") "peptide" else "protein",
            "_filter_tabs")), tab, timeout = 600000L)
    }
    # press, then wait for the step's state in the history or an error notice
    run <- function(group, tab, action, state, set = list()) {
        show_tab(group, tab)
        module <- sub("-[^-]*$", "", action)
        for (name in names(set)) e2e_set_input_and_idle(driver, qc(paste0(module, "-", name)), set[[name]],
            timeout = 600000L)
        Sys.sleep(2)
        ready(qc(action))
        note()
        begun <- Sys.time()
        e2e_call_driver_method(driver, "click", selector = e2e_input_selector(qc(action)))
        repeat {
            Sys.sleep(5)
            done <- state %in% history()
            if (done || grepl("Error", said()) || difftime(Sys.time(), begun, units = "secs") > 900) break
        }
        Sys.sleep(5)
        e2e_wait_for_idle(driver, timeout = 600000L)
        message("WCB ", tab, ": done=", done, " after ", round(as.numeric(difftime(Sys.time(), begun,
            units = "secs"))), " s; notices: ", said())
        done
    }
    undo <- function(group, tab, button) {
        show_tab(group, tab)
        ready(qc(button))
        before <- history()
        e2e_call_driver_method(driver, "click", selector = e2e_input_selector(qc(button)))
        Sys.sleep(2)
        js(sprintf("(function(){var b=document.getElementById('%s'); if (b) b.click(); return !!b;})()",
            qc(paste0(button, "_confirm"))))
        until <- Sys.time() + 120
        while (identical(history(), before) && Sys.time() < until) Sys.sleep(2)
        Sys.sleep(3)
        e2e_wait_for_idle(driver, timeout = 600000L)
        message("WCB Undo: history now ", paste(history(), collapse = " > "))
    }
    list(run = run, undo = undo, history = history)
}

# The peptide steps to Imputation, then (back) the protein steps.
wcb_peptide <- function(tools) {
    peptide <- function(tab, action, state, set = list()) tools$run("peptide_qc", tab, paste0("peptide_qc-", action),
        state, set)
    stopifnot(
        peptide("Q-Value Filter", "qvalue_filter-apply_qvalue_filter", "qvalue_filtered"),
        peptide("Precursor Rollup", "rollup-apply_rollup", "precursor_rollup"),
        peptide("Intensity Filter", "intensity_filter-apply_intensity_filter", "intensity_filtered",
            list(use_strict_mode = FALSE, min_reps_per_group = 2, min_groups = 2, intensity_cutoff_percentile = 0.1)),
        peptide("Protein Evidence", "protein_peptide_filter-apply_protein_peptide_filter", "protein_peptide_filtered",
            list(min_peptides_per_protein = 1, min_peptidoforms_per_protein = 1)),
        peptide("Sample Quality", "sample_filter-apply_sample_filter", "sample_filtered",
            list(min_peptides_per_sample = 1)),
        peptide("Replicate Filter", "replicate_filter-apply_replicate_filter", "replicate_filtered",
            list(replicate_group_column = "group")))
    peptide("Imputation", "imputation-apply_imputation", "imputed", list(proportion_missing_values = 1))
}

test_that("a large DIA table: Imputation runs with the worker", {
    skip_if(!wcb_case %in% c("first", "back"), "COUNTS_BIG_CASE not set")
    skipIfLoadedFromSource()
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["prot_dia"]]
    driver <- wcb_window(paste0("ux-wcb-", wcb_case), lane, wcb_tables(lane, if (wcb_case == "first") 27L else 15L))
    on.exit(e2e_stop_driver(driver), add = TRUE)
    tools <- wcb_tools(driver)
    first <- wcb_peptide(tools)
    message("WCB RESULT first pass Imputation: ", first)
    expect_true(first)
    if (wcb_case == "back") {
        protein <- function(tab, action, state, set = list()) tools$run("protein_qc", tab, paste0("protein_qc-",
            action), state, set)
        stopifnot(
            protein("IQ Protein Rollup", "rollup-apply_iq_rollup", "protein_s4_created"),
            protein("Accession Cleanup", "cleanup-apply_accession_cleanup", "protein_accession_cleaned"),
            protein("Protein Intensity Filter", "intensity_filter-apply_protein_intensity_filter",
                "protein_intensity_filtered", list(use_strict_mode = FALSE, min_reps_per_group = 1, min_groups = 2,
                    proteins_intensity_cutoff_percentile = 0.1)),
            protein("Duplicate Removal", "duplicate_removal-apply_duplicate_removal", "duplicates_removed"),
            protein("Protein Replicate Filter", "replicate_filter-apply_protein_replicate_filter",
                "protein_replicate_filtered"))
        for (i in 1:6) tools$undo("protein_qc", "Protein Replicate Filter",
            "protein_qc-replicate_filter-revert_protein_replicate_filter")
        again <- tools$run("peptide_qc", "Imputation", "peptide_qc-imputation-apply_imputation", "imputed",
            list(proportion_missing_values = 0.5))
        message("WCB RESULT Imputation after going back: ", again)
        expect_true(again)
    }
})

wcb_protein <- function(tools, step, set = list()) {
    steps <- list(rollup = list("IQ Protein Rollup", "rollup-apply_iq_rollup", "protein_s4_created"),
        cleanup = list("Accession Cleanup", "cleanup-apply_accession_cleanup", "protein_accession_cleaned"),
        intensity = list("Protein Intensity Filter", "intensity_filter-apply_protein_intensity_filter",
            "protein_intensity_filtered"),
        duplicates = list("Duplicate Removal", "duplicate_removal-apply_duplicate_removal", "duplicates_removed"))
    step <- steps[[step]]
    stopifnot(tools$run("protein_qc", step[[1L]], paste0("protein_qc-", step[[2L]]), step[[3L]], set))
}
wcb_intensity <- function(reps, percentile) list(use_strict_mode = FALSE, min_reps_per_group = reps, min_groups = 2,
    proteins_intensity_cutoff_percentile = percentile)
wcb_undo <- function(tools, times) for (i in seq_len(times)) tools$undo("protein_qc", "Protein Replicate Filter",
    "protein_qc-replicate_filter-revert_protein_replicate_filter")
wcb_total <- function(label) {
    last <- wcb_writes()
    last <- last[[length(last)]]
    as.numeric(last$total[[match(label, last$steps)]])
}

for (wcb_lane in c("prot_dia", "prot_lfq", "prot_tmt")) local({
    lane_id <- wcb_lane
    test_that(paste(lane_id, "no figure holds the counts of an undone step or of the file before"), {
        skip_if(wcb_case != "trim", "COUNTS_BIG_CASE not set")
        skipIfLoadedFromSource()
        skip_if_no_e2e_browser()
        unlink(wcb_log)
        lane <- read_e2e_manifest()[[lane_id]]
        dia <- lane_id == "prot_dia"
        driver <- wcb_window(paste0("ux-wcb-", sub("_", "-", lane_id)), lane)
        on.exit(e2e_stop_driver(driver), add = TRUE)
        tools <- wcb_tools(driver)
        say <- function(what) {
            last <- wcb_writes()
            last <- last[[length(last)]]
            message("WCB ", lane_id, " engine ", wcb_engine, " | ", what, ": ", paste(last$steps, collapse = " "),
                " | ", paste(last$proteins, collapse = " "), " | ", paste(last$total, collapse = " "))
            last$steps
        }
        if (dia) {
            stopifnot(wcb_peptide(tools))
            wcb_protein(tools, "rollup")
        }
        wcb_protein(tools, "cleanup")
        wcb_protein(tools, "intensity", wcb_intensity(1, 0.1))
        wcb_protein(tools, "duplicates")
        held <- say("protein steps")
        expect_true(all(c("10_protein_accession_cleaned", "11_protein_intensity_filtered",
            "12_duplicates_removed") %in% held), info = paste(held, collapse = " "))
        if (dia) {
            before <- wcb_total("11_protein_intensity_filtered")
            wcb_undo(tools, 2L)
            wcb_protein(tools, "intensity", wcb_intensity(3, 40))
            say("stricter intensity filter after Undo")
            expect_lt(wcb_total("11_protein_intensity_filtered"), before)
            wcb_protein(tools, "duplicates")
        }
        wcb_undo(tools, 1L)
        from <- wcb_written()
        e2e_run_prot_normalization_export(driver, timeout = 600000L, ruv_design = "groups_all_features", ruv_k = 1)
        Sys.sleep(10)
        writes <- wcb_writes(from)
        say("Normalisation after Undo")
        expect_gt(length(writes), 0L)
        labels <- unique(unlist(lapply(writes, `[[`, "steps")))
        expect_false("12_duplicates_removed" %in% labels, info = paste(labels, collapse = " "))
        expect_true(all(c("11_RUV_filtered", "12_correlation_filtered") %in% labels),
            info = paste(labels, collapse = " "))
        wcb_import(driver, lane, again = TRUE)
        from <- wcb_written()
        if (dia) {
            stopifnot(tools$run("peptide_qc", "Q-Value Filter", "peptide_qc-qvalue_filter-apply_qvalue_filter",
                "qvalue_filtered"))
        } else wcb_protein(tools, "cleanup")
        Sys.sleep(5)
        after <- say("first step after a new import")
        expect_identical(after[after != "1_Raw_Data"], if (dia) "2_qval_filtered" else "10_protein_accession_cleaned")
    })
})

# What the two comparison runs print: one line per table and per recorded step, the same text when the numbers are.
wcb_report <- function() {
    for (path in sort(list.files(wcb_dump, "[.]rds$", full.names = TRUE))) {
        table <- readRDS(path)
        numbers <- vapply(table, is.numeric, logical(1))
        table[numbers] <- lapply(table[numbers], signif, 10)
        table <- table[do.call(order, c(unname(as.list(table[!numbers])), unname(as.list(table[numbers])))),
            sort(names(table))]
        rownames(table) <- NULL
        message("WCBTABLE ", basename(path), " | ", nrow(table), " x ", ncol(table), " | missing ",
            sum(is.na(table)), " | sum ", format(sum(as.matrix(table[vapply(table, is.numeric, logical(1))]),
                na.rm = TRUE), digits = 12), " | ", digest::digest(lapply(table, as.vector)))
    }
    record <- jsonlite::read_json(file.path(wcb_dump, "record.json"), simplifyVector = FALSE)
    for (step in record$steps) message("WCBSTEP ", step$state %||% "", " | ", jsonlite::toJSON(step[intersect(
        c("operation", "variant", "parameters", "outcomes", "dimensions"), names(step))], auto_unbox = TRUE))
    message("WCBRECORD fields: ", paste(sort(names(record)), collapse = " "))
    if (file.exists(file.path(wcb_dump, "failed.txt"))) message(paste(readLines(file.path(wcb_dump, "failed.txt")),
        collapse = "\n"))
}

wcb_project <- function(name, root, existing = FALSE) {
    driver <- wcb_driver(name)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, name, root, timeout = 60000L)
    # "Project Already Exists": the button "Use Existing Project", never "Overwrite Project"
    if (existing) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    driver
}

wcb_suffix <- function(driver, suffix) as.character(e2e_call_driver_method(driver, "get_js",
    script = sprintf("(document.querySelector(\"[id$='%s']\") || {}).id || ''", suffix)))
wcb_click <- function(driver, suffix) {
    id <- wcb_suffix(driver, suffix)
    e2e_call_driver_method(driver, "click", selector = paste0("#", id))
}
wcb_checkpoint_said <- function(driver) as.character(e2e_call_driver_method(driver, "get_js",
    script = "(document.querySelector(\"[id$='peptide_checkpoint_status']\") || {}).innerText || ''"))

test_that("a large DIA table: the steps straight through, or through a saved peptide checkpoint and a restart", {
    skip_if(!wcb_case %in% c("straight", "workaround"), "COUNTS_BIG_CASE not set")
    skipIfLoadedFromSource()
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["prot_dia"]]
    name <- "ux-wcb-workaround"
    root <- tempfile("wcb-")
    dir.create(root)
    paths <- e2e_proteomics_project_paths(root, name)
    tables <- wcb_tables(lane, 27L)
    driver <- wcb_project(name, root)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    guiEntryInstallUniprotCache(paths)
    wcb_import(driver, lane, tables)
    tools <- wcb_tools(driver)
    first <- wcb_peptide(tools)
    message("WCB RESULT first pass Imputation: ", first)
    if (wcb_case == "workaround") {
        # the first pass now succeeds; the case stays to cover checkpoint, restart and the later steps on a large table
        expect_true(first)
        wcb_click(driver, "save_peptide_checkpoint")
        until <- Sys.time() + 600
        while (!nzchar(wcb_checkpoint_said(driver)) && Sys.time() < until) Sys.sleep(5)
        message("WCB checkpoint: ", wcb_checkpoint_said(driver))
        archive <- list.files(root, "[.]msdia[.]tar$", recursive = TRUE, full.names = TRUE)
        stopifnot(length(archive) == 1L)
        e2e_stop_driver(driver)
        driver <- wcb_project(name, root, existing = TRUE)
        e2e_upload_file(driver, wcb_suffix(driver, "peptide_checkpoint_upload"), archive)
        Sys.sleep(5)
        wcb_click(driver, "open_peptide_checkpoint")
        until <- Sys.time() + 600
        while (!grepl("opened|failed", wcb_checkpoint_said(driver)) && Sys.time() < until) Sys.sleep(5)
        message("WCB checkpoint: ", wcb_checkpoint_said(driver))
        tools <- wcb_tools(driver)
        message("WCB history after opening: ", paste(tools$history(), collapse = " > "))
        first <- tools$run("peptide_qc", "Imputation", "peptide_qc-imputation-apply_imputation", "imputed",
            list(proportion_missing_values = 1))
        message("WCB RESULT Imputation after the restart: ", first)
    }
    expect_true(first)
    wcb_protein(tools, "rollup")
    wcb_protein(tools, "cleanup")
    wcb_protein(tools, "intensity", wcb_intensity(1, 0.1))
    wcb_protein(tools, "duplicates")
    stopifnot(tools$run("protein_qc", "Protein Replicate Filter",
        "protein_qc-replicate_filter-apply_protein_replicate_filter", "protein_replicate_filtered"))
    Sys.sleep(10)
    message("WCB history at the end: ", paste(tools$history(), collapse = " > "))
    wcb_report()
})
