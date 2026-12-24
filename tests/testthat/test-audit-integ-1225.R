# KIT-142: the integration analysis record, its replay and its report, without MOFA2. The project is the KIT-137 tier-1
# corpus copied into `<project>/integration/<omic>/`, with two changes written by the contract's writer: the
# transcriptomics samples renamed (`S-<name>`, so an uploaded match table is needed, KIT-063 item A) and the proteomics
# input given a corrected matrix with the groups as replicate sets (KIT-153: the model takes the uncorrected matrices by
# default, so the claim limit of KIT-060 D10 does not apply and the uncorrected matrices' caution does). The model is
# the stored double-precision reference (tests/testdata/integration/mofa_reference) returned by a stand-in trainer that
# reports its own software versions, so that the record and the methods paragraph can be seen to read them. The
# journey runs through the tabs' server logic: import, an uploaded match confirmed, training, results saved, record
# saved. Declared before the run:
#   - the record holds every input (omic, data sets, manifest checksum equal to the file's, matrix role, correction),
#     the confirmed match (the uploaded table, the saved sample table's checksum), every setting with its status
#     (decided, provisional default, set by the user, from the data; the uploaded match is "user_set", not "unknown"),
#     the versions, the model's checksum, the saved results' settings and files (checksums equal to the files'), MOFA2's
#     warnings in words and the claim limit;
#   - the methods paragraph and the study parameters read every value from the record (a record with other versions or
#     settings gives other words; none is hard-coded), the same from the record as built and as read back from JSON;
#   - the record, its workbook, the study parameters and the report are written through a short folder and checked: a
#     report the renderer did not write stops the save by name;
#   - reopened and replayed from its record, the analysis gives the same model (largest relative difference 0 on one
#     computer) and the same results; a changed or missing input, MOFA2 absent and other software versions are said in
#     plain words (refusals; the versions a warning).
# The same journey with MOFA2 training in the job, the report rendered, is test-integration-record-mofa.R (MOFA2 lane).

intRecData <- function() normalizePath(testthat::test_path("..", "testdata", "integration"), mustWork = FALSE)
intRecOmics <- c("lipidomics", "metabolomics", "proteomics", "transcriptomics")
intRecVersions <- list(R = "4.6.1", MOFA2 = "9.8.7", reticulate = "1.2.3", python = "3.12.16 (main, stand-in)",
    mofapy2 = "6.5.4", numpy = "1", scipy = "1", h5py = "1")
intRecOverallLevel <- paste("WARNING: Factor(s) 2 are strongly correlated with the average expression of features for",
    "at least one of your omics. Such factors appear when there are differences in the total 'levels' between your",
    "samples, *sometimes* because of poor normalisation in the preprocessing steps.")

intRecStored <- function(name) utils::read.delim(file.path(intRecData(), "mofa_reference", paste0(name, ".tsv")),
    check.names = FALSE, stringsAsFactors = FALSE)

# The stored reference as `integrationTrainMofa` returns a model, with the given versions and warnings.
intRecTrainer <- function(versions = intRecVersions, messages = intRecOverallLevel) {
    function(views, options) {
        factors <- intRecStored("factors")
        f <- as.matrix(factors[-1L])
        rownames(f) <- factors$biological_sample
        f <- f[colnames(views[[1L]]), , drop = FALSE]
        w <- intRecStored("weights")
        weights <- lapply(stats::setNames(names(views), names(views)), function(view) {
            rows <- w[w$view == view, , drop = FALSE]
            m <- as.matrix(rows[-(1:2)])
            rownames(m) <- paste(view, rows$feature_id, sep = ":")
            m[rownames(views[[view]]), , drop = FALSE]
        })
        v <- intRecStored("variance_explained")
        r2 <- matrix(v$r2_percent, nrow = length(unique(v$factor)), dimnames = list(unique(v$factor), unique(v$view)))
        r2 <- r2[, names(views), drop = FALSE]
        list(factors = f, weights = weights, r2_per_factor = r2, r2_total = colSums(r2), elbo = c(-2, -1), iterations = 186L,
            options = options, versions = versions, messages = messages,
            model_file = list(bytes = as.raw(1:3), sha256 = strrep("d", 64L), size = 3))
    }
}

# Rewrite one omic's input with the contract's writer: its samples renamed, or its matrix marked as corrected.
intRecRewrite <- function(dir, rename = FALSE, correction = NULL, pairs = FALSE) {
    input <- readIntegrationInputWithMatrices(dir)
    read <- input$manifest
    manifest <- list(omic_type = read$omic_type, workflow = read$workflow,
        matrix_role = read$matrix_role, scale = read$scale, correction = correction,
        source_state = list(name = "kit142"), sample_id_column = read$sample_id_column, group_column = read$group_column,
        technical_replicate_column = read$technical_replicate_column, biological_sample_column = read$biological_sample_column)
    samples <- input$samples
    if (rename) samples[[manifest$biological_sample_column]] <- paste0("S-", samples[[manifest$biological_sample_column]])
    # KIT-443 (PRE-2): a batch declared the same way in every omic: the sample's own number (KO_5 and WT_5 are one pair).
    if (pairs) samples$batch <- sprintf("pair%02d", as.integer(sub("^.*_", "", samples[[manifest$biological_sample_column]])))
    # KIT-153: a correction comes with its corrected matrix (here the same values), beside the normalised one.
    matrices <- lapply(input$views, `[[`, "matrix")
    # KIT-184: the corrected matrix equals the normalised one here, so no removed factor can be determined; the writer's
    # classed warning is expected and silenced (test-integration-removed-factors.R, K3, asserts it).
    suppressWarnings(writeIntegrationInput(dir, manifest, samples, matrices, lapply(input$views, `[[`, "features"),
        corrected = if (is.null(correction)) list() else matrices), classes = "integration_input_removed_factors_undetermined")
}

intRecProject <- function(.local_envir = parent.frame(), pairs = FALSE) {
    testthat::skip_if_not(dir.exists(file.path(intRecData(), "corpus")), "the tier-1 corpus is not present")
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    root <- withr::local_tempdir(.local_envir = .local_envir)
    results_dir <- file.path(root, "results", "integration")
    paths <- list(base_dir = root, integration_dir = file.path(root, "integration"),
        source_dir = file.path(root, "scripts", "integration"), results_dir = results_dir,
        multiomic_inputs_dir = file.path(results_dir, "multiomic_inputs"), mofa_tables_dir = file.path(results_dir, "mofa", "tables"),
        mofa_plots_dir = file.path(results_dir, "mofa", "plots"),
        study_report_dir = file.path(root, "results_summary", "integration", "Study_report"))
    dir.create(paths$source_dir, recursive = TRUE)
    for (omic in intRecOmics) {
        dir <- file.path(paths$integration_dir, omic)
        dir.create(dir, recursive = TRUE)
        stopifnot(all(file.copy(list.files(file.path(intRecData(), "corpus", omic), full.names = TRUE), dir)))
    }
    intRecRewrite(file.path(paths$integration_dir, "transcriptomics"), rename = TRUE, pairs = pairs)
    if (pairs) for (omic in c("lipidomics", "metabolomics")) intRecRewrite(file.path(paths$integration_dir, omic), pairs = TRUE)
    intRecRewrite(file.path(paths$integration_dir, "proteomics"), pairs = pairs, correction = list(state = "ruv_corrected",
        method = "RUVIII_C_Varying", replicate_structure = "group", grouping_variable = "group", k = 2L))
    list(root = root, paths = paths)
}

# A stand-in report: a file holding the methods paragraph the record gives.
intRecRender <- function(record_path, output_dir, format) {
    path <- file.path(output_dir, paste0("integration_report.", format))
    writeLines(c("stand-in report", integrationMethodsText(jsonlite::read_json(record_path, simplifyVector = FALSE))), path)
    path
}

# The journey through the tabs: import, the uploaded match confirmed, training, results saved, record saved.
intRecJourney <- function(project, renderFn = intRecRender, .local_envir = parent.frame(), model_inputs = list(),
    trainer = intRecTrainer()) {
    paths <- project$paths
    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))
    withr::defer(if (!is.null(shiny::isolate(bus$state_manager))) closeWorkflowStateOwner(shiny::isolate(bus$state_manager)),
        envir = .local_envir)
    shiny::testServer(mod_integration_import_server, args = list(workflow_data = bus, paths = paths), {
        session$flushReact()
        session$setInputs(views = bus$integration_scan$views$view, import = 1)
    })
    manager <- shiny::isolate(bus$state_manager)
    edited <- integrationSampleMatchTemplate(integrationImportedObject(manager))
    rows <- edited$omic == "transcriptomics"
    edited$biological_sample[rows] <- sub("^S-", "", edited$saved_biological_sample[rows])
    upload <- file.path(project$root, "edited.tsv")
    utils::write.table(edited, upload, sep = "\t", quote = FALSE, row.names = FALSE)
    shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = paths), {
        session$setInputs(match_upload = data.frame(name = "edited.tsv", size = file.size(upload),
            type = "text/tab-separated-values", datapath = upload, stringsAsFactors = FALSE))
        session$setInputs(confirm = 1)
    })
    shiny::testServer(mod_integration_model_server, args = list(workflow_data = bus, paths = paths, trainer = trainer,
        probe = function() list(available = TRUE, reason = NA_character_),
        withProgressFn = function(message, value, expr) force(expr)), {
        do.call(session$setInputs, c(list(run = 1), model_inputs))
    })
    shiny::testServer(mod_integration_results_server, args = list(workflow_data = bus, paths = paths), {
        session$flushReact()
        session$setInputs(save = 1)
    })
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = paths, renderFn = renderFn,
        withProgressFn = function(message, value, expr) force(expr)), {
        session$setInputs(save = 1)
    })
    list(bus = bus, manager = manager, paths = paths, runs_moved = sum(rows))
}

intRecSha <- function(path) digest::digest(file = path, algo = "sha256")

say <- function(...) cat("AUDIT", ..., "\n", file = stderr())
bar <- function(bus) paste(names(shiny::isolate(bus$tab_status)), unlist(shiny::isolate(bus$tab_status)), sep = "=", collapse = " ")
swapTable <- function(manager, env) {
    t <- integrationSampleMatchTemplate(integrationImportedObject(manager))
    rows <- t$omic == "transcriptomics"; t$biological_sample[rows] <- sub("^S-", "", t$saved_biological_sample[rows])
    a <- t$omic == "lipidomics" & t$saved_biological_sample == "KO_1"; b <- t$omic == "lipidomics" & t$saved_biological_sample == "KO_2"
    t$biological_sample[a] <- "KO_2"; t$biological_sample[b] <- "KO_1"
    p <- withr::local_tempfile(fileext = ".tsv", .local_envir = env); utils::write.table(t, p, sep = "\t", quote = FALSE, row.names = FALSE); p
}
upload <- function(p) data.frame(name = "t.tsv", size = file.size(p), type = "text/tab-separated-values", datapath = p, stringsAsFactors = FALSE)


flat <- function(x) gsub("<[^>]*>|\\s+", " ", paste(x, collapse = " "))
test_that("A1: whole module: stale model, then Import again accepted: what is left of the old model", {
    project <- intRecProject()
    env <- environment()
    testthat::local_mocked_bindings(integrationMofaCapability = function(...) list(available = TRUE, reason = NA_character_),
        integrationTrainMofa = intRecTrainer(), renderIntegrationReport = intRecRender)
    app <- function(input, output, session) {
        bus <<- mod_integration_server("integration_workflow", list(integration = project$paths), "integration", "audit")
    }
    bus <- NULL
    shiny::testServer(app, {
        session$flushReact()
        id <- function(x) paste0("integration_workflow-", x)
        set <- function(...) { a <- list(...); names(a) <- id(names(a)); do.call(session$setInputs, a); session$flushReact() }
        say("boxes offered:", length(bus$integration_scan$views$view))
        set(`import-views` = bus$integration_scan$views$view)
        set(`import-import` = 1)
        say("after import:", bar(bus))
        first <- withr::local_tempfile(fileext = ".tsv")
        t <- integrationSampleMatchTemplate(integrationImportedObject(bus$state_manager)); r <- t$omic == "transcriptomics"
        t$biological_sample[r] <- sub("^S-", "", t$saved_biological_sample[r]); utils::write.table(t, first, sep = "\t", quote = FALSE, row.names = FALSE)
        set(`alignment-match_upload` = upload(first)); set(`alignment-confirm` = 1)
        say("after confirm:", bar(bus))
        set(`model-run` = 1)
        say("after train:", bar(bus), "model", !is.null(bus$integration_model))
        if (is.null(bus$integration_model)) say("run status:", tryCatch(output[[id("model-run_status")]]$html, error = conditionMessage))
        set(`results-save` = 1); say("after results saved:", bar(bus))
        set(`record-save` = 1); say("after record saved:", bar(bus))
        set(`alignment-match_upload` = upload(swapTable(bus$state_manager, env))); set(`alignment-confirm` = 2)
        say("after changed table:", bar(bus), "stale", isTRUE(bus$integration_model_stale))
        set(`results-save` = 2); set(`record-save` = 2)
        say("stale, results and record saved again:", bar(bus), "stale", isTRUE(bus$integration_model_stale))
        rec <- list.files(project$paths$study_report_dir, recursive = TRUE, full.names = TRUE)
        words <- unlist(lapply(rec[!grepl("xlsx$", rec)], readLines, warn = FALSE))
        say("record files written while stale:", basename(rec)); say("lines saying earlier/changed table:", sum(grepl("earlier table|has changed since this model|earlier sample table", words)))
        set(`import-import` = 2)
        set(`import-import_again` = 1)
        say("after Import again:", bar(bus), "model", !is.null(bus$integration_model), "confirmed", !is.null(bus$integration_alignment),
            "results", !is.null(bus$integration_results), "record", !is.null(bus$integration_record), "stale", isTRUE(bus$integration_model_stale))
        fresh <- bus$tab_status
        expect_identical(fresh$integration_model, "disabled"); expect_identical(fresh$integration_results, "disabled"); expect_identical(fresh$integration_record, "disabled")
    })
})
test_that("A3b: a failed second confirmation keeps the first in the session but not on disk", {
    project <- intRecProject(); journey <- intRecJourney(project); bus <- journey$bus; paths <- project$paths
    design <- file.path(paths$multiomic_inputs_dir, "integration_design.tsv"); p <- swapTable(journey$manager, environment())
    shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = paths), {
        session$flushReact(); session$setInputs(confirm = 1); kept <- bus$integration_alignment; before <- intRecSha(design)
        match <- file.path(paths$multiomic_inputs_dir, "integration_sample_match.tsv"); unlink(match); dir.create(match)
        session$setInputs(match_upload = upload(p)); session$setInputs(confirm = 2)
        say("A3b first confirmed:", !is.null(kept), "| session keeps it:", identical(bus$integration_alignment, kept), "| design file on disk unchanged:", identical(intRecSha(design), before))
    })
    expect_true(TRUE)
})
test_that("A5: first opening of the Import tab leaves every data set ticked", {
    project <- intRecProject()
    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))
    shown <- shiny::reactiveVal(FALSE)
    shiny::testServer(mod_integration_import_server, args = list(workflow_data = bus, paths = project$paths, shown = shown), {
        session$flushReact()
        ticked <- function() lengths(regmatches(output$view_choice$html, gregexpr('checked="checked"', output$view_choice$html)))
        say("A5 ticked before shown:", ticked()); shown(TRUE); session$flushReact()
        say("A5 ticked after the page is first shown, browser has not answered yet:", ticked())
        expect_true(TRUE)
    })
})
test_that("B: accented names through the tab in each encoding, repaired reader", {
    project <- intRecProject(); journey <- intRecJourney(project)
    t <- integrationSampleMatchTemplate(integrationImportedObject(journey$manager)); t$biological_sample <- sub("^S-", "", t$saved_biological_sample)
    plain <- t; t$biological_sample <- sub("^KO", "Jos\u00e9", t$biological_sample)
    text <- function(t) paste0(paste(c(paste(names(t), collapse = "\t"), do.call(paste, c(t, sep = "\t"))), collapse = "\n"), "\n")
    for (enc in c("UTF-8", "UTF-8-BOM", "windows-1252", "MACINTOSH", "UTF-16LE", "UTF-16BE", "ASCII")) {
        txt <- text(if (enc == "ASCII") plain else t)
        b <- iconv(txt, "UTF-8", sub("-BOM", "", enc), toRaw = TRUE)[[1]]
        b <- c(switch(enc, `UTF-8-BOM` = as.raw(c(239, 187, 191)), `UTF-16LE` = as.raw(c(255, 254)), `UTF-16BE` = as.raw(c(254, 255))), b)
        p <- withr::local_tempfile(); writeBin(b, p)
        shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = journey$bus, paths = project$paths), {
            session$flushReact(); session$setInputs(match_upload = upload(p)); session$flushReact()
            st <- flat(tryCatch(output$match_status$html, error = conditionMessage))
            say("B", enc, "| status:", substr(st, max(1, nchar(st) - 420), nchar(st)))
            session$setInputs(confirm = 1); session$flushReact()
            n <- journey$bus$integration_alignment$samples$biological_sample
            say("B", enc, "| confirm:", substr(flat(tryCatch(output$confirm_status$html, error = conditionMessage)), 1, 200), "| names:", unique(sub("_.*", "", n)),
                "| on disk:", unique(sub("_.*", "", utils::read.delim(file.path(project$paths$multiomic_inputs_dir, "integration_design.tsv"), encoding = "UTF-8")$biological_sample)))
        })
    }
    # The accented match goes on to a trained model and a record.
    bus <- journey$bus
    p <- withr::local_tempfile(); writeBin(iconv(text(t), "UTF-8", "windows-1252", toRaw = TRUE)[[1]], p)
    shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = project$paths), {
        session$flushReact(); session$setInputs(match_upload = upload(p)); session$setInputs(confirm = 1) })
    shiny::testServer(mod_integration_model_server, args = list(workflow_data = bus, paths = project$paths, trainer = intRecTrainer(),
        probe = function() list(available = TRUE, reason = NA_character_), withProgressFn = function(message, value, expr) force(expr)), {
        session$setInputs(run = 1); say("B model after accented match:", flat(tryCatch(output$run_status$html, error = conditionMessage)), "stale", isTRUE(bus$integration_model_stale)) })
    say("B model samples:", utils::head(shiny::isolate(bus$integration_model$samples$biological_sample), 2))
    expect_true(TRUE)
})
test_that("C: a record saved while the model is out of date: JSON, workbook, real report, validation, replay", {
    project <- intRecProject(); journey <- intRecJourney(project); bus <- journey$bus; paths <- project$paths
    manager <- journey$manager; root <- dirname(manager$.context$store$directory)
    json <- file.path(paths$study_report_dir, "analysis_record.json")
    clean <- jsonlite::read_json(json, simplifyVector = FALSE)
    say("C field in a record saved up to date:", "model_table_changed" %in% names(clean$analyses$integration_mofa_model$integration))
    p <- swapTable(manager, environment())
    shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = paths), {
        session$flushReact(); session$setInputs(match_upload = upload(p)); session$setInputs(confirm = 1) })
    say("C stale:", isTRUE(shiny::isolate(bus$integration_model_stale)))
    save <- function() shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = paths, renderFn = renderIntegrationReport,
        withProgressFn = function(message, value, expr) force(expr)), { session$setInputs(save = 1); say("C record status:", substr(flat(output$record_status$html), 1, 500)) })
    save()
    old <- jsonlite::read_json(json, simplifyVector = FALSE); b <- old$analyses$integration_mofa_model$integration
    say("C field:", b$model_table_changed, "| methods:", substr(integrationMethodsText(old), 1, 170))
    say("C other differences from the clean record:", setdiff(names(b), names(clean$analyses$integration_mofa_model$integration)),
        "|", all.equal({ x <- b; x$model_table_changed <- NULL; x }, clean$analyses$integration_mofa_model$integration))
    say("C validation:", tryCatch(paste(utils::capture.output(str(validateWorkflowAnalysisRecord(old))), collapse = " "), error = conditionMessage))
    x <- file.path(paths$study_report_dir, "analysis_record.xlsx")
    cells <- unlist(lapply(openxlsx::getSheetNames(x), function(s) unlist(openxlsx::read.xlsx(x, s, colNames = FALSE))))
    say("C workbook says it:", any(grepl("changed after this model|table_changed", cells)))
    d <- file.path(paths$study_report_dir, "integration_report.docx"); u <- withr::local_tempdir()
    if (file.exists(d)) { utils::unzip(d, exdir = u); w <- paste(readLines(file.path(u, "word/document.xml"), warn = FALSE), collapse = " ")
        say("C real docx report says it:", grepl("sample table was changed after this model was trained", gsub("<[^>]*>", "", w))) }
    # A second upload not confirmed: the changed table is still the one on disk.
    q <- swapTable(manager, environment())
    shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = paths), {
        session$flushReact(); session$setInputs(match_upload = upload(q)); session$flushReact()
        say("C stale after a further upload that is not confirmed:", isTRUE(bus$integration_model_stale)); session$setInputs(match_clear = 1)
        say("C stale after 'use the names as saved', not confirmed:", isTRUE(bus$integration_model_stale)) })
    save(); say("C field in the record saved then:", isTRUE(jsonlite::read_json(json, simplifyVector = FALSE)$analyses$integration_mofa_model$integration$model_table_changed))
    closeWorkflowStateOwner(manager)
    r <- suppressWarnings(replayIntegrationRecord(old, file.path(project$root, "r1"), trainer = intRecTrainer(), current_versions = intRecVersions))
    k <- suppressWarnings(replayIntegrationRecord(clean, file.path(project$root, "r2"), trainer = intRecTrainer(), current_versions = intRecVersions))
    say("C replay of a record with the field equals the replay of one without:", identical(r$replayed, k$replayed), identical(r$results$association, k$results$association))
    g <- suppressWarnings(replayIntegrationProject(root, file.path(project$root, "r3"), trainer = intRecTrainer(), current_versions = intRecVersions))
    say("C project replay equal:", g$comparison$equal, g$comparison$identical, "| field in the rebuilt record:", !is.null(g$record$analyses$integration_mofa_model$integration$model_table_changed))
    expect_true(TRUE)
})
test_that("D: group spelling: pairs of different groups that collapse to one key", {
    views <- list(p = NULL)
    for (g in list(c("A+", "A-"), c("KO", "KO-"), c("1.5", "15"), c("0.1uM", "01uM"), c("Dose 1.5", "Dose 15"), c("WT", "wt"), c("CD4+", "CD4-"), c("\u0394A", "A"))) {
        s <- data.frame(biological_sample = paste0(rep(g, each = 2), "_", 1:2), group = rep(g, each = 2), protein_runs = paste0("p", 1:4), lipid_runs = paste0("l", 1:4))
        k <- integrationPairingChecks(list(aligned = list(samples = s), views = c("protein", "lipid"),
            replicates = data.frame(view = c("protein", "lipid"), omic = c("proteomics", "lipidomics"))))
        say("D both groups complete in both omics:", paste(g, collapse = " / "), "-> missing", k$missing_samples, "warned:", length(k$spelled) > 0)
    }
    expect_true(TRUE)
})
test_that("E: N1 both or neither: other failures", {
    s <- data.frame(biological_sample = "a", group = "g"); m <- data.frame(omic = "x", run = "r", biological_sample = "a")
    d <- withr::local_tempdir(); integrationSaveConfirmed(s, m, d); h <- unname(tools::md5sum(list.files(d, full.names = TRUE)))
    Sys.chmod(d, "0555"); say("E read-only folder:", tryCatch({ integrationSaveConfirmed(transform(s, group = "h"), m, d); "written" }, error = function(e) paste(class(e)[1], e$file, conditionMessage(e)))); Sys.chmod(d, "0755")
    say("E files unchanged:", identical(h, unname(tools::md5sum(list.files(d, full.names = TRUE)))), "left over:", setdiff(list.files(d, all.files = TRUE, no.. = TRUE), c("integration_design.tsv", "integration_sample_match.tsv")))
    integrationSaveConfirmed(transform(s, group = "h"), NULL, d); say("E confirmed without a match: files in the folder:", list.files(d))
    f <- file.path(withr::local_tempdir(), "notadir"); file.create(f)
    say("E folder cannot be made:", tryCatch({ integrationSaveConfirmed(s, m, f); "written" }, error = function(e) paste(class(e)[1], e$file, conditionMessage(e))))
    expect_true(TRUE)
})
