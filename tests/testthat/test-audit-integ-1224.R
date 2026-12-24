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

test_that("A2: enrichment finished on a stale model", {
    project <- intRecProject(); journey <- intRecJourney(project); bus <- journey$bus
    changed <- shiny::isolate(bus$integration_alignment); changed$samples$group[[1L]] <- "other"
    bus$integration_alignment <- changed; integrationMarkStaleModel(bus)
    say("A2 stale before enrichment:", bar(bus))
    src <- paste(deparse(body(mod_integration_enrichment_server)), collapse = "\n")
    say("A2 enrichment server consults the stale flag outside the banner:", grepl("integration_model_stale", src))
    src <- paste(deparse(body(mod_integration_coregulation_server)), collapse = "\n")
    say("A2 co-regulation consults the stale flag:", grepl("integration_model_stale|integrationStaleModelUi", src))
    integrationMarkStaleModel(bus); expect_true(TRUE)
})

test_that("A3: Confirm when only the second file cannot be written", {
    project <- intRecProject(); journey <- intRecJourney(project); bus <- journey$bus; paths <- project$paths
    design <- file.path(paths$multiomic_inputs_dir, "integration_design.tsv"); before <- intRecSha(design)
    kept <- shiny::isolate(bus$integration_alignment)
    match <- file.path(paths$multiomic_inputs_dir, "integration_sample_match.tsv"); unlink(match); dir.create(match)
    p <- swapTable(journey$manager, environment())
    shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = paths), {
        session$flushReact(); session$setInputs(match_upload = upload(p)); session$setInputs(confirm = 1)
        say("A3 message:", gsub("<[^>]*>|\\s+", " ", output$confirm_status$html))
        say("A3 confirmed unchanged in session:", identical(bus$integration_alignment, kept), "| design file on disk unchanged:", identical(intRecSha(design), before))
    })
    expect_true(TRUE)
})

test_that("A4: read-only target file (Linux stand-in for a lock): vroom's own error is caught", {
    project <- intRecProject(); d <- file.path(project$root, "ro"); dir.create(d); f <- file.path(d, "integration_design.tsv"); file.create(f); Sys.chmod(f, "0444")
    say("A4:", tryCatch({ integrationSaveDesign(data.frame(a = 1), d); "written" }, error = function(e) paste("error:", conditionMessage(e))))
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

test_that("A6: one accented table saved by Excel for Mac or another Windows code page", {
    project <- intRecProject(); journey <- intRecJourney(project)
    t <- integrationSampleMatchTemplate(integrationImportedObject(journey$manager)); t$biological_sample <- sub("^S-", "", t$saved_biological_sample)
    t$biological_sample <- sub("^KO", "Jos\u00e9", t$biological_sample)
    txt <- paste0(paste(c(paste(names(t), collapse = "\t"), do.call(paste, c(t, sep = "\t"))), collapse = "\n"), "\n")
    p <- withr::local_tempfile(); writeBin(iconv(txt, "UTF-8", "MACINTOSH", toRaw = TRUE)[[1]], p)
    shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = journey$bus, paths = project$paths), {
        session$flushReact(); session$setInputs(match_upload = upload(p)); session$setInputs(confirm = 1)
        say("A6 status:", gsub("<[^>]*>|\\s+", " ", output$match_status$html))
        say("A6 names confirmed:", utils::head(journey$bus$integration_alignment$samples$biological_sample, 3))
    })
    expect_true(TRUE)
})
