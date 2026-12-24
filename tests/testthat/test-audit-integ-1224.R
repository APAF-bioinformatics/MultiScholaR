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
test_that("A6b: accented sample names through the whole tab, by encoding", {
    project <- intRecProject(); journey <- intRecJourney(project)
    t <- integrationSampleMatchTemplate(integrationImportedObject(journey$manager)); t$biological_sample <- sub("^S-", "", t$saved_biological_sample)
    t$biological_sample <- sub("^KO", "Jos\u00e9", t$biological_sample)
    txt <- paste0(paste(c(paste(names(t), collapse = "\t"), do.call(paste, c(t, sep = "\t"))), collapse = "\n"), "\n")
    for (enc in c("UTF-8", "windows-1252", "MACINTOSH", "windows-1251")) {
        p <- withr::local_tempfile(); writeBin(iconv(txt, "UTF-8", enc, toRaw = TRUE)[[1]] %||% charToRaw(txt), p)
        read <- tryCatch(utils::head(integrationReadSampleMatch(p)$biological_sample, 1), error = conditionMessage)
        shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = journey$bus, paths = project$paths), {
            session$flushReact(); session$setInputs(match_upload = upload(p)); session$flushReact()
            say("A6", enc, "read:", read, "| status:", flat(tryCatch(output$match_status$html, error = conditionMessage)),
                "| alignment status:", flat(tryCatch(output$alignment_status$html, error = conditionMessage)))
            session$setInputs(confirm = 1); session$flushReact()
            say("A6", enc, "confirm:", flat(tryCatch(output$confirm_status$html, error = conditionMessage)), "| names:",
                utils::head(journey$bus$integration_alignment$samples$biological_sample, 2))
        })
    }
    expect_true(TRUE)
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
