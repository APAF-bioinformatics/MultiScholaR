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

test_that("KIT-142: the record holds every input, the confirmed match, each setting's status, the model and the saved results", {
    project <- intRecProject()
    journey <- intRecJourney(project)
    manager <- journey$manager
    bus <- journey$bus
    expect_false(is.null(shiny::isolate(bus$integration_results)))
    record <- buildWorkflowAnalysisRecord(manager)
    expect_true(validateWorkflowAnalysisRecord(record)$valid)
    analysis <- record$analyses$integration_mofa_model
    block <- analysis$integration
    expect_identical(block$schema, "multischolar.integration_record.v1")
    expect_true(block$complete)
    # Every input: omic, data sets, manifest checksum (the file's), matrix role, correction.
    inputs <- block$inputs
    expect_identical(vapply(inputs, `[[`, "", "omic"), intRecOmics)
    for (input in inputs) {
        manifest <- file.path(journey$paths$integration_dir, input$omic, "integration_input.json")
        expect_identical(input$manifest_sha256, intRecSha(manifest), info = input$omic)
        expect_identical(input$views_in_model, input$views, info = input$omic)
    }
    proteomics <- inputs[[3L]]
    # KIT-153: the proteomics input holds a corrected matrix; the model took the uncorrected one (the default).
    expect_identical(proteomics$matrix_role, "normalised")
    expect_identical(proteomics$matrix_used, "uncorrected")
    expect_true(proteomics$corrected_available)
    expect_identical(proteomics$correction$method, "RUVIII_C_Varying")
    expect_false(proteomics$group_corrected)
    expect_false(inputs[[4L]]$group_corrected)
    expect_false(inputs[[4L]]$corrected_available)
    expect_identical(inputs[[4L]]$matrix_role, "normalised")
    # The confirmed match: the uploaded table, the saved sample table and its checksum.
    matching <- block$matching
    expect_identical(matching$rule, "user_table")
    expect_identical(matching$runs_changed, journey$runs_moved)
    export <- manager$.context$snapshot$exports$integration_mofa_model
    expect_identical(matching$table, export$parameters$sample_match_table)
    expect_identical(matching$sample_match_sha256, export$parameters$sample_match)
    confirmed <- shiny::isolate(bus$integration_alignment)
    expect_identical(matching$confirmation$design_sha256, intRecSha(confirmed$file))
    expect_identical(matching$confirmation$sample_match_sha256, intRecSha(confirmed$sample_match_file))
    expect_identical(nrow(matching$samples), 20L)
    # Each setting's status; the uploaded match is the user's (its provenance was "unknown").
    status <- stats::setNames(vapply(analysis$parameters, `[[`, "", "status"), vapply(analysis$parameters, `[[`, "", "name"))
    provenance <- stats::setNames(vapply(analysis$parameters, `[[`, "", "provenance"), names(status))
    expect_identical(unname(provenance[c("sample_match", "sample_match_table")]), c("user_set", "user_set"))
    expect_false("unknown" %in% provenance)
    expect_identical(unname(status[c("input_manifests", "views")]), c("input", "input"))
    expect_identical(status[["precision"]], "decided")
    expect_identical(status[["input_matrix"]], "decided")
    # KIT-240 (VAL-221 (4)): the defaults that were provisional are decided.
    expect_identical(unname(status[c("num_factors", "seed", "technical_replicates")]), rep("decided", 3L))
    # KIT-151: decided by the user (INT-12, INT-15, INT-24).
    expect_identical(unname(status[c("feature_selection", "convergence_mode", "scaling", "scale_views")]), rep("decided", 4L))
    # The model: versions, checksum, training.
    model <- block$model
    expect_identical(model$versions, intRecVersions)
    expect_identical(model$model_file_sha256, strrep("d", 64L))
    expect_identical(model$entity_id, export$reference$entity_id)
    expect_true(model$converged)
    expect_identical(model$stopped_by, "convergence_rule")
    expect_identical(c(model$factors_kept, model$factors_requested), c(5L, 5L))
    expect_identical(model$precision, "double")
    # The saved results: their settings with a status, every file with the file's checksum.
    results <- block$results
    expect_identical(results$label, "integration-results")
    expect_identical(vapply(results$parameters, `[[`, "", "name"), names(integrationResultsParameterSpec()))
    expect_identical(unique(vapply(results$parameters, `[[`, "", "status")), "decided")
    saved <- shiny::isolate(bus$integration_results)
    expect_identical(results$tables$file, saved$tables)
    expect_identical(results$tables$sha256, unname(vapply(file.path(saved$tables_dir, saved$tables), intRecSha, "")))
    expect_identical(results$figures$sha256, unname(vapply(file.path(saved$plots_dir, saved$figures), intRecSha, "")))
    expect_true(all(results$association$status == "tested"))
    # MOFA2's warning in words; KIT-153: no claim limit on the uncorrected matrices, and their caution.
    expect_true("overall_level" %in% vapply(block$advisories, `[[`, "", "kind"))
    expect_false(block$claim_limit$applies)
    expect_length(block$claim_limit$group_corrected, 0L)
    expect_true(block$claim_limit$uncorrected)
    expect_true(integrationGuiTexts()[["claim_uncorrected"]] %in% block$claim_limit$text)
    # The omics' record fields are unchanged: the analysis keeps its registry fields.
    expect_identical(analysis$operation, "integration_mofa_model")
    expect_identical(analysis$outcomes$model_sha256, strrep("d", 64L))
})

test_that("KIT-443 (PRE-2): with a batch declared in every omic, the pairing table reaches the saved TSV and the record", {
    # The corpus has 10 samples a group, so 10 pairs (10! arrangements are over the 100,000 the test enumerates, and a sample
    # missing from an omic breaks the one-per-medium layout): every factor is refused with its reason. The computed rows are in test-kit443-pairing-association.R; this test follows the table's way
    # from the results to the file and the record (K443P2-03).
    project <- intRecProject(pairs = TRUE)
    journey <- intRecJourney(project)
    saved <- shiny::isolate(journey$bus$integration_results)
    expect_true("factor_batch_pairing_association.tsv" %in% saved$tables)
    written <- utils::read.delim(file.path(saved$tables_dir, "factor_batch_pairing_association.tsv"), stringsAsFactors = FALSE)
    expect_identical(written$factor, utils::read.delim(file.path(saved$tables_dir, "factor_group_association.tsv"), stringsAsFactors = FALSE)$factor)
    expect_true(all(written$status == "cannot_test"))
    expect_match(written$reason[[1L]], "Pairing was not tested", fixed = TRUE)
    expect_true(all(c("samples_lacking", "share_lacking_percent", "within_share_percent") %in% names(written)))
    record <- buildWorkflowAnalysisRecord(journey$manager)
    results <- record$analyses$integration_mofa_model$integration$results
    expect_identical(results$pairing_association$factor, written$factor)
    expect_true(all(results$pairing_association$status == "cannot_test"))
    expect_true(all(results$association$status == "tested"))
    # The listed file carries the checksum of the file written.
    expect_identical(results$tables$sha256[match("factor_batch_pairing_association.tsv", results$tables$file)],
        intRecSha(file.path(saved$tables_dir, "factor_batch_pairing_association.tsv")))
})

test_that("KIT-142: the methods paragraph and the study parameters read the record's values, as built and from JSON", {
    project <- intRecProject()
    journey <- intRecJourney(project)
    manager <- journey$manager
    record <- buildWorkflowAnalysisRecord(manager)
    json <- file.path(project$root, "record.json")
    writeWorkflowAnalysisRecord(manager, json)
    read <- jsonlite::read_json(json, simplifyVector = FALSE)
    t <- integrationRecordTexts()
    methods <- integrationMethodsText(record)
    expect_identical(integrationMethodsText(read), methods)
    expect_identical(integrationStudyParameterLines(read), integrationStudyParameterLines(record))
    match_sha <- record$analyses$integration_mofa_model$integration$matching$sample_match_sha256
    for (fragment in c(
        "6 data sets from 4 omics were combined",
        "proteomics (proteomics; normalised, before correction for unwanted variation; the omic's corrected values (applied: the approach of earlier versions (RUV-III-C; replicate sets: ",
        "transcriptomics (transcriptomics; normalised, not corrected for unwanted variation)",
        "MOFA2 9.8.7 (mofapy2 6.5.4, Python 3.12.16, R 4.6.1), in double precision",
        sprintf(t[["methods_matching_user"]], journey$runs_moved, match_sha),
        t[["methods_replicates_average"]], t[["methods_missing_keep_missing"]],
        # KIT-151 (INT-12): the default selection, its observed share and its rule.
        sprintf(t[["methods_sparse_selected"]], 10L, 20L, "0.5"),
        paste0(sprintf(t[["methods_selection_variance_above_trend"]], 1000L, 1000L), ", ", t[["methods_scaling_feature_zscore"]]),
        # KIT-151 (INT-15): slow, a limit of 10,000 rounds, and how training stopped.
        "asked for 5 factors (convergence mode slow, at most 10000 training rounds, seed 20261119",
        "Training settled after 186 rounds, stopped by its convergence rule, and kept 5 factors; 20 biological samples",
        # KIT-151 (INT-14): five models, one per seed; the stand-in trains the same factors from every seed.
        sprintf(t[["methods_seeds"]], 5L, 20261119L, 20261123L, 20261119L,
            paste(sprintf("Factor%d 1.000", 1:5), collapse = ", ")),
        sprintf(t[["methods_association_permutation"]], "Benjamini-Hochberg"),
        # KIT-349 (A2): the RNA minimum-expression rule is on by default and so is in the methods.
        "transcriptomics genes were kept only when their log2 counts per million reached 2 in at least ",
        t[["methods_claim_none"]], t[["methods_claim_uncorrected"]])) {
        expect_true(grepl(fragment, methods, fixed = TRUE), info = fragment)
    }
    # KIT-240 (VAL-221 (4)): no default awaits the owner's decision, so no setting is listed as one.
    expect_false(grepl(sub("%s.*$", "", t[["methods_provisional"]]), methods, fixed = TRUE))
    # Nothing hard-coded: the versions are the record's, and precision is decided, so not listed as provisional.
    expect_false(grepl("1.22.0", methods, fixed = TRUE))
    expect_false(grepl("Numeric precision (", methods, fixed = TRUE))
    expect_false(grepl(t[["methods_user_set"]] |> sub(pattern = "%s.", replacement = "", fixed = TRUE), methods, fixed = TRUE))
    lines <- integrationStudyParameterLines(record)
    expect_identical(lines[[1L]], t[["report_title"]])
    expect_true(all(unname(t[c("section_inputs", "section_matching", "section_settings", "section_model", "section_notes",
        "section_methods")]) %in% lines))
    expect_identical(lines[[length(lines) - 1L]], methods)
    # Other settings give other words: a model with 3 factors and seed 7 (its results not saved yet).
    confirmed <- shiny::isolate(journey$bus$integration_alignment)
    # KIT-151 (INT-17): a model trained with the maths library pinned says so.
    pin <- list(applied = TRUE, variables = as.list(INTEGRATION_MATHS_PIN), reason = NA_character_)
    runIntegrationModel(manager, utils::modifyList(confirmed$parameters, list(num_factors = 3L, seed = 7L)), trainer = intRecTrainer(
        versions = utils::modifyList(intRecVersions, list(MOFA2 = "1.0.0", maths_pin = pin))))
    other <- integrationMethodsText(buildWorkflowAnalysisRecord(manager))
    expect_true(grepl(sprintf(t[["methods_pin_applied"]],
        "OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1, MKL_NUM_THREADS=1, OPENBLAS_CORETYPE=Haswell"), other, fixed = TRUE))
    expect_false(grepl(sprintf(t[["methods_pin_applied"]], ""), methods, fixed = TRUE))
    expect_true(grepl("asked for 3 factors", other, fixed = TRUE))
    expect_true(grepl("seed 7;", other, fixed = TRUE))
    expect_true(grepl("MOFA2 1.0.0 (", other, fixed = TRUE))
    expect_true(grepl(sprintf(t[["methods_user_set"]], "Number of factors (3); Random seed (7)"), other, fixed = TRUE))
    expect_false(grepl(sprintf(t[["methods_association"]], "Benjamini-Hochberg"), other, fixed = TRUE))
})

test_that("KIT-142: the record, workbook, study parameters and report are saved through a short folder and checked", {
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    saved <- shiny::isolate(bus$integration_record)
    expect_identical(shiny::isolate(bus$tab_status$integration_record), "complete")
    expect_identical(basename(saved$files), c("analysis_record.json", "analysis_record.xlsx", "study_parameters.txt",
        "integration_report.docx", "model.hdf5", "sample_match.tsv"))
    expect_identical(normalizePath(dirname(saved$files[[1L]]), winslash = "/"),
        normalizePath(journey$paths$study_report_dir, winslash = "/"))
    expect_true(all(file.size(saved$files) > 0))
    read <- jsonlite::read_json(saved$files[[1L]], simplifyVector = FALSE)
    # KIT-148: the model file (the stand-in trainer's three bytes) with the record's checksum, and the uploaded match.
    expect_identical(readBin(saved$files[[5L]], "raw", 16L), as.raw(1:3))
    export <- journey$manager$.context$snapshot$exports$integration_mofa_model
    match <- utils::read.delim(saved$files[[6L]], colClasses = "character", stringsAsFactors = FALSE)
    # KIT-348 (E2): the file holds every run in the model with its biological sample (not the upload alone), so that a
    # shift of runs between omics is visible; it is the table the report shows.
    expect_identical(names(match), c("omic", "run", "biological_sample"))
    expect_gte(nrow(match), journey$runs_moved)
    # The runs the user moved appear with the biological sample the upload gave them.
    uploaded <- as.data.frame(export$parameters$sample_match_table, stringsAsFactors = FALSE)
    expect_identical(nrow(uploaded), journey$runs_moved)
    expect_true(all(do.call(paste, uploaded[c("omic", "run", "biological_sample")]) %in%
        do.call(paste, match[c("omic", "run", "biological_sample")])))
    expect_identical(as.list(match), as.list(integrationRecordRunMatch(read))[c("omic", "run", "biological_sample")])
    expect_false(anyDuplicated(match) > 0L)
    expect_identical(saved$methods, integrationMethodsText(read))
    expect_identical(readLines(saved$files[[3L]]), integrationStudyParameterLines(read))
    expect_identical(readLines(saved$files[[4L]])[[2L]], saved$methods)
    expect_true(all(INTEGRATION_RECORD_SHEETS %in% openxlsx::getSheetNames(saved$files[[2L]])))
    settings <- openxlsx::read.xlsx(saved$files[[2L]], sheet = "integration_settings", check.names = FALSE)
    # KIT-240 (VAL-221 (4)): no default awaits the owner's decision.
    expect_true(all(c("decided", "set by the user", "from the data") %in% settings[[integrationRecordTexts()[["col_status"]]]]))
    expect_false("provisional default" %in% settings[[integrationRecordTexts()[["col_status"]]]])
    # A report the renderer did not write stops the save by name; nothing is lost silently.
    nothing <- function(record_path, output_dir, format) invisible(NULL)
    directory <- file.path(project$root, "again")
    expect_error(integrationWriteRecordBundle(journey$manager, directory, renderFn = nothing), class = "workflow_figure_unwritten")
    # Without a trained model there is nothing to record.
    empty <- newIntegrationStateOwner(file.path(project$root, "empty"))
    withr::defer(closeWorkflowStateOwner(empty))
    importIntegrationInputs(empty, file.path(journey$paths$integration_dir, intRecOmics))
    expect_error(integrationWriteRecordBundle(empty, directory, renderFn = intRecRender), class = "integration_record_no_model")
    # The omics' record tables carry no integration sheet.
    expect_length(integrationRecordTables(list(omic_type = "proteomics", analyses = list())), 0L)
})

test_that("KIT-142: the report renders from the record with the package's template", {
    testthat::skip_if_not(rmarkdown::pandoc_available(), "pandoc is not available")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bundle <- integrationWriteRecordBundle(journey$manager, file.path(project$root, "html"), format = "html")
    # pandoc wraps long lines in the HTML it writes, so a sentence can span lines: compare with whitespace collapsed.
    page <- gsub("\\s+", " ", paste(readLines(bundle$files[[4L]], warn = FALSE), collapse = " "))
    expect_match(page, integrationRecordTexts()[["report_title"]], fixed = TRUE)
    expect_match(page, "MOFA2 9.8.7", fixed = TRUE)
    expect_match(page, "Training settled after 186 rounds", fixed = TRUE)
})

test_that("KIT-142: reopened and replayed from its record, the same model; refusals and warnings in plain words", {
    project <- intRecProject()
    journey <- intRecJourney(project)
    manager <- journey$manager
    root <- dirname(manager$.context$store$directory)
    # KIT-148: the recorded model as held outside its store (the weights read from it before it is closed).
    recorded <- integrationModelComparable(manager, withWorkflowStateScope(manager, function()
        hydrateSavedWorkflowEntity(manager$.context$store, manager$.context$snapshot$exports$integration_mofa_model$reference)$value))
    closeWorkflowStateOwner(manager)
    t <- integrationRecordTexts()
    scratch <- file.path(project$root, "replay")
    replay <- suppressWarnings(replayIntegrationProject(root, scratch, trainer = intRecTrainer(), current_versions = intRecVersions))
    expect_true(replay$comparison$equal)
    expect_true(replay$comparison$identical)
    expect_identical(replay$comparison$largest_relative, 0)
    expect_identical(replay$replayed$factors, recorded$factors)
    expect_identical(replay$parameters$sample_match, replay$record$analyses$integration_mofa_model$integration$matching$sample_match_sha256)
    expect_true(all(replay$versions$same))
    recorded_results <- replay$record$analyses$integration_mofa_model$integration$results
    expect_identical(replay$results$association$r2_percent, recorded_results$association$r2_percent)
    expect_identical(replay$results$parameters, integrationResolveResultsParameters(list(), replay$results$factors))
    # From the record read back from JSON, the same.
    json <- file.path(project$root, "record.json")
    jsonlite::write_json(replay$record, json, auto_unbox = TRUE, digits = I(17), null = "null", na = "null")
    from_json <- suppressWarnings(replayIntegrationRecord(jsonlite::read_json(json, simplifyVector = FALSE), scratch,
        recorded = recorded, trainer = intRecTrainer(), current_versions = intRecVersions))
    expect_identical(from_json$comparison$largest_relative, 0)
    # KIT-349 (F2, VAL-864): a record without `support_check` (saved before the check) replays not assessed, with a note.
    counting <- function() {
        env <- new.env()
        env$calls <- 0L
        env$trainer <- function(views, options) {
            env$calls <- env$calls + 1L
            intRecTrainer()(views, options)
        }
        env
    }
    with_check <- counting()
    current <- suppressWarnings(replayIntegrationRecord(replay$record, scratch, trainer = with_check$trainer, current_versions = intRecVersions))
    expect_identical(current$parameters$support_check, TRUE)
    expect_false(t[["replay_support_check_not_recorded"]] %in% current$notes)
    old <- replay$record
    old$analyses$integration_mofa_model$parameters <- Filter(\(parameter) !identical(parameter$name, "support_check"),
        old$analyses$integration_mofa_model$parameters)
    without_check <- counting()
    legacy <- suppressWarnings(replayIntegrationRecord(old, scratch, trainer = without_check$trainer, current_versions = intRecVersions))
    expect_identical(legacy$parameters$support_check, FALSE)
    expect_true(t[["replay_support_check_not_recorded"]] %in% legacy$notes)
    expect_lt(without_check$calls, with_check$calls)
    # Other software versions: a warning in words, the comparison kept.
    expect_warning(other <- replayIntegrationRecord(replay$record, scratch, recorded = recorded, trainer = intRecTrainer(),
        current_versions = utils::modifyList(intRecVersions, list(MOFA2 = "1.0.0"))), class = "integration_replay_versions_differ")
    expect_identical(other$versions$same, c(FALSE, TRUE, TRUE, TRUE))
    expect_true(other$comparison$equal)
    # MOFA2 absent: refused before anything is trained.
    absent <- tryCatch(replayIntegrationRecord(replay$record, scratch, probe = function() list(available = FALSE, reason = "none")),
        error = function(error) error)
    expect_s3_class(absent, "integration_mofa_unavailable")
    expect_identical(conditionMessage(absent), t[["replay_mofa_unavailable"]])
    # An input not where it was: refused, and accepted at its new place.
    moved <- file.path(project$root, "moved", "proteomics")
    dir.create(moved, recursive = TRUE)
    file.copy(list.files(file.path(journey$paths$integration_dir, "proteomics"), full.names = TRUE), moved)
    unlink(file.path(journey$paths$integration_dir, "proteomics"), recursive = TRUE)
    missing <- tryCatch(replayIntegrationRecord(replay$record, scratch, trainer = intRecTrainer()), error = function(error) error)
    expect_s3_class(missing, "integration_replay_input_missing")
    expect_match(conditionMessage(missing), "The saved data of proteomics is no longer at", fixed = TRUE)
    found <- suppressWarnings(replayIntegrationRecord(replay$record, scratch, recorded = recorded, trainer = intRecTrainer(),
        manifests = c(proteomics = file.path(moved, "integration_input.json"))))
    expect_identical(found$comparison$largest_relative, 0)
    # An input changed since the record (its samples renamed once more): refused.
    intRecRewrite(file.path(journey$paths$integration_dir, "transcriptomics"), rename = TRUE)
    changed <- tryCatch(replayIntegrationRecord(replay$record, scratch, trainer = intRecTrainer(),
        manifests = c(proteomics = file.path(moved, "integration_input.json"))), error = function(error) error)
    expect_s3_class(changed, "integration_replay_input_changed")
    expect_identical(conditionMessage(changed), sprintf(t[["replay_input_changed"]], "transcriptomics"))
    expect_identical(integrationRefusalText(changed)$sentence, conditionMessage(changed))
    # A record without an integration model.
    expect_error(replayIntegrationRecord(list(analyses = list()), scratch), class = "integration_replay_no_model")
})

test_that("KIT-413 (R2-02): the record holds the model's own batch-share limit and largest left-out share; an older model gives null", {
    project <- intRecProject()
    journey <- intRecJourney(project)
    manager <- journey$manager
    model <- withWorkflowStateScope(manager, function()
        hydrateSavedWorkflowEntity(manager$.context$store, manager$.context$snapshot$exports$integration_mofa_model$reference)$value)
    record <- buildWorkflowAnalysisRecord(manager)
    support <- record$analyses$integration_mofa_model$integration$model$support
    expect_identical(integrationRecordScalar(support$max_batch_share), model$support$rule$max_batch_share)
    expect_identical(integrationRecordScalar(support$left_out_max), model$support$left_out_max)
    expect_gt(model$support$left_out_max, 0)
    # A record of a model trained before the two values were stored: they are absent (as the replay test deletes support_check),
    # and the tables and the Methods text read exactly as before.
    old <- record
    for (key in c("max_batch_share", "left_out_max")) old$analyses$integration_mofa_model$integration$model$support[[key]] <- NULL
    expect_null(old$analyses$integration_mofa_model$integration$model$support$left_out_max)
    expect_identical(integrationRecordTables(old), integrationRecordTables(record))
    expect_identical(integrationMethodsText(old), integrationMethodsText(record))
    closeWorkflowStateOwner(manager)
})

test_that("KIT-349 (F3, VAL-864): trained with the support check off, the record, the Methods and a replay all say not assessed", {
    project <- intRecProject()
    journey <- intRecJourney(project, model_inputs = list(param_support_check = FALSE))
    manager <- journey$manager
    root <- dirname(manager$.context$store$directory)
    record <- buildWorkflowAnalysisRecord(manager)
    support <- record$analyses$integration_mofa_model$integration$model$support
    expect_identical(as.logical(integrationRecordScalar(support$enabled)), FALSE)
    expect_identical(integrationRecordParameter(record$analyses$integration_mofa_model$parameters, "support_check"), FALSE)
    t <- integrationRecordTexts()
    expect_true(grepl("not assessed (turned off by the user)", integrationMethodsText(record), fixed = TRUE))
    closeWorkflowStateOwner(manager)
    replay <- suppressWarnings(replayIntegrationProject(root, file.path(project$root, "replay"), trainer = intRecTrainer(),
        current_versions = intRecVersions))
    expect_identical(replay$parameters$support_check, FALSE)
    expect_false(t[["replay_support_check_not_recorded"]] %in% replay$notes)
    expect_identical(as.logical(integrationRecordScalar(
        replay$record$analyses$integration_mofa_model$integration$model$support$enabled)), FALSE)
})

test_that("KIT-142: the comparison tells a different model apart", {
    # KIT-148: models as the comparison holds them (`integrationModelComparable`: the weights as one table).
    a <- list(factors = data.frame(biological_sample = "x", Factor1 = 1, Factor2 = 2, stringsAsFactors = FALSE),
        weights = data.frame(view = "v", feature_id = "f", Factor1 = 0.5, Factor2 = -0.5, stringsAsFactors = FALSE),
        variance_explained = data.frame(factor = c("Factor1", "Factor2"), view = "v", r2_percent = 1, stringsAsFactors = FALSE),
        variance_total = data.frame(view = "v", r2_percent = 2, stringsAsFactors = FALSE),
        samples = data.frame(biological_sample = "x", stringsAsFactors = FALSE), view_summary = data.frame(view = "v"))
    b <- a
    b$factors$Factor1 <- 1 + 1e-9
    near <- integrationCompareModels(a, b)
    expect_true(near$equal)
    expect_false(near$identical)
    expect_equal(near$largest_relative, 1e-9 / 2, tolerance = 1e-6)
    b$factors$Factor1 <- 1.5
    expect_false(integrationCompareModels(a, b)$equal)
    b <- a
    b$factors$biological_sample <- "y"
    expect_identical(integrationCompareModels(a, b)$largest_relative, Inf)
})

# KIT-239 (INT-28): the report's "Limitations" section, after the Methods draft, read from the record. Every sentence is
# read from the wording tables at test time (a computed one built with sprintf() from its entry and the record's counts);
# on a tree without the entries or the helpers these tests fail at their first assertion.
test_that("KIT-239 (L4): the report has a Limitations section after the Methods draft, with the record's numbers", {
    testthat::skip_if_not(rmarkdown::pandoc_available(), "pandoc is not available")
    withr::local_options(MultiScholaR.integration_gui = TRUE)
    rt <- integrationRecordTexts()
    gt <- integrationGuiTexts()
    keys <- c("limits_lead", "limits_samples", "limits_fixed_samples", "limits_fixed_missing", "limits_fixed_averaged",
        "limits_fixed_model", "limits_fixed_check", "limits_services_none")
    expect_true("section_limitations" %in% names(rt))
    expect_true(all(keys %in% names(gt)), info = paste("absent:", paste(setdiff(keys, names(gt)), collapse = ", ")))
    project <- intRecProject()
    journey <- intRecJourney(project)
    bundle <- integrationWriteRecordBundle(journey$manager, file.path(project$root, "html"), format = "html")
    # pandoc wraps long lines and makes apostrophes typographic: compare with whitespace collapsed and both decoded.
    norm <- function(x) gsub("\\s+", " ", gsub("&#39;|&#x27;|&rsquo;|&#8217;|\u2019", "'", paste(x, collapse = " ")))
    page <- norm(readLines(bundle$files[[4L]], warn = FALSE, encoding = "UTF-8"))
    escape <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)
    heading_at <- function(text) regexpr(sprintf("<h1[^>]*>\\s*%s\\s*</h1>", escape(text)), page, perl = TRUE)
    heading <- if ("section_limitations" %in% names(rt)) rt[["section_limitations"]] else "Limitations"
    at <- heading_at(heading)
    methods_at <- heading_at(rt[["section_methods"]])
    inputs_at <- heading_at(rt[["section_inputs"]])
    expect_gt(at, 0L)
    expect_gt(at, methods_at)
    expect_lt(at, inputs_at)
    if (at > 0L && inputs_at > at && all(keys %in% names(gt))) {
        section <- substr(page, at, inputs_at)
        for (key in c("limits_lead", "limits_fixed_samples", "limits_fixed_missing", "limits_fixed_averaged",
            "limits_fixed_model", "limits_fixed_check", "limits_services_none")) {
            expect_true(grepl(norm(gt[[key]]), section, fixed = TRUE), info = key)
        }
        # The tab-only sentence on the services is not the report's.
        expect_false(grepl(norm(gt[["limits_fixed_services"]]), section, fixed = TRUE))
        # The record's counts.
        record <- jsonlite::read_json(bundle$files[[1L]], simplifyVector = FALSE)
        matching <- record$analyses$integration_mofa_model$integration$matching
        samples <- nrow(integrationRecordFrame(matching$samples))
        expect_true(grepl(norm(sprintf(gt[["limits_samples"]], samples, as.integer(matching$shared_samples))), section,
            fixed = TRUE))
        # AUDIT-KIT-239-impl I05: the missing-samples and runs-averaged counts, computed here from the record's tables.
        frame <- integrationRecordFrame(matching$samples)
        views <- as.character(integrationRecordFrame(matching$view_summary)$view)
        missing <- sum(as.integer(frame$views_present) < length(views))
        expect_gt(missing, 0L)
        expect_true(grepl(norm(sprintf(gt[["limits_missing_samples"]], missing, samples)), section, fixed = TRUE))
        for (view in views) {
            runs <- as.character(frame[[paste0(view, "_runs")]])
            runs[is.na(runs)] <- ""
            runs <- lengths(strsplit(runs, ";", fixed = TRUE))
            if (any(runs > 1L)) {
                expect_true(grepl(norm(sprintf(gt[["limits_averaged_item"]], view, sum(runs > 1L), sum(runs > 0L),
                    max(runs))), section, fixed = TRUE), info = view)
            }
        }
        message(sprintf("KIT-239 L4: Limitations at %d, after Methods (draft) at %d, before %s at %d; %d samples, %d shared",
            at, methods_at, rt[["section_inputs"]], inputs_at, samples, as.integer(matching$shared_samples)))
    }
})

test_that("KIT-239 (L5): the report's limitations read the record: its samples, the enrichment releases, or none", {
    reader <- get0("integrationRecordLimitationFacts", envir = asNamespace("MultiScholaR"), inherits = FALSE)
    expect_true(is.function(reader))
    if (is.function(reader)) {
        project <- intRecProject()
        journey <- intRecJourney(project)
        json <- file.path(project$root, "record.json")
        writeWorkflowAnalysisRecord(journey$manager, json)
        read <- jsonlite::read_json(json, simplifyVector = FALSE)
        matching <- read$analyses$integration_mofa_model$integration$matching
        # (i) The record's samples; no enrichment was run, so no service.
        facts <- reader(read)
        expect_identical(facts$samples, nrow(integrationRecordFrame(matching$samples)))
        expect_identical(facts$shared, as.integer(matching$shared_samples))
        expect_identical(facts$services, character())
        # AUDIT-KIT-239-impl I05: the missing-samples and runs-averaged counts, computed here from the record's tables.
        frame <- integrationRecordFrame(matching$samples)
        views <- as.character(integrationRecordFrame(matching$view_summary)$view)
        expect_identical(facts$missing, sum(as.integer(frame$views_present) < length(views)))
        repeated <- vapply(views, function(view) {
            runs <- as.character(frame[[paste0(view, "_runs")]])
            runs[is.na(runs)] <- ""
            sum(lengths(strsplit(runs, ";", fixed = TRUE)) > 1L)
        }, integer(1), USE.NAMES = FALSE)
        expect_identical(facts$averaged$view, views)
        expect_identical(facts$averaged$repeated, repeated)
        # (ii) One complete KEGG enrichment: its recorded release, in the record's own form.
        planted <- read
        planted$analyses$integration_mofa_model$integration$enrichment <- list(list(complete = TRUE, factor = "Factor1",
            view = "metabolomics", database = "kegg", service = list(release = "KEGG Release 115.0"),
            settings = list(correlation_method = "spearman", min_samples = 3L),
            direction = list(feature_id = "M1", view = "metabolomics", sign = 1L),
            ranking_counts = list(features = 10L, ranked = 10L), mapping_counts = list(mapped = 5L), tests = 3L,
            family = "Factor1, metabolomics", stored_sha256 = strrep("e", 64L)))
        expect_identical(reader(planted)$services, "KEGG Release 115.0")
        # AUDIT-KIT-239-impl I06: an enrichment recorded but not readable (complete = FALSE) is not "none run": the
        # services are not known, so the report prints the sentence true for every run.
        unreadable <- planted
        unreadable$analyses$integration_mofa_model$integration$enrichment[[1L]]$complete <- FALSE
        expect_null(reader(unreadable)$services)
        expect_true("services" %in% names(reader(unreadable)))
        # (iii) An incomplete block: no facts, and the report's text for that case says the numbers could not be read,
        # never "None recorded.".
        incomplete <- read
        incomplete$analyses$integration_mofa_model$integration$complete <- FALSE
        expect_null(reader(incomplete))
        none <- integrationLimitationsText(NULL)
        expect_true(integrationGuiTexts()[["limits_not_computed"]] %in% none)
        expect_false(integrationRecordTexts()[["none_recorded"]] %in% none)
    }
})

test_that("KIT-246: the Methods paragraph's scaling sentence states the simulations' numbers", {
    # INT-31 corrects INT-24's evidence sentence: the z-score's sentence said "weak factors" (undefined) and "otherwise
    # made no practical difference" (KIT-151 d: inconclusive at 20 samples without missing values). One journey with
    # the default scaling; the paragraph as built and as read back from JSON. E2 and E5 (the owner's words and the
    # agreement with the Model tab's help) were added with the fix.
    old <- paste("each scaled to mean 0 and standard deviation 1 after the selection (which used the unscaled values);",
        "in simulation, with few samples and missing values this scaling improved the recovery of weak factors, and",
        "otherwise made no practical difference.")
    project <- intRecProject()
    journey <- intRecJourney(project)
    record <- buildWorkflowAnalysisRecord(journey$manager)
    json <- file.path(project$root, "record.json")
    writeWorkflowAnalysisRecord(journey$manager, json)
    read <- jsonlite::read_json(json, simplifyVector = FALSE)
    t <- integrationRecordTexts()
    # E1: every record prints the table's sentence, and not the old one.
    for (methods in list(built = integrationMethodsText(record), json = integrationMethodsText(read))) {
        expect_true(grepl(t[["methods_scaling_feature_zscore"]], methods, fixed = TRUE))
        expect_false(grepl("weak factors", methods, fixed = TRUE))
        expect_false(grepl("no practical difference", methods, fixed = TRUE))
        expect_false(grepl(old, methods, fixed = TRUE))
    }
    # G1: a record whose scaling is "none" keeps its own sentence (the value replaced in the record's encoded form).
    parameters <- read$analyses$integration_mofa_model$parameters
    hit <- vapply(parameters, \(parameter) identical(integrationRecordScalar(parameter$name), "scaling"), logical(1))
    expect_identical(sum(hit), 1L)
    parameters[[which(hit)]]$value <- encodeWorkflowRecordValue("none")
    read$analyses$integration_mofa_model$parameters <- parameters
    unscaled <- integrationMethodsText(read)
    expect_true(grepl(t[["methods_scaling_none"]], unscaled, fixed = TRUE))
    expect_true(grepl("without per-feature scaling.", unscaled, fixed = TRUE))
    expect_false(grepl(t[["methods_scaling_feature_zscore"]], unscaled, fixed = TRUE))
    # E2: the owner's words (VAL-293, option (a), without the effect size): the numbers, the criterion and the
    # condition; the two other results neither called small nor none.
    sentence <- t[["methods_scaling_feature_zscore"]]
    for (term in c("26 rather than 12 of 30", "29 rather than 26 of 30", "30 of 30 either way",
        "a correlation of at least 0.9", "missing", "could not be told from none")) {
        expect_true(grepl(term, sentence, fixed = TRUE), info = term)
    }
    expect_false(grepl("weak", sentence, ignore.case = TRUE))
    for (phrase in c("no practical difference", "too small", "there was none", "rose by")) {
        expect_false(grepl(phrase, sentence, fixed = TRUE), info = phrase)
    }
    # E5: the Methods sentence and the Model tab's help end with one shared passage, so they cannot differ.
    help <- integrationGuiTexts()[["help_scaling"]]
    evidence <- integrationScalingEvidenceText()
    expect_true(endsWith(sentence, evidence))
    expect_true(endsWith(help, evidence))
    # VAL-305: the four phrases of the text the owner was shown are in the one shared passage (so in both texts), and
    # the passage's last sentence (VAL-251) is unchanged.
    for (phrase in c("made for this software", "(two groups of 10)", "this scaling", "of four data sets")) {
        expect_true(grepl(phrase, evidence, fixed = TRUE), info = phrase)
        expect_true(grepl(phrase, sentence, fixed = TRUE) && grepl(phrase, help, fixed = TRUE), info = phrase)
    }
    expect_true(endsWith(evidence, paste("Without missing values the difference could not be told from none (29 rather",
        "than 26 of 30); with 60 samples the pattern was recovered closely in 30 of 30 either way.")))
    for (term in c("26 rather than 12 of 30", "29 rather than 26 of 30", "30 of 30 either way",
        "could not be told from none", "a correlation of at least 0.9 with the true pattern",
        "a tenth of the features of the two smallest")) {
        expect_true(grepl(term, sentence, fixed = TRUE) && grepl(term, help, fixed = TRUE), info = term)
    }
    for (phrase in c("too small", "there was none")) {
        expect_false(grepl(phrase, help, fixed = TRUE) || grepl(phrase, sentence, fixed = TRUE), info = phrase)
    }
})

test_that("VAL-1206 (APP-01, 02, 04, 05): batch per sample, the workflow name, the pairing test in the Methods and no empty fields", {
    project <- intRecProject(pairs = TRUE)
    journey <- intRecJourney(project)
    record <- buildWorkflowAnalysisRecord(journey$manager)
    # APP-04: an integration record is not an "LFQ" record.
    expect_identical(record$workflow, "integration")
    block <- record$analyses$integration_mofa_model$integration
    # APP-01: the declared batch (the sample's own number, KO_5 and WT_5 one pair) beside the group, in the record, the saved
    # design file and the report's sample table.
    samples <- block$matching$samples
    expect_identical(names(samples)[1:3], c("biological_sample", "group", "batch"))
    expect_identical(samples$batch, sprintf("pair%02d", as.integer(sub("^.*_", "", samples$biological_sample))))
    design <- utils::read.delim(block$matching$confirmation$design_file, stringsAsFactors = FALSE)
    expect_identical(design$batch, samples$batch)
    expect_true("batch" %in% names(integrationRecordTables(record)$integration_samples))
    # APP-02: the test did not run (cannot_test), so the Methods say nothing of it; with a table that ran, they do, and
    # the settings carry its rows.
    expect_false(grepl("re-pairing the samples", integrationMethodsText(record), fixed = TRUE))
    ran <- record
    ran$analyses$integration_mofa_model$integration$results$pairing_association <- data.frame(factor = c("Factor1", "Factor2"),
        status = "tested", permutations = 720, p_floor = 1 / 720, adjusted_over = 2L, within_share_percent = c(60, 10),
        within_share_adjusted_percent = c(55, -3), named = c(TRUE, FALSE), stringsAsFactors = FALSE)
    methods <- integrationMethodsText(ran)
    expect_match(methods, "factor named: Factor1", fixed = TRUE)
    expect_match(methods, "adjusted across the 2 factors tested", fixed = TRUE)
    expect_match(methods, "All 720 arrangements were compared, none sampled, so a p-value is never smaller than 0.00139", fixed = TRUE)
    settings <- integrationRecordTables(ran)$integration_settings
    expect_true(all(c("pairing_test", "pairing_arrangements", "pairing_p_floor", "pairing_p_adjust") %in% settings[[3L]]))
    expect_identical(settings[[4L]][settings[[3L]] == "pairing_arrangements"], "720")
    expect_false("pairing_test" %in% integrationRecordTables(record)$integration_settings[[3L]])
    # APP-05: a STRING entry has no strength of the factor and no organism of KEGG or Reactome, and the lines have no empty
    # field ("Strength of the factor in this data set: ", "Settings: ").
    ran$analyses$integration_mofa_model$integration$enrichment <- list(list(complete = TRUE, factor = "Factor1",
        view = "proteomics_a", database = "string", service = list(version = list(string_version = "12.0"), host = "string-db.org"),
        settings = integrationRecordEnrichmentSettings(list(correlation_method = "spearman", min_samples = 3L, kegg_organism = "hsa",
            reactome_organism = "Homo sapiens"), "string"),
        direction = list(feature_id = "P1", view = "proteomics_a", sign = 1L), ranking_counts = list(features = 10L, ranked = 10L),
        mapping_counts = list(mapped = 5L), terms_in_table = 3L, family = "terms", stored_sha256 = strrep("e", 64L)))
    entry <- ran$analyses$integration_mofa_model$integration$enrichment[[1L]]
    expect_null(entry$settings$kegg_organism)
    expect_null(entry$settings$reactome_organism)
    lines <- integrationStudyParameterLines(ran)
    expect_true(any(grepl("Terms or pathways in the table: 3", lines, fixed = TRUE)))
    expect_false(any(grepl("Strength of the factor in this data set: *(;|$)", lines)))
    expect_false(any(grepl("Settings: *$", lines)))
})

# UX review G1-23: a new sample table, confirmed after the training, leaves the model and its results of the earlier one.
test_that("UX G1-23: a changed sample table says so on Model, Results and Record and opens those steps again", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    texts <- integrationGuiTexts()
    stale <- sprintf(texts[["model_stale"]], texts[["run_button"]])
    before <- shiny::isolate(bus$tab_status)
    confirmed <- shiny::isolate(bus$integration_alignment)
    model <- shiny::isolate(bus$integration_model)
    changed <- confirmed
    changed$samples$group[[1L]] <- "other"
    bus$integration_alignment <- changed
    integrationMarkStaleModel(bus)
    status <- shiny::isolate(bus$tab_status)
    expect_identical(status$integration_model, "pending")
    expect_identical(status$integration_results, "pending")
    expect_identical(status$integration_record, "disabled")
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = project$paths), {
        session$flushReact()
        expect_match(gsub("&#39;", "'", output$record_status$html), stale, fixed = TRUE)
    })
    shiny::testServer(mod_integration_results_server, args = list(workflow_data = bus, paths = project$paths), {
        session$flushReact()
        expect_match(gsub("&#39;", "'", output$results_status$html), stale, fixed = TRUE)
        # Saving the earlier table's results does not tick the step.
        session$setInputs(save = 1)
        expect_identical(bus$tab_status$integration_results, "pending")
    })
    # The table as the model has it gives the steps back.
    bus$integration_alignment <- confirmed
    integrationMarkStaleModel(bus)
    expect_false(shiny::isolate(bus$integration_model_stale))
    expect_identical(shiny::isolate(bus$tab_status)$integration_model, before$integration_model)
    expect_identical(shiny::isolate(bus$integration_model), model)
})

# UX review G1-24: the note on a factor that follows the overall level does not turn round with the factors shown.
test_that("UX G1-24: the advisories are the same whatever factors are shown, on the tab and in the record", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    warned <- paste("WARNING: Factor(s) 1, 2, 3 are strongly correlated with the average expression of features for",
        "at least one of your omics.")
    journey <- intRecJourney(project, trainer = intRecTrainer(messages = warned))
    manager <- journey$manager
    model <- shiny::isolate(journey$bus$integration_model)
    value <- withWorkflowStateScope(manager, function() hydrateSavedWorkflowEntity(manager$.context$store, model$reference)$value)
    object <- integrationImportedObject(manager)
    results <- function(parameters) integrationResults(value, object, parameters, manager = manager,
        model_parameters = model$parameters)
    every <- results(list())
    expect_true("overall_level_group" %in% vapply(every$advisories, `[[`, "", "kind"))
    for (factor in every$factors) {
        one <- results(list(factors_shown = factor))
        expect_identical(one$advisories, every$advisories, info = factor)
        expect_identical(one$association, every$association[every$association$factor == factor, ], ignore_attr = TRUE)
    }
    # Saved with one factor shown, the record words the note from every factor.
    last <- results(list(factors_shown = every$factors[[length(every$factors)]]))
    integrationSaveResults(manager, model$reference, last, project$paths)
    export <- manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]
    expect_identical(export$results$advisory_association$factor, every$factors)
    record <- buildWorkflowAnalysisRecord(manager, Sys.time())
    analysis <- integrationRecordAnalysisOf(record)
    expect_false("advisory_association" %in% names(analysis$integration$results))
    expect_true("overall_level_group" %in% vapply(analysis$integration$advisories, `[[`, "", "kind"))
})

# UX review G1-25: a record is not written, and not called saved, while the model's results are not saved.
test_that("UX G1-25: without saved results the record button writes nothing and says so", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    manager <- journey$manager
    texts <- integrationRecordTexts()
    unsaved <- sprintf(texts[["record_unsaved"]], integrationGuiTexts()[["save_button"]], texts[["record_button"]])
    # The model as after its training, before "Save tables and figures to the project".
    withWorkflowStateScope(manager, function() {
        snapshot <- manager$.context$snapshot
        snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$results <- NULL
        publishWorkflowStateHead(manager$.context, snapshot)
    })
    bus$integration_results <- NULL
    status <- shiny::isolate(bus$tab_status)
    status$integration_record <- "pending"
    bus$tab_status <- status
    directory <- file.path(project$root, "unsaved")
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus,
        paths = list(study_report_dir = directory), renderFn = intRecRender,
        withProgressFn = function(message, value, expr) force(expr)), {
        session$flushReact()
        expect_match(gsub("&#39;", "'", output$record_status$html), unsaved, fixed = TRUE)
        session$setInputs(save = 1)
        expect_match(gsub("&#39;", "'", output$record_status$html), unsaved, fixed = TRUE)
        expect_false(grepl("alert-success", output$record_status$html, fixed = TRUE))
        expect_false(dir.exists(directory))
        expect_identical(bus$tab_status$integration_record, "pending")
    })
})

# UX review G3-34: no draft mark, no study's own word for the groups, and no empty table where pairing was not tested.
test_that("UX G3-34: the integration's words carry no DRAFT mark, and an untested pairing shows its reason alone", {
    words <- c(integrationGuiTexts(), integrationRecordTexts())
    # The legend file of the co-regulation figure keeps its mark, which KIT-439 asserts (left for the owner).
    words <- words[!names(words) %in% c("choice_convergence_mode_medium", "cor_fig_legend_title")]
    expect_identical(names(words)[grepl("DRAFT", words)], character())
    expect_identical(names(words)[grepl("\\bmedium\\b|\\bmedia\\b", words)], character())
    specs <- c(integrationMofaParameterSpec(), integrationResultsParameterSpec())
    expect_false(any(grepl("DRAFT", vapply(specs, function(entry) entry$settled_by %||% "", ""))))
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject(pairs = TRUE)
    journey <- intRecJourney(project)
    shiny::testServer(mod_integration_results_server, args = list(workflow_data = journey$bus, paths = project$paths), {
        session$flushReact()
        table <- session$returned()$pairing_association
        expect_true(all(table$status == "cannot_test"))
        intro <- output$pairing_intro$html
        expect_match(intro, table$reason[[1L]], fixed = TRUE)
        expect_false(grepl("Arrangements compared", intro, fixed = TRUE))
        expect_error(output$pairing_table, class = "shiny.silent.error")
    })
})

# Audit M3 and N3: a model of an earlier sample table is named wherever it is reported or used.
test_that("UX audit M3: the record, report and study parameters of an out-of-date model say so", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    paths <- journey$paths
    changed <- shiny::isolate(bus$integration_alignment)
    changed$samples$group[[1L]] <- "other"
    bus$integration_alignment <- changed
    integrationMarkStaleModel(bus)
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = paths, renderFn = intRecRender,
        withProgressFn = function(message, value, expr) force(expr)), {
        session$setInputs(save = 1)
    })
    sentence <- "The sample table was changed after this model was trained"
    read <- function(name) paste(readLines(file.path(paths$study_report_dir, name), warn = FALSE), collapse = "\n")
    expect_match(read("analysis_record.json"), "model_table_changed", fixed = TRUE)
    expect_match(read("integration_report.docx"), sentence, fixed = TRUE)
    expect_match(read("study_parameters.txt"), sentence, fixed = TRUE)
    model <- openxlsx::read.xlsx(file.path(paths$study_report_dir, "analysis_record.xlsx"), sheet = "integration_model",
        check.names = FALSE)
    expect_identical(sum(grepl(sentence, model[[2L]], fixed = TRUE)), 1L)
})

test_that("UX audit M3: an enrichment of an out-of-date model ticks nothing and is named; co-regulation says so", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    paths <- journey$paths
    bus$integration_model_stale <- TRUE
    status <- shiny::isolate(bus$tab_status)
    status$integration_enrichment <- "disabled"
    bus$tab_status <- status
    testthat::local_mocked_bindings(runIntegrationEnrichment = function(...) list(entry = list(factor = "Factor1",
        view = "protein", database = "kegg", settings = list(test = "preranked", adjust_ruv_factors = FALSE)),
        run = list(value = list())), integrationEnrichmentSummary = function(...) "summary")
    stale <- "The sample table has changed since this model was trained."
    shiny::testServer(mod_integration_enrichment_server, args = list(workflow_data = bus, paths = paths,
        withProgressFn = function(message, value, expr) force(expr)), {
        session$flushReact()
        session$setInputs(database = "kegg", run = 1)
        expect_identical(bus$tab_status$integration_enrichment, "disabled")
        expect_match(output$result$html, stale, fixed = TRUE)
    })
    shiny::testServer(mod_integration_coregulation_server, args = list(workflow_data = bus, paths = paths,
        probe = function(code) NULL, toggle = function(id, enabled) NULL), {
        session$flushReact()
        expect_match(output$filter_note$html, stale, fixed = TRUE)
    })
})

test_that("UX audit N3: a new model starts with all factors shown", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    seen <- new.env(parent = emptyenv())
    seen$selected <- character()
    testthat::local_mocked_bindings(updateSelectInput = function(session, inputId, ..., selected = NULL) {
        if (identical(inputId, "param_factors_shown")) seen$selected <- c(seen$selected, selected)
    }, .package = "shiny")
    shiny::testServer(mod_integration_results_server, args = list(workflow_data = bus, paths = journey$paths), {
        session$flushReact()
        session$setInputs(param_factors_shown = "Factor2")
        seen$selected <- character()
        model <- bus$integration_model
        model$trained_at <- model$trained_at + 60
        bus$integration_model <- model
        session$flushReact()
        expect_true(length(seen$selected) > 0L && all(seen$selected == "all"))
    })
})

test_that("model_names.tsv is written beside model.hdf5 only when the model file holds stand-ins", {
    standIns <- data.frame(kind = "sample", stand_in = "nonascii_sample_000001", name = "Jos\u00e9_1",
        stringsAsFactors = FALSE)
    for (with in c(FALSE, TRUE)) {
        project <- intRecProject()
        trainer <- function(views, options) c(intRecTrainer()(views, options), if (with) list(stand_in_names = standIns))
        journey <- intRecJourney(project, trainer = trainer)
        # An earlier model's table, left in the folder the record is saved to.
        dir.create(file.path(project$root, "bundle"))
        writeLines("old", file.path(project$root, "bundle", "model_names.tsv"))
        bundle <- integrationWriteRecordBundle(journey$manager, file.path(project$root, "bundle"), renderFn = intRecRender)
        expect_identical("model_names.tsv" %in% basename(bundle$files), with)
        expect_identical(file.exists(file.path(project$root, "bundle", "model_names.tsv")), with)
        if (with) {
            written <- utils::read.delim(file.path(project$root, "bundle", "model_names.tsv"), encoding = "UTF-8")
            expect_identical(written$name_in_model_file, "nonascii_sample_000001")
            expect_identical(written$name, "Jos\u00e9_1")
        }
    }
})
