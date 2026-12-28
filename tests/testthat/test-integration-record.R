# The record itself and its saving. Setup: helper-integration-record.R.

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
    # UX review G4-18: the Record page's short methods text is 150 to 250 words and its numbers are the record's. The
    # record as saved holds 6 data sets; the claim limit and the factors not tested are said by the same record changed.
    block <- read$analyses$integration_mofa_model$integration
    expect_identical(sum(lengths(lapply(block$inputs, `[[`, "views_in_model"))), 6L)
    said <- function(change = identity) {
        changed <- read
        changed$analyses$integration_mofa_model$integration <- change(block)
        list(short = integrationMethodsShort(changed), full = integrationMethodsText(changed))
    }
    untested <- function(status) function(block) {
        for (name in intersect(c("association", "advisory_association"), names(block$results))) {
            block$results[[name]] <- lapply(block$results[[name]], function(row) utils::modifyList(row, list(status = status)))
        }
        block
    }
    limited <- function(block) {
        block$claim_limit$applies <- TRUE
        block$claim_limit$group_corrected <- list("proteomics", "lipidomics")
        block
    }
    texts <- integrationRecordTexts()
    tested <- sub("%s.*$", "", texts[["short_association"]])
    for (change in list(saved = identity, claim_limit = limited, not_tested = untested("not_tested"),
        cannot_test = untested("cannot_test"))) {
        short <- said(change)$short
        words <- length(strsplit(short, "\\s+")[[1L]])
        expect_true(words >= 150L && words <= 250L, info = paste(words, "words:", short))
        expect_match(short, sprintf("kept %d factors; %d biological samples entered", as.integer(block$model$factors_kept),
            nrow(integrationRecordFrame(block$matching$samples))), fixed = TRUE)
        expect_match(short, sprintf("trained again %d times", as.integer(block$model$support$refits)), fixed = TRUE)
    }
    expect_match(said()$short, tested, fixed = TRUE)
    # This record has neither the batch re-pairing nor the pathway sentence: there is room for both.
    expect_false(grepl(texts[["short_pairing"]], said()$short, fixed = TRUE))
    expect_false(grepl(texts[["short_enrichment"]], said()$short, fixed = TRUE))
    extra <- paste(said()$short, texts[["short_pairing"]], texts[["short_enrichment"]])
    expect_lte(length(strsplit(extra, "\\s+")[[1L]]), 250L)
    # Group means removed before training: neither text says the factors were learned without the groups.
    learned <- "learned without the groups"
    expect_match(said()$full, learned, fixed = TRUE)
    expect_match(said()$short, learned, fixed = TRUE)
    for (choice in c("group_means", "group_means_and_batch")) {
        changed <- read
        changed$analyses$integration_mofa_model$parameters <- lapply(read$analyses$integration_mofa_model$parameters,
            function(parameter) {
                if (identical(parameter$name, "remove_before_training")) parameter$value <- encodeWorkflowRecordValue(choice)
                parameter
            })
        expect_false(grepl(learned, integrationMethodsShort(changed), fixed = TRUE), info = choice)
        expect_false(grepl(learned, integrationMethodsText(changed), fixed = TRUE), info = choice)
    }
    # No test: the full text says what the share in the tables is.
    expect_match(said(untested("cannot_test"))$full, texts[["methods_untested_share"]], fixed = TRUE)
    expect_false(grepl(texts[["methods_untested_share"]], said()$full, fixed = TRUE))
    # No factor tested: neither text says a test was run; both say that none was, and why.
    for (status in c("not_tested", "cannot_test")) {
        out <- said(untested(status))
        sentence <- texts[[if (status == "not_tested") "methods_untested_groups_used" else "methods_untested_too_few"]]
        for (text in out) {
            expect_match(text, sentence, fixed = TRUE, info = status)
            expect_false(grepl(tested, text, fixed = TRUE), info = status)
            expect_false(grepl(sprintf(texts[["methods_association"]], "Benjamini-Hochberg"), text, fixed = TRUE), info = status)
        }
    }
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
