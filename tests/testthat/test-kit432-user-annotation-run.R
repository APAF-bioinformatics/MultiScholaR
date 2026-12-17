# KIT-432 Part 2 (test bed, slice B3), tests 16 and 18, proteomics halves: the user-supplied annotation table
# ("S-user") on the proteomics enrichment tab. The config field `annotation_table` and its validator entry; the control in
# the shared module; the Run with a file (the file replaces the UniProt lookup, nothing is merged, no fetch). The
# transcriptomics halves of tests 16 and 18 are deferred by VAL-831. A copy of the project pattern of
# test-kit432-coverage-step.R (itself KIT-215's `k215Project`); no service is called.

library(testthat)

k432uOffline <- function(env = parent.frame()) {
    withr::local_envvar(http_proxy = "http://127.0.0.1:9", https_proxy = "http://127.0.0.1:9",
        HTTP_PROXY = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", no_proxy = "", NO_PROXY = "",
        MULTISCHOLAR_TEST_MODE = "false", .local_envir = env)
    withr::local_options(multischolar.test_mode = FALSE, .local_envir = env)
}

k432uCapture <- function(expr) {
    error <- NULL
    utils::capture.output(tryCatch(withCallingHandlers(expr, warning = function(w) invokeRestart("muffleWarning"),
        message = function(m) invokeRestart("muffleMessage")), error = function(e) {
        error <<- e
        NULL
    }))
    error
}

#' KIT-173's E. coli fixture annotated through `getUniprotAnnotations` (no service; 70 rows), cut to the first `n`
#' proteins the kernel counts as annotated (sorted by id): `n` of the 70 tested proteins are annotated
k432uAnnotations <- function(n, env = parent.frame()) {
    full <- goPropAnnotate(goPropReadTsv("t7-annotation-ecoli.tsv"), withr::local_tempdir(.local_envir = env))
    annotated <- sort(unique(as.character(buildUniprotGoGeneSets(full, goPropagationShipped)$term2gene$Entry)),
        method = "radix")
    full[full$Entry %in% annotated[seq_len(n)], , drop = FALSE]
}

#' A copy of KIT-215's `k215Project` (test-kit215-not-tested-lists.R) on the clusterProfiler route, without the g:Profiler
#' recorder: one comparison B_vs_A of the 70 tested proteins; the notices the run raised are returned
k432uProject <- function(root, annotations, extra = list(), config = omicGuiConfig("proteomics")$enrichment, taxon = "999999",
                          second = NULL, env = parent.frame()) {
    k432uOffline(env)
    roles <- goPropReadTsv("t7-fixture-entries.tsv")
    paths <- goPropPaths(root)
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    saveRDS(annotations, file.path(paths$source_dir, "uniprot_dat_cln.RDS"))
    annotation_md5 <- unname(tools::md5sum(file.path(paths$source_dir, "uniprot_dat_cln.RDS")))
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "k432u-project", "DIA"),
        WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    entries <- sort(roles$entry)
    design <- data.frame(Run = paste0("S", 1:6), group = rep(c("A", "B"), each = 3L),
        batch = rep(c("b1", "b2", "b3"), times = 2L), stringsAsFactors = FALSE)
    quant <- goPropQuant(entries, roles$entry[roles$role == "p_term"], roles$entry[roles$role == "d_term"])
    object <- methods::new("ProteinQuantitativeData", protein_quant_table = quant, design_matrix = design,
        sample_id = "Run", group_id = "group", protein_id_column = "uniprot_acc",
        protein_id_table = data.frame(uniprot_acc = entries, stringsAsFactors = FALSE),
        args = list(globalParameters = list(workflow_type = "DIA", use_limpa = FALSE, report_template = "DIA_report"),
            deAnalysisParameters = list(formula_string = "~ 0 + group")))
    setDIAStepProvenance(manager, "design_builder")
    manager$saveState("correlation_filtered", object, list(), "fixture")
    manager$.context$experiment_paths <- paths
    contrasts <- data.frame(contrasts = "groupB-groupA", full_format = "B_vs_A=groupB-groupA",
        friendly_names = "B_vs_A", stringsAsFactors = FALSE)
    workflow <- list2env(list(state_manager = manager, contrasts_tbl = contrasts, tab_status = list(),
        qc_params = list(protein_qc = list()), config_list = list()))
    parameters <- list(selected_contrast = "B_vs_A", organism_taxid = taxon, up_cutoff = 0, down_cutoff = 0,
        q_cutoff = 0.05, correction_method = "gSCS", enable_organism_filter = FALSE)
    first_parameters <- c(parameters, extra)
    notes <- list()
    run <- NULL
    error <- k432uCapture(withDIAStateScope(manager, function() {
        da_data <- new.env(parent = emptyenv())
        da_data$current_s4_object <- getDIAStateReference(manager)
        da_data$contrasts_available <- contrasts$contrasts
        manifest <- runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05,
            treat_lfc_cutoff = 0), da_data, workflow, paths, contrasts = contrasts, publish = FALSE)
        produceDIADaPublication(manager, manifest, annotations, 0.05,
            paths[c("da_output_dir", "publication_graphs_dir")], save_assets = FALSE)
        run <<- runWorkflowEnrichment(workflow, config, manifest, first_parameters, paths,
            process_fn = function(...) processEnrichments(...), notify = function(message, type, duration) {
                notes[[length(notes) + 1L]] <<- list(text = message, type = type)
            })
        # KIT-432 fold-in 2 (M2): a second committed run on the same manifest, with the given parameters (none: UniProt).
        if (!is.null(second)) {
            run <<- runWorkflowEnrichment(workflow, config, manifest, c(parameters, second), paths,
                process_fn = function(...) processEnrichments(...), notify = function(message, type, duration) {
                    notes[[length(notes) + 1L]] <<- list(text = message, type = type)
                })
        }
    }))
    metadata <- NULL
    if (!is.null(run)) {
        snapshot <- manager$.context$snapshot
        reference <- snapshot$enrichment_results$record %||% snapshot$states$enrichment_completed
        metadata <- if (!is.null(reference)) readComponentMetadata(manager, reference)
    }
    list(run = run, error = error, text = vapply(notes, function(note) note$text, ""),
        types = vapply(notes, function(note) note$type, ""), outcomes = metadata$config$outcomes,
        evidence = if (!is.null(run)) goPropRunEvidence(run$results, run$pathway_dir), metadata = metadata,
        manager = manager, root = root, paths = paths, workflow = workflow, annotation_md5 = annotation_md5)
}


k432uNeeds <- function() {
    testthat::skip_if_not_installed("GO.db")
    testthat::skip_if_not_installed("AnnotationDbi")
    testthat::skip_if_not_installed("clusterProfiler")
}

#' The 40 proteins of the user's file: the 25 of the up list, the 10 of the down list and 5 more; every one has two GO
#' ids, the first shared by all 40 (a term of 40 proteins, inside the tested size)
k432uFile <- function(ids = NULL, header = c("accession", "GO_terms"), extra_rows = character()) {
    roles <- goPropReadTsv("t7-fixture-entries.tsv")
    members <- sort(roles$entry)
    chosen <- ids %||% c(roles$entry[roles$role == "p_term"], roles$entry[roles$role == "d_term"],
        setdiff(members, c(roles$entry[roles$role == "p_term"], roles$entry[roles$role == "d_term"]))[1:5])
    path <- tempfile("k432u-annotation-", fileext = ".csv")
    writeLines(c(paste(header, collapse = ","), sprintf("%s,\"GO:0006955; GO:0005515\"", chosen), extra_rows), path)
    list(path = path, ids = sort(chosen))
}

k432uOutcome <- function(project, name) project$outcomes[[name]]

test_that("KIT-432 T18 (proteomics): `annotation_table` is in the enrichment group and the validator checks it", {
    enrichment <- omicGuiConfig("proteomics")$enrichment
    expect_identical(enrichment$annotation_table, list(supported = TRUE, default = "uniprot")) # base: NULL
    schema <- omicGuiConfigSchema()
    expect_silent(validateOmicGuiEnrichment(enrichment, schema))
    bad_default <- enrichment
    bad_default$annotation_table$default <- "elsewhere"
    expect_error(validateOmicGuiEnrichment(bad_default, schema), "annotation_table")
    bad_type <- enrichment
    bad_type$annotation_table$supported <- "yes"
    expect_error(validateOmicGuiEnrichment(bad_type, schema), "annotation_table")
    # a group without the field is valid (an omic that does not offer the choice)
    plain <- enrichment
    plain$annotation_table <- NULL
    expect_silent(validateOmicGuiEnrichment(plain, schema))
})

test_that("KIT-432 T16 (proteomics, UI): the shared module offers the choice only when the group has the field", {
    enrichment <- omicGuiConfig("proteomics")$enrichment
    shown <- as.character(mod_omic_enrich_ui("enr", enrichment))
    expect_match(shown, "enr-annotation_source", fixed = TRUE) # base: absent
    expect_match(shown, "enr-annotation_file", fixed = TRUE)
    expect_match(shown, "enr-annotation_id_column", fixed = TRUE)
    expect_match(shown, "enr-annotation_go_column", fixed = TRUE)
    enrichment$annotation_table <- NULL
    expect_false(grepl("annotation_source", as.character(mod_omic_enrich_ui("enr", enrichment)), fixed = TRUE))
})

test_that("KIT-432 T16 (proteomics): with a file the kernel tests the user's pairs, UniProt is not read and nothing is merged", {
    k432uNeeds()
    file <- k432uFile()
    config <- omicGuiConfig("proteomics")$enrichment
    resolver <- new.env()
    resolver$calls <- 0L
    real <- config$annotation$resolve
    config$annotation$resolve <- function(...) {
        resolver$calls <- resolver$calls + 1L
        real(...)
    }
    project <- k432uProject(tempfile("k432u-file-"), k432uAnnotations(70L), extra = list(annotation_table = list(path = file$path, id_column = "accession",
        go_column = "GO_terms")), config = config)
    expect_null(project$error)
    expect_identical(resolver$calls, 0L) # the UniProt lookup is not made; the 40 file proteins are the tested universe (share below)
    expect_identical(k432uOutcome(project, "annotation_source"), "user_table")
    expect_identical(k432uOutcome(project, "annotation_table_sha256"), readEnrichmentUserAnnotation(file$path)$sha256)
    expect_match(k432uOutcome(project, "annotation_table_counts"), "^40 rows read; 80 valid pairs; 0 dropped; 40 identifiers; 2 ")
    expect_identical(k432uOutcome(project, "enrichment_coverage_share"), "B_vs_A: 40 of 70 (57.1 percent)")
    # KIT-432 fold-in 4: the project's annotation slot and its stored table are untouched on the file route
    expect_null(project$workflow$uniprot_dat_cln)
    expect_identical(unname(tools::md5sum(file.path(project$paths$source_dir, "uniprot_dat_cln.RDS"))),
        project$annotation_md5)
})

test_that("KIT-432 T16 (proteomics): without a file the UniProt lookup is made once and no user-table outcome is recorded", {
    k432uNeeds()
    config <- omicGuiConfig("proteomics")$enrichment
    resolver <- new.env()
    resolver$calls <- 0L
    real <- config$annotation$resolve
    config$annotation$resolve <- function(...) {
        resolver$calls <- resolver$calls + 1L
        real(...)
    }
    project <- k432uProject(tempfile("k432u-none-"), k432uAnnotations(70L), config = config)
    expect_null(project$error)
    expect_identical(resolver$calls, 1L)
    expect_null(k432uOutcome(project, "annotation_source"))
    expect_null(k432uOutcome(project, "annotation_table_sha256"))
})

test_that("KIT-432 T16 (proteomics): a file with no identifier matching the data is refused and nothing is committed", {
    k432uNeeds()
    file <- k432uFile(ids = sprintf("Z%03d", 1:40))
    project <- k432uProject(tempfile("k432u-nomatch-"), k432uAnnotations(70L), extra = list(annotation_table = list(path = file$path)))
    expect_s3_class(project$error, "enrichment_user_annotation_no_id_match")
    expect_null(project$run)
    expect_null(project$metadata)
})

test_that("KIT-432 T16 (proteomics): the file's coverage is judged by the coverage rule", {
    k432uNeeds()
    roles <- goPropReadTsv("t7-fixture-entries.tsv")
    file <- k432uFile(ids = sort(roles$entry)[1:5])
    project <- k432uProject(tempfile("k432u-low-"), k432uAnnotations(70L), extra = list(annotation_table = list(path = file$path)))
    expect_s3_class(project$error, "workflow_enrichment_coverage_too_low")
    expect_null(project$run)
})

test_that("KIT-432 T17 (proteomics): the file is recorded by role, basename, bytes and SHA-256 without a path, and replays", {
    k432uNeeds()
    file <- k432uFile()
    project <- k432uProject(tempfile("k432u-rec-"), k432uAnnotations(70L), extra = list(annotation_table = list(
        path = file$path, name = "my annotations.csv", id_column = "accession", go_column = "GO_terms")))
    expect_null(project$error)
    # the copy is in the project under the file's own name
    expect_true(file.exists(file.path(project$paths$source_dir, "enrichment_go_annotation", "my annotations.csv")))
    json <- file.path(project$root, "analysis_record.json")
    writeWorkflowAnalysisRecord(project$manager, json)
    text <- paste(readLines(json, warn = FALSE), collapse = "\n")
    expect_false(grepl(file$path, text, fixed = TRUE)) # no path of the user's file
    expect_false(grepl(basename(file$path), text, fixed = TRUE))
    expect_false(grepl(file.path(project$paths$source_dir, "enrichment_go_annotation"), text, fixed = TRUE))
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    roles <- vapply(record$inputs, function(input) input$role, "")
    expect_true("enrichment_go_annotation" %in% roles) # base: absent
    input <- record$inputs[[which(roles == "enrichment_go_annotation")]]
    expect_identical(input$basename, "my annotations.csv")
    expect_equal(as.numeric(input$bytes), as.numeric(file.size(file$path)))
    expect_identical(input$sha256, digest::digest(file = file$path, algo = "sha256"))
    step_at <- which(vapply(record$steps, function(step) identical(step$operation, "enrichment"), logical(1)))
    declared <- vapply(record$steps[[step_at]]$parameters, function(parameter) parameter$name, "")
    expect_true(all(c("annotation_table_sha256", "annotation_table_columns", "annotation_table_matched") %in% declared))

    h <- new.env(parent = globalenv())
    sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), h)
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    replayWith <- function(record_used, inputs) {
        copy <- withr::local_tempdir(.local_envir = parent.frame())
        stopifnot(system2("cp", c("-a", file.path(project$root, "."), copy)) == 0L)
        prepared <- h$kitPrepareReplayProject(copy, c("initial", "correlation_filtered"), api)
        utils::capture.output(replay <- suppressMessages(suppressWarnings(replayWorkflowAnalysisRecord(record_used,
            prepared, inputs, project$paths, withr::local_tempdir()))))
        replay
    }
    given <- c(enrichment_go_annotation = file$path)
    expect_identical(replayWith(record, given)$states, c("initial", "correlation_filtered")) # unchanged: replays
    expect_error(replayWith(record, character()), class = "workflow_replay_inputs") # missing
    altered <- tempfile("k432u-altered-", fileext = ".csv")
    writeLines(c(readLines(file$path), "Z999,GO:0006955"), altered)
    expect_error(replayWith(record, c(enrichment_go_annotation = altered)), class = "workflow_replay_inputs")
    expect_error(replayWith(record, c(enrichment_go_annotation = tempfile("k432u-gone-"))), class = "workflow_replay_inputs")
    changed <- record
    at <- which(vapply(changed$steps[[step_at]]$parameters, function(parameter) identical(parameter$name,
        "annotation_table_matched"), logical(1)))
    changed$steps[[step_at]]$parameters[[at]]$value <- api("encodeWorkflowRecordValue")(39L)
    expect_error(replayWith(changed, given), class = "workflow_replay_invalid") # a changed matched count
})

test_that("KIT-432 fold-in 1 (M1): `My own file` without a chosen file is refused with a notice and the step is not called", {
    config <- omicGuiConfig("proteomics")$enrichment
    called <- 0L
    notes <- list()
    testthat::local_mocked_bindings(withProgress = function(expr, ...) expr,
        showNotification = function(ui, ..., type = "default") {
            notes[[length(notes) + 1L]] <<- list(text = ui, type = type)
            invisible(NULL)
        }, .package = "shiny")
    testthat::local_mocked_bindings(runWorkflowEnrichment = function(...) {
        called <<- called + 1L
        list(saved = list(saved = TRUE), selected = list(found = FALSE), method = list(method = "clusterprofiler"),
            contrasts = list(), results = NULL, service = character(), reference = NULL)
    }, omicEnrichManifestCurrent = function(...) TRUE)
    outcome <- new.env()
    shiny::testServer(function(input, output, session) {
        tab <- shiny::reactiveValues(da_results_data = list(source = "s"), analysis_complete = FALSE)
        ran <- shiny::reactiveVal(NULL)
    }, {
        base_inputs <- list(selected_contrast = "B_vs_A", organism_taxid = "999999", up_cutoff = 0, down_cutoff = 0,
            q_cutoff = 0.05, correction_method = "gSCS", enable_organism_filter = FALSE, significance_rule = "qvalue")
        do.call(session$setInputs, c(base_inputs, list(annotation_source = "file")))
        outcome$file_none <- utils::capture.output(outcome$value <- runOmicEnrichAnalysis(input, tab,
            shiny::reactiveValues(), list(), config, ran))
        outcome$called <- called
        outcome$notes <- notes
        # the control: UniProt selected reaches the step (the mock is reachable)
        session$setInputs(annotation_source = "uniprot")
        utils::capture.output(runOmicEnrichAnalysis(input, tab, shiny::reactiveValues(), list(), config, ran))
        outcome$called_uniprot <- called
    })
    expect_false(outcome$value) # base: the step runs on UniProt
    expect_identical(outcome$called, 0L)
    expect_identical(vapply(outcome$notes, function(note) note$text, ""),
        "Choose your annotation file, or select UniProt (default).")
    expect_identical(outcome$notes[[1L]]$type, "warning")
    expect_identical(outcome$called_uniprot, 1L)
})

#' The whole-record replay of a project's record with the given inputs (the project is copied; the replay runs on the copy)
k432uReplay <- function(project, record, inputs, env = parent.frame()) {
    h <- new.env(parent = globalenv())
    sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), h)
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    copy <- withr::local_tempdir(.local_envir = env)
    stopifnot(system2("cp", c("-a", file.path(project$root, "."), copy)) == 0L)
    prepared <- h$kitPrepareReplayProject(copy, c("initial", "correlation_filtered"), api)
    utils::capture.output(replay <- suppressMessages(suppressWarnings(replayWorkflowAnalysisRecord(record, prepared,
        inputs, project$paths, withr::local_tempdir(.local_envir = env)))))
    replay
}

test_that("KIT-432 fold-in 2 (M2): a committed UniProt run after a committed file run leaves no file input in the record and replays without the file", {
    k432uNeeds()
    file <- k432uFile()
    project <- k432uProject(tempfile("k432u-stale-"), k432uAnnotations(70L), extra = list(annotation_table = list(
        path = file$path, name = "my annotations.csv", id_column = "accession", go_column = "GO_terms")), second = list())
    expect_null(project$error)
    expect_null(k432uOutcome(project, "annotation_source")) # the last committed run used UniProt
    json <- file.path(project$root, "analysis_record.json")
    writeWorkflowAnalysisRecord(project$manager, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    roles <- vapply(record$inputs, function(input) input$role, "")
    expect_false("enrichment_go_annotation" %in% roles) # base: the earlier run's file stays as an input
    expect_identical(k432uReplay(project, record, character())$states, c("initial", "correlation_filtered")) # base: refuses
})

test_that("KIT-432 fold-in 3 (M3): on the file route the refusal and the warning carry no strain or UniProt hint", {
    k432uNeeds()
    roles <- goPropReadTsv("t7-fixture-entries.tsv")
    columns <- list(id_column = "accession", go_column = "GO_terms")
    refused_file <- k432uFile(ids = sort(roles$entry)[1:5])
    refused <- k432uProject(tempfile("k432u-hint1-"), k432uAnnotations(70L),
        extra = list(annotation_table = c(list(path = refused_file$path), columns)))
    expect_s3_class(refused$error, "workflow_enrichment_coverage_too_low")
    expect_false(grepl("strain|UniProt", conditionMessage(refused$error))) # base: the hint is in the sentence
    members <- sort(roles$entry)
    warned_file <- k432uFile(ids = c(roles$entry[roles$role == "p_term"],
        setdiff(members, c(roles$entry[roles$role == "p_term"], roles$entry[roles$role == "d_term"]))[1:5]))
    warned <- k432uProject(tempfile("k432u-hint2-"), k432uAnnotations(70L),
        extra = list(annotation_table = c(list(path = warned_file$path), columns)))
    expect_null(warned$error)
    warning_text <- warned$text[warned$types == "warning" & grepl("only 42.8 percent", warned$text, fixed = TRUE)]
    expect_length(warning_text, 1L)
    expect_false(grepl("strain|UniProt", warning_text)) # base: the hint is in the sentence
    # control: the UniProt route keeps the hint
    uniprot <- k432uProject(tempfile("k432u-hint3-"), k432uAnnotations(5L))
    expect_s3_class(uniprot$error, "workflow_enrichment_coverage_too_low")
    expect_match(conditionMessage(uniprot$error), "strain's taxon", fixed = TRUE)
})

test_that("KIT-432 fold-in 5 (L1): a refused run does not replace the copy that an earlier committed run recorded", {
    k432uNeeds()
    roles <- goPropReadTsv("t7-fixture-entries.tsv")
    first <- k432uFile()
    other <- k432uFile(ids = sort(roles$entry)[1:5])
    project <- k432uProject(tempfile("k432u-copy-"), k432uAnnotations(70L),
        extra = list(annotation_table = list(path = first$path, name = "my annotations.csv", id_column = "accession",
            go_column = "GO_terms")),
        second = list(annotation_table = list(path = other$path, name = "my annotations.csv", id_column = "accession",
            go_column = "GO_terms")))
    expect_s3_class(project$error, "workflow_enrichment_coverage_too_low") # the second run is refused
    copy <- file.path(project$paths$source_dir, "enrichment_go_annotation", "my annotations.csv")
    expect_identical(digest::digest(file = copy, algo = "sha256"), digest::digest(file = first$path, algo = "sha256")) # base: overwritten
})

test_that("KIT-432 T16 (proteomics): inside the 13 (g:Profiler) the file is not used, the run says so and the file is not copied", {
    k432uNeeds()
    file <- k432uFile()
    testthat::local_mocked_bindings(workflowEnrichmentFinish = function(context, process_fn) NULL) # only Prepare's notices are of interest
    project <- k432uProject(tempfile("k432u-gp-"), k432uAnnotations(70L), taxon = "9606",
        extra = list(annotation_table = list(path = file$path, id_column = "accession", go_column = "GO_terms")))
    said <- grepl("Your annotation file was not used: for this organism the enrichment is run by g:Profiler",
        project$text, fixed = TRUE)
    expect_true(any(said))
    expect_identical(project$types[said], "warning")
    expect_false(dir.exists(file.path(project$paths$source_dir, "enrichment_go_annotation")))
    expect_identical(unname(tools::md5sum(file.path(project$paths$source_dir, "uniprot_dat_cln.RDS"))),
        project$annotation_md5)
})

test_that("KIT-432 T16 (proteomics, UI): the control is shown whenever the group supports it, inside the 13 or outside", {
    enrichment <- omicGuiConfig("proteomics")$enrichment
    for (taxon in c("9606", "999999")) { # 9606 is served by g:Profiler
        enrichment$taxon$default <- taxon
        expect_match(as.character(mod_omic_enrich_ui("enr", enrichment)), "enr-annotation_source", fixed = TRUE)
    }
})

test_that("KIT-432 plan 2c: the download summary carries the selected comparison's annotated share", {
    summary_of <- function(share, contrast = "B_vs_A") {
        written <- NULL
        writeProtEnrichResultsDownloadArchive(file = tempfile(fileext = ".zip"), selectedContrast = contrast,
            methodInfo = list(method = "clusterprofiler", species_name = "E. coli"), organismTaxid = "999999",
            upCutoff = 0, downCutoff = 0, qCutoff = 0.05, tempDir = withr::local_tempdir(.local_envir = parent.frame()),
            writeLinesFn = function(text, path) if (grepl("summary", path)) written <<- text,
            zipFn = function(...) invisible(NULL), coverageShare = share)
        written
    }
    text <- summary_of("B_vs_A: 40 of 70 (57.1 percent); C_vs_A: 3 of 10 (30.0 percent)")
    expect_true(grepl(paste("Tested proteins with a Gene Ontology annotation, comparison B_vs_A: 40 of 70 (57.1 percent).",
        "The results describe these annotated proteins only."), text, fixed = TRUE))
    expect_false(grepl("C_vs_A", text, fixed = TRUE)) # only the selected comparison
    expect_false(grepl("Gene Ontology annotation", summary_of(NULL), fixed = TRUE)) # no share recorded: as before
    expect_false(grepl("Gene Ontology annotation", summary_of("C_vs_A: 3 of 10 (30.0 percent)"), fixed = TRUE))
})

test_that("KIT-432 plan 2c: the share the download reads is the one the committed step recorded", {
    k432uNeeds()
    project <- k432uProject(tempfile("k432u-share-"), k432uAnnotations(70L))
    expect_null(project$error)
    config <- omicGuiConfig("proteomics")$enrichment
    shared <- omicEnrichRecordedCoverageShare(project$workflow, config)
    expect_identical(shared, project$outcomes$enrichment_coverage_share)
    expect_match(shared, "^B_vs_A: 70 of 70|^B_vs_A: 69 of 70")
    expect_null(omicEnrichRecordedCoverageShare(list(state_manager = NULL), config))
})
