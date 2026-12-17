# KIT-432 Part 2, test 20 (proteomics coverage rule, fail-first on the base; section 2c) and the rule marker: a
# proteomics clusterProfiler-route project (the KIT-215 `k215Project` pattern, taxon 999999, KIT-173's E. coli fixture of
# 70 tested proteins) is run with a chosen number of annotated proteins. (a) 5 of 70 (7.1 percent) is refused with
# `workflow_enrichment_coverage_too_low` and nothing is committed; (b) 30 of 70 (42.8 percent) runs with the share notice
# and the warning, and its result equals the run under the earlier rule; (c) 45 of 70 shows the share and no warning;
# (e) the rule marker. Row (d), the mixed-species share, is here since the Part 2 fold-ins; row (f), the reference
# route, is in test-reference-mapping-enrichment.R. No service is called.

library(testthat)

k432sOffline <- function(env = parent.frame()) {
    withr::local_envvar(http_proxy = "http://127.0.0.1:9", https_proxy = "http://127.0.0.1:9",
        HTTP_PROXY = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", no_proxy = "", NO_PROXY = "",
        MULTISCHOLAR_TEST_MODE = "false", .local_envir = env)
    withr::local_options(multischolar.test_mode = FALSE, .local_envir = env)
}

k432sCapture <- function(expr) {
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
k432sAnnotations <- function(n, env = parent.frame()) {
    full <- goPropAnnotate(goPropReadTsv("t7-annotation-ecoli.tsv"), withr::local_tempdir(.local_envir = env))
    annotated <- sort(unique(as.character(buildUniprotGoGeneSets(full, goPropagationShipped)$term2gene$Entry)),
        method = "radix")
    full[full$Entry %in% annotated[seq_len(n)], , drop = FALSE]
}

#' A copy of KIT-215's `k215Project` (test-kit215-not-tested-lists.R) on the clusterProfiler route, without the g:Profiler
#' recorder: one comparison B_vs_A of the 70 tested proteins; the notices the run raised are returned
k432sProject <- function(root, annotations, mixed = NULL, env = parent.frame()) {
    k432sOffline(env)
    roles <- goPropReadTsv("t7-fixture-entries.tsv")
    paths <- goPropPaths(root)
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    saveRDS(annotations, file.path(paths$source_dir, "uniprot_dat_cln.RDS"))
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "k432s-project", "DIA"),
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
    parameters <- list(selected_contrast = "B_vs_A", organism_taxid = "999999", up_cutoff = 0, down_cutoff = 0,
        q_cutoff = 0.05, correction_method = "gSCS", enable_organism_filter = !is.null(mixed))
    # KIT-432 fold-in 4, T20 (d): `mixed` is the organism mapping (uniprot_acc, taxon_id) of a mixed-species project
    if (!is.null(mixed)) workflow$mixed_species_analysis <- list(organism_mapping = mixed)
    notes <- list()
    run <- NULL
    error <- k432sCapture(withDIAStateScope(manager, function() {
        da_data <- new.env(parent = emptyenv())
        da_data$current_s4_object <- getDIAStateReference(manager)
        da_data$contrasts_available <- contrasts$contrasts
        manifest <- runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05,
            treat_lfc_cutoff = 0), da_data, workflow, paths, contrasts = contrasts, publish = FALSE)
        produceDIADaPublication(manager, manifest, annotations, 0.05,
            paths[c("da_output_dir", "publication_graphs_dir")], save_assets = FALSE)
        run <<- runWorkflowEnrichment(workflow, omicGuiConfig("proteomics")$enrichment, manifest, parameters, paths,
            process_fn = function(...) processEnrichments(...), notify = function(message, type, duration) {
                notes[[length(notes) + 1L]] <<- list(text = message, type = type)
            })
    }))
    metadata <- NULL
    if (!is.null(run)) {
        snapshot <- manager$.context$snapshot
        reference <- snapshot$enrichment_results$record %||% snapshot$states$enrichment_completed
        metadata <- if (!is.null(reference)) readComponentMetadata(manager, reference)
    }
    list(run = run, error = error, text = vapply(notes, function(note) note$text, ""),
        types = vapply(notes, function(note) note$type, ""), outcomes = metadata$config$outcomes,
        evidence = if (!is.null(run)) goPropRunEvidence(run$results, run$pathway_dir), metadata = metadata)
}

k432sNeeds <- function() {
    testthat::skip_if_not_installed("GO.db")
    testthat::skip_if_not_installed("AnnotationDbi")
    testthat::skip_if_not_installed("clusterProfiler")
}

test_that("KIT-432 T20 (a): 5 of 70 annotated proteins is refused with the coverage class and nothing is committed", {
    k432sNeeds()
    project <- k432sProject(tempfile("k432s-a-"), k432sAnnotations(5L))
    expect_s3_class(project$error, "workflow_enrichment_coverage_too_low") # base: the run completes
    expect_identical(project$error$annotated, 5L)
    expect_identical(project$error$tested, 70L)
    expect_null(project$run)
    expect_null(project$metadata)
})

test_that("KIT-432 T20 (b): 30 of 70 runs with the share notice, the warning and the outcome fields, and its result equals the earlier rule's", {
    k432sNeeds()
    project <- k432sProject(tempfile("k432s-b-"), k432sAnnotations(30L))
    expect_null(project$error)
    expect_true(any(grepl("In comparison B_vs_A, 30 of 70 tested proteins (42.8 percent) have a Gene Ontology annotation",
        project$text, fixed = TRUE)))
    expect_true(any(grepl("only 42.8 percent of the tested proteins", project$text, fixed = TRUE)))
    expect_identical(project$types[grepl("only 42.8 percent", project$text, fixed = TRUE)], "warning")
    expect_identical(project$outcomes$enrichment_coverage_share, "B_vs_A: 30 of 70 (42.8 percent)")
    expect_identical(project$outcomes$enrichment_coverage_warning, "yes")
    expect_identical(project$outcomes$enrichment_coverage_floors, "warn below 50 percent; refuse below 10 percent")
    earlier <- withr::with_options(list(MultiScholaR.enrichment_coverage = "none"),
        k432sProject(tempfile("k432s-b0-"), k432sAnnotations(30L)))
    expect_null(earlier$error)
    expect_identical(project$evidence, earlier$evidence) # the result tables are the earlier rule's
    expect_false(any(grepl("percent) have a Gene Ontology", earlier$text, fixed = TRUE)))
    expect_null(earlier$outcomes$enrichment_coverage_share)
})

test_that("KIT-432 T20 (c): 45 of 70 shows the share and no warning", {
    k432sNeeds()
    project <- k432sProject(tempfile("k432s-c-"), k432sAnnotations(45L))
    expect_null(project$error)
    expect_true(any(grepl("45 of 70 tested proteins (64.2 percent)", project$text, fixed = TRUE)))
    expect_false(any(grepl("only 64.2 percent", project$text, fixed = TRUE)))
    expect_identical(project$outcomes$enrichment_coverage_warning, "no")
})

#' T20 (d): the fixture's 70 proteins as a mixed-species project: 40 of the chosen organism (taxon 999999: the 25 and 10
#' proteins of the two lists and 5 more) and 30 of another (888888), every one of the 30 annotated. `chosen_annotated`
#' of the 40 are annotated (half from each list). Over all 70 rows the share is high; over the chosen organism it is
#' `chosen_annotated` of 40.
k432sMixed <- function(chosen_annotated, env = parent.frame()) {
    roles <- goPropReadTsv("t7-fixture-entries.tsv")
    entries <- sort(roles$entry)
    up <- roles$entry[roles$role == "p_term"]
    down <- roles$entry[roles$role == "d_term"]
    chosen <- c(up, down, setdiff(entries, c(up, down))[1:5])
    full <- goPropAnnotate(goPropReadTsv("t7-annotation-ecoli.tsv"), withr::local_tempdir(.local_envir = env))
    annotated <- unique(as.character(buildUniprotGoGeneSets(full, goPropagationShipped)$term2gene$Entry))
    kept <- c(intersect(up, annotated)[seq_len(ceiling(chosen_annotated / 2))],
        intersect(down, annotated)[seq_len(floor(chosen_annotated / 2))])
    stopifnot(length(kept) == chosen_annotated, !anyNA(kept))
    list(annotations = full[full$Entry %in% c(kept, intersect(setdiff(entries, chosen), annotated)), , drop = FALSE],
        mapping = data.frame(uniprot_acc = entries, taxon_id = ifelse(entries %in% chosen, "999999", "888888"),
            stringsAsFactors = FALSE))
}

test_that("KIT-432 T20 (d): in a mixed-species project the share is taken over the chosen organism's tested proteins", {
    k432sNeeds()
    # 18 of the chosen organism's 40 (45 percent, warns) while 48 of all 70 are annotated (68 percent, would not warn)
    warned <- k432sMixed(18L)
    project <- k432sProject(tempfile("k432s-d1-"), warned$annotations, mixed = warned$mapping)
    expect_null(project$error)
    expect_match(project$outcomes$enrichment_coverage_share, "^B_vs_A: 18 of 40 \\(")
    expect_identical(project$outcomes$enrichment_coverage_warning, "yes")
    # 2 of the chosen organism's 40 (5 percent, refused) while 32 of all 70 are annotated (45 percent, would run)
    refused <- k432sMixed(2L)
    project <- k432sProject(tempfile("k432s-d2-"), refused$annotations, mixed = refused$mapping)
    expect_s3_class(project$error, "workflow_enrichment_coverage_too_low")
    expect_identical(project$error$annotated, 2L)
    expect_identical(project$error$tested, 40L)
    expect_null(project$run)
})

test_that("KIT-432 T20 (e): the coverage rule marker is declared, recorded and read by the replay", {
    marker <- workflowReplayRuleMarkers$enrichment_coverage
    expect_identical(marker$option, "MultiScholaR.enrichment_coverage")
    expect_identical(marker$current, "floors_50_10")
    expect_identical(marker$earlier, "none")
    expect_identical(diaEnrichmentOperation()$fixed, list(enrichment_background = "tested",
        enrichment_coverage = "floors_50_10"))
    # a step recorded with the marker replays under it; a record without it replays under the earlier rule
    with_marker <- list(parameters = list(list(name = "enrichment_coverage", source = "fixed",
        value = encodeWorkflowRecordValue("floors_50_10"))))
    expect_identical(workflowReplayRule(with_marker, "enrichment_coverage"), "floors_50_10")
    expect_identical(workflowReplayRule(list(parameters = list()), "enrichment_coverage"), "none")
    options <- workflowReplayRuleOptions(list(parameters = list()), diaEnrichmentOperation())
    expect_identical(options[["MultiScholaR.enrichment_coverage"]], "none")
    # the step computed under the earlier rule does not record the marker
    earlier <- withr::with_options(list(MultiScholaR.enrichment_coverage = "none"),
        workflowFixedInForce(diaEnrichmentOperation()$fixed))
    expect_identical(names(earlier), "enrichment_background")
})

test_that("KIT-432 T20 (e): under the earlier rule the kernel forms no share and refuses nothing", {
    skip_if_not_installed("clusterProfiler")
    tables <- list(`groupB-groupA` = data.frame(Protein.IDs = sprintf("P%03d", 1:100),
        log2FC = c(rep(2, 5), rep(0.1, 95)), raw_pvalue = c(rep(1e-4, 5), rep(0.5, 95)),
        fdr_qvalue = c(rep(0.001, 5), rep(0.6, 95)), stringsAsFactors = FALSE))
    da <- methods::new("da_results_for_enrichment", contrasts = tibble::tibble(contrasts = "groupB-groupA",
        friendly_names = "B_vs_A"), da_data = tables, design_matrix = data.frame(Run = "S1", stringsAsFactors = FALSE))
    term2gene <- data.frame(term = "GO:0099901", gene = sprintf("P%03d", 1:5), stringsAsFactors = FALSE)
    coverage <- function() enrichmentKernelCoverage(da, "groupB-groupA", "fdr_qvalue", 0.05, 0, 0, "Protein.IDs",
        term2gene)
    expect_s3_class(tryCatch(coverage(), error = function(e) e), "workflow_enrichment_coverage_too_low")
    earlier <- withr::with_options(list(MultiScholaR.enrichment_coverage = "none"), coverage())
    expect_null(earlier)
})
