# KIT-208 (VAL-107 as decided by VAL-147): the DA publication's gene-name join keeps one `gene_names` column (the
# annotation's name, the identifier table's filling blanks, SD-2), and the g:Profiler route never sends an empty list:
# a comparison whose background has no named protein is refused (class `workflow_enrichment_no_identifiers`), a list
# whose proteins are all unnamed is reported as not tested (SD-1 (a)), and the unnamed proteins per comparison are
# recorded (SD-3 (c)). Tests T1 to T9 of the ticket (section 10). No service is called: `gprofiler2::gost` is replaced
# by a recorder that returns NULL (as KIT-175's F1, docs/qa/workflow-execution/kit/kit-175/f1-consumers.R), the proxy
# points at a closed port, and the clusterProfiler route runs the installed `enricher` on KIT-173's fixture.

library(testthat)

k208Offline <- function(env = parent.frame()) {
    withr::local_envvar(http_proxy = "http://127.0.0.1:9", https_proxy = "http://127.0.0.1:9",
        HTTP_PROXY = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", no_proxy = "", NO_PROXY = "",
        MULTISCHOLAR_TEST_MODE = "false", .local_envir = env)
    withr::local_options(multischolar.test_mode = FALSE, .local_envir = env)
}

#' Replace `gprofiler2::gost` by a recorder returning NULL for the caller's lifetime; each call is logged as
#' "<query size>,<background size>" (distinct identifiers, as F1 counted them)
k208RecordGost <- function(env = parent.frame()) {
    log <- new.env(parent = emptyenv())
    log$calls <- character()
    restore <- goPropReplaceBinding("gprofiler2", "gost", function(query, ..., custom_bg = NULL) {
        log$calls <- c(log$calls, sprintf("%d,%d", length(unique(unlist(query, use.names = FALSE))),
            length(unique(custom_bg))))
        NULL
    })
    withr::defer(restore(), envir = env)
    log
}

#' Wrap the installed `clusterProfiler::enricher` for the caller's lifetime; each call's list and universe are logged
k208RecordEnricher <- function(env = parent.frame()) {
    log <- new.env(parent = emptyenv())
    log$calls <- list()
    real <- get("enricher", envir = asNamespace("clusterProfiler"))
    restore <- goPropReplaceBinding("clusterProfiler", "enricher", function(gene, universe = NULL, ...) {
        log$calls[[length(log$calls) + 1L]] <- list(gene = sort(unique(gene)), universe = sort(unique(universe)))
        real(gene = gene, universe = universe, ...)
    })
    withr::defer(restore(), envir = env)
    log
}

#' Run `expr` with console output, messages and warnings muffled; the error, if any, is returned
k208Capture <- function(expr) {
    error <- NULL
    utils::capture.output(tryCatch(withCallingHandlers(expr,
        warning = function(w) invokeRestart("muffleWarning"),
        message = function(m) invokeRestart("muffleMessage")),
        error = function(e) {
            error <<- e
            NULL
        }))
    error
}

#' KIT-173's E. coli fixture annotated through `getUniprotAnnotations` (no service; 70 rows)
k208Annotations <- function() goPropAnnotate(goPropReadTsv("t7-annotation-ecoli.tsv"), withr::local_tempdir())

k208Roles <- function() goPropReadTsv("t7-fixture-entries.tsv")

#' The first word of each annotation's `gene_names`, as the DA writer takes it (split on space and colon)
k208FirstName <- function(annotations, entries) {
    first <- vapply(strsplit(annotations$gene_names, " |:"), function(x) if (length(x)) x[[1L]] else "", "")
    first[match(entries, annotations$Entry)]
}

#' A copy of KIT-175's `k175Project` (test-prot-annotation-uniprot-empty.R) on the g:Profiler route (taxon 9606) by
#' default, with `id_gene_names`: TRUE gives the identifier table `gene_names = GENE<i>` (KIT-173's fixture), FALSE
#' the identifier table of an application import (`uniprot_acc` only). `annotations` is written to
#' `uniprot_dat_cln.RDS`, `bus` put on `workflow$uniprot_dat_cln`, `da_annotations` publishes the DA (default: the
#' annotations, or an empty table). `gost` is always replaced by the recorder, so no service is called.
k208Project <- function(root, annotations = NULL, id_gene_names = TRUE, bus = NULL, da_annotations = NULL,
    taxon = "9606", record_enricher = FALSE, q_cutoff = 0.05, fasta = NULL, display = FALSE) {
    gost <- k208RecordGost()
    enricher <- if (record_enricher) k208RecordEnricher()
    roles <- k208Roles()
    paths <- goPropPaths(root)
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    if (!is.null(annotations)) saveRDS(annotations, file.path(paths$source_dir, "uniprot_dat_cln.RDS"))
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "k208-project", "DIA"),
        WorkflowState$new(audit_enabled = FALSE))
    on.exit(closeDIAStateAdapter(manager), add = TRUE)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    entries <- sort(roles$entry)
    design <- data.frame(Run = paste0("S", 1:6), group = rep(c("A", "B"), each = 3L),
        batch = rep(c("b1", "b2", "b3"), times = 2L), stringsAsFactors = FALSE)
    quant <- goPropQuant(entries, roles$entry[roles$role == "p_term"], roles$entry[roles$role == "d_term"])
    id_table <- data.frame(uniprot_acc = entries, stringsAsFactors = FALSE)
    if (id_gene_names) id_table$gene_names <- paste0("GENE", seq_along(entries))
    object <- methods::new("ProteinQuantitativeData", protein_quant_table = quant, design_matrix = design,
        sample_id = "Run", group_id = "group", protein_id_column = "uniprot_acc", protein_id_table = id_table,
        args = list(globalParameters = list(workflow_type = "DIA", use_limpa = FALSE, report_template = "DIA_report"),
            deAnalysisParameters = list(formula_string = "~ 0 + group")))
    setDIAStepProvenance(manager, "design_builder")
    manager$saveState("correlation_filtered", object, list(), "fixture")
    manager$.context$experiment_paths <- paths
    contrasts <- data.frame(contrasts = "groupB-groupA", full_format = "B_vs_A=groupB-groupA",
        friendly_names = "B_vs_A", stringsAsFactors = FALSE)
    workflow <- list2env(list(state_manager = manager, contrasts_tbl = contrasts, tab_status = list(),
        qc_params = list(protein_qc = list()), config_list = list()))
    if (!is.null(bus)) workflow$uniprot_dat_cln <- bus
    if (!is.null(fasta)) workflow$aa_seq_tbl_final <- fasta # VAL-1204
    parameters <- list(selected_contrast = "B_vs_A", organism_taxid = taxon, up_cutoff = 0, down_cutoff = 0,
        q_cutoff = q_cutoff, correction_method = "gSCS", enable_organism_filter = FALSE)
    published <- da_annotations %||% (if (isTRUE(display)) protDaDisplayAnnotations(annotations, workflow) else
        if (is.data.frame(annotations)) annotations else createEmptyUniprotTable())
    notes <- list()
    kernel_calls <- 0L
    kernel <- function(...) {
        kernel_calls <<- kernel_calls + 1L
        processEnrichments(...)
    }
    run <- NULL
    error <- k208Capture(withDIAStateScope(manager, function() {
        da_data <- new.env(parent = emptyenv())
        da_data$current_s4_object <- getDIAStateReference(manager)
        da_data$contrasts_available <- contrasts$contrasts
        manifest <- runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05,
            treat_lfc_cutoff = 0), da_data, workflow, paths, contrasts = contrasts, publish = FALSE)
        produceDIADaPublication(manager, manifest, published, 0.05,
            paths[c("da_output_dir", "publication_graphs_dir")], save_assets = FALSE)
        run <<- runWorkflowEnrichment(workflow, omicGuiConfig("proteomics")$enrichment, manifest, parameters, paths,
            process_fn = kernel, notify = function(message, type, duration) {
                notes[[length(notes) + 1L]] <<- list(text = message, type = type, duration = duration)
            })
    }))
    da_file <- list.files(paths$da_output_dir, "_long_annot\\.tsv$", full.names = TRUE)
    state_ref <- manager$.context$snapshot$states$enrichment_completed
    list(run = run, error = error, notes = notes, kernel_calls = kernel_calls, gost = gost$calls,
        enricher = if (record_enricher) enricher$calls,
        da = if (length(da_file)) utils::read.delim(da_file[[1L]], stringsAsFactors = FALSE),
        outcomes = if (!is.null(state_ref)) readComponentMetadata(manager, state_ref)$config$outcomes)
}

k208Blank <- function(x) sum(is.na(x) | !nzchar(as.character(x)))

k208Refusal <- paste("g:Profiler tests gene names, and none of the tested proteins of comparison B_vs_A has one (0 of",
    "70 tested proteins named), so nothing would be tested. Check that the protein annotation was retrieved for this organism.",
    "This happens when the annotation was not retrieved for these proteins, or when their identifiers are not UniProt",
    "accessions. To retrieve it, import the data again and run the steps again: after Quality Control, saving an unchanged",
    "design again does not look it up.")

k208NotTestedUp <- paste("Comparison B_vs_A, up: none of its 25 proteins has a gene name, so this list was not sent to",
    "g:Profiler and was not tested (its empty result does not mean that no term is enriched).")

# --- (a) the join --------------------------------------------------------------------------------------------------

test_that("KIT-208 T1: both tables carry gene names; the DA table keeps the annotation's", {
    k208Offline()
    full <- k208Annotations()
    project <- k208Project(withr::local_tempdir(), annotations = full)
    da <- project$da
    expect_identical(k208Blank(da$gene_name), 0L) # base: 70 (KIT-175 F1)
    expect_identical(sum(names(da) == "gene_names"), 1L)
    expect_false(any(grepl("^gene_names\\.(x|y|input)$", names(da))))
    expect_identical(as.character(da$gene_name), k208FirstName(full, da$uniprot_acc))
})

test_that("KIT-208 T2: an annotation lacking 25 accessions; the identifier table fills those 25 (SD-2)", {
    k208Offline()
    full <- k208Annotations()
    lacks25 <- full[-seq_len(25L), , drop = FALSE]
    project <- k208Project(withr::local_tempdir(), annotations = lacks25)
    da <- project$da
    expect_identical(k208Blank(da$gene_name), 0L) # base: 70 (KIT-175 F1)
    entries <- sort(k208Roles()$entry)
    from_annotation <- da$uniprot_acc %in% lacks25$Entry
    expect_identical(sum(!from_annotation), 25L)
    expect_identical(as.character(da$gene_name[from_annotation]),
        k208FirstName(lacks25, da$uniprot_acc[from_annotation]))
    expect_identical(as.character(da$gene_name[!from_annotation]),
        paste0("GENE", match(da$uniprot_acc[!from_annotation], entries)))
})

test_that("KIT-208 T3 (guard): an application-shaped table takes the annotation's first name, as before", {
    k208Offline()
    full <- k208Annotations()
    project <- k208Project(withr::local_tempdir(), annotations = full, id_gene_names = FALSE)
    da <- project$da
    expect_null(project$error)
    expect_identical(sum(names(da) == "gene_names"), 1L)
    expect_identical(as.character(da$gene_name), k208FirstName(full, da$uniprot_acc))
    expect_identical(k208Blank(da$gene_name), 0L)
    expect_null(project$outcomes$enrichment_lists_not_tested)
    expect_null(project$outcomes$enrichment_unnamed_proteins)
})

test_that("KIT-208 T4 (guard): without annotation at the DA, the identifier table's names, as before", {
    k208Offline()
    full <- k208Annotations()
    project <- k208Project(withr::local_tempdir(), bus = full, da_annotations = createEmptyUniprotTable())
    da <- project$da
    entries <- sort(k208Roles()$entry)
    expect_identical(as.character(da$gene_name), paste0("GENE", match(da$uniprot_acc, entries)))
    expect_null(project$outcomes$enrichment_lists_not_tested)
    expect_null(project$outcomes$enrichment_unnamed_proteins)
})

# --- (b) g:Profiler ------------------------------------------------------------------------------------------------

test_that("KIT-208 T5: T1's project through g:Profiler sends the names", {
    k208Offline()
    project <- k208Project(withr::local_tempdir(), annotations = k208Annotations())
    # base: 10 calls, each "0,0" (KIT-175 F1 gp-complete); the recorder's NULL is asked five times per list
    expect_identical(project$gost, c("25,70", "10,70"))
    expect_null(project$error)
    expect_null(project$outcomes$enrichment_lists_not_tested)
    expect_null(project$outcomes$enrichment_unnamed_proteins)
})

test_that("KIT-208 T6: no DA protein has a gene name (case 5); the run is refused before g:Profiler is asked", {
    k208Offline()
    unmatched <- k208Annotations()
    unmatched$Entry <- sprintf("Z%05d", seq_len(nrow(unmatched)))
    project <- k208Project(withr::local_tempdir(), annotations = unmatched, id_gene_names = FALSE)
    expect_identical(project$gost, character()) # base: 10 calls, each "0,0", and the run completed
    expect_true(inherits(project$error, "workflow_enrichment_no_identifiers"))
    expect_identical(conditionMessage(project$error), k208Refusal)
    expect_identical(project$kernel_calls, 1L)
    expect_null(project$outcomes)
})

test_that("KIT-208 T7: the up list has no named protein (case 6); it is not tested, reported and recorded", {
    k208Offline()
    full <- k208Annotations()
    roles <- k208Roles()
    lacks_up <- full[!full$Entry %in% roles$entry[roles$role == "p_term"], , drop = FALSE]
    expect_identical(nrow(lacks_up), 45L)
    project <- k208Project(withr::local_tempdir(), annotations = lacks_up, id_gene_names = FALSE)
    expect_identical(project$gost, "10,45") # G3-41: a list answered with no terms is asked once
    expect_null(project$error)
    texts <- vapply(project$notes, function(note) note$text, "")
    expect_identical(sum(texts == k208NotTestedUp), 1L)
    expect_identical(project$notes[[match(k208NotTestedUp, texts)]]$type, "warning")
    expect_identical(sum(grepl("was not tested", texts, fixed = TRUE)), 1L)
    expect_null(project$run$results@enrichment_data[["groupB-groupA"]]$up)
    expect_identical(project$outcomes$enrichment_lists_not_tested, "B_vs_A: up")
    expect_identical(project$outcomes$enrichment_unnamed_proteins, "B_vs_A: 25 of 70")
})

test_that("KIT-208 T8 (guard): the clusterProfiler route sends the same accession lists", {
    k208Offline()
    roles <- k208Roles()
    project <- k208Project(withr::local_tempdir(), annotations = k208Annotations(), taxon = "999999",
        record_enricher = TRUE)
    expect_null(project$error)
    expect_identical(project$gost, character())
    expect_length(project$enricher, 2L)
    expect_identical(project$enricher[[1L]]$gene, sort(roles$entry[roles$role == "p_term"]))
    expect_identical(project$enricher[[2L]]$gene, sort(roles$entry[roles$role == "d_term"]))
    expect_identical(project$enricher[[1L]]$universe, sort(roles$entry))
    expect_identical(project$enricher[[2L]]$universe, sort(roles$entry))
    expect_null(project$outcomes$enrichment_lists_not_tested)
    expect_null(project$outcomes$enrichment_unnamed_proteins)
})

test_that("KIT-208 T9: perform_enrichment called directly with no identifier does not call g:Profiler", {
    log <- k208RecordGost()
    subset <- data.frame(gene_name = rep(NA_character_, 3L), stringsAsFactors = FALSE)
    call <- function() perform_enrichment(data_subset = subset, species = "hsapiens", threshold = 0.05,
        sources = "GO:BP", domain_scope = "custom", custom_bg = character(), max_retries = 5, wait_time = 0,
        protein_id_column = "gene_name")
    value <- "unset"
    suppressMessages(suppressWarnings(value <- call()))
    expect_identical(log$calls, character()) # base: 5 calls, each "0,0"
    expect_null(value)
    caught <- NULL
    suppressMessages(suppressWarnings(withCallingHandlers(call(),
        multischolar_enrichment_no_identifiers = function(condition) caught <<- condition)))
    expect_true(inherits(caught, "multischolar_enrichment_no_identifiers"))
    expect_identical(caught$list_size, 3L)
    expect_identical(caught$query_ids, 0L)
})

# --- At the merge after KIT-205 (implementation audit K208-I08, I01, I07): the counts follow the tested rows -------

#' One comparison's DA table in a `da_results_for_enrichment`, as the run reads it (`groupB-groupA`, shown as B_vs_A)
k208DaResults <- function(table) {
    methods::new("da_results_for_enrichment",
        contrasts = tibble::tibble(contrasts = "groupB-groupA", friendly_names = "B_vs_A"),
        da_data = list(`groupB-groupA` = table), design_matrix = data.frame(Run = "S1", stringsAsFactors = FALSE))
}

test_that("KIT-208 T10: the refusal's n counts the tested proteins only", {
    # Four tested proteins without a name (two past the cutoffs, up), two untested proteins with a name.
    table <- data.frame(gene_name = c(NA, NA, NA, NA, "NAMED1", "NAMED2"),
        log2FC = c(2, 2, 0.1, -0.1, 3, 3), raw_pvalue = c(0.001, 0.001, 0.5, 0.5, NA, NA),
        fdr_qvalue = c(0.01, 0.01, 0.6, 0.6, NA, NA), stringsAsFactors = FALSE)
    log <- k208RecordGost()
    parameters <- list(da_results = k208DaResults(table), taxon_id = "9606", up_cutoff = 0, down_cutoff = 0,
        q_cutoff = 0.05, pathway_dir = withr::local_tempdir(), go_annotations = NULL, exclude_iea = FALSE,
        protein_id_column = "gene_name", contrast_names = "groupB-groupA", correction_method = "gSCS",
        process_fn = processEnrichments)
    error <- k208Capture(diaEnrichmentOperation()$kernel(NULL, parameters, NULL))
    expect_identical(conditionMessage(error), paste("g:Profiler tests gene names, and none of the tested proteins of",
        "comparison B_vs_A has one (0 of 4 tested proteins named), so nothing would be tested. Check that the protein",
        "annotation was retrieved for this organism. This happens when the annotation was not retrieved for these proteins,",
        "or when their identifiers are not UniProt accessions. To retrieve it, import the data again and run the steps again:",
        "after Quality Control, saving an unchanged design again does not look it up."))
    expect_true(inherits(error, "workflow_enrichment_no_identifiers"))
    expect_identical(log$calls, character())
})

test_that("KIT-208 T11: an untested protein without a name is not counted as unnamed", {
    # Three tested proteins with a name, one tested without, one untested without.
    table <- data.frame(gene_name = c("A1", "B1", "C1", NA, NA), log2FC = c(2, -2, 0, 0, 1),
        raw_pvalue = c(0.001, 0.001, 0.5, 0.5, NA), fdr_qvalue = c(0.01, 0.01, 0.6, 0.6, NA), stringsAsFactors = FALSE)
    da <- k208DaResults(table)
    expect_identical(workflowEnrichmentUnnamedProteins(da, da@contrasts, "gene_name"), "B_vs_A: 1 of 4")
})

test_that("KIT-208 T12 (guard, I01): no protein past the cutoffs and none named: the run completes, nothing sent", {
    k208Offline()
    unmatched <- k208Annotations()
    unmatched$Entry <- sprintf("Z%05d", seq_len(nrow(unmatched)))
    project <- k208Project(withr::local_tempdir(), annotations = unmatched, id_gene_names = FALSE, q_cutoff = 0)
    expect_null(project$error)
    expect_identical(project$gost, character())
    expect_null(project$outcomes$enrichment_lists_not_tested)
    expect_identical(project$outcomes$enrichment_unnamed_proteins, "B_vs_A: 70 of 70")
})

test_that("KIT-208 T13 (guard, I07): an annotation entry with an empty name takes the identifier table's", {
    k208Offline()
    full <- k208Annotations()
    entries <- sort(k208Roles()$entry)
    emptied <- full$Entry[1:5]
    full$gene_names[1:5] <- ""
    project <- k208Project(withr::local_tempdir(), annotations = full)
    da <- project$da
    at <- da$uniprot_acc %in% emptied
    expect_identical(sum(at), 5L)
    expect_identical(as.character(da$gene_name[at]), paste0("GENE", match(da$uniprot_acc[at], entries)))
    expect_identical(as.character(da$gene_name[!at]), k208FirstName(full, da$uniprot_acc[!at]))
})

# --- VAL-1204 (VAL-820 (1)): the count of gene names taken from the FASTA --------------------------------------------

#' `k208Annotations()` with the names of `blank` entries removed, then filled from a FASTA table that names them
#' `FASTA<i>` (the design step's own fill), as `list(annotations, fasta, entries)`
k1204Filled <- function(blank_entries) {
    full <- k208Annotations()
    full$gene_names[full$Entry %in% blank_entries] <- ""
    fasta <- data.frame(database_id = blank_entries, gene_name = paste0("FASTA", seq_along(blank_entries)),
        stringsAsFactors = FALSE)
    fillAnnotationGeneNamesFromFasta(full, NULL, fasta)
}

test_that("VAL-1204 T1: the fill records which accessions took their gene name from the FASTA", {
    k208Offline()
    full <- k208Annotations()
    blank <- full$Entry[1:3]
    full$gene_names[full$Entry %in% blank] <- c("", NA, "")
    fasta <- data.frame(database_id = c(blank, "NOTINTABLE", full$Entry[4]), gene_name = c("X1", "X2", "X3", "X4", "IGNORED"),
        stringsAsFactors = FALSE)
    filled <- fillAnnotationGeneNamesFromFasta(full, NULL, fasta)
    expect_setequal(attr(filled, "fasta_named_entries"), c(blank, "NOTINTABLE")) # base: no attribute
    expect_false(full$Entry[4] %in% attr(filled, "fasta_named_entries")) # UniProt's own name is kept and not counted
    # a second fill (the display copy over a filled table) keeps the first fill's accessions
    again <- fillAnnotationGeneNamesFromFasta(filled, NULL, fasta)
    expect_setequal(attr(again, "fasta_named_entries"), attr(filled, "fasta_named_entries"))
    # a FASTA that named nothing: an empty mark (the table passed the fill); no usable FASTA: no mark
    expect_identical(attr(fillAnnotationGeneNamesFromFasta(k208Annotations(), NULL, fasta[5, ]), "fasta_named_entries"),
        character())
    expect_null(attr(fillAnnotationGeneNamesFromFasta(k208Annotations(), NULL, NULL), "fasta_named_entries"))
})

test_that("VAL-1204 T2: the count of a run with a mix of UniProt and FASTA names, in the query and the background", {
    k208Offline()
    roles <- k208Roles()
    up <- roles$entry[roles$role == "p_term"]
    down <- roles$entry[roles$role == "d_term"]
    other <- setdiff(roles$entry, c(up, down))
    chosen <- c(up[1:4], down[1:2], other[1:3]) # 4 in the up list, 2 in the down list, 3 in neither
    project <- k208Project(withr::local_tempdir(), annotations = k1204Filled(chosen))
    expect_null(project$error)
    expect_identical(project$gost, c("25,70", "10,70")) # the lists sent are unchanged
    expect_identical(project$outcomes$enrichment_fasta_gene_names, "B_vs_A: query 6 of 35, background 9 of 70")
    # G3-36: a known count is a line of the tab's status box, not a notice.
    texts <- vapply(project$notes, function(note) note$text, "")
    expect_false(any(grepl("the FASTA", texts, fixed = TRUE)))
    expect_identical(omicEnrichFastaStatusLine(project$outcomes$enrichment_fasta_gene_names, "B_vs_A"),
        "Gene names tested in this comparison: 70. Of these, 9 came from the FASTA file.")
})

test_that("VAL-1204 T3: no gene name from the FASTA is reported as zero", {
    k208Offline()
    project <- k208Project(withr::local_tempdir(), annotations = k208Annotations())
    expect_null(project$error)
    expect_identical(project$outcomes$enrichment_fasta_gene_names, "B_vs_A: query 0 of 35, background 0 of 70")
    texts <- vapply(project$notes, function(note) note$text, "")
    expect_false(any(grepl("FASTA", texts, fixed = TRUE))) # G3-36: nothing is said of a zero count
    expect_null(omicEnrichFastaStatusLine(project$outcomes$enrichment_fasta_gene_names, "B_vs_A"))
})

test_that("VAL-1204 T4: the clusterProfiler route uses no gene names and records no count", {
    k208Offline()
    project <- k208Project(withr::local_tempdir(), annotations = k208Annotations(), taxon = "999999")
    expect_null(project$error)
    expect_null(project$outcomes$enrichment_fasta_gene_names)
})

test_that("VAL-1204 T5: the count is in the download summary, in the step's record and in the analysis record's outcomes", {
    k208Offline()
    roles <- k208Roles()
    project <- k208Project(withr::local_tempdir(), annotations = k1204Filled(roles$entry[roles$role == "p_term"][1:2]))
    recorded <- project$outcomes$enrichment_fasta_gene_names
    expect_identical(recorded, "B_vs_A: query 2 of 35, background 2 of 70")
    summary_of <- function(counts, contrast = "B_vs_A") {
        written <- NULL
        writeProtEnrichResultsDownloadArchive(file = tempfile(fileext = ".zip"), selectedContrast = contrast,
            methodInfo = list(method = "gprofiler2", species_name = "Homo sapiens"), organismTaxid = "9606",
            upCutoff = 0, downCutoff = 0, qCutoff = 0.05, tempDir = withr::local_tempdir(.local_envir = parent.frame()),
            writeLinesFn = function(text, path) if (grepl("summary", path)) written <<- text,
            zipFn = function(...) invisible(NULL), fastaGeneNames = counts)
        written
    }
    expect_true(grepl("Gene names taken from the FASTA file because UniProt gave none, comparison B_vs_A: query 2 of 35, background 2 of 70.",
        summary_of(recorded), fixed = TRUE))
    expect_true(grepl("query 0 of 35, background 0 of 70.", summary_of("B_vs_A: query 0 of 35, background 0 of 70"), fixed = TRUE))
    expect_false(grepl("taken from the FASTA", summary_of(NULL), fixed = TRUE)) # no count recorded: as before
    expect_false(grepl("C_vs_A", summary_of(paste0(recorded, "; C_vs_A: query 1 of 5, background 1 of 9")), fixed = TRUE))
})

test_that("VAL-1204 T6: a table marked empty whose names the display copy took from the FASTA gets an exact count", {
    k208Offline()
    roles <- k208Roles()
    full <- k208Annotations()
    named <- c(roles$entry[roles$role == "p_term"][1:2], setdiff(roles$entry, c(roles$entry[roles$role == "p_term"], roles$entry[roles$role == "d_term"]))[1])
    full$gene_names[full$Entry %in% named] <- ""
    attr(full, "fasta_named_entries") <- character() # as a table fetched by the resolver
    fasta <- data.frame(database_id = named, gene_name = paste0("FASTA", seq_along(named)), stringsAsFactors = FALSE)
    project <- k208Project(withr::local_tempdir(), annotations = full, fasta = fasta, display = TRUE)
    expect_null(project$error)
    expect_identical(project$outcomes$enrichment_fasta_gene_names, "B_vs_A: query 2 of 35, background 3 of 70") # base: 0
})

test_that("VAL-1204 T7: a table filled before the mark existed gives 'not known', not zero", {
    k208Offline()
    roles <- k208Roles()
    chosen <- roles$entry[roles$role == "p_term"][1:2]
    filled <- k1204Filled(chosen)
    attr(filled, "fasta_named_entries") <- NULL
    fasta <- data.frame(database_id = chosen, gene_name = paste0("FASTA", 1:2), stringsAsFactors = FALSE)
    project <- k208Project(withr::local_tempdir(), annotations = filled, fasta = fasta)
    expect_null(project$error)
    expect_identical(project$outcomes$enrichment_fasta_gene_names, "B_vs_A: not known") # base: no outcome
    texts <- vapply(project$notes, function(note) note$text, "")
    expect_identical(sum(grepl("is not known for this project's protein annotation", texts, fixed = TRUE)), 1L)
    expect_false(any(grepl("query 0|0 of 35", texts)))
    # a table that was never filled, with no FASTA at all, names nothing from a FASTA: a measured zero
    expect_identical(k208Project(withr::local_tempdir(), annotations = k208Annotations())$outcomes$enrichment_fasta_gene_names,
        "B_vs_A: query 0 of 35, background 0 of 70")
})

test_that("VAL-1204 T8: the table the DA run fetches (fetchProtDaAnnotations) carries the empty mark", {
    setClass("k1204Object", representation(protein_quant_table = "data.frame"))
    workflow <- new.env()
    workflow$uniprot_annotation_removed <- TRUE
    workflow$taxon_id <- "9606"
    testthat::local_mocked_bindings(
        readDIAStateMetadata = function(...) list(data = list(slots = list(protein_id_column = "Protein.Ids"))),
        readDIAExecutionComponents = function(...) new("k1204Object", protein_quant_table = data.frame(Protein.Ids = "P1")),
        resolveProtEnrichUniprotAnnotations = function(workflowData, ...) {
            workflowData$uniprot_dat_cln <- data.frame(Entry = "P1", gene_names = "G1", stringsAsFactors = FALSE)
        }, .package = "MultiScholaR")
    shown <- fetchProtDaAnnotations(workflow, new.env(), list())
    expect_identical(attr(shown, "fasta_named_entries"), character())
    expect_identical(attr(workflow$uniprot_dat_cln, "fasta_named_entries"), character())
})

test_that("VAL-1204 T8b: the table the enrichment fetches for itself carries no mark, so the count is 'not known'", {
    k208Offline()
    roles <- k208Roles()
    full <- k208Annotations()
    named <- roles$entry[roles$role == "p_term"][1:2]
    fasta <- data.frame(database_id = named, gene_name = paste0("FASTA", 1:2), stringsAsFactors = FALSE)
    testthat::local_mocked_bindings(getUniprotAnnotations = function(...) full, .package = "MultiScholaR")
    # no project annotation: the DA rows were labelled by the FASTA alone; the enrichment then fetches UniProt's table
    project <- k208Project(withr::local_tempdir(), annotations = NULL, fasta = fasta, display = TRUE)
    expect_null(project$error)
    expect_identical(project$outcomes$enrichment_fasta_gene_names, "B_vs_A: not known") # ee49b64f3: query 0 of 35, ...
})

test_that("VAL-1204 T8c: a replayed enrichment step has the project's FASTA table, so an unmarked annotation is 'not known'", {
    root <- withr::local_tempdir()
    fasta <- data.frame(database_id = "P1", gene_name = "FASTA1", stringsAsFactors = FALSE)
    saveRDS(fasta, file.path(root, "aa_seq_tbl_final.RDS"))
    as_recorded <- function(value) decodeWorkflowRecordValue(jsonlite::fromJSON(jsonlite::toJSON(
        encodeWorkflowRecordValue(value), auto_unbox = TRUE, digits = I(17), null = "null", na = "null"),
        simplifyVector = FALSE))
    recorded <- lapply(list(taxon_id = 9606, up_cutoff = 0, down_cutoff = 0, q_cutoff = 0.05, correction_method = "BH",
        results = c(B_vs_A = "e")), as_recorded)
    seen <- NULL
    testthat::local_mocked_bindings(
        produceDIADaPublication = function(...) invisible(NULL),
        runWorkflowEnrichment = function(workflow, ...) {
            seen <<- workflow$aa_seq_tbl_final
            list(parameters = recorded, service = character(), organism_filter = list())
        })
    replayWorkflowEnrichmentStep(NULL, list(state = "enrichment_completed", outcomes = list()), recorded,
        list(parameters = list(qvalue = 0.05)), data.frame(friendly_names = "B_vs_A", stringsAsFactors = FALSE),
        list(source_dir = root), withr::local_tempdir())
    expect_identical(seen, fasta) # base: NULL, so the count was a measured zero
    unmarked <- k208Annotations()
    found <- workflowEnrichmentFastaGeneNames(k208DaResults(data.frame(uniprot_acc = "P1", gene_name = "FASTA1", log2FC = 2,
        raw_pvalue = 0.001, fdr_qvalue = 0.01, stringsAsFactors = FALSE)), data.frame(contrasts = "groupB-groupA",
        friendly_names = "B_vs_A"), unmarked, seen, "uniprot_acc", "gene_name", 0.05, 0, 0)
    expect_identical(found$outcome, "B_vs_A: not known")
})

test_that("VAL-1204 T9: no count unless the identifier sent to g:Profiler is a gene name", {
    table <- data.frame(uniprot_acc = c("P1", "P2"), gene_name = c("A1", "B1"), log2FC = c(2, -2),
        raw_pvalue = c(0.001, 0.001), fdr_qvalue = c(0.01, 0.01), stringsAsFactors = FALSE)
    da <- k208DaResults(table)
    marked <- structure(data.frame(Entry = "P1"), fasta_named_entries = "P1")
    found <- workflowEnrichmentFastaGeneNames(da, da@contrasts, marked, NULL, "uniprot_acc", "gene_name", 0.05, 0, 0)
    expect_identical(found$outcome, "B_vs_A: query 1 of 2, background 1 of 2")
    expect_null(workflowEnrichmentFastaGeneNames(da, da@contrasts, marked, NULL, "uniprot_acc", "uniprot_acc", 0.05, 0, 0))
    expect_null(workflowEnrichmentFastaGeneNames(da, da@contrasts, marked, NULL, "uniprot_acc", "reference_accession_used",
        0.05, 0, 0))
})
