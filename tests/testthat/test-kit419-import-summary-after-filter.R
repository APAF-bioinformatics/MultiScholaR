# KIT-419: after the mixed-species organism filter on the owner path, the proteomics import tab's Data Summary shows the
# counts of the filtered table (read from the import metadata KIT-415 re-records), not the import-time counts. Display
# only. The route is KIT-415's: import through the owner, record the import log as the module does, confirm the human
# organism with the filter ticked, then render `data_summary` through `registerProtImportOutputs` inside the owner scope.

kit419Session <- function() {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    session
}

kit419Mapping <- function(ids, human) {
    data.frame(uniprot_acc = ids, organism_name = ifelse(ids %in% human, "Homo sapiens", "Mus musculus"),
        taxon_id = ifelse(ids %in% human, 9606L, 10090L), stringsAsFactors = FALSE)
}

kit419Workflow <- function(root, format, type, data_type, env = parent.frame()) {
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$config_list <- list(globalParameters = list(workflow_type = type))
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), peptide_qc_dir = file.path(root, "peq"))
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    initializeDIANativeImport(workflow, paths, kit419Session(), format, "iq", data_type = data_type)
    manager <- workflow$state_manager
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    list(workflow = workflow, manager = manager, paths = paths)
}

# The module's import-log step: the import-time counts and the mixed-species flag, from the stored import metadata.
kit419RecordLog <- function(route, format) {
    withDIAStateScope(route$manager, function() {
        finalizeProtImportSetupState(route$workflow, getDIAImportMetadata(route$manager), format, "report", "proteins.fasta",
            9606L, "Homo sapiens", mixedSpeciesFasta = TRUE)
    })
}

# The user confirms the human organism, with the filter ticked or not (the real confirm function).
kit419Confirm <- function(route, filter = TRUE, taxon = 9606L) {
    mapping <- route$mapping
    localData <- list2env(list(organism_distribution = data.frame(organism_name = c("Homo sapiens", "Mus musculus"),
        taxon_id = c(9606L, 10090L), protein_count = as.integer(table(mapping$taxon_id)), percentage = 50,
        stringsAsFactors = FALSE), organism_mapping = mapping, waiting_for_organism_selection = TRUE))
    withDIAStateScope(route$manager, function() confirmProtImportOrganismSelection(selectedTaxon = taxon,
        filterToOrganism = filter, workflowData = route$workflow, localData = localData,
        session = structure(list(), class = "MockShinySession"), updateNumericInput = function(...) NULL,
        updateTextInput = function(...) NULL, showNotification = function(...) NULL, removeModal = function() NULL,
        logInfo = function(...) NULL, complete = function(notify) NULL,
        normalizeUniprot = function(x, remove_isoform = TRUE) x, cleanAcc = identity))
}

# The Data Summary as the module renders it (registerProtImportOutputs, deferred render as in
# test-workflow-gui-memory-lifetimes.R); `owner = TRUE` renders inside the owner's scope.
kit419Summary <- function(route, format, owner = TRUE) {
    displays <- new.env(parent = emptyenv())
    deferred <- function(expr) {
        expr <- substitute(expr)
        frame <- parent.frame()
        function() eval(expr, frame)
    }
    registerProtImportOutputs(displays, route$workflow, list(processing = FALSE), kit419Session(),
        function() format, renderUiFn = deferred, renderDtFn = deferred)
    if (owner) withDIAStateScope(route$manager, function() as.character(displays$data_summary()))
    else as.character(displays$data_summary())
}

kit419Builder <- function(route) {
    withDIAStateScope(route$manager, function() as.character(buildProtImportDataSummaryUi(route$workflow$data_tbl,
        route$workflow$processing_log$setup_import)))
}

# Eight proteins (P00001-P00004 human, P00005-P00008 mouse) in six runs; run KO_3 holds mouse proteins only.
# Spectronaut: 8 x 5 + 4 = 44 rows; after the filter 4 x 5 = 20 rows, 5 runs, 4 proteins.
# DIA-NN: two peptides per protein, 88 rows and 16 peptides; after the filter 40 rows, 5 runs, 4 proteins, 8 peptides.
kit419Route <- function(format, env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    runs <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")
    ids <- sprintf("P%05d", 1:8)
    grid <- expand.grid(protein = ids, run = runs, stringsAsFactors = FALSE)
    grid <- grid[!(grid$run == "KO_3" & grid$protein %in% ids[1:4]), ]
    fasta <- file.path(root, "proteins.fasta")
    writeLines(paste0(">sp|", ids, "|PROT", seq_along(ids), "\nMPEPTIDEK"), fasta)
    report <- file.path(root, "report.tsv")
    if (identical(format, "spectronaut")) {
        utils::write.table(data.frame(PG.ProteinGroups = grid$protein, R.FileName = grid$run,
            PG.Quantity = 1000 + seq_len(nrow(grid)), PG.Qvalue = 0.001), report, sep = "\t", quote = FALSE, row.names = FALSE)
        route <- kit419Workflow(root, "spectronaut", "LFQ", "protein", env)
        read <- function() importSpectronautData(report)
        input <- c(spectronaut_report = report, fasta = fasta)
    } else {
        grid <- rbind(transform(grid, peptide = paste0("PEP_", protein, "_a")), transform(grid, peptide = paste0("PEP_", protein, "_b")))
        utils::write.table(data.frame(Protein.Group = grid$protein, Stripped.Sequence = grid$peptide, Run = grid$run,
            Precursor.Normalised = 1000 + seq_len(nrow(grid)), Precursor.Quantity = 1000 + seq_len(nrow(grid)),
            Q.Value = 0.001, PG.Q.Value = 0.001), report, sep = "\t", quote = FALSE, row.names = FALSE)
        route <- kit419Workflow(root, "diann", "DIA", NULL, env)
        read <- function() importDIANNData(report)
        input <- c(diann_report = report, fasta = fasta)
    }
    withDIAStateScope(route$manager, function() {
        registerDIAInputFiles(route$manager, input)
        applyProtImportResultToWorkflow(route$workflow, suppressMessages(read()), format, fasta,
            logInfo = function(...) NULL, showNotification = function(...) NULL)
        completeDIAInputFiles(route$manager)
    })
    kit419RecordLog(route, format)
    c(route, list(mapping = kit419Mapping(ids, ids[1:4])))
}

test_that("KIT-419 checks 1 and 2: after the filter the summary shows the filtered rows, runs and protein groups", {
    skip_if_not(workflowOwnerCapable())
    route <- kit419Route("spectronaut")
    expect_match(kit419Summary(route, "spectronaut"), "<li>Total rows: 44</li>", fixed = TRUE)
    expect_true(kit419Confirm(route))
    # Gate input (guard): the module's own confirm flagged the filter in the import log.
    expect_true(route$workflow$processing_log$setup_import$mixed_species_selection$filter_applied)
    summary <- kit419Summary(route, "spectronaut")
    expect_match(summary, "<li>Number of protein groups: 4</li>", fixed = TRUE)
    expect_match(summary, "<li>Total rows: 20</li>", fixed = TRUE)
    expect_match(summary, "<li>Number of runs: 5</li>", fixed = TRUE)
    expect_false(grepl("Number of peptides", summary, fixed = TRUE))
})

test_that("KIT-419 check 3: the unfiltered route renders the summary exactly as the builder does from the import log", {
    skip_if_not(workflowOwnerCapable())
    route <- kit419Route("spectronaut")
    expect_true(kit419Confirm(route, filter = FALSE))
    expect_false(route$workflow$processing_log$setup_import$mixed_species_selection$filter_applied)
    summary <- kit419Summary(route, "spectronaut")
    expect_identical(summary, kit419Builder(route))
    expect_match(summary, "<li>Number of protein groups: 8</li>", fixed = TRUE)
    expect_match(summary, "<li>Number of runs: 6</li>", fixed = TRUE)
})

test_that("KIT-419 check 4a: a DIA-NN import shows the filtered peptide count after the filter", {
    skip_if_not(workflowOwnerCapable())
    route <- kit419Route("diann")
    expect_match(kit419Summary(route, "diann"), "<li>Number of peptides: 16</li>", fixed = TRUE)
    expect_true(kit419Confirm(route))
    expect_true(route$workflow$processing_log$setup_import$mixed_species_selection$filter_applied)
    summary <- kit419Summary(route, "diann")
    expect_match(summary, "<li>Number of peptides: 8</li>", fixed = TRUE)
    expect_match(summary, "<li>Number of protein groups: 4</li>", fixed = TRUE)
    expect_match(summary, "<li>Total rows: 40</li>", fixed = TRUE)
})

test_that("KIT-419 check 4b: a Proteome Discoverer PSM import shows no peptide line, before or after the filter", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    imported <- suppressMessages(suppressWarnings(importProteomeDiscovererTMTData(
        kit302WritePsm(kit302PlantedPsms(), tempfile(fileext = ".txt")),
        psm_rollup = list(q_threshold = 0.01, interference_cut = NULL, mapping = NULL))))
    route <- kit419Workflow(root, "pd_tmt", "TMT", NULL)
    withDIAStateScope(route$manager, function() {
        applyProtImportResultToWorkflow(route$workflow, imported, "pd_tmt", NULL, logInfo = function(...) NULL,
            showNotification = function(...) NULL)
    })
    kit419RecordLog(route, "pd_tmt")
    proteins <- getDIAImportMetadata(route$manager)$protein_ids
    route$mapping <- kit419Mapping(unique(proteins), proteins[1])
    expect_false(grepl("Number of peptides", kit419Summary(route, "pd_tmt"), fixed = TRUE))
    expect_true(kit419Confirm(route))
    expect_false(grepl("Number of peptides", kit419Summary(route, "pd_tmt"), fixed = TRUE))
})

test_that("KIT-419 check 5: with no owner active the summary keeps the import-time counts (scope guard, known limitation)", {
    skip_if_not(workflowOwnerCapable())
    route <- kit419Route("spectronaut")
    expect_true(kit419Confirm(route))
    summary <- kit419Summary(route, "spectronaut", owner = FALSE)
    expect_match(summary, "<li>Number of protein groups: 8</li>", fixed = TRUE)
    expect_match(summary, "<li>Total rows: 44</li>", fixed = TRUE)
})

test_that("VAL-1184 D4: the real import log records the form's organism and the real confirmation replaces it in the analysis record", {
    skip_if_not(workflowOwnerCapable())
    route <- kit419Route("spectronaut")
    organism <- function() withDIAStateScope(route$manager, function() buildWorkflowAnalysisRecord(route$manager))$organism
    expect_identical(organism()$taxon_id, "9606")
    expect_identical(organism()$organism_name, "Homo sapiens")
    expect_true(kit419Confirm(route, filter = FALSE, taxon = 10090L))
    expect_identical(organism()$taxon_id, "10090")
    expect_identical(organism()$organism_name, "Mus musculus")
})
