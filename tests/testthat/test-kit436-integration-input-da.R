# KIT-436 stage A: each omic's differential analysis (DA) results as an item of the integration input (an addition inside
# contract v2: `da_<view>.parquet`, the manifest's `differential_analysis` block), written by the proteomics and
# transcriptomics Summary writers, read by the contract's reader, imported by the integration. Synthetic data only.
# Every block opens with an `exists()` / formals expectation so that on the base commit it fails at an assertion.

k436Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

#' The value of `expr` and the classes of the warnings it raised (muffled); output and messages suppressed.
k436Capture <- function(expr) {
    classes <- character()
    value <- NULL
    utils::capture.output(value <- withCallingHandlers(suppressMessages(expr), warning = function(w) {
        classes <<- c(classes, class(w))
        invokeRestart("muffleWarning")
    }))
    list(value = value, warnings = classes)
}

k436Samples <- function() {
    data.frame(Run = paste0("s", 1:6), group = rep(c("A", "B"), each = 3L), tech_rep_group = paste0(rep(c("A", "B"), each = 3L), "_", 1:3),
        stringsAsFactors = FALSE)
}

k436Ids <- function(prefix) paste0(prefix, 1:6)

k436Matrix <- function(ids) {
    values <- matrix(seq(10, by = 0.25, length.out = length(ids) * 6L), length(ids), 6L)
    data.frame(feature_id = ids, stats::setNames(as.data.frame(values), paste0("s", 1:6)), check.names = FALSE, stringsAsFactors = FALSE)
}

k436Source <- function() list(entity_id = strrep("c", 64), sha256 = strrep("d", 64), schema = "dia.da_results.v1",
    state_entity_id = strrep("e", 64))

k436Model <- function() list(model = "limma", formula = "~ 0 + group", treat_lfc = 0, treat_lfc_requested = 0, threshold = 0.05,
    significance_method = "bh", adjustment = "BH")

#' The DA item of one data set: comparison `groupB-groupA`; `NA` p-values on the last feature (not tested).
k436Item <- function(view, ids, model = k436Model(), second = FALSE) {
    n <- length(ids)
    table <- data.frame(feature_id = rev(ids), log2fc = seq(-1, 1, length.out = n), p_value = c(NA, seq(0.001, 0.5, length.out = n - 1L)),
        p_adjusted_bh = c(NA, seq(0.002, 0.6, length.out = n - 1L)), stringsAsFactors = FALSE)
    comparisons <- list(list(id = "groupB-groupA", name = "B_vs_A", expression = "groupB-groupA", table = table))
    if (second) comparisons[[2L]] <- list(id = "groupA-groupB", name = "A_vs_B", expression = "groupA-groupB",
        table = transform(table, log2fc = -log2fc))
    integrationInputDifferential(view, ids, comparisons, k436Source(), model, k436Samples(), "group", "tech_rep_group")
}

k436Write <- function(root, omic, view = omic, differential = NULL, ...) {
    dir <- file.path(root, "integration", omic)
    ids <- k436Ids(toupper(substr(omic, 1L, 1L)))
    manifest <- list(omic_type = omic, workflow = "TEST", matrix_role = "normalised", scale = "log2", correction = NULL,
        source_state = list(name = "kit436"), sample_id_column = "Run", group_column = "group",
        technical_replicate_column = "tech_rep_group", biological_sample_column = "tech_rep_group")
    features <- data.frame(feature_id = ids, display_name = tolower(ids), stringsAsFactors = FALSE)
    args <- list(dir, manifest, k436Samples(), stats::setNames(list(k436Matrix(ids)), view), stats::setNames(list(features), view),
        now = as.POSIXct("2026-12-16 10:00:00", tz = "UTC"), ...)
    if (!is.null(differential)) args$differential <- differential
    do.call(writeIntegrationInput, args)
    dir
}

#' Rewrite a written DA file (and its sha256 in the manifest), and edit the manifest.
k436Tamper <- function(dir, view, mutate = NULL, edit = NULL) {
    manifest_file <- file.path(dir, "integration_input.json")
    manifest <- jsonlite::read_json(manifest_file, simplifyVector = FALSE)
    name <- sprintf("da_%s.parquet", view)
    if (!is.null(mutate)) {
        table <- readIntegrationInputDa(dir, view)
        writeIntegrationInputParquet(mutate(table), file.path(dir, name))
        manifest$files[[name]] <- digest::digest(file = file.path(dir, name), algo = "sha256")
    }
    if (!is.null(edit)) manifest <- edit(manifest)
    jsonlite::write_json(manifest, manifest_file, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = TRUE)
    invisible(dir)
}

test_that("KIT-436 A (criteria 4, 5): without `differential` the folder is the one of today; a folder without the block reads as before", {
    expect_true("differential" %in% names(formals(writeIntegrationInput)))
    expect_true(exists("readIntegrationInputDa", mode = "function"))
    one <- k436Write(withr::local_tempdir(), "proteomics")
    two <- k436Write(withr::local_tempdir(), "proteomics", differential = NULL)
    expect_setequal(list.files(one), c("integration_input.json", "matrix_proteomics.parquet", "features_proteomics.parquet", "samples.parquet"))
    a <- readIntegrationInput(one)
    b <- readIntegrationInput(two)
    expect_identical(a$manifest$files, b$manifest$files)
    expect_false("differential_analysis" %in% names(a$manifest))
    expect_false(any(grepl("^da_", names(a$manifest$files))))
    expect_identical(names(a$views$proteomics), c("features", "rows", "columns", "row_groups", "corrected", "corrected_row_groups"))
    expect_identical(a, b)
})

test_that("KIT-436 A (criterion 1, unit): the item round trip writes the five columns and the block", {
    expect_true(exists("integrationInputDifferential", mode = "function"))
    root <- withr::local_tempdir()
    ids <- k436Ids("P")
    item <- k436Item("proteomics", ids, second = TRUE)
    expect_identical(item$block$status, "current")
    dir <- k436Write(root, "proteomics", differential = item)
    expect_setequal(list.files(dir), c("integration_input.json", "matrix_proteomics.parquet", "features_proteomics.parquet",
        "samples.parquet", "da_proteomics.parquet"))
    input <- readIntegrationInput(dir)
    manifest <- input$manifest
    block <- manifest$differential_analysis
    expect_identical(block$status, "current")
    expect_identical(block$model$model, "limma")
    expect_identical(block$model$formula, "~ 0 + group")
    expect_identical(block$model$significance_method, "bh")
    expect_identical(block$model$adjustment, "BH")
    expect_equal(block$model$threshold, 0.05)
    expect_identical(block$source$schema, "dia.da_results.v1")
    expect_identical(vapply(block$comparisons, function(entry) entry$id, ""), c("groupB-groupA", "groupA-groupB"))
    first <- block$comparisons[[1L]]
    expect_identical(first$name, "B_vs_A")
    expect_equal(unlist(first$weights)[c("A", "B")], c(A = -1, B = 1))
    expect_equal(unlist(first$groups_n)[c("A", "B")], c(A = 3, B = 3))
    expect_identical(as.integer(first$tested), 5L)
    entry <- manifest$views[[1L]]
    expect_identical(entry$da_file, "da_proteomics.parquet")
    expect_identical(as.integer(entry$da_rows), 12L)
    expect_identical(as.integer(entry$da_row_groups), 1L)
    expect_true("da_proteomics.parquet" %in% names(manifest$files))
    expect_identical(input$views$proteomics$differential$sha256, manifest$files[["da_proteomics.parquet"]])
    table <- readIntegrationInputDa(dir, "proteomics", input)
    expect_identical(names(table), c("feature_id", "comparison", "log2fc", "p_value", "p_adjusted_bh"))
    expect_identical(vapply(table, function(column) class(column)[[1L]], ""), c(feature_id = "character", comparison = "character",
        log2fc = "numeric", p_value = "numeric", p_adjusted_bh = "numeric"))
    # the contract's order: the manifest's comparison order, then the features file's order
    expect_identical(unique(table$comparison), c("groupB-groupA", "groupA-groupB"))
    expect_identical(table$feature_id[table$comparison == "groupB-groupA"], ids)
    # values as given, a not-tested feature with missing p-values
    given <- item$tables$proteomics
    expect_equal(table$log2fc, given$log2fc)
    expect_true(is.na(table$p_adjusted_bh[table$feature_id == ids[[6L]] & table$comparison == "groupB-groupA"]))
    expect_true(is.na(table$p_value[table$feature_id == ids[[6L]] & table$comparison == "groupB-groupA"]))
    expect_equal(table$p_adjusted_bh[table$feature_id == ids[[5L]] & table$comparison == "groupB-groupA"], 0.002)
    expect_equal(table$p_value[table$feature_id == ids[[5L]] & table$comparison == "groupB-groupA"], 0.001)
    expect_equal(table$log2fc[table$feature_id == ids[[6L]] & table$comparison == "groupB-groupA"], -1)
})

test_that("KIT-436 A (criterion 3): an item that cannot be written is an `unavailable` block with its reason, the warning, no file", {
    expect_true(exists("integrationInputDifferential", mode = "function"))
    ids <- k436Ids("P")
    table <- data.frame(feature_id = ids, log2fc = 1, p_value = 0.1, p_adjusted_bh = 0.2, stringsAsFactors = FALSE)
    build <- function(table, expression = "groupB-groupA") integrationInputDifferential("proteomics", ids,
        list(list(id = "c", name = "n", expression = expression, table = table)), k436Source(), k436Model(), k436Samples(),
        "group", "tech_rep_group")
    outside <- table
    outside$feature_id[[1L]] <- "ZZ"
    expect_warning(item <- build(outside), class = "integration_input_da_unavailable")
    expect_identical(item$block$status, "unavailable")
    expect_match(item$block$reason, "not in the data set")
    expect_length(item$tables, 0L)
    expect_warning(item <- build(table, "groupB-groupC"), class = "integration_input_da_unavailable")
    expect_match(item$block$reason, "coefficients")
    nobh <- table[c("feature_id", "log2fc", "p_value")]
    expect_warning(item <- build(nobh), class = "integration_input_da_unavailable")
    expect_match(item$block$reason, "Benjamini-Hochberg")
    twice <- rbind(table, table[1L, ])
    expect_warning(item <- build(twice), class = "integration_input_da_unavailable")
    expect_match(item$block$reason, "more than once")
    big <- table
    big$p_adjusted_bh[[2L]] <- 1.5
    expect_warning(item <- build(big), class = "integration_input_da_unavailable")
    expect_match(item$block$reason, "outside 0 to 1")
    # the writer takes the missing item: block without file, the matrices as today
    root <- withr::local_tempdir()
    expect_warning(missing <- integrationInputDifferentialMissing("none", "no differential analysis has been run for this data; run it, then save",
        "proteomics"), class = "integration_input_da_unavailable")
    dir <- k436Write(root, "proteomics", differential = missing)
    expect_false("da_proteomics.parquet" %in% list.files(dir))
    manifest <- readIntegrationInput(dir)$manifest
    expect_identical(manifest$differential_analysis$status, "none")
    expect_match(manifest$differential_analysis$reason, "no differential analysis")
    expect_null(manifest$views[[1L]]$da_file)
})

test_that("KIT-436 A (criterion 6): the reader refuses a wrong column or type, a foreign feature, a repeat, a stray comparison, a p-value outside 0 to 1, wrong counts and a wrong sha256", {
    expect_true(exists("readIntegrationInputDa", mode = "function"))
    item <- k436Item("proteomics", k436Ids("P"), second = TRUE)
    env <- environment()
    fresh <- function() k436Write(withr::local_tempdir(.local_envir = env), "proteomics", differential = item)
    refuse <- function(dir, regexp) expect_error(readIntegrationInput(dir), class = "integration_input_invalid", regexp = regexp)
    dir <- fresh()
    expect_no_error(readIntegrationInput(dir))
    k436Tamper(dir, "proteomics", function(table) stats::setNames(table, c("feature_id", "comparison", "logfc", "p_value", "p_adjusted_bh")))
    refuse(dir, "must have the columns")
    dir <- fresh()
    k436Tamper(dir, "proteomics", function(table) {
        table$log2fc <- as.integer(round(table$log2fc))
        table
    })
    refuse(dir, "must have the columns")
    dir <- fresh()
    k436Tamper(dir, "proteomics", function(table) {
        table$feature_id[[1L]] <- "ZZ"
        table
    })
    refuse(dir, "not the view's")
    dir <- fresh()
    k436Tamper(dir, "proteomics", function(table) {
        table$feature_id[[2L]] <- table$feature_id[[1L]]
        table
    })
    refuse(dir, "twice in one comparison")
    dir <- fresh()
    k436Tamper(dir, "proteomics", function(table) {
        table$comparison[table$comparison == "groupA-groupB"] <- "groupC-groupB"
        table
    })
    refuse(dir, "are not the manifest's")
    dir <- fresh()
    k436Tamper(dir, "proteomics", function(table) {
        table$p_adjusted_bh[[1L]] <- 1.2
        table
    })
    refuse(dir, "outside 0 to 1")
    dir <- fresh()
    k436Tamper(dir, "proteomics", edit = function(manifest) {
        manifest$views[[1L]]$da_rows <- 11L
        manifest
    })
    refuse(dir, "rows its manifest states")
    dir <- fresh()
    k436Tamper(dir, "proteomics", edit = function(manifest) {
        manifest$views[[1L]]$da_row_groups <- 2L
        manifest
    })
    refuse(dir, "row groups its manifest states")
    dir <- fresh()
    file <- file.path(dir, "da_proteomics.parquet")
    bytes <- readBin(file, "raw", file.size(file))
    bytes[[64L]] <- xor(bytes[[64L]], as.raw(1L))
    writeBin(bytes, file)
    refuse(dir, "sha256")
})

test_that("KIT-436 A (criterion 8): the proteomics features hold every member's gene names; the existing columns keep their values", {
    expect_true(exists("protIntegrationInputFeatures", mode = "function"))
    annotation <- data.frame(Entry = c("P11111", "P22222", "P33333"), gene_names = c("ABC1 abcd", "XYZ2", "QRS3:qrs"), stringsAsFactors = FALSE)
    ids <- c("P11111;P22222-2", "P33333", "Q99999;P11111", "Q88888")
    features <- protIntegrationInputFeatures(ids, annotation)
    expect_true("group_gene_names" %in% names(features))
    expect_identical(features$group_gene_names, c("ABC1 abcd;XYZ2", "QRS3:qrs", ";ABC1 abcd", ""))
    # the existing columns, as before
    expect_identical(names(features)[1:4], c("feature_id", "display_name", "uniprot_accession", "gene_names"))
    expect_identical(features$display_name, c("ABC1", "QRS3", "Q99999;P11111", "Q88888"))
    expect_identical(features$uniprot_accession, c("P11111", "P33333", "Q99999", "Q88888"))
    expect_identical(features$gene_names, c("ABC1 abcd", "QRS3:qrs", NA_character_, NA_character_))
    bare <- protIntegrationInputFeatures(ids, NULL)
    expect_identical(bare$group_gene_names, c(";", "", ";", ""))
})

test_that("KIT-436 A (criterion 7): the import commits per omic the block, the sha256 and the table of the store, and the table equals the file", {
    expect_true(exists("openIntegrationInputDa", mode = "function"))
    root <- withr::local_tempdir()
    protein <- k436Write(root, "proteomics", differential = k436Item("proteomics", k436Ids("P")))
    rna <- k436Write(root, "transcriptomics", differential = k436Item("transcriptomics", k436Ids("T"), second = TRUE))
    manager <- newIntegrationStateOwner(file.path(root, "project"))
    withr::defer(closeWorkflowStateOwner(manager))
    importIntegrationInputs(manager, c(protein, rna))
    source <- getWorkflowStateReference(manager, "integration_inputs")
    stored <- withWorkflowStateScope(manager, function() readWorkflowExecutionComponents(manager, source, fields = TRUE))
    for (omic in c("proteomics", "transcriptomics")) {
        dir <- c(proteomics = protein, transcriptomics = rna)[[omic]]
        entry <- stored@inputs[[omic]]$differential_analysis
        expect_identical(entry$status, "current")
        expect_identical(entry$files[[omic]]$sha256, readIntegrationInput(dir)$manifest$files[[paste0("da_", omic, ".parquet")]])
        expect_true(isSavedWorkflowReference(entry$files[[omic]]$table))
        imported <- withWorkflowStateScope(manager, function() materializeWorkflowTable(manager$.context, entry$files[[omic]]$table))
        written <- readIntegrationInputDa(dir, omic)
        expect_identical(nrow(imported), nrow(written))
        expect_equal(as.list(imported[names(written)]), as.list(written))
        # the manifest, with the block, is in the record
        expect_identical(stored@inputs[[omic]]$manifest$differential_analysis$status, "current")
    }
})

test_that("KIT-436 A (criterion 7 guard): the import of folders written without the block commits the entry of today", {
    expect_true(exists("openIntegrationInputDa", mode = "function"))
    root <- withr::local_tempdir()
    protein <- k436Write(root, "proteomics")
    rna <- k436Write(root, "transcriptomics")
    memory <- integrationViewsFromInputs(c(protein, rna))$object
    manager <- newIntegrationStateOwner(file.path(root, "project"))
    withr::defer(closeWorkflowStateOwner(manager))
    importIntegrationInputs(manager, c(protein, rna))
    source <- getWorkflowStateReference(manager, "integration_inputs")
    stored <- withWorkflowStateScope(manager, function() readWorkflowExecutionComponents(manager, source, fields = TRUE))
    expect_identical(stored@inputs, memory@inputs)
    expect_null(stored@inputs$proteomics$differential_analysis)
    # an input with a block of status none adds the status only, no table
    none <- k436Write(root, "proteomics", differential = suppressWarnings(integrationInputDifferentialMissing("none", "none", "proteomics")))
    read <- integrationReadInputs(c(none, rna))
    expect_identical(read$record$proteomics$differential_analysis$status, "none")
    expect_length(read$record$proteomics$differential_analysis$files, 0L)
    expect_null(read$record$transcriptomics$differential_analysis)
})

# ------------------------------------------------------------------------------------------------
# Producers (criteria 1 to 3): the transcriptomics writer on the KIT-040 corpus, the proteomics writer on a small store.
# ------------------------------------------------------------------------------------------------

k436TrxOwner <- function(env = parent.frame()) {
    skipWithoutTrxDeclReference()
    reference <- trxDeclReference("trx_edge_12", env = env)
    fixture <- trxDeclarationsOwner(withr::local_tempdir(.local_envir = env), reference$dir)
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    k436Quiet({
        runTrxReferenceExpressionFilter(fixture$owner, list())
        commitWorkflowOmicsStoreStep(fixture$owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC processing complete")
    })
    fixture
}

#' The Summary's Save on the transcriptomics fixture; the classes of the warnings it raised are returned.
k436TrxSave <- function(fixture, root) {
    paths <- list(source_dir = file.path(root, "scripts", "transcriptomics"), integration_dir = file.path(root, "integration"), base_dir = root)
    dir.create(paths$source_dir, recursive = TRUE, showWarnings = FALSE)
    saved <- NULL
    failure <- NULL
    classes <- character()
    utils::capture.output(withCallingHandlers(suppressMessages(saveWorkflowSummaryParameters(omicGuiConfig("transcriptomics")$summary,
        fixture$workflow, projectDirs = list(transcriptomics = paths), omicType = "transcriptomics", label = "kit436", description = "d",
        notify = function(message, ...) NULL, done = function(value) saved <<- value, failed = function(error) failure <<- error,
        createWorkflowArgsFn = function(...) "study_parameters.txt", writeAnalysisRecordFn = function(...) NULL, catFn = function(...) NULL)),
        warning = function(w) {
            classes <<- c(classes, class(w))
            invokeRestart("muffleWarning")
        }))
    if (!is.null(failure)) stop(failure)
    list(dir = file.path(paths$integration_dir, "transcriptomics"), warnings = classes)
}

test_that("KIT-436 A (criteria 2, 3): transcriptomics writes its DA (tau 0 under a requested cutoff of 1); no DA gives the block `none`", {
    expect_true(exists("trxIntegrationInputDifferential", mode = "function"))
    fixture <- k436TrxOwner()
    owner <- fixture$owner
    root <- withr::local_tempdir()
    ruvs <- k436Quiet(runTrxReferenceRuvs(owner, trxRuvGridParameters(), list()))
    # no DA yet, and RUV applied needs the export: run the export first so that a save writes
    k436Quiet(runTrxReferenceRuviiiExport(owner, "group"))
    none <- k436TrxSave(fixture, root)
    expect_true("integration_input_da_unavailable" %in% none$warnings)
    manifest <- readIntegrationInput(none$dir)$manifest
    expect_identical(manifest$differential_analysis$status, "none")
    expect_false(file.exists(file.path(none$dir, "da_transcriptomics.parquet")))
    expect_true(file.exists(file.path(none$dir, "matrix_transcriptomics.parquet")))
    # the DA, with a requested cutoff of 1
    da <- k436Quiet(runTrxReferenceDaAnalysis(owner, getWorkflowStateReference(owner), list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 1),
        fixture$workflow$contrasts_tbl))
    run <- k436TrxSave(fixture, root)
    expect_false("integration_input_da_unavailable" %in% run$warnings)
    input <- readIntegrationInput(run$dir)
    block <- input$manifest$differential_analysis
    expect_identical(block$status, "current")
    expect_identical(block$source$schema, "trx.da_results.v2")
    expect_identical(block$model$model, "edgeR_QL")
    expect_identical(block$model$significance_method, "bh")
    expect_equal(block$model$treat_lfc, 0)
    expect_equal(block$model$treat_lfc_requested, 1)
    expect_equal(block$model$threshold, 0.05)
    table <- readIntegrationInputDa(run$dir, "transcriptomics", input)
    comparisons <- vapply(block$comparisons, function(entry) entry$id, "")
    expect_setequal(unique(table$comparison), comparisons)
    expect_identical(comparisons, names(da$manifest$results))
    # values equal the DA table's logFC, PValue, FDR
    key <- names(da$manifest$results)[[1L]]
    saved <- hydrateSavedWorkflowEntity(owner$.context$store, da$manifest$results[[key]]$products$da_contrast)$value$assays[[1L]]$table
    mine <- table[table$comparison == key, ]
    at <- match(saved$GeneID, mine$feature_id)
    expect_false(anyNA(at))
    expect_equal(mine$log2fc[at], saved$logFC)
    expect_equal(mine$p_value[at], saved$PValue)
    expect_equal(mine$p_adjusted_bh[at], saved$FDR)
    expect_equal(sum(!is.na(mine$p_adjusted_bh)), as.integer(block$comparisons[[1L]]$tested))
    expect_true(all(vapply(block$comparisons, function(entry) length(entry$weights) >= 1L, logical(1))))
})

test_that("KIT-436 A (criterion 2, second test): transcriptomics under limma-voom writes its DA with tau 0 and BH", {
    fixture <- k436TrxOwner()
    owner <- fixture$owner
    root <- withr::local_tempdir()
    k436Quiet(runTrxReferenceRuvs(owner, trxRuvGridParameters(), list()))
    k436Quiet(runTrxReferenceRuviiiExport(owner, "group"))
    k436Quiet(runTrxReferenceDaAnalysis(owner, getWorkflowStateReference(owner),
        list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, da_test = "limma_voom"), fixture$workflow$contrasts_tbl))
    run <- k436TrxSave(fixture, root)
    expect_false("integration_input_da_unavailable" %in% run$warnings)
    input <- readIntegrationInput(run$dir)
    block <- input$manifest$differential_analysis
    expect_identical(block$status, "current")
    expect_identical(block$model$model, "limma_voom")
    expect_identical(block$model$significance_method, "bh")
    expect_equal(block$model$treat_lfc, 0)
    table <- readIntegrationInputDa(run$dir, "transcriptomics", input)
    expect_gt(nrow(table), 0L)
    expect_true(all(table$p_adjusted_bh >= 0 & table$p_adjusted_bh <= 1, na.rm = TRUE))
})

k436ProtObject <- function() {
    ids <- paste0("P", sprintf("%02d", 1:12))
    withr::with_seed(436001L, {
        level <- stats::rnorm(12L, 22, 2)
        effect <- c(rep(2, 3L), rep(-2, 3L), rep(0, 6L))
        values <- level + cbind(0, 0, 0, effect, effect, effect) + matrix(stats::rnorm(72L, sd = 0.3), 12L)
    })
    colnames(values) <- paste0("S", 1:6)
    design <- data.frame(Run = paste0("S", 1:6), group = rep(c("A", "B"), each = 3L), stringsAsFactors = FALSE)
    methods::new("ProteinQuantitativeData", protein_quant_table = data.frame(uniprot_acc = ids, values, check.names = FALSE, stringsAsFactors = FALSE),
        design_matrix = design, sample_id = "Run", group_id = "group", protein_id_column = "uniprot_acc",
        protein_id_table = data.frame(uniprot_acc = ids, gene_names = paste0("GENE", 1:12), stringsAsFactors = FALSE),
        args = list(globalParameters = list(workflow_type = "DIA", use_limpa = FALSE, report_template = "DIA_report"),
            deAnalysisParameters = list(formula_string = "~ 0 + group")))
}

test_that("KIT-436 A (criteria 1, 3): a classic proteomics store writes its DA with tau equal to the requested cutoff; a store without a DA writes the block `none`", {
    expect_true(exists("protIntegrationInputDifferential", mode = "function"))
    root <- withr::local_tempdir()
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit436-prot", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    paths <- list(source_dir = file.path(root, "source"), results_dir = file.path(root, "results"),
        da_output_dir = file.path(root, "results", "da_proteins"), pathway_dir = file.path(root, "results", "pathway_enrichment"),
        publication_graphs_dir = file.path(root, "publication_graphs"))
    for (path in paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    setDIAStepProvenance(manager, "design_builder")
    manager$saveState("correlation_filtered", k436ProtObject(), list(), "fixture")
    manager$.context$experiment_paths <- paths
    contrasts <- data.frame(contrasts = "groupB-groupA", full_format = "B_vs_A=groupB-groupA", friendly_names = "B_vs_A", stringsAsFactors = FALSE)
    workflow <- list2env(list(state_manager = manager, contrasts_tbl = contrasts, tab_status = list(), qc_params = list(protein_qc = list()),
        config_list = list()))
    out <- file.path(root, "integration", "proteomics", INTEGRATION_INPUT_MANIFEST)
    save <- function() k436Capture(protSummaryIntegrationWrite(workflow, out))
    first <- save()
    expect_identical(first$value, "Saved Integration input")
    expect_true("integration_input_da_unavailable" %in% first$warnings)
    expect_identical(readIntegrationInput(dirname(out))$manifest$differential_analysis$status, "none")
    expect_false(file.exists(file.path(dirname(out), "da_proteomics.parquet")))
    k436Quiet(withDIAStateScope(manager, function() {
        da_data <- new.env(parent = emptyenv())
        da_data$current_s4_object <- getDIAStateReference(manager)
        da_data$contrasts_available <- contrasts$contrasts
        runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0.5), da_data, workflow,
            paths, contrasts = contrasts, publish = FALSE)
    }))
    second <- save()
    expect_false("integration_input_da_unavailable" %in% second$warnings)
    input <- readIntegrationInput(dirname(out))
    block <- input$manifest$differential_analysis
    expect_identical(block$status, "current")
    expect_identical(block$source$schema, "dia.da_results.v1")
    expect_equal(block$model$treat_lfc, 0.5)
    expect_equal(block$model$treat_lfc_requested, 0.5)
    expect_identical(block$model$adjustment, "BH")
    expect_identical(block$model$formula, "~ 0 + group")
    expect_equal(unlist(block$comparisons[[1L]]$weights)[c("A", "B")], c(A = -1, B = 1))
    table <- readIntegrationInputDa(dirname(out), "proteomics", input)
    # VAL-1206 APP-09: the proteomics comparison id is `name=expression`, as the transcriptomics one is (it was the bare expression).
    expect_identical(unique(table$comparison), "B_vs_A=groupB-groupA")
    expect_identical(block$comparisons[[1L]]$id, "B_vs_A=groupB-groupA")
    expect_setequal(table$feature_id, paste0("P", sprintf("%02d", 1:12)))
    expect_true(all(table$p_adjusted_bh >= table$p_value, na.rm = TRUE))
    # the values are the saved DA table's
    result <- withDIAStateScope(manager, function() {
        da <- resolveWorkflowStateValue(manager$.context, manager$.context$snapshot$da_results)
        materializeDIATable(manager$.context, da$results[["groupB-groupA"]]$tables$da_proteins_long,
            c("uniprot_acc", "log2FC", "raw_pvalue", "fdr_value_bh_adjustment"))
    })
    at <- match(result$uniprot_acc, table$feature_id)
    expect_equal(table$log2fc[at], result$log2FC)
    expect_equal(table$p_value[at], result$raw_pvalue)
    expect_equal(table$p_adjusted_bh[at], result$fdr_value_bh_adjustment)
})

test_that("KIT-436 A (criterion 1, limpa route): the model records TREAT as not applied, so tau is 0 and the requested cutoff is kept", {
    expect_true(exists("protIntegrationInputDifferential", mode = "function"))
    ids <- k436Ids("P")
    manifest <- list(schema = "dia.da_results.v1", source = list(entity_id = strrep("e", 64)), protein_id_column = "uniprot_acc",
        contrasts = data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A", full_format = "B_vs_A=groupB-groupA", stringsAsFactors = FALSE),
        results = list(`groupB-groupA` = list(tables = list(da_proteins_long = "reference"), columns = c("uniprot_acc", "log2FC"))),
        parameters = list(formula = "~ 0 + group", qvalue = 0.05, lfc = 0.7, significance_method = "storey"),
        model = list(model = "dpcDE", treat_applied = FALSE, treat_lfc_cutoff_requested = 0.7))
    reference <- list(entity_id = strrep("a", 64), payload = list(sha256 = strrep("b", 64)))
    manager <- list(.context = list(snapshot = list(da_results = reference)))
    testthat::local_mocked_bindings(workflowDaResultStatus = function(manager) "current",
        resolveWorkflowStateValue = function(context, reference) manifest,
        protIntegrationInputDaTable = function(manager, result, id_column) data.frame(feature_id = ids, log2fc = 1, p_value = 0.01,
            p_adjusted_bh = 0.02, stringsAsFactors = FALSE), .package = "MultiScholaR")
    source <- list(matrix = data.frame(feature_id = ids), samples = k436Samples(),
        manifest = list(group_column = "group", biological_sample_column = "tech_rep_group"))
    item <- protIntegrationInputDifferential(manager, source)
    expect_identical(item$block$status, "current")
    expect_equal(item$block$model$treat_lfc, 0)
    expect_equal(item$block$model$treat_lfc_requested, 0.7)
    expect_identical(item$block$model$significance_method, "storey")
    expect_identical(item$block$model$model, "dpcDE")
    expect_identical(item$block$model$adjustment, "BH")
    # a stale or absent DA is the block without a file
    testthat::local_mocked_bindings(workflowDaResultStatus = function(manager) "stale", .package = "MultiScholaR")
    expect_warning(stale <- protIntegrationInputDifferential(manager, source), class = "integration_input_da_unavailable")
    expect_identical(stale$block$status, "stale")
    expect_length(stale$tables, 0L)
})
