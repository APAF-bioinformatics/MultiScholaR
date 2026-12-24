# KIT-138 (the integration shell and its Import tab) and KIT-139 (its Sample Matching tab). The scanned project is the
# KIT-137 tier-1 corpus copied into `<project>/integration/<omic>/` (four omics, six data sets, twenty biological
# samples, KO_7 absent from metabolomics; the lipidomics, metabolomics and transcriptomics runs two per sample), and,
# for the internal standards, the few-samples note and the refusals, two small inputs written by the contract's writer
# in the form of test-integration-model.R. Expected counts are read from the corpus files themselves, not from the
# code under test. The whole surface is behind `MultiScholaR.integration_gui` (on unless set FALSE, since KIT-240).

intGuiCorpus <- function() normalizePath(testthat::test_path("..", "testdata", "integration", "corpus"), mustWork = FALSE)
intGuiOmics <- c("lipidomics", "metabolomics", "proteomics", "transcriptomics")

intGuiPaths <- function(root) {
    paths <- list(base_dir = root, integration_dir = file.path(root, "integration"),
        source_dir = file.path(root, "scripts", "integration"), results_dir = file.path(root, "results", "integration"),
        multiomic_inputs_dir = file.path(root, "results", "integration", "multiomic_inputs"))
    dir.create(paths$integration_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(paths$source_dir, recursive = TRUE, showWarnings = FALSE)
    paths
}

# A project whose integration folder holds the corpus's inputs for `omics`.
intGuiProject <- function(omics = intGuiOmics, .local_envir = parent.frame()) {
    testthat::skip_if_not(dir.exists(intGuiCorpus()), "the tier-1 corpus is not present")
    root <- withr::local_tempdir(.local_envir = .local_envir)
    paths <- intGuiPaths(root)
    for (omic in omics) {
        dir <- file.path(paths$integration_dir, omic)
        dir.create(dir)
        stopifnot(all(file.copy(list.files(file.path(intGuiCorpus(), omic), full.names = TRUE), dir)))
    }
    list(root = root, paths = paths)
}

# The corpus as read without the code under test: per data set its features and runs, per omic its biological samples.
intGuiCorpusCounts <- function() {
    views <- list()
    samples <- list()
    for (omic in intGuiOmics) {
        manifest <- jsonlite::read_json(file.path(intGuiCorpus(), omic, "integration_input.json"))
        design <- as.data.frame(arrow::read_parquet(file.path(intGuiCorpus(), omic, "samples.parquet")))
        samples[[omic]] <- design[[manifest$biological_sample_column]]
        for (view in manifest$views) {
            matrix <- as.data.frame(arrow::read_parquet(file.path(intGuiCorpus(), omic, view$matrix_file)))
            views[[view$name]] <- data.frame(view = view$name, omic = omic, features = nrow(matrix),
                runs = ncol(matrix) - 1L, stringsAsFactors = FALSE)
        }
    }
    list(views = do.call(rbind, views), samples = samples)
}

# Two small inputs (test-integration-model.R's form): proteomics one run per biological sample (A_1..A_3, B_1, B_2; P4
# observed once), lipidomics two runs per biological sample (A_3 absent; ITSD1 an internal standard).
intGuiInput <- function(root, omic, views, samples, standards = list()) {
    matrices <- lapply(views, function(m) data.frame(feature_id = rownames(m), m, check.names = FALSE,
        stringsAsFactors = FALSE))
    features <- lapply(stats::setNames(names(views), names(views)), function(view) {
        table <- data.frame(feature_id = rownames(views[[view]]), display_name = tolower(rownames(views[[view]])),
            stringsAsFactors = FALSE)
        if (!is.null(standards[[view]])) table$is_internal_standard <- standards[[view]]
        table
    })
    manifest <- list(omic_type = omic, workflow = "TEST", matrix_role = "normalised", scale = "log2", correction = NULL,
        source_state = list(name = "kit138-test"), sample_id_column = "Run", group_column = "group",
        technical_replicate_column = "tech_rep_group", biological_sample_column = "tech_rep_group")
    dir <- file.path(root, "integration", omic)
    writeIntegrationInput(dir, manifest, samples, matrices, features)
    dir
}

intGuiSamples <- function(runs, biological) {
    data.frame(Run = runs, group = sub("_.*$", "", biological), replicates = as.integer(sub("^.*_", "", biological)),
        tech_rep_group = biological, stringsAsFactors = FALSE)
}

intGuiSmallProject <- function(lipid_biological = c("A_1", "A_1", "A_2", "A_2", "B_1", "B_1", "B_2", "B_2"),
    shift = 0, .local_envir = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = .local_envir)
    paths <- intGuiPaths(root)
    biological <- c("A_1", "A_2", "A_3", "B_1", "B_2")
    runs <- paste0("p", seq_along(biological))
    values <- rbind(P1 = c(10, 11, 12, 13, 14), P2 = c(5, 7, 6, 9, 8), P3 = c(1, 1.5, 2, 2.5, 3.5),
        P4 = c(NA, NA, 4, NA, NA)) + shift
    colnames(values) <- runs
    intGuiInput(root, "proteomics", list(proteomics = values), intGuiSamples(runs, biological))
    runs <- paste0("l", seq_along(lipid_biological))
    values <- rbind(L1 = c(20, 22, 21, 23, 25, 27, 26, 28), L2 = c(3, NA, 4, 5, 6, 7, NA, NA),
        ITSD1 = c(15, 15, 15, 15, 15, 15, 15, 15))
    colnames(values) <- runs
    intGuiInput(root, "lipidomics", list(lipidomics_LCMS_Pos = values), intGuiSamples(runs, lipid_biological),
        standards = list(lipidomics_LCMS_Pos = c(FALSE, FALSE, TRUE)))
    list(root = root, paths = paths)
}

intGuiBus <- function() {
    do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))
}

# An import committed on a store outside the app (the Sample Matching tab's starting point).
intGuiImported <- function(paths, views = NULL, .local_envir = parent.frame()) {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    manager <- newIntegrationStateOwner(file.path(paths$source_dir, "store"))
    withr::defer(closeWorkflowStateOwner(manager), envir = .local_envir)
    scan <- integrationScanProject(paths$integration_dir)
    request <- integrationImportRequest(scan, views %||% scan$views$view)
    bus <- intGuiBus()
    shiny::isolate({
        bus$state_manager <- manager
        bus$integration_import <- integrationCommitImport(manager, request)
        status <- bus$tab_status
        status$integration_import <- "complete"
        status$integration_alignment <- "pending"
        bus$tab_status <- status
    })
    bus
}

intGuiHtml <- function(tag) as.character(htmltools::renderTags(tag)$html)

# ------------------------------------------------------------------------------------------------
# KIT-138: the gate, the shell, the home page.
# ------------------------------------------------------------------------------------------------

# KIT-240 (T2): the tabs are on unless the option is set FALSE; set FALSE, the page is as before KIT-138.


# ------------------------------------------------------------------------------------------------
# KIT-138: the Import tab.
# ------------------------------------------------------------------------------------------------





# ------------------------------------------------------------------------------------------------
# KIT-139: the Sample Matching tab.
# ------------------------------------------------------------------------------------------------




# ------------------------------------------------------------------------------------------------
# KIT-140: the Model tab and the refusals in plain words. Training uses a stand-in trainer (MOFA2 is absent here);
# the real training through the tab is test-integration-model-tab-mofa.R on the MOFA2 lane.
# ------------------------------------------------------------------------------------------------

# A stand-in for `integrationTrainMofa` (test-integration-model.R's form) that records the options it was given.
intGuiTrainer <- function(seen = NULL) {
    function(views, options) {
        if (!is.null(seen)) seen$options <- options
        samples <- colnames(views[[1L]])
        k <- options$num_factors
        labels <- paste0("Factor", seq_len(k))
        list(factors = matrix(seq_len(length(samples) * k) / 10, length(samples), k, dimnames = list(samples, labels)),
            weights = lapply(views, function(v) matrix(0.5, nrow(v), k, dimnames = list(rownames(v), labels))),
            r2_per_factor = matrix(1, k, length(views), dimnames = list(labels, names(views))),
            r2_total = stats::setNames(seq_along(views) + 0.25, names(views)), elbo = c(-20, -10, NaN), iterations = 2L,
            options = options, versions = list(MOFA2 = "stand-in"), messages = character(),
            model_file = list(bytes = as.raw(1:3), sha256 = strrep("a", 64L), size = 3))
    }
}

intGuiAvailable <- function() list(available = TRUE, reason = NA_character_)
intGuiNoProgress <- function(message, value, expr) force(expr)

# An import with its sample table confirmed through the Sample Matching tab.
intGuiConfirmed <- function(paths, .local_envir = parent.frame()) {
    bus <- intGuiImported(paths, .local_envir = .local_envir)
    shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = paths), {
        session$setInputs(confirm = 1)
    })
    stopifnot(!is.null(shiny::isolate(bus$integration_alignment)))
    bus
}

# The same import on a store of its own, for the model step called directly.
intGuiDirectStore <- function(paths, views, .local_envir = parent.frame()) {
    manager <- newIntegrationStateOwner(file.path(paths$source_dir, paste0("direct-", basename(tempfile()))))
    withr::defer(closeWorkflowStateOwner(manager), envir = .local_envir)
    integrationCommitImport(manager, integrationImportRequest(integrationScanProject(paths$integration_dir), views))
    manager
}

intGuiModelFields <- c("factors", "variance_explained", "variance_total", "elbo", "samples", "view_summary",
    "shared_samples", "notes", "options")

# KIT-148: two model products of the same model in two stores: the inline tables identical, each data set's weights and
# aligned values read from its own store identical, the model file's checksum identical.
intGuiExpectSameModel <- function(manager, value, direct_manager, direct) {
    for (name in intGuiModelFields) expect_identical(value[[name]], direct[[name]], info = name)
    expect_identical(names(value$weights), names(direct$weights))
    for (kind in c("weights", "aligned_values")) for (view in names(value$weights)) {
        expect_identical(integrationModelViewTable(manager, value, kind, view),
            integrationModelViewTable(direct_manager, direct, kind, view), info = paste(kind, view))
    }
    expect_identical(value$model_file[c("sha256", "size", "media_type")], direct$model_file[c("sha256", "size", "media_type")])
}








# KIT-239 (INT-28): after training, the Model tab points to the limitations on the Results tab (the pointer read from
# the wording table; on a tree without it this test fails at its first assertion).

# UX review G1-12: one omic lacks a sample and numbered its runs in order, so later rows join two different samples.

# UX review G1-37: a second import over a confirmed table asks first; "Keep the current integration" changes nothing.

# UX review G2-11: a sample table that is not UTF-8, and a design file that cannot be written, keep the session.

# UX review G2-28: a refused enrichment shows its own sentence, not the general one.

# UX review G3-32: an omic saved after the page was first opened is listed when the page is opened again.

# UX review G3-33: a finished integration leaves no step looking unfinished, and the steps carry the tabs' names.

# UX review G3-42: the test names under the searchable tables are attributes, not text on the page.

# UX review G5-20: result boxes are announced, refusals are alerts, figures have words, the green box can be read.

# Audit of the integration repairs, B1 and M2: accented sample names reach the confirmation in every encoding read.

# Audit M1 and N4: run numbers that differ are not a doubt; a group spelled two ways is.

# Audit N1: the design and the match are written together or not at all.

# Audit N2 and N5: the question names a model only when there is one, and its "Import again" turns the button off.

# Audit of the integration repairs, B1 and M2: accented sample names reach the confirmation in every encoding read.
test_that("UX audit B1 M2: an accented sample table is confirmed from UTF-8, Windows-1252 and UTF-16; a guess is shown", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    texts <- integrationGuiTexts()
    accented <- "Jos\u00e9_1"
    for (encoding in c("UTF-8", "windows-1252", "UTF-16LE")) {
        project <- intGuiProject()
        bus <- intGuiImported(project$paths)
        table <- integrationSampleMatchTemplate(integrationImportedObject(shiny::isolate(bus$state_manager), "inputs"))
        table$biological_sample <- sub("^KO", "Jos\u00e9", table$biological_sample)
        text <- paste0(paste(c(paste(names(table), collapse = "\t"), do.call(paste, c(table, sep = "\t"))), collapse = "\n"), "\n")
        upload <- file.path(project$root, "accented.txt")
        bytes <- iconv(text, "UTF-8", encoding, toRaw = TRUE)[[1L]]
        writeBin(c(if (encoding == "UTF-16LE") as.raw(c(255, 254)), bytes), upload)
        shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = project$paths), {
            session$flushReact()
            session$setInputs(match_upload = data.frame(name = "accented.txt", size = file.size(upload), type = "text/plain",
                datapath = upload, stringsAsFactors = FALSE))
            shown <- gsub("&#39;", "'", output$match_status$html)
            expect_match(shown, sprintf(texts[["match_unconfirmed"]], texts[["confirm_button"]]), fixed = TRUE, info = encoding)
            expect_identical(grepl("not Unicode", shown, fixed = TRUE), encoding == "windows-1252", info = encoding)
            if (encoding == "windows-1252") expect_match(shown, accented, fixed = TRUE)
            session$setInputs(confirm = 1)
            expect_true(accented %in% bus$integration_alignment$samples$biological_sample, info = encoding)
            expect_false(grepl("not confirmed yet", output$match_status$html, fixed = TRUE), info = encoding)
        })
    }
})

# Audit M1 and N4: run numbers that differ are not a doubt; a group spelled two ways is.
test_that("UX audit M1 N4: run-order numbers raise no warning, and a differently spelled group is named", {
    texts <- integrationGuiTexts()
    samples <- data.frame(biological_sample = c("KO_1", "KO_2", "ko_1", "ko_2"), group = c("KO", "KO", "ko", "ko"),
        protein_runs = c("p_KO_1_003", "p_KO_2_001", "", ""), lipid_runs = c("l_KO_1_001", "l_KO_2_003", "r1", "r2"),
        stringsAsFactors = FALSE)
    preview <- list(aligned = list(samples = samples), views = c("protein", "lipid"),
        replicates = data.frame(view = c("protein", "lipid"), omic = c("proteomics", "lipidomics")))
    checks <- integrationPairingChecks(preview, texts)
    expect_null(checks$numbers)
    expect_identical(checks$spelled, "KO, ko")
    html <- as.character(integrationPairingWarningsUi(preview, texts))
    expect_match(html, "differ only in capitals", fixed = TRUE)
    expect_match(texts[["align_pairing"]], "cannot detect every wrong pairing", fixed = TRUE)
})

# Audit N1: the design and the match are written together or not at all.
test_that("UX audit N1: when the match file cannot be replaced the earlier design file stays", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intGuiProject()
    bus <- intGuiImported(project$paths)
    dir <- project$paths$multiomic_inputs_dir
    table <- integrationSampleMatchTemplate(integrationImportedObject(shiny::isolate(bus$state_manager), "inputs"))
    table$biological_sample <- sub("^KO", "CASE", table$biological_sample)
    upload <- file.path(project$root, "edited.tsv")
    utils::write.table(table, upload, sep = "\t", quote = FALSE, row.names = FALSE)
    shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = project$paths), {
        session$flushReact()
        session$setInputs(confirm = 1)
        before <- readLines(file.path(dir, "integration_design.tsv"))
        session$setInputs(match_upload = data.frame(name = "edited.tsv", size = file.size(upload), type = "text/plain",
            datapath = upload, stringsAsFactors = FALSE))
        blocked <- file.path(dir, "integration_sample_match.tsv")
        dir.create(blocked)
        session$setInputs(confirm = 2)
        expect_match(output$confirm_status$html, "integration_sample_match.tsv", fixed = TRUE)
        expect_identical(readLines(file.path(dir, "integration_design.tsv")), before)
        expect_null(bus$integration_alignment)
        unlink(blocked, recursive = TRUE)
        session$setInputs(confirm = 3)
        expect_true(file.exists(blocked))
        expect_false(identical(readLines(file.path(dir, "integration_design.tsv")), before))
        expect_length(list.files(dir, "^[.]writing", all.files = TRUE), 0L)
    })
})

# Audit N2 and N5: the question names a model only when there is one, and its "Import again" turns the button off.
test_that("UX audit N2 N5: without a model the question names none, and accepting it turns Import off", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intGuiProject()
    bus <- intGuiConfirmed(project$paths)
    asked <- new.env(parent = emptyenv())
    testthat::local_mocked_bindings(showModal = function(ui, ...) asked$dialog <- as.character(ui), .package = "shiny")
    shiny::testServer(mod_integration_import_server, args = list(workflow_data = bus, paths = project$paths), {
        session$flushReact()
        session$setInputs(views = bus$integration_scan$views$view, import = 1)
    })
    expect_false(grepl("model", asked$dialog, fixed = TRUE))
    expect_match(asked$dialog, "b.disabled = true", fixed = TRUE)
})
