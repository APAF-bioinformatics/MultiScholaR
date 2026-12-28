# KIT-359: a saved design folder records the supplied RUV control list and the order in which the user added the groups
# (owner decision D11, 2026-12-14), and reopening restores both. A folder with no recorded order uses the order the groups
# first appear in the file and says so; groups are never sorted. The last test runs the transcriptomics RUV and differential
# kernels under two orders of one design: only the order may differ, not the numbers.

kit359Events <- function(env = parent.frame()) {
    seen <- new.env(parent = emptyenv())
    seen$events <- character()
    testthat::local_mocked_bindings(
        showNotification = function(ui, ..., type = "default", duration = 5, id = NULL) {
            seen$events <- c(seen$events, sprintf("%s: %s", type, paste(as.character(ui), collapse = " ")))
            invisible(NULL)
        },
        removeNotification = function(id, ...) invisible(NULL),
        showModal = function(ui, ...) invisible(NULL),
        removeModal = function(...) invisible(NULL),
        .package = "shiny", .env = env)
    seen
}

# The builder's save of the corpus design, committed as the Save button commits it, with the user's group order and
# (optionally) a supplied control list.
kit359Save <- function(order, controls = NULL) {
    corpus <- module_ci_trx_corpus()
    fixture <- module_ci_trx_fixture_owner(parent.frame())
    module_ci_trx_import(fixture, file.path(corpus, "counts.tsv"))
    config <- omicGuiConfig("transcriptomics")
    design <- utils::read.delim(file.path(corpus, "design_matrix.tab"), stringsAsFactors = FALSE)
    workflow <- fixture$workflow
    results <- buildOmicsDesignSavePayload(design, character(0), shiny::isolate(getWorkflowOmicsBusTables(workflow, "data_tbl")),
        shiny::isolate(workflow$column_mapping), NULL, shiny::isolate(workflow$config_list), "~ 0 + group",
        idKey = config$design$id_mapping_key, unmarkedWithoutColumn = FALSE)
    results$group_levels <- order
    results$excluded_runs <- character(0)
    if (!is.null(controls)) results$ruv_control_list <- controls
    shiny::withReactiveDomain(fixture$session, commitOmicsDesign(workflow, results, fixture$paths$source_dir, config))
    list(folder = fixture$paths$source_dir, corpus = corpus, config = config)
}

kit359Reopen <- function(saved) {
    session <- shiny::MockShinySession$new()
    again <- module_ci_trx_fixture_owner(parent.frame())
    module_ci_trx_import(again, file.path(saved$corpus, "counts.tsv"))
    shiny::withReactiveDomain(session,
        runOmicsDesignImport(again$workflow, again$paths, saved$folder, NULL, saved$config, session))
    again
}

kit359Levels <- function(again) {
    manager <- again$workflow$state_manager
    withWorkflowStateScope(manager, function() readTrxWorkflowState(manager))@args$group_levels
}

test_that("KIT-359: the supplied RUV control list is recorded at save and restored when the folder is reopened", {
    skip_if_not(workflowOwnerCapable())
    seen <- kit359Events()
    saved <- kit359Save(c("RPMI", "Sera"), controls = c("GENE_A", "GENE_B", "GENE_C"))
    expect_identical(readLines(file.path(saved$folder, "ruv_control_list.txt")), c("GENE_A", "GENE_B", "GENE_C"))
    again <- kit359Reopen(saved)
    expect_false(any(grepl("^error", seen$events)), info = paste(seen$events, collapse = " | "))
    expect_identical(shiny::isolate(again$workflow$ruv_control_list), c("GENE_A", "GENE_B", "GENE_C"))
})

test_that("KIT-359: the control list file is written and read as the design records it, and an unreadable one refuses", {
    folder <- tempfile("kit359-list-")
    dir.create(folder)
    expect_null(readOmicsDesignControlList(folder))
    writeOmicsDesignControlList(folder, list(ruv_control_list = c(" A ", "B", "A", "")))
    expect_identical(readOmicsDesignControlList(folder), c("A", "B"))
    # a result without a list field leaves the folder as it is; a cleared list removes the file
    writeOmicsDesignControlList(folder, list(design_matrix = NULL))
    expect_identical(readOmicsDesignControlList(folder), c("A", "B"))
    writeOmicsDesignControlList(folder, list(ruv_control_list = NULL))
    expect_null(readOmicsDesignControlList(folder))
    # a file that exists and holds no identifier is refused in plain words, never read as "no list"
    writeLines(c("", "  "), file.path(folder, "ruv_control_list.txt"))
    expect_error(readOmicsDesignControlList(folder), "cannot be read or is empty", class = "omics_design_refused")
})

test_that("KIT-359 (D11): the order the user added the groups is restored, not first appearance", {
    skip_if_not(workflowOwnerCapable())
    seen <- kit359Events()
    saved <- kit359Save(c("Sera", "RPMI"))
    expect_identical(readOmicsDesignGroupOrder(saved$folder), c("Sera", "RPMI"))
    again <- kit359Reopen(saved)
    expect_false(any(grepl("^error", seen$events)), info = paste(seen$events, collapse = " | "))
    expect_identical(kit359Levels(again), c("Sera", "RPMI"))
    expect_true(any(grepl("order you added them when this design was saved: Sera, RPMI", seen$events, fixed = TRUE)),
        info = paste(seen$events, collapse = " | "))
})

kit359Rewrite <- function(saved, order) {
    manifestFile <- file.path(saved$folder, "manifest.json")
    manifest <- jsonlite::read_json(manifestFile, simplifyVector = TRUE)
    manifest$group_levels <- order
    jsonlite::write_json(manifest, manifestFile, auto_unbox = TRUE, pretty = TRUE)
}

test_that("KIT-359 (D11): a folder saved before the order was recorded uses first appearance and says so", {
    skip_if_not(workflowOwnerCapable())
    seen <- kit359Events()
    saved <- kit359Save(c("Sera", "RPMI"))
    kit359Rewrite(saved, NULL)
    expect_identical(kit359Levels(kit359Reopen(saved)), c("RPMI", "Sera"))
    expect_true(any(grepl("does not record the order in which the groups were added", seen$events, fixed = TRUE)),
        info = paste(seen$events, collapse = " | "))
})

test_that("KIT-359 (D11): a recorded order that does not fit the file uses first appearance and says so", {
    skip_if_not(workflowOwnerCapable())
    seen <- kit359Events()
    saved <- kit359Save(c("Sera", "RPMI"))
    kit359Rewrite(saved, c("Sera", "Other"))
    expect_identical(kit359Levels(kit359Reopen(saved)), c("RPMI", "Sera"))
    expect_true(any(grepl("does not match the groups in the design file", seen$events, fixed = TRUE)),
        info = paste(seen$events, collapse = " | "))
})

test_that("KIT-359 (D11): the group order is the recorded one, else first appearance, and is never sorted", {
    design <- data.frame(Run = paste0("s", 1:6), group = c("WT", "WT", "KO", "KO", "Drug", "Drug"))
    expect_identical(omicsDesignGroupOrder(design)$levels, c("WT", "KO", "Drug"))
    expect_identical(omicsDesignGroupOrder(design)$source, "first_appearance")
    expect_identical(omicsDesignGroupOrder(design, c("Drug", "WT", "KO"))$levels, c("Drug", "WT", "KO"))
    expect_identical(omicsDesignGroupOrder(design, c("Drug", "WT", "KO"))$source, "recorded")
    expect_identical(omicsDesignGroupOrder(design, c("Drug", "WT"))$source, "mismatch")
    expect_identical(omicsDesignGroupOrder(design, c("Drug", "WT"))$levels, c("WT", "KO", "Drug"))
    expect_identical(omicsDesignGroupOrder(design, c("WT", "WT", "KO", "Drug"))$source, "mismatch")
    # unassigned runs are not a group
    design$group[6] <- ""
    expect_identical(omicsDesignGroupOrder(design)$levels, c("WT", "KO", "Drug"))
    # the manifest entry is additive: the existing entries stay
    entry <- omicsDesignGroupOrderEntry(list(group_order = "A"))
    expect_identical(entry, list(group_levels = list("A")))
    expect_identical(omicsDesignGroupOrderEntry(list()), list())
})

# --- the two orders ----------------------------------------------------------------------------------------------------

# Three groups of five runs, a share of genes with a group effect and one unwanted factor orthogonal to the groups.
kit359Data <- function(seed = 359L, genes = 1200L, per_group = 5L) {
    withr::local_seed(seed)
    labels <- c("A", "B", "C")
    group <- rep(labels, each = per_group)
    n <- length(group)
    lambda <- 2^stats::rnorm(genes, 6.5, 2)
    phi <- (0.2 + 1 / sqrt(lambda))^2 * 40 / stats::rchisq(genes, 40)
    effect <- matrix(0, genes, 3L, dimnames = list(NULL, labels))
    effect[seq_len(240L), "B"] <- rep(c(1, -1), length.out = 240L)
    effect[seq(121L, 360L), "C"] <- rep(c(-1, 1), length.out = 240L)
    depth <- stats::rlnorm(n, -0.25^2 / 2, 0.25)
    z <- qr.resid(qr(stats::model.matrix(~ factor(group))), matrix(stats::rnorm(n), n, 1L))
    w <- qr.Q(qr(z)) * sqrt(n - 1)
    alpha <- stats::rnorm(genes) * sqrt(3 * stats::median((phi + 1 / lambda) / log(2)^2))
    mu <- outer(lambda, depth) * 2^(effect[, match(group, labels), drop = FALSE] + outer(alpha, w[, 1L]))
    counts <- matrix(as.double(stats::rnbinom(genes * n, mu = mu, size = 1 / phi)), genes, n)
    runs <- sprintf("%s_%02d", group, stats::ave(seq_len(n), group, FUN = seq_along))
    dimnames(counts) <- list(sprintf("g%05d", seq_len(genes)), runs)
    list(counts = counts, runs = runs, group = group)
}

kit359Run <- function(d, order, k = 2L) {
    design <- data.frame(Run = d$runs, group = factor(d$group, levels = order), stringsAsFactors = FALSE)
    filtered <- trxExpressionFilter(d$counts, design$group)$filtered_counts
    logCpm <- trxTmmLogCpm(filtered, design$group)$log_cpm_tmm
    grid <- trxRuvGrid(filtered, logCpm, design, list(percentage_range = c(10, 20)))
    # the same controls for both orders: the grid's own pick is compared separately
    controls <- rownames(filtered)[seq(401L, 800L)]
    contrasts <- c("B_vs_A = groupB-groupA", "C_vs_A = groupC-groupA", "C_vs_B = groupC-groupB")
    byMethod <- lapply(c(RUVs = "RUVs", RUVg = "RUVg"), function(method) {
        factors <- trxRuvFactors(filtered, logCpm, design, controls, k, method)
        tables <- trxDaContrasts(factors$ruvs_counts, factors$pdata, contrasts)
        lapply(tables, function(one) one$top_table[rownames(filtered), c("logFC", "PValue", "FDR")])
    })
    list(grid_controls = sort(grid$control_genes), grid_k = grid$best$best_k, tables = byMethod)
}

test_that("KIT-359 (D11): the RUV and differential results are the same when the same design is given in two group orders", {
    for (package in c("edgeR", "limma", "RUVSeq", "EDASeq", "ruv")) testthat::skip_if_not_installed(package)
    d <- kit359Data()
    first <- suppressWarnings(suppressMessages(kit359Run(d, c("A", "B", "C"))))
    second <- suppressWarnings(suppressMessages(kit359Run(d, c("C", "A", "B"))))
    # the grid picks the same controls and the same k
    expect_identical(second$grid_controls, first$grid_controls)
    expect_identical(second$grid_k, first$grid_k)
    # the differential tables of every contrast are the same numbers, for both RUV methods
    for (method in names(first$tables)) for (contrast in names(first$tables[[method]])) {
        expect_equal(second$tables[[method]][[contrast]], first$tables[[method]][[contrast]], tolerance = 1e-8,
            info = paste(method, contrast))
    }
})

# --- K359-3: a design-only import leaves the project folder matching the session's control list ---------------------

test_that("KIT-359 (K359-3): a design-only import without a list does not leave an earlier list in the project folder", {
    skip_if_not(workflowOwnerCapable())
    seen <- kit359Events()
    saved <- kit359Save(c("RPMI", "Sera"), controls = c("GENE_A", "GENE_B"))
    expect_true(file.exists(file.path(saved$folder, "ruv_control_list.txt")))
    # A new session whose project folder is the saved one, with no control list on its bus, imports a design file
    # from another folder that records none.
    fresh <- module_ci_trx_fixture_owner()
    module_ci_trx_import(fresh, file.path(saved$corpus, "counts.tsv"))
    expect_length(shiny::isolate(fresh$workflow$ruv_control_list), 0L)
    fresh$paths$source_dir <- saved$folder
    outside <- tempfile("kit359-outside-")
    dir.create(outside)
    file.copy(file.path(saved$corpus, c("design_matrix.tab", "contrast_strings.tab")), outside)
    session <- shiny::MockShinySession$new()
    result <- shiny::withReactiveDomain(session,
        runOmicsDesignOnlyImport(fresh$workflow, fresh$paths, outside, NULL, saved$config, session))
    expect_true(result$ok, info = paste(seen$events, collapse = " | "))
    expect_false(file.exists(file.path(saved$folder, "ruv_control_list.txt")))
    # the later reopen of the project folder restores nothing the session never used
    again <- kit359Reopen(saved)
    expect_length(shiny::isolate(again$workflow$ruv_control_list), 0L)
})

# --- K359-4: the order notice states only what the omic does -----------------------------------------------------------

test_that("KIT-359 (K359-4): the notice for an omic whose plots do not follow the order does not say the order is used", {
    design <- data.frame(Run = paste0("s", 1:4), group = c("WT", "WT", "KO", "KO"))
    recorded <- omicsDesignGroupOrder(design, c("KO", "WT"), used = FALSE)
    expect_identical(recorded$levels, c("KO", "WT"))
    expect_match(recorded$note, "saved with the groups added in this order: KO, WT", fixed = TRUE)
    expect_match(recorded$note, "list the groups alphabetically", fixed = TRUE)
    expect_false(grepl("the order you added them", recorded$note, fixed = TRUE))
    for (notice in c(omicsDesignGroupOrder(design, NULL, used = FALSE)$note,
        omicsDesignGroupOrder(design, c("KO", "Other"), used = FALSE)$note)) {
        expect_false(grepl("are in the order", notice, fixed = TRUE))
        expect_match(notice, "list the groups alphabetically", fixed = TRUE)
    }
})

# --- K359-6: proteomics save, load and commit --------------------------------------------------------------------------

kit359ProtFolder <- function(env = parent.frame()) {
    testthat::local_mocked_bindings(
        writeDIADesignTable = function(manager, reference, path, ...) {
            utils::write.table(reference, file = path, sep = "\t", row.names = FALSE, quote = FALSE)
        },
        .env = env)
    folder <- tempfile("kit359-prot-saved-")
    dir.create(folder)
    runs <- c("WT_1", "WT_2", "KO_1", "KO_2")
    data <- data.frame(Protein.Ids = rep(c("P1", "P2"), each = 4L), Run = rep(runs, 2L), stringsAsFactors = FALSE)
    data$Intensity <- c(10, 11, 20, 21, 30, 31, 40, 41)
    design <- data.frame(Run = runs, group = rep(c("WT", "KO"), each = 2L), replicates = rep(1:2, 2L),
        stringsAsFactors = FALSE)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$state_manager$setWorkflowType("LFQ")
    workflow$config_list <- ini::read.ini(system.file("config", "config.ini", package = "MultiScholaR"))
    results <- list(design_matrix = design, data_reference = data, group_order = c("KO", "WT"),
        ruv_control_list = c("P1", "P2"),
        contrasts_tbl = data.frame(contrasts = "groupKO-groupWT", stringsAsFactors = FALSE))
    suppressMessages(persistProtDesignBuilderArtifacts(results, workflow, folder))
    folder
}

kit359ProtLoad <- function(folder, notes) {
    source_dir <- tempfile("kit359-prot-fresh-")
    dir.create(source_dir)
    file.copy(system.file("config", "config.ini", package = "MultiScholaR"), file.path(source_dir, "config.ini"))
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$column_mapping <- NULL
    artifacts <- suppressMessages(loadProtDesignImportedConfigAndTables(workflow, list(source_dir = source_dir),
        file.path(folder, "design_matrix.tab"), file.path(folder, "data_cln.tab"), file.path(folder, "contrast_strings.tab"),
        readConfig = function(file) readConfigFile(file, create_workers = FALSE),
        showNotification = function(ui, ...) notes$text <- c(notes$text, as.character(ui))))
    list(workflow = workflow, artifacts = artifacts, source_dir = source_dir)
}

test_that("KIT-359 (K359-6): proteomics records the control list and the order at save and restores the list on reopen", {
    folder <- kit359ProtFolder()
    expect_identical(readLines(file.path(folder, "ruv_control_list.txt")), c("P1", "P2"))
    expect_identical(readOmicsDesignGroupOrder(folder), c("KO", "WT"))
    notes <- new.env(parent = emptyenv())
    notes$text <- character()
    loaded <- kit359ProtLoad(folder, notes)
    expect_identical(loaded$artifacts$importedControlList, c("P1", "P2"))
    expect_identical(loaded$artifacts$importedGroupOrder, c("KO", "WT"))
    # the notice records the order and does not claim that proteomics uses it
    expect_match(notes$text, "saved with the groups added in this order: KO, WT", fixed = TRUE)
    expect_false(any(grepl("the order you added them", notes$text, fixed = TRUE)))
    # the commit puts the list on the bus
    testthat::local_mocked_bindings(
        recordDIAWorkflowInputs = function(...) invisible(NULL),
        rememberOmicsDesignCommit = function(...) invisible(NULL),
        notifyProtDesignLog2Counts = function(...) invisible(NULL),
        noteOmicsDesignOtherFolderData = function(...) invisible(NULL))
    session <- new.env(parent = emptyenv())
    suppressMessages(runProtDesignImportConfirmationFlowNow(loaded$workflow, list(source_dir = loaded$source_dir),
        list(importPath = folder, fastaPath = NULL, designFile = file.path(folder, "design_matrix.tab")),
        loaded$artifacts, 9606L, "Homo sapiens", session, NULL, "done", "importing_design",
        hydrateFastaSidecar = function(...) invisible(NULL), hydrateUniprotSidecar = function(...) invisible(NULL),
        initializeWorkflowState = function(...) "LFQ", buildStateCheckpointFn = function(...) "protein_s4_initial",
        completePostCheckpointFn = function(...) invisible(NULL)))
    expect_identical(loaded$workflow$ruv_control_list, c("P1", "P2"))
})
