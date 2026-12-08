# KIT-334 (VAL-821): no RUV is the default DA fit in every omic; every RUV option stays offered; transcriptomics RUVs takes empirical
# negative controls; a record made before replays with the RUV setting it used.

kit334Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

test_that("KIT-334 T1: every omic and route pre-selects `none`, whatever the technical replicates, and still offers every design", {
    withr::local_options(list(MultiScholaR.ruv_design_panel = NULL))
    tables <- list(lipidomics = omicNormRuvRunTable("lipidomics"), metabolomics = omicNormRuvRunTable("metabolomics"),
        proteomics = omicNormRuvRunTable("proteomics", "LFQ"), dia_limpa = omicNormRuvRunTable("proteomics", "DIA_LIMPA"),
        transcriptomics = omicNormRuvRunTable("transcriptomics"))
    for (name in names(tables)) {
        table <- tables[[name]]
        ids <- vapply(table$options, `[[`, "", "id")
        expect_identical(table$selected, "none", info = name)
        for (technical in c(FALSE, TRUE)) expect_identical(omicNormRuvMarkTable(table, technical = technical)$selected, "none", info = name)
        expect_true(all(c("groups_all_features", "supplied_controls", "first_pass_nulls", "legacy", "none") %in% ids), info = name)
        expect_identical(table$recommended, "groups_all_features", info = name)
        # a supplied control list still selects the design that list is for
        expect_identical(omicNormRuvMarkTable(table, technical = FALSE, controls = TRUE)$selected, "supplied_controls", info = name)
    }
    uis <- list(prot = mod_prot_norm_ui("norm"), lipid = mod_lipid_norm_ui("norm"), metab = mod_metab_norm_ui("norm"),
        trx = mod_omic_norm_ui("norm", omicGuiConfig("transcriptomics")$norm))
    for (name in names(uis)) {
        expect_identical(omicsUiInputDefaults(uis[[name]])[["norm-ruv_design"]], "none", info = name)
        # the app says so (draft wording)
        expect_match(as.character(htmltools::renderTags(uis[[name]])$html), "By default no RUV is applied", fixed = TRUE, info = name)
    }
})

test_that("KIT-334 T2: the result of a run with no RUV says that no RUV was applied and that RUV is available", {
    design <- omicGuiConfig("proteomics")$norm$ruv_design
    table <- design$tables[[1L]]
    html <- as.character(omicNormRuvResultTags(omicNormRuvDesignResult("none", NA, NA, NA, list()), omicNormRuvPresets(design), table$texts))
    expect_match(html, "No RUV was applied", fixed = TRUE)
    expect_match(html, "RUV is available", fixed = TRUE)
})

kit334TrxData <- function(genes = 400L, per_group = 6L, seed = 334L) {
    withr::local_seed(seed)
    group <- factor(rep(c("A", "B"), each = per_group))
    n <- length(group)
    de <- seq_len(round(0.2 * genes))
    mu <- matrix(500, genes, n)
    mu[de, group == "B"] <- 500 * 4
    counts <- matrix(as.double(stats::rnbinom(genes * n, mu = mu, size = 20)), genes, n)
    dimnames(counts) <- list(sprintf("g%04d", seq_len(genes)), sprintf("R%02d", seq_len(n)))
    list(counts = counts, design = data.frame(Run = colnames(counts), group = group, stringsAsFactors = FALSE), de = rownames(counts)[de])
}

test_that("KIT-334 T3: transcriptomics groups_all_features takes the genes that changed least as controls; the earlier rule is the marker's", {
    skip_if_not_installed("edgeR")
    d <- kit334TrxData()
    for (design in c("groups_all_features", "groups_all_features_batch")) {
        current <- kit334Quiet(trxRuvDesignControls(d$counts, d$design, design))
        expect_identical(current$control_rule, RUV_FIRST_PASS_RULE, info = design)
        expect_identical(current$method, "RUVs", info = design)
        expect_length(current$control_genes, nrow(d$counts) - ceiling(0.25 * nrow(d$counts)))
        expect_lt(sum(current$control_genes %in% d$de), 0.25 * length(d$de))
        earlier <- withr::with_options(list(MultiScholaR.trx_ruv_empirical_controls = "all_features"),
            kit334Quiet(trxRuvDesignControls(d$counts, d$design, design)))
        expect_identical(earlier$control_rule, "all_features", info = design)
        expect_identical(earlier$control_genes, rownames(d$counts), info = design)
        expect_identical(earlier$method, "RUVs", info = design)
    }
    # the same set as the first-pass design at the omic's default share (0.75, no floor); that design is unchanged
    explicit <- kit334Quiet(trxRuvDesignControls(d$counts, d$design, "first_pass_nulls", first_pass_share = 0.75, first_pass_min = 0L))
    expect_identical(explicit$control_genes, kit334Quiet(trxRuvDesignControls(d$counts, d$design, "groups_all_features"))$control_genes)
    expect_identical(kit334Quiet(trxRuvDesignControls(d$counts, d$design, "none"))$control_genes, character())
})

test_that("KIT-334 T4: the empirical-controls rule is a replay marker: a step recorded without it replays with every gene", {
    marker <- workflowReplayRuleMarkers$trx_ruv_empirical_controls
    expect_identical(c(marker$current, marker$earlier), c("least_changed", "all_features"))
    expect_identical(workflowReplayRule(list(parameters = list()), "trx_ruv_empirical_controls"), "all_features")
    entry <- list(name = "trx_ruv_empirical_controls", source = "fixed", value = encodeWorkflowRecordValue("least_changed"))
    expect_identical(workflowReplayRule(list(parameters = list(entry)), "trx_ruv_empirical_controls"), "least_changed")
    declaration <- trxRuvGridOperation(omicsDeclarationBindings()[["transcriptomics"]], "declared")
    expect_identical(declaration$fixed$trx_ruv_empirical_controls, "least_changed")
    expect_identical(workflowReplayRuleOptions(list(parameters = list()), declaration)[["MultiScholaR.trx_ruv_empirical_controls"]], "all_features")
    expect_identical(workflowReplayRuleOptions(list(parameters = list(entry)), declaration)[["MultiScholaR.trx_ruv_empirical_controls"]],
        "least_changed")
    # the record's words for the design that took the least changed genes
    expect_match(omicGuiRuvRecordTexts()[["design_groups_all_features_empirical"]], "changed least", fixed = TRUE)
})

# Replay of a record made before the change (RUV on): the same journey as test-kit313-replay-091-records.R, with a RUV design chosen
# explicitly, as every record made by the app holds one. The replay takes the design from the record, not from the app's default.
kit334Object <- function(omic, seed = 334L) {
    set.seed(seed)
    design <- data.frame(Sample_ID = sprintf("S%02d", 1:12), group = rep(c("A", "B"), each = 6L), stringsAsFactors = FALSE)
    f <- stats::residuals(stats::lm(stats::rnorm(12L) ~ factor(design$group)))
    f <- f / sqrt(mean(f^2))
    p <- 60L
    tables <- lapply(c(pos = "pos", neg = "neg"), function(assay) {
        effect <- c(rep(1, 6L), rep(-1, 6L), rep(0, p - 12L))
        y <- stats::rnorm(p, 20, 2) + outer(effect, as.numeric(design$group == "B")) + outer(stats::rnorm(p, sd = 0.6), f) +
            matrix(stats::rnorm(p * 12L, sd = 0.5), p)
        dimnames(y) <- list(sprintf("%s_f%03d", assay, seq_len(p)), design$Sample_ID)
        table <- tibble::as_tibble(as.data.frame(y, check.names = FALSE))
        table <- tibble::add_column(table, database_identifier = rownames(y), .before = 1L)
        tibble::add_column(table, name = rownames(y), .after = 1L)
    })
    methods::new("LipidomicsAssayData", lipid_data = tables, lipid_id_column = "database_identifier", annotation_id_column = "name",
        design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
}

test_that("KIT-334 T5: a record made with RUV on replays with that RUV setting, not the new default (lipidomics, groups_all_features)", {
    skip_if_not_installed("ruv")
    binding <- omicsDeclarationBindings()[["lipidomics"]]
    object <- kit334Object("lipidomics")
    fixture <- lipidDeclarationsOwner(withr::local_tempdir(), object = object)
    withr::defer(closeDIAStateAdapter(fixture$owner))
    parameters <- list(ruv_design = "groups_all_features", ruv_grouping_variable = "group", ruv_k = 1L, ruv_k_rule = "user", ruv_k_seed = NULL)
    kit334Quiet(runWorkflowOmicsReferenceRuv(binding, fixture$owner, parameters, fixture$workflow$config_list))
    preconditions <- unlist(fixture$owner$.context$snapshot$state_history)[1:2]
    json <- file.path(withr::local_tempdir(), "analysis_record.json")
    writeWorkflowAnalysisRecord(fixture$owner, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    harness <- new.env(parent = globalenv())
    sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), harness)
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    copy <- withr::local_tempdir()
    stopifnot(system2("cp", c("-a", file.path(fixture$source_dir, "."), copy)) == 0L)
    store_root <- dirname(dirname(list.files(fixture$source_dir, "^store[.]json$", recursive = TRUE, all.files = TRUE, full.names = TRUE)[[1L]]))
    copy_root <- file.path(copy, substring(store_root, nchar(fixture$source_dir) + 2L))
    prepared <- harness$kitPrepareReplayProject(copy_root, preconditions, api)
    files <- list.files(fixture$source_dir, recursive = TRUE, full.names = TRUE)
    inputs <- Filter(function(input) is.character(input$basename) && any(basename(files) == input$basename), record$inputs)
    inputs <- stats::setNames(vapply(inputs, function(input) files[basename(files) == input$basename][[1L]], ""),
        vapply(inputs, function(input) input$role, ""))
    replay <- kit334Quiet(harness$kitReplayJourney(record, prepared, store_root, inputs, fixture$paths, withr::local_tempdir(), api))
    expect_identical(replay$states, unlist(fixture$owner$.context$snapshot$state_history))
    expect_identical(as.character(replay$mismatches), character())
    step <- Filter(function(step) identical(step$operation, paste0(binding$prefix, "_ruv")), record$steps)[[1L]]
    # the record holds the design it used, and the replay is built from it
    expect_identical(unlist(step$outcomes$ruv_design), "groups_all_features")
    expect_true(isTRUE(unlist(step$outcomes$ruv_applied)))
    shown <- Filter(function(p) identical(p$name, "ruv_design"), step$parameters)
    expect_identical(decodeWorkflowRecordValue(shown[[1L]]$value), "groups_all_features")
})
