# KIT-334 (VAL-821): no RUV is the default DA fit in every omic; every RUV option stays offered and unchanged. The transcriptomics
# control set is NOT changed (the empirical-controls part was reverted 2026-12-09, F-03); a record made with RUV replays with RUV.

kit334Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# VAL-832 (owner, 2026-12-09): DIA with limpa keeps RUV with the groups' design as its default; every other omic and route opens on none.
test_that("KIT-334 T1: every omic and route but DIA with limpa pre-selects `none` (DIA with limpa keeps `groups_all_features`), and every design is offered", {
    withr::local_options(list(MultiScholaR.ruv_design_panel = NULL))
    tables <- list(lipidomics = omicNormRuvRunTable("lipidomics"), metabolomics = omicNormRuvRunTable("metabolomics"),
        proteomics = omicNormRuvRunTable("proteomics", "LFQ"), dia_limpa = omicNormRuvRunTable("proteomics", "DIA_LIMPA"),
        transcriptomics = omicNormRuvRunTable("transcriptomics"))
    for (name in names(tables)) {
        table <- tables[[name]]
        ids <- vapply(table$options, `[[`, "", "id")
        if (identical(name, "dia_limpa")) {
            expect_identical(table$selected, "groups_all_features")
            expect_identical(omicNormRuvMarkTable(table, technical = FALSE)$selected, "groups_all_features")
            expect_identical(omicNormRuvMarkTable(table, technical = TRUE)$selected, "technical_replicates")
            expect_false(grepl("By default no RUV is applied", table$texts[["default_none"]], fixed = TRUE))
            expect_match(table$texts[["default_none"]], "RUV with your groups' design and all proteins as controls is applied by default", fixed = TRUE)
        } else {
            expect_identical(table$selected, "none", info = name)
            for (technical in c(FALSE, TRUE)) expect_identical(omicNormRuvMarkTable(table, technical = technical)$selected, "none", info = name)
            expect_match(table$texts[["default_none"]], "By default no RUV is applied", fixed = TRUE, info = name)
        }
        expect_true(all(c("groups_all_features", "supplied_controls", "first_pass_nulls", "legacy", "none") %in% ids), info = name)
        expect_identical(table$recommended, "groups_all_features", info = name)
        # no option carries the Recommended badge (F-12)
        # a supplied control list still selects the design that list is for
        expect_identical(omicNormRuvMarkTable(table, technical = FALSE, controls = TRUE)$selected, "supplied_controls", info = name)
    }
    uis <- list(prot = mod_prot_norm_ui("norm"), lipid = mod_lipid_norm_ui("norm"), metab = mod_metab_norm_ui("norm"),
        trx = mod_omic_norm_ui("norm", omicGuiConfig("transcriptomics")$norm))
    for (name in names(uis)) {
        # the route-dependent sentence on the default is a server-side output (`ruv_default_note`)
        expect_identical(omicsUiInputDefaults(uis[[name]])[["norm-ruv_design"]], "none", info = name)
        html <- as.character(htmltools::renderTags(uis[[name]])$html)
        expect_match(html, "ruv_default_note", fixed = TRUE, info = name)
        expect_false(grepl("ruv-design-tier-recommended", html, fixed = TRUE), info = name)
    }
})

test_that("KIT-334 T2: the result of a run with no RUV says that no RUV was applied and that RUV is available", {
    design <- omicGuiConfig("proteomics")$norm$ruv_design
    table <- design$tables[[1L]]
    html <- as.character(omicNormRuvResultTags(omicNormRuvDesignResult("none", NA, NA, NA, list()), omicNormRuvPresets(design), table$texts))
    expect_match(html, "No RUV was applied", fixed = TRUE)
    expect_match(html, "RUV is available", fixed = TRUE)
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

# F-06: transcriptomics. A record made with RUV on (declared groups_all_features, the computation of the base) replays with RUV: the
# same states, the design and the factors it recorded, not the new default `none`. The fixture and replay helpers are those of
# test-kit318-trx-legacy-estimation.R (its function definitions are read from that file).
local({
    for (expression in parse(testthat::test_path("test-kit318-trx-legacy-estimation.R"))) {
        if (is.call(expression) && identical(expression[[1L]], as.name("<-")) && is.call(expression[[3L]]) &&
            identical(expression[[3L]][[1L]], as.name("function"))) eval(expression, globalenv())
    }
})

test_that("KIT-334 T6: a transcriptomics record made with RUV (groups_all_features) replays with RUV, not with the new default", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    fixture <- kit318Fixture()
    run <- kit318Quiet(runTrxReferenceRuvs(fixture$owner, NULL, list(),
        design_parameters = trxRuvDesignParameters("groups_all_features", 2L, "user")))
    out <- kit318SaveReplay(fixture)
    expect_identical(out$replay$states, unlist(fixture$owner$.context$snapshot$state_history))
    expect_identical(as.character(out$replay$mismatches), character())
    step <- Filter(function(step) identical(step$operation, "trx_ruvs"), out$record$steps)[[1L]]
    expect_identical(unlist(step$outcomes$ruv_design), "groups_all_features")
    expect_identical(unlist(step$outcomes$ruv_control_rule), "all_features")
    expect_identical(as.integer(unlist(step$outcomes$ruv_k)), 2L)
    expect_true(isTRUE(unlist(step$outcomes$ruv_applied)))
    # every gene is a control, exactly as on base
    expect_identical(length(run$grid$value$control_genes), nrow(kit318Inputs(fixture$owner)$counts))
})
