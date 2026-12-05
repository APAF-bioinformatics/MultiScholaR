# KIT-304 (VAL-491, VAL-495): proteomics (classic and DIA with limpa) and transcriptomics open the normalisation tab on the
# RUV design `groups_all_features` (factors in the model); the earlier approach is a Legacy choice. The gate of the
# design section is per omic (`omicGuiRuvDesignEnabled(omic)`); lipidomics and metabolomics keep today's tab with RUV
# off (VAL-458, VAL-469). The option `MultiScholaR.ruv_design_panel` stays a global override; every test below resets it.
library(testthat)

kit304Unset <- function(env = parent.frame()) withr::local_options(list(MultiScholaR.ruv_design_panel = NULL), .local_envir = env)

kit304Input <- function(...) utils::modifyList(list(ruv_design = "groups_all_features", ruv_k_rule = "num_sv_be", ruv_k_user = NA,
    ruv_k_seed = 7), list(...))

kit304Html <- function(ui) {
    html <- as.character(htmltools::renderTags(ui)$html)
    for (escaped in c("&#39;", "&#039;", "&#x27;")) html <- gsub(escaped, "'", html, fixed = TRUE)
    html
}

test_that("KIT-304 T1: classic proteomics and transcriptomics tabs pre-select groups_all_features with the option unset", {
    kit304Unset()
    expect_true(omicGuiConfig("proteomics")$norm$ruv_design$enabled)
    expect_true(omicGuiConfig("transcriptomics")$norm$ruv_design$enabled)
    expect_identical(omicsUiInputDefaults(mod_prot_norm_ui("norm"))[["norm-ruv_design"]], "groups_all_features")
    expect_identical(omicsUiInputDefaults(mod_omic_norm_ui("norm", omicGuiConfig("transcriptomics")$norm))[["norm-ruv_design"]],
        "groups_all_features")
    # The legacy radio sits inside the Legacy panel, shown only when a legacy design is chosen.
    html <- kit304Html(mod_prot_norm_ui("norm"))
    expect_match(html, "ruv-design-today", fixed = TRUE)
})

test_that("KIT-304 T1b: on DIA with limpa the inner RUV-mode radio is hidden and the table pre-selects groups_all_features (M6: technical replicates)", {
    kit304Unset()
    table <- omicNormRuvRunTable("proteomics", "DIA_LIMPA")
    expect_identical(table$selected, "groups_all_features")
    expect_identical(omicNormRuvMarkTable(table, technical = FALSE)$selected, "groups_all_features")
    hidden <- character()
    shown <- character()
    updates <- list()
    run <- function(workflow_type, enabled = NULL) {
        withr::local_options(list(MultiScholaR.ruv_design_panel = enabled))
        hidden <<- character()
        shown <<- character()
        updates <<- list()
        registerProtNormServerObservers(input = list(), output = new.env(), session = list(ns = identity),
            workflowData = list(state_update_trigger = NULL, state_manager = list(workflow_type = workflow_type)),
            normData = new.env(), experimentPaths = list(), omicType = "proteomics", experimentLabel = "x",
            generatePreNormalizationQcFn = NULL, generatePostNormalizationQcFn = NULL, generateRuvCorrectedQcFn = NULL,
            getPlotAestheticsFn = NULL, getRuvGroupingVariableFn = NULL,
            observeFn = function(expr) force(expr), observeEventFn = function(...) invisible(NULL),
            updateRadioButtonsFn = function(session, inputId, choices, selected) updates[[length(updates) + 1L]] <<- selected,
            renderUIFn = function(expr) NULL, hideFn = function(id) hidden <<- c(hidden, id), showFn = function(id) shown <<- c(shown, id))
    }
    run("DIA_LIMPA")
    expect_identical(hidden, "ruv_mode")
    expect_identical(shown, character())
    expect_identical(unlist(updates), "covariates")
    # I-04: a session whose workflow type is not limpa shows the radio again (a new import in the same app session).
    run("LFQ")
    expect_identical(hidden, character())
    expect_identical(shown, "ruv_mode")
    run("DIA_LIMPA", enabled = FALSE)
    expect_identical(hidden, character())
    expect_identical(shown, character())
})

test_that("KIT-304 T1c (KIT-315, VAL-561): lipidomics and metabolomics show the design section with the option unset and pre-select groups_all_features (VAL-643); the option overrides the per-omic default", {
    kit304Unset()
    for (omic in c("lipidomics", "metabolomics")) expect_true(omicGuiConfig(omic)$norm$ruv_design$enabled, info = omic)
    expect_identical(omicsUiInputDefaults(mod_lipid_norm_ui("norm"))[["norm-ruv_design"]], "groups_all_features")
    expect_identical(omicsUiInputDefaults(mod_metab_norm_ui("norm"))[["norm-ruv_design"]], "groups_all_features")
    withr::local_options(list(MultiScholaR.ruv_design_panel = TRUE))
    for (omic in c("lipidomics", "proteomics")) expect_true(omicGuiConfig(omic)$norm$ruv_design$enabled, info = omic)
    withr::local_options(list(MultiScholaR.ruv_design_panel = FALSE))
    for (omic in c("proteomics", "transcriptomics", "lipidomics", "metabolomics")) {
        expect_false(omicGuiConfig(omic)$norm$ruv_design$enabled, info = omic)
    }
    expect_identical(omicsUiInputDefaults(mod_lipid_norm_ui("norm"))[["norm-ruv_mode"]], "skip")
})

kit304Read <- function(omic, route = NULL, ...) omicNormReadRuvDesign(kit304Input(...), omic, function(line) NULL, route)

test_that("KIT-304 T2: a run from the rendered defaults names groups_all_features with the estimated k, classic and trx", {
    kit304Unset()
    classic <- kit304Read("proteomics", "LFQ")
    expect_true(classic$ok)
    expect_identical(classic$choice$ruv_design, "groups_all_features")
    expect_false(classic$choice$legacy)
    expect_identical(classic$choice$ruv_k_rule, "num_sv_be")
    trx <- kit304Read("transcriptomics")
    expect_identical(trx$choice$ruv_design, "groups_all_features")
    expect_false(trx$choice$legacy)
    # Lipidomics and metabolomics (KIT-315): the panel is on with the option unset, so the choice the input names is read.
    expect_identical(kit304Read("lipidomics")$choice$ruv_design, "groups_all_features")
    expect_identical(kit304Read("metabolomics")$choice$ruv_design, "groups_all_features")
    # The transcriptomics grid carries the design (the tab's own request builder).
    grid <- trxNormGridParameters(kit304Input())
    expect_identical(grid$ruv_design, "groups_all_features")
})

test_that("KIT-304 T2b: on DIA with limpa the default gives covariates, all proteins as controls and the estimated k", {
    kit304Unset()
    choice <- kit304Read("proteomics", "DIA_LIMPA")$choice
    expect_identical(protNormDiaRuvDesignMode(choice), "covariates")
    rules <- protNormDiaRuvDesignRules(choice)
    expect_identical(rules$ruv_control_rule, "all_features")
    expect_identical(rules$ruv_k_rule, "num_sv_be")
    request <- diaRuvCovariatesRequestParameters(list(), "group", c(list(ruv_mode = "covariates"), rules))
    expect_identical(request$ruv_control_rule, "all_features")
    expect_false(identical(request$ruv_control_rule, "sweep_least_significant"))
})

test_that("KIT-304 T3: the legacy choices stay selectable, per route, and map to today's modes", {
    kit304Unset()
    expect_true(kit304Read("proteomics", "LFQ", ruv_design = "legacy")$choice$legacy)
    modes <- vapply(c("legacy", "legacy_correction", "none"), function(design) {
        protNormDiaRuvDesignMode(kit304Read("proteomics", "DIA_LIMPA", ruv_design = design)$choice)
    }, character(1))
    expect_identical(unname(modes), c("covariates", "correction", "skip"))
    expect_true(kit304Read("transcriptomics", ruv_design = "legacy")$choice$legacy)
    # A request that names no design is today's request.
    expect_identical(diaRuvCovariatesRequestParameters(list(), "group", list(ruv_mode = "covariates")),
        resolveDIARuvCovariatesParameters(list(), "group"))
    grid <- trxRuvGridParameters()
    expect_identical(trxNormRuvRequest(grid), list(grid = grid, design = NULL))
})

test_that("KIT-304 T4a (KIT-315, VAL-561): lipidomics and metabolomics tabs carry the design section and the DA warning node with the option unset; with the option FALSE they are today's", {
    kit304Unset()
    for (omic in c("lipidomics", "metabolomics")) {
        expect_true(grepl("ruv_design", kit304Html(mod_omic_norm_ui("norm", omicGuiConfig(omic)$norm))), info = omic)
        expect_true(grepl("ruv_association_warning", kit304Html(mod_omic_da_ui("da", omicGuiConfig(omic)$da)), fixed = TRUE), info = omic)
    }
    withr::local_options(list(MultiScholaR.ruv_design_panel = FALSE))
    for (omic in c("lipidomics", "metabolomics")) {
        norm <- omicGuiConfig(omic)$norm
        html <- kit304Html(mod_omic_norm_ui("norm", norm))
        expect_false(grepl("ruv_design|ruv_k_rule", html), info = omic)
        without <- norm[setdiff(names(norm), "ruv_design")]
        expect_identical(gsub("tab-[0-9]+-([0-9]+)", "tab-ID-\\1", gsub("data-tabsetid=\"[0-9]+\"", "data-tabsetid=\"ID\"", html)),
            gsub("tab-[0-9]+-([0-9]+)", "tab-ID-\\1", gsub("data-tabsetid=\"[0-9]+\"", "data-tabsetid=\"ID\"",
                kit304Html(mod_omic_norm_ui("norm", without)))), info = omic)
        expect_false(grepl("ruv_association_warning", kit304Html(mod_omic_da_ui("da", omicGuiConfig(omic)$da)), fixed = TRUE), info = omic)
    }
})

test_that("KIT-304 T5: the labels and legacy texts (DRAFT wording rows, the owner's pass VAL-41)", {
    kit304Unset()
    expect_identical(names(omicGuiProteomicsNorm()$panels$ruv_iii$modes)[[1L]], "Automatic")
    expect_identical(names(omicGuiTrxNorm()$panels$ruv_grid$modes)[[1L]], "Automatic")
    expect_identical(names(protNormRuvModeChoices())[[1L]], "Automatic")
    expect_match(names(protNormRuvModeChoices("DIA_LIMPA"))[[1L]], "earlier controls", fixed = TRUE)
    options_of <- function(table) stats::setNames(table$options, vapply(table$options, `[[`, "", "id"))
    for (table in list(omicGuiRuvTableClassic(), omicGuiRuvTableDiaLimpa(), omicGuiRuvTableTrx())) {
        legacy <- options_of(table)[["legacy"]]
        expect_true(nzchar(legacy$tooltip %||% ""))
        expect_true(nzchar(legacy$note %||% ""))
    }
    expect_true(nzchar(options_of(omicGuiRuvTableDiaLimpa())[["legacy_correction"]]$tooltip))
    # VAL-495: the transcriptomics legacy texts never say "subtract".
    trx <- options_of(omicGuiRuvTableTrx())[["legacy"]]
    expect_false(grepl("subtract", paste(trx$tooltip, trx$note, trx$description), ignore.case = TRUE))
    # The tooltip's committed figures (K304-07): the KIT-303 plan's null rates and KIT-124's base-round S5 and S6.
    classic <- options_of(omicGuiRuvTableClassic())[["legacy"]]$tooltip
    for (figure in c("5.0 to 5.1 in 100", "5.8 to 7.1 in 100", "5.0 to 5.8 in 100", "6.3 to 8.6 in 100", "6.2 in 100 against 5")) {
        expect_match(classic, figure, fixed = TRUE)
    }
    limpa <- options_of(omicGuiRuvTableDiaLimpa())[["legacy_correction"]]
    for (figure in c("5.4 to 9.1 in 100", "4.8 to 4.9", "8.8 and 9.1")) expect_match(limpa$tooltip, figure, fixed = TRUE)
    notes <- c(options_of(omicGuiRuvTableClassic())[["legacy"]]$note, limpa$note)
    for (note in notes) expect_match(note, "adjustment lowers them by an amount not measured for this approach as a whole.", fixed = TRUE)
})

test_that("KIT-304 T6: the transcriptomics legacy test already has W in its model and reads the counts", {
    skip_if_not_installed("edgeR")
    counts <- matrix(rpois(40 * 8, 50), nrow = 40, dimnames = list(paste0("g", 1:40), paste0("r", 1:8)))
    pdata <- data.frame(group = factor(rep(c("a", "b"), each = 4)), W_1 = c(-1, 1, -1, 1, 1, -1, 1, -1), row.names = colnames(counts))
    fit <- withr::with_seed(20261202L, trxDaContrasts(counts, pdata, "b_vs_a = groupb - groupa"))[[1L]]
    expect_match(fit$design_formula, "W_1", fixed = TRUE)
    expect_identical(unname(as.matrix(fit$fit$counts)), unname(counts))
})

test_that("KIT-304 T7: the limpa radio's default show and hide do nothing without a Shiny session (AUDIT-KIT-306 R1-04)", {
    kit304Unset()
    withr::local_options(list(MultiScholaR.ruv_design_panel = TRUE))
    expect_null(shiny::getDefaultReactiveDomain())
    # The defaults of the registrar's injected functions, called as the observer calls them.
    defaults <- formals(registerProtNormServerObservers)
    expect_no_error(eval(defaults$hideFn)(id = "ruv_mode"))
    expect_no_error(eval(defaults$showFn)(id = "ruv_mode"))
    # The observer itself, run with the defaults and no session, does not stop.
    expect_no_error(registerProtNormServerObservers(input = list(), output = new.env(), session = list(ns = identity),
        workflowData = list(state_update_trigger = NULL, state_manager = list(workflow_type = "DIA_LIMPA")),
        normData = new.env(), experimentPaths = list(), omicType = "proteomics", experimentLabel = "x",
        generatePreNormalizationQcFn = NULL, generatePostNormalizationQcFn = NULL, generateRuvCorrectedQcFn = NULL,
        getPlotAestheticsFn = NULL, getRuvGroupingVariableFn = NULL,
        observeFn = function(expr) force(expr), observeEventFn = function(...) invisible(NULL),
        updateRadioButtonsFn = function(...) NULL, renderUIFn = function(expr) NULL))
})
