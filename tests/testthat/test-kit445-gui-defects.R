# KIT-445: GUI defects seen while capturing Figure 1, and the limma-voom moderation (VAL-1102). Fail-first on the base
# commit (origin/v0.9-staging 2df3641f9): every behaviour block below fails there at its first expectation about the
# change; the guard rows pass on both sides.
library(testthat)

# ---------------------------------------------------------------------------------------------------------------------
# Item 1: a Skip run does not announce RUV-III in the in-process progress display.
# ---------------------------------------------------------------------------------------------------------------------
setClass("K445State", representation(args = "list"))

k445InProcess <- function(ruv_mode) {
    progress <- character()
    logged <- character()
    state <- methods::new("K445State", args = list())
    binding <- list(omic_type = "lipidomics", qc_plots = function(...) invisible(NULL))
    settings <- list(ruv_mode = ruv_mode, ruv_parameters = list(), apply_itsd = FALSE, norm_method = "none", log_offset = 1,
        assay_names = NULL, experiment_paths = list(), qc_dir = tempdir(), grouping_variable = "group", shape_variable = "group")
    testthat::local_mocked_bindings(
        readWorkflowOmicsState = function(...) state,
        getWorkflowStateReference = function(...) "reference",
        runWorkflowOmicsReferenceLog2 = function(...) list(value = NULL, reference = "log2"),
        omicsLog2ReportResult = function(...) NULL,
        runWorkflowOmicsReferenceBetweenSampleNormalisation = function(...) list(value = NULL, reference = "normalised"),
        omicsBetweenSampleReportResult = function(...) NULL,
        runWorkflowOmicsReferenceRuv = function(...) stop("K445 stop at RUV"),
        omicsRuvRunStopped = function(...) NULL,
        writeWorkflowOmicsNormComposite = function(...) NULL)
    result <- runWorkflowOmicsInProcessNormalisation(binding, NULL, settings, new.env(), list(),
        addLog = function(text) logged <<- c(logged, text), advance = function(detail) progress <<- c(progress, detail),
        notify = function(...) NULL, finish = function() NULL, itsd_table = NULL)
    list(result = result, progress = progress, log = logged)
}

test_that("(KIT-445 item 1) a Skip run never announces RUV-III in the progress display; it says it was skipped", {
    run <- k445InProcess("skip")
    expect_true(run$result, info = paste(run$log, collapse = " | "))
    expect_false(any(grepl("RUV-III batch correction", run$progress, fixed = TRUE)), info = paste(run$progress, collapse = " | "))
    expect_true("RUV-III skipped" %in% run$log)
    # guard: the other steps are still announced
    expect_true(any(grepl("log2", run$progress, fixed = TRUE)))
})

test_that("(KIT-445 item 1 guard) a run that applies RUV announces it before the step starts", {
    run <- k445InProcess("automatic")
    expect_true("Running RUV-III batch correction..." %in% run$progress, info = paste(run$progress, collapse = " | "))
    expect_true(any(grepl("Running RUV-III (mode: automatic", run$log, fixed = TRUE)))
})

# ---------------------------------------------------------------------------------------------------------------------
# Item 2: no internal vocabulary in the integration text (DRAFT wording; the owner sets the final words).
# ---------------------------------------------------------------------------------------------------------------------
k445Internal <- "ledger|INT-[0-9]|VAL-[0-9]|KIT-[0-9]"

test_that("(KIT-445 item 2) no value of the integration text table, and no tab, shows a ledger id or the word decided as a tag", {
    texts <- integrationGuiTexts()
    hits <- names(texts)[grepl(k445Internal, texts)]
    expect_identical(hits, character(0))
    expect_false(any(grepl("(decided)", texts, fixed = TRUE)))
    expect_false(identical(unname(texts[["mark_decided"]]), "decided"))
    # the Model tab's settings carry the tag beside each setting, and the note above them
    ui <- as.character(integrationModelSettingsUi(shiny::NS("m")))
    expect_false(grepl(k445Internal, ui))
    expect_false(grepl("(decided)", ui, fixed = TRUE))
    expect_true(grepl(sprintf("(%s)", texts[["mark_decided"]]), ui, fixed = TRUE))
    # the Alignment tab's static page, and the sentence its server prints under the rules
    expect_false(grepl(k445Internal, as.character(mod_integration_alignment_ui("a"))))
    expect_false(grepl(k445Internal, texts[["align_provisional"]]))
    # the record's legend for the same status
    expect_false(grepl(k445Internal, integrationRecordTexts()[["legend_decided"]]))
})

# ---------------------------------------------------------------------------------------------------------------------
# Item 3: the top-features table does not repeat its own data set after the name.
# ---------------------------------------------------------------------------------------------------------------------
test_that("(KIT-445 item 3) the top-features table shows the gene name without the data-set suffix; the unique names stay", {
    texts <- integrationGuiTexts()
    results <- list(top_weights = data.frame(factor = "Factor1", view = c("proteomics", "proteomics", "proteomics", "lipids"),
        rank = c(1L, 2L, 3L, 1L), display_name = c("S100A8 [proteomics]", "NAME [proteomics] (P2)", "plain", "S100A8 [lipids]"),
        feature_id = c("P05109", "P2", "P3", "L1"), weight = c(0.5, 0.4, 0.3, 0.2), weight_scaled = c(1, 0.8, 0.6, 0.4),
        stringsAsFactors = FALSE))
    table <- integrationResultsWeightsTable(results, "Factor1", "proteomics", texts)
    expect_identical(table[[texts[["col_feature"]]]], c("S100A8", "NAME (P2)", "plain"))
    expect_identical(table[[texts[["col_feature_id"]]]], c("P05109", "P2", "P3"))
    expect_identical(integrationResultsWeightsTable(results, "Factor1", "lipids", texts)[[texts[["col_feature"]]]], "S100A8")
    # the unique names that plots and joins use are unchanged
    expect_identical(integrationUniqueDisplay(c("a", "a"), c("x", "y"), c("1", "2")), c("a [x]", "a [y]"))
})

# ---------------------------------------------------------------------------------------------------------------------
# Item 6: the saved time shows in the computer's time zone.
# ---------------------------------------------------------------------------------------------------------------------
test_that("(KIT-445 item 6) the saved time is shown in the local zone with its abbreviation; the manifest's UTC value is only read", {
    texts <- integrationGuiTexts()
    withr::with_timezone("UTC", expect_identical(integrationSavedAtText("2026-11-17T00:00:00Z", texts), "2026-11-17 00:00 UTC"))
    skip_if_not(identical(format(as.POSIXct("2026-11-17 00:00:00", tz = "Australia/Sydney"), "%Z"), "AEDT"),
        "the Australia/Sydney zone is not in this system's time-zone database")
    withr::with_timezone("Australia/Sydney", {
        expect_identical(integrationSavedAtText("2026-11-17T00:00:00Z", texts), "2026-11-17 11:00 AEDT")
        # a time that does not parse keeps the earlier text
        expect_identical(integrationSavedAtText("2026-11-17T00:00:00.5+01:00", texts), "2026-11-17 00:00 UTC")
    })
})

# ---------------------------------------------------------------------------------------------------------------------
# Item 7: the three factor boxes show "Select Factor" again after a successful Assign.
# ---------------------------------------------------------------------------------------------------------------------
k445Last <- function(log, inputId, from = 1L) {
    updates <- log$updates[seq_along(log$updates) >= from]
    hits <- Filter(function(update) identical(sub("^.*-", "", update$id), inputId), updates)
    if (length(hits) == 0L) return(NULL)
    hits[[length(hits)]]$value
}

k445Builder <- function(clicks, runs = paste0("S", 1:8)) {
    log <- new.env(parent = emptyenv())
    log$updates <- list(); log$notes <- list(); log$modals <- integer(); log$choices <- list()
    guiEntryInstallBrowserDouble(log)
    assays <- module_ci_lipid_design_assays(layout = "single", samples = runs)
    mapping <- module_ci_lipid_design_column_mapping(runs)
    suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = function() assays,
        config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
        column_mapping = shiny::reactive(mapping), config = omicGuiConfig("lipidomics")), {
        session$flushReact()
        api <- list(log = log, set = function(...) session$setInputs(...), mark = function() length(log$updates) + 1L,
            design = function() shiny::isolate(design_matrix()))
        clicks(api)
    }))
    log
}

k445Groups <- function(set) {
    set(new_factor = "Ctrl"); set(add_factor = 1L)
    set(new_factor = "Trt"); set(add_factor = 2L)
}

test_that("(KIT-445 item 7 F1) after a successful Assign to a new group the factor boxes are emptied", {
    k445Builder(function(api) {
        k445Groups(api$set)
        api$set(selected_runs = paste0("S", 1:5), factor1_select = "Ctrl", factor2_select = "", factor3_select = "", replicate_start = 1L)
        mark <- api$mark()
        api$set(assign_metadata = 1L)
        expect_identical(k445Last(api$log, "factor1_select", mark), "")
    })
})

test_that("(KIT-445 item 7 F2) an Assign that leaves the groups as they were also empties the factor boxes", {
    k445Builder(function(api) {
        k445Groups(api$set)
        api$set(selected_runs = paste0("S", 1:5), factor1_select = "Ctrl", factor2_select = "", factor3_select = "", replicate_start = 1L)
        api$set(assign_metadata = 1L)
        api$set(selected_runs = paste0("S", 1:5), factor1_select = "Ctrl")
        mark <- api$mark()
        api$set(assign_metadata = 2L)
        expect_identical(k445Last(api$log, "factor1_select", mark), "")
    })
})

test_that("(KIT-445 item 7 G1) a refused Assign keeps the factor boxes", {
    k445Builder(function(api) {
        k445Groups(api$set)
        api$set(selected_runs = c("S1", "T8"), factor1_select = "Ctrl", factor2_select = "", factor3_select = "", replicate_start = 1L,
            replicate_from_names = TRUE)
        before <- api$design()
        mark <- api$mark()
        api$set(assign_metadata = 1L)
        expect_identical(api$design(), before)
        expect_null(k445Last(api$log, "factor1_select", mark))
    }, runs = c(paste0("S", 1:7), "T8"))
})

test_that("(KIT-445 item 7 G2) the flag does not leak: a later factor change does not empty the user's choice", {
    k445Builder(function(api) {
        k445Groups(api$set)
        api$set(selected_runs = paste0("S", 1:5), factor1_select = "Ctrl", factor2_select = "", factor3_select = "", replicate_start = 1L)
        api$set(assign_metadata = 1L)
        api$set(factor1_select = "Trt")
        mark <- api$mark()
        api$set(new_factor = "Third"); api$set(add_factor = 3L)
        # the refresh carries no value: the browser keeps the user's choice; a leaked flag would send ""
        expect_null(k445Last(api$log, "factor1_select", mark))
    })
})

# ---------------------------------------------------------------------------------------------------------------------
# S2-7 (VAL-1102): limma-voom moderates with trend = TRUE and robust = TRUE; earlier records replay under eBayes' defaults.
# ---------------------------------------------------------------------------------------------------------------------
k445VoomFixture <- function(seed = 4451L, n_per_group = 6L, genes = 200L) {
    set.seed(seed)
    n <- 2L * n_per_group
    counts <- matrix(stats::rnbinom(genes * n, mu = 120, size = 15), genes, n,
        dimnames = list(sprintf("G%04d", seq_len(genes)), sprintf("run_%03d", seq_len(n))))
    counts[1:10, seq_len(n_per_group) + n_per_group] <- counts[1:10, seq_len(n_per_group) + n_per_group] * 4L
    pdata <- data.frame(Run = colnames(counts), group = factor(rep(c("A", "B"), each = n_per_group)),
        row.names = colnames(counts), stringsAsFactors = FALSE)
    list(counts = counts, pdata = pdata)
}

k445VoomReference <- function(fixture, moderated) {
    dge <- edgeR::calcNormFactors(edgeR::DGEList(fixture$counts, group = fixture$pdata$group), method = "TMM")
    design <- stats::model.matrix(~ 0 + group, data = fixture$pdata)
    fit <- limma::contrasts.fit(limma::lmFit(limma::voom(dge, design), design), c(-1, 1))
    limma::topTable(limma::eBayes(fit, trend = moderated, robust = moderated), coef = 1L, number = Inf, sort.by = "P")
}

test_that("(KIT-445 S2-7) limma-voom runs eBayes with trend and robust: one prior variance and one prior df per gene", {
    skip_if_not_installed("edgeR")
    skip_if_not_installed("limma")
    fixture <- k445VoomFixture()
    entry <- "BvsA = groupB - groupA"
    fit <- trxDaFit(fixture$counts, fixture$pdata, "~ 0 + group", da_test = "limma_voom")
    applied <- trxDaApply(fit, entry)
    genes <- nrow(fixture$counts)
    expect_length(applied$fit.eb$s2.prior, genes)
    expect_length(applied$fit.eb$df.prior, genes)
    table <- applied$results[[entry]]$top_table
    expected <- k445VoomReference(fixture, TRUE)
    expect_equal(table$PValue, expected$P.Value)
    expect_equal(table$FDR, expected$adj.P.Val)
    # the same fit under eBayes' defaults is a different table (a guard that the fixture can tell the rules apart)
    defaults <- k445VoomReference(fixture, FALSE)
    expect_false(isTRUE(all.equal(expected$P.Value, defaults$P.Value)))
})

test_that("(KIT-445 S2-7) a record made before replays under eBayes' defaults; a record that names trend_robust under the current rule", {
    skip_if_not_installed("edgeR")
    skip_if_not_installed("limma")
    fixture <- k445VoomFixture()
    entry <- "BvsA = groupB - groupA"
    fit <- trxDaFit(fixture$counts, fixture$pdata, "~ 0 + group", da_test = "limma_voom")
    option <- "MultiScholaR.voom_moderation_rule"
    expect_identical(workflowDaReplayRuleOptions(list(voom_moderation = "trend_robust"))[[option]], "trend_robust")
    expect_identical(workflowDaReplayRuleOptions(list())[[option]], "defaults")
    # the TREAT rule's option is unchanged by the addition
    expect_identical(workflowDaReplayRuleOptions(list())[["MultiScholaR.treat_moderation_rule"]], "constant")
    expect_identical(workflowDaReplayRuleOptions(list(treat_moderation = "as_main_test"))[["MultiScholaR.treat_moderation_rule"]], "as_main_test")
    earlier <- withr::with_options(workflowDaReplayRuleOptions(list()), trxDaApply(fit, entry))
    expect_length(earlier$fit.eb$s2.prior, 1L)
    expect_equal(earlier$results[[entry]]$top_table$PValue, k445VoomReference(fixture, FALSE)$P.Value)
    current <- withr::with_options(workflowDaReplayRuleOptions(list(voom_moderation = "trend_robust")), trxDaApply(fit, entry))
    expect_equal(current$results[[entry]]$top_table$PValue, k445VoomReference(fixture, TRUE)$P.Value)
})

test_that("(KIT-445 S2-7) the differential expression model record and the report sentence state the moderation that ran", {
    now <- trxDaModel(list(formula = "~ 0 + group + W_1", da_test = "limma_voom"))
    expect_match(now$test, "trend = TRUE, robust = TRUE", fixed = TRUE)
    expect_identical(now$voom_moderation, "trend_robust")
    earlier <- withr::with_options(list(MultiScholaR.voom_moderation_rule = "defaults"),
        trxDaModel(list(formula = "~ 0 + group + W_1", da_test = "limma_voom")))
    expect_match(earlier$test, "trend = FALSE, robust = FALSE", fixed = TRUE)
    expect_null(earlier$voom_moderation)
    expect_match(trxDaReportMethodSentence(now), "trend = TRUE, robust = TRUE", fixed = TRUE)
    expect_match(trxDaReportMethodSentence(earlier), "trend = FALSE, robust = FALSE", fixed = TRUE)
    # the other tests' records carry no marker
    expect_null(trxDaModel(list(formula = "~ 0 + group", da_test = "edgeR_QL"))$voom_moderation)
    expect_null(trxDaModel(list(formula = "~ 0 + group", da_test = "wilcoxon"))$voom_moderation)
})

test_that("(KIT-445 item 4a) the Summary tab's two button-filled status boxes are shown only after their button's first click", {
    ui <- as.character(mod_omic_summary_ui("summary", omicGuiConfig("transcriptomics")$summary))
    # An output with no value keeps Shiny's busy class: it must sit in a panel that waits for the click.
    for (pair in list(c("summary-copy_to_publication", "summary-copy_status"),
        c("summary-export_session_state", "summary-export_state_status"))) {
        condition <- sprintf("data-display-if=\"input[&#39;%s&#39;] &gt; 0\"", pair[[1L]])
        position <- regexpr(condition, ui, fixed = TRUE)
        expect_gt(position, 0L, label = paste("the condition on", pair[[1L]]))
        expect_gt(regexpr(sprintf("id=\"%s\"", pair[[2L]]), ui, fixed = TRUE), position)
    }
})

test_that("(KIT-445 merge with KIT-434) a DA record carrying both markers replays under both current rules; one without each replays as made before", {
    voom <- workflowReplayRuleMarkers$voom_moderation
    averaging <- workflowReplayRuleMarkers$replicate_averaging
    treat <- workflowReplayRuleMarkers$treat_moderation
    both <- workflowDaReplayRuleOptions(list(voom_moderation = voom$current, replicate_averaging_rule = averaging$current,
        treat_moderation = treat$current))
    expect_identical(both[[voom$option]], voom$current)
    expect_identical(both[[averaging$option]], averaging$current)
    expect_identical(both[[treat$option]], treat$current)
    earlier <- workflowDaReplayRuleOptions(list())
    expect_identical(earlier[[voom$option]], voom$earlier)
    expect_identical(earlier[[averaging$option]], averaging$earlier)
    expect_identical(earlier[[treat$option]], treat$earlier)
    # each marker is read on its own
    only_voom <- workflowDaReplayRuleOptions(list(voom_moderation = voom$current))
    expect_identical(only_voom[[voom$option]], voom$current)
    expect_identical(only_voom[[averaging$option]], averaging$earlier)
    only_averaging <- workflowDaReplayRuleOptions(list(replicate_averaging_rule = averaging$current))
    expect_identical(only_averaging[[averaging$option]], averaging$current)
    expect_identical(only_averaging[[voom$option]], voom$earlier)
    # a rule token this version cannot replay is still refused
    expect_error(workflowDaReplayRuleOptions(list(voom_moderation = voom$current, replicate_averaging_rule = "unknown_rule")),
        class = "workflow_replay_invalid")
})
