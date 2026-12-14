# KIT-426 (VAL-958): the transcriptomics DA tab recommends and pre-selects a test from the design: the Wilcoxon rank-sum test when
# every comparison has 20 or more samples in its smaller group and the model has no unwanted factor or batch, limma-voom when it has
# one or a comparison is not a plain difference of two groups, the edgeR quasi-likelihood test otherwise. Each block opens with an
# `exists()` expectation, so on the base it fails at an assertion and not at a missing function (I407-05).

kit426Has <- function(...) {
    names <- c(...)
    present <- vapply(names, exists, NA, envir = asNamespace("MultiScholaR"), inherits = FALSE)
    testthat::expect_true(all(present), info = paste("missing:", paste(names[!present], collapse = ", ")))
    all(present)
}

kit426Entries <- function(...) trxContrastsTable(c(...))

# ---- commit 1: R-04, the rank test needs exactly +1 and -1 ---------------------------------------------------------------------
test_that("R-04: the rank test is refused unless the two coefficients are exactly +1 and -1, with a named reason", {
    if (!kit426Has("trxDaRankTestRefusals", "trxDaContrastWeights")) return()
    twenty <- c(A = 20L, B = 20L)
    for (expression in c("groupA + groupB", "2*groupA - groupB", "(groupA - groupB)/2")) {
        lines <- trxDaRankTestRefusals(twenty, kit426Entries(paste("X =", expression)), "~ 0 + group")
        expect_length(lines, 1L)
        expect_match(lines, "not a plain difference between two groups", fixed = TRUE, info = expression)
    }
    expect_length(trxDaRankTestRefusals(twenty, kit426Entries("BvsA = groupB - groupA"), "~ 0 + group"), 0L)
    expect_length(trxDaRankTestRefusals(twenty, kit426Entries("AvsB = groupA - groupB"), "~ 0 + group"), 0L)
    # a contrast of three groups keeps KIT-407's one reason (R10)
    three <- trxDaRankTestRefusals(c(A = 20L, B = 20L, C = 20L), kit426Entries("AvsBC = groupA - (groupB + groupC)/2"), "~ 0 + group")
    expect_match(three, "exactly two groups", fixed = TRUE)
    expect_false(grepl("plain difference", three, fixed = TRUE))
})

test_that("R-04: the contrast groupB - groupA is run by the rank test and its fold change is B minus A", {
    if (!kit426Has("trxDaContrastWeights")) return()
    expect_identical(trxDaContrastWeights("groupB - groupA", c("A", "B")), c(A = -1, B = 1))
    set.seed(4261L)
    counts <- matrix(stats::rnbinom(100L * 16L, mu = 100, size = 10), 100L, 16L,
        dimnames = list(sprintf("G%03d", 1:100), sprintf("run_%02d", 1:16)))
    counts[1:5, 9:16] <- counts[1:5, 9:16] * 4L
    pdata <- data.frame(Run = colnames(counts), group = factor(rep(c("A", "B"), each = 8L)), row.names = colnames(counts))
    entry <- "BvsA = groupB - groupA"
    table <- trxDaApply(trxDaFit(counts, pdata, "~ 0 + group", da_test = "wilcoxon"), entry)$results[[entry]]$top_table
    expect_gt(table["G001", "logFC"], 1)
})

# ---- commit 2: the recommendation ------------------------------------------------------------------------------------------------
kit426Pair <- c("BvsA = groupB - groupA")

test_that("the recommendation: 20 and 20 give the rank test, 19 and 19 the edgeR test, the smaller group counts, no contrasts give edgeR", {
    if (!kit426Has("trxDaRecommendedTest")) return()
    pick <- function(sizes, entries = kit426Entries(kit426Pair), formula = "~ 0 + group") {
        trxDaRecommendedTest(sizes, entries, formula)$test
    }
    expect_identical(pick(c(A = 20L, B = 20L)), "wilcoxon")
    expect_identical(pick(c(A = 19L, B = 19L)), "edgeR_QL")
    expect_identical(pick(c(A = 30L, B = 19L)), "edgeR_QL")
    expect_identical(pick(c(A = 30L, B = 20L)), "wilcoxon")
    expect_identical(pick(c(A = 20L, B = 20L), entries = NULL), "edgeR_QL")
    expect_identical(pick(c(A = 20L, B = 20L), entries = kit426Entries(kit426Pair)[0L, ]), "edgeR_QL")
    expect_identical(pick(c(A = 1L, B = 40L)), "edgeR_QL")
    expect_identical(trxDaRecommendedTest(c(A = 20L, B = 20L), kit426Entries(kit426Pair), "~ 0 + group")$reason, "rank")
    expect_identical(trxDaRecommendedTest(c(A = 19L, B = 19L), kit426Entries(kit426Pair), "~ 0 + group")$reason, "few")
    expect_identical(TRX_DA_TEST_NOTICE_MIN_GROUP, 20L)
})

test_that("the recommendation: three groups, a contrast of more than two groups, and contrasts that are not a plain difference", {
    if (!kit426Has("trxDaRecommendedTest")) return()
    pairs <- kit426Entries("AvsB = groupA - groupB", "AvsC = groupA - groupC", "CvsB = groupC - groupB")
    expect_identical(trxDaRecommendedTest(c(A = 20L, B = 25L, C = 30L), pairs, "~ 0 + group")$test, "wilcoxon")
    mixed <- trxDaRecommendedTest(c(A = 20L, B = 25L, C = 12L), pairs, "~ 0 + group")
    expect_identical(mixed$test, "edgeR_QL")
    expect_identical(mixed$reason, "mixed")
    expect_identical(mixed$contrasts$qualifies, c(TRUE, FALSE, FALSE))
    expect_identical(mixed$contrasts$smaller, c(20L, 12L, 12L))
    of_three <- trxDaRecommendedTest(c(A = 20L, B = 25L, C = 30L), kit426Entries("AvsBC = groupA - (groupB + groupC)/2"), "~ 0 + group")
    expect_identical(of_three$test, "limma_voom")
    expect_identical(of_three$reason, "cannot_run")
    expect_match(trxDaRankTestRefusals(c(A = 20L, B = 25L, C = 30L), kit426Entries("AvsBC = groupA - (groupB + groupC)/2"), "~ 0 + group"),
        "exactly two groups", fixed = TRUE)
    for (expression in c("groupA + groupB", "2*groupA - groupB", "(groupA - groupB)/2")) {
        out <- trxDaRecommendedTest(c(A = 20L, B = 20L), kit426Entries(paste("X =", expression)), "~ 0 + group")
        expect_identical(out$test, "limma_voom", info = expression)
        expect_identical(out$reason, "cannot_run", info = expression)
    }
})

test_that("the recommendation: an unwanted factor or a batch gives limma-voom, a model with none gives the rank test, and below 20 the edgeR test", {
    if (!kit426Has("trxDaRecommendedTest")) return()
    entries <- kit426Entries(kit426Pair)
    twenty <- c(A = 20L, B = 20L)
    expect_identical(trxDaRecommendedTest(twenty, entries, "~ 0 + group")$test, "wilcoxon")
    for (formula in c("~ 0 + group + batch", "~ 0 + group + W_1", "~ 0 + group + W_1 + W_2 + batch")) {
        out <- trxDaRecommendedTest(twenty, entries, formula)
        expect_identical(out$test, "limma_voom", info = formula)
        expect_identical(out$reason, "adjustment", info = formula)
        expect_identical(trxDaRecommendedTest(c(A = 19L, B = 19L), entries, formula)$test, "edgeR_QL", info = formula)
    }
    # a RUVs step with design none or k = 0 adds no term: the formula is the group's alone, and no term is read
    expect_identical(trxDaRecommendedTest(twenty, entries, "~ 0 + group")$reason, "rank")
})

test_that("the recommendation: a contrast naming a group not in the design logs a warning, does not qualify, and gives the edgeR test", {
    if (!kit426Has("trxDaRecommendedTest")) return()
    warned <- character()
    testthat::local_mocked_bindings(log_warn = function(...) warned <<- c(warned, paste(...)), .package = "logger")
    out <- trxDaRecommendedTest(c(A = 30L, B = 30L), kit426Entries("CvsA = groupC - groupA"), "~ 0 + group")
    expect_identical(out$test, "edgeR_QL")
    expect_false(out$contrasts$qualifies)
    expect_length(warned, 1L)
})

test_that("the count is of biological samples: declared technical replicates are summed by the design step, undeclared pairs count as runs", {
    if (!kit426Has("trxDaRecommendedTest")) return()
    sizes <- function(runs_per_group, declared) {
        groups <- rep(c("A", "B"), each = runs_per_group)
        unit <- rep(seq_len(runs_per_group / 2L), each = 2L)
        runs <- sprintf("%s%d_%d", groups, rep(unit, 2L), rep(1:2, times = runs_per_group))
        design <- data.frame(Run = runs, group = groups, replicates = rep(unit, 2L),
            tech_rep_group = if (declared) paste(groups, rep(unit, 2L), sep = "_") else runs, stringsAsFactors = FALSE)
        set.seed(4262L)
        counts <- matrix(stats::rpois(10L * length(runs), 50), 10L, length(runs), dimnames = list(sprintf("G%02d", 1:10), runs))
        table <- cbind(data.frame(GeneID = rownames(counts), GeneName = paste0("N", rownames(counts)), stringsAsFactors = FALSE),
            as.data.frame(counts, check.names = FALSE))
        rownames(table) <- NULL
        object <- trxDesignObject(list(data_cln = list(counts = table), design_matrix = design, group_levels = c("A", "B")),
            list(lipid_id_col = "GeneID", annotation_col = "GeneName"))
        counted <- table(as.character(trxAssayInputs(object)$design$group))
        stats::setNames(as.integer(counted), names(counted))
    }
    pick <- function(counted) trxDaRecommendedTest(counted, kit426Entries(kit426Pair), "~ 0 + group")$test
    expect_identical(sizes(40L, TRUE), c(A = 20L, B = 20L))
    expect_identical(pick(sizes(40L, TRUE)), "wilcoxon")
    expect_identical(sizes(38L, TRUE), c(A = 19L, B = 19L))
    expect_identical(pick(sizes(38L, TRUE)), "edgeR_QL")
    expect_identical(sizes(38L, FALSE), c(A = 38L, B = 38L))
    expect_identical(pick(sizes(38L, FALSE)), "wilcoxon")
})

test_that("the notice states of the table: the numbers, the technical-replicate sentence, and no edgeR notice with limma-voom", {
    if (!kit426Has("trxDaNoticeContent", "trxDaRecommendedTest")) return()
    pair_entries <- kit426Entries(kit426Pair)
    rec <- function(sizes, formula = "~ 0 + group", entries = pair_entries) trxDaRecommendedTest(sizes, entries, formula)
    rank <- rec(c(A = 20L, B = 20L))
    voom <- rec(c(A = 20L, B = 20L), "~ 0 + group + W_1")
    few <- rec(c(A = 19L, B = 19L))
    three <- kit426Entries("AvsB = groupA - groupB", "AvsC = groupA - groupC")
    mixed <- trxDaRecommendedTest(c(A = 25L, B = 22L, C = 12L), three, "~ 0 + group")
    replicate_sentence <- "This counts each run in your design as a separate biological sample"
    # Q = 0: nothing, whichever test is selected
    for (test in daTestMethods()) expect_length(trxDaNoticeContent(few, test)$lines, 0L)
    # Q = N, the recommended test selected: the reason line, announced, with the citation and the app's own check on screen
    line <- trxDaNoticeContent(rank, "wilcoxon")
    expect_identical(line$role, "status")
    expect_match(line$lines, "We selected the Wilcoxon rank-sum test", fixed = TRUE)
    expect_match(line$lines, "Li and colleagues (Genome Biology 2022)", fixed = TRUE)
    for (figure in c("175 shuffles", "200 times", "100 patients (50 per group)", "in 5;", "the evidence is thin")) {
        expect_match(line$lines, figure, fixed = TRUE)
    }
    expect_match(line$lines, replicate_sentence, fixed = TRUE)
    expect_match(trxDaNoticeContent(voom, "limma_voom")$lines, "We selected limma-voom", fixed = TRUE)
    expect_match(trxDaNoticeContent(voom, "limma_voom")$lines, "No check of false results was made with these", fixed = TRUE)
    expect_match(trxDaNoticeContent(voom, "limma_voom")$lines, "in 7", fixed = TRUE)
    expect_match(trxDaNoticeContent(rec(c(A = 20L, B = 20L, C = 20L), entries = kit426Entries("X = groupA - (groupB + groupC)/2")),
        "limma_voom")$lines, "not a plain difference between two groups", fixed = TRUE)
    # Q = N, the edgeR test selected: the full notice
    full <- trxDaNoticeContent(rank, "edgeR_QL")$lines
    for (figure in c("175 shuffles", "limma-voom in 7", "test in 5", "200 times", "100 patients (50 per group)", "up to about 10", "thin",
        "doi:10.1186/s13059-022-02648-4", "For this design the app recommends the Wilcoxon rank-sum test.", replicate_sentence)) {
        expect_match(full, figure, fixed = TRUE)
    }
    expect_match(trxDaNoticeContent(voom, "edgeR_QL")$lines, "the app recommends limma-voom.", fixed = TRUE)
    # Q = N, the other non-edgeR test selected: one line; a limma-voom selection never gets the edgeR notice
    other <- trxDaNoticeContent(rank, "limma_voom")$lines
    expect_match(other, "For this design the app recommends the Wilcoxon rank-sum test.", fixed = TRUE)
    expect_false(grepl("can report genes", other, fixed = TRUE))
    expect_match(trxDaNoticeContent(voom, "wilcoxon")$lines, "the app recommends limma-voom.", fixed = TRUE)
    # 0 < Q < N: the mixed notice with the edgeR test, one line with another
    expect_match(trxDaNoticeContent(mixed, "edgeR_QL")$lines, "\"AvsB\" (the smaller has 22)", fixed = TRUE)
    expect_match(trxDaNoticeContent(mixed, "edgeR_QL")$lines, "so the edgeR test stays selected", fixed = TRUE)
    expect_false(grepl("the app recommends", trxDaNoticeContent(mixed, "edgeR_QL")$lines, fixed = TRUE))
    for (test in c("limma_voom", "wilcoxon")) {
        expect_match(trxDaNoticeContent(mixed, test)$lines,
            "Some comparisons have fewer than 20 samples in their smaller group, so the app recommends the edgeR test for this design.", fixed = TRUE)
    }
})

test_that("the notice follows the selector, the contrasts and the formula through the tags, and the panel keeps its one slot", {
    if (!kit426Has("trxDaRecommendation", "trxDaReadFormula")) return()
    testthat::local_mocked_bindings(trxDaReadMetadata = function(workflowData) list(
        design_matrix = data.frame(group = rep(c("A", "B"), c(30L, 25L))), slots = list(group_id = "group")),
        trxDaReadFormula = function(workflowData) "~ 0 + group + W_1", .package = "MultiScholaR")
    workflowData <- list(contrasts_tbl = data.frame(contrasts = "BvsA = groupB - groupA", friendly_names = "BvsA"))
    reason <- trxDaTestNoticeTags(workflowData, "limma_voom")
    expect_identical(reason$attribs$role, "status")
    expect_match(as.character(reason), "We selected limma-voom", fixed = TRUE)
    expect_identical(trxDaTestNoticeTags(workflowData, "edgeR_QL")$attribs$role, "note")
    expect_null(trxDaTestNoticeTags(list(contrasts_tbl = NULL), "edgeR_QL"))
    expect_identical(trxDaRecommendation(workflowData)$test, "limma_voom")
    expect_identical(trxDaRecommendation(list(contrasts_tbl = NULL))$test, "edgeR_QL")
    testthat::local_mocked_bindings(trxDaReadFormula = function(workflowData) NULL, .package = "MultiScholaR")
    expect_null(trxDaRecommendation(workflowData))
    testthat::local_mocked_bindings(trxDaReadMetadata = function(workflowData) NULL, .package = "MultiScholaR")
    expect_null(trxDaRecommendation(workflowData, "~ 0 + group"))
})

test_that("the managed run is refused before dispatch when the rank test is chosen over a batch or unwanted-factor term", {
    if (!kit426Has("trxDaTestRefusal", "trxDaRecommendedTest")) return()
    testthat::local_mocked_bindings(readWorkflowOmicsMetadata = function(...) list(
        design_matrix = data.frame(group = rep(c("A", "B"), each = 20L)), slots = list(group_id = "group")), .package = "MultiScholaR")
    contrasts <- data.frame(contrasts = "BvsA = groupB - groupA", friendly_names = "BvsA")
    for (formula in c("~ 0 + group + batch", "~ 0 + group + W_1")) {
        expect_error(trxDaTestRefusal(NULL, NULL, list(da_test = "wilcoxon", formula_string = formula), contrasts),
            class = "da_rank_test_refused", info = formula)
    }
    expect_null(trxDaTestRefusal(NULL, NULL, list(da_test = "wilcoxon", formula_string = "~ 0 + group"), contrasts))
})

test_that("the help says when each test is pre-selected and labels the check figures; the first test stays edgeR", {
    if (!kit426Has("daTestHelp", "trxDaNoticeContent")) return()
    help <- daTestHelp()
    expect_identical(daTestMethods()[[1L]], "edgeR_QL")
    expect_match(help[["edgeR_QL"]], "pre-selected when a comparison has fewer than 20 samples in its smaller group", fixed = TRUE)
    expect_match(help[["wilcoxon"]], "pre-selected when every comparison has 20 or more samples in its smaller group", fixed = TRUE)
    expect_match(help[["wilcoxon"]], "plain difference between two groups", fixed = TRUE)
    expect_match(help[["limma_voom"]], "or a comparison is not a plain difference between two groups", fixed = TRUE)
    expect_false(any(grepl("(pre-selected)", help, fixed = TRUE)))
    for (test in daTestMethods()) expect_match(help[[test]], "first check", fixed = TRUE)
    expect_match(paste(omicGuiConfig("transcriptomics")$da$model$help, collapse = " "), "pre-selects one for your design", fixed = TRUE)
})

# ---- the pre-selection observer ----------------------------------------------------------------------------------------------------
kit426Drive <- function(code, run_recorded = FALSE) {
    log <- new.env(parent = emptyenv())
    log$sent <- character()
    current <- new.env(parent = emptyenv())
    current$test <- "edgeR_QL"
    testthat::local_mocked_bindings(updateSelectInput = function(session = NULL, inputId, label = NULL, choices = NULL, selected = NULL) {
        log$sent <- c(log$sent, selected)
        invisible(NULL)
    }, .package = "shiny")
    testthat::local_mocked_bindings(
        trxDaRecommendation = function(workflowData, ...) list(test = current$test, reason = "x", contrasts = NULL),
        trxDaRunRecorded = function(manager) run_recorded, .package = "MultiScholaR")
    data <- shiny::reactiveValues(state_update_trigger = 0L, contrasts_tbl = NULL, state_manager = new.env())
    shiny::testServer(function(input, output, session) registerOmicDaTestRecommendation(input, session, data), {
        code(session, data, log, current)
    })
}

# The browser: the observer's update comes back as the input (the echo); `touch` is an unrelated update of the head.
kit426Browser <- function(session, data, log, current) {
    list(
        report = function(value) session$setInputs(da_test = value),
        touch = function() {
            data$state_update_trigger <- data$state_update_trigger + 1L
            session$flushReact()
            if (length(log$sent) && !identical(log$echoed, length(log$sent))) {
                log$echoed <- length(log$sent)
                session$setInputs(da_test = log$sent[[length(log$sent)]])
            }
        })
}

test_that("pre-selection: the recommendation is sent once and its echo is not a choice; a design change moves it with no user choice", {
    if (!kit426Has("registerOmicDaTestRecommendation")) return()
    kit426Drive(function(session, data, log, current) {
        browser <- kit426Browser(session, data, log, current)
        browser$report("edgeR_QL")
        browser$touch()
        expect_identical(log$sent, character())
        current$test <- "wilcoxon"
        browser$touch()
        expect_identical(log$sent, "wilcoxon")
        browser$touch()
        expect_identical(log$sent, "wilcoxon")
        current$test <- "limma_voom"
        browser$touch()
        expect_identical(log$sent, c("wilcoxon", "limma_voom"))
        current$test <- "edgeR_QL"
        browser$touch()
        expect_identical(log$sent, c("wilcoxon", "limma_voom", "edgeR_QL"))
    })
})

test_that("pre-selection: a choice of the user is kept, the other test or the recommended one, through unrelated updates and design changes", {
    if (!kit426Has("registerOmicDaTestRecommendation")) return()
    kit426Drive(function(session, data, log, current) {
        browser <- kit426Browser(session, data, log, current)
        browser$report("edgeR_QL")
        current$test <- "wilcoxon"
        browser$touch()
        expect_identical(log$sent, "wilcoxon")
        browser$report("edgeR_QL")
        browser$touch()
        current$test <- "limma_voom"
        browser$touch()
        expect_identical(log$sent, "wilcoxon")
    })
    kit426Drive(function(session, data, log, current) {
        browser <- kit426Browser(session, data, log, current)
        browser$report("edgeR_QL")
        browser$report("wilcoxon")
        current$test <- "limma_voom"
        browser$touch()
        browser$touch()
        expect_identical(log$sent, character())
    })
})

test_that("pre-selection: nothing is sent when the recommendation is unreadable, and a project change resets the choice", {
    if (!kit426Has("registerOmicDaTestRecommendation")) return()
    kit426Drive(function(session, data, log, current) {
        browser <- kit426Browser(session, data, log, current)
        browser$report("edgeR_QL")
        testthat::local_mocked_bindings(trxDaRecommendation = function(workflowData, ...) NULL, .package = "MultiScholaR")
        browser$touch()
        expect_identical(log$sent, character())
    })
    kit426Drive(function(session, data, log, current) {
        browser <- kit426Browser(session, data, log, current)
        browser$report("edgeR_QL")
        browser$report("limma_voom")
        current$test <- "wilcoxon"
        browser$touch()
        expect_identical(log$sent, character())
        data$state_manager <- new.env()
        browser$touch()
        expect_identical(log$sent, "wilcoxon")
    })
})

test_that("reopen: a project that already holds a run is not pre-selected, so the selector never shows the recommendation for the run's test", {
    if (!kit426Has("registerOmicDaTestRecommendation", "trxDaRunRecorded")) return()
    expect_true(trxDaRunRecorded(list(.context = list(snapshot = list(da_results = "ref")))))
    expect_false(trxDaRunRecorded(list(.context = list(snapshot = list()))))
    expect_false(trxDaRunRecorded(NULL))
    kit426Drive(function(session, data, log, current) {
        browser <- kit426Browser(session, data, log, current)
        browser$report("edgeR_QL")
        current$test <- "wilcoxon"
        browser$touch()
        browser$touch()
        expect_identical(log$sent, character())
    }, run_recorded = TRUE)
})

# ---- guards: they pass on the base, and fail there only at the opener --------------------------------------------------------------------
test_that("guard: scripts and records without a test replay as edgeR, a recorded test replays as it, and the report names the test that ran", {
    if (!kit426Has("trxDaRecommendedTest", "daReplayTest", "trxDaReportMethodSentence")) return()
    expect_identical(daReplayTest(NULL), "edgeR_QL")
    expect_identical(daReplayTest("edgeR_QL"), "edgeR_QL")
    expect_identical(daReplayTest("limma_voom"), "limma_voom")
    expect_match(trxDaReportMethodSentence(list(model = "wilcoxon")), "Wilcoxon rank-sum test", fixed = TRUE)
    expect_match(trxDaReportMethodSentence(list(model = "limma_voom")), "limma-voom", fixed = TRUE)
    expect_match(trxDaReportMethodSentence(list(model = "edgeR_QL")), "edgeR quasi-likelihood F-test", fixed = TRUE)
})

test_that("guard: the other omics offer no test choice, and the first listed test and the static pre-selection stay edgeR", {
    if (!kit426Has("trxDaRecommendedTest", "omicDaTestChoiceNodes")) return()
    for (omic in c("lipidomics", "metabolomics")) {
        expect_false(isTRUE(omicGuiConfig(omic)$da$test_choice), info = omic)
        expect_identical(omicDaTestChoiceNodes(omicGuiConfig(omic)$da), list(), info = omic)
    }
    expect_identical(daTestMethods()[[1L]], "edgeR_QL")
    expect_match(paste(deparse(omicDaTestChoiceNodes(omicGuiConfig("transcriptomics")$da)[[1L]]), collapse = ""), "edgeR_QL", fixed = TRUE)
})

test_that("guard: no numeric result moves: the rank test's p-values are wilcox.test's on the TMM-normalised CPM", {
    if (!kit426Has("trxDaRecommendedTest", "trxDaApply", "trxDaFit")) return()
    set.seed(4263L)
    counts <- matrix(stats::rnbinom(60L * 20L, mu = 100, size = 10), 60L, 20L,
        dimnames = list(sprintf("G%03d", 1:60), sprintf("run_%02d", 1:20)))
    pdata <- data.frame(Run = colnames(counts), group = factor(rep(c("A", "B"), each = 10L)), row.names = colnames(counts))
    entry <- "AvsB = groupA - groupB"
    table <- trxDaApply(trxDaFit(counts, pdata, "~ 0 + group", da_test = "wilcoxon"), entry)$results[[entry]]$top_table
    cpm <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts, group = pdata$group), method = "TMM"))
    reference <- stats::wilcox.test(cpm["G007", pdata$group == "A"], cpm["G007", pdata$group == "B"], exact = FALSE, correct = TRUE)
    expect_equal(table["G007", "PValue"], reference$p.value)
})
