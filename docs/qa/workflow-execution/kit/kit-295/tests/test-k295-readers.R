# KIT-295 ticket test of the cell runner's readers on the package's own synthetic e2e fixtures (lifecycle
# read 2, point 4): no benchmark data, no lifecycle send. Run from the package root by `fixture-test.R`.
#   k fields of groups_all_features and legacy_automatic (proteomics, transcriptomics); none has none (LC-05)
#   the read of an assay the kernel refused (LC-02), the legacy "either" arm (LC-06)
#   the forced lipid identifier column through the real custom import (LC-01), with its negative control
root <- Sys.getenv("K295_ROOT")
stopifnot(nzchar(root))
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/k295-cell.R"))
fixtureCell <- utils::getFromNamespace("valFixtureCell", "msrval")

runFixture <- function(route, option, roles = list(), cell = NULL) {
    cell <- cell %||% fixtureCell(route, root)
    built <- k295Arm(option, route)
    cell$script <- k295AdjustScript(cell$script, route, option)
    out <- withr::local_tempdir(.local_envir = parent.frame())
    res <- msrval::valRunWorkflow(
        cell$script, cell$files, cell$design, arm = built$arm, helpers = msrval::valGuiHelpers(root),
        forced_inputs = cell$forced_inputs, uniprot_cache = cell$uniprot_cache,
        annotation = if (identical(cell$omic, "proteomics")) list(expected = "none"),
        tables_dir = NULL, work_dir = file.path(out, "work"), roles = roles, pkg_root = root,
        on_complete = function(ctx) k295Hook(ctx, route, option, out), record_messages = TRUE)
    list(res = res, out = out)
}
info <- function(r) paste(r$res$steps$step, r$res$steps$outcome, r$res$steps$head, r$res$steps$message, collapse = "; ")
# FT-4: print each step's head (the heads of FT-3's limpa runs were not shown)
printHeads <- function(r, label) message("heads ", label, ": ", paste(r$res$steps$step, r$res$steps$outcome, r$res$steps$head, sep = "=", collapse = "; "))

test_that("LC-06: legacy arms are 'either' on lipidomics and metabolomics, 'applied' elsewhere", {
    for (route in c("lipid_canonical", "metab_lc")) {
        expect_identical(k295Arm("legacy_automatic", route)$ruv, "either")
        expect_identical(k295Arm("legacy_manual", route)$ruv, "either")
    }
    for (route in c("prot_lfq", "prot_tmt", "trx_screen")) {
        expect_identical(k295Arm("legacy_automatic", route)$ruv, "applied")
    }
    expect_identical(k295CellRuv("metab_lc", "supplied_controls"), "factors_in_model")
    expect_identical(k295CellRuv("metab_lc", "legacy_automatic"), "correction")
    expect_identical(k295CellRuv("prot_lfq", "groups_all_features"), "correction")
    expect_identical(k295CellRuv("trx_screen", "none"), "off")
})

test_that("LC-05: proteomics k fields come from the normalisation step's saved value", {
    for (option in c("groups_all_features", "legacy_automatic")) {
        r <- runFixture("prot_lfq", option)
        expect_identical(r$res$exit, "completed", info = info(r))
        k <- r$res$value$k_proteomics
        expect_null(k$note, info = paste(option, utils::capture.output(str(k)), collapse = " "))
        expect_false(is.null(k$best_k), info = option)
        expect_false(is.na(k$best_k), info = option)
        expect_true("da" %in% r$res$value$tables)
        if (identical(option, "groups_all_features")) {
            expect_identical(k$ruv_design, "groups_all_features")
            expect_identical(k$ruv_k_rule, "num_sv_be")
        }
    }
    r <- runFixture("prot_lfq", "none")
    expect_identical(r$res$exit, "completed", info = info(r))
    expect_true(r$res$value$k_proteomics$best_k %in% c(NA, "NA") || !is.null(r$res$value$k_proteomics$note))
})

test_that("LC-05: transcriptomics k fields come from the app's RUV state", {
    for (option in c("groups_all_features", "legacy_automatic")) {
        r <- runFixture("trx_screen", option)
        expect_identical(r$res$exit, "completed", info = info(r))
        k <- r$res$value$k_trx
        expect_null(k$note, info = option)
        expect_null(k$error, info = paste(option, k$message))
        expect_false(is.null(k$k), info = option)
        expect_false(is.na(k$k), info = option)
        expect_true(all(c("da", "matrix_pre_ruv", "matrix") %in% r$res$value$tables))
    }
})

test_that("LC-02: a supplied list too short to give factors is read as 'off', not as an error", {
    cell <- fixtureCell("metab_lc", root)
    base <- runFixture("metab_lc", "none", cell = cell)
    expect_identical(base$res$exit, "completed", info = info(base))
    pre <- utils::read.delim(file.path(base$out, "matrix_pre_ruv.tsv"), check.names = FALSE,
                             stringsAsFactors = FALSE)
    ids <- unique(pre$feature_id)[1:2]
    r <- runFixture("metab_lc", "supplied_controls", roles = list(controls = ids), cell = cell)
    expect_identical(r$res$exit, "completed", info = info(r))
    v <- r$res$value
    expect_true(is.logical(v$assay_without_factors))
    expect_identical(v$ruv_read_as, if (v$assay_without_factors) "off" else "factors_in_model")
    expect_true(file.exists(file.path(r$out, "da.tsv")))
    message("LC-02 branch taken on the fixture: ",
            if (v$assay_without_factors) "assay refused (read as off)" else "factors present (read as factors_in_model)")
    legacy <- runFixture("metab_lc", "legacy_automatic", cell = cell)
    expect_true(legacy$res$exit %in% c("completed", "refused"), info = info(legacy))
})

# A synthetic two-assay custom lipid table of KIT-165's shape: feature_id, annotation, S_R01 to S_R12
lipidTable <- function(path, prefix, n = 40L, seed = 1L) {
    set.seed(seed)
    m <- matrix(round(stats::rlnorm(n * 12L, 12, 1)), nrow = n,
                dimnames = list(NULL, sprintf("S_R%02d", 1:12)))
    tab <- data.frame(feature_id = sprintf("%s_%03d", prefix, seq_len(n)),
                      annotation = c(sprintf("ITSD_std%d", 1:4), sprintf("PC 3%d:1", seq_len(n - 4L))),
                      m, check.names = FALSE, stringsAsFactors = FALSE)
    utils::write.table(tab, path, sep = "\t", quote = FALSE, row.names = FALSE)
    path
}

test_that("LC-01: the forced lipid identifier column lets the real custom import complete; without it the import stops", {
    dir <- withr::local_tempdir()
    files <- list(assay1 = lipidTable(file.path(dir, "neg.tsv"), "neg", seed = 1L),
                  assay2 = lipidTable(file.path(dir, "pos.tsv"), "pos", seed = 2L))
    design <- data.frame(sample = sprintf("S_R%02d", 1:12), group = rep(c("A", "B"), each = 6L),
                         stringsAsFactors = FALSE)
    prep_env <- new.env(parent = globalenv())
    sys.source(file.path(root, "docs/qa/workflow-execution/kit/kit-165/prepare.R"), envir = prep_env)
    unit <- list(assays = c("LCMS_Neg", "LCMS_Pos"), import_tool = "custom",
                 import_values = prep_env$IMPORT_VALUES, contrast_pairs = list(c("B", "A")),
                 files = files, design = design)
    wc <- prep_env$workflowCall(unit, route = "lipid_canonical")
    expect_identical(names(wc$forced_inputs), "lipid_id_col_custom")
    script <- do.call(msrval::valActionScript, c(wc$script_args, list(ruv = "skip")))
    go <- function(forced) {
        out <- withr::local_tempdir(.local_envir = parent.frame())
        msrval::valRunWorkflow(script, wc$files, wc$design, arm = msrval::valArmRuvOff(),
                               helpers = msrval::valGuiHelpers(root), forced_inputs = forced,
                               work_dir = file.path(out, "work"), pkg_root = root, record_messages = TRUE)
    }
    with_forced <- go(wc$forced_inputs)
    imp <- with_forced$steps[with_forced$steps$step == "import", ]
    expect_identical(imp$outcome, "ok", info = paste(with_forced$steps$step, with_forced$steps$outcome, collapse = "; "))
    without <- go(list())
    imp0 <- without$steps[without$steps$step == "import", ]
    expect_false(identical(imp0$outcome, "ok"))
})

test_that("lifecycle read 3: DIA with limpa's RUV product is read (covariates and correction modes)", {
    r <- runFixture("prot_dia_limpa", "legacy_covariates")
    printHeads(r, "limpa legacy_covariates")
    expect_identical(r$res$exit, "completed", info = info(r))
    k <- r$res$value$k_proteomics
    expect_null(k$note, info = paste(utils::capture.output(utils::str(k)), collapse = " "))
    expect_identical(k$product, "ruv_covariates_science")
    expect_identical(k$state, "ruv_covariates")
    expect_false(is.na(k$best_k))
    expect_true(k295KFound(r$res$value, "prot_dia_limpa"))
    for (option in c("legacy_correction", "groups_all_features")) {
        r2 <- runFixture("prot_dia_limpa", option)
        printHeads(r2, paste("limpa", option))
        expect_true(r2$res$exit %in% c("completed", "refused"), info = info(r2))
        if (identical(r2$res$exit, "completed")) {
            k2 <- r2$res$value$k_proteomics
            expect_null(k2$note, info = option)
            expect_false(is.na(k2$best_k), info = option)
            if (identical(option, "legacy_correction")) expect_identical(k2$state, "ruv_corrected")
            if (identical(option, "groups_all_features")) expect_identical(k2$ruv_k_rule, "num_sv_be")
        }
        message("limpa fixture, ", option, ": ", r2$res$exit)
    }
})

test_that("lifecycle read 4: the counted-request guard accepts a value, or 'not applied' with a reason", {
    expect_true(k295KFound(list(k_proteomics = list(best_k = "1")), "prot_lfq"))
    expect_false(k295KFound(list(k_proteomics = list(best_k = "NA")), "prot_lfq"))
    expect_false(k295KFound(list(k_proteomics = list(best_k = "NA", ruv_applied = "FALSE")), "prot_lfq"))
    expect_true(k295KFound(list(k_proteomics = list(best_k = "NA", ruv_applied = "FALSE",
                                                    ruv_not_applied_reason = "the k rule found no unwanted factor")), "prot_lfq"))
    expect_false(k295KFound(list(k_proteomics = list(note = "no RUV product found")), "prot_lfq"))
    expect_false(k295KFound(list(k_proteomics = list(error = "x")), "prot_dia_limpa"))
    expect_false(k295KFound(list(k_proteomics = NULL), "prot_tmt"))
    expect_false(k295KFound(NULL, "prot_lfq"))
    expect_true(k295KFound(list(k_trx = list(k = "2")), "trx_screen"))
    expect_false(k295KFound(list(k_trx = list(k = "NA")), "trx_screen"))
    expect_true(k295KFound(list(k_trx = list(k = "NA", applied = "FALSE", reason = "k = 0")), "trx_screen"))
    expect_false(k295KFound(list(k_trx = list(note = "no trx_ruvs state")), "trx_screen"))
    expect_false(k295KFound(list(), "metab_lc"))
    expect_true(k295KFound(list(assay_without_factors = TRUE), "metab_lc"))
    expect_true(k295KFound(list(k_omics = list(source = "ruv.tsv", k = "4")), "metab_lc"))
    expect_false(k295KFound(list(k_omics = list(source = "ruv.tsv", k = "NA")), "lipid_canonical"))
    expect_false(k295KFound(list(k_omics = list(note = "no product with best_k")), "lipid_canonical"))
    expect_true(k295KFound(list(k_omics = list(k = "NA,NA", applied = "FALSE,FALSE", reason = "no_factor_supported,no_usable_controls")), "metab_lc"))
    out <- withr::local_tempdir()
    withr::local_envvar(K295_OUT = out)
    path <- k295GuardStop("run1", "prot_lfq", "groups_all_features", list(k_proteomics = list(note = "none")))
    expect_true(file.exists(path))
    expect_error(k295RunCell(list(run = "run2", option = "none")), "k295_guard_stopped")
})

test_that("lifecycle read 4: limpa legacy_correction completes after the head declaration and its k is read", {
    r <- runFixture("prot_dia_limpa", "legacy_correction")
    printHeads(r, "limpa legacy_correction (strict)")
    expect_identical(r$res$exit, "completed", info = info(r))
    k <- r$res$value$k_proteomics
    expect_null(k$note, info = paste(utils::capture.output(utils::str(k)), collapse = " "))
    expect_identical(k$state, "ruv_corrected")
    expect_identical(k$product, "ruv_covariates_science")
    expect_false(is.na(k$best_k))
    expect_true(k295KFound(r$res$value, "prot_dia_limpa"))
    heads <- r$res$steps$head[r$res$steps$step == "ruv_covariates"]
    expect_identical(heads, "ruv_corrected")
})

test_that("lifecycle read 4: the omics guard on the metab_lc fixture (legacy arm, refused design)", {
    cell <- fixtureCell("metab_lc", root)
    legacy <- runFixture("metab_lc", "legacy_automatic", cell = cell)
    printHeads(legacy, "metab legacy_automatic")
    message("metab legacy_automatic: ", legacy$res$exit, "; k_omics: ",
            paste(utils::capture.output(utils::str(legacy$res$value$k_omics)), collapse = " "))
    if (identical(legacy$res$exit, "completed") && !isTRUE(legacy$res$value$assay_without_factors)) {
        expect_true(k295KFound(legacy$res$value, "metab_lc"), info = info(legacy))
    }
    base <- runFixture("metab_lc", "none", cell = cell)
    pre <- utils::read.delim(file.path(base$out, "matrix_pre_ruv.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
    r <- runFixture("metab_lc", "supplied_controls", roles = list(controls = unique(pre$feature_id)[1:2]), cell = cell)
    expect_identical(r$res$exit, "completed", info = info(r))
    expect_true(k295KFound(r$res$value, "metab_lc"))
})
