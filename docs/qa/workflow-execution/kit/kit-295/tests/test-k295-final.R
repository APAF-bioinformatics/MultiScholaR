# KIT-295 lifecycle read 7: the runner fixes proved on the metab_lc fixture (FT-type evidence, no lifecycle send, no benchmark
# data): a supplied id that contains a space, the app's listed and found counts against the runner's list, the refusal
# mapped from the steps (class, step norm, no later step ran) and the sanitised record.
root <- Sys.getenv("K295_ROOT")
stopifnot(nzchar(root))
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/k295-cell.R"))
fixtureCell <- utils::getFromNamespace("valFixtureCell", "msrval")

run2 <- function(option, roles = list(), cell) {
    built <- k295Arm(option, "metab_lc")
    cell$script <- k295AdjustScript(cell$script, "metab_lc", option)
    out <- withr::local_tempdir(.local_envir = parent.frame())
    log <- utils::capture.output(res <- msrval::valRunWorkflow(
        cell$script, cell$files, cell$design, arm = built$arm, helpers = msrval::valGuiHelpers(root),
        forced_inputs = cell$forced_inputs, uniprot_cache = cell$uniprot_cache, tables_dir = NULL,
        work_dir = file.path(out, "work"), roles = roles, pkg_root = root,
        on_complete = function(ctx) k295Hook(ctx, "metab_lc", option, out, runner_ids = roles$controls),
        record_messages = TRUE))
    writeLines(log)
    list(res = res, out = out, log = log)
}
info <- function(r) paste(r$res$steps$step, r$res$steps$outcome, r$res$steps$message, collapse = "; ")

test_that("a supplied list of ids that completed before, then the same with a spaced id: the app's counts against the runner's", {
    cell <- fixtureCell("metab_lc", root)
    base <- run2("none", cell = cell)
    expect_identical(base$res$exit, "completed", info = info(base))
    pre <- utils::read.delim(file.path(base$out, "matrix_pre_ruv.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
    ids <- unique(pre$feature_id)[1:2]
    r <- run2("supplied_controls", roles = list(controls = ids), cell = cell)
    cc <- r$res$value$controls_check
    message("FT-7b two real ids: exit ", r$res$exit, "; controls_check: ", paste(names(cc), unlist(cc), sep = "=", collapse = ", "))
    expect_identical(r$res$exit, "completed", info = info(r))
    expect_false(is.null(cc))
    expect_identical(cc$runner_listed, 2L)
    r2 <- run2("supplied_controls", roles = list(controls = c(ids, "Alpha beta")), cell = cell)
    cc2 <- if (!is.null(r2$res$value$controls_check)) r2$res$value$controls_check else
        k295ControlsCheckFromMessage(r2$res$steps, c(ids, "Alpha beta"), r2$log)
    message("FT-7b two real ids and a spaced id: exit ", r2$res$exit, "; controls_check: ", paste(names(cc2), unlist(cc2), sep = "=", collapse = ", "))
    expect_identical(cc2$runner_listed, 3L)
})

test_that("a supplied list of ids none of which is a feature: ends at norm with a mapped class, no later step ran", {
    cell <- fixtureCell("metab_lc", root)
    r <- run2("supplied_controls", roles = list(controls = c("Alpha beta", "Gamma delta")), cell = cell)
    message("FT-7b two spaced ids: exit ", r$res$exit, "; steps: ", info(r))
    expect_false(identical(r$res$exit, "completed"))
    mp <- k295MapRefusal(r$res$steps)
    expect_identical(mp$step, "norm")
    expect_identical(mp$class, "omics_ruv_controls_unmatched")
    st <- as.character(r$res$steps$step); oc <- as.character(r$res$steps$outcome)
    expect_false(any(oc[seq_along(st) > match("norm", st)] %in% c("ok", "refused")))
    cm <- k295ControlsCheckFromMessage(r$res$steps, c("Alpha beta", "Gamma delta"), r$log)
    message("FT-7b controls check from the app's log: ", paste(names(cm), unlist(cm), sep = "=", collapse = ", "))
    expect_identical(cm$runner_listed, 2L)
    expect_false(is.null(cm)); expect_false(is.na(cm$app_listed))
})

test_that("da-counts on the metab_lc fixture's none cell: counts only, the tested number equals the non-NA p of da.tsv", {
    cell <- fixtureCell("metab_lc", root)
    base <- run2("none", cell = cell)
    expect_identical(base$res$exit, "completed", info = info(base))
    da <- utils::read.delim(file.path(base$out, "da.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
    ct <- k295DaCounts(da, k295KValue(base$res$value))
    message("FT da-counts: ", paste(utils::capture.output(print(ct)), collapse = " | "))
    expect_identical(nrow(ct), nrow(unique(da[, c("assay", "contrast")])))
    expect_identical(sum(ct$tested), sum(!is.na(da$p)))
    expect_true(all(ct$significant <= ct$tested)); expect_true(all(ct$up + ct$down == ct$significant))
    expect_false(any(c("feature_id", "log2fc", "p") %in% names(ct)))
})

test_that("controls-trace on the metab_lc fixture: a none cell with a supplied list of real and absent names writes names and TRUE or FALSE only", {
    cell <- fixtureCell("metab_lc", root)
    base <- run2("none", cell = cell)
    pre <- utils::read.delim(file.path(base$out, "matrix_pre_ruv.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
    ids <- c(unique(pre$feature_id)[1:2], "No such metabolite")
    r <- withCallingHandlers({
        built <- k295Arm("none", "metab_lc")
        cell$script <- k295AdjustScript(cell$script, "metab_lc", "none")
        out <- withr::local_tempdir()
        res <- msrval::valRunWorkflow(cell$script, cell$files, cell$design, arm = built$arm, helpers = msrval::valGuiHelpers(root),
            forced_inputs = cell$forced_inputs, uniprot_cache = cell$uniprot_cache, tables_dir = NULL, work_dir = file.path(out, "work"),
            roles = list(controls = ids), pkg_root = root,
            on_complete = function(ctx) k295Hook(ctx, "metab_lc", "none", out, rec_dir = out, runner_ids = ids), record_messages = TRUE)
        list(res = res, out = out)
    })
    message("FT trace: exit ", r$res$exit)
    expect_identical(r$res$exit, "completed", info = info(r))
    tr <- utils::read.delim(file.path(r$out, "controls-trace.tsv"), stringsAsFactors = FALSE)
    message("FT trace rows: ", paste(utils::capture.output(print(table(tr$state, tr$present))), collapse = " | "))
    expect_identical(names(tr), c("control", "state", "present"))
    expect_true(all(tr$present[tr$control == "No such metabolite"] == FALSE))
    expect_true(any(tr$present[tr$control != "No such metabolite"]))
})
