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
    res <- msrval::valRunWorkflow(
        cell$script, cell$files, cell$design, arm = built$arm, helpers = msrval::valGuiHelpers(root),
        forced_inputs = cell$forced_inputs, uniprot_cache = cell$uniprot_cache, tables_dir = NULL,
        work_dir = file.path(out, "work"), roles = roles, pkg_root = root,
        on_complete = function(ctx) k295Hook(ctx, "metab_lc", option, out, runner_ids = roles$controls),
        record_messages = TRUE)
    list(res = res, out = out)
}
info <- function(r) paste(r$res$steps$step, r$res$steps$outcome, r$res$steps$message, collapse = "; ")

test_that("a supplied list with an id that contains a space: the app's listed count is compared with the runner's", {
    cell <- fixtureCell("metab_lc", root)
    base <- run2("none", cell = cell)
    expect_identical(base$res$exit, "completed", info = info(base))
    pre <- utils::read.delim(file.path(base$out, "matrix_pre_ruv.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
    ids <- c(unique(pre$feature_id)[1:3], "Alpha beta")
    r <- run2("supplied_controls", roles = list(controls = ids), cell = cell)
    cc <- r$res$value$controls_check
    message("FT-7 supplied with a spaced id: exit ", r$res$exit, "; controls_check: ", paste(names(cc), unlist(cc), sep = "=", collapse = ", "))
    expect_false(is.null(cc), info = info(r))
    expect_identical(cc$runner_listed, 4L)
    expect_false(is.na(cc$app_listed))
})

test_that("a supplied list of ids none of which is a feature: ends at norm with a mapped class, no later step ran", {
    cell <- fixtureCell("metab_lc", root)
    r <- run2("supplied_controls", roles = list(controls = c("Alpha beta", "Gamma delta")), cell = cell)
    message("FT-7 two spaced ids: exit ", r$res$exit, "; steps: ", info(r))
    expect_false(identical(r$res$exit, "completed"))
    mp <- k295MapRefusal(r$res$steps)
    expect_identical(mp$step, "norm")
    expect_identical(mp$class, "omics_ruv_controls_unmatched")
    st <- as.character(r$res$steps$step); oc <- as.character(r$res$steps$outcome)
    expect_false(any(oc[seq_along(st) > match("norm", st)] %in% c("ok", "refused")))
    cm <- k295ControlsCheckFromMessage(r$res$steps, c("Alpha beta", "Gamma delta"))
    message("FT-7 controls check from the message: ", paste(names(cm), unlist(cm), sep = "=", collapse = ", "))
    expect_identical(cm$runner_listed, 2L)
    expect_false(is.na(cm$app_listed))
})
