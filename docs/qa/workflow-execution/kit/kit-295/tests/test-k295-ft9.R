# KIT-295 FT-9 (Declaration read 2): the hook writes W into ruv.tsv on the proteomics, transcriptomics and limpa fixtures.
root <- Sys.getenv("K295_ROOT")
stopifnot(nzchar(root))
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/k295-cell.R"))
fixtureCell <- utils::getFromNamespace("valFixtureCell", "msrval")
info <- function(r) paste(r$res$steps$step, r$res$steps$outcome, r$res$steps$message, collapse = "; ")
# FT-9 (Declaration read 2): W written into ruv.tsv by the hook on the proteomics, transcriptomics and limpa fixtures
fixtureW <- function(route, option) {
    cell <- fixtureCell(route, root)
    built <- k295Arm(option, route)
    cell$script <- k295AdjustScript(cell$script, route, option)
    out <- withr::local_tempdir(.local_envir = parent.frame())
    res <- msrval::valRunWorkflow(
        cell$script, cell$files, cell$design, arm = built$arm, helpers = msrval::valGuiHelpers(root),
        forced_inputs = cell$forced_inputs, uniprot_cache = cell$uniprot_cache,
        annotation = if (identical(cell$omic, "proteomics")) list(expected = "none"), tables_dir = NULL,
        work_dir = file.path(out, "work"), pkg_root = root,
        on_complete = function(ctx) k295Hook(ctx, route, option, out), record_messages = TRUE)
    list(res = res, out = out)
}
for (case in list(c("prot_lfq", "groups_all_features", "W1"), c("trx_screen", "groups_all_features", "W_1"),
                  c("prot_dia_limpa", "legacy_covariates", "W1"))) {
    local({
        route <- case[[1L]]; option <- case[[2L]]; first <- case[[3L]]
        test_that(sprintf("FT-9: W is written into ruv.tsv (%s, %s)", route, option), {
            r <- fixtureW(route, option)
            expect_identical(r$res$exit, "completed", info = info(r))
            ruv <- utils::read.delim(file.path(r$out, "ruv.tsv"), stringsAsFactors = FALSE)
            w <- ruv[ruv$fallback %in% "w_from_design_matrix", ]
            message("FT-9 ", route, " ", option, ": W rows ", nrow(w), "; factors ", paste(unique(w$factor), collapse = ","),
                    "; k ", paste(unique(w$k), collapse = ","), "; hook ", paste(names(r$res$value$w_from_design), unlist(r$res$value$w_from_design), sep = "=", collapse = ","))
            expect_true(nrow(w) > 0L)
            expect_true(first %in% w$factor)
            expect_true(is.numeric(w$w))
            expect_identical(r$res$value$w_from_design$n_factors, length(unique(w$factor)))
        })
    })
}
test_that("FT-9: a legacy proteomics cell and a none cell write no W", {
    for (option in c("legacy_automatic", "none")) {
        r <- fixtureW("prot_lfq", option)
        expect_identical(r$res$exit, "completed", info = info(r))
        ruv <- if (file.exists(file.path(r$out, "ruv.tsv"))) utils::read.delim(file.path(r$out, "ruv.tsv"), stringsAsFactors = FALSE)
        expect_false(any(ruv$fallback %in% "w_from_design_matrix"), info = option)
    }
})
