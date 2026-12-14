# KIT-295 third run: harness-side tests of R1 (plan column), R2 (refused-cells list), D5 (the DA test per cell, the wx token). Synthetic inputs only.
root <- Sys.getenv("K317_ROOT", normalizePath("."))
kit <- file.path(root, "docs/qa/workflow-execution/kit")
source(file.path(kit, "kit-317/k317-cache-lib.R"))
source(file.path(kit, "kit-317/harness/k317-harness-lib.R"))
source(file.path(kit, "kit-295/plan-writer.R"))
source(file.path(kit, "kit-295/k295-lib.R"))

test_that("R1: the plan marks the PCA export cells (lowest-seed unit of each exemplar, none and groups_all_features, N1, design A, not limpa)", {
    f <- get0("k295PcaExport")
    expect_true(is.function(f))
    skip_if(!is.function(f))
    expect_true(f("p15", "p15-full", "prot_lfq", "none"))
    expect_true(f("seqc", "seqc-AGR", "trx_screen", "groups_all_features"))
    expect_true(f("lipid_full", "lipid_full-sp1", "lipid", "none"))
    expect_false(f("seqc", "seqc-BGI", "trx_screen", "none"))              # not the lowest-seed unit
    expect_false(f("p15", "p15-full", "prot_lfq", "ruv_all"))              # not one of the two options
    expect_false(f("p15", "p15-full", "prot_lfq", "none", variant = "N2"))
    expect_false(f("p15", "p15-full", "prot_lfq", "none", design = "BD"))
    expect_false(f("p15", "p15-full", "prot_dia_limpa", "none"))
})

test_that("D5: the DA test of a transcriptomics cell is limma-voom on the two large-group sets, edgeR QL elsewhere, Wilcoxon on the supplementary cells", {
    f <- get0("k295DaTestFor")
    expect_true(is.function(f))
    skip_if(!is.function(f))
    expect_identical(f("trx_screen", "qbal"), "limma_voom")
    expect_identical(f("trx_screen", "schurch-full"), "limma_voom")
    expect_identical(f("trx_screen", "seqc-AGR"), "edgeR_QL")
    expect_identical(f("trx_screen", "schurch-n6-d01"), "edgeR_QL")
    expect_identical(f("trx_screen", "qbal", variant = "WX"), "wilcoxon")
    expect_identical(f("prot_lfq", "p15-full"), "")
    expect_match(tryCatch({ f("trx_screen", "seqc-AGR", variant = "WX"); "no error" }, error = function(e) conditionMessage(e)), "k295_wx_unit")
    g <- get0("k295AppliedDaTest")
    expect_true(is.function(g))
    skip_if(!is.function(g))
    expect_identical(g(list(analyses = list(differential_abundance = list(model = list(model = "limma_voom"))))), "limma_voom")
    expect_true(is.na(g(list())))
})

test_that("R2: the refused-cells list names every cell that did not complete, with sha only for failed cells, and refuses when nothing was read", {
    f <- get0("k317RefusedCells")
    expect_true(is.function(f))
    skip_if(!is.function(f))
    d <- withr::local_tempdir()
    u <- file.path(d, "unit1")
    mkrec <- function(run, rec) { p <- file.path(u, "records", run); dir.create(p, recursive = TRUE); jsonlite::write_json(rec, file.path(p, "record.json"), auto_unbox = TRUE) }
    dir.create(u)
    cells <- data.frame(cell = 1:4, unit = "unit1", run = c("r_ok", "r_ref", "r_fail", "r_reset"), arm = "x", exit = c("completed", "refused", "failed", "completed"),
                        stop_reason = "", step = "", class = "", stringsAsFactors = FALSE)
    utils::write.table(cells, file.path(u, "cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    mkrec("r_ok", list(run = "r_ok", set = "s", unit = "unit1", option = "none", outcome = "completed", steps = list()))
    mkrec("r_ref", list(run = "r_ref", set = "s", unit = "unit1", option = "ruv_all", outcome = "refused", refusal_step = "normalise", refusal_class = "too_few_controls", reason = "refused_by_app", steps = list()))
    mkrec("r_fail", list(run = "r_fail", set = "s", unit = "unit1", option = "ruv_all", outcome = "failed",
                         steps = list(list(step = "normalise", outcome = "ok"), list(step = "da", outcome = "error", class = "simpleError", message_sha256 = "abc123"))))
    mkrec("r_reset", list(run = "r_reset", set = "s", unit = "unit1", option = "ruv_all", outcome = "invalid_option_reset", steps = list()))
    r <- f(d)
    expect_identical(names(r), c("run", "set", "unit", "option", "outcome", "condition_class", "reason_class", "message_sha256"))
    expect_setequal(r$run, c("r_ref", "r_fail", "r_reset"))
    expect_identical(r$outcome[r$run == "r_ref"], "refused")
    expect_identical(r$outcome[r$run == "r_fail"], "failed")
    expect_identical(r$outcome[r$run == "r_reset"], "reset")
    expect_identical(r$condition_class[r$run == "r_ref"], "too_few_controls")
    expect_identical(r$message_sha256[r$run == "r_fail"], "abc123")
    expect_identical(r$message_sha256[r$run == "r_ref"], "")
    expect_identical(nrow(f(d, exclude = "r_fail")), 2L)
    e <- withr::local_tempdir()
    expect_identical(tryCatch({ f(e); "no error" }, error = function(e) class(e)[[1L]]), "k317_refused_cells_no_cells")
    # all cells completed: an empty list is returned (the file is written, empty)
    cells$exit <- "completed"
    utils::write.table(cells[1L, ], file.path(u, "cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    expect_identical(nrow(f(d)), 0L)
})

test_that("D5: the wx token is a parsed request token", {
    expect_true("wx" %in% get0("K317_ONLY_TOKENS", ifnotfound = character()))
})

test_that("generator: 18 requests for the third run, wx cells only on qbal and schurch-full, --prefix names, the refused-cells script pinned", {
    skip_if(Sys.which("python3") == "")
    rscript <- file.path(R.home("bin"), "Rscript")
    withr::local_envvar(c(RSCRIPT = rscript))
    d <- withr::local_tempdir()
    o <- withr::with_dir(root, suppressWarnings(system2("python3", c("-I", shQuote(file.path(kit, "kit-317/harness/k317-make-requests.py")), "--out", shQuote(d), "--root", shQuote(root),
                                                                  "--prefix", "k295r3"), stdout = TRUE, stderr = TRUE)))
    expect_null(attr(o, "status"))
    reqs <- list.files(file.path(d, "requests"), "^k295r3.*[.]json$", full.names = TRUE)
    expect_length(reqs, 18L)
    txt <- vapply(reqs, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), "")
    with_wx <- reqs[grepl("wx=none", txt, fixed = TRUE)]
    expect_length(with_wx, 2L)
    expect_true(all(grepl("quartet-bal|schurch", basename(with_wx))))
})
