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

test_that("report step: the per-unit checks are collated into one table (unit, check, result, n_cells_compared); an empty read is refused", {
    f <- get0("k317CollateChecks")
    expect_true(is.function(f))
    skip_if(!is.function(f))
    d <- withr::local_tempdir()
    for (u in c("uB", "uA")) {
        dir.create(file.path(d, u))
        utils::write.table(data.frame(check = c("da_test_applied_equals_requested", "contrast_labels_all_mapped"), result = c("TRUE", if (u == "uA") "FALSE" else "TRUE"),
                                      n_cells_compared = c("8", "3")), file.path(d, u, "checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    r <- f(d)
    expect_identical(names(r), c("unit", "check", "result", "n_cells_compared"))
    expect_identical(r$unit, c("uA", "uA", "uB", "uB"))
    expect_identical(r$result[r$unit == "uA" & r$check == "contrast_labels_all_mapped"], "FALSE")
    expect_identical(r$result[r$check == "da_test_applied_equals_requested"], c("TRUE", "TRUE"))
    expect_identical(tryCatch({ f(withr::local_tempdir()); "no error" }, error = function(e) class(e)[[1L]]), "k317_collate_checks_none")
})

test_that("report step: the report request runs the report filter, the refused-cells list and the checks collation per request", {
    skip_if(Sys.which("python3") == "")
    mk <- file.path(kit, "kit-295/run3-report/make-report-request.py")
    expect_true(file.exists(mk))
    skip_if(!file.exists(mk))
    d <- withr::local_tempdir()
    inp <- file.path(d, "in")
    for (r in c("k295r3-r1a-dia", "k295r3-r2-lfq-tmt")) {
        n <- if (r == "k295r3-r2-lfq-tmt") 3L else 1L
        for (i in seq_len(n)) dir.create(file.path(inp, r, "scripts", i, "out", paste0("u", i)), recursive = TRUE)
        for (i in seq_len(n)) writeLines("run\tx", file.path(inp, r, "scripts", i, "out", paste0("u", i), "cells.tsv"))
        sc <- file.path(inp, r, "scripts", n + 1L, "out"); dir.create(sc, recursive = TRUE)
        writeLines("run\toption\treplica", file.path(sc, "plan-columns.tsv")); writeLines(character(), file.path(sc, "replica-runs.txt"))
    }
    out <- file.path(d, "req.json")
    withr::local_dir(d)
    o <- suppressWarnings(system2("python3", c("-I", shQuote(mk), "--inputs", "in", "--package-commit", strrep("a", 40), "--out", shQuote(out)), stdout = TRUE, stderr = TRUE))
    expect_null(attr(o, "status"))
    skip_if(!file.exists(out))
    q <- jsonlite::read_json(out, simplifyVector = FALSE)
    paths <- vapply(q$scripts, function(s) basename(s$path), "")
    expect_identical(paths, rep(c("k317-report-filter.R", "k317-refused-cells.R", "k317-collate-checks.R"), 2L))
    refused <- Filter(function(s) basename(s$path) == "k317-refused-cells.R", q$scripts)
    expect_length(refused[[2L]]$args, 1L + 3L + 2L)      # out file, the three counted folders of r2, --exclude and its file
    expect_identical(refused[[1L]]$args[[2L]], "in/k295r3-r1a-dia/scripts/1/out")
})

test_that("L0 generator: the run's own cell list and maps give 3 requests; the qbal and schurch-full cells carry the wx token; the maps drop call_counts only for those two units", {
    skip_if(Sys.which("python3") == "")
    gen_py <- file.path(kit, "kit-317/harness/k317-make-requests.py")
    cells <- file.path(kit, "kit-295/run3-l0/l0-cells.tsv")
    expect_true(file.exists(cells))
    skip_if(!file.exists(cells))
    withr::local_envvar(c(RSCRIPT = file.path(R.home("bin"), "Rscript")))
    d <- withr::local_tempdir()
    man <- file.path(root, "docs/qa/kit-317/baseline-091/manifest.tsv")
    rel <- function(p) sub(paste0("^", normalizePath(root), "/"), "", normalizePath(p))
    o <- withr::with_dir(root, suppressWarnings(system2("python3", c("-I", shQuote(gen_py), "--root", shQuote(root), "--out", shQuote(file.path(d, "o")), "--prefix", "k295r3", "--l0",
        "--baseline-root", "docs/qa/kit-317/baseline-091", "--manifest-sha256", digest::digest(file = man, algo = "sha256"),
        "--l0-cells", rel(cells), "--l0-map-dir", rel(dirname(cells))), stdout = TRUE, stderr = TRUE)))
    expect_null(attr(o, "status"))
    reqs <- list.files(file.path(d, "o", "requests"), "^k295r3-l0-.*[.]json$", full.names = TRUE)
    expect_length(reqs, 3L)
    skip_if(length(reqs) != 3L)
    txt <- paste(unlist(lapply(reqs, readLines, warn = FALSE)), collapse = "\n")
    expect_equal(lengths(regmatches(txt, gregexpr("wx=none", txt, fixed = TRUE))), 2L)
    mb <- utils::read.delim(file.path(dirname(cells), "l0-map-b.tsv"), colClasses = "character", quote = "")
    big <- grepl("\\|(qbal|schurch-full)\\|", mb$l0_key) & mb$kind == "baseline"
    expect_false(any(grepl("call_counts", mb$fields[big])))
    expect_true(any(grepl("call_counts", mb$fields[!big])))
})


# ---- KIT-295 run 3 correction after the results audit (VAL-981, VAL-982; R3-01, R3-02, R3-03) ----------------------------------------------------
msrval_ns <- function() {
    old <- setwd(root); on.exit(setwd(old), add = TRUE)
    source(file.path(kit, "kit-295/k295-lib.R"))
    k295Prelude()
    asNamespace("msrval")
}

test_that("R3-02: the DA map of proteomics, lipidomics and metabolomics reads the app's Benjamini-Hochberg column and says BH", {
    ns <- msrval_ns()
    expect_identical(ns$valDaMap("proteomics")$s_own, "fdr_value_bh_adjustment")
    expect_identical(ns$valDaMap("lipidomics")$s_own, "fdr_value_bh")
    expect_identical(ns$valDaMap("metabolomics")$s_own, "fdr_value_bh")
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) expect_identical(ns$valDaMap(omic)$call_statistic, "BH")
    expect_identical(ns$valDaMap("transcriptomics")$s_own, "FDR")
})

test_that("R3-02: valReadDa calls on the BH column, not on fdr_qvalue, and refuses a table without the BH column", {
    ns <- msrval_ns()
    d <- withr::local_tempdir()
    tab <- data.frame(Protein.Group = c("P1", "P2", "P3"), log2FC = c(1.5, -0.2, -2), raw_pvalue = c(0.001, 0.1, 0.01), fdr_qvalue = c(0.01, 0.2, 0.04),
                      fdr_value_bh_adjustment = c(0.02, 0.3, 0.06), comparison = "A-B", log2norm.s1 = c(10, 11, 12), check.names = FALSE)
    utils::write.table(tab, file.path(d, "da_proteins_A-B_long_annot.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    r <- ns$valReadDa(d, "proteomics", 0.05, 0)
    expect_identical(r$s_own, c(0.02, 0.3, 0.06))
    expect_identical(unique(r$call_statistic), "BH")
    expect_identical(r$called_own, c(TRUE, FALSE, FALSE))
    d2 <- withr::local_tempdir()
    utils::write.table(tab[, names(tab) != "fdr_value_bh_adjustment"], file.path(d2, "da_proteins_A-B_long_annot.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    expect_true(tryCatch({ ns$valReadDa(d2, "proteomics", 0.05, 0); FALSE }, error = function(e) inherits(e, "val_spec_invalid")))
})

test_that("R3-01: the proteomics design step declares technical replicates on the TMT route only", {
    ns <- msrval_ns()
    seen <- function(route) {
        got <- NULL
        api <- list(design_overrides = function() NULL, design = function(prefix, tech_rep, match) got <<- tech_rep)
        step <- Filter(function(s) identical(s$id, "design"), ns$valActionScript(route)$steps)[[1L]]
        step$run(api)
        got
    }
    expect_true(seen("prot_tmt"))
    for (route in c("prot_dia", "prot_dia_limpa", "prot_lfq", "prot_lfq_fragpipe")) expect_false(seen(route))
})

test_that("R3-03: a design option whose applied design is not the requested one is degraded; the k guard no longer reads applied none as k = 0", {
    old <- setwd(root); on.exit(setwd(old), add = TRUE)
    source(file.path(kit, "kit-295/k295-cell.R"))
    f <- get0("k295DesignDegraded")
    expect_true(is.function(f))
    skip_if(!is.function(f))
    expect_true(f("technical_replicates", "none"))
    expect_true(f("groups_all_features", NA_character_))
    expect_true(f("supplied_controls", character()))
    expect_true(f("first_pass_nulls", "groups_all_features"))
    expect_false(f("technical_replicates", "technical_replicates"))
    expect_false(f("none", "none"))
    expect_false(f("legacy_manual", NA_character_))
    expect_false(f("batch_in_model", "none"))                       # the batch options keep their own reset rule
    expect_false(k295KFound(list(applied_design = "none", k_proteomics = list(note = "no product with best_k")), "prot_tmt"))
    expect_true(k295KFound(list(k_proteomics = list(best_k = "1")), "prot_lfq"))
})
