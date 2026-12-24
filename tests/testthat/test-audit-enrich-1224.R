# Audit probe (branch audit-enrich-1224 only). Prints; asserts nothing about the lane's code.
auditSource <- function(file) for (e in parse(testthat::test_path(file))) {
    if (!(is.call(e) && identical(e[[1L]], as.name("test_that")))) eval(e, globalenv())
}
auditOut <- function(...) cat("AUDIT|", ..., "\n", file = stderr())
auditTxt <- function(x) gsub("\n+", " / ", x)
suppressWarnings(auditSource("test-omic-enrich-module.R"))
zipText <- function(name) function(ctx) {
    path <- ctx$read("download_enrichment_results"); out <- tempfile(); utils::unzip(path, exdir = out)
    auditOut(name, "ZIP:", paste(list.files(out), collapse = ","), auditTxt(paste(readLines(file.path(out, list.files(out, "txt$")[1L])), collapse = "\n")))
}
status <- function(name) function(ctx) auditOut(name, "STATUS:", auditTxt(ctx$read("enrichment_status")))
sel <- function(...) function(ctx) ctx$set(...)

test_that("A1 run, edits, second run, failed save", {
    w1 <- omicEnrichW1CaseSpec("gprofiler", environment())[[1L]]
    seen <- omicEnrichW1Drive(w1$setup, c(w1$steps[c("da", "open", "select")], list(run1 = omicEnrichW1Run(1L),
        s1 = status("run1"), e1 = sel(organism_taxid = "999999", up_cutoff = 1), s2 = status("edited"), z2 = zipText("edited"),
        run2 = omicEnrichW1Run(2L), s3 = status("run2 clusterProfiler"), z3 = zipText("run2"),
        e2 = sel(organism_taxid = "10090", up_cutoff = 0.5),
        failed = function(ctx) {
            testthat::local_mocked_bindings(commitWorkflowEnrichmentProduct = function(manager, ...) stop("disk full"),
                .package = "MultiScholaR")
            omicEnrichW1Run(3L)(ctx)
        }, s4 = status("run3 mouse, save failed"), z4 = zipText("run3 mouse, save failed"),
        blank = sel(up_cutoff = NA), run5 = omicEnrichW1Run(4L), neg = sel(up_cutoff = 0, down_cutoff = -1), run6 = omicEnrichW1Run(5L),
        s6 = status("after refusals"))))
    for (n in names(seen)) { auditOut(n, "NOTES:", paste(seen[[n]]$notes, collapse = " || "), "ERR:", paste(seen[[n]]$errors, collapse = "|"))
        auditOut(n, "FILES:", paste(grep("enrich", names(seen[[n]]$files), value = TRUE), collapse = ","))
        auditOut(n, "GP-PLOT:", substr(seen[[n]]$values[["gprofiler_plot"]], 1, 120), "CP-PLOT:", substr(seen[[n]]$values[["clusterprofiler_plot"]], 1, 120)) }
    expect_true(TRUE)
})

test_that("A2 stored results, both rules, count after the store", {
    suppressWarnings(auditSource("test-kit208-gprofiler-identifiers.R"))
    src <- deparse(k208Project)
    src <- sub("    da_file <- list.files", "    restored <- withDIAStateScope(manager, function() restoreWorkflowEnrichment(manager, omicGuiConfig(\"proteomics\")$enrichment)); auditKeep <<- restored; da_file <- list.files", src, fixed = TRUE)
    src <- sub("correction_method = \"gSCS\"", "significance_rule = auditRule, correction_method = \"gSCS\"", src, fixed = TRUE)
    f <- eval(parse(text = src), globalenv()); environment(f) <- globalenv()
    for (rule in c("bh_whole_family", "qvalue")) {
        assign("auditRule", rule, globalenv())
        root <- withr::local_tempdir(); k208Offline()
        p <- f(root, annotations = k208Annotations(), taxon = "562")
        auditOut(rule, "error:", if (is.null(p$error)) "none" else conditionMessage(p$error))
        fresh <- p$run$contrasts[[1L]]$clusterprofiler_results
        again <- auditKeep$all_enrichment_results[[1L]]$clusterprofiler_results
        for (x in list(run = fresh, reopened = again)) { auditOut(rule, "rows", paste(names(table(x$directionality)), table(x$directionality), collapse = " "),
            "counts", paste(unlist(attr(x, "term_counts")), collapse = " "), "|", paste(protEnrichSignificantLines(attr(x, "term_counts"), character()[c("up","down")]), collapse = " ")) }
        auditOut(rule, "tables equal", identical(fresh, again))
    }
    expect_true(TRUE)
})
