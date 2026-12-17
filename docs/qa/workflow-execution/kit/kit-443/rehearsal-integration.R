# KIT-443 section 7 step 3, the runner dry run of the integration on the P2 fixture outputs (RNA and the two metabolomics assays only; no
# proteomics, no STRING). Instrument rehearsal: only the check table is read. Synthetic data only (the P2 driver's fixture mode).
#
# Usage (run-tests `scripts`, cwd = package root, MultiScholaR installed): Rscript rehearsal-integration.R <p2 out dir> <out dir>
#   <p2 out dir> is the output folder of `p2-driver.R <dir> --mode fixture --omics rna,metab` run before in the same job.
# It scans <p2 out dir>/integration, imports it, trains the model once at the shipped defaults (real MOFA2), builds the Results and checks the
# pairing gate of the frozen I3 (K443P2-02): every row `tested`, 720 arrangements, p_floor 1/720, `adjusted_over` = the number of factors, BH;
# the sample counts (RNA 11, each metabolomics assay 12, Sera_4 missing in RNA only); Factor1 and whether it has the largest summed variance.
# Exit 0 when every check passes.
argv <- commandArgs(trailingOnly = TRUE)
p2_out <- normalizePath(argv[[1L]], mustWork = TRUE)
out_dir <- argv[[2L]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_dir <- normalizePath(out_dir)
say <- function(...) cat(format(Sys.time(), "%H:%M:%S "), sprintf(...), "\n", sep = "")
checks <- list()
note <- function(name, ok, detail = "") {
    checks[[length(checks) + 1L]] <<- data.frame(check = name, ok = isTRUE(ok), detail = as.character(detail)[[1L]], stringsAsFactors = FALSE)
    say("%s %s %s", if (isTRUE(ok)) "PASS" else "FAIL", name, detail)
}
write_checks <- function() utils::write.table(do.call(rbind, checks), file.path(out_dir, "checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
fn <- function(name) get(name, ns)

# The run-tests runner has no Python with mofapy2 (run 50032888650: integration_mofa_unavailable, no result). A throw-away virtual environment
# with the versions the bundle pins (packaging/python/requirements.txt: mofapy2 0.7.3, numpy 1.26.4, pandas 2.2.1, scipy 1.12.0, h5py 3.10.0,
# scikit-learn 1.4.0, dtw-python 1.3.1; hashes not used here, the runner's CPython is 3.10 not 3.12) is made and named to reticulate before the
# package loads. Instrument step only; the model code is the package's own.
setup_python <- function() {
    venv <- file.path(tempdir(), "k443-mofa-venv")
    pins <- c("mofapy2==0.7.3", "numpy==1.26.4", "pandas==2.2.1", "scipy==1.12.0", "h5py==3.10.0", "scikit-learn==1.4.0", "dtw-python==1.3.1")
    r1 <- system2("python3", c("-m", "venv", venv), stdout = TRUE, stderr = TRUE)
    py <- file.path(venv, "bin", "python")
    if (!file.exists(py)) return(list(ok = FALSE, detail = paste("venv failed:", paste(tail(r1, 3), collapse = " | "))))
    r2 <- system2(py, c("-m", "pip", "install", "--quiet", "--no-input", "--disable-pip-version-check", pins), stdout = TRUE, stderr = TRUE)
    st <- attr(r2, "status") %||% 0L
    if (st != 0L) return(list(ok = FALSE, detail = paste("pip failed:", paste(tail(r2, 4), collapse = " | "))))
    v <- system2(py, c("-c", shQuote("import mofapy2, numpy, scipy, pandas, h5py, sklearn; print(mofapy2.__version__, numpy.__version__, scipy.__version__, pandas.__version__, h5py.__version__, sklearn.__version__)")), stdout = TRUE, stderr = TRUE)
    Sys.setenv(RETICULATE_PYTHON = py)
    list(ok = TRUE, detail = paste(v, collapse = " "), python = py)
}
PY <- tryCatch(setup_python(), error = function(e) list(ok = FALSE, detail = conditionMessage(e)))
suppressPackageStartupMessages(library(MultiScholaR))
ns <- asNamespace("MultiScholaR")

main <- function() {
    note("python_with_mofapy2_ready", PY$ok, PY$detail)
    options(MultiScholaR.reference_mapping = TRUE)
    integration_dir <- file.path(p2_out, "integration")
    note("p2_integration_folder_present", dir.exists(integration_dir), integration_dir)
    # sample counts from the P2 driver's own match table
    match_path <- file.path(p2_out, "sample-match.tsv")
    note("sample_match_table_present", file.exists(match_path), match_path)
    m <- utils::read.delim(match_path, colClasses = "character")
    per <- split(m$biological_sample, m$omic)
    counts <- vapply(per, function(x) length(unique(x)), 1L)
    utils::write.table(data.frame(view = names(counts), samples = unname(counts)), file.path(out_dir, "view-samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    rna_view <- grep("transcriptomics", names(per), value = TRUE)
    metab_views <- grep("metabolomics", names(per), value = TRUE)
    note("i2_rna_has_11", length(rna_view) == 1L && counts[[rna_view]] == 11L, paste(names(counts), counts, sep = "=", collapse = ", "))
    note("i2_each_metab_assay_has_12", length(metab_views) == 2L && all(counts[metab_views] == 12L), paste(metab_views, counts[metab_views], sep = "=", collapse = ", "))
    gap <- setdiff(unique(unlist(per[metab_views])), per[[rna_view]])
    note("i2_sera_4_missing_in_rna_only", identical(gap, "Sera_4") && length(setdiff(per[[rna_view]], unlist(per[metab_views]))) == 0L,
        paste("in metabolomics only:", paste(gap, collapse = ",")))

    # import, one training at the shipped defaults, the Results
    manager <- fn("newIntegrationStateOwner")(file.path(tempfile("k443-reh-store-"), "project"))
    on.exit(try(fn("closeWorkflowStateOwner")(manager), silent = TRUE), add = TRUE)
    scan <- fn("integrationScanProject")(integration_dir)
    ready <- fn("integrationScanReadyViews")(scan)
    note("scan_views_ready", nrow(ready) == 3L, paste(ready$view, collapse = ","))
    summary <- fn("integrationCommitImport")(manager, fn("integrationImportRequest")(scan, ready$view))
    note("import_committed", length(summary$views) == 3L && summary$biological_samples == 12L,
        sprintf("%d views, %d biological samples, %d runs", length(summary$views), summary$biological_samples, summary$runs))
    t0 <- Sys.time()
    run <- tryCatch(fn("runIntegrationModel")(manager, list()), error = function(e) e)
    secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
    if (inherits(run, "error")) {
        note("model_trained_once_at_shipped_defaults", FALSE, sprintf("%s [%s] after %s s", conditionMessage(run), paste(class(run), collapse = "/"), secs))
        return(FALSE)
    }
    note("model_trained_once_at_shipped_defaults", TRUE, sprintf("%s s", secs))
    value <- run$value
    results <- fn("integrationResults")(value, fn("integrationImportedObject")(manager), manager = manager)
    note("results_built", is.list(results), paste(names(results)[1:6], collapse = ","))

    # I3 pairing gate (K443P2-02), each an instrument FAIL if not met
    a <- results$pairing_association
    note("i3_pairing_table_exists", is.data.frame(a) && nrow(a) > 0L, if (is.data.frame(a)) paste(nrow(a), "rows") else "absent")
    if (is.data.frame(a) && nrow(a) > 0L) {
        utils::write.table(a, file.path(out_dir, "factor_batch_pairing_association.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        factors <- results$factors
        note("i3_every_row_tested", all(a$status == "tested"), paste(unique(a$status), collapse = ","))
        note("i3_permutations_720", all(a$permutations == 720), paste(unique(a$permutations), collapse = ","))
        note("i3_p_floor_1_over_720", all(abs(a$p_floor - 1 / 720) < 1e-12), paste(unique(signif(a$p_floor, 6)), collapse = ","))
        note("i3_test_is_within_medium_repairing", all(a$test == "within_medium_repairing"), paste(unique(a$test), collapse = ","))
        note("i3_adjusted_over_equals_factors", all(a$adjusted_over == length(factors)), sprintf("adjusted_over %s; factors %d", paste(unique(a$adjusted_over), collapse = ","), length(factors)))
        note("i3_p_adjust_method_BH", identical(results$parameters$p_adjust_method, "BH"), results$parameters$p_adjust_method)
        note("i3_default_factor_count_5", length(factors) == 5L, paste(factors, collapse = ","))
    }
    # Factor1: its summed variance explained across the four-way views and whether it is the largest (reported; Factor1 is used either way)
    v <- results$variance
    summed <- tapply(v$r2_percent, v$factor, sum)
    utils::write.table(data.frame(factor = names(summed), summed_r2_percent = as.numeric(summed)), file.path(out_dir, "factor-summed-variance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    utils::write.table(v, file.path(out_dir, "variance_explained.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    note("factor1_present", "Factor1" %in% names(summed), paste(sprintf("%s=%.2f", names(summed), summed), collapse = " "))
    note("factor1_largest_summed_variance_reported", TRUE, sprintf("REPORTED: Factor1 %s the largest (order: %s)",
        if (identical(names(which.max(summed)), "Factor1")) "is" else "is NOT", paste(names(sort(summed, decreasing = TRUE)), collapse = " > ")))
    # medium table, as the second table sits beside it
    note("medium_association_table_present", is.data.frame(results$association) && nrow(results$association) > 0L, "factor_group_association")
    if (is.data.frame(results$association)) utils::write.table(results$association, file.path(out_dir, "factor_group_association.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    # the saved-record file the I3 gate names is written by the Results save; here the table object itself is the gate
    note("training_ran_once", TRUE, "runIntegrationModel called once in this process")
    all(vapply(checks, function(x) x$ok, NA))
}
ok <- tryCatch(main(), error = function(e) {
    note("driver_completed", FALSE, paste(conditionMessage(e), "|", paste(class(e), collapse = "/")))
    FALSE
})
write_checks()
say("RESULT %s: %d of %d checks pass", if (isTRUE(ok)) "PASS" else "FAIL", sum(vapply(checks, function(x) x$ok, NA)), length(checks))
quit(status = if (isTRUE(ok)) 0L else 1L)
