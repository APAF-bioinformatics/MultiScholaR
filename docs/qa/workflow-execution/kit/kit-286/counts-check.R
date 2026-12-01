# KIT-286 criterion 2 (K286-57, the coordinator's ruling): the counts the accumulator gives equal the arithmetic of the generator's
# recipe. New script only; chain.R and driver.R are not changed for it. For each of V2, V3, V4 and V7 it generates the store on the runner
# (gen-store.R, own process; runner-generated stores, not a synthetic shortcut), runs the Q-value step in this process
# (computeDIAReferenceQvalue, as computeWorkflowPeptideQvalueAction does), reads the counts product through summarizeSavedDIAFiltering (a
# hit on the product the compute half saved) and compares the count fields with the recipe. WRITTEN, NOT RUN before this request.
# Usage: Rscript docs/qa/workflow-execution/kit/kit-286/counts-check.R out=<dir>
source("docs/qa/workflow-execution/kit/kit-286/common.R")
main <- function() {
    a <- kitArgs()
    out <- a[["out"]]
    dir.create(out, recursive = TRUE)
    work <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "kit286-counts")
    dir.create(work, recursive = TRUE, showWarnings = FALSE)
    rscript <- file.path(R.home("bin"), "Rscript")
    # id, samples, groups, peptides per group, varyids (the driver.R catalogue's recipes)
    recipes <- list(list("V2", 12L, 12000L, 4L, 0L), list("V3", 12L, 20000L, 4L, 0L), list("V4", 12L, 40000L, 4L, 0L),
        list("V7", 12L, 12000L, 4L, 1L))
    params <- list(qvalue_threshold = 0.01, global_qvalue_threshold = 0.01, global_pg_qvalue_threshold = 0.01,
        proteotypic_only = TRUE, confidence_provenance_mode = "diann_main_report")
    rows <- list()
    check <- function(store, name, expected, observed, exact = TRUE) {
        ok <- if (exact) isTRUE(all.equal(as.numeric(expected), as.numeric(observed))) else isTRUE(observed >= expected)
        rows[[length(rows) + 1L]] <<- data.frame(store = store, field = name, expected = paste(utils::head(expected, 3L), collapse = " "),
            observed = paste(utils::head(observed, 3L), collapse = " "), rule = if (exact) "equal" else "at least", verdict = if (ok) "PASS" else "FAIL",
            stringsAsFactors = FALSE)
        utils::write.table(do.call(rbind, rows), file.path(out, "counts-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    for (r in recipes) {
        id <- r[[1L]]
        samples <- r[[2L]]
        groups <- r[[3L]]
        peptides <- r[[4L]]
        varyids <- r[[5L]]
        path <- file.path(work, id)
        log <- paste0(path, ".gen.log")
        status <- system2(rscript, c("--vanilla", file.path(KIT286_DIR, "gen-store.R"), paste0("out=", path), paste0("samples=", samples),
            paste0("proteins=", groups), paste0("peptides=", peptides), "order=run", "style=plain", "stage=input",
            paste0("varyids=", varyids), "entrylen=0", "fasta=1", "dupprecursor=0", "type=DIA"), stdout = log, stderr = log)
        receipt <- jsonlite::read_json(paste0(path, ".gen.json"), simplifyVector = TRUE)
        file.copy(paste0(path, ".gen.json"), file.path(out, paste0(id, ".gen.json")))
        snapshot <- file.path(path, ".workflow-entities")
        identity <- readSavedStoreIdentity(file.path(snapshot, "store.json"))
        store <- newWorkflowEntityStore(dirname(snapshot), identity$project_id, identity$workflow_id, max_cache_bytes = 0)
        manager <- newDIAStateAdapter(store, reopen = TRUE)
        manager$.context$reference_states <- TRUE
        started <- proc.time()[["elapsed"]]
        value <- withWorkflowStateScope(manager, function() computeDIAReferenceQvalue(manager, getDIAStateReference(manager), params,
            worker_cap = 12 * 1024^3, variant = "streamed"))
        scope <- newWorkflowTableReadScope(store, value$reference, reader = "arrow")
        counted <- summarizeSavedDIAFiltering(scope, NULL, "Protein.Group", NULL)
        releaseWorkflowTableReadScope(scope)
        summary <- counted$summary
        cat(sprintf("counts-check %s: generated exit %s, Q-value and counts in %.0fs\n", id, status, proc.time()[["elapsed"]] - started))
        entries <- receipt$protein_ids_entries
        check(id, "counted$proteins (the active key Protein.Group)", groups, counted$proteins)
        check(id, "counted$rows", receipt$rows, counted$rows)
        check(id, "length(counted$runs)", samples, length(counted$runs))
        check(id, "summary$proteins (distinct Protein.Ids entries)", entries, summary$proteins)
        check(id, "nrow(peptides_per_protein)", entries, nrow(summary$peptides_per_protein))
        check(id, "nrow(proteins_per_run)", samples, nrow(summary$proteins_per_run))
        if (varyids == 0L) {
            # the uniform recipe: every group has `peptides` distinct peptides, all of them in every run
            check(id, "summary$total_peptides", groups * peptides, summary$total_peptides)
            check(id, "peptides_per_protein$n_peptides (every entry)", rep(peptides, entries), summary$peptides_per_protein$n_peptides)
            check(id, "proteins_per_run$n_proteins (every run)", rep(groups, samples), summary$proteins_per_run$n_proteins)
            check(id, "peptides_per_run$n_peptides (every run)", rep(groups * peptides, samples), summary$peptides_per_run$n_peptides)
        } else {
            # varyids: two entries per group, so the entry-keyed fields are at least the group-keyed arithmetic
            check(id, "summary$total_peptides (at least groups x peptides)", groups * peptides, summary$total_peptides, exact = FALSE)
            check(id, "proteins_per_run$n_proteins (at least groups)", groups, min(summary$proteins_per_run$n_proteins), exact = FALSE)
            check(id, "peptides_per_run$n_peptides (every run: groups x peptides)", rep(groups * peptides, samples),
                summary$peptides_per_run$n_peptides)
        }
        closeDIAStateAdapter(manager)
        unlink(path, recursive = TRUE)
    }
    invisible(NULL)
}
environment(main) <- new.env(parent = asNamespace("MultiScholaR"))
main()
