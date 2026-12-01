# KIT-285 step 7a (the Linux regression): ONE operation in its own R process, printing hashes only (no memory counters: they are the Windows harness's).
# Usage: Rscript packaging/verify/k285-memory/regress-one.R op=<rollup|filter> store=<dir> [backend=P14] [mode=physical]
# The calls are those of measure.R (and of KIT-283's M1): computeDIAReferencePrecursorRollup(manager, reference, backend) and
# computeDIAReferenceSampleFilter(manager, reference, parameters, output_mode = mode); the page hash is the sha256 of the page hashes, as the M1 driver tabulated it.
source("packaging/verify/k285-memory/common.R")
main <- function() {
    a <- kitArgs()
    arg <- function(key) if (key %in% names(a)) a[[key]] else NULL
    ns <- asNamespace("MultiScholaR")
    api <- function(name) get(name, ns)
    harness <- new.env(parent = ns)
    sys.source("tools/profiling/workflow_kit.R", harness)
    snapshot <- file.path(a[["store"]], ".workflow-entities")
    identity <- readSavedStoreIdentity(file.path(snapshot, "store.json"))
    manager <- newDIAStateAdapter(newWorkflowEntityStore(dirname(snapshot), identity$project_id, identity$workflow_id, max_cache_bytes = 0), reopen = TRUE)
    on.exit(closeDIAStateAdapter(manager), add = TRUE)
    manager$.context$reference_states <- TRUE
    reference <- getDIAStateReference(manager)
    value <- if (a[["op"]] == "rollup") computeDIAReferencePrecursorRollup(manager, reference, arg("backend")) else
        computeDIAReferenceSampleFilter(manager, reference, list(peptides_per_sample_cutoff = 1L, inclusion_list = character()), output_mode = arg("mode"))
    output <- if (a[["op"]] == "rollup") value$checkpoint$components$peptide_data else value$reference
    pages <- harness$kitFingerprintTablePages(manager$.context$store, output, api)
    cat(sprintf("K285R result page_hash_sha256 %s summary_sha256 %s pages %d writer %s\n", digest::digest(unname(pages), algo = "sha256"),
        digest::digest(value$summary, algo = "sha256"), length(pages), paste(unlist(value$execution[intersect(names(value$execution), "writer_backend")]), collapse = "/")))
}
environment(main) <- new.env(parent = asNamespace("MultiScholaR"))
main()
