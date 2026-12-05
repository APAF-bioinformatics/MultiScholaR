# KIT-285 step 8 (the Windows memory measurement; the KIT-283 generator, unchanged except the paths): build ONE synthetic DIA input store, in its own process (never in a measuring process).
# Rows come from the series' synthetic generator (tests/testthat/helper-workflow-checkpoint-fixtures.R,
# makeWorkflowPrecursorChunk); the store is saved through the state manager as state "input", exactly as the
# package's own tests do (tests/testthat/test-workflow-execution-adapters.R: makeWFXAdapterManager).
# Usage: Rscript packaging/verify/k285-memory/gen-store.R out=<dir> samples=<n> proteins=<n>
#   [peptides=<n, default 4>] [forms=2] [order=run|protein] [style=plain|diann] [stage=input|rolled] [seed=<int>]
#   Rows per protein and sample = peptides x forms. Keep proteins at 9,000 or fewer: both routes have 10,000-protein limits.
#   order=run writes the rows run by run (as DIA-NN writes its reports: INFERRED); protein = the generator's order.
#   style=diann lengthens and tags the strings (UniMod tags, charge in the precursor id, ';'-joined accessions).
#   stage=rolled also applies the precursor rollup in process (P14, the GUI path) so the store holds the
#   peptide-level state the sample filter reads.
source("packaging/verify/k285-memory/common.R")
main <- function() {
    a <- kitArgs()
    out <- a[["out"]]
    samples <- as.integer(a[["samples"]])
    proteins <- as.integer(a[["proteins"]])
    peptides <- if (is.na(a["peptides"])) 4L else as.integer(a[["peptides"]])
    forms <- if (is.na(a["forms"])) 2L else as.integer(a[["forms"]])
    order <- if (is.na(a["order"])) "run" else a[["order"]]
    style <- if (is.na(a["style"])) "plain" else a[["style"]]
    stage <- if (is.na(a["stage"])) "input" else a[["stage"]]
    seed <- if (is.na(a["seed"])) 283000L else as.integer(a[["seed"]])
    stopifnot(is.character(out), !dir.exists(out), proteins <= 9000L, forms == 2L, peptides >= 1L, samples >= 8L, samples %% 4L == 0L, proteins >= 8L,
        order %in% c("run", "protein"), style %in% c("plain", "diann"), stage %in% c("input", "rolled"))
    started <- proc.time()[["elapsed"]]
    helpers <- environment()
    sys.source("tests/testthat/helper-workflow-checkpoint-fixtures.R", helpers)
    recipe <- list(id = "kit283", n_proteins = proteins, n_samples = samples, peptides_per_protein = peptides,
        forms_per_peptide = forms, seed = seed)
    per_protein <- samples * recipe$peptides_per_protein * recipe$forms_per_peptide
    step <- max(1L, floor(200000 / per_protein))
    parts <- vector("list", ceiling(proteins / step))
    for (i in seq_along(parts)) {
        ids <- seq.int((i - 1L) * step + 1L, min(proteins, i * step))
        parts[[i]] <- makeWorkflowPrecursorChunk(recipe, ids)
    }
    table <- dplyr::bind_rows(parts)
    parts <- NULL
    if (style == "diann") {
        long <- paste0(table$Stripped.Sequence, substring(table$Stripped.Sequence, 2L, 8L))
        charge <- table$Precursor.Charge
        modified <- ifelse(charge == 2L, paste0(substr(long, 1L, 3L), "C(UniMod:4)", substring(long, 4L)),
            paste0("M(UniMod:35)", substring(long, 2L)))
        number <- as.integer(substring(table$Protein.Group, 4L))
        table$Stripped.Sequence <- long
        table$Modified.Sequence <- modified
        table$Precursor.Id <- paste0(modified, charge)
        table$Protein.Group <- sprintf("P%05d;Q%05d;A%05d", number, number, number)
        table$Protein.Ids <- table$Protein.Group
    }
    if (order == "run") table <- table[order(table$Run, method = "radix"), , drop = FALSE]
    rownames(table) <- NULL
    table$identification_peptide_count <- 3L
    table$identification_peptidoform_count <- 6L
    table$peptides_for_protein_count <- 3L
    table$peptidoforms_for_protein_count <- 6L
    attr(table$Protein.Group, "identity_role") <- "quantitative protein group"
    object <- MultiScholaR::PeptideQuantitativeDataDiann(peptide_data = table,
        design_matrix = makeWorkflowCheckpointDesign(samples), technical_replicate_id = "tech_rep_group",
        args = list(globalParameters = list(workflow_type = "DIA"),
            fixture = list(recipe = "kit283", seed = seed, synthetic = TRUE)))
    object@peptide_data <- table
    per_run <- table(table$Run)
    first <- table[table$Run == names(per_run)[[1L]], c("Run", "Protein.Group", "Stripped.Sequence",
        "Modified.Sequence", "Precursor.Id", "Precursor.Quantity", "Precursor.Normalised",
        "identification_peptide_count", "identification_peptidoform_count", "peptides_for_protein_count",
        "peptidoforms_for_protein_count", "Protein.Ids"), drop = FALSE]
    receipt <- list(schema = "kit283.store.v1", out = out, samples = samples, proteins = proteins, peptides = peptides,
        forms = forms, order = order,
        style = style, stage = stage, seed = seed, rows = nrow(table), rows_per_sample_min = min(per_run),
        rows_per_sample_max = max(per_run), run_blocks = length(rle(as.character(table$Run))$lengths),
        bytes_per_row_largest_group = as.numeric(object.size(first)) / nrow(first),
        mean_chars = list(modified = mean(nchar(table$Modified.Sequence)), precursor = mean(nchar(table$Precursor.Id)),
            protein = mean(nchar(as.character(table$Protein.Group))), stripped = mean(nchar(table$Stripped.Sequence))),
        input_sha256 = digest::digest(table, algo = "sha256"))
    table <- first <- NULL
    dir.create(out, recursive = TRUE)
    store <- newWorkflowEntityStore(out, "kit283", "DIA", max_cache_bytes = 0)
    manager <- newDIAStateAdapter(store, WorkflowState$new(audit_enabled = FALSE))
    on.exit(closeDIAStateAdapter(manager), add = TRUE)
    manager$.context$reference_states <- TRUE
    manager$saveState("input", object, list(), "input")
    object <- NULL
    if (stage == "rolled") {
        workflow <- list2env(list(state_manager = manager, qc_params = list(peptide_qc = list())))
        runDIAReferencePrecursorRollup(workflow)
        # The state reference is an rds checkpoint; the scope needs the Parquet descriptor of the table component.
        rolled <- readDIAStateMetadata(manager)$data$components$peptide_data
        scope <- newWorkflowTableReadScope(manager$.context$store, rolled)
        receipt$rows_after_rollup <- scope$metadata$rows
        releaseWorkflowTableReadScope(scope)
    }
    receipt$seconds <- round(proc.time()[["elapsed"]] - started, 1)
    jsonlite::write_json(receipt, paste0(out, ".gen.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
    cat(sprintf("gen-store %s: rows=%d samples=%d rows/sample=%d..%d run_blocks=%d bytes/row=%.0f %.1fs sha256=%s\n",
        basename(out), receipt$rows, samples, receipt$rows_per_sample_min, receipt$rows_per_sample_max,
        receipt$run_blocks, receipt$bytes_per_row_largest_group, receipt$seconds, receipt$input_sha256))
}
environment(main) <- new.env(parent = asNamespace("MultiScholaR"))
main()
