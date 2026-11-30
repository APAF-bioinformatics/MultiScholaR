# KIT-283 W1: the reference precursor rollup and the sample filter's arrow-writer mode, run on a small synthetic
# fixture from the installed bundle's R, printing the page hashes of their outputs as "W1 <name> <sha256>" lines.
# No random numbers: the fixture is plain arithmetic, so the lines are the same on every platform when the results are.
# Usage: Rscript --vanilla check-reference-rollup.R   (the bundle's library on the library path)
# check-internal.R runs it twice on each platform (in its own process and in a child R) and prints the lines as notes.
main <- function() {
    samples <- sprintf("run_%02d", 1:8)
    grid <- expand.grid(form = 1:2, peptide = 1:2, protein = 1:4, sample = seq_along(samples))
    sequence <- paste0("MPEPTIDE", LETTERS[grid$peptide], LETTERS[grid$protein], "K")
    modified <- ifelse(grid$form == 1L, sequence, paste0("M[Oxidation]", substring(sequence, 2L)))
    quantity <- 2^(20 + ((grid$protein * 7L + grid$peptide * 3L + grid$sample * 5L + grid$form) %% 11L) / 4)
    quantity[(grid$sample + grid$protein) %% 13L == 0L] <- NA_real_
    table <- data.frame(Run = samples[grid$sample], Protein.Group = sprintf("PG_%06d", grid$protein),
        Protein.Ids = sprintf("P%05d", grid$protein), Stripped.Sequence = sequence, Modified.Sequence = modified,
        Precursor.Charge = as.integer(grid$form + 1L), Precursor.Id = paste0(modified, "_", grid$form + 1L),
        Precursor.Quantity = quantity, Precursor.Normalised = quantity * 1.03,
        Q.Value = 0.001 + grid$peptide / 10000, Global.Q.Value = 0.001, Global.PG.Q.Value = 0.001, PG.Q.Value = 0.001,
        Proteotypic = 1L, identification_peptide_count = 3L, identification_peptidoform_count = 6L,
        peptides_for_protein_count = 3L, peptidoforms_for_protein_count = 6L, stringsAsFactors = FALSE)
    table <- table[order(table$Run, method = "radix"), , drop = FALSE]
    rownames(table) <- NULL
    attr(table$Protein.Group, "identity_role") <- "quantitative protein group"
    design <- data.frame(Run = samples, group = factor(rep(c("control", "treated"), each = 4L), levels = c("control", "treated")),
        replicates = rep(rep(1:2, each = 2L), 2L), tech_rep_group = paste(rep(c("control", "treated"), each = 4L),
            rep(rep(1:2, each = 2L), 2L), sep = "_"), batch = factor(rep(c("batch_1", "batch_2"), 4L),
            levels = c("batch_1", "batch_2", "unused_batch")), acquisition = ordered(rep(c("early", "late"), 4L),
            levels = c("early", "middle", "late")), excluded = FALSE, row.names = samples, stringsAsFactors = FALSE)
    open <- function(name) {
        root <- file.path(tempdir(), name)
        dir.create(root)
        manager <- newDIAStateAdapter(newWorkflowEntityStore(root, name, "DIA", max_cache_bytes = 0),
            WorkflowState$new(audit_enabled = FALSE))
        manager$.context$reference_states <- TRUE
        object <- MultiScholaR::PeptideQuantitativeDataDiann(peptide_data = table, design_matrix = design,
            technical_replicate_id = "tech_rep_group", args = list(globalParameters = list(workflow_type = "DIA")))
        object@peptide_data <- table
        manager$saveState("input", object, list(), "input")
        manager
    }
    pages <- function(manager, reference) {
        store <- manager$.context$store
        scope <- newWorkflowTableReadScope(store, reference, reader = "fastduckdb")
        on.exit(releaseWorkflowTableReadScope(scope))
        data <- readSavedWorkflowTable(store, reference, scope$metadata$columns, offset = 0L,
            limit = scope$metadata$rows, max_columns = max(64L, length(scope$metadata$columns)), scope = scope)$data
        attr(data, "dia_source_order") <- NULL
        attr(data, "row.names") <- .set_row_names(nrow(data))
        c(rows = scope$metadata$rows, sha256 = digest::digest(data, algo = "sha256"))
    }
    line <- function(name, value) cat(sprintf("W1 %s %s\n", name, paste(value, collapse = " ")))
    rollup <- open("w1-rollup")
    on.exit(closeDIAStateAdapter(rollup), add = TRUE)
    value <- computeDIAReferencePrecursorRollup(rollup, getDIAStateReference(rollup), "legacy")
    result <- pages(rollup, value$checkpoint$components$peptide_data)
    line("reference rollup rows", result[["rows"]])
    line("reference rollup pages sha256", result[["sha256"]])
    line("reference rollup summary sha256", digest::digest(value$summary, algo = "sha256"))
    filter <- open("w1-filter")
    on.exit(closeDIAStateAdapter(filter), add = TRUE)
    kept <- computeDIAReferenceSampleFilter(filter, getDIAStateReference(filter),
        list(peptides_per_sample_cutoff = 1L, inclusion_list = character()), output_mode = "legacy")
    result <- pages(filter, kept$reference)
    line("sample filter legacy rows", result[["rows"]])
    line("sample filter legacy pages sha256", result[["sha256"]])
    line("sample filter legacy summary sha256", digest::digest(kept$summary, algo = "sha256"))
}
environment(main) <- new.env(parent = asNamespace("MultiScholaR"))
main()
