# KIT-286: ONE synthetic DIA input store, built in its own process (never in a measuring process).
# PROVENANCE: copied from origin/kit-283 (commit 4a5d38be), docs/qa/workflow-execution/kit/kit-283/gen-store.R, and
# extended here (not edited on kit-283): the protein bound is raised (the ceiling N of KIT-286 plus a margin so that
# N + 1 can be built), `varyids` gives each group two Protein.Ids entries, and the receipt records the distinct protein
# groups, the distinct Protein.Ids entries and the distinct peptide sequences. WRITTEN, NOT RUN.
# Rows come from the series' synthetic generator (tests/testthat/helper-workflow-checkpoint-fixtures.R,
# makeWorkflowPrecursorChunk); the store is saved through the state manager as state "input".
# Usage: Rscript docs/qa/workflow-execution/kit/kit-286/gen-store.R out=<dir> samples=<n> proteins=<n>
#   [peptides=<n, default 4>] [forms=2] [order=run|protein] [style=plain|diann] [stage=input|rolled] [seed=<int>]
#   [varyids=0|1] [missing=<share>] [entrylen=<n>] [fasta=0|1] [dupprecursor=0|1] [type=DIA|DIA_LIMPA]
#   Rows per protein and sample = peptides x forms. Distinct peptides = proteins x peptides (generator recipe).
#   style=diann lengthens and tags the strings (UniMod tags, charge in the precursor id, ';'-joined accessions).
#   entrylen=<n>: pads every Protein.Ids entry with a group-specific suffix to about n characters (V4L: 40; K286-28).
#   type=DIA_LIMPA: the owner's workflow type is set to DIA_LIMPA before the first save, as the app's design step does for that
#   route and tests/testthat/test-kit276-ruv-superseded.R:62-64 does (K286-43; the type decides the route of the DA, the history
#   rule, the correlation source and the covariates step).
#   dupprecursor=1: the first precursor row is repeated once (P0d: the native rollup stops with "duplicate precursor
#   identities" in the worker, R/utils_workflow_dia_relational_rollup.R:126-128; a planted unclassed worker failure).
#   fasta=1: also writes <out>.fasta.RDS, a small aa_seq_tbl_final in the GUI table's shape (database_id and the ranking columns; one row per accession token of
#   Protein.Group) so the accession cleanup steps really run (K286-35); the chain passes it as the step's fasta_table.
#   varyids=1: the group's Protein.Ids is its accession on every second precursor row and 'accession;second accession'
#   on the rest, so the distinct entries are about twice the groups (V7).
#   Generation is in R in one piece (about 1.5 to 3 GB at 11.5 million rows, INFERRED); a failure on a 16 GB runner
#   is an instrument defect, to be fixed by chunked generation and re-run under VAL-54.
source("docs/qa/workflow-execution/kit/kit-286/common.R")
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
    varyids <- if (is.na(a["varyids"])) 0L else as.integer(a[["varyids"]])
    entrylen <- if (is.na(a["entrylen"])) 0L else as.integer(a[["entrylen"]])
    fasta <- if (is.na(a["fasta"])) 0L else as.integer(a[["fasta"]])
    dupprecursor <- if (is.na(a["dupprecursor"])) 0L else as.integer(a[["dupprecursor"]])
    type <- if (is.na(a["type"])) "DIA" else a[["type"]]
    seed <- if (is.na(a["seed"])) 283000L else as.integer(a[["seed"]])
    missing_share <- if (is.na(a["missing"])) 0 else as.numeric(a[["missing"]])
    stopifnot(is.character(out), !dir.exists(out), proteins <= 45000L, varyids %in% c(0L, 1L), entrylen >= 0L, fasta %in% c(0L, 1L), dupprecursor %in% c(0L, 1L), type %in% c("DIA", "DIA_LIMPA"), forms == 2L, peptides >= 1L, samples >= 8L, samples %% 4L == 0L, proteins >= 8L,
        order %in% c("run", "protein"), style %in% c("plain", "diann"), stage %in% c("input", "rolled"))
    started <- proc.time()[["elapsed"]]
    helpers <- environment()
    sys.source("tests/testthat/helper-workflow-checkpoint-fixtures.R", helpers)
    recipe <- list(id = "kit286", n_proteins = proteins, n_samples = samples, peptides_per_protein = peptides,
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
    if (varyids == 1L) {
        second <- sub("^[^0-9]*", "Z", as.character(table$Protein.Group))
        every_other <- seq_len(nrow(table)) %% 2L == 0L
        table$Protein.Ids <- ifelse(every_other, paste0(table$Protein.Ids, ";", second), table$Protein.Ids)
    }
    if (entrylen > 0L) {
        pad <- sprintf("%08d", as.integer(substring(gsub("[^0-9]", "", as.character(table$Protein.Group)), 1L, 8L)))
        table$Protein.Ids <- substr(paste0(table$Protein.Ids, "-", strrep(pad, ceiling(entrylen / 8))), 1L, pmax(entrylen, nchar(table$Protein.Ids) + 1L))
    }
    if (fasta == 1L) {
        tokens <- unique(unlist(strsplit(as.character(unique(table$Protein.Group)), ";", fixed = TRUE)))
        n_tokens <- length(tokens)
        # The GUI table's shape (aa_seq_tbl_final), each column as the code reads it:
        #  database_id          R/utils_workflow_prot_declarations.R:165 (protein cleanup renames it to uniprot_acc, so the
        #                       table must NOT also carry uniprot_acc) and :762-765 (peptide cleanup renames it when absent);
        #  length               R/func_prot_accession_helpers.R:146-150 (the protein cleanup's lookup);
        #  gene_name, protein_evidence, status, is_isoform, isoform_num, seq_length
        #                       R/func_prot_annotation_accession_ranking_helpers.R:60-99, :105-117 (the peptide cleanup's
        #                       ranking; each is defaulted when absent);
        #  annotation_score     :115 (NOT defaulted: its absence stopped send 4's DIA_LIMPA chains).
        aa_seq <- data.frame(database_id = tokens, gene_name = paste0("GENE", seq_len(n_tokens)),
            protein_evidence = 1L + seq_len(n_tokens) %% 5L, status = "reviewed", is_isoform = FALSE, isoform_num = 0L,
            seq_length = 100L + seq_len(n_tokens) %% 50L, length = 100L + seq_len(n_tokens) %% 50L,
            annotation_score = 1 + seq_len(n_tokens) %% 5, stringsAsFactors = FALSE)
    }
    # M-07: `missing=<share>`: that share of the protein-run cells (all the rows of one protein in one run) is removed, so that the protein table
    # the steps build has scattered missing cells. Half of the share is MCAR; the rest is value-dependent: the probability of a cell is
    # share / 2 + share * (1 - u), u the rank (0 to 1) of the cell's mean log2 Precursor.Quantity, so lower cells are likelier and the mean over
    # cells is the share. Seeded (seed + 1); the realised share is in the receipt. The mechanism is this instrument's own (KIT-210's simulator is not used).
    missing_realised <- 0
    if (missing_share > 0) {
        run_id <- as.integer(factor(table$Run))
        protein_id <- as.integer(factor(table$Protein.Group))
        cell <- (protein_id - 1L) * max(run_id) + run_id
        cell_mean <- rowsum(log2(pmax(as.numeric(table$Precursor.Quantity), 1)), cell, reorder = TRUE)
        cell_n <- tabulate(cell, nbins = max(cell))
        present <- cell_n > 0L
        mean_by_cell <- numeric(max(cell))
        mean_by_cell[present] <- as.numeric(cell_mean[, 1L]) / cell_n[present]
        u <- numeric(max(cell))
        u[present] <- (rank(mean_by_cell[present], ties.method = "average") - 0.5) / sum(present)
        probability <- missing_share / 2 + missing_share * (1 - u)
        set.seed(seed + 1L)
        drop_cell <- present & stats::runif(max(cell)) < probability
        missing_realised <- sum(drop_cell) / sum(present)
        table <- table[!drop_cell[cell], , drop = FALSE]
        run_id <- protein_id <- cell <- cell_mean <- cell_n <- mean_by_cell <- u <- probability <- drop_cell <- NULL
    }
    if (dupprecursor == 1L) table <- rbind(table, table[1L, , drop = FALSE])
    if (order == "run") table <- table[order(table$Run, method = "radix"), , drop = FALSE]
    rownames(table) <- NULL
    table$identification_peptide_count <- 3L
    table$identification_peptidoform_count <- 6L
    table$peptides_for_protein_count <- 3L
    table$peptidoforms_for_protein_count <- 6L
    attr(table$Protein.Group, "identity_role") <- "quantitative protein group"
    # The arguments the app's design step gives the object: the shipped configuration (it holds the
    # srlQvalueProteotypicPeptideClean section whose input_matrix_column_ids the Q-value kernel needs; without it the kernel
    # falls back to a column list without Run, R/func_prot_qc_peptide_methods.R:726; DIAG-KIT-286-qvalue-prototype).
    # readConfigFile with create_workers = FALSE only reads the file and records a worker spec; it starts no cluster.
    args <- readConfigFile(system.file("config", "config.ini", package = "MultiScholaR"), create_workers = FALSE)
    args$globalParameters$workflow_type <- type
    args$fixture <- list(recipe = "kit286", seed = seed, synthetic = TRUE)
    object <- MultiScholaR::PeptideQuantitativeDataDiann(peptide_data = table,
        design_matrix = makeWorkflowCheckpointDesign(samples), technical_replicate_id = "tech_rep_group",
        args = args)
    object@peptide_data <- table
    per_run <- table(table$Run)
    first <- table[table$Run == names(per_run)[[1L]], c("Run", "Protein.Group", "Stripped.Sequence",
        "Modified.Sequence", "Precursor.Id", "Precursor.Quantity", "Precursor.Normalised",
        "identification_peptide_count", "identification_peptidoform_count", "peptides_for_protein_count",
        "peptidoforms_for_protein_count", "Protein.Ids"), drop = FALSE]
    receipt <- list(schema = "kit286.store.v1", out = out, samples = samples, proteins = proteins, peptides = peptides,
        forms = forms, order = order,
        style = style, stage = stage, seed = seed, varyids = varyids, entrylen = entrylen, fasta = fasta, dupprecursor = dupprecursor, type = type, missing_share = missing_share, missing_realised = missing_realised, mean_entry_chars = mean(nchar(as.character(table$Protein.Ids))),
        rows = nrow(table),
        protein_groups = length(unique(table$Protein.Group)), protein_ids_entries = length(unique(table$Protein.Ids)),
        distinct_peptides = length(unique(table$Stripped.Sequence)), rows_per_sample_min = min(per_run),
        rows_per_sample_max = max(per_run), run_blocks = length(rle(as.character(table$Run))$lengths),
        bytes_per_row_largest_group = as.numeric(object.size(first)) / nrow(first),
        mean_chars = list(modified = mean(nchar(table$Modified.Sequence)), precursor = mean(nchar(table$Precursor.Id)),
            protein = mean(nchar(as.character(table$Protein.Group))), stripped = mean(nchar(table$Stripped.Sequence))),
        input_sha256 = digest::digest(table, algo = "sha256"))
    table <- first <- NULL
    dir.create(out, recursive = TRUE)
    store <- newWorkflowEntityStore(out, "kit286", "DIA", max_cache_bytes = 0)
    manager <- newDIAStateAdapter(store, WorkflowState$new(audit_enabled = FALSE))
    on.exit(closeDIAStateAdapter(manager), add = TRUE)
    manager$.context$reference_states <- TRUE
    # The app types the owner by route (a DIA project "DIA", a limpa project "DIA_LIMPA"); an untyped owner is "LFQ" (send 6
    # recorded workflow_type LFQ at every step of the DIA rows).
    manager$setWorkflowType(type)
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
    if (fasta == 1L) saveRDS(aa_seq, paste0(out, ".fasta.RDS"))
    receipt$seconds <- round(proc.time()[["elapsed"]] - started, 1)
    jsonlite::write_json(receipt, paste0(out, ".gen.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
    cat(sprintf("gen-store %s: rows=%d groups=%d entries=%d peptides=%d samples=%d rows/sample=%d..%d run_blocks=%d bytes/row=%.0f %.1fs sha256=%s\n",
        basename(out), receipt$rows, receipt$protein_groups, receipt$protein_ids_entries, receipt$distinct_peptides, samples, receipt$rows_per_sample_min, receipt$rows_per_sample_max,
        receipt$run_blocks, receipt$bytes_per_row_largest_group, receipt$seconds, receipt$input_sha256))
}
environment(main) <- new.env(parent = asNamespace("MultiScholaR"))
main()
