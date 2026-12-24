# Audit probe (not for merging). Rscript qcrules-gen.R <package dir> <out dir> <mode: store|defaults>
a <- commandArgs(TRUE); pkg <- a[[1]]; out <- a[[2]]; mode <- a[[3]]
suppressMessages(pkgload::load_all(pkg, export_all = TRUE, helpers = FALSE, quiet = TRUE))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
quiet <- function(e) { v <- NULL; utils::capture.output(v <- suppressWarnings(suppressMessages(e))); v }
ids <- c(sprintf("P%03d", 1:90), sprintf("P%03d-2", 1:25), sprintf("P%03d-3", 1:8))
fasta <- data.frame(database_id = unique(sub("-.*", "", ids)), stringsAsFactors = FALSE)
fasta$gene_name <- paste0("G", fasta$database_id); fasta$cleaned_acc <- fasta$database_id
fasta$protein_evidence <- 1; fasta$status <- "reviewed"; fasta$is_isoform <- "Canonical"; fasta$isoform_num <- 0L
fasta$seq_length <- 100L; fasta$annotation_score <- 5
make <- function(type, offset) {
  set.seed(4711)
  g <- rep(c("a", "b", "c"), c(3, 4, 2)); runs <- paste0(g, "_", ave(seq_along(g), g, FUN = seq_along))
  x <- matrix(round(exp(rnorm(length(ids) * 9, 6, 1.5)), 1), length(ids), 9, dimnames = list(NULL, runs))
  x[sample(length(x), 250)] <- NA
  x[40:50, g != "a"] <- NA; x[51:55, g == "c"] <- NA; x[56:57, ] <- NA
  if (offset) { x[is.na(x) & runif(length(x)) < .5] <- 0; v <- log2(x + 1) } else v <- log2(x)
  d <- data.frame(Run = runs, group = g, replicates = runs, stringsAsFactors = FALSE)
  t <- data.frame(Protein.Ids = ids, v, check.names = FALSE, stringsAsFactors = FALSE)
  ProteinQuantitativeData(protein_quant_table = t, design_matrix = d, sample_id = "Run", group_id = "group",
    technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
    protein_id_table = data.frame(Protein.Ids = ids, stringsAsFactors = FALSE),
    args = list(globalParameters = list(workflow_type = type), removeProteinsWithOnlyOneReplicate = list(grouping_variable = "group")))
}
run <- function(root, type, offset, method, k, strict = FALSE, dedup = "mean") {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  m <- newDIAStateAdapter(newWorkflowEntityStore(root, basename(root), type), WorkflowState$new(audit_enabled = FALSE))
  m$.context$reference_states <- TRUE; m$setWorkflowType(type)
  paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), time_dir = file.path(root, "time"))
  for (p in paths) dir.create(p, showWarnings = FALSE)
  saveRDS(fasta, file.path(paths$source_dir, "aa_seq_tbl_final.RDS"))
  m$.context$experiment_paths <- paths
  setDIAStepProvenance(m, "design_builder", fixed = list(pivot = "protein x run", transform = if (offset) "log2(x + 1)" else "log2(x); 0 missing"))
  m$saveState("protein_s4_initial", make(type, offset), list(), "design")
  w <- list2env(list(state_manager = m, qc_params = list(protein_qc = list()), config_list = list()))
  fin <- function(v) finishDIAReferenceProteinStep(w, v, publish = FALSE); ref <- function() getDIAStateReference(m)
  quiet(withDIAStateScope(m, function() {
    fin(computeDIAReferenceAccessionCleanup(m, ref(), list(delimiter = ";", aggregation_method = method)))
    fin(computeDIAReferenceProteinIntensityFilter(m, ref(), list(strict_mode = strict, min_reps_per_group = 2L, min_groups = k, proteins_intensity_cutoff_percentile = 1)))
    fin(computeDIAReferenceProteinDuplicateRemoval(m, ref(), list(aggregation_method = dedup)))
    completeDIAProteinAction(w, computeDIAReferenceProteinReplicateFilter(m, ref(), list(grouping_variable = "group", parallel_cores = 1L), variant = "rows"), publish = FALSE)
  }))
  st <- c("protein_accession_cleaned", "protein_intensity_filtered", "duplicates_removed", "protein_replicate_filtered")
  o <- withDIAStateScope(m, function() lapply(setNames(st, st), function(s) { z <- m$getState(s)
    lapply(setNames(nm = c("protein_quant_table", "protein_id_table", "design_matrix")), function(q) as.data.frame(methods::slot(z, q))) }))
  if (mode == "store") writeWorkflowAnalysisRecord(m, file.path(root, "analysis_record.json"))
  closeDIAStateAdapter(m); o
}
if (mode == "store") {
  offset <- identical(a[[4]], "plus1")
  for (type in c("LFQ", "TMT")) for (method in c("sum", "mean")) for (k in 1:3) {
    name <- paste(type, method, k, sep = "-"); o <- run(file.path(out, name), type, offset, method, k)
    saveRDS(o, file.path(out, paste0(name, ".rds"))); cat("GEN", name, sapply(o, function(z) nrow(z$protein_quant_table)), "\n")
  }
} else {
  rows <- NULL
  for (type in c("DIA", "LFQ", "TMT")) for (offset in c(FALSE, TRUE)) for (method in c("mean", "median", "sum")) for (strict in c(FALSE, TRUE)) for (k in c(2L, 1L)) {
    if (k != 2L && !strict) next
    o <- run(tempfile("d"), type, offset, method, k, strict)
    for (s in names(o)) for (q in names(o[[s]])) rows <- rbind(rows, data.frame(type, offset, method, strict, k, state = s, slot = q, rows = nrow(o[[s]][[q]]), sha = digest::digest(o[[s]][[q]], "sha256")))
  }
  write.table(rows, file.path(out, "defaults.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}
