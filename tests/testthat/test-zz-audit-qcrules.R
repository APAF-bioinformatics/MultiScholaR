# Audit probe (not for merging): both rules recomputed with base R only.
library(testthat)
aq <- function(e) { v <- NULL; utils::capture.output(v <- suppressWarnings(suppressMessages(e))); v }
aFasta <- function(ids) { u <- unique(sub("-.*", "", ids)); data.frame(database_id = u, gene_name = paste0("G", u), cleaned_acc = u, protein_evidence = 1,
  status = "reviewed", is_isoform = "Canonical", isoform_num = 0L, seq_length = 100L, annotation_score = 5, stringsAsFactors = FALSE) }
aObj <- function(v, g, type = "LFQ") { d <- data.frame(Run = colnames(v), group = g, replicates = colnames(v), stringsAsFactors = FALSE)
  t <- data.frame(Protein.Ids = rownames(v), v, check.names = FALSE, row.names = NULL, stringsAsFactors = FALSE)
  ProteinQuantitativeData(protein_quant_table = t, design_matrix = d, sample_id = "Run", group_id = "group", technical_replicate_id = "replicates",
    protein_id_column = "Protein.Ids", protein_id_table = t["Protein.Ids"], args = list(globalParameters = list(workflow_type = type))) }
aOwner <- function(o, type, transform, state = "protein_s4_initial", env = parent.frame()) { root <- withr::local_tempdir(.local_envir = env)
  m <- newDIAStateAdapter(newWorkflowEntityStore(root, paste0("a-", basename(root)), type), WorkflowState$new(audit_enabled = FALSE))
  withr::defer(try(closeDIAStateAdapter(m), silent = TRUE), envir = env); m$.context$reference_states <- TRUE; m$setWorkflowType(type)
  p <- list(protein_qc_dir = file.path(root, "pqc"), time_dir = file.path(root, "t"), source_dir = file.path(root, "s")); for (q in p) dir.create(q)
  m$.context$experiment_paths <- p; if (!is.null(transform)) setDIAStepProvenance(m, "design_builder", fixed = list(transform = transform))
  m$saveState(state, o, list(), "x"); m }
wf <- function(m) list2env(list(state_manager = m, qc_params = list(protein_qc = list())))
clean <- function(m, method, fa) { aq(withDIAStateScope(m, function() finishDIAReferenceProteinStep(wf(m), computeDIAReferenceAccessionCleanup(m, getDIAStateReference(m),
  list(delimiter = ";", aggregation_method = method), seqinr = fa), publish = FALSE))); m$getState("protein_accession_cleaned")@protein_quant_table }
intens <- function(m, k, strict = FALSE) aq(withDIAStateScope(m, function() finishDIAReferenceProteinStep(wf(m), computeDIAReferenceProteinIntensityFilter(m, getDIAStateReference(m),
  list(strict_mode = strict, min_reps_per_group = 1L, min_groups = k, proteins_intensity_cutoff_percentile = 1)), publish = FALSE)))
repl <- function(m, v = "rows") { x <- aq(withDIAStateScope(m, function() { x <- computeDIAReferenceProteinReplicateFilter(m, getDIAStateReference(m), list(grouping_variable = "group", parallel_cores = 1L), variant = v)
  completeDIAProteinAction(wf(m), x, publish = FALSE); x })); x$ids <- as.character(m$getState("protein_replicate_filtered")@protein_quant_table$Protein.Ids); x }

test_that("A1 sum by hand", {
  for (seed in 1:4) for (type in c("LFQ", "TMT")) for (off in 0:1) { set.seed(seed)
    ids <- c(sprintf("Q%03d", 1:40), sprintf("Q%03d-2", 1:20), sprintf("Q%03d-3", 1:7)); g <- rep(c("a", "b"), c(3, 4)); runs <- paste0(g, 1:7)
    x <- matrix(exp(rnorm(length(ids) * 7, 4, 3)), length(ids), dimnames = list(ids, runs)); x[runif(length(x)) < .3] <- NA
    if (off) x[!is.na(x) & runif(length(x)) < .1] <- 0
    m <- aOwner(aObj(log2(x + off), g, type), type, if (off) "log2(x + 1)" else "log2(x); 0 missing")
    got <- clean(m, "sum", aFasta(ids)); key <- sub("-.*", "", ids)
    want <- t(vapply(unique(key), function(k) apply(x[key == k, , drop = FALSE], 2, function(z) if (all(is.na(z))) NA_real_ else log2(sum(z, na.rm = TRUE) + off)), numeric(7)))
    G <- as.matrix(as.data.frame(got)[, runs]); rownames(G) <- got$Protein.Ids; G <- G[rownames(want), ]
    expect_identical(unname(is.na(G)), unname(is.na(want))); message("AUDIT sum ", seed, type, off, " maxdiff ", format(max(abs(G - want), na.rm = TRUE)))
    expect_equal(unname(G), unname(want), tolerance = 1e-10) } })

test_that("A2 replicate rule by hand", {
  for (seed in 1:4) for (k in 1:3) for (v in c("rows", "whole")) { set.seed(seed); type <- c("LFQ", "TMT", "DIA", "LFQ")[seed]
    g <- rep(c("a", "b", "c"), c(2, 3, 5)); runs <- paste0(g, seq_along(g)); ids <- sprintf("Q%03d", 1:200)
    x <- matrix(rnorm(2000, 20), 200, dimnames = list(ids, runs)); x[runif(2000) < runif(200)] <- NA
    m <- aOwner(aObj(x, g, type), type, NULL, "protein_accession_cleaned"); intens(m, k); before <- as.character(m$getState("protein_intensity_filtered")@protein_quant_table$Protein.Ids)
    r <- repl(m, v); n <- rowSums(sapply(c("a", "b", "c"), function(q) rowSums(!is.na(x[, g == q])) >= 2))
    want <- intersect(before, ids[n >= k]); expect_setequal(r$ids, want); message("AUDIT repl ", seed, type, k, v, " before ", length(before), " after ", length(r$ids)) } })

test_that("A3 raw-scale object given to the method", {
  x <- matrix(c(1e6, 2e6, 1e5, 3e5), 2, dimnames = list(c("Q001", "Q001-2"), c("r1", "r2")))
  o <- aq(chooseBestProteinAccession(aObj(x, c("a", "b")), delim = ";", seqinr_obj = dplyr::rename(aFasta(rownames(x)), uniprot_acc = "database_id"), seqinr_accession_column = "uniprot_acc"))
  message("AUDIT raw scale, default method: ", paste(unlist(o@protein_quant_table[1, c("r1", "r2")]), collapse = " ")); expect_true(TRUE) })

test_that("A4 record, study parameters, reopen, redo", {
  set.seed(9); g <- rep(c("a", "b", "c"), each = 3); x <- matrix(rnorm(270, 20), 30, dimnames = list(sprintf("Q%03d", 1:30), paste0(g, 1:9))); x[1:5, 4:9] <- NA; x[6:9, 7:9] <- NA
  for (k in 1:3) { m <- aOwner(aObj(x, g), "LFQ", "log2(x); 0 missing"); clean(m, "sum", aFasta(rownames(x))); intens(m, k); r <- repl(m)
    d <- withr::local_tempdir(); aq(createWorkflowArgsFromConfig("a", source_dir_path = d, final_s4_object = getDIAStateReference(m), workflow_data = list(state_manager = m, config_list = list())))
    s <- readLines(file.path(d, "study_parameters.txt")); i <- grep("group|OnlyOneReplicate|accession_sum|aggregation|Step", s, ignore.case = TRUE)
    message("AUDIT study k=", k, " n=", length(r$ids), "\n", paste0("  | ", s[i], collapse = "\n"))
    rec <- buildWorkflowAnalysisRecord(m); st <- Filter(function(z) z$operation == "protein_replicate_filter", rec$steps)[[1]]
    message("AUDIT record replicate step k=", k, ": ", paste(vapply(st$parameters, function(p) paste0(p$name, "=", workflowRecordValueText(p$value)), ""), collapse = "; ")) }
  # redo: undo to the cleaned table, apply with the start value, then strict
  m <- aOwner(aObj(x, g), "LFQ", NULL, "protein_accession_cleaned"); intens(m, 1L); n1 <- length(repl(m)$ids)
  selectDIAStateReference(m, "protein_accession_cleaned"); intens(m, 2L); n2 <- length(repl(m)$ids)
  selectDIAStateReference(m, "protein_accession_cleaned"); intens(m, 1L, TRUE); n3 <- length(repl(m)$ids)
  selectDIAStateReference(m, "protein_accession_cleaned"); n4 <- length(repl(m)$ids); message("AUDIT redo 1/2/strict/skip: ", paste(n1, n2, n3, n4)); expect_identical(c(n1, n2, n3, n4), c(30L, 25L, 21L, 25L))
  # stop after the intensity filter, reopen the project, go on
  m <- aOwner(aObj(x, g), "LFQ", NULL, "protein_accession_cleaned"); intens(m, 1L); s <- m$.context$store; p <- m$.context$experiment_paths; closeDIAStateAdapter(m)
  root <- dirname(p$time_dir); id <- readSavedStoreIdentity(file.path(root, ".workflow-entities", "store.json"))
  m2 <- newDIAStateAdapter(newWorkflowEntityStore(root, id$project_id, id$workflow_id), reopen = TRUE); m2$.context$reference_states <- TRUE; m2$.context$experiment_paths <- p
  n5 <- length(repl(m2)$ids); message("AUDIT reopened: ", n5); expect_identical(n5, 30L); closeDIAStateAdapter(m2) })
