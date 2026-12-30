library(testthat)

# A design whose pooled or QC samples have a group of their own ("Pool"): the differential analysis leaves the samples
# out of the model, and their group with them (before, an RNA run stopped with "empty group(s): Pool"). Made-up data only.

# An RNA object with groups A and B and two pooled samples, in a group of their own or inside A and B; `levels` places
# the pool group.
.pool_trx <- function(levels = c("A", "B", "Pool"), own = TRUE, roles = c("pooled", "pooled")) {
  runs <- c(paste0("A", 1:3), paste0("B", 1:3), "P1", "P2")
  counts <- withr::with_seed(1253L, matrix(stats::rnbinom(8L * 40L, mu = 80, size = 5), 40L, dimnames = list(NULL, runs)))
  table <- data.frame(GeneID = paste0("g", 1:40), GeneName = paste0("n", 1:40), counts, check.names = FALSE)
  design <- data.frame(Run = runs, group = c(rep(c("A", "B"), each = 3L), if (own) c("Pool", "Pool") else c("A", "B")),
    sample_role = c(rep("sample", 6L), roles), stringsAsFactors = FALSE)
  design <- design[order(match(design$group, levels)), ]
  createTranscriptomicsAssayData(list(counts = table), design, levels[levels %in% design$group])
}

for (at in list(first = c("Pool", "A", "B"), middle = c("A", "Pool", "B"), last = c("A", "B", "Pool"))) local({
  levels <- at
  test_that(paste("the model's RNA object has no pool group, the order of the others kept:", paste(levels, collapse = " ")), {
    object <- .pool_trx(levels)
    modelled <- omicsModelObject(object)
    expect_identical(modelled@args$group_levels, c("A", "B"))
    inputs <- trxAssayInputs(modelled)
    expect_identical(levels(inputs$group), c("A", "B"))
    expect_identical(sort(colnames(inputs$counts)), sort(c(paste0("A", 1:3), paste0("B", 1:3))))
    expect_true(methods::validObject(modelled))
    # the object the pages read is not touched
    expect_identical(object@args$group_levels, levels)
  })
})

test_that("pooled samples inside ordinary groups, and a design without any, keep the object's levels as they were", {
  spread <- .pool_trx(c("B", "A"), own = FALSE)
  expect_identical(omicsModelObject(spread)@args, spread@args)
  plain <- .pool_trx(c("B", "A"), own = FALSE, roles = c("sample", "sample"))
  expect_identical(omicsModelObject(plain), plain)
})

test_that("a group without samples for any other reason is still refused", {
  for (object in list(.pool_trx(), .pool_trx(c("A", "B"), own = FALSE))) {
    object@args$group_levels <- c(object@args$group_levels, "Z")
    expect_error(trxAssayInputs(omicsModelObject(object)), "empty group(s): Z", fixed = TRUE)
  }
})

test_that("with one group of ordinary samples left, the refusal says so", {
  object <- .pool_trx()
  object@design_matrix$sample_role[object@design_matrix$group == "B"] <- "qc"
  expect_error(trxAssayInputs(omicsModelObject(object)), paste("The differential analysis compares two groups, and only",
    "the group A has samples that are not marked as pooled, QC, blank or empty."), fixed = TRUE)
  object@design_matrix$sample_role <- "pooled"
  expect_error(trxAssayInputs(omicsModelObject(object)),
    "No group has samples that are not marked as pooled, QC, blank or empty, so there is nothing to compare.",
    fixed = TRUE)
})

# --- the run as the tabs make it -------------------------------------------------------------------------------------

# The screening corpus with two pooled samples added, in a group of their own placed `where`, or inside RPMI and Sera.
.pool_corpus <- function(where, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  from <- module_ci_trx_corpus()
  file.copy(list.files(from, full.names = TRUE), dir)
  counts <- utils::read.delim(file.path(from, "counts.tsv"), check.names = FALSE)
  counts$P1 <- counts[["RPMI_01_r1"]] + 1L
  counts$P2 <- counts[["Sera_01_r1"]] + 1L
  utils::write.table(counts, file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  design <- utils::read.delim(file.path(from, "design_matrix.tab"), stringsAsFactors = FALSE)
  design$sample_role <- "sample"
  spread <- identical(where, "spread")
  pool <- data.frame(Run = c("P1", "P2"), group = if (spread) c("RPMI", "Sera") else "Pool", replicates = 4:5,
    sample_role = "pooled")
  design <- switch(where, first = rbind(pool, design), middle = rbind(design[design$group == "RPMI", ], pool,
    design[design$group == "Sera", ]), rbind(design, pool))
  utils::write.table(design, file.path(dir, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
  list(dir = dir, levels = switch(where, first = c("Pool", "RPMI", "Sera"), middle = c("RPMI", "Pool", "Sera"),
    last = c("RPMI", "Sera", "Pool"), c("RPMI", "Sera")))
}

.pool_run <- function(where, ruv, env = parent.frame()) {
  corpus <- .pool_corpus(where, env)
  fixture <- module_ci_trx_project(corpus$dir, env = env, levels = corpus$levels)
  # a declared RUV design takes the number of factors given by hand
  out <- module_ci_trx_tabs_journey(fixture, norm = c(list(ruv_mode = "automatic", ruv_design = ruv),
    if (!identical(ruv, "none")) list(ruv_k_rule = "user", ruv_k_user = 1)))
  list(out = out, fixture = fixture, table = out$da$da_genes_long)
}

for (ruv in c("none", "groups_all_features")) local({
  ruv <- ruv
  test_that(paste("an RNA run with a pool group gives what the same pooled samples inside the groups give; RUV:", ruv), {
    skip_if_not_installed("edgeR")
    skip_if_not_installed("RUVSeq")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    spread <- .pool_run("spread", ruv)
    said <- function(run) paste(vapply(run$out$notes, `[[`, "", "message"), collapse = " | ")
    expect_identical(spread$out$errors, character(), info = said(spread))
    expect_gt(NROW(spread$table), 0L)
    for (where in c("first", "middle", "last")) {
      own <- .pool_run(where, ruv)
      expect_identical(own$out$errors, character(), info = paste(where, said(own)))
      refused <- grep("empty group", vapply(own$out$notes, `[[`, "", "message"), value = TRUE)
      expect_identical(refused, character(), info = where)
      expect_identical(own$fixture$workflow$tab_status$differential_analysis, "complete", info = where)
      # the same genes and values; the pool's position changes nothing
      at <- function(x) as.data.frame(x)[order(x$comparison, x$GeneID), c("GeneID", "comparison", "logFC", "PValue", "FDR")]
      expect_equal(at(own$table), at(spread$table), ignore_attr = TRUE, tolerance = 1e-8, info = where)
    }
  })
})

# --- the other omics, a pool group of their own -----------------------------------------------------------------------

for (omic in c("lipid", "metab")) local({
  omic <- omic
  test_that(sprintf("%s: a pool group of its own is left out and the run completes, as with the samples inside a group", omic), {
    skip_if_not(workflowOwnerCapable())
    run <- function(pool_group) {
      object <- omicsDaContrastsFixture(omic)
      data_slot <- if (identical(omic, "lipid")) "lipid_data" else "metabolite_data"
      assays <- lapply(methods::slot(object, data_slot), function(table) {
        table$P1 <- table$S1 + 0.1
        table$P2 <- table$S5 - 0.1
        table
      })
      methods::slot(object, data_slot) <- assays
      design <- object@design_matrix
      design$sample_role <- "sample"
      object@design_matrix <- rbind(design, data.frame(Run = c("P1", "P2"), group = pool_group, batch = c("b1", "b2"),
        sample_role = "pooled"))
      workflow <- omicsTestOwner(object, "da_input")
      manager <- workflow$state_manager
      wrapper <- if (identical(omic, "lipid")) runLipidReferenceDaAnalysis else runMetabReferenceDaAnalysis
      utils::capture.output(made <- suppressWarnings(suppressMessages(wrapper(manager, getWorkflowStateReference(manager),
        list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0),
        omicsDaContrastsTable("groupB-groupA")))))
      made$results[[if (identical(omic, "lipid")) "da_lipids_long" else "da_metabolites_long"]]
    }
    own <- run("Pool")
    inside <- run(c("A", "B"))
    expect_gt(NROW(own), 0L)
    expect_equal(as.data.frame(own), as.data.frame(inside), ignore_attr = TRUE, tolerance = 1e-8)
  })
})

test_that("proteomics: a pool group of its own is left out and the run completes, as with the samples inside a group", {
  run <- function(pool_group) {
    root <- withr::local_tempdir()
    paths <- lapply(stats::setNames(nm = c("source_dir", "da_output_dir", "publication_graphs_dir")),
      function(name) file.path(root, name))
    for (folder in paths) dir.create(folder)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "pool-project", "DIA"),
      WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    manager$.context$experiment_paths <- paths
    ids <- paste0("P", 1:60)
    runs <- paste0("S", 1:8)
    values <- withr::with_seed(1L, matrix(stats::rnorm(480L, 22, 0.3), 60L, dimnames = list(NULL, runs)))
    design <- data.frame(Run = runs, group = c(rep(c("A", "B"), each = 3L), rep_len(pool_group, 2L)),
      sample_role = c(rep("sample", 6L), "pooled", "pooled"), stringsAsFactors = FALSE)
    object <- methods::new("ProteinQuantitativeData",
      protein_quant_table = data.frame(Protein.Ids = ids, values, check.names = FALSE), design_matrix = design,
      sample_id = "Run", group_id = "group", protein_id_column = "Protein.Ids",
      protein_id_table = data.frame(Protein.Ids = ids, gene_names = paste0("GENE", seq_along(ids))),
      args = list(globalParameters = list(workflow_type = "DIA", use_limpa = FALSE),
        deAnalysisParameters = list(formula_string = "~ 0 + group")))
    setDIAStepProvenance(manager, "design_builder")
    manager$saveState("correlation_filtered", object, list(), "fixture")
    contrasts <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A", full_format = "B_vs_A=groupB-groupA")
    workflow <- list2env(list(state_manager = manager, contrasts_tbl = contrasts, tab_status = list(), config_list = list()))
    withDIAStateScope(manager, function() {
      data <- new.env(parent = emptyenv())
      data$current_s4_object <- getDIAStateReference(manager)
      data$contrasts_available <- contrasts$contrasts
      utils::capture.output(manifest <- suppressWarnings(suppressMessages(runDIAReferenceDaAnalysis(list(
        formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), data, workflow, paths,
        contrasts = contrasts, publish = FALSE))))
      lapply(manifest$results, function(result) as.data.frame(materializeDIATable(manager$.context,
        result$tables$da_proteins_long, result$columns)))
    })
  }
  skip_if_not(workflowOwnerCapable())
  own <- run("Pool")
  expect_gt(NROW(own[[1L]]), 0L)
  expect_equal(own, run(c("A", "B")), ignore_attr = TRUE, tolerance = 1e-8)
})
