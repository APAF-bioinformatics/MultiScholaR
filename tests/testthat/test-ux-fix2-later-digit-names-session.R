# Groups that start with a digit: the saved differential analysis, the session it is exported to and the integration
# input carry the user's names. A session saved with the fit's names (`grp_`) opens and shows what it held.

.uxdns_reopen <- function(archive, envir = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = envir)
  paths <- list(source_dir = file.path(root, "source"), publication_graphs_dir = file.path(root, "graphs"))
  paths$time_dir <- file.path(paths$publication_graphs_dir, "filtering_qc")
  for (path in unlist(paths)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  session <- new.env(parent = emptyenv())
  session$userData <- new.env(parent = emptyenv())
  session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
  workflow$qc_params <- list()
  utils::capture.output(suppressMessages(adoptDIANativeSession(openDIANativeSession(archive, paths$source_dir),
    workflow, session, paths$source_dir, paths)))
  withr::defer(closeDIAStateAdapter(workflow$state_manager), envir = envir)
  workflow$state_manager
}

# the saved comparisons' tables and the integration input of the owner's current differential analysis
.uxdns_read <- function(manager, inputs, groups) {
  withDIAStateScope(manager, function() {
    manifest <- resolveWorkflowStateValue(manager$.context, manager$.context$snapshot$da_results)
    selected <- selectDIAContrastReference(manifest, manifest$contrasts$friendly_names[[1L]])
    long <- readDIAContrastOutput(selected, "da_proteins_long")$da_proteins_long
    counts <- readDIAContrastOutput(selected, "num_sig_da_molecules_first_go")$num_sig_da_molecules_first_go$table
    item <- protIntegrationInputDifferential(manager, list(matrix = data.frame(feature_id = inputs$features),
      samples = data.frame(Run = inputs$samples, group = groups, stringsAsFactors = FALSE),
      manifest = list(group_column = "group", biological_sample_column = "Run")))
    list(long = as.data.frame(long), counts = as.data.frame(counts), item = item)
  })
}

.uxdns_round_trip <- function() {
  set.seed(12012L)
  inputs <- list(samples = sprintf("S%02d", 1:8), features = sprintf("P%03d", 1:200))
  groups <- rep(c("1h", "24h"), each = 4L)
  values <- matrix(stats::rnorm(1600), 200L, dimnames = list(NULL, inputs$samples))
  values[seq.int(10L, 200L, 10L), 5:8] <- values[seq.int(10L, 200L, 10L), 5:8] + 2
  design <- data.frame(group = groups, Run = inputs$samples, row.names = inputs$samples, stringsAsFactors = FALSE)
  contrasts <- normaliseProtDaContrastsTable(data.frame(contrasts = "group24h-group1h"))
  object <- methods::new("ProteinQuantitativeData",
    protein_quant_table = data.frame(Protein.Group = inputs$features, values, check.names = FALSE),
    protein_id_table = data.frame(Protein.Group = inputs$features, gene_names = inputs$features),
    protein_id_column = "Protein.Group", design_matrix = design, sample_id = "Run", group_id = "group",
    technical_replicate_id = "replicates")
  rlang::local_bindings(config_list = object@args, .env = .GlobalEnv)
  root <- withr::local_tempdir()
  paths <- list(source_dir = file.path(root, "source"), da_output_dir = file.path(root, "da"),
    publication_graphs_dir = file.path(root, "graphs"), export = file.path(root, "export"))
  for (path in paths) dir.create(path)
  out <- new.env()
  shiny::testServer(function(input, output, session) {
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "digit-names", "DIA"),
      WorkflowState$new(audit_enabled = FALSE))
    session$onSessionEnded(function() closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$.context$experiment_paths <- paths
    session$userData$dia_capacity_manager <- manager
    manager$saveState("correlation_filtered", object, list(), "input")
    workflow <- shiny::reactiveValues(state_manager = manager, contrasts_tbl = contrasts)
    da <- shiny::reactiveValues(current_s4_object = getDIAStateReference(manager))
    shiny::observeEvent(input$go, {
      runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0),
        da, workflow, paths)
      out$before <- .uxdns_read(manager, inputs, groups)
      utils::capture.output(suppressMessages(runDIANativeSessionExport(manager, list(design_matrix = design, contrasts_tbl = contrasts,
        final_protein_count = 200L, final_sample_count = 8L), paths$export)))
    })
  }, {
    session$setInputs(go = 1L)
    session$flushReact()
  })
  archive <- list.files(paths$export, "[.]msdia[.]tar$", full.names = TRUE, recursive = TRUE)
  stopifnot(length(archive) == 1L)
  list(before = out$before, after = .uxdns_read(.uxdns_reopen(archive), inputs, groups))
}

.uxdns_values <- function(read) read$item$tables[[1L]][c("feature_id", "log2fc", "p_value", "p_adjusted_bh")]

test_that("saved results, the reopened session and the integration input carry the user's names", {
  got <- .uxdns_round_trip()
  for (read in got) {
    expect_identical(unique(as.character(read$long$comparison)), "24h_vs_1h")
    expect_identical(unique(as.character(read$long$numerator)), "24h")
    expect_identical(unique(as.character(read$counts$comparison)), "24h_vs_1h")
    expect_identical(read$item$block$status, "current")
    expect_identical(read$item$block$comparisons[[1L]]$id, "24h_vs_1h=group24h-group1h")
    expect_setequal(names(read$item$block$comparisons[[1L]]$weights), c("1h", "24h"))
  }
  expect_identical(got$after$long, got$before$long)
  expect_identical(.uxdns_values(got$after), .uxdns_values(got$before))
})

test_that("a session saved with the fit's names opens and shows what it held", {
  # what an earlier version saved: the same run without the two steps that turn the names back
  named <- .uxdns_round_trip()
  old <- testthat::with_mocked_bindings(.uxdns_round_trip(),
    daRestoreFitNames = function(results, safe, original) results,
    daRestoreObjectNames = function(object, group_mapping, safe, original) object)
  expect_identical(unique(as.character(old$before$long$comparison)), "grp_24h_vs_grp_1h")
  expect_identical(old$after$long, old$before$long)
  expect_identical(old$after$counts, old$before$counts)
  expect_identical(old$after$item$block$status, "current")
  expect_identical(.uxdns_values(old$after), .uxdns_values(named$after))
  expect_identical(old$after$item$block$comparisons, named$after$item$block$comparisons)
})
