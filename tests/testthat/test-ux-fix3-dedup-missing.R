# Proteomics Duplicate Removal: a protein with no value in a sample stays missing, records made before replay as they
# were and are named on the card and in the report. Made-up data only.
library(testthat)

dedupKit <- new.env(parent = asNamespace("MultiScholaR"))
local({
  lines <- readLines(test_path("test-kit280-prot-threshold-values.R"))
  eval(parse(text = lines[seq_len(grep("^# ---- T1", lines)[1L] - 1L)]), dedupKit)
})

# The reference: the same method, with a sample that has no value kept missing by hand.
dedupKeptMissing <- function(method) {
  fn <- get(method)
  function(x, na.rm = TRUE) if (all(is.na(x))) NA_real_ else fn(x, na.rm = na.rm)
}

# 6 control against 3 treated samples, values missing more often at low abundance, six proteins on two rows.
dedupFixture <- function(type, n = 200L) {
  design <- dedupKit$k280Design(c(control = 6L, treated = 3L))
  values <- withr::with_seed(11L, {
    level <- stats::rnorm(n, 22, 2)
    x <- level + outer(c(rep(1.2, 20L), rep(0, n - 20L)), as.numeric(design$group == "treated")) +
      matrix(stats::rnorm(n * nrow(design), sd = 0.35), n)
    x[matrix(stats::runif(length(x)), n) < stats::plogis(-1.4 * (level - 19.8))] <- NA
    x
  })
  colnames(values) <- design$Run
  ids <- sprintf("P%03d", seq_len(n))
  ids[n - 0:5] <- ids[1:6]
  values[c(1L, n), 2L] <- NA
  object <- dedupKit$k280Object(data.frame(Protein.Ids = ids, values, check.names = FALSE)[rowSums(!is.na(values)) > 0L, ],
    design)
  object@args <- list(globalParameters = list(workflow_type = type))
  object
}

# Duplicate Removal, the Protein Replicate Filter, normalisation, correlation filter and DA, as the tabs run them.
dedupRoute <- function(type, method, resolver = base::get) {
  object <- dedupFixture(type)
  root <- withr::local_tempdir()
  manager <- dedupKit$k280Owner(root, type)
  on.exit(closeDIAStateAdapter(manager), add = TRUE)
  manager$saveState("protein_accession_cleaned", object, list(), "fixture")
  workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list()))
  head <- function() getDIAStateReference(manager)
  notes <- character()
  out <- list()
  dedupKit$k280Quiet(withDIAStateScope(manager, function() {
    value <- withCallingHandlers(computeDIAReferenceProteinDuplicateRemoval(manager, head(),
      list(aggregation_method = method), aggregation_resolver = resolver),
      warning = function(w) notes <<- c(notes, conditionMessage(w)))
    finishDIAReferenceProteinStep(workflow, value, publish = FALSE)
    out$dedup <<- manager$getState("duplicates_removed")@protein_quant_table
    completeDIAProteinAction(workflow, computeDIAReferenceProteinReplicateFilter(manager, head(),
      list(grouping_variable = "group", parallel_cores = 1L), variant = "rows"), publish = FALSE)
    out$filtered <<- manager$getState("protein_replicate_filtered")@protein_quant_table
    file <- file.path(root, "filtered.tsv")
    writeDIADesignTable(manager, readDIAStateMetadata(manager, head())$data$components$protein_quant_table, file,
      vroom::vroom_write)
    out$export <<- readLines(file)
  }))
  out$da <- dedupKit$k280Quiet(withDIAStateScope(manager, function() {
    parameters <- list(norm_method = "cyclicloess", ruv_mode = "skip", auto_percentage_min = NULL,
      auto_percentage_max = NULL, separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL,
      ruv_percentage = NULL, ruv_k = NULL, grouping = "group")
    run <- computeDIAReferenceNormalization(manager, head(), parameters)
    commit <- diaNormalizationCommit(manager, parameters, run)
    if (!is.null(commit)) commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config,
      commit$description)
    correlated <- computeDIAReferenceCorrelation(manager, run$value$final, "group", 0.1)
    commit <- diaCorrelationCommit(manager, correlated$final, 0.1, FALSE)
    if (!is.null(commit)) commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config,
      commit$description)
    contrasts <- data.frame(contrasts = "treated_vs_control",
      full_format = "treated_vs_control=grouptreated-groupcontrol", friendly_names = "treated_vs_control",
      stringsAsFactors = FALSE)
    da <- new.env(parent = emptyenv())
    da$current_s4_object <- head()
    da$contrasts_available <- contrasts$contrasts
    workflow$contrasts_tbl <- contrasts
    manifest <- runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05,
      treat_lfc_cutoff = 0), da, workflow, manager$.context$experiment_paths, contrasts = contrasts, publish = FALSE)
    as.data.frame(readDIAContrastOutput(manifest$results[[1L]], "da_proteins_long")$da_proteins_long)
  }))
  out$notes <- notes
  out
}

test_that("max through the Replicate Filter and the DA equals the run with the value kept missing", {
  for (type in c("LFQ", "TMT", "DIA")) {
    run <- dedupRoute(type, "max")
    reference <- dedupRoute(type, "max", dedupKeptMissing)
    expect_false(any(is.infinite(unlist(run$dedup[-1L]))), info = type)
    expect_identical(run$dedup, reference$dedup, info = type)
    expect_identical(run$filtered, reference$filtered, info = type)
    expect_identical(run$da, reference$da, info = type)
    expect_false(any(grepl("-Inf", run$export, fixed = TRUE)), info = type)
    expect_length(grep("no non-missing", run$notes), 0L)
  }
})

dedupSmall <- data.frame(Protein.Ids = c("DUP", "DUP", "ONE"), s1 = c(20, 21, 22), s2 = c(NA_real_, NA, NA))
dedupS2 <- function(method) {
  table <- as.data.frame(resolveProteinDuplicateRows(dedupSmall, "Protein.Ids", get(method))$table)
  table$s2
}

test_that("a sample with no value stays missing for max, min and sum; mean and median are as they were", {
  for (method in c("max", "min", "sum")) {
    expect_no_warning(value <- dedupS2(method))
    expect_identical(value, c(NA_real_, NA_real_), info = method)
  }
  expect_identical(dedupS2("mean"), c(NaN, NaN))
  expect_identical(dedupS2("median"), c(NA_real_, NA_real_))
})

test_that("a record made before replays as it was", {
  marker <- workflowReplayRuleMarkers$duplicate_removal_missing
  declaration <- diaProteinDuplicateRemovalOperation()
  expect_identical(workflowReplayRuleOptions(list(parameters = list()), declaration)[[marker$option]], marker$earlier)
  withr::local_options(stats::setNames(list(marker$earlier), marker$option))
  for (case in list(list("max", -Inf), list("min", Inf), list("sum", 0))) {
    expect_no_warning(value <- dedupS2(case[[1L]]))
    expect_identical(value, rep(case[[2L]], 2L), info = case[[1L]])
  }
})

# The analysis record of a project whose Duplicate Removal ran with `method`, made now or under the earlier rule.
dedupOwner <- function(type, method, earlier, env = parent.frame()) {
  manager <- dedupKit$k280Owner(withr::local_tempdir(.local_envir = env), type)
  withr::defer(closeDIAStateAdapter(manager), envir = env)
  manager$saveState("protein_accession_cleaned", dedupFixture(type, 40L), list(), "fixture")
  workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list()))
  marker <- workflowReplayRuleMarkers$duplicate_removal_missing
  withr::with_options(stats::setNames(list(if (earlier) marker$earlier else marker$current), marker$option),
    dedupKit$k280Quiet(withDIAStateScope(manager, function() finishDIAReferenceProteinStep(workflow,
      computeDIAReferenceProteinDuplicateRemoval(manager, getDIAStateReference(manager),
        list(aggregation_method = method)), publish = FALSE))))
  manager
}
dedupNote <- "until Duplicate Removal itself is undone"
dedupReport <- function(manager) reportDuplicateText(reportRecordFacts(buildWorkflowAnalysisRecord(manager)))

test_that("the report names an earlier max run, and nothing else", {
  for (type in c("LFQ", "TMT", "DIA")) {
    expect_match(dedupReport(dedupOwner(type, "max", TRUE)), dedupNote, fixed = TRUE, info = type)
    expect_no_match(dedupReport(dedupOwner(type, "max", FALSE)), dedupNote, fixed = TRUE, info = type)
  }
  for (method in c("mean", "median"))
    expect_no_match(dedupReport(dedupOwner("DIA", method, TRUE)), dedupNote, fixed = TRUE, info = method)
})

test_that("the card says it for an earlier max run only", {
  for (case in list(list(TRUE, "max"), list(FALSE, "max"), list(TRUE, "mean"))) {
    manager <- dedupOwner("DIA", case[[2L]], case[[1L]])
    workflow_data <- shiny::reactiveValues(state_manager = manager)
    shiny::testServer(mod_prot_qc_protein_dedup_server, args = list(workflow_data = workflow_data,
      omic_type = "proteomics", experiment_label = "made-up"), {
      shown <- tryCatch(output$duplicate_missing_note$html, error = function(e) "")
      expect_identical(grepl(dedupNote, paste(shown, collapse = ""), fixed = TRUE), case[[1L]] && case[[2L]] == "max",
        info = paste(case, collapse = " "))
    })
  }
  expect_match(as.character(mod_prot_qc_protein_dedup_ui("card")), "card-duplicate_missing_note", fixed = TRUE)
})

# A session file is adopted with no provenance for its steps: the method comes from the step's saved settings.
dedupAdopted <- function(manager, forget = character(), env = parent.frame()) {
  records <- manager$states
  records$duplicates_removed$config[forget] <- NULL
  value <- list(workflow_type = "DIA", r6_complete_states = records, r6_state_history = manager$getHistory(),
    r6_current_state_name = manager$current_state, current_s4_object = manager$getState(),
    design_matrix = manager$getState()@design_matrix, final_protein_count = 1L, final_sample_count = 9L)
  source <- withr::local_tempdir(.local_envir = env)
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
  session <- new.env(parent = emptyenv())
  session$userData <- new.env(parent = emptyenv())
  session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
  withr::local_options(multischolar.dia_native_sessions = TRUE)
  dedupKit$k280Quiet(ingestDIANativeLegacySession(value, workflow, session, source))
  withr::defer(closeDIAStateAdapter(workflow$state_manager), envir = env)
  workflow$state_manager
}

test_that("a session file's steps are named from their saved settings, where the method is known", {
  old <- dedupAdopted(dedupOwner("DIA", "max", TRUE))
  steps <- buildWorkflowAnalysisRecord(old)$steps
  expect_identical(Filter(function(step) identical(step$state, "duplicates_removed"), steps)[[1L]]$operation, "legacy")
  expect_match(dedupReport(old), dedupNote, fixed = TRUE)
  expect_no_match(dedupReport(dedupAdopted(dedupOwner("DIA", "max", FALSE))), dedupNote, fixed = TRUE)
  expect_no_match(dedupReport(dedupAdopted(dedupOwner("DIA", "mean", TRUE))), dedupNote, fixed = TRUE)
  expect_no_match(dedupReport(dedupAdopted(dedupOwner("DIA", "max", TRUE), "aggregation_method")), dedupNote,
    fixed = TRUE)
})

test_that("doing what the sentence says, with the app's own Undo, ends as if the value had been kept missing", {
  marker <- workflowReplayRuleMarkers$duplicate_removal_missing
  run <- function(earlier, env = parent.frame()) {
    manager <- dedupOwner("DIA", "max", earlier, env)
    workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list()))
    replicate <- function() dedupKit$k280Quiet(withDIAStateScope(manager, function() completeDIAProteinAction(workflow,
      computeDIAReferenceProteinReplicateFilter(manager, getDIAStateReference(manager),
        list(grouping_variable = "group", parallel_cores = 1L), variant = "rows"), publish = FALSE)))
    replicate()
    list(manager = manager, workflow = workflow, replicate = replicate)
  }
  old <- run(TRUE)
  expect_true(any(is.infinite(unlist(old$manager$getState("protein_replicate_filtered")@protein_quant_table[-1L]))))
  expect_match(dedupReport(old$manager), dedupNote, fixed = TRUE)
  while ("duplicates_removed" %in% diaStateHistory(old$manager))
    dedupKit$k280Quiet(withDIAStateScope(old$manager, function() runProteinDuplicateRemovalRevertStep(old$workflow)))
  dedupKit$k280Quiet(withDIAStateScope(old$manager, function()
    runProteinDuplicateRemovalStep(old$workflow, "max")))
  old$replicate()
  reference <- run(FALSE)
  table <- function(manager) as.data.frame(manager$getState("protein_replicate_filtered")@protein_quant_table)
  expect_false(any(is.infinite(unlist(table(old$manager)[-1L]))))
  expect_equal(table(old$manager), table(reference$manager))
  expect_no_match(dedupReport(old$manager), dedupNote, fixed = TRUE)
})
