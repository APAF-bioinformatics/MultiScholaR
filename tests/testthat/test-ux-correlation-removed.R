library(testthat)

# The correlation filter names the samples it removed, and asks before it removes a whole group.
for (file in c("test-ux-stopped-filter.R", "test-ux-fix2-da-no-samples.R")) {
  for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  }
}

ucrModals <- function(env = parent.frame()) {
  shown <- new.env(parent = emptyenv())
  shown$html <- character()
  testthat::local_mocked_bindings(
    showModal = function(ui, ...) shown$html <- c(shown$html, as.character(ui)),
    removeModal = function(...) invisible(NULL), .package = "shiny", .env = env)
  shown
}

# A threshold at which the group whose best pair is the weakest has no sample left, and another group still has one.
ucrGroupThreshold <- function(object, pairs) {
  columns <- paste0(object@sample_id, c(".x", ".y"))
  names <- c(as.character(pairs[[columns[1L]]]), as.character(pairs[[columns[2L]]]))
  best <- tapply(rep(pairs$pearson_correlation, 2L), names, max)
  design <- as.data.frame(object@design_matrix)
  groups <- design$group[match(names(best), as.character(design[[object@sample_id]]))]
  by_group <- sort(tapply(as.numeric(best), groups, max))
  testthat::expect_lt(by_group[[1L]], by_group[[2L]])
  list(threshold = mean(by_group[1:2]), group = names(by_group)[[1L]])
}

test_that("the removal lists the samples with their groups and how many are left", {
  design <- data.frame(Run = c("a1", "a2", "b1", "b2"), group = c("A", "A", "B", "B"))
  removal <- omicsCorrelationRemoval(design, "Run", "group", c("b1", "b2"))
  expect_identical(removal$lost, "B")
  expect_identical(omicsCorrelationRemovalText(removal),
    "Removed 2 samples: b1 (group B), b2 (group B).\nSamples left in each group: A 2, B 0.")
  expect_identical(omicsCorrelationRemovalText(omicsCorrelationRemoval(design, "Run", "group", character())),
    "No sample was removed.\nSamples left in each group: A 2, B 2.")
})

test_that("a comparison with a group that has no sample left is said as that", {
  design <- data.frame(Run = c("a1", "a2", "c1", "c2"), group = c("A", "A", "C", "C"))
  text <- omicsDaPlainGroupErrors("DA contrast 'B' references terms absent from the model matrix: groupB", design,
    "group", data.frame(contrasts = "B_vs_A=groupB-groupA"))
  expect_match(text, "needs group 'B', which has no sample", fixed = TRUE)
})

test_that("removing every sample is left to the filter's own refusal", {
  design <- data.frame(Run = c("a1", "b1"), group = c("A", "B"))
  expect_true(omicsCorrelationGroupAllowed(list(), omicsCorrelationRemoval(design, "Run", "group", c("a1", "b1")), 0.9))
})

for (case in list(c("LFQ", "worker"), c("LFQ", "process"), c("TMT", "process"), c("DIA", "process"), c("DIA_LIMPA", "worker"),
  c("DIA_LIMPA", "process"))) local({
  type <- case[[1L]]
  managed <- identical(case[[2L]], "worker")
  limpa <- identical(type, "DIA_LIMPA")
  test_that(paste(type, case[[2L]], "- a whole group is asked about first; Cancel changes nothing"), {
    skip_if_not(workflowOwnerCapable())
    shown <- ucrModals()
    result <- usfDrive(make = if (limpa) protNormW1LimpaOwner else protNormCoreOwner, type = if (!limpa) type,
      managed = managed, steps = function(press, seen) {
        manager <- seen$fixture$manager
        do.call(press, c(list("run_normalization"), if (!limpa) list(ruv_mode = "skip")))
        state <- function() list(head = manager$current_state, history = unlist(manager$getHistory()),
          table = digest::digest(as.data.frame(usfState(list(manager = manager))@protein_quant_table)),
          files = tools::md5sum(list.files(seen$fixture$manager$.context$experiment_paths$protein_qc_dir,
            full.names = TRUE)))
        source <- usfState(list(manager = manager))
        chosen <- ucrGroupThreshold(source, protNormCoreQuiet(pearsonCorForSamplePairs(source,
          tech_rep_remove_regex = "pool", correlation_group = "group")))
        seen$group <- chosen$group
        before <- state()
        press("apply_correlation_filter", min_pearson_correlation_threshold = chosen$threshold)
        seen$asked <- shown$html
        seen$unchanged <- identical(state(), before)
        press("cancel_correlation_loss")
        seen$cancelled <- identical(state(), before)
        press("confirm_correlation_loss")
        seen$after_cancel <- identical(state(), before)
        press("apply_correlation_filter")
        press("confirm_correlation_loss")
        seen$applied <- state()
        seen$summary <- seen$removed_text()
        press("confirm_correlation_loss")
        seen$twice <- identical(state(), seen$applied)
        seen$table <- usfState(list(manager = manager))
        seen$expected <- protNormCoreQuiet(filterSamplesByProteinCorrelationThreshold(source,
          pearson_correlation_per_pair = pearsonCorForSamplePairs(source, tech_rep_remove_regex = "pool",
            correlation_group = "group"), min_pearson_correlation_threshold = chosen$threshold))
        seen$record <- Filter(function(step) identical(step$state, "correlation_filtered"),
          withDIAStateScope(manager, function() buildWorkflowAnalysisRecord(manager))$steps)
        # applied again over the earlier filter: it reads the normalisation's table again and replaces that filter
        press("apply_correlation_filter")
        press("confirm_correlation_loss")
        seen$record_again <- Filter(function(step) identical(step$state, "correlation_filtered"),
          withDIAStateScope(manager, function() buildWorkflowAnalysisRecord(manager))$steps)
        # none removed
        do.call(press, c(list("run_normalization"), if (!limpa) list(ruv_mode = "skip")))
        # the list is of the table the normalisation replaced
        seen$renormalised <- seen$removed_text()
        seen$renormalised_summary <- seen$correlation_text()
        seen$in_use <- any(grepl("correlation_filtered$", workflowLineHistory(manager)))
        press("apply_correlation_filter", min_pearson_correlation_threshold = 0)
        seen$none <- seen$removed_text()
        # Reset puts the table back and takes the list off the page
        seen$log$notes <- character()
        press("reset_normalization")
        seen$reset_list <- seen$removed_text()
        seen$reset_notes <- seen$log$notes
      })
    expect_length(result$asked, 1L)
    expect_match(result$asked[[1L]], paste("every sample of group", result$group), fixed = TRUE)
    expect_match(result$asked[[1L]], "Nothing has changed yet.", fixed = TRUE)
    expect_true(result$unchanged)
    expect_true(result$cancelled)
    expect_true(result$after_cancel)
    expect_identical(result$applied$head, "correlation_filtered")
    expect_match(result$summary, "Removed [0-9]+ samples?: ")
    expect_match(result$summary, paste(result$group, "0"), fixed = TRUE)
    expect_true(result$twice)
    expect_identical(as.data.frame(result$table@protein_quant_table), as.data.frame(result$expected@protein_quant_table))
    removed <- unlist(result$record[[length(result$record)]]$outcomes$correlation_removed_from_design)
    expect_true(length(removed) > 0L)
    again <- unlist(result$record_again[[length(result$record_again)]]$outcomes$correlation_removed_from_design)
    expect_identical(sort(again), sort(removed))
    # with limpa the filtered table stays in use after another normalisation; elsewhere the summary and the list go
    if (limpa) {
      expect_true(result$in_use)
      expect_match(result$renormalised, "Samples left in each group")
    } else {
      expect_false(result$in_use)
      expect_no_match(result$renormalised, "Removed|Samples left")
      expect_no_match(result$renormalised_summary, "[0-9]")
    }
    expect_match(result$none, "No sample was removed.", fixed = TRUE)
    expect_no_match(result$reset_list, "Removed|Samples left|No sample")
    expect_false(any(grepl("Error", result$reset_notes, fixed = TRUE)))
    expect_true(any(grepl("reset", result$reset_notes, ignore.case = TRUE)))
    # the differential analysis of the filtered table says why a comparison with that group cannot be tested
    groups <- unique(as.character(result$table@design_matrix$group))
    table <- result$table
    testthat::local_mocked_bindings(assertDIAExportReady = function(...) invisible(NULL),
      isSavedWorkflowReference = function(...) TRUE, readDIAStateMetadata = function(...) list(data = list()),
      readDIAExecutionComponents = function(...) table, .package = "MultiScholaR")
    comparison <- paste0("group", result$group, "-group", setdiff(groups, result$group)[[1L]])
    request <- function() diaDaRequest(NULL, list(formula_string = "~ 0 + group"), list(current_s4_object = "filtered"),
      list(), data.frame(contrasts = comparison), data.frame())
    # a factor keeps the removed group as a level, text does not: both say which group has no sample
    for (as_column in list(factor, as.character)) {
      table@design_matrix$group <- if (identical(as_column, factor))
        factor(as.character(result$table@design_matrix$group), levels = c(groups, result$group)) else
          as.character(result$table@design_matrix$group)
      expect_error(request(), if (length(groups) == 1L && identical(as_column, as.character))
        "Only one group has samples" else paste0("group '?", result$group, "'?(, which)? has no sample"))
    }
  })
})

# The replicates of the first group are given values that do not correlate with each other.
ucrFixture <- omicsDaContrastsFixture
omicsDaContrastsFixture <- function(omic) {
  object <- ucrFixture(omic)
  slot <- if (identical(omic, "lipid")) "lipid_data" else "metabolite_data"
  design <- as.data.frame(object@design_matrix)
  members <- as.character(design[[object@sample_id]][design$group == design$group[[1L]]])
  assays <- lapply(methods::slot(object, slot), function(assay) {
    for (i in seq_along(members)) assay[[members[[i]]]] <- 10 + cos(2 * pi * (seq_len(nrow(assay)) / nrow(assay) +
      i / length(members)))
    assay
  })
  methods::slot(object, slot) <- assays
  object
}

for (omic in c("lipid", "metab")) local({
  omic <- omic
  test_that(paste(omic, "- a whole group is asked about first; Apply anyway removes it"), {
    case <- noSamplesCase(omic)
    shown <- ucrModals()
    manager <- case$workflow$state_manager
    design <- as.data.frame(case$workflow$design_matrix)
    group <- design$group[[1L]]
    suppressMessages(suppressWarnings(shiny::testServer(case$norm, args = list(id = "norm", workflow_data = case$workflow,
      experiment_paths = case$paths, omic_type = case$type, experiment_label = "test"), {
      norm_data <- session$returned
      norm_data$post_norm_obj <- getWorkflowStateReference(manager, paste0(case$omic, "_normalized"))
      norm_data$normalization_complete <- TRUE
      before <- manager$current_state
      session$setInputs(ruv_grouping_variable = "group", min_pearson_correlation_threshold = 0.5)
      session$setInputs(apply_correlation_filter = 1L)
      expect_length(shown$html, 1L)
      expect_match(shown$html[[1L]], paste("every sample of group", group), fixed = TRUE)
      expect_identical(manager$current_state, before)
      expect_false(isTRUE(norm_data$correlation_filtering_complete))
      session$setInputs(cancel_correlation_loss = 1L)
      session$setInputs(confirm_correlation_loss = 1L)
      expect_identical(manager$current_state, before)
      # nor is the threshold of the cancelled press kept for a session or an export summary
      expect_null(norm_data$ruv_run_inputs$min_pearson_correlation_threshold)
      session$setInputs(apply_correlation_filter = 2L)
      session$setInputs(confirm_correlation_loss = 2L)
      expect_true(isTRUE(norm_data$correlation_filtering_complete))
      applied <- manager$current_state
      session$setInputs(confirm_correlation_loss = 3L)
      expect_identical(manager$current_state, applied)
      expect_length(shown$html, 2L)
      expect_match(paste(output$correlation_removed_samples$html, collapse = " "), "Removed [0-9]+ samples?: ")
      # a second press that is cancelled leaves the applied threshold, in the tab's kept inputs and in the export
      session$setInputs(min_pearson_correlation_threshold = 0.51)
      session$setInputs(apply_correlation_filter = 3L)
      expect_length(shown$html, 3L)
      session$setInputs(cancel_correlation_loss = 2L)
      expect_identical(norm_data$ruv_run_inputs$min_pearson_correlation_threshold, 0.5)
      # the other boxes the summary names, as the page holds them
      session$setInputs(norm_method = "cyclicloess", ruv_mode = "skip", apply_itsd = FALSE, log_offset = 1)
      session$setInputs(export_session = 1L)
      written <- list.files(case$paths$source_dir, "filtered_session_summary\\.txt$", full.names = TRUE, recursive = TRUE)
      expect_length(written, 1L)
      expect_identical(grep("Correlation threshold", readLines(written[[1L]]), value = TRUE), "- Correlation threshold: 0.5")
      # once the table in use no longer comes through the filter, neither the list nor the summary is shown (the mock
      # is closed here: one left to the end of the test would outlive the server's expression)
      testthat::with_mocked_bindings({
        norm_data$normalisation_runs <- 1L
        session$flushReact()
        expect_no_match(paste(output$correlation_removed_samples$html, collapse = " "), "Removed")
        expect_identical(output$correlation_filter_summary, "Apply correlation filter to see results...")
      }, workflowLineHistory = function(...) paste0(case$omic, "_normalized"), .package = "MultiScholaR")
    })))
    steps <- buildWorkflowAnalysisRecord(manager)$steps
    selection <- steps[[length(steps)]]$outcomes
    expect_true(length(unlist(selection$correlation_removed_from_design)) > 0L)
  })
})

test_that("a group column with one group left is said as that", {
  design <- data.frame(Run = c("a1", "a2"), group = c("A", "A"))
  text <- omicsDaPlainGroupErrors(paste("DA formula variable 'group' has a single level in the design; a model term needs",
    "at least two. Remove it from the formula."), design, "group", data.frame(contrasts = "B_vs_A=groupB-groupA"))
  expect_match(text, "^Only one group has samples \\('A'\\)")
  expect_no_match(text, "Remove it from the formula")
})

methods::setClass("UcrAssays", representation(lipid_data = "list", design_matrix = "data.frame",
  sample_id = "character", group_id = "character", args = "list"), where = environment())

test_that("a group that loses its last values in one assay is found when its other samples had none there", {
  design <- data.frame(Run = c("a1", "a2", "b1", "b2"), group = c("A", "A", "B", "B"))
  # b1 fails everywhere and is removed; b2 had no value in the second assay already, so B has none there afterwards
  object <- methods::new("UcrAssays", design_matrix = design, sample_id = "Run", group_id = "group",
    args = list(kept = 1L), lipid_data = list(first = data.frame(a1 = 1, a2 = 1, b1 = 1, b2 = 1),
      second = data.frame(a1 = 1, a2 = 1, b1 = 1, b2 = NA_real_)))
  pairs <- function(x, y, r) data.frame(Run.x = x, Run.y = y, pearson_correlation = r)
  correlations <- list(first = pairs(c("a1", "a1", "b1"), c("a2", "b2", "a2"), c(0.9, 0.9, 0.1)),
    second = pairs(c("a1", "b1"), c("a2", "a1"), c(0.9, 0.1)))
  filtered <- suppressMessages(omicsCorrelationFilterWithinAssay(object, "lipid_data", correlations, 0.5))
  expect_identical(filtered@args$correlation_blanked, list(second = "B"))
  expect_identical(as.character(filtered@design_matrix$Run), c("a1", "a2", "b2"))
  # nothing emptied: the object's arguments are as they were
  unchanged <- suppressMessages(omicsCorrelationFilterWithinAssay(object, "lipid_data", correlations, 0))
  expect_identical(unchanged@args, object@args)
})

test_that("with one group left the emptied group is named, for every omic, without advising to drop 'group'", {
  design <- data.frame(Run = c("a1", "a2"), group = c("A", "A"))
  contrasts <- data.frame(contrasts = "B_vs_A=groupB-groupA")
  for (error in c(paste("DA formula variable 'group' has a single level in the design; a model term needs at least two.",
    "Remove it from the formula."), paste("Lipidomics design: the model formula '~ 0 + group' cannot be used: contrasts",
    "can be applied only to factors with 2 or more levels"))) {
    text <- omicsDaPlainGroupErrors(error, design, "group", contrasts)
    expect_match(text, "Group 'B' has no samples left, so the comparison 'groupB-groupA' cannot be made.", fixed = TRUE)
    expect_no_match(text, "from the formula")
  }
})

test_that("a comparison of a factor group with no sample says that the group has none left", {
  design <- data.frame(Run = c("a1", "a2", "c1", "c2"), group = factor(c("A", "A", "C", "C"), levels = c("A", "B", "C")))
  split <- daSplitEstimableDesign(design, "~ 0 + group", "B_vs_A=groupB-groupA")
  expect_match(split$not_estimable[[1L]]$reason, "group B has no samples left", fixed = TRUE)
})

test_that("averaged technical replicates: the removed samples are the averaged ones, with their groups", {
  values <- withr::with_seed(1L, matrix(stats::rnorm(200L * 8L, 10, 1), 200L))
  # the two biological samples of group A agree with each other, those of group B do not
  base <- withr::with_seed(2L, stats::rnorm(200L, 10, 3))
  values[, 1:4] <- base + values[, 1:4] / 20
  design <- data.frame(Run = paste0("r", 1:8), group = rep(c("A", "B"), each = 4L),
    bio = rep(c("A1", "A2", "B1", "B2"), each = 2L))
  table <- cbind(data.frame(Protein.Ids = paste0("p", 1:200)), stats::setNames(as.data.frame(values), design$Run))
  object <- methods::new("ProteinQuantitativeData", protein_quant_table = table, protein_id_column = "Protein.Ids",
    design_matrix = design, sample_id = "Run", group_id = "group", technical_replicate_id = "bio")
  averaged <- protNormCoreQuiet(averageTechReps(object, "group"))
  pairs <- protNormCoreQuiet(pearsonCorForSamplePairs(averaged, tech_rep_remove_regex = "pool", correlation_group = "group"))
  filtered <- protNormCoreQuiet(filterSamplesByProteinCorrelationThreshold(averaged, pearson_correlation_per_pair = pairs,
    min_pearson_correlation_threshold = 0.5))
  removal <- omicsCorrelationRemoval(averaged@design_matrix, "bio", "group",
    setdiff(as.character(averaged@design_matrix$bio), as.character(filtered@design_matrix$bio)))
  expect_identical(removal$removed, c(B1 = "B", B2 = "B"))
  expect_identical(removal$lost, "B")
})

test_that("a group the filter leaves with one sample is listed with 1 and is not asked about", {
  design <- data.frame(Run = c("a1", "a2", "b1", "b2"), group = c("A", "A", "B", "B"))
  removal <- omicsCorrelationRemoval(design, "Run", "group", "b1")
  expect_match(omicsCorrelationRemovalText(removal), "Samples left in each group: A 2, B 1.", fixed = TRUE)
  expect_true(omicsCorrelationGroupAllowed(list(), removal, 0.5))
  # the filter keeps a sample by a pair of its group, so both of that pair: it does not itself leave one sample
  pairs <- data.frame(Run.x = c("a1", "a1", "a2"), Run.y = c("a2", "a3", "a3"), pearson_correlation = c(0.9, 0.1, 0.2))
  kept <- protNormCoreQuiet(filterSamplesByProteinCorrelationThresholdHelper(pairs,
    data.frame(Protein.Ids = "p1", a1 = 1, a2 = 1, a3 = 1), 0.5, Run.x, Run.y,
    Protein.Ids, pearson_correlation))
  expect_identical(sort(setdiff(names(kept), "Protein.Ids")), c("a1", "a2"))
})

test_that("a filter applied again after a RUV step records the samples it removed", {
  design <- function(runs) data.frame(Run = runs)
  tables <- list(full = design(c("a1", "a2", "b1", "b2")), kept = design(c("a1", "a2")))
  testthat::local_mocked_bindings(materializeWorkflowTable = function(context, reference) tables[[reference]],
    .package = "MultiScholaR")
  entry <- function(table) list(data = list(components = list(design_matrix = table), slots = list(sample_id = "Run")))
  context <- list(snapshot = list(state_history = list("protein_replicate_filtered", "correlation_filtered")))
  records <- list(protein_replicate_filtered = entry("full"))
  # the state names the RUV step in use at the press, which is no longer in the history, or names itself
  for (previous in c("ruv_covariates", "correlation_filtered")) {
    outcomes <- workflowRecordCorrelationOutcomes(list(), "pearson-selection", list(),
      c(entry("kept"), list(previous_state = previous)), records, context)
    expect_identical(outcomes$correlation_removed_from_design, list("b1", "b2"))
  }
})

for (managed in c(FALSE, TRUE)) local({
  managed <- managed
  test_that(paste("a re-import takes the removed samples off the proteomics page,", if (managed) "worker" else "process"), {
    skip_if_not(workflowOwnerCapable())
    shown <- ucrModals()
    make <- function(env) {
      fixture <- protNormCoreOwner(env)
      fixture$workflow <- do.call(shiny::reactiveValues, as.list(fixture$workflow))
      fixture
    }
    result <- usfDrive(make = make, type = "LFQ", managed = managed, steps = function(press, seen) {
      press("run_normalization", ruv_mode = "skip")
      source <- usfState(list(manager = seen$fixture$manager))
      chosen <- ucrGroupThreshold(source, protNormCoreQuiet(pearsonCorForSamplePairs(source,
        tech_rep_remove_regex = "pool", correlation_group = "group")))
      press("apply_correlation_filter", min_pearson_correlation_threshold = chosen$threshold)
      press("confirm_correlation_loss")
      seen$before <- seen$removed_text()
      shiny::isolate(seen$fixture$workflow$analysis_restart <- 1L)
      for (i in seq_len(3L)) press("skip_nothing")
      seen$after <- seen$removed_text()
    })
    expect_match(result$before, "Removed [0-9]+ samples?: ")
    expect_no_match(result$after, "Removed|Samples left")
  })
})
