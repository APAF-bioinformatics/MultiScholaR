# KIT-341 (VAL-834): the sample quality check, the transcriptomics duplicate gene IDs and the transcriptomics QC text.
# The fixtures are the declarations tests' (helper-workflow-metab-declarations.R, helper-workflow-trx-declarations.R).

kit341Inputs <- function(counts) {
  samples <- c("s1", "s2", "s3")
  matrix <- if (counts) matrix(c(5, 0, 3, 0, 10, 1, 0, 0, 0, 0, 0, 0), 4L, 3L, dimnames = list(NULL, samples)) else
    matrix(c(1, 0, NA, 4, 2, 2, 2, NA, 0, 0, 0, 0), 4L, 3L, dimnames = list(NULL, samples))
  list(matrices = list(A = matrix), samples = samples, groups = c(s1 = "g1", s2 = "g1", s3 = "g2"), counts = counts,
    noun = if (counts) "gene" else "metabolite")
}

kit341Correlation <- function(others, odd) {
  samples <- paste0("s", seq_len(others + 1L))
  correlation <- matrix(0.95, others + 1L, others + 1L, dimnames = list(samples, samples))
  correlation[, others + 1L] <- odd
  correlation[others + 1L, ] <- odd
  diag(correlation) <- 1
  correlation
}

kit341Quiet <- function(expr) {
  value <- NULL
  suppressWarnings(suppressMessages(utils::capture.output(value <- expr)))
  value
}

test_that("KIT-341 the per-sample measures: counts give library size, genes detected and the share of zeros", {
  measures <- omicsSampleQcMeasures(kit341Inputs(TRUE))
  expect_identical(names(measures), c("Sample", "Group", "Library size", "Genes detected", "Zero counts (%)"))
  expect_identical(measures[["Library size"]], c(8, 11, 0))
  expect_identical(measures[["Genes detected"]], c(2, 2, 0))
  expect_identical(measures[["Zero counts (%)"]], c(50, 50, 100))
  expect_identical(measures$Group, c("g1", "g1", "g2"))
})

test_that("KIT-341 the per-sample measures: intensities give the features detected and the share missing (zero is not measured)", {
  measures <- omicsSampleQcMeasures(kit341Inputs(FALSE))
  expect_identical(names(measures), c("Sample", "Group", "Metabolites detected", "Missing (%)"))
  expect_identical(measures[["Metabolites detected"]], c(2, 3, 0))
  expect_identical(measures[["Missing (%)"]], c(50, 25, 100))
})

test_that("KIT-341 the outlier flag is the Tukey lower fence of the samples' median correlations", {
  outliers <- omicsSampleQcOutliers(kit341Correlation(5L, 0.5))
  expect_identical(unname(outliers$median_correlation), c(rep(0.95, 5L), 0.5))
  expect_equal(outliers$fence, 0.95)
  expect_identical(outliers$flagged, "s6")
  # A sample at the fence is not below it; with no odd sample nothing is flagged.
  expect_identical(omicsSampleQcOutliers(kit341Correlation(5L, 0.95))$flagged, character())
  # Fewer than 4 samples: no fence, no flag.
  few <- omicsSampleQcOutliers(kit341Correlation(2L, 0.1))
  expect_true(is.na(few$fence))
  expect_identical(few$flagged, character())
})

test_that("KIT-341 the summary flags only; nothing is removed by it, and the correlation is per assay", {
  skip_if_not(workflowOwnerCapable())
  object <- metabDeclarationsObject()
  summary <- omicsSampleQcSummary(metabolomicsDeclarationBinding, object)
  expect_identical(summary$table$Sample, object@design_matrix$Run)
  expect_identical(length(summary$correlation), length(object@metabolite_data))
  expect_true(all(c("Flagged") %in% names(summary$table)))
  expect_true(any(grepl("^Median correlation", names(summary$table))))
  expect_identical(dim(summary$correlation[[1L]]), c(24L, 24L))
  expect_s3_class(omicsSampleQcHeatmap(summary$correlation, summary$groups), "ggplot")
  expect_identical(object@design_matrix$Run, metabDeclarationsObject()@design_matrix$Run)
})

test_that("KIT-341 the flag is computed per assay: a sample is flagged if it is an outlier in any assay, and the assay is named", {
  odd <- kit341Correlation(5L, 0.5)
  fine <- kit341Correlation(5L, 0.95)
  flags <- omicsSampleQcFlags(list(pos = fine, neg = odd))
  expect_identical(flags$flagged, "s6")
  expect_identical(flags$flagged_assays$s6, "neg")
  expect_identical(names(flags$fence), c("pos", "neg"))
  expect_identical(dim(flags$median_correlation), c(6L, 2L))
  expect_match(omicQcSamplesFlagText(flags), "s6 (in neg)", fixed = TRUE)
  expect_identical(omicsSampleQcFlags(list(pos = fine, neg = fine))$flagged, character())
  expect_match(omicQcSamplesFlagText(omicsSampleQcFlags(list(a = kit341Correlation(2L, 0.1)))), "at least 4 samples")
})

test_that("KIT-341 the transcriptomics correlation is on log2 counts per million of the genes with a count in some sample", {
  skip_if_not_installed("edgeR")
  set.seed(1)
  counts <- matrix(rpois(60L, 20), 10L, 6L, dimnames = list(NULL, paste0("s", 1:6)))
  counts[1:2, ] <- 0
  inputs <- list(matrices = list(counts = counts), samples = colnames(counts), groups = stats::setNames(rep(c("a", "b"), 3L), colnames(counts)),
    counts = TRUE, noun = "gene")
  expected <- stats::cor(edgeR::cpm(counts[-(1:2), ], log = TRUE, prior.count = 2))
  expect_equal(omicsSampleQcCorrelation(inputs)$counts, expected)
})

test_that("KIT-341 the removal takes the samples out of every assay and the design, and refuses what cannot be compared", {
  object <- metabDeclarationsObject()
  removed <- omicsSampleRemovalApply(metabolomicsDeclarationBinding, object, c("WT_2_1", "KO_3_2"))
  expect_false(any(c("WT_2_1", "KO_3_2") %in% removed@design_matrix$Run))
  expect_identical(nrow(removed@design_matrix), 22L)
  for (assay in removed@metabolite_data) expect_false(any(c("WT_2_1", "KO_3_2") %in% names(assay)))
  expect_identical(names(removed@args$sample_removals), c("KO_3_2", "WT_2_1"))
  expect_identical(unname(removed@args$sample_removals), as.character(object@design_matrix$group[match(c("KO_3_2", "WT_2_1"), object@design_matrix$Run)]))
  expect_error(omicsSampleRemovalApply(metabolomicsDeclarationBinding, object, character()), class = "omics_sample_removal_invalid")
  expect_error(omicsSampleRemovalApply(metabolomicsDeclarationBinding, object, "nope"), class = "omics_sample_removal_invalid")
  expect_error(omicsSampleRemovalApply(metabolomicsDeclarationBinding, object, object@design_matrix$Run),
    class = "omics_sample_removal_invalid")
  ko <- object@design_matrix$Run[object@design_matrix$group == "KO"]
  expect_error(omicsSampleRemovalApply(metabolomicsDeclarationBinding, object, ko), class = "omics_sample_removal_invalid")
})

test_that("KIT-341 the removal is a recorded step that replays from the record's parameters", {
  skip_if_not(workflowOwnerCapable())
  fixture <- metabDeclarationsOwner(withr::local_tempdir())
  owner <- fixture$owner
  withr::defer(closeDIAStateAdapter(owner))
  config <- fixture$workflow$config_list
  samples <- c("WT_2_1", "KO_3_2")
  kit341Quiet(runWorkflowOmicsReferenceSampleRemoval(metabolomicsDeclarationBinding, owner, samples, config))
  expect_identical(owner$getHistory(), c("initial", "metab_raw_data_s4", "metab_samples_removed"))
  provenance <- owner$.context$snapshot$step_provenance$metab_samples_removed
  expect_identical(provenance$operation, "metab_sample_removal")
  expect_identical(provenance$values$samples, sort(samples))
  head <- withWorkflowStateScope(owner, function() readMetabWorkflowState(owner))
  expect_false(any(samples %in% head@design_matrix$Run))
  # The record names the step and keeps the choice; it is valid.
  record <- buildWorkflowAnalysisRecord(owner)
  expect_true(validateWorkflowAnalysisRecord(record)$valid)
  step <- Filter(function(s) identical(s$operation, "metab_sample_removal"), record$steps)[[1L]]
  recorded <- workflowReplayParameters(step$parameters, workflowOperationEntry("metab_sample_removal")$parameters)
  expect_identical(unlist(recorded$samples), sort(samples))
  # The replay on a second owner reaches the same samples and values.
  second <- metabDeclarationsOwner(withr::local_tempdir())
  withr::defer(closeDIAStateAdapter(second$owner))
  kit341Quiet(replayMetabolomicsStep(second$owner, list(operation = step$operation, state = step$state, description = step$description,
    preceded_by = list()), list(samples = unlist(recorded$samples))))
  replayed <- withWorkflowStateScope(second$owner, function() readMetabWorkflowState(second$owner))
  expect_identical(replayed@design_matrix$Run, head@design_matrix$Run)
  expect_equal(replayed@metabolite_data, head@metabolite_data, ignore_attr = TRUE)
})

test_that("KIT-341 the sample tab marks nothing for removal; the chosen samples are removed and Revert brings them back", {
  skip_if_not(workflowOwnerCapable())
  fixture <- metabDeclarationsOwner(withr::local_tempdir())
  owner <- fixture$owner
  withr::defer(closeDIAStateAdapter(owner))
  out <- new.env(parent = emptyenv())
  kit341Quiet(shiny::testServer(mod_omic_qc_samples_server, args = list(workflow_data = fixture$workflow, omic_type = "metabolomics",
    experiment_label = "kit341", config = omicGuiConfig("metabolomics")), {
      session$setInputs(check_samples = 1L)
      session$flushReact()
      out$after_check <- owner$getHistory()
      session$setInputs(samples_to_remove = "WT_1_1", remove_samples = 1L)
      session$flushReact()
      out$after_remove <- owner$getHistory()
      out$text <- output$sample_results
      session$setInputs(revert_samples = 1L)
      session$setInputs(revert_samples_confirm = 1L) # G1-34: the Undo asks first
      session$flushReact()
      out$after_revert <- owner$current_state
    }))
  expect_identical(out$after_check, c("initial", "metab_raw_data_s4"))
  expect_identical(out$after_remove, c("initial", "metab_raw_data_s4", "metab_samples_removed"))
  expect_match(out$text, "Samples removed: 1 (WT_1_1)", fixed = TRUE)
  expect_identical(out$after_revert, "metab_raw_data_s4")
})

test_that("KIT-341 the transcriptomics duplicate rule keeps the row with the highest mean count (the first of equal rows)", {
  skip_if_not(workflowOwnerCapable())
  object <- trxDeclarationsOwner(withr::local_tempdir(), module_ci_trx_corpus())$object
  table <- object@count_data[[1L]]
  runs <- setdiff(names(table), c("GeneID", "GeneName"))
  # Row 3 repeats row 2's ID with larger counts; row 6 repeats row 5's ID with the same counts.
  table$GeneID[[3L]] <- table$GeneID[[2L]]
  table[3L, runs] <- table[2L, runs] + 5L
  table$GeneID[[6L]] <- table$GeneID[[5L]]
  table[6L, runs] <- table[5L, runs]
  object@count_data[[1L]] <- table
  found <- findDuplicateFeatureIDs(object)
  expect_identical(nrow(found[[1L]]), 2L)
  expect_identical(found[[1L]]$count, c(2L, 2L))
  resolved <- trxResolveDuplicateGenes(object)
  kept <- resolved$object@count_data[[1L]]
  expect_identical(nrow(kept), nrow(table) - 2L)
  expect_false(anyDuplicated(kept$GeneID) > 0L)
  # The larger row (3) stays, not row 2; the equal rows keep the first (row 5's GeneName).
  expect_identical(kept$GeneName[kept$GeneID == table$GeneID[[3L]]], table$GeneName[[3L]])
  expect_identical(kept$GeneName[kept$GeneID == table$GeneID[[5L]]], table$GeneName[[5L]])
  expect_equal(resolved$stats[[1L]]$removed, 2L)
})

test_that("KIT-341 the transcriptomics owner resolves duplicate gene IDs through the shared tab's step, recorded", {
  skip_if_not(workflowOwnerCapable())
  dir <- withr::local_tempdir()
  file.copy(list.files(module_ci_trx_corpus(), full.names = TRUE), dir)
  counts <- utils::read.delim(file.path(dir, "counts.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
  counts$GeneID[[3L]] <- counts$GeneID[[2L]]
  utils::write.table(counts, file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  fixture <- trxDeclarationsOwner(withr::local_tempdir(), dir)
  owner <- fixture$owner
  withr::defer(closeDIAStateAdapter(owner))
  found <- detectWorkflowOmicsDuplicates(transcriptomicsDeclarationBinding, owner)
  expect_equal(found$total, 1L)
  run <- kit341Quiet(runWorkflowOmicsReferenceDuplicateResolution(transcriptomicsDeclarationBinding, owner, fixture$workflow$config_list))
  expect_identical(owner$getHistory(), c("initial", "trx_raw_data_s4", "trx_duplicates_resolved"))
  stats <- omicsDuplicateResolutionStats(run$value, "counts")
  expect_equal(stats[[1L]]$removed, 1L)
  expect_equal(stats[[1L]]$original - stats[[1L]]$resolved, 1L)
  expect_identical(owner$.context$snapshot$step_provenance$trx_duplicates_resolved$operation, "trx_duplicate_resolution")
  expect_true(validateWorkflowAnalysisRecord(buildWorkflowAnalysisRecord(owner))$valid)
  expect_equal(detectWorkflowOmicsDuplicates(transcriptomicsDeclarationBinding, owner)$total, 0L)
})

test_that("KIT-341 the transcriptomics sample removal is a recorded step, and a removal that empties a group is refused", {
  skip_if_not(workflowOwnerCapable())
  fixture <- trxDeclarationsOwner(withr::local_tempdir(), module_ci_trx_corpus())
  owner <- fixture$owner
  withr::defer(closeDIAStateAdapter(owner))
  config <- fixture$workflow$config_list
  expect_error(omicsSampleRemovalApply(transcriptomicsDeclarationBinding, fixture$object,
    fixture$object@design_matrix$Run[fixture$object@design_matrix$group == "Sera"]), class = "omics_sample_removal_invalid")
  kit341Quiet(runWorkflowOmicsReferenceSampleRemoval(transcriptomicsDeclarationBinding, owner, c("RPMI_01_r1", "Sera_01_r1"), config))
  expect_identical(owner$getHistory(), c("initial", "trx_raw_data_s4", "trx_samples_removed"))
  head <- withWorkflowStateScope(owner, function() readTrxWorkflowState(owner))
  expect_false(any(c("RPMI_01_r1", "Sera_01_r1") %in% names(head@count_data[[1L]])))
  expect_identical(nrow(head@design_matrix), 10L)
  expect_identical(owner$.context$snapshot$step_provenance$trx_samples_removed$operation, "trx_sample_removal")
  expect_true(validateWorkflowAnalysisRecord(buildWorkflowAnalysisRecord(owner))$valid)
})

test_that("KIT-341 the transcriptomics QC tab has the duplicate, sample and before-and-after tabs and a lasting filter result", {
  tabs <- htmltools::renderTags(omicQcTabsetUi(shiny::NS("qc"), omicGuiConfig("transcriptomics"), "TRANSCRIPTOMICS"))$html
  for (title in c("Expression Filter", "Duplicate Genes", "Sample Quality", "Before and After", "Finalise QC")) {
    expect_match(tabs, title, fixed = TRUE)
  }
  expect_match(trxQcFilterText(list(before = 5186L, after_filter_by_expr = 5066L, after_zero_variance = 5053L)),
    "Kept 5,053 of 5,186 genes (133 removed: 120 too low to test, 13 with the same value in every sample).", fixed = TRUE)
  for (omic in c("lipidomics", "metabolomics")) {
    html <- htmltools::renderTags(omicQcTabsetUi(shiny::NS("qc"), omicGuiConfig(omic), toupper(omic)))$html
    expect_match(html, "Sample Quality", fixed = TRUE)
  }
})

test_that("KIT-341 the before-and-after figures read the state before and after a QC step", {
  skip_if_not(workflowOwnerCapable())
  skip_if_not_installed("edgeR")
  fixture <- trxDeclarationsOwner(withr::local_tempdir(), module_ci_trx_corpus())
  owner <- fixture$owner
  withr::defer(closeDIAStateAdapter(owner))
  kit341Quiet(runWorkflowOmicsReferenceSampleRemoval(transcriptomicsDeclarationBinding, owner, "RPMI_01_r1", fixture$workflow$config_list))
  expect_identical(unname(trxQcCompareSteps(owner)), "trx_samples_removed")
  figures <- kit341Quiet(trxQcBeforeAfter(owner, "trx_samples_removed"))
  expect_identical(length(unique(figures$before$density$Run)), 12L)
  expect_identical(length(unique(figures$after$density$Run)), 11L)
  expect_s3_class(trxDensityPlot(figures$after$density, "Density: after"), "ggplot")
})

test_that("KIT-341 a transcriptomics removal is refused only when no group would keep two samples", {
  skip_if_not(workflowOwnerCapable())
  object <- trxDeclarationsOwner(withr::local_tempdir(), module_ci_trx_corpus())$object
  design <- object@design_matrix
  group <- names(which.max(table(design$group)))
  members <- design$Run[design$group == group]
  expect_gte(length(members), 3L)
  # A group may keep one sample (its comparisons are not tested); every group at one is refused.
  expect_silent(omicsSampleRemovalApply(transcriptomicsDeclarationBinding, object, members[[1L]]))
  expect_silent(omicsSampleRemovalApply(transcriptomicsDeclarationBinding, object, members[-1L]))
  expect_error(omicsSampleRemovalApply(transcriptomicsDeclarationBinding, object, design$Run[duplicated(design$group)]),
    "no group with two samples", class = "omics_sample_removal_invalid")
  # Metabolomics and lipidomics: a group is refused only when emptied.
  metab <- metabDeclarationsObject()
  ko <- metab@design_matrix$Run[metab@design_matrix$group == "KO"]
  expect_silent(omicsSampleRemovalApply(metabolomicsDeclarationBinding, metab, ko[-1L]))
})

test_that("KIT-341 the record, the study parameters and the workbook state the samples the analyst removed, and stay silent otherwise", {
  skip_if_not(workflowOwnerCapable())
  fixture <- metabDeclarationsOwner(withr::local_tempdir())
  owner <- fixture$owner
  withr::defer(closeDIAStateAdapter(owner))
  expect_null(workflowSampleRemovalSummary(buildWorkflowAnalysisRecord(owner)))
  expect_identical(workflowSampleRemovalStudyLines(buildWorkflowAnalysisRecord(owner)), character())
  kit341Quiet(runWorkflowOmicsReferenceSampleRemoval(metabolomicsDeclarationBinding, owner, c("WT_2_1", "KO_3_2"), fixture$workflow$config_list))
  record <- buildWorkflowAnalysisRecord(owner)
  summary <- workflowSampleRemovalSummary(record)
  expect_identical(summary$rows$sample, c("KO_3_2", "WT_2_1"))
  expect_identical(summary$rows$group, c("KO", "WT"))
  expect_identical(unique(summary$rows$step), "3a_Samples_Removed")
  expect_match(summary$methods, "At the sample quality check (step 3a_Samples_Removed) the analyst removed 2 sample(s) before normalisation, namely KO_3_2 (group KO), WT_2_1 (group WT).",
    fixed = TRUE)
  lines <- workflowSampleRemovalStudyLines(record)
  expect_identical(lines[[1L]], "Sample removal:")
  expect_true(any(startsWith(lines, "* Methods text: At the sample quality check")))
  expect_identical(workflowAnalysisRecordTables(record)$sample_removal$sample, c("KO_3_2", "WT_2_1"))
})

test_that("KIT-341 the sample check refuses a normalised head; the step names and the DA loader know the removal state", {
  skip_if_not(workflowOwnerCapable())
  fixture <- metabDeclarationsOwner(withr::local_tempdir())
  owner <- fixture$owner
  withr::defer(closeDIAStateAdapter(owner))
  out <- new.env(parent = emptyenv())
  out$read <- 0L
  testthat::local_mocked_bindings(
    assertOmicQcHeadNotNormalised = function(binding, manager) rlang::abort("quality-control steps cannot be applied to a table that has already been normalised.",
      class = "omic_qc_input_normalised"),
    omicsSampleQcSummary = function(binding, object) { out$read <- out$read + 1L; stop("the normalised head must not be read") },
    .package = "MultiScholaR")
  kit341Quiet(shiny::testServer(mod_omic_qc_samples_server, args = list(workflow_data = fixture$workflow, omic_type = "metabolomics",
    experiment_label = "kit341", config = omicGuiConfig("metabolomics")), {
      session$setInputs(check_samples = 1L)
      session$flushReact()
    }))
  expect_identical(out$read, 0L)
  expect_match(omicNormStepName(metabolomicsDeclarationBinding, "metab_samples_removed"), "Samples removed (your choice)", fixed = TRUE)
  expect_true(omicDaLoadedStateRefused(metabolomicsDeclarationBinding, "metab_samples_removed"))
})

test_that("KIT-341 the transcriptomics duplicate heading names genes", {
  html <- htmltools::renderTags(omicQcTabsetUi(shiny::NS("qc"), omicGuiConfig("transcriptomics"), "TRANSCRIPTOMICS"))$html
  expect_match(html, "Duplicate Gene Resolution", fixed = TRUE)
  html <- htmltools::renderTags(omicQcTabsetUi(shiny::NS("qc"), omicGuiConfig("metabolomics"), "METABOLOMICS"))$html
  expect_match(html, "Duplicate Feature Resolution", fixed = TRUE)
})

test_that("KIT-341 the new steps complete through the worker's entry point (lipid, metab sample removal; trx duplicates and sample removal)", {
  skip_if_not(workflowOwnerCapable())
  testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
    finishWorkflowExecutionJob = function(owner, status) { owner$job <- NULL; list(status = status) }, .package = "MultiScholaR")
  heads <- function(owner, binding) withWorkflowStateScope(owner, function() readWorkflowOmicsState(binding, owner))
  fixtures <- omicsWorkerFixtures(withr::local_tempdir())
  for (omic in names(fixtures)) {
    fixture <- fixtures[[omic]]$fixture
    binding <- fixtures[[omic]]$binding
    withr::defer(closeDIAStateAdapter(fixture$owner))
    controller <- omicsWorkerController(fixture)
    design <- heads(fixture$owner, binding)@design_matrix
    sample <- design$Run[design$group == names(which.max(table(design$group)))][[1L]]
    step <- omicsSampleRemovalStep(binding, sample)
    done <- suppressWarnings(suppressMessages(omicsWorkerAction(fixture, controller, step$operation, step$parameters,
      list(state_name = step$state_name, config = fixture$workflow$config_list, description = step$description))))
    expect_identical(done$acceptance, "complete", info = omic)
    expect_false(sample %in% heads(fixture$owner, binding)@design_matrix$Run, info = omic)
    expect_true(validateWorkflowAnalysisRecord(buildWorkflowAnalysisRecord(fixture$owner))$valid, info = omic)
  }
  dir <- withr::local_tempdir()
  file.copy(list.files(module_ci_trx_corpus(), full.names = TRUE), dir)
  counts <- utils::read.delim(file.path(dir, "counts.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
  counts$GeneID[[3L]] <- counts$GeneID[[2L]]
  utils::write.table(counts, file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  fixture <- trxDeclarationsOwner(withr::local_tempdir(), dir)
  withr::defer(closeDIAStateAdapter(fixture$owner))
  binding <- transcriptomicsDeclarationBinding
  controller <- omicsWorkerController(fixture)
  rows <- function() nrow(heads(fixture$owner, binding)@count_data[[1L]])
  before <- rows()
  done <- suppressWarnings(suppressMessages(omicsWorkerAction(fixture, controller, "trx_duplicate_resolution", list(),
    list(state_name = "trx_duplicates_resolved", config = list(), description = "kit341 duplicates"))))
  expect_identical(done$acceptance, "complete")
  expect_identical(rows(), before - 1L)
  step <- omicsSampleRemovalStep(binding, "RPMI_01_r1")
  done <- suppressWarnings(suppressMessages(omicsWorkerAction(fixture, controller, step$operation, step$parameters,
    list(state_name = step$state_name, config = list(), description = step$description))))
  expect_identical(done$acceptance, "complete")
  expect_false("RPMI_01_r1" %in% names(heads(fixture$owner, binding)@count_data[[1L]]))
  expect_identical(unlist(fixture$owner$getHistory()), c("initial", "trx_raw_data_s4", "trx_duplicates_resolved", "trx_samples_removed"))
})
