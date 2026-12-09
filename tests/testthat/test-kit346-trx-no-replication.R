# KIT-346 (VAL-837): transcriptomics never refuses a group of one sample. Every group one sample: the fold changes are
# reported and nothing is tested (KIT-331), and the RUV step is the declared design `none`. Synthetic data only.

kit346Quiet <- function(expr) suppressWarnings(suppressMessages(expr))

kit346Design <- function(per_group) {
    groups <- rep(names(per_group), per_group)
    data.frame(Run = sprintf("S%02d", seq_along(groups)), group = groups, stringsAsFactors = FALSE)
}

kit346Check <- function(design) {
    trxDesignCheck(list(design_matrix = design, group_levels = unique(design$group)), list(sample_columns = design$Run))
}

test_that("the design check accepts one sample in every group, in one group, and still refuses what it refused", {
  expect_true(kit346Check(kit346Design(c(A = 1L, B = 1L)))$valid)
  expect_true(kit346Check(kit346Design(c(A = 1L, B = 3L)))$valid)
  expect_true(kit346Check(kit346Design(c(A = 1L, B = 1L, C = 1L)))$valid)
  one <- kit346Design(c(A = 2L, B = 2L))
  expect_false(trxDesignCheck(list(design_matrix = one, group_levels = c("A", "B", "Unused")),
    list(sample_columns = one$Run))$valid)
})

test_that("only a design with every group one sample counts as having no replication", {
  expect_true(trxDesignHasNoReplication(kit346Design(c(A = 1L, B = 1L))))
  expect_true(trxDesignHasNoReplication(kit346Design(c(A = 1L, B = 1L, C = 1L))))
  expect_false(trxDesignHasNoReplication(kit346Design(c(A = 1L, B = 3L))))
  expect_false(trxDesignHasNoReplication(kit346Design(c(A = 2L, B = 2L))))
  expect_false(trxDesignHasNoReplication(NULL))
})

test_that("the settings of such a design are the declared none, with the gate on or off, and replace any choice", {
  chosen <- list(ruv_mode = "automatic", ruv_design = "groups_all_features", ruv_k = NA_integer_, ruv_k_rule = "num_sv_be",
    ruv_control_ids = NULL, ruv_k_seed = 1L, ruv_batch_column = "batch", k_penalty_weight = 0.05)
  settings <- trxNoReplicationSettings(chosen)
  expect_identical(settings$ruv_design, "none")
  expect_false(any(c("ruv_k", "ruv_k_rule", "ruv_k_seed", "ruv_batch_column") %in% names(settings)))
  for (gate in list(NULL, FALSE)) {
    withr::local_options(MultiScholaR.ruv_design_panel = gate)
    request <- trxNormRuvRequest(settings)
    expect_null(request$grid)
    expect_identical(request$design$ruv_design, "none")
  }
  # the legacy search stays the legacy search with the gate off for a replicated design
  withr::local_options(MultiScholaR.ruv_design_panel = FALSE)
  expect_null(trxNormRuvRequest(list(ruv_design = "groups_all_features"))$design)
})

test_that("the declared none runs on a design of one sample per group: no factor, no refusal", {
  set.seed(3461L)
  design <- kit346Design(c(A = 1L, B = 1L))
  counts <- matrix(stats::rpois(60L * 2L, 80), 60L, 2L, dimnames = list(sprintf("g%02d", 1:60), design$Run))
  choice <- trxChooseRuvDesign(list(counts = counts, design = design), trxNoReplicationSettings(list()))
  expect_identical(choice$chosen$k, 0L)
  expect_false(choice$ruv_design$applied)
})

test_that("the differential model of one sample per group reports fold changes and no statistic", {
  skip_if_not_installed("edgeR")
  set.seed(3462L)
  counts <- matrix(stats::rpois(100L * 2L, 120), 100L, 2L, dimnames = list(sprintf("g%03d", 1:100), c("S01", "S02")))
  pdata <- data.frame(Run = colnames(counts), group = factor(c("A", "B")), row.names = colnames(counts))
  fit <- kit346Quiet(trxDaFit(counts, pdata, "~ 0 + group"))
  expect_true(isTRUE(fit$no_test))
  table <- trxDaApply(fit, "BvsA = groupB - groupA")$results[[1L]]$top_table
  expect_false(anyNA(table$logFC))
  expect_true(all(is.na(table$PValue)) && all(is.na(table$FDR)))
})

# F1: every group one unit sequenced twice (`spanned_by_design`) is summed to one sample per group, so it is a design with
# no replication: RUV none and a differential model with no test.
test_that("a design of one biological unit per group, sequenced twice, is summed and has no replication", {
  skip_if_not_installed("edgeR")
  set.seed(3463L)
  design <- data.frame(Run = c("A_1", "A_2", "B_1", "B_2"), group = c("A", "A", "B", "B"),
    tech_rep_group = c("A_u", "A_u", "B_u", "B_u"), stringsAsFactors = FALSE)
  counts <- matrix(stats::rpois(80L * 4L, 100), 80L, 4L, dimnames = list(sprintf("G%02d", 1:80), design$Run))
  table <- cbind(data.frame(GeneID = rownames(counts), GeneName = rownames(counts), stringsAsFactors = FALSE), as.data.frame(counts))
  object <- trxDesignObject(list(data_cln = list(counts = table), design_matrix = design, group_levels = c("A", "B")),
    list(lipid_id_col = "GeneID", annotation_col = "GeneName"))
  x <- trxAssayInputs(object)
  expect_identical(colnames(x$counts), c("A_u", "B_u"))
  expect_equal(unname(x$counts[, "A_u"]), unname(counts[, "A_1"] + counts[, "A_2"]))
  expect_true(trxDesignHasNoReplication(x$design))
  pdata <- data.frame(Run = x$design$Run, group = factor(x$design$group), row.names = x$design$Run)
  fit <- kit346Quiet(trxDaFit(x$counts, pdata, "~ 0 + group"))
  expect_true(isTRUE(fit$no_test))
  table <- trxDaApply(fit, "BvsA = groupB - groupA")$results[[1L]]$top_table
  expect_true(all(is.na(table$F)) && all(is.na(table$PValue)) && all(is.na(table$FDR)))
})

# F2: the run handler forces the declared none for a design with one sample per group, and leaves any other design alone.
test_that("runTrxNormalisation replaces the RUV choice by none for one sample per group, and only then", {
  run_with <- function(design) {
    seen <- new.env()
    seen$log <- character()
    run <- list(managed = NULL, in_process = function(binding, manager, settings, ...) seen$settings <- settings)
    testthat::local_mocked_bindings(omicNormApplyRunStart = function(...) TRUE, getWorkflowStateReference = function(...) "ref",
      readWorkflowOmicsMetadata = function(...) list(design_matrix = design), workflowOmicsManagedActions = function(...) NULL)
    chosen <- list(ruv_mode = "automatic", ruv_design = "groups_all_features", ruv_k = NA_integer_, ruv_k_rule = "num_sv_be",
      ruv_k_seed = 1L)
    runTrxNormalisation(run, list(omic_type = "transcriptomics"), "manager", chosen, new.env(), list(), list(),
      function(text) seen$log <- c(seen$log, text), function(...) NULL, function(...) NULL)
    seen
  }
  singleton <- run_with(kit346Design(c(A = 1L, B = 1L)))
  expect_identical(singleton$settings$ruv_design, "none")
  expect_false("ruv_k_rule" %in% names(singleton$settings))
  expect_true(any(grepl("Every group has one sample", singleton$log, fixed = TRUE)))
  expect_false(any(grepl("and RUVs", singleton$log, fixed = TRUE)))
  replicated <- run_with(kit346Design(c(A = 2L, B = 1L)))
  expect_identical(replicated$settings$ruv_design, "groups_all_features")
  expect_true(any(grepl("and RUVs", replicated$log, fixed = TRUE)))
})

# F4: the recorded reason of the forced none says why; the user's own none on a replicated design keeps its reason.
test_that("the recorded reason of none says that no group had replicates", {
  design <- kit346Design(c(A = 1L, B = 1L))
  counts <- matrix(1L, 5L, 2L, dimnames = list(sprintf("g%d", 1:5), design$Run))
  choice <- trxChooseRuvDesign(list(counts = counts, design = design), trxNoReplicationSettings(list()))
  expect_match(choice$ruv_design$reason, "every group has one sample", fixed = TRUE)
  replicated <- kit346Design(c(A = 2L, B = 2L))
  counts <- matrix(1L, 5L, 4L, dimnames = list(sprintf("g%d", 1:5), replicated$Run))
  choice <- trxChooseRuvDesign(list(counts = counts, design = replicated), trxNoReplicationSettings(list()))
  expect_identical(choice$ruv_design$reason, "the design none: no correction for unwanted variation")
})

# F5: the warning of a model with no residual degree of freedom and one sample per group asks for more samples.
test_that("W0 for one sample per group asks for more samples, not fewer model terms", {
  texts <- omicGuiRuvTexts("genes")
  entry <- list(status = "ok", samples = 2L, parameters = 2L, removed_k = 0L, residual_df = 0L, level = "none", no_test = TRUE,
    terms = data.frame(term = "group", role = "groups", parameters = 2L, stringsAsFactors = FALSE))
  lines <- daResidualDfLines(entry, texts, "genes", batch = FALSE)
  expect_true(any(grepl("more than one sample", lines, fixed = TRUE)))
  expect_false(any(grepl("fewer model terms", lines, fixed = TRUE)))
})

# Q2 (VAL-839): a mixed design is still tested, and the record, the DA tab's lines and the report say that the variability
# of the single-sample group is borrowed from the others.
test_that("a mixed design is tested and says that the single-sample group's variability is borrowed", {
  skip_if_not_installed("edgeR")
  set.seed(3464L)
  design <- kit346Design(c(A = 1L, B = 3L))
  counts <- matrix(stats::rnbinom(100L * 4L, mu = 100, size = 20), 100L, 4L, dimnames = list(sprintf("g%03d", 1:100), design$Run))
  pdata <- data.frame(Run = design$Run, group = factor(design$group), row.names = design$Run)
  fit <- kit346Quiet(trxDaFit(counts, pdata, "~ 0 + group"))
  expect_false(isTRUE(fit$no_test))
  table <- trxDaApply(fit, "BvsA = groupB - groupA")$results[[1L]]$top_table
  expect_false(all(is.na(table$PValue)))
  record <- omicsDaResidualDfRecord(fit, pdata, "~ 0 + group", "Run", "group")
  expect_identical(unlist(record$single_sample_groups), "A")
  lines <- daResidualDfLines(record, omicGuiRuvTexts("genes"), "genes", batch = FALSE)
  expect_true(any(grepl("borrowed from the groups with several samples", lines, fixed = TRUE)))
  expect_true(any(grepl("group(s) A", lines, fixed = TRUE)))
  # a replicated design carries no such field
  replicated <- kit346Design(c(A = 2L, B = 3L))
  counts <- matrix(stats::rnbinom(100L * 5L, mu = 100, size = 20), 100L, 5L, dimnames = list(sprintf("g%03d", 1:100), replicated$Run))
  pdata <- data.frame(Run = replicated$Run, group = factor(replicated$group), row.names = replicated$Run)
  fit <- kit346Quiet(trxDaFit(counts, pdata, "~ 0 + group"))
  expect_null(omicsDaResidualDfRecord(fit, pdata, "~ 0 + group", "Run", "group")$single_sample_groups)
})

# VAL-839 parity: the proteomics record (`daModelResidualDf`) names the single-sample groups of a tested mixed design,
# and only then; the sentence is the same one the other omics show.
test_that("the proteomics residual-df record names the single-sample groups of a tested mixed design", {
  design <- kit346Design(c(A = 1L, B = 3L))
  rownames(design) <- design$Run
  record <- daModelResidualDf(design, "~ 0 + group", "group")
  expect_identical(record$status, "ok")
  expect_false(isTRUE(record$no_test))
  expect_identical(unlist(record$single_sample_groups), "A")
  lines <- daResidualDfLines(record, omicGuiRuvTexts("proteins"), "proteins", batch = FALSE)
  expect_true(any(grepl("borrowed from the groups with several samples", lines, fixed = TRUE)))
  # replicated, all singletons (no test) and technical-replicate designs carry no such field
  replicated <- kit346Design(c(A = 2L, B = 3L))
  rownames(replicated) <- replicated$Run
  expect_null(daModelResidualDf(replicated, "~ 0 + group", "group")$single_sample_groups)
  singles <- kit346Design(c(A = 1L, B = 1L))
  rownames(singles) <- singles$Run
  expect_null(daModelResidualDf(singles, "~ 0 + group", "group")$single_sample_groups)
  technical <- kit346Design(c(A = 1L, B = 4L))
  technical$tech_rep_group <- c("A_u", paste0("B_", c(1, 1, 2, 2)))
  rownames(technical) <- technical$Run
  expect_null(daModelResidualDf(technical, "~ 0 + group", "group", technical_replicate_id = "tech_rep_group")$single_sample_groups)
})
