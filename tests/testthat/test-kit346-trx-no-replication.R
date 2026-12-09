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
