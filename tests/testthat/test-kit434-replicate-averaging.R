# KIT-434 (VAL-998, owner decision B1): declared technical replicates whose consensus correlation is at or below t = 0.05
# are averaged per biological unit and the unit means are tested; above t the block fit is exactly as before. Every test
# that touches the decision uses a mocked correlation estimate (a fixed -0.479 or 0.4, as the KIT-295 re-audit found), so
# it fails on the code before this ticket (the old code fits the block with the estimate whatever it is).

k434Fixture <- function(rows = 10L, seed = 434L) {
  set.seed(seed)
  samples <- paste0("S", 1:12)
  data <- matrix(stats::rnorm(rows * 12L), rows, 12L, dimnames = list(paste0("P", seq_len(rows)), samples))
  design <- data.frame(Run = samples, group = rep(c("A", "B"), each = 6L),
    tech_rep_group = c("A_1", "A_1", "A_2", "A_2", "A_3", "A_3", "B_4", "B_4", "B_5", "B_5", "B_6", "B_6"),
    stringsAsFactors = FALSE, row.names = samples)
  list(data = data, design = design, block = design$tech_rep_group)
}

k434Estimate <- function(value) function(...) list(consensus.correlation = value)

k434ProtFit <- function(fixture, estimate, lmFitFn = limma::lmFit, design_m = NULL, data = fixture$data) {
  fit_base <- getFromNamespace("fitProtDaBaseModel", "MultiScholaR")
  if (is.null(design_m)) {
    design_m <- stats::model.matrix(~ 0 + group, fixture$design)
    rownames(design_m) <- colnames(data)
  }
  suppressMessages(fit_base(data, design_m, fixture$design, colnames(data), duplicateCorrelationFn = k434Estimate(estimate),
    lmFitFn = lmFitFn, group_id = "group", technical_replicate_id = "tech_rep_group"))
}

test_that("KIT-434 helper: the decision is one number and one comparison, and a non-finite estimate keeps the abort class", {
  decide <- getFromNamespace("resolveReplicateCorrelationDecision", "MultiScholaR")
  expect_identical(getFromNamespace("REPLICATE_AVERAGING_THRESHOLD", "MultiScholaR"), 0.05)
  for (value in c(-0.48, -0.001, 0, 0.049, 0.05)) expect_true(decide(value)$average, info = format(value))
  for (value in c(0.0500001, 0.3, 0.8)) expect_false(decide(value)$average, info = format(value))
  expect_identical(decide(-0.48)$variant, "negative")
  expect_identical(decide(0)$variant, "low_positive")
  expect_identical(decide(0.05)$variant, "low_positive")
  expect_identical(decide(0.3)$variant, "block")
  expect_error(decide(NA_real_), class = "omics_da_block_correlation_failed")
  expect_error(decide(c(0.1, 0.2)), class = "omics_da_block_correlation_failed")
  # a record made before the rule replays under the earlier one: the estimate is always used
  withr::with_options(list(MultiScholaR.replicate_averaging_rule = "always_blocked"), expect_false(decide(-0.48)$average))
})

test_that("KIT-434 the averaging arithmetic: observed values, all-missing unit, unit design, unit ids", {
  average_data <- getFromNamespace("averageReplicateData", "MultiScholaR")
  average_design <- getFromNamespace("averageReplicateDesign", "MultiScholaR")
  unit_ids <- getFromNamespace("replicateUnitIds", "MultiScholaR")
  data <- matrix(c(1, 3, 5, 7, NA, 4, NA, NA, 9), 3L, 3L, byrow = TRUE, dimnames = list(c("a", "b", "c"), c("S1", "S2", "S3")))
  units <- stats::setNames(unit_ids(c("u", "u", "v")), colnames(data))
  out <- average_data(data, units)
  expect_identical(colnames(out), c("unit::u", "unit::v"))
  expect_equal(out["a", "unit::u"], 2)             # the mean of the two observed values
  expect_equal(out["b", "unit::u"], 7)             # one observed value of two: the observed one
  expect_equal(out["b", "unit::v"], 4)
  expect_true(is.na(out["c", "unit::u"]))          # no observed value in the unit: stays missing
  expect_false(any(colnames(out) %in% colnames(data))) # a unit id never equals a sample id (R434-11)
  design <- stats::model.matrix(~ 0 + g + w, data.frame(g = c("x", "x", "y"), w = c(1, 3, 5)))
  expect_equal(unname(average_design(design, units)), unname(rbind(c(1, 0, 2), c(0, 1, 5))), ignore_attr = TRUE)
  expect_identical(attr(average_design(design, units), "assign"), attr(design, "assign"))
  # the unit model's residual degrees of freedom are ruvUnitResidualDf's (M28)
  fixture <- k434Fixture()
  design_m <- stats::model.matrix(~ 0 + group, fixture$design)
  averaged <- getFromNamespace("averageReplicatesPerUnit", "MultiScholaR")(fixture$data, design_m, fixture$block)
  expect_identical(averaged$n_units, 6L)
  expect_identical(nrow(averaged$design) - qr(averaged$design)$rank,
    getFromNamespace("ruvUnitResidualDf", "MultiScholaR")(design_m, fixture$block))
})

test_that("KIT-434 proteomics site: an estimate at or below t gives lmFit on the unit means, above t the block call exactly as before", {
  fixture <- k434Fixture()
  calls <- list()
  capture <- function(object, design, block = NULL, correlation = NULL, ...) {
    calls[[length(calls) + 1L]] <<- list(columns = ncol(object), rows = nrow(design), block = block, correlation = correlation)
    list(design = design)
  }
  averaged <- k434ProtFit(fixture, -0.479, lmFitFn = capture)
  expect_length(calls, 1L)
  expect_identical(calls[[1L]]$columns, 6L)
  expect_identical(calls[[1L]]$rows, 6L)
  expect_null(calls[[1L]]$block)
  expect_null(calls[[1L]]$correlation)
  expect_false(averaged$uses_duplicate_correlation)
  expect_equal(averaged$consensus_correlation, -0.479)
  expect_identical(averaged$block_reason, "replicates_averaged_low_correlation")
  expect_true(averaged$replicate_averaging$replicates_averaged)
  expect_identical(averaged$replicate_averaging$n_units, 6L)
  expect_identical(averaged$replicate_averaging$n_measurements, 12L)
  expect_identical(averaged$replicate_averaging$variant, "negative")
  expect_identical(averaged$sample_ids, paste0("unit::", unique(fixture$block)))
  expect_identical(unname(averaged$replicate_averaging$unit_of_sample), paste0("unit::", fixture$block))
  # at t
  calls <- list(); k434ProtFit(fixture, 0.05, lmFitFn = capture)
  expect_identical(calls[[1L]]$columns, 6L)
  # above t: the old call, byte for byte
  calls <- list(); blocked <- k434ProtFit(fixture, 0.4, lmFitFn = capture)
  expect_identical(calls[[1L]]$columns, 12L)
  expect_identical(calls[[1L]]$block, fixture$block)
  expect_equal(calls[[1L]]$correlation, 0.4)
  expect_true(blocked$uses_duplicate_correlation)
  expect_identical(blocked$block_reason, "technical_replicates")
  expect_false(blocked$replicate_averaging$replicates_averaged)
  calls <- list(); k434ProtFit(fixture, 0.0500001, lmFitFn = capture)
  expect_identical(calls[[1L]]$columns, 12L)
  # a non-finite estimate keeps the abort
  expect_error(k434ProtFit(fixture, NA_real_), class = "omics_da_block_correlation_failed")
})

test_that("KIT-434 the averaged fit equals lmFit on the per-unit means and the unit-mean design (also with W and a missing value)", {
  fixture <- k434Fixture()
  data <- fixture$data
  data["P1", "S2"] <- NA      # a unit with one replicate missing
  data["P2", c("S3", "S4")] <- NA   # a unit with no observed value
  design <- fixture$design
  design$W1 <- c(-1, 1, 0.5, -0.5, 2, 0, -2, 1, 0.3, 0.1, -0.4, 0.2) # varies within units
  fixture$design <- design
  design_m <- stats::model.matrix(~ 0 + group + W1, design)
  rownames(design_m) <- colnames(data)
  result <- k434ProtFit(fixture, -0.2, design_m = design_m, data = data)
  # independent computation of Ybar and Xbar
  units <- paste0("unit::", fixture$block)
  ybar <- sapply(unique(units), function(u) rowMeans(data[, units == u, drop = FALSE], na.rm = TRUE))
  ybar[is.nan(ybar)] <- NA
  xbar <- t(sapply(unique(units), function(u) colMeans(design_m[units == u, , drop = FALSE])))
  reference <- limma::lmFit(ybar, xbar)
  expect_equal(result$fit$coefficients, reference$coefficients, ignore_attr = TRUE)
  expect_equal(result$fit$sigma, reference$sigma, ignore_attr = TRUE)
  expect_equal(result$fit$df.residual, reference$df.residual, ignore_attr = TRUE)
  expect_true(is.na(result$fit$coefficients["P2", 1L]) || is.finite(result$fit$coefficients["P2", 1L]))
  expect_identical(rownames(result$fit$design), result$sample_ids)
  # the unit-level design leaves the same residual df as the M28 unit model (no missing values)
  clean <- k434ProtFit(fixture, -0.2, design_m = design_m)
  expect_equal(unique(clean$fit$df.residual), getFromNamespace("ruvUnitResidualDf", "MultiScholaR")(design_m, fixture$block))
  # the saved-fit envelope accepts the unit-level fit (sample ids are the unit ids)
  expect_no_error(getFromNamespace("newSavedWorkflowDaFit", "MultiScholaR")(clean$fit, clean$feature_ids, clean$sample_ids, clean$design_columns))
})

test_that("KIT-434 an averaged model without residual degrees of freedom between the units is the no-test result", {
  fixture <- k434Fixture()
  keep <- fixture$block %in% c("A_1", "A_2", "B_4", "B_5")
  fixture$data <- fixture$data[, keep]; fixture$design <- fixture$design[keep, ]; fixture$block <- fixture$block[keep]
  # four units, a model with four parameters between them (group and one indicator per group's second unit): the sample
  # level has df (8 - 4), the unit level has none
  design_m <- cbind(stats::model.matrix(~ 0 + group, fixture$design), x1 = as.numeric(fixture$block == "A_2"), x2 = as.numeric(fixture$block == "B_5"))
  rownames(design_m) <- colnames(fixture$data)
  result <- k434ProtFit(fixture, -0.3, design_m = design_m, data = fixture$data)
  expect_true(isTRUE(result$fit$da_no_test))
  expect_true(result$replicate_averaging$replicates_averaged)
})

test_that("KIT-434 lipidomics and metabolomics: the fit half averages at or below t, per assay, and keeps the block above", {
  for (name in c("fitLipidDaAssayModel", "fitMetabDaAssayModel")) {
    fit_half <- getFromNamespace(name, "MultiScholaR")
    fixture <- k434Fixture()
    run <- function(estimate) {
      testthat::local_mocked_bindings(duplicateCorrelation = k434Estimate(estimate), .package = "limma")
      suppressMessages(fit_half(fixture$data, fixture$design, "~ 0 + group", "Run", group_id = "group", technical_replicate_id = "tech_rep_group"))
    }
    averaged <- run(-0.479)
    expect_identical(nrow(averaged$design), 6L, info = name)
    expect_null(averaged[["block"]], info = name)
    expect_false(averaged$uses_duplicate_correlation, info = name)
    expect_equal(averaged$consensus_correlation, -0.479, info = name)
    expect_identical(averaged$block_reason, "replicates_averaged_low_correlation", info = name)
    expect_true(averaged$replicate_averaging$replicates_averaged, info = name)
    expect_identical(averaged$replicate_averaging$n_units, 6L, info = name)
    expect_identical(averaged$replicate_averaging$n_measurements, 12L, info = name)
    expect_identical(rownames(averaged$design), paste0("unit::", unique(fixture$block)), info = name)
    blocked <- run(0.4)
    expect_identical(nrow(blocked$design), 12L, info = name)
    expect_identical(blocked[["block"]], fixture$block, info = name)
    expect_equal(blocked[["correlation"]], 0.4, info = name)
    expect_true(blocked$uses_duplicate_correlation, info = name)
    expect_identical(blocked$block_reason, "technical_replicates", info = name)
    expect_false(blocked$replicate_averaging$replicates_averaged, info = name)
  }
})

test_that("KIT-434 the exact refit of an averaged assay runs on the unit means, with no block; a blocked fit keeps the block", {
  fixture <- k434Fixture()
  design <- fixture$design
  design$W1 <- c(-1, 1, 0.5, -0.5, 2, 0, -2, 1, 0.3, 0.1, -0.4, 0.2)
  run <- function(estimate) {
    testthat::local_mocked_bindings(duplicateCorrelation = k434Estimate(estimate), .package = "limma")
    suppressMessages(fitLipidDaAssayModel(fixture$data, design, "~ 0 + group + W1", "Run", group_id = "group", technical_replicate_id = "tech_rep_group"))
  }
  contrasts <- limma::makeContrasts(contrasts = "groupB-groupA", levels = colnames(run(-0.4)$design))
  fit <- run(-0.4)
  exact <- getFromNamespace("omicsRuvExactContrastsFitFn", "MultiScholaR")(fit, fixture$data, design, "Run", "group", "tech_rep_group")
  got <- exact(fit, contrasts)
  units <- paste0("unit::", fixture$block)
  ybar <- sapply(unique(units), function(u) rowMeans(fixture$data[, units == u, drop = FALSE]))
  expected <- getFromNamespace("ruvExactContrastsFit", "MultiScholaR")(fit, contrasts, fit$design, function(d) limma::lmFit(ybar, d))
  expect_equal(got$stdev.unscaled, expected$stdev.unscaled)
  expect_equal(got$coefficients, expected$coefficients)
  blocked_fit <- run(0.4)
  blocked_exact <- getFromNamespace("omicsRuvExactContrastsFitFn", "MultiScholaR")(blocked_fit, fixture$data, design, "Run", "group", "tech_rep_group")(blocked_fit, contrasts)
  expect_identical(nrow(blocked_fit$design), 12L)
  expect_identical(rownames(blocked_exact$coefficients), rownames(fixture$data))
})

test_that("KIT-434 the model record: decision fields per assay, a rule token, and the replay reads the rule", {
  record <- getFromNamespace("omicsDaBlockRecord", "MultiScholaR")(list(
    list(block_reason = list(pos = "replicates_averaged_low_correlation", neg = "technical_replicates"),
      uses_duplicate_correlation = list(pos = FALSE, neg = TRUE),
      replicate_averaging = list(pos = list(replicates_averaged = TRUE, variant = "negative", consensus_correlation = -0.2, threshold = 0.05,
        rule = "unit_average_le_0.05", n_units = 6L, n_measurements = 12L)))))
  expect_identical(record$replicate_averaging$pos$replicates_averaged, TRUE)
  expect_identical(record$replicate_averaging_rule, "unit_average_le_0.05")
  expect_match(record$block_reason, "replicates_averaged_low_correlation")
  options_of <- getFromNamespace("workflowDaReplayRuleOptions", "MultiScholaR")
  expect_identical(options_of(list(replicate_averaging_rule = "unit_average_le_0.05"))$MultiScholaR.replicate_averaging_rule, "unit_average_le_0.05")
  expect_identical(options_of(list())$MultiScholaR.replicate_averaging_rule, "always_blocked") # a record without the marker replays the blocked fit (guard)
  # the rule is named in the identity of a fit: a store holds two distinct fits for the two rules (F434-08)
  token <- getFromNamespace("workflowReplicateAveragingToken", "MultiScholaR")
  current <- token()
  earlier <- withr::with_options(list(MultiScholaR.replicate_averaging_rule = "always_blocked"), token())
  expect_false(identical(current, earlier))
})

test_that("KIT-434 the residual degrees of freedom of an averaged fit are those of the unit model, counted on the units", {
  fixture <- k434Fixture()
  blocked <- getFromNamespace("daModelResidualDf", "MultiScholaR")(fixture$design, "~ 0 + group", "group", NULL,
    technical_replicate_id = "tech_rep_group")
  averaged <- getFromNamespace("daModelResidualDf", "MultiScholaR")(fixture$design, "~ 0 + group", "group", NULL,
    technical_replicate_id = "tech_rep_group", replicates_averaged = TRUE)
  expect_identical(blocked$samples, 12L)
  expect_identical(blocked$units, 6L)
  expect_identical(averaged$samples, 6L)
  expect_identical(averaged$residual_df, 4L)
  expect_null(averaged$residual_df_units)
  # the record of an averaged omics fit reads the unit-level matrix
  testthat::local_mocked_bindings(duplicateCorrelation = k434Estimate(-0.4), .package = "limma")
  fit <- suppressMessages(fitLipidDaAssayModel(fixture$data, fixture$design, "~ 0 + group", "Run", group_id = "group", technical_replicate_id = "tech_rep_group"))
  record <- getFromNamespace("omicsDaResidualDfRecord", "MultiScholaR")(fit, fixture$design, "~ 0 + group", "Run", "group", "tech_rep_group")
  expect_identical(record$samples, 6L)
  expect_identical(record$residual_df, 4L)
  expect_null(record$residual_df_units)
})

test_that("KIT-434 the notice (DRAFT wording): number, direction, the cause and the N to U figures, once per run, per assay for omics", {
  notice <- getFromNamespace("daReplicateAveragingNotice", "MultiScholaR")
  negative <- list(replicate_averaging = list(replicates_averaged = TRUE, variant = "negative", consensus_correlation = -0.479, n_units = 50L, n_measurements = 150L))
  text <- notice(negative)
  expect_length(text, 1L)
  expect_match(text, "less alike than measurements of different samples \\(estimated correlation -0.48\\)")
  expect_match(text, "different runs and the run is not in the design")
  expect_match(text, "averaged the 150 measurements into 50 samples and tested those 50 samples")
  low <- notice(list(replicate_averaging = list(replicates_averaged = TRUE, variant = "low_positive", consensus_correlation = 0.03, n_units = 6L, n_measurements = 12L)))
  expect_match(low, "only slightly more alike")
  expect_false(grepl("less alike", low))
  none <- notice(list(replicate_averaging = list(replicates_averaged = TRUE, variant = "low_positive", consensus_correlation = NA_real_, n_units = 6L, n_measurements = 12L)))
  expect_match(none, "could not be estimated")
  expect_null(notice(list(replicate_averaging = list(replicates_averaged = FALSE, variant = "block", consensus_correlation = 0.4, n_units = 6L, n_measurements = 12L))))
  expect_null(notice(list()))
  per_assay <- notice(list(replicate_averaging = list(
    pos = list(replicates_averaged = TRUE, variant = "negative", consensus_correlation = -0.2, n_units = 6L, n_measurements = 12L),
    neg = list(replicates_averaged = FALSE, variant = "block", consensus_correlation = 0.4, n_units = 6L, n_measurements = 12L))))
  expect_length(per_assay, 1L)
  expect_match(per_assay, "^pos: ")
  expect_false(grepl("neg: ", per_assay))
  # in a session: one notification for the run
  shown <- 0L
  testthat::local_mocked_bindings(showNotification = function(...) { shown <<- shown + 1L; invisible("id") }, .package = "shiny")
  testthat::local_mocked_bindings(getDefaultReactiveDomain = function() structure(list(), class = "fake"), .package = "shiny")
  getFromNamespace("notifyDaReplicateAveraging", "MultiScholaR")(negative)
  expect_identical(shown, 1L)
})

test_that("KIT-434 the reports say averaged, and a joined reason never reads as block used (six templates)", {
  templates <- c("proteomics/TMT_report.rmd", "proteomics/DIANN_report.rmd", "proteomics/LFQ_report.rmd",
    "proteomics/DIANN_limpa_report.rmd", "lipidomics/lipidomics_report.rmd", "metabolomics/metabolomics_report.rmd")
  for (template in templates) {
    path <- system.file("reports", template, package = "MultiScholaR")
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    start <- grep("^ReportBlockClause <- function", lines)
    end <- start + which(grepl("^\\}", lines[-seq_len(start)]))[[1L]]
    env <- new.env(parent = globalenv())
    env$ReportKnown <- function(x) !is.null(x) && length(x) == 1L && !is.na(x) && nzchar(as.character(x))
    eval(parse(text = lines[start:end]), env)
    clause <- function(reason) env$ReportBlockClause(list(report_facts = list(block_reason = reason)), per_assay = FALSE)
    expect_match(clause("technical_replicates"), "modelled as a block", info = template)
    expect_match(clause("replicates_averaged_low_correlation"), "averaged per biological unit.*at or below 0.05", info = template)
    expect_false(grepl("modelled as a block", clause("replicates_averaged_low_correlation")), info = template)
    mixed <- clause("technical_replicates; replicates_averaged_low_correlation")
    expect_match(mixed, "averaged per biological unit", info = template)
    expect_match(mixed, "in some assays", info = template)
    expect_identical(clause("no_duplicates"), "", info = template)
  }
})

test_that("KIT-434 limpa: the unit EList (mean, standard error of the mean, summed counts, imputed only if all replicates are)", {
  skip_if_not_installed("limma")
  elist_of <- getFromNamespace("averageReplicateElist", "MultiScholaR")
  E <- matrix(c(1, 3, 5, 2, 4, 6), 2L, 3L, byrow = TRUE, dimnames = list(c("a", "b"), c("S1", "S2", "S3")))
  se <- matrix(c(3, 4, 1, 3, 4, 1), 2L, 3L, dimnames = dimnames(E))
  nobs <- matrix(c(0L, 2L, 3L, 0L, 0L, 3L), 2L, 3L, dimnames = dimnames(E))
  elist <- methods::new("EList", list(E = E, genes = data.frame(g = 1:2, row.names = c("a", "b")), other = list(standard.error = se, n.observations = nobs)))
  out <- elist_of(elist, stats::setNames(c("unit::u", "unit::u", "unit::v"), colnames(E)))
  expect_equal(unname(out$E["a", ]), c(2, 5))
  expect_equal(unname(out$other$standard.error["a", ]), c(sqrt(9 + 1) / 2, 4)) # column-major matrices: a is 3, 1, 4
  expect_equal(unname(out$other$n.observations["a", ]), c(3, 0)) # a: 0, 3, 0
  expect_equal(unname(out$other$n.observations["a", "unit::v"]), 0) # the one replicate was imputed: the unit is imputed
  expect_equal(unname(out$other$n.observations["b", "unit::u"]), 2)
  expect_identical(colnames(out$E), c("unit::u", "unit::v"))
})

test_that("KIT-434 limpa route: dpcDE is refitted on the unit EList with no block when the consensus correlation is at or below t", {
  skip_if_not_installed("limpa")
  skip_if_not_installed("limma")
  ids <- sprintf("P%02d", 1:30)
  samples <- paste0("S", 1:8)
  set.seed(53)
  E <- matrix(rnorm(240, 20, 1), 30, 8, dimnames = list(ids, samples))
  nobs <- matrix(2L, 30, 8, dimnames = dimnames(E)); nobs[sample(240, 20)] <- 0L
  elist <- methods::new("EList", list(E = E, genes = data.frame(NPrec = rep(2L, 30L), PropObs = rep(1, 30L), row.names = ids),
    other = list(standard.error = matrix(0.2, 30, 8, dimnames = dimnames(E)), n.observations = nobs)))
  design <- data.frame(Run = samples, group = rep(c("control", "treated"), each = 4L), replicates = rep(c(1L, 1L, 2L, 2L), 2L),
    stringsAsFactors = FALSE)
  table <- data.frame(Protein.Ids = ids, as.data.frame(E, check.names = FALSE), check.names = FALSE, stringsAsFactors = FALSE)
  rownames(table) <- NULL
  object <- ProteinQuantitativeData(protein_quant_table = table, protein_id_column = "Protein.Ids",
    protein_id_table = data.frame(Protein.Ids = ids, stringsAsFactors = FALSE), design_matrix = design,
    sample_id = "Run", group_id = "group", technical_replicate_id = "replicates",
    args = list(limpa_dpc_quant_results = list(quantified_elist = elist, standard_errors = elist$other$standard.error)))
  run <- function(estimate) {
    captured <- new.env(parent = emptyenv()); captured$calls <- list()
    fake <- function(y, design, plot = TRUE, ...) {
      block <- list(...)$block
      captured$calls[[length(captured$calls) + 1L]] <- list(columns = ncol(y$E), block = block, design_rows = nrow(design))
      fit <- limma::lmFit(y$E, design)
      if (!is.null(block)) fit$correlation <- estimate
      fit
    }
    testthat::local_mocked_bindings(dpcDE = fake, .package = "limpa")
    result <- suppressMessages(differentialAbundanceAnalysis(object,
      contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
      formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = FALSE, eBayes_robust = FALSE,
      args_row_id = "Protein.Ids", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))
    list(result = result, calls = captured$calls)
  }
  averaged <- run(-0.3)
  expect_length(averaged$calls, 2L)
  expect_identical(averaged$calls[[1L]]$columns, 8L)
  expect_false(is.null(averaged$calls[[1L]]$block))
  expect_identical(averaged$calls[[2L]]$columns, 4L)
  expect_null(averaged$calls[[2L]]$block)
  model <- averaged$result$da_model
  expect_identical(model$block_reason, "replicates_averaged_low_correlation")
  expect_false(model$uses_duplicate_correlation)
  expect_true(model$replicate_averaging$replicates_averaged)
  expect_identical(model$replicate_averaging$n_units, 4L)
  expect_identical(model$da_residual_df$samples, 4L)
  kept <- run(0.4)
  expect_length(kept$calls, 1L)
  expect_identical(kept$result$da_model$block_reason, "technical_replicates")
  expect_false(kept$result$da_model$replicate_averaging$replicates_averaged)
  # limpa substitutes 0 for an estimate it could not make: recorded as not estimable (NA), decided as 0 (averaged)
  silent_zero <- run(0)
  expect_true(silent_zero$result$da_model$replicate_averaging$replicates_averaged)
  expect_true(is.na(silent_zero$result$da_model$replicate_averaging$consensus_correlation))
})
