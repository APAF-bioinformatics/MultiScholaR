# KIT-314 Part B (panel slice; VAL-559, VAL-560 B and C): the two batch options in the RUV design tables of proteomics
# (classic and limpa) and transcriptomics, their gate (test features only), availability from `omicBatchDeclaration`, the
# unchanged pre-selection and the kept choice. Lipidomics and metabolomics: test-kit314-batch-omics.R (VAL-561). Predictions: docs/qa/workflow-execution/kit/kit-314/predictions-part-b.md.

kit314Batch <- c("batch_in_model", "groups_all_features_batch")

kit314Tables <- function() {
  list(classic = omicGuiRuvTableClassic(), limpa = omicGuiRuvTableDiaLimpa(), trx = omicGuiRuvTableTrx())
}

kit314Declaration <- function(kind = c("estimable", "aliased", "too_few_df", "narrow")) {
  kind <- match.arg(kind)
  design <- switch(kind,
    estimable = data.frame(group = rep(c("A", "B"), each = 6), batch = rep(c("b1", "b2", "b3"), 4)),
    aliased = data.frame(group = rep(c("A", "B", "C"), each = 2), batch = rep(c("b1", "b2"), c(4, 2))),
    too_few_df = data.frame(group = c("A", "A", "B", "B"), batch = c("b1", "b2", "b1", "b3")),
    narrow = data.frame(group = c("A", "A", "B", "B"), batch = c("b1", "b2", "b1", "b2")))
  omicBatchDeclaration(design, "group")
}

kit314Ids <- function(table) vapply(table$options, `[[`, character(1), "id")

kit314Option <- function(table, id) Find(\(option) identical(option$id, id), table$options)

test_that("T3 the gate is the explicit test-features option, not the omic's default", {
  withr::local_options(MultiScholaR.ruv_design_panel = NULL)
  expect_false(omicGuiRuvBatchOptionsEnabled())
  withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
  expect_true(omicGuiRuvBatchOptionsEnabled())
  withr::local_options(MultiScholaR.ruv_design_panel = FALSE)
  expect_false(omicGuiRuvBatchOptionsEnabled())
})

test_that("T3/T7 shipped (option unset) and FALSE: the options are absent in every table; TRUE: present once a batch is declared", {
  declaration <- kit314Declaration("estimable")
  for (name in names(kit314Tables())) {
    table <- kit314Tables()[[name]]
    for (setting in list(NULL, FALSE)) {
      withr::local_options(MultiScholaR.ruv_design_panel = setting)
      marked <- omicNormRuvMarkTable(table, technical = FALSE, batch = declaration)
      expect_false(any(kit314Batch %in% kit314Ids(marked)), label = paste(name, "gate", format(setting)))
    }
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    expect_true(all(kit314Batch %in% kit314Ids(omicNormRuvMarkTable(table, technical = FALSE, batch = declaration))), label = name)
    # No declared batch: no options, even with test features on.
    expect_false(any(kit314Batch %in% kit314Ids(omicNormRuvMarkTable(table, technical = FALSE, batch = NULL))), label = name)
    expect_false(any(kit314Batch %in% kit314Ids(omicNormRuvMarkTable(table, technical = FALSE,
      batch = omicBatchDeclaration(data.frame(group = c("A", "B"), batch = c("b1", "b1")), "group")))), label = name)
  }
})

test_that("T3 the tables validate with the new rows, and lipidomics/metabolomics carry them too (VAL-561)", {
  schema <- omicGuiConfigSchema()
  for (name in names(kit314Tables())) {
    table <- kit314Tables()[[name]]
    expect_true(all(kit314Batch %in% kit314Ids(table)), label = name)
    expect_no_error(validateOmicGuiRuvTable(table, name, schema))
    for (id in kit314Batch) {
      option <- kit314Option(table, id)
      expect_identical(option$status, "pending")
      expect_false(identical(option$tier, "recommended"))
      expect_match(option$note, "Not yet checked on our simulations", fixed = TRUE)
    }
  }
  for (features in c("lipids", "metabolites")) {
    table <- omicGuiRuvTableFeature(features)
    expect_true(all(kit314Batch %in% kit314Ids(table)), label = features)
    expect_identical(table$selected, "groups_all_features")
  }
  expect_no_error(omicGuiConfig("proteomics"))
  expect_no_error(omicGuiConfig("transcriptomics"))
})

test_that("T3 an estimable batch opens both options; an aliased one closes both with the message and the pairs", {
  withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
  table <- omicGuiRuvTableClassic()
  open <- omicNormRuvMarkTable(table, technical = FALSE, batch = kit314Declaration("estimable"))
  for (id in kit314Batch) expect_null(kit314Option(open, id)$unavailable_now)
  closed <- omicNormRuvMarkTable(table, technical = FALSE, batch = kit314Declaration("aliased"))
  for (id in kit314Batch) {
    reason <- kit314Option(closed, id)$unavailable_now
    expect_match(reason, "cannot be separated", fixed = TRUE)
    expect_match(reason, "A and C, B and C", fixed = TRUE)
  }
  tag <- as.character(omicNormRuvOptionTag(kit314Option(closed, "batch_in_model"), table$tiers %||% omicGuiConfig("proteomics")$norm$ruv_design$tiers))
  expect_match(tag, "A and C, B and C", fixed = TRUE)
  few <- omicNormRuvMarkTable(table, technical = FALSE, batch = kit314Declaration("too_few_df"))
  for (id in kit314Batch) expect_match(kit314Option(few, id)$unavailable_now, "too few samples", fixed = TRUE)
})

test_that("T3 the combined option has its own availability: batch alone fits with one residual degree, the combined does not", {
  withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
  marked <- omicNormRuvMarkTable(omicGuiRuvTableClassic(), technical = FALSE, batch = kit314Declaration("narrow"))
  expect_null(kit314Option(marked, "batch_in_model")$unavailable_now)
  expect_match(kit314Option(marked, "groups_all_features_batch")$unavailable_now, "one removed factor", fixed = TRUE)
})

test_that("T4 guard: without a batch argument the pre-selection and the recommended tier are the 0.9.1 ones", {
  expect_identical(omicNormRuvMarkTable(omicGuiRuvTableClassic(), technical = FALSE)$selected, "groups_all_features")
  expect_identical(omicNormRuvMarkTable(omicGuiRuvTableClassic(), technical = TRUE)$selected, "technical_replicates")
  expect_identical(omicNormRuvMarkTable(omicGuiRuvTableDiaLimpa(), technical = FALSE)$selected, "groups_all_features")
  expect_identical(omicNormRuvMarkTable(omicGuiRuvTableDiaLimpa(), technical = TRUE)$selected, "technical_replicates")
  expect_identical(omicNormRuvMarkTable(omicGuiRuvTableTrx(), technical = FALSE)$selected, "groups_all_features")
  for (table in kit314Tables()) {
    expect_identical(table$recommended, "groups_all_features")
    expect_identical(kit314Option(table, "groups_all_features")$tier, "recommended")
    expect_identical(sum(vapply(table$options, `[[`, character(1), "tier") == "recommended"), 1L)
  }
})

test_that("T4 a declared batch, open or closed, changes neither the selection, the recommendation nor the tiers", {
  withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
  for (kind in c("estimable", "aliased")) for (table in kit314Tables()) {
    plain <- omicNormRuvMarkTable(table, technical = FALSE)
    declared <- omicNormRuvMarkTable(table, technical = FALSE, batch = kit314Declaration(kind))
    expect_identical(declared$selected, plain$selected)
    expect_identical(declared$recommended, plain$recommended)
    tiers <- \(marked) vapply(marked$options, `[[`, character(1), "tier") |> stats::setNames(kit314Ids(marked))
    expect_identical(tiers(declared)[kit314Ids(plain)], tiers(plain))
  }
})

test_that("T5 a change only in the batch options keeps a still-available choice; a closed or no choice falls to the default", {
  withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
  table <- omicGuiRuvTableClassic()
  none <- omicNormRuvMarkTable(table, technical = FALSE)
  open <- omicNormRuvMarkTable(table, technical = FALSE, batch = kit314Declaration("estimable"))
  closed <- omicNormRuvMarkTable(table, technical = FALSE, batch = kit314Declaration("aliased"))
  key <- \(marked) omicNormRuvAvailabilityKey("classic", marked)
  expect_false(identical(key(none), key(open)))
  expect_identical(key(none)[c("name", "closed", "selected")], key(open)[c("name", "closed", "selected")])
  expect_identical(omicNormRuvChoiceKept(open, "supplied_controls"), "supplied_controls")
  expect_identical(omicNormRuvChoiceKept(open, "batch_in_model"), "batch_in_model")
  expect_identical(omicNormRuvChoiceKept(closed, "batch_in_model"), "groups_all_features")
  expect_identical(omicNormRuvChoiceKept(none, "batch_in_model"), "groups_all_features")
  expect_identical(omicNormRuvChoiceKept(open, NULL), "groups_all_features")
  # A technical-replicate change moves the non-batch part of the key: the default is re-applied as before.
  technical <- omicNormRuvMarkTable(table, technical = TRUE, batch = kit314Declaration("estimable"))
  expect_false(identical(key(open)[c("name", "closed", "selected")], key(technical)[c("name", "closed", "selected")]))
})

test_that("T8 with a supplied control list both options are unavailable with the reason", {
  withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
  for (table in kit314Tables()) {
    marked <- omicNormRuvMarkTable(table, technical = FALSE, batch = kit314Declaration("estimable"), controls = TRUE)
    for (id in kit314Batch) expect_match(kit314Option(marked, id)$unavailable_now, "supplied-controls option", fixed = TRUE)
  }
})

test_that("T3 the run's choice carries the batch column for the two options, and nothing new for any other", {
  table <- omicGuiRuvTableClassic()
  alone <- omicNormRuvDesignChoice(list(ruv_design = "batch_in_model"), table, "proteomics")
  expect_identical(alone$ruv_design, "batch_in_model")
  expect_identical(alone$ruv_batch_column, "batch")
  expect_null(alone$ruv_k_rule)
  combined <- omicNormRuvDesignChoice(list(ruv_design = "groups_all_features_batch", ruv_k_rule = "num_sv_be", ruv_k_seed = 7), table, "proteomics")
  expect_identical(combined$ruv_batch_column, "batch")
  expect_identical(combined$ruv_k_rule, "num_sv_be")
  default <- omicNormRuvDesignChoice(list(ruv_design = "groups_all_features", ruv_k_rule = "num_sv_be", ruv_k_seed = 7), table, "proteomics")
  expect_false("ruv_batch_column" %in% names(default))
})
