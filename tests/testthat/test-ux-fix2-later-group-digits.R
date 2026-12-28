# Group names that start with a digit are renamed `grp_<name>` for the fit. Whole names only: `1h` is not part of `11h`.

.uxgd_mapping <- function(groups) stats::setNames(groups, ifelse(grepl("^[0-9]", groups), paste0("grp_", groups), groups))

test_that("each whole name is replaced once", {
  mapping <- .uxgd_mapping(c("1", "2", "10", "1h", "11h", "1.5", "WT1"))
  expect_identical(daSafeGroupContrasts(c("group10-group1", "group11h-group1h", "groupWT1-group1", "group1.5-group1",
    "a_1_vs_2=group1-group2", "1h-11h", "(group1+group2)/2-group10"), mapping), c("groupgrp_10-groupgrp_1",
    "groupgrp_11h-groupgrp_1h", "groupWT1-groupgrp_1", "groupgrp_1.5-groupgrp_1", "a_grp_1_vs_grp_2=groupgrp_1-groupgrp_2",
    "grp_1h-grp_11h", "(groupgrp_1+groupgrp_2)/2-groupgrp_10"))
  # names that worked before are written as before
  expect_identical(daSafeGroupContrasts("group7d-group1d", .uxgd_mapping(c("1d", "7d"))), "groupgrp_7d-groupgrp_1d")
  expect_identical(daSafeGroupContrasts("groupKO-groupWT", .uxgd_mapping(c("WT", "KO"))), "groupKO-groupWT")
  # the comparison's name starts with a digit too, and the fit reads it as R
  expect_identical(daSafeGroupContrasts("11h_vs_1h=group11h-group1h", .uxgd_mapping(c("1h", "11h"))),
    "grp_11h_vs_grp_1h=groupgrp_11h-groupgrp_1h")
})

test_that("proteomics: 11h against 1h gives the numbers the same data give under letter names", {
  set.seed(1)
  samples <- paste0("S", 1:9)
  values <- matrix(stats::rnorm(450, 20), 50, dimnames = list(NULL, samples))
  values[, 4:6] <- values[, 4:6] + 2
  quant <- data.frame(uniprot_acc = sprintf("P%05d", 1:50), values)
  run <- function(groups, contrast) {
    design <- module_ci_prot_da_design(samples)
    design$group <- rep(groups, each = 3)
    object <- module_ci_prot_da_object(design = design, protein_quant_table = quant)
    suppressMessages(capture.output(result <- differentialAbundanceAnalysis(object,
      contrasts_tbl = data.frame(contrasts = contrast), formula_string = "~ 0 + group", da_q_val_thresh = 0.05,
      treat_lfc_cutoff = 0)))
    table <- result$contrasts_results_table
    if (!is.data.frame(table)) table <- table[[1L]]
    numbers <- grep("^(logFC|raw_pvalue|fdr_qvalue|fdr_value_bh_adjustment|P[.]Value|adj[.]P[.]Val)$", names(table), value = TRUE)
    expect_true(all(c("logFC") %in% numbers) && length(numbers) > 1L)
    table[order(table$uniprot_acc %||% rownames(table)), numbers]
  }
  digits <- run(c("1h", "11h", "21h"), "11h_vs_1h=group11h-group1h")
  letters_named <- run(c("a", "b", "c"), "b_vs_a=groupb-groupa")
  expect_equal(digits, letters_named, ignore_attr = TRUE)
})

test_that("names with a sign are refused at Design Save; numbers and 1.5h are not", {
  design <- function(groups) data.frame(Run = paste0("S", 1:4), group = rep(groups, each = 2), stringsAsFactors = FALSE)
  check <- function(groups) validateOmicsDesignContrasts(design(groups), data.frame(
    contrasts = sprintf("group%s-group%s", groups[[2L]], groups[[1L]]), stringsAsFactors = FALSE),
    omicsDesignRules("proteomics"), "~ 0 + group")
  expect_match(paste(check(c("1-day", "2-day"))$errors, collapse = " "), "cannot be used in a comparison")
  for (groups in list(c("1", "10"), c("1.5h", "1h"), c("WT1", "1"))) expect_true(check(groups)$valid)
})

test_that("a safe name is never the name of another group: 1 beside grp_1", {
  set.seed(1)
  samples <- paste0("S", 1:9)
  values <- matrix(stats::rnorm(450, 20), 50, dimnames = list(NULL, samples))
  values <- values + rep(c(0, 2, 5), each = 150)
  design <- module_ci_prot_da_design(samples)
  design$group <- rep(c("1", "grp_1", "KO"), each = 3)
  object <- module_ci_prot_da_object(design = design,
    protein_quant_table = data.frame(uniprot_acc = sprintf("P%05d", 1:50), values))
  for (pair in list(c("KO", "1"), c("KO", "grp_1"), c("grp_1", "1"))) {
    suppressMessages(capture.output(result <- differentialAbundanceAnalysis(object,
      contrasts_tbl = data.frame(contrasts = sprintf("group%s-group%s", pair[[1L]], pair[[2L]])),
      formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)))
    table <- result$contrasts_results_table
    if (!is.data.frame(table)) table <- table[[1L]]
    id <- if ("uniprot_acc" %in% names(table)) table$uniprot_acc else rownames(table)
    means <- function(g) rowMeans(values[, design$group == g])
    expect_equal(table$logFC[order(id)], unname(means(pair[[1L]]) - means(pair[[2L]])), tolerance = 1e-8,
      info = paste(pair, collapse = " - "))
  }
  expect_identical(daSafeGroupNames(c("1", "grp_1", "KO", "1")), c("ggrp_1", "grp_1", "KO", "ggrp_1"))
  expect_identical(daSafeGroupNames(c("1h", "11h", "KO", NA)), c("grp_1h", "grp_11h", "KO", NA))
  expect_error(daAssertSameGroups(c("a", "b", "c"), c("x", "x", "c")), "were not changed|would have merged")
})
