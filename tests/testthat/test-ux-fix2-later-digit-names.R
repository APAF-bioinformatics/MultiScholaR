# Groups that start with a digit are renamed for the fit only: every name the run returns is the user's own.

.uxdn_values <- function(samples, rows = 40L) {
  set.seed(1)
  values <- matrix(stats::rnorm(rows * length(samples), 20), rows, dimnames = list(NULL, samples))
  values + rep(c(0, 2, 5), each = rows * length(samples) / 3L)
}

.uxdn_run <- function(groups, contrast, full_format = NULL, low = NULL) {
  samples <- paste0("S", 1:9)
  values <- .uxdn_values(samples)
  design <- module_ci_prot_da_design(samples)
  design$group <- rep(groups, each = 3L)
  object <- module_ci_prot_da_object(design = design,
    protein_quant_table = data.frame(uniprot_acc = sprintf("P%05d", 1:40), values))
  if (!is.null(low)) object@protein_id_table$low_intensity_groups <- rep_len(low, 40L)
  contrasts <- data.frame(contrasts = contrast, stringsAsFactors = FALSE)
  if (!is.null(full_format)) contrasts$full_format <- full_format
  suppressMessages(suppressWarnings(utils::capture.output(result <- differentialAbundanceAnalysis(object,
    contrasts_tbl = contrasts, formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0))))
  result
}

# every name and text value of the tables, plot data and object the run returns
.uxdn_words <- function(x) {
  if (methods::is(x, "ProteinQuantitativeData")) return(.uxdn_words(list(x@design_matrix, x@args)))
  if (ggplot2::is_ggplot(x)) return(.uxdn_words(x$data))
  if (is.data.frame(x)) return(c(names(x), unlist(lapply(x, .uxdn_words))))
  if (is.list(x)) return(c(names(x), unlist(lapply(x, .uxdn_words))))
  if (is.character(x) || is.factor(x)) return(as.character(x))
  NULL
}

.uxdn_logfc <- function(result) {
  table <- result$contrasts_results_table
  if (!is.data.frame(table)) table <- table[[1L]]
  id <- if ("uniprot_acc" %in% names(table)) table$uniprot_acc else rownames(table)
  table$logFC[order(id)]
}

test_that("the returned tables and plots carry the user's names, with the numbers of letter names", {
  for (case in list(list(c("1h", "11h", "24h"), "11h_vs_1h"), list(c("0.5", "1", "5h"), "0_5_vs_1"),
    list(c("1.5h", "5h", "KO"), "1_5h_vs_5h"), list(c("1", "grp_1", "KOgrp_1"), "1_vs_KOgrp_1"))) {
    groups <- case[[1L]]
    pair <- if (identical(case[[2L]], "11h_vs_1h")) groups[c(2L, 1L)] else if (identical(case[[2L]], "1_vs_KOgrp_1")) {
      groups[c(1L, 3L)]
    } else groups[1:2]
    expression <- sprintf("group%s-group%s", pair[[1L]], pair[[2L]])
    full <- paste0(case[[2L]], "=", expression)
    result <- .uxdn_run(groups, full, full)
    letters_named <- .uxdn_run(c("a", "b", "c"), sprintf("x=group%s-group%s",
      c("a", "b", "c")[[match(pair[[1L]], groups)]], c("a", "b", "c")[[match(pair[[2L]], groups)]]))
    expect_equal(.uxdn_logfc(result), .uxdn_logfc(letters_named), info = full)
    words <- .uxdn_words(result[setdiff(names(result), "contrasts_results")])
    leaked <- grep("grp_", gsub("KOgrp_1|(?<![A-Za-z])grp_1(?![0-9])", "", words, perl = TRUE), value = TRUE)
    if (!"grp_1" %in% groups) leaked <- grep("grp_", words, value = TRUE)
    expect_identical(unique(leaked), character(), info = full)
    long <- result$da_proteins_long
    expect_identical(unique(as.character(long$left_group)), pair[[1L]], info = full)
    expect_identical(unique(as.character(long$right_group)), pair[[2L]], info = full)
    expect_identical(unique(sub("=.*$", "", as.character(result$num_sig_da_molecules$comparison))), case[[2L]], info = full)
    expect_identical(sort(unique(result$theObject@design_matrix$group)), sort(groups), info = full)
  }
})

test_that("a decimal first group runs when the comparison is given without a name", {
  result <- .uxdn_run(c("0.5", "1", "5h"), "group0.5-group1")
  means <- rowMeans(.uxdn_values(paste0("S", 1:9))[, 1:3]) - rowMeans(.uxdn_values(paste0("S", 1:9))[, 4:6])
  expect_equal(.uxdn_logfc(result), unname(means))
  expect_false(any(grepl("grp_", .uxdn_words(result$da_proteins_long))))
})

test_that("the low-intensity mark of group 1 is not given to group grp_1", {
  groups <- c("1", "grp_1", "KO")
  for (pair in list(c("KO", "1"), c("KO", "grp_1"))) {
    result <- .uxdn_run(groups, sprintf("group%s-group%s", pair[[1L]], pair[[2L]]), low = c("1", "grp_1"))
    long <- result$da_proteins_long
    marked <- long$low_intensity_value[order(long$uniprot_acc)]
    expect_identical(marked, rep_len(c("1", "grp_1") == pair[[2L]], 40L), info = pair[[2L]])
  }
})

test_that("lipidomics returns the user's names too", {
  object <- module_ci_lipid_da_object(layout = "single_pos")
  object@design_matrix$group <- rep(c("1h", "24h", "KO"), each = 2L)
  suppressMessages(suppressWarnings(utils::capture.output(result <- differentialAbundanceAnalysisHelper(object,
    contrasts_tbl = data.frame(contrasts = "24h_vs_1h=group24h-group1h", stringsAsFactors = FALSE),
    formula_string = "~ 0 + group", treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = FALSE))))
  table <- result@contrasts_results_table[[1L]]
  expect_identical(unique(table$comparison), "24h_vs_1h=group24h-group1h")
  expect_identical(names(result@contrasts_results_table), "24h_vs_1h=group24h-group1h")
  expect_identical(result@theObject@design_matrix$group, rep(c("1h", "24h", "KO"), each = 2L))
})
