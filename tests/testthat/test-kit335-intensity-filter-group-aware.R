# KIT-335 (VAL-822, A-19): the lipid and metabolite intensity filter keeps a feature when, in at least one counted group,
# its share of values below the cutoff is under the proportion; the slider default is the shipped 1; an untouched default
# is recorded as "default". Values: `+` = 1000, `-` = 10, `.` = missing; cutoff 100, proportion 0.5, two groups of 6.

k335Value <- c(`+` = 1000, `-` = 10, `.` = NA_real_)
k335Samples <- c(paste0("A", 1:6), paste0("B", 1:6))
k335Groups <- rep(c("A", "B"), each = 6L)
# F1 high everywhere; F2 one-group-only (low in A, high in B; exactly half the samples low, the A-19 case); F3 low in
# every sample; F4 low in A, missing in B; F5 low in 3 of 6 in each group (share 0.5 in both groups).
k335Patterns <- c(F1 = "++++++|++++++", F2 = "------|++++++", F3 = "------|------", F4 = "------|......",
  F5 = "---+++|---+++")

k335Table <- function(patterns = k335Patterns) {
  rows <- lapply(patterns, function(p) unname(k335Value[strsplit(gsub("|", "", p, fixed = TRUE), "")[[1L]]]))
  values <- do.call(rbind, unname(rows))
  colnames(values) <- k335Samples
  cbind(data.frame(feature = names(patterns), stringsAsFactors = FALSE), as.data.frame(values, check.names = FALSE))
}

k335Helper <- function(omic, table, ...) {
  suppressWarnings(suppressMessages(if (identical(omic, "lipid")) {
    lipidIntensityFilteringHelper(assay_table = table, min_lipid_intensity_threshold = 100,
      lipids_proportion_of_samples_below_cutoff = 0.5, lipid_id_column = "feature", sample_columns = k335Samples,
      group_labels = k335Groups, ...)
  } else {
    metaboliteIntensityFilteringHelper(assay_table = table, min_metabolite_intensity_threshold = 100,
      metabolites_proportion_of_samples_below_cutoff = 0.5, metabolite_id_column = "feature",
      sample_columns = k335Samples, group_labels = k335Groups, ...)
  }))
}

for (omic in c("lipid", "metab")) {
  test_that(sprintf("KIT-335 (%s): a feature low in one group only is kept; low in every group is removed", omic), {
    out <- k335Helper(omic, k335Table())
    # F2 is removed by the whole-table share (6 of 12 = 0.5); F5 is removed by every rule (0.5 in both groups);
    # F4 has no value in B and a value share of 1 in A; F3 is low everywhere.
    expect_identical(out$feature, c("F1", "F2"))
  })

  test_that(sprintf("KIT-335 (%s): a record made before replays with the earlier whole-table share", omic), {
    withr::local_options(MultiScholaR.intensity_filter_share = "all_samples")
    expect_identical(k335Helper(omic, k335Table())$feature, "F1")
  })
}

test_that("KIT-335: the decision of pages of rows equals the decision of the whole table", {
  table <- k335Table(c(k335Patterns, G1 = "---+++|++++++", G2 = "+.....|+++...", G3 = "......|......"))
  values <- as.matrix(table[, k335Samples])
  settings <- list(threshold = 100, proportion = 0.5, min_values_per_group = 2L, min_groups = 1L)
  decide <- function(v) do.call(omicsIntensityFilterKeep, c(list(v, k335Groups), settings))
  whole <- decide(values)
  pages <- split(seq_len(nrow(values)), rep(1:3, each = 3L, length.out = nrow(values)))
  paged <- unlist(lapply(pages, function(i) decide(values[i, , drop = FALSE])))
  expect_identical(unname(paged), unname(whole))
})

test_that("KIT-335: a group with no value for the feature cannot qualify it", {
  values <- as.matrix(k335Table()[, k335Samples])
  keep <- omicsIntensityFilterKeep(values, k335Groups, 100, 0.5, 1L, 1L)
  expect_false(keep[[4L]])
})

test_that("KIT-335: the record marker is fixed by both declarations", {
  marker <- workflowReplayRuleMarkers$intensity_filter_share
  expect_identical(c(marker$current, marker$earlier), c("group_aware", "all_samples"))
  for (binding in list(lipidomicsDeclarationBinding, metabolomicsDeclarationBinding)) {
    declaration <- omicsIntensityFilterOperation(binding)
    expect_identical(declaration$fixed$intensity_filter_share, "group_aware")
  }
})

for (omic in c("lipidomics", "metabolomics")) {
  test_that(sprintf("KIT-335 (%s): the slider default is the shipped config value, and that value is labelled default", omic), {
    config <- omicGuiConfig(omic)
    html <- as.character(htmltools::renderTags(mod_omic_qc_intensity_ui("x", config))$html)
    tag <- regmatches(html, regexpr("<input[^>]*id=\"x-intensity_cutoff_percentile\"[^>]*>", html))
    expect_length(tag, 1L)
    slider <- as.numeric(sub(".*data-from=\"([^\"]*)\".*", "\\1", tag))
    shipped <- as.numeric(trimws(readWorkflowShippedDefaults()$metaboliteIntensityFiltering$metabolites_intensity_cutoff_percentile))
    expect_identical(slider, shipped)
    mapping <- list(section = "metaboliteIntensityFiltering", key = "metabolites_intensity_cutoff_percentile")
    expect_identical(workflowParameterProvenance(mapping, slider, readWorkflowShippedDefaults()), "default")
    expect_identical(workflowParameterProvenance(mapping, 10, readWorkflowShippedDefaults()), "user_set")
  })
}

test_that("KIT-335: only experimental groups qualify a feature: a contaminant high in Blank only is removed", {
  groups <- c(rep("A", 3L), rep("B", 3L), rep("Blank", 3L))
  values <- rbind(
    contaminant = c(10, 10, 10, 10, 10, 10, 1000, 1000, 1000),
    one_group = c(10, 10, 10, 1000, 1000, 1000, 10, 10, 10),
    everywhere = rep(1000, 9L))
  keep <- omicsIntensityFilterKeep(values, groups, 100, 0.5, 1L, 1L)
  expect_identical(unname(keep), c(FALSE, TRUE, TRUE))
  for (label in c("QC", "qc_pool", "Process blank")) {
    expect_false(unname(omicsIntensityFilterKeep(values, sub("Blank", label, groups), 100, 0.5, 1L, 1L)[[1L]]), info = label)
  }
  # With no experimental group left the whole-table share applies, as before.
  expect_identical(unname(omicsIntensityFilterKeep(values, rep("Blank", 9L), 100, 0.5, 1L, 1L)), c(FALSE, FALSE, TRUE))
})
