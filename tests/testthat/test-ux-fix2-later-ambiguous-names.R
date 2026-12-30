# A comparison is never silently something else: a name in it that is a group and also a column of the model (groups
# named like the prefixed name of another group, or like a column of the design) is refused.

.uxan_design <- function(groups, ...) {
  data.frame(Run = paste0("S", seq_along(groups)), group = groups, ..., stringsAsFactors = FALSE)
}

test_that("groups 0ctl, A, B, groupA, groupB: 'groupB-groupA' is refused under every formula; prefixed names are not", {
  design <- .uxan_design(rep(c("0ctl", "A", "B", "groupA", "groupB"), each = 3))
  stored <- c("groupB_vs_groupA=groupB-groupA", "ok=groupgroupB-groupgroupA")
  for (formula in c("~ group", "~ 0 + group", "~ -1 + group")) {
    split <- daSplitEstimableDesign(design, formula, stored, names = c("groupB_vs_groupA", "ok"))
    expect_identical(split$contrasts, stored[2L], info = formula)
    expect_match(split$not_estimable[[1L]]$reason, "'groupB' is both a group name and the model's name for group B",
      fixed = TRUE, info = formula)
  }
})

test_that("groups named like numeric columns: 'age-dose' is refused where it would compare the columns' slopes", {
  design <- .uxan_design(rep(c("dose", "age", "WT"), each = 4), age = c(31, 40, 52, 38, 29, 47, 55, 33, 41, 36, 50, 44),
    dose = c(1, 2, 3, 4, 2, 4, 1, 3, 4, 1, 2, 3))
  split <- daSplitEstimableDesign(design, "~ group + age + dose", "age_vs_dose=age-dose", names = "age_vs_dose")
  expect_length(split$contrasts, 0L)
  expect_match(split$not_estimable[[1L]]$reason, "'age' is both a group name and a column of the model", fixed = TRUE)
  expect_identical(daSplitEstimableDesign(design, "~ 0 + group + age + dose", "a=groupage-groupdose")$contrasts,
    "a=groupage-groupdose")
})

test_that("an ordinary design is not refused", {
  design <- .uxan_design(rep(c("WT", "KO", "batch"), each = 3), batch = rep(c("x", "y", "z"), 3))
  for (formula in c("~ 0 + group", "~ 0 + group + batch", "~ group")) {
    contrasts <- if (identical(formula, "~ group")) "a=groupKO" else "a=groupKO-groupWT"
    expect_identical(daSplitEstimableDesign(design, formula, contrasts),
      list(contrasts = contrasts, not_estimable = list()), info = formula)
  }
})

test_that("lipidomics and metabolomics: the refused comparison is listed and the others are tested", {
  table <- data.frame(friendly_names = c("bad", "ok"), contrasts = c("groupgroupA-groupA", "groupgroupgroupA-groupA"),
    stringsAsFactors = FALSE)
  table$full_format <- paste0(table$friendly_names, "=", table$contrasts)
  for (omic in c("lipid", "metab")) {
    object <- if (omic == "lipid") module_ci_lipid_da_object(layout = "single_pos") else
      module_ci_metab_da_object(layout = "lc")
    object@design_matrix$group <- c("A", "A", "groupA", "groupA", "groupgroupA", "groupgroupA")
    run <- if (omic == "lipid") runLipidsDA else runMetabolitesDA
    suppressMessages(capture.output(result <- run(theObject = object, contrasts_tbl = table,
      formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)))
    expect_identical(vapply(result$not_estimable, function(x) as.character(x$comparison), ""), "bad", info = omic)
    long <- result[[if (omic == "lipid") "da_lipids_long" else "da_metabolites_long"]]
    expect_identical(unique(long$friendly_name), "ok", info = omic)
  }
})

test_that("transcriptomics: the refused comparison is named before fitting", {
  set.seed(1)
  counts <- matrix(stats::rpois(1200, 50), 200, dimnames = list(paste0("g", 1:200), paste0("S", 1:6)))
  pdata <- data.frame(group = c("A", "A", "groupA", "groupA", "groupgroupA", "groupgroupA"), W_1 = c(1, -1, 2, -2, 0.5, -0.5),
    row.names = paste0("S", 1:6))
  expect_error(trxDaContrasts(counts, pdata, "bad=groupgroupA-groupA"), "comparison bad was not tested: 'groupgroupA' is both",
    class = "trx_contrast_not_estimable")
})

test_that("the Design page refuses to save such a comparison", {
  design <- .uxan_design(rep(c("A", "groupA", "groupgroupA"), each = 2))
  table <- function(x) data.frame(contrasts = x, friendly_names = "c", stringsAsFactors = FALSE)
  expect_match(omicsDesignAmbiguousRefusal(design, "~ 0 + group", table("groupgroupA-groupA")), "not saved", fixed = TRUE)
  expect_null(omicsDesignAmbiguousRefusal(design, "~ 0 + group", table("groupgroupgroupA-groupA")))
})
