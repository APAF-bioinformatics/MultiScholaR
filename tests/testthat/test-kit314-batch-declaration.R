# KIT-314 Part A (VAL-559, VAL-560, VAL-561): `omicBatchDeclaration` (T2; T1, the builders, follows in the next commit).
# Predictions: docs/qa/workflow-execution/kit/kit-314/predictions.md. Every T2 test fails on base (the function does not exist).

# ------------------------------------------------------------------------------------------------------------------
# T2: omicBatchDeclaration.
# ------------------------------------------------------------------------------------------------------------------

kit314Design <- function(group, batch, group_column = "group") {
  design <- data.frame(Run = paste0("S", seq_along(group)), batch = batch, stringsAsFactors = FALSE)
  design[[group_column]] <- group
  design
}

kit314Pairs <- function(declaration) {
  paste(declaration$inestimable_pairs$group_a, declaration$inestimable_pairs$group_b, sep = "-")
}

test_that("T2 the six fields are returned in the frozen order and types", {
  declaration <- omicBatchDeclaration(kit314Design(rep(c("A", "B"), each = 6), rep(c("b1", "b2", "b3"), 4)), "group")
  expect_identical(names(declaration), c("declared", "n_levels", "class", "group_df_added", "residual_df",
    "inestimable_pairs"))
  expect_type(declaration$declared, "logical")
  expect_type(declaration$n_levels, "integer")
  expect_type(declaration$class, "character")
  expect_type(declaration$group_df_added, "integer")
  expect_type(declaration$residual_df, "integer")
  expect_s3_class(declaration$inestimable_pairs, "data.frame")
  expect_identical(names(declaration$inestimable_pairs), c("group_a", "group_b"))
})

test_that("T2 not declared: no column, all missing, one level, partly entered, blank values", {
  group <- rep(c("A", "B"), each = 3)
  cases <- list(
    one_level = kit314Design(group, rep("b1", 6)),
    all_na = kit314Design(group, rep(NA_character_, 6)),
    partial = kit314Design(group, c("b1", "b2", "b1", NA, "b2", "b1")),
    blank = kit314Design(group, c("b1", "b2", "b1", "", "b2", "b1")),
    spaces = kit314Design(group, c("b1", "b2", "b1", "  ", "b2", "b1")))
  for (name in names(cases)) {
    declaration <- omicBatchDeclaration(cases[[name]], "group")
    expect_false(declaration$declared, label = name)
    expect_true(is.na(declaration$class), label = name)
    expect_true(is.na(declaration$group_df_added), label = name)
    expect_true(is.na(declaration$residual_df), label = name)
    expect_identical(nrow(declaration$inestimable_pairs), 0L, label = name)
  }
  expect_identical(omicBatchDeclaration(cases$one_level, "group")$n_levels, 1L)
  expect_identical(omicBatchDeclaration(cases$partial, "group")$n_levels, 2L)
  expect_identical(omicBatchDeclaration(cases$blank, "group")$n_levels, 2L)
  nocolumn <- kit314Design(group, "x")[, c("Run", "group")]
  expect_false(omicBatchDeclaration(nocolumn, "group")$declared)
  expect_identical(omicBatchDeclaration(nocolumn, "group")$n_levels, 0L)
  expect_false(omicBatchDeclaration(NULL, "group")$declared)
  expect_false(omicBatchDeclaration(cases$partial, "no_such_column")$declared)
})

test_that("T2 only the lower-case batch column is read", {
  design <- kit314Design(rep(c("A", "B"), each = 4), rep(c("b1", "b2"), 4))
  names(design)[names(design) == "batch"] <- "Batch"
  expect_false(omicBatchDeclaration(design, "group")$declared)
})

test_that("T2 balanced crossing is estimable with its residual degrees of freedom", {
  declaration <- omicBatchDeclaration(kit314Design(rep(c("A", "B"), each = 6), rep(c("b1", "b2", "b3"), 4)), "group")
  expect_true(declaration$declared)
  expect_identical(declaration$n_levels, 3L)
  expect_identical(declaration$class, "estimable")
  expect_identical(declaration$group_df_added, 1L)
  expect_identical(declaration$residual_df, 8L)
  expect_identical(nrow(declaration$inestimable_pairs), 0L)
})

test_that("T2 partly confounded batches are estimable and get no threshold", {
  # The S8 layout: 4 + 2 against 2 + 4.
  design <- kit314Design(rep(c("A", "B"), each = 6), c(rep(c("b1", "b2"), c(4, 2)), rep(c("b1", "b2"), c(2, 4))))
  declaration <- omicBatchDeclaration(design, "group")
  expect_identical(declaration$class, "estimable")
  expect_identical(declaration$group_df_added, 1L)
  expect_identical(declaration$residual_df, 9L)
  # 5 : 1 against 1 : 5.
  strong <- kit314Design(rep(c("A", "B"), each = 6), c(rep(c("b1", "b2"), c(5, 1)), rep(c("b1", "b2"), c(1, 5))))
  expect_identical(omicBatchDeclaration(strong, "group")$class, "estimable")
})

test_that("T2 every batch inside one group is aliased and names the pair", {
  declaration <- omicBatchDeclaration(kit314Design(rep(c("A", "B"), each = 4), c("b1", "b1", "b2", "b2", "b3", "b3", "b4", "b4")),
    "group")
  expect_true(declaration$declared)
  expect_identical(declaration$class, "aliased")
  expect_identical(declaration$group_df_added, 0L)
  expect_identical(declaration$residual_df, 4L)
  expect_identical(kit314Pairs(declaration), "A-B")
})

test_that("T2 a batch that is the group is aliased", {
  declaration <- omicBatchDeclaration(kit314Design(rep(c("A", "B"), each = 3), rep(c("b1", "b2"), each = 3)), "group")
  expect_identical(declaration$class, "aliased")
  expect_identical(declaration$group_df_added, 0L)
  expect_identical(kit314Pairs(declaration), "A-B")
})

test_that("T2 a batch coarser than the groups, holding whole groups, is aliased and names only the pairs it cannot separate", {
  # Three groups; one batch holds A and B whole, the other holds C.
  coarse <- omicBatchDeclaration(kit314Design(rep(c("A", "B", "C"), each = 2), rep(c("b1", "b2"), c(4, 2))), "group")
  expect_identical(coarse$class, "aliased")
  expect_identical(coarse$group_df_added, 1L)
  expect_identical(kit314Pairs(coarse), c("A-C", "B-C"))
  # Four groups, two whole groups per batch.
  several <- omicBatchDeclaration(kit314Design(rep(c("A", "B", "C", "D"), each = 2), rep(c("b1", "b2"), each = 4)), "group")
  expect_identical(several$class, "aliased")
  expect_identical(several$group_df_added, 2L)
  expect_identical(kit314Pairs(several), c("A-C", "A-D", "B-C", "B-D"))
})

test_that("T2 run ids as batch are aliased", {
  design <- kit314Design(rep(c("A", "B"), each = 4), paste0("run", 1:8))
  declaration <- omicBatchDeclaration(design, "group")
  expect_identical(declaration$n_levels, 8L)
  expect_identical(declaration$class, "aliased")
  expect_identical(declaration$group_df_added, 0L)
})

test_that("T2 too_few_df is about the batch term alone: residual_df below one, and equal to n - rank(X1)", {
  # Four samples; A is in batches 1 and 2, B in batches 1 and 3: the groups are estimable, no residual degree remains.
  none <- omicBatchDeclaration(kit314Design(c("A", "A", "B", "B"), c("b1", "b2", "b1", "b3")), "group")
  expect_identical(none$class, "too_few_df")
  expect_identical(none$residual_df, 0L)
  expect_identical(none$group_df_added, 1L)
  expect_identical(nrow(none$inestimable_pairs), 0L)
  # One residual degree of freedom is the package's threshold: estimable.
  one <- omicBatchDeclaration(kit314Design(c("A", "A", "B", "B"), c("b1", "b2", "b1", "b2")), "group")
  expect_identical(one$class, "estimable")
  expect_identical(one$residual_df, 1L)
  # residual_df = n - rank(X1) on a larger layout, from a direct rank computation.
  group <- rep(c("A", "B", "C"), each = 4)
  batch <- c("b1", "b1", "b2", "b3", "b1", "b2", "b2", "b3", "b1", "b2", "b3", "b3")
  declaration <- omicBatchDeclaration(kit314Design(group, batch), "group")
  x1 <- cbind(stats::model.matrix(~ 0 + factor(group)), stats::model.matrix(~ 0 + factor(batch)))
  expect_identical(declaration$residual_df, as.integer(length(group) - qr(x1)$rank))
})

test_that("T2 class and residual_df do not involve k: the combined option's availability is stated separately", {
  one <- omicBatchDeclaration(kit314Design(c("A", "A", "B", "B"), c("b1", "b2", "b1", "b2")), "group")
  # `class` is estimable at the batch term alone; one factor beside the batch would leave residual_df - 1 = 0, below the
  # package's one residual degree of freedom, which is the combined option's own row (Part B), not `class`.
  expect_identical(one$class, "estimable")
  expect_false(one$residual_df - 1L >= 1L)
  wide <- omicBatchDeclaration(kit314Design(rep(c("A", "B"), each = 6), rep(c("b1", "b2", "b3"), 4)), "group")
  expect_true(wide$residual_df - 1L >= 1L)
})

test_that("T2 the group is read from the group column given, not the literal group", {
  design <- kit314Design(rep(c("A", "B"), each = 4), c("b1", "b1", "b2", "b2", "b3", "b3", "b4", "b4"), "condition")
  design$group <- "same"
  declaration <- omicBatchDeclaration(design, "condition")
  expect_identical(declaration$class, "aliased")
  expect_identical(kit314Pairs(declaration), "A-B")
  # With the literal group (one value) the same design has one group and nothing to separate.
  expect_identical(omicBatchDeclaration(design, "group")$class, "estimable")
})

test_that("T2 samples without a group are not part of the declaration", {
  design <- kit314Design(c(rep(c("A", "B"), each = 6), NA, NA), c(rep(c("b1", "b2", "b3"), 4), NA, NA))
  declaration <- omicBatchDeclaration(design, "group")
  expect_true(declaration$declared)
  expect_identical(declaration$class, "estimable")
  expect_identical(declaration$residual_df, 8L)
})
