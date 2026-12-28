# RUV-III replicate structure (user decision 2026-10-09): technical replicates when the design has
# them, otherwise the RUV grouping variable.

test_that("technical replicates become the RUV-III replicate sets when the design has them", {
    design <- data.frame(Run = paste0("S", 1:6), group = rep(c("A", "B"), each = 3),
        replicates = c(1L, 1L, 2L, 1L, 1L, 2L), stringsAsFactors = FALSE)
    blocks <- resolveProtRuvReplicateBlocks(design, "Run", "group", "replicates", "group")
    expect_identical(blocks$structure, "technical_replicates")
    expect_identical(blocks$blocks, 4L)
    expect_identical(blocks$design$.ruv_replicate_block, c("A_1", "A_1", "A_2", "B_1", "B_1", "B_2"))
    M <- getRuvIIIReplicateMatrixHelper(blocks$design, Run, .ruv_replicate_block)
    expect_equal(dim(M), c(6L, 4L))
    expect_equal(unname(M["S1", "A_1"]), 1)
    expect_equal(unname(M["S3", "A_1"]), 0)
    expect_equal(unname(rowSums(M)), rep(1, 6))
})

test_that("without technical replicates every sample of the grouping variable is a replicate", {
    design <- data.frame(Run = paste0("S", 1:4), group = c("A", "A", "B", "B"),
        replicates = 1:4, batch = c("x", "y", "x", "y"), stringsAsFactors = FALSE)
    blocks <- resolveProtRuvReplicateBlocks(design, "Run", "group", "replicates", "group")
    expect_identical(blocks$structure, "group")
    expect_identical(blocks$blocks, 2L)
    expect_identical(blocks$design$.ruv_replicate_block, c("A", "A", "B", "B"))
    by_batch <- resolveProtRuvReplicateBlocks(design, "Run", "group", "replicates", "batch")
    expect_identical(by_batch$design$.ruv_replicate_block, c("x", "y", "x", "y"))
    no_column <- resolveProtRuvReplicateBlocks(design[c("Run", "group")], "Run", "group", "replicates", "group")
    expect_identical(no_column$structure, "group")
    expect_error(resolveProtRuvReplicateBlocks(design[c("Run", "group")], "Run", "group", "replicates", "batch"),
        "absent from the design matrix")
})

# KIT-301 (VAL-484, ticket section 5 (d)): the shared four-sample fixture has missing values (NA, NaN, Inf), so the
# correction needs the NIPALS fill, which needs at least 5 samples: it is refused with the classed error
# `ruv_nipals_ncomp_too_large` (this test used to run the correction on it).
test_that("ruvIII_C_Varying refuses the four-sample fixture with missing values with the classed error", {
    object <- module_ci_prot_norm_object()
    ctrl <- stats::setNames(rep(TRUE, nrow(object@protein_quant_table)), object@protein_quant_table[[object@protein_id_column]])
    expect_error(ruvIII_C_Varying(object, ruv_grouping_variable = "group", ruv_number_k = 1L, ctrl = ctrl),
        class = "ruv_nipals_ncomp_too_large")
})

# The recording of the replicate structure, on a complete-data fixture: the fixture's rows with a missing, NaN or
# infinite value are left out, so the correction takes the unchanged complete-data route.
test_that("ruvIII_C_Varying records the replicate structure it used", {
    values <- module_ci_prot_norm_values()
    values <- values[apply(values, 1L, function(row) all(is.finite(row))), , drop = FALSE]
    object <- module_ci_prot_norm_object(module_ci_prot_norm_table(values), args = module_ci_prot_norm_args(rownames(values)))
    design <- object@design_matrix
    expected <- resolveProtRuvReplicateBlocks(design, object@sample_id, object@group_id,
        object@technical_replicate_id, "group")$structure
    ctrl <- stats::setNames(rep(TRUE, nrow(object@protein_quant_table)), object@protein_quant_table[[object@protein_id_column]])
    corrected <- ruvIII_C_Varying(object, ruv_grouping_variable = "group", ruv_number_k = 1L, ctrl = ctrl)
    expect_identical(corrected@args$ruvIII_C_Varying$ruv_replicate_structure, expected)
    expect_identical(corrected@args$ruvIII_C_Varying$ruv_grouping_variable, "group")
})

test_that("RUV-III and the differential expression model read the same declared block on the same design (KIT-035)", {
    design <- data.frame(Run = paste0("S", 1:8), group = rep(c("A", "B"), each = 4),
        tech_rep_group = c("A_1", "A_1", "A_2", "A_2", "B_3", "B_3", "B_4", "B_4"), stringsAsFactors = FALSE)
    declared <- resolveProtTechnicalReplicateBlock(design, "group", "tech_rep_group")
    ruv <- resolveProtRuvReplicateBlocks(design, "Run", "group", "tech_rep_group", "group")
    expect_true(declared$technical)
    expect_identical(ruv$structure, "technical_replicates")
    expect_identical(ruv$design$.ruv_replicate_block, declared$block)
    # Spanned by the design (one block per group): no technical replicates for either, RUV-III by group.
    spanned <- design; spanned$tech_rep_group <- paste0(spanned$group, "_1")
    expect_identical(resolveProtTechnicalReplicateBlock(spanned, "group", "tech_rep_group")$reason, "spanned_by_design")
    by_group <- resolveProtRuvReplicateBlocks(spanned, "Run", "group", "tech_rep_group", "group")
    expect_identical(by_group$structure, "group")
    expect_identical(by_group$design$.ruv_replicate_block, spanned$group)
})
