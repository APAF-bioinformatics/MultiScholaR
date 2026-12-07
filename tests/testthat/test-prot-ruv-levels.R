# KIT-123 R2: an RUV-III correction keeps each protein's level. RUV-III estimates W from the controls' uncentred
# values, so their mean level entered W and every protein was shifted by a constant (parked row 14).

test_that("restoreRuvFeatureLevels removes a constant shift per feature and nothing else", {
    original <- matrix(c(20, 21, 22, 23, 30, NA, 32, 33), nrow = 2L, byrow = TRUE, dimnames = list(c("a", "b"), paste0("s", 1:4)))
    corrected <- original + c(5, -7) + matrix(c(0.1, -0.1, 0.2, -0.2, 0.3, NA, -0.1, -0.2), nrow = 2L, byrow = TRUE)
    corrected["a", "s4"] <- NA # not corrected in this sample: left out of both means
    restored <- restoreRuvFeatureLevels(corrected, original)
    expect_equal(mean(restored["a", 1:3]), mean(original["a", 1:3]))
    expect_equal(mean(restored["b", c(1, 3, 4)]), mean(original["b", c(1, 3, 4)]))
    expect_identical(is.na(restored), is.na(corrected))
    # differences between samples within a feature are the correction's own
    expect_equal(restored["a", 1:3] - restored["a", 1L], corrected["a", 1:3] - corrected["a", 1L])
    expect_equal(restored["b", c(3, 4)] - restored["b", 1L], corrected["b", c(3, 4)] - corrected["b", 1L])
    # a feature with no value in common is left as it is
    none <- restoreRuvFeatureLevels(matrix(c(NA, 1), 1L, dimnames = list("a", c("s1", "s2"))),
        matrix(c(1, NA), 1L, dimnames = list("a", c("s1", "s2"))))
    expect_identical(unname(none[1L, ]), c(NA, 1))
    expect_error(restoreRuvFeatureLevels(corrected, original[, 4:1]))
})

# KIT-301 (VAL-484, ticket section 5 (d)): this four-sample fixture has missing values (NA, NaN, Inf), so the
# correction needs the NIPALS fill of 5 components, which needs at least 5 samples: it stops with the classed error
# `ruv_nipals_ncomp_too_large` instead of returning a correction. That every protein keeps its mean and the correction
# is RUV-III-C's own up to a constant per protein is asserted on data with and without missing values by the W1 test
# below.
test_that("ruvIII_C_Varying refuses a four-sample design with missing values with the classed error", {
    object <- module_ci_prot_norm_object()
    ids <- object@protein_quant_table[[object@protein_id_column]]
    ctrl <- stats::setNames(rep(TRUE, length(ids)), ids)
    expect_error(
        ruvIII_C_Varying(object, ruv_grouping_variable = "group", ruv_number_k = 1L, ctrl = ctrl),
        class = "ruv_nipals_ncomp_too_large"
    )
})

# KIT-124 W1: the reference match on complete data and on data with missing values, k of 1 and 2 (the test above is one
# four-sample fixture at k 1). The reference's replicate matrix is built here (`ruv::replicate.matrix`), not by the
# package's helper.
# The KIT-210 reference, read from the repository at its recorded SHA-256 (copied from test-kit301-ruv-missing-fill.R).
protRuvKit301Reference <- function() {
    path <- "docs/qa/workflow-execution/kit/kit-210/ruviiic-ref210.R"
    sha256 <- "61b86b48c67c8d9b2dd36416242f44a085eefd921e430c2cac7e09c9b4f89add"
    candidates <- c(file.path("..", "..", path), file.path(getwd(), path), file.path(path))
    found <- candidates[file.exists(candidates)][1L]
    if (is.na(found)) stop("KIT-301: the KIT-210 reference file ", path, " is not on this checkout")
    if (!identical(digest::digest(found, algo = "sha256", file = TRUE), sha256)) {
        stop("KIT-301: the KIT-210 reference file differs from its recorded SHA-256")
    }
    env <- new.env(parent = globalenv())
    sys.source(found, envir = env)
    env$ruviiicRef
}

protRuvReferenceInput <- function(missing) {
    set.seed(20261116)
    samples <- sprintf("S%02d", 1:8); ids <- sprintf("P%02d", 1:30)
    group <- rep(c("A", "B"), each = 4L)
    values <- matrix(stats::rnorm(30L, 22, 2), 30L, 8L, dimnames = list(ids, samples)) + outer(stats::rnorm(30L), stats::rnorm(8L)) +
        matrix(stats::rnorm(240L, sd = 0.2), 30L, 8L)
    values[1:6, group == "B"] <- values[1:6, group == "B"] + 1.5
    # seven missing values, three of them in control proteins (P14, P20, P27)
    if (missing) values[cbind(c(2L, 5L, 9L, 9L, 14L, 20L, 27L), c(1L, 6L, 2L, 7L, 4L, 8L, 3L))] <- NA
    table <- data.frame(Protein.Ids = ids, values, check.names = FALSE, row.names = NULL)
    object <- ProteinQuantitativeData(protein_quant_table = table, protein_id_column = "Protein.Ids", protein_id_table = table["Protein.Ids"],
        design_matrix = data.frame(Run = samples, group = group, replicates = rep(1:4, 2L)), sample_id = "Run", group_id = "group",
        technical_replicate_id = "replicates", args = list())
    list(object = object, values = values, group = group, ctrl = stats::setNames(seq_along(ids) > 12L, ids))
}

test_that("(KIT-124 W1) ruvIII_C_Varying is RUVIIIC::RUVIII_C_Varying up to a constant per protein, with each protein's mean kept", {
    for (missing in c(FALSE, TRUE)) for (k in 1:2) {
        case <- sprintf("missing values %s, k %d", missing, k)
        input <- protRuvReferenceInput(missing)
        corrected <- suppressMessages(ruvIII_C_Varying(input$object, ruv_grouping_variable = "group", ruv_number_k = k, ctrl = input$ctrl))
        after <- as.matrix(corrected@protein_quant_table[, colnames(input$values)])
        rownames(after) <- corrected@protein_quant_table$Protein.Ids
        expect_identical(dimnames(after), dimnames(input$values), info = case)
        Y <- t(input$values)
        M <- ruv::replicate.matrix(input$group)
        rownames(M) <- rownames(Y)
        raw <- if (missing) {
            # KIT-301 (VAL-484, ticket section 5 (b)): with missing values the reference is the KIT-210 reference's C7
            # (directions from the NIPALS fill, 5 components), not the library's zero fill.
            t(suppressWarnings(suppressMessages(protRuvKit301Reference()(k = k, Y = Y, M = M, toCorrect = colnames(Y),
                potentialControls = names(input$ctrl)[input$ctrl], directions = "nipals", nipals = imputeNipalsMatrix, ncomp = 5L))))
        } else {
            t(RUVIIIC::RUVIII_C_Varying(k = k, Y = Y, M = M, toCorrect = colnames(Y), potentialControls = names(input$ctrl)[input$ctrl],
                progress = FALSE))
        }
        expect_identical(is.na(after), is.na(raw), info = case)
        expect_identical(sum(is.na(after)), if (missing) 7L else 0L, info = case)
        # equal up to a constant per protein
        spread <- apply(after - raw, 1L, function(row) diff(range(row, na.rm = TRUE)))
        expect_lt(max(spread), 1e-8, label = paste("the largest spread of package minus reference within a protein,", case))
        # the constant is the level: the package's mean is the mean before, the reference's is not
        both <- is.finite(after) & is.finite(input$values)
        mean_in <- function(m) rowSums(replace(m, !both, 0)) / rowSums(both)
        expect_equal(mean_in(after), mean_in(input$values), tolerance = 1e-9, info = case)
        expect_gt(max(abs(mean_in(raw) - mean_in(input$values))), 1, label = paste("the reference's level shift,", case))
    }
})
