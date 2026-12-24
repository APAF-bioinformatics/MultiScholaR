# Names outside ASCII at the model step: MOFA2 refuses them, so it is handed stand-ins.

intNamesViews <- function(samples, feature = "Alanine") {
    set.seed(1)
    make <- function(view, features) matrix(stats::rnorm(features * length(samples)), features, length(samples),
        dimnames = list(c(paste0(view, ":", feature), paste0(view, ":f", seq_len(features - 1L))), samples))
    list(metabolomics = make("metabolomics", 25L), proteomics = make("proteomics", 40L))
}
intNamesOptions <- list(scale_views = TRUE, center_groups = TRUE, num_factors = 3L, convergence_mode = "fast",
    maxiter = 50L, seed = 1L, precision = "double")

test_that("stand-ins replace only the names outside ASCII, in place, and cannot meet a real name", {
    expect_null(integrationMofaStandIns(intNamesViews(paste0("KO_", 1:4))))
    # A real sample already named like a stand-in.
    samples <- c("nonascii_sample_000001", "Jos\u00e9_1", "KO_2", "\u0394A_3")
    got <- integrationMofaStandIns(intNamesViews(samples, "\u03b2-alanine"))
    handed <- colnames(got$views$metabolomics)
    expect_identical(handed[c(1L, 3L)], samples[c(1L, 3L)])
    expect_false(any(handed[c(2L, 4L)] %in% samples))
    expect_identical(anyDuplicated(handed), 0L)
    expect_false(any(grepl("[^\\x01-\\x7F]", unlist(lapply(got$views, dimnames)), perl = TRUE, useBytes = TRUE)))
    expect_identical(colnames(got$views$proteomics), handed)
    expect_identical(integrationMofaRealNames(handed, got$table), samples)
    expect_identical(integrationMofaRealNames(rownames(got$views$metabolomics)[1:2], got$table),
        c("metabolomics:\u03b2-alanine", "metabolomics:f1"))
    expect_identical(integrationMofaRealNames(sprintf("WARNING: samples %s have no data", handed[[2L]]), got$table),
        "WARNING: samples Jos\u00e9_1 have no data")
})

test_that("a real name that holds a stand-in's prefix in its middle comes back unchanged", {
    samples <- c("Jos\u00e9_1", "KO_2")
    views <- list(metabolomics = matrix(1:4, 2L, dimnames = list(
        c("metabolomics:nonascii_feature_000001", "metabolomics:\u03b2-alanine"), samples)))
    got <- integrationMofaStandIns(views)
    expect_identical(anyDuplicated(rownames(got$views$metabolomics)), 0L)
    expect_identical(integrationMofaRealNames(rownames(got$views$metabolomics), got$table), rownames(views$metabolomics))
    expect_identical(integrationMofaRealNames(colnames(got$views$metabolomics), got$table), samples)
})

test_that("MOFA2 trains on accented sample and feature names and gives the numbers of the same data in ASCII", {
    skip_if_not(isTRUE(integrationMofaCapability()$available), "MOFA2 with mofapy2 is not available")
    plain <- paste0("S", 1:30)
    accented <- c(paste0("Jos\u00e9_", 1:15), paste0("\u0394A_", 1:15))
    a <- integrationTrainMofa(intNamesViews(plain), intNamesOptions)
    b <- integrationTrainMofa(intNamesViews(accented, "\u03b2-alanine"), intNamesOptions)
    expect_null(a$stand_in_names)
    expect_identical(rownames(b$factors), accented)
    expect_identical(unname(b$factors), unname(a$factors))
    expect_identical(rownames(b$weights$metabolomics)[[1L]], "metabolomics:\u03b2-alanine")
    expect_identical(lapply(b$weights, unname), lapply(a$weights, unname))
    expect_identical(b$stand_in_names$name, c(accented, "metabolomics:\u03b2-alanine", "proteomics:\u03b2-alanine"))
    further <- integrationTrainMofa(intNamesViews(accented, "\u03b2-alanine"),
        utils::modifyList(intNamesOptions, list(factors_only = TRUE)))
    expect_identical(rownames(further$factors), accented)
})
