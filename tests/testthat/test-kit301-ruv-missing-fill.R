# KIT-301 (VAL-484, candidate C7 of KIT-210): RUV-III-C on data with missing values forms the unwanted-variation
# directions from the NIPALS-filled matrix instead of the library's zero. The package function `ruvIIICCorrect()` is
# tied to the KIT-210 reference (`ruviiicRef(directions = "nipals")`) and, through its zero-filled form, to the library;
# the four S4 methods call it only where a fill is needed. Fixtures are copied under the prefix k301, never sourced.

k301Quiet <- function(expr) suppressWarnings(suppressMessages(expr))

K301_REFERENCE <- "docs/qa/workflow-execution/kit/kit-210/ruviiic-ref210.R"
K301_REFERENCE_SHA256 <- "61b86b48c67c8d9b2dd36416242f44a085eefd921e430c2cac7e09c9b4f89add"

# The KIT-210 reference, sourced from the repository at its recorded SHA-256 (a hard failure when absent or changed).
k301Reference <- function() {
    candidates <- c(file.path("..", "..", K301_REFERENCE), file.path(getwd(), K301_REFERENCE), file.path(K301_REFERENCE))
    path <- candidates[file.exists(candidates)][1L]
    if (is.na(path)) stop("KIT-301: the KIT-210 reference file ", K301_REFERENCE, " is not on this checkout")
    if (!identical(digest::digest(path, algo = "sha256", file = TRUE), K301_REFERENCE_SHA256)) {
        stop("KIT-301: the KIT-210 reference file differs from its recorded SHA-256")
    }
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    env$ruviiicRef
}

# Runs by features, three groups of four runs, one unwanted factor, controls the last 30 features, values missing at
# scattered cells (some in controls, one target observed in two runs only).
k301Input <- function(seed = 301001L, n_runs = 12L, n_features = 40L, n_missing = 22L) {
    set.seed(seed)
    runs <- sprintf("R%02d", seq_len(n_runs))
    features <- sprintf("F%03d", seq_len(n_features))
    group <- rep(c("A", "B", "C"), each = n_runs / 3L)
    factor <- stats::rnorm(n_runs)
    Y <- matrix(stats::rnorm(n_features, 20, 2), n_runs, n_features, byrow = TRUE, dimnames = list(runs, features)) +
        outer(factor, stats::rnorm(n_features, sd = 0.8)) + matrix(stats::rnorm(n_runs * n_features, sd = 0.3), n_runs)
    Y[group == "B", 1:5] <- Y[group == "B", 1:5] + 1.5
    cells <- cbind(sample.int(n_runs, n_missing, replace = TRUE), sample(c(1:10, 12:40), n_missing, replace = TRUE))
    Y[cells[!duplicated(cells), , drop = FALSE]] <- NA
    Y[-(1:2), 11L] <- NA # a target observed in two runs only (not corrected for k above 1)
    M <- ruv::replicate.matrix(group)
    rownames(M) <- runs
    list(Y = Y, M = M, group = group, controls = features[11:40], features = features)
}

k301Port <- function(input, k, ncomp = 5L, Y = input$Y, M = input$M) {
    ruvIIICCorrect(k = k, Y = Y, M = M, toCorrect = colnames(Y), potentialControls = intersect(input$controls, colnames(Y)), ncomp = ncomp)
}

k301Library <- function(input, k) {
    RUVIIIC::RUVIII_C_Varying(k = k, Y = input$Y, M = input$M, toCorrect = colnames(input$Y), potentialControls = input$controls,
        progress = FALSE)
}

k301ExpectClose <- function(a, b, info, tolerance = 1e-8) {
    expect_identical(dimnames(a), dimnames(b), info = info)
    expect_identical(is.na(a), is.na(b), info = info)
    both <- is.finite(a) & is.finite(b)
    expect_gt(sum(both), 0L, label = paste("finite values compared,", info))
    expect_lt(max(abs(a[both] - b[both])), tolerance, label = paste("the largest difference,", info))
}

test_that("KIT-301 (b): ruvIIICCorrect equals the KIT-210 reference's C7 (directions = nipals) to 1e-8", {
    ref <- k301Reference()
    input <- k301Input()
    expect_true(anyNA(input$Y))
    for (k in 1:3) {
        info <- sprintf("k %d", k)
        port <- k301Port(input, k)
        reference <- k301Quiet(ref(k = k, Y = input$Y, M = input$M, toCorrect = colnames(input$Y), potentialControls = input$controls,
            directions = "nipals", nipals = imputeNipalsMatrix, ncomp = 5L))
        k301ExpectClose(port, reference, info)
        expect_gt(sum(is.na(port)), 0L, label = info) # missing values stay missing
    }
})

test_that("KIT-301 (b): the port's rows, controls, replicate sets, alpha and W are tied to the library (zero-filled reference = library)", {
    ref <- k301Reference()
    input <- k301Input()
    for (k in 1:3) {
        info <- sprintf("k %d", k)
        zero <- k301Quiet(ref(k = k, Y = input$Y, M = input$M, toCorrect = colnames(input$Y), potentialControls = input$controls,
            directions = "zero_filled"))
        k301ExpectClose(zero, k301Library(input, k), info)
    }
})

test_that("KIT-301 (b): NaN is written where the library writes NaN (missing cells, targets not corrected)", {
    input <- k301Input()
    port <- k301Port(input, 2L)
    library <- k301Library(input, 2L)
    expect_identical(is.nan(port), is.nan(library))
    expect_true(all(is.nan(port[, "F011"])) || all(is.na(port[, "F011"]))) # the target observed in two runs only
    expect_true(all(is.nan(port[is.na(input$Y)])))
})

test_that("KIT-301 (b): the GLS branch (residual dimensions equal k), the uncorrected branch and a failed pattern", {
    ref <- k301Reference()
    set.seed(301002L)
    runs <- sprintf("R%02d", 1:12)
    features <- sprintf("F%03d", 1:30)
    sets <- rep(1:6, each = 2L)
    M <- ruv::replicate.matrix(as.character(sets))
    rownames(M) <- runs
    Y <- matrix(stats::rnorm(12L * 30L, 20, 2), 12L, 30L, dimnames = list(runs, features)) + outer(stats::rnorm(12L), stats::rnorm(30L))
    Y[cbind(c(1L, 4L, 7L, 9L), c(2L, 3L, 4L, 5L))] <- NA # four incomplete targets (one run each, not controls)
    controls <- features[6:30]
    input <- list(Y = Y, M = M, controls = controls)
    # k = 6 equals the residual dimensions of a complete target (12 runs, 6 sets): the GLS branch; an incomplete target has 5
    port <- ruvIIICCorrect(6L, Y, M, colnames(Y), controls, ncomp = 5L)
    reference <- k301Quiet(ref(k = 6L, Y = Y, M = M, toCorrect = colnames(Y), potentialControls = controls, directions = "nipals",
        nipals = imputeNipalsMatrix, ncomp = 5L))
    k301ExpectClose(port, reference, "GLS and uncorrected")
    expect_true(all(is.na(port[, c("F002", "F003", "F004", "F005")]))) # residual dimensions 5 below k 6: not corrected
    expect_true(all(is.finite(port[, "F006"])))
    # a failed pattern: controls that are all zero make the GLS matrix exactly singular; the features stay missing, with a warning
    Yz <- Y
    Yz[, controls] <- 0
    expect_warning(failed <- ruvIIICCorrect(6L, Yz, M, colnames(Yz), controls, ncomp = 5L), class = "ruv_nipals_pattern_failed")
    expect_true(all(is.nan(failed[, "F001"])))
})

test_that("KIT-301 (b): a run with no value leaves the other runs as without it, and its row is NaN", {
    input <- k301Input(301003L)
    run <- "R06"
    Yr <- input$Y
    Yr[run, ] <- NA
    full <- k301Port(input, 2L, Y = Yr)
    without <- k301Port(input, 2L, Y = Yr[rownames(Yr) != run, , drop = FALSE], M = input$M[rownames(Yr) != run, , drop = FALSE])
    expect_true(all(is.nan(full[run, ])))
    k301ExpectClose(full[rownames(full) != run, , drop = FALSE], without, "dropped run")
})

test_that("KIT-301 (b): the ncomp error names the number and the dimension that is too small", {
    input <- k301Input()
    few_samples <- input$Y[1:4, , drop = FALSE]
    error <- tryCatch(ruvIIICCorrect(1L, few_samples, input$M[1:4, , drop = FALSE], colnames(few_samples), input$controls, ncomp = 5L),
        ruv_nipals_ncomp_too_large = function(e) e)
    expect_s3_class(error, "ruv_nipals_ncomp_too_large")
    expect_match(conditionMessage(error), "at least 5 samples and 5 measured features")
    expect_match(conditionMessage(error), "too few samples")
    few_features <- input$Y[, 1:3, drop = FALSE]
    few_features[1L, 1L] <- NA
    error <- tryCatch(ruvIIICFillMatrix(few_features, 4L), ruv_nipals_ncomp_too_large = function(e) e)
    expect_s3_class(error, "ruv_nipals_ncomp_too_large")
    expect_match(conditionMessage(error), "at least 4 samples and 4 measured features")
    expect_match(conditionMessage(error), "too few features")
})

test_that("KIT-301: the fill is needed only when a run or feature that has a value has a missing cell, and k is at least 1", {
    input <- k301Input()
    expect_true(ruvIIICNeedsFill(input$Y, 2L))
    expect_false(ruvIIICNeedsFill(input$Y, 0L)) # k = 0 (lipidomics, metabolomics): the library's call
    expect_false(ruvIIICNeedsFill(input$Y, NULL))
    complete <- input$Y
    complete[is.na(complete)] <- 1
    expect_false(ruvIIICNeedsFill(complete, 2L))
    # only a whole feature and a whole run with no value: nothing to fill
    empty <- complete
    empty[, "F005"] <- NA
    empty["R03", ] <- NA
    expect_false(ruvIIICNeedsFill(empty, 2L))
})

# A ProteinQuantitativeData fixture: KIT-124 W1's, eight runs and thirty proteins, seven missing values.
k301ProtInput <- function(missing = TRUE) {
    set.seed(20261116)
    samples <- sprintf("S%02d", 1:8)
    ids <- sprintf("P%02d", 1:30)
    group <- rep(c("A", "B"), each = 4L)
    values <- matrix(stats::rnorm(30L, 22, 2), 30L, 8L, dimnames = list(ids, samples)) + outer(stats::rnorm(30L), stats::rnorm(8L)) +
        matrix(stats::rnorm(240L, sd = 0.2), 30L, 8L)
    values[1:6, group == "B"] <- values[1:6, group == "B"] + 1.5
    if (missing) values[cbind(c(2L, 5L, 9L, 9L, 14L, 20L, 27L), c(1L, 6L, 2L, 7L, 4L, 8L, 3L))] <- NA
    table <- data.frame(Protein.Ids = ids, values, check.names = FALSE, row.names = NULL)
    object <- ProteinQuantitativeData(protein_quant_table = table, protein_id_column = "Protein.Ids", protein_id_table = table["Protein.Ids"],
        design_matrix = data.frame(Run = samples, group = group, replicates = rep(1:4, 2L)), sample_id = "Run", group_id = "group",
        technical_replicate_id = "replicates", args = list())
    list(object = object, values = values, group = group, ctrl = stats::setNames(seq_along(ids) > 12L, ids))
}

k301ProtMethod <- function(input, k) {
    corrected <- k301Quiet(ruvIII_C_Varying(input$object, ruv_grouping_variable = "group", ruv_number_k = k, ctrl = input$ctrl))
    after <- as.matrix(corrected@protein_quant_table[, colnames(input$values)])
    rownames(after) <- corrected@protein_quant_table$Protein.Ids
    after
}

test_that("KIT-301 (c): the proteomics S4 method with missing values gives the reference's C7 values, level kept (fails on the shipped code)", {
    ref <- k301Reference()
    for (k in 1:2) {
        info <- sprintf("k %d", k)
        input <- k301ProtInput(TRUE)
        after <- k301ProtMethod(input, k)
        Y <- t(input$values)
        M <- ruv::replicate.matrix(input$group)
        rownames(M) <- rownames(Y)
        controls <- names(input$ctrl)[input$ctrl]
        reference <- t(k301Quiet(ref(k = k, Y = Y, M = M, toCorrect = colnames(Y), potentialControls = controls, directions = "nipals",
            nipals = imputeNipalsMatrix, ncomp = 5L)))
        library <- t(RUVIIIC::RUVIII_C_Varying(k = k, Y = Y, M = M, toCorrect = colnames(Y), potentialControls = controls, progress = FALSE))
        expect_identical(is.na(after), is.na(reference), info = info)
        # the method restores each protein's level: equal to the reference up to a constant per protein
        spread_reference <- apply(after - reference, 1L, function(row) diff(range(row, na.rm = TRUE)))
        expect_lt(max(spread_reference), 1e-8, label = paste("package minus the reference's C7, largest spread within a protein,", info))
        # and not the library's zero-filled values
        spread_library <- apply(after - library, 1L, function(row) diff(range(row, na.rm = TRUE)))
        expect_gt(max(spread_library), 1e-6, label = paste("package minus the library, largest spread within a protein,", info))
    }
})

test_that("KIT-301 (a): complete data and data needing no fill are the library's call (the port is not called)", {
    testthat::local_mocked_bindings(ruvIIICCorrect = function(...) stop("the port was called"), .package = "MultiScholaR")
    input <- k301ProtInput(FALSE)
    expect_no_error(k301ProtMethod(input, 1L))
    # only a whole protein with no value: no missing cell among the runs and features that have a value
    empty <- k301ProtInput(FALSE)
    table <- empty$object@protein_quant_table
    table[3L, colnames(empty$values)] <- NA_real_
    empty$object@protein_quant_table <- table
    expect_no_error(k301ProtMethod(empty, 1L))
})

test_that("KIT-301: lipidomics and metabolomics fill with the stored ruvCancor components, else 2", {
    fixture <- local({
        set.seed(301004L)
        design <- data.frame(Sample_ID = sprintf("S%02d", 1:12), group = rep(c("A", "B"), each = 6L), stringsAsFactors = FALSE)
        y <- matrix(stats::rnorm(40L * 12L, 20, 2), 40L, 12L, dimnames = list(sprintf("f%03d", 1:40), design$Sample_ID))
        y[cbind(c(3L, 8L, 15L, 22L), c(1L, 5L, 9L, 12L))] <- NA
        list(design = design, mats = list(pos = y))
    })
    asTable <- function(m) {
        table <- tibble::as_tibble(as.data.frame(m, check.names = FALSE))
        table <- tibble::add_column(table, database_identifier = rownames(m), .before = 1L)
        tibble::add_column(table, name = rownames(m), .after = 1L)
    }
    for (omic in c("lipid", "metab")) for (stored in list(NULL, 3)) {
        info <- sprintf("%s, stored %s", omic, if (is.null(stored)) "none" else stored)
        args <- if (is.null(stored)) list() else list(ruvCancor = list(num_components_to_impute = stored))
        tables <- lapply(fixture$mats, asTable)
        object <- if (identical(omic, "lipid")) {
            methods::new("LipidomicsAssayData", lipid_data = tables, lipid_id_column = "database_identifier", annotation_id_column = "name",
                design_matrix = fixture$design, sample_id = "Sample_ID", group_id = "group", args = args)
        } else {
            methods::new("MetaboliteAssayData", metabolite_data = tables, metabolite_id_column = "database_identifier",
                annotation_id_column = "name", design_matrix = fixture$design, sample_id = "Sample_ID", group_id = "group", args = args)
        }
        seen <- list()
        testthat::local_mocked_bindings(
            ruvIIICCorrect = function(k, Y, M, toCorrect, potentialControls, ncomp) {
                seen[[length(seen) + 1L]] <<- ncomp
                matrix(1, nrow(Y), length(toCorrect), dimnames = list(rownames(Y), toCorrect))
            },
            .package = "MultiScholaR"
        )
        k301Quiet(ruvIII_C_Varying(object, ruv_grouping_variable = "group", ruv_number_k = list(pos = 1L),
            ctrl = list(pos = rownames(fixture$mats$pos))))
        expect_identical(unlist(seen), if (is.null(stored)) 2 else 3, info = info)
    }
})
