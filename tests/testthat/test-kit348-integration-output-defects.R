# KIT-348: the integration module's output defects found by the sepsis deep dive (E2 to E9). Each test names the
# defect it falls on; the end-to-end parts (the sample table in the saved bundle, the marked sample in the saved
# factor values, the model input files) are asserted in test-integration-record.R and test-integration-results.R.

kit348Texts <- function() integrationGuiTexts()

test_that("KIT-348 E3: warnings of MOFA2's preparation step are kept with the model's messages", {
    samples <- sprintf("S%d", 1:6)
    views <- list(a = matrix(stats::rnorm(24), 4, 6, dimnames = list(paste0("a", 1:4), samples)),
        b = matrix(stats::rnorm(18), 3, 6, dimnames = list(paste0("b", 1:3), samples)))
    factors <- matrix(stats::rnorm(12), 6, 2, dimnames = list(samples, c("Factor1", "Factor2")))
    fake <- list(
        create_mofa = function(views) list(views = views),
        get_default_data_options = function(object) list(scale_views = FALSE, center_groups = TRUE, use_float32 = FALSE),
        get_default_model_options = function(object) list(num_factors = 5L),
        get_default_training_options = function(object) list(seed = 1L, maxiter = 10L, convergence_mode = "fast", verbose = TRUE),
        prepare_mofa = function(object, ...) {
            warning("View a has 6 samples, fewer than MOFA2 recommends.  \n    Try to reduce the number of factors")
            object
        },
        run_mofa = function(object, outfile, save_data, use_basilisk) {
            writeBin(as.raw(1:3), outfile)
            list(training_stats = list(time = 1:3, elbo = c(-3, -2, -1)))
        },
        get_factors = function(model) list(factors),
        get_weights = function(model) list(),
        get_variance_explained = function(model) list(r2_per_factor = list(matrix(1, 2, 2, dimnames = list(c("Factor1", "Factor2"),
            c("a", "b")))), r2_total = list(c(a = 2, b = 2))))
    env <- new.env(parent = environment(integrationTrainMofa))
    env$`::` <- function(pkg, name) {
        pkg <- as.character(substitute(pkg))
        name <- as.character(substitute(name))
        if (identical(pkg, "MOFA2")) return(fake[[name]])
        if (identical(pkg, "methods") && identical(name, "slot")) return(function(object, name) object[[name]])
        getExportedValue(pkg, name)
    }
    env$integrationPinMathsLibrary <- function() NULL
    env$integrationMofaVersions <- function() list(MOFA2 = "stand-in")
    train <- integrationTrainMofa
    environment(train) <- env
    fit <- train(views, list(scale_views = TRUE, center_groups = TRUE, precision = "double", num_factors = 2L, seed = 1L,
        maxiter = 10L, convergence_mode = "fast", factors_only = FALSE))
    expect_true(any(grepl("fewer than MOFA2 recommends.  \n    Try", fit$messages, fixed = TRUE)))
    # It reaches the advisories (the record's and the report's notes) with its text in the sentence.
    advisories <- integrationModelAdvisories(list(messages = fit$messages), kit348Texts())
    expect_true(any(vapply(advisories, function(a) identical(a$kind, "other") && grepl("fewer than MOFA2 recommends", a$sentence,
        fixed = TRUE), logical(1))))
    # A1: the warning's own line break and spaces do not reach the sentence (one line in the tables and the report).
    sentence <- Filter(function(a) identical(a$kind, "other"), advisories)[[1L]]$sentence
    expect_false(grepl("[\n\t]|  ", sentence))
    expect_match(sentence, "recommends. Try to reduce", fixed = TRUE)
})

test_that("KIT-348 E7: the overall-level note names the data set, and not 'rather than biology' for a group factor", {
    samples <- sprintf("S%02d", 1:12)
    level <- as.numeric(1:12)
    a <- outer(seq_len(30) / 2, level, `+`)
    b <- outer(as.numeric(1:20), rep(c(1, -1, -1, 1), 3L), `+`)
    views <- lapply(list(rna = a, protein = b), function(m) { dimnames(m) <- list(sprintf("f%02d", seq_len(nrow(m))), samples); m })
    factors <- cbind(Factor1 = rep(c(1, -1), 6L), Factor2 = level)
    rownames(factors) <- samples
    warning <- integrationMofaOverallLevelWarning(views, factors, center = TRUE)
    found <- integrationOverallLevelDataSets(warning)
    expect_identical(found$factor, "Factor2")
    expect_identical(found$view, "rna")
    texts <- kit348Texts()
    message <- paste("WARNING: Factor(s) 1, 2 are strongly correlated with the average expression of features for at least",
        "one of your omics. Data sets over the limit: Factor 1 in RNA (absolute r 0.78); Factor 2 in protein (absolute r 0.95).")
    association <- data.frame(factor = c("Factor1", "Factor2"), r2_percent = c(97, 20), p_adjusted = c(0.001, 0.5),
        stringsAsFactors = FALSE)
    advisories <- integrationModelAdvisories(list(messages = message), texts, association)
    expect_identical(vapply(advisories, `[[`, "", "kind"), c("overall_level", "overall_level_group"))
    expect_match(advisories[[1L]]$sentence, "Factor2", fixed = TRUE)
    expect_match(advisories[[1L]]$sentence, "protein", fixed = TRUE)
    expect_match(advisories[[1L]]$sentence, "rather than biology", fixed = TRUE)
    expect_match(advisories[[2L]]$sentence, "Factor1", fixed = TRUE)
    expect_match(advisories[[2L]]$sentence, "RNA", fixed = TRUE)
    expect_false(grepl("rather than biology", advisories[[2L]]$sentence, fixed = TRUE))
    expect_match(advisories[[2L]]$sentence, "97% of its variation lies between the groups", fixed = TRUE)
    # A3 (VAL-849): the effect size decides, not the p-value: at 4 against 4 the smallest adjusted permutation p-value is
    # 0.14 and the factor is still group-associated; a small p with under half of the variation between groups is not.
    small <- data.frame(factor = c("Factor1", "Factor2"), r2_percent = c(96, 30), p_adjusted = c(0.14, 0.01),
        stringsAsFactors = FALSE)
    four <- integrationModelAdvisories(list(messages = message), texts, small)
    expect_identical(vapply(four, `[[`, "", "kind"), c("overall_level", "overall_level_group"))
    expect_match(four[[2L]]$sentence, "Factor1", fixed = TRUE)
    # Kruskal-Wallis (VAL-895): R-squared on the values is the effect size, as under every test; the rank-based share
    # (epsilon_squared_percent) never gates; no p-value (not tested) changes nothing.
    kruskal <- data.frame(factor = c("Factor1", "Factor2"), r2_percent = c(88, 10), epsilon_squared_percent = c(10, 99),
        p_adjusted = NA_real_, stringsAsFactors = FALSE)
    expect_identical(vapply(integrationModelAdvisories(list(messages = message), texts, kruskal), `[[`, "", "kind"),
        c("overall_level", "overall_level_group"))
    # Without the association (the group test not run) the earlier advice stands, with the data set named.
    plain <- integrationModelAdvisories(list(messages = message), texts)
    expect_identical(vapply(plain, `[[`, "", "kind"), "overall_level")
    expect_match(plain[[1L]]$sentence, "RNA", fixed = TRUE)
})

test_that("KIT-348 E5: a sample lacking a data set is marked and each factor says how much rests on what it lacks", {
    samples <- data.frame(biological_sample = c("RPMI_5", "RPMI_6"), views_present = c(2L, 1L),
        rna_runs = c("50858", ""), protein_runs = c("p1", "p2"), stringsAsFactors = FALSE)
    missing <- integrationMissingViews(samples, c("RPMI_6", "RPMI_5"), c("rna", "protein"))
    expect_identical(missing, list(RPMI_6 = "rna", RPMI_5 = character()))
    variance <- data.frame(factor = rep(c("Factor1", "Factor4"), each = 2L), view = rep(c("rna", "protein"), 2L),
        r2_percent = c(10, 30, 47, 3), stringsAsFactors = FALSE)
    lacking <- integrationLackingShares(missing, variance, c("Factor1", "Factor4"))
    expect_identical(lacking$samples_lacking, c(1L, 1L))
    expect_equal(lacking$share_lacking_percent, c(25, 94))
    values <- data.frame(biological_sample = c("RPMI_5", "RPMI_6"), group = "RPMI", views_missing = c("", "rna"),
        Factor1 = c(1, 2), stringsAsFactors = FALSE)
    expect_identical(integrationLacksView(values), c(FALSE, TRUE))
    results <- list(shown = "Factor1", factor_values = values)
    plot <- integrationPlotFactorsByGroup(results, kit348Texts())
    expect_false(is.null(plot$layers[[2L]]$mapping$shape))
    association <- data.frame(factor = "Factor1", samples = 2L, groups = 1L, test = "anova", r2_percent = 1, f_statistic = 1,
        df_group = 1L, df_residual = 1L, epsilon_squared_percent = NA_real_, h_statistic = NA_real_, p_value = 0.5,
        p_adjusted = 0.5, adjusted_over = 1L, status = "tested", samples_lacking = 1L, share_lacking_percent = 25,
        stringsAsFactors = FALSE)
    table <- integrationResultsAssociationTable(list(association = association, parameters = list(association_test = "anova")),
        kit348Texts())
    expect_true(all(unname(kit348Texts()[c("col_samples_lacking", "col_share_lacking")]) %in% names(table)))
    expect_identical(table[[kit348Texts()[["col_share_lacking"]]]], "25")
})

test_that("KIT-348 E6: proteins are named by gene, and display names are unique across and within data sets", {
    features <- data.frame(feature_id = c("P1", "P2", "P3"), display_name = c("P1", "P2", "P3"),
        reference_gene = c("dnaK", NA, ""), stringsAsFactors = FALSE)
    expect_identical(integrationFeatureDisplay(features, c("P3", "P1", "P2")), c("P3", "dnaK", "P2"))
    features$product <- c("chaperone", "x", "y")
    expect_identical(integrationFeatureDisplay(features, "P1"), "dnaK (chaperone)")
    expect_identical(integrationFeatureDisplay(NULL, c("a", "b")), c("a", "b"))
    names <- c("cholesterol", "cholesterol", "unknown", "unknown", "taurine")
    view <- c("gc", "lc", "gc", "gc", "lc")
    unique_names <- integrationUniqueDisplay(names, view, c("g1", "l1", "g2", "g3", "l2"))
    expect_identical(unique_names, c("cholesterol [gc]", "cholesterol [lc]", "unknown (g2)", "unknown (g3)", "taurine"))
    expect_false(anyDuplicated(unique_names) > 0L)
})

test_that("KIT-348 E4: agreement across identical seeds is not presented as stability", {
    texts <- kit348Texts()
    same <- data.frame(factor = c("Factor1", "Factor2"), agreement_lowest = c(1, 1), agreement_median = c(1, 1))
    expect_match(integrationStabilityStatement(same, texts), "identical model", fixed = TRUE)
    expect_match(integrationStabilityStatement(same, texts), "not a measure of how stable", fixed = TRUE)
    differs <- same
    differs$agreement_lowest <- c(0.99, 0.4)
    expect_match(integrationStabilityStatement(differs, texts), "does not show that a factor is supported", fixed = TRUE)
    expect_false(grepl("found whatever the seed", texts[["stability_intro"]], fixed = TRUE))
    expect_false(grepl("How stable each factor is", texts[["stability_heading"]], fixed = TRUE))
})

test_that("KIT-348 E2: the run behind each biological sample in each omic is listed from the record", {
    block <- list(complete = TRUE,
        inputs = list(list(omic = "proteomics", views_in_model = "proteomics"),
            list(omic = "transcriptomics", views_in_model = "transcriptomics")),
        matching = list(samples = data.frame(biological_sample = c("RPMI_1", "RPMI_2", "RPMI_3"),
            proteomics_runs = c("p1", "p2", "p3"), transcriptomics_runs = c("50858", "51033;51033b", ""), stringsAsFactors = FALSE)))
    record <- list(analyses = stats::setNames(list(list(integration = block)), INTEGRATION_MODEL_OPERATION))
    match <- integrationRecordRunMatch(record)
    expect_identical(names(match), c("omic", "run", "biological_sample"))
    expect_identical(match$run, c("p1", "p2", "p3", "50858", "51033", "51033b"))
    expect_identical(match$biological_sample, c("RPMI_1", "RPMI_2", "RPMI_3", "RPMI_1", "RPMI_2", "RPMI_2"))
    expect_identical(nrow(integrationRecordRunMatch(list(analyses = list()))), 0L)
    texts <- integrationRecordTexts()
    expect_true(all(c("section_run_match", "run_match_intro", "col_run", "col_biological_sample") %in% names(texts)))
    expect_match(paste(readLines(system.file("reports", "integration", "integration_report.rmd", package = "MultiScholaR")),
        collapse = "\n"), "integrationRecordRunMatch", fixed = TRUE)
})

test_that("KIT-348 E8: the report says the factors' shares do not add up and that scale_views changes nothing here", {
    texts <- kit348Texts()
    expect_match(texts[["variance_not_additive"]], "do not add up to the total", fixed = TRUE)
    expect_match(texts[["help_scale_views"]], "almost no difference when each feature is scaled", fixed = TRUE)
    expect_match(integrationRecordTexts()[["methods_scale_views_no_effect"]], "almost no difference", fixed = TRUE)
    report <- paste(readLines(system.file("reports", "integration", "integration_report.rmd", package = "MultiScholaR")), collapse = "\n")
    expect_match(report, "variance_not_additive", fixed = TRUE)
})

test_that("KIT-348 E9: an integration project does not create the three summary folders nothing fills", {
    config <- getSetupDirectoriesOmicConfig("integration")
    expect_identical(config$results_summary_subdirs, "Study_report")
    expect_identical(getSetupDirectoriesOmicConfig("proteomics")$results_summary_subdirs,
        c("QC_figures", "Publication_figures", "Publication_tables", "Study_report"))
})

test_that("KIT-348 A2: a project saved before KIT-348 is compared on its recorded columns, without display names", {
    old_values <- data.frame(factor = "Factor1", view = "proteomics", rank = 1L, feature_id = "P1", display_name = "P1",
        value = 1.5, stringsAsFactors = FALSE)
    old_map <- data.frame(biological_sample = c("a", "b"), group = c("x", "y"), map_1 = c(0.1, 0.2), map_2 = c(0.3, 0.4),
        stringsAsFactors = FALSE)
    new_values <- old_values
    new_values$display_name <- "dnaK"
    new_map <- data.frame(biological_sample = old_map$biological_sample, group = old_map$group, views_missing = c("", "rna"),
        map_1 = old_map$map_1, map_2 = old_map$map_2, stringsAsFactors = FALSE)
    results <- list(feature_values = new_values, maps = list(umap = list(coordinates = new_map)))
    compared <- integrationCompareOutputs(list(feature_values = old_values, map_umap = old_map), results)
    expect_true(compared$equal)
    # A number that moved is still reported.
    moved <- results
    moved$feature_values$value <- 2
    expect_false(integrationCompareOutputs(list(feature_values = old_values, map_umap = old_map), moved)$equal)
})
