# KIT-331 (VAL-810) Parts A and C: the residual degrees of freedom of the differential model, recorded for all four omics
# and stated in the report. Synthetic data only. The new code never stops a fit; a model with no residual degree of
# freedom reports the fold changes and tests nothing (T4, VAL-814).

# the record's terms as a table (the record holds plain row lists)
kit331Terms <- function(record) daResidualDfEntries(list(da_residual_df = record))[[1L]]$terms

kit331Quiet <- function(expr) {
    con <- file(nullfile(), "w")
    sink(con)
    sink(con, type = "message")
    on.exit({
        sink(type = "message")
        sink()
        close(con)
    })
    suppressWarnings(suppressMessages(expr))
}

# The sepsis layout in synthetic form: 12 samples, 2 groups of 6, 6 batch levels (each holds one sample of each group), 4 factors.
kit331Layout <- function(seed = 331L) {
    set.seed(seed)
    design <- data.frame(Run = sprintf("S%02d", 1:12), group = rep(c("RPMI", "Sera"), each = 6L),
        batch = rep(sprintf("d%d", 1:6), 2L), stringsAsFactors = FALSE)
    for (j in 1:4) design[[paste0("W", j)]] <- stats::rnorm(12)
    rownames(design) <- design$Run
    design
}
kit331Formula <- "~ 0 + group + W1 + W2 + W3 + W4 + batch"

test_that("T1 the sepsis layout: 12 samples, 11 parameters itemised 2 / 4 / 5 / 0, 1 residual df, level low", {
    record <- daModelResidualDf(kit331Layout(), kit331Formula, "group", "batch")
    expect_identical(record$status, "ok")
    expect_identical(c(record$samples, record$parameters, record$residual_df, record$removed_k), c(12L, 11L, 1L, 0L))
    expect_identical(record$level, "low")
    expect_identical(record$threshold, 4L)
    by_role <- tapply(kit331Terms(record)$parameters, kit331Terms(record)$role, sum)
    expect_identical(as.integer(by_role[c("groups", "ruv_factors", "batch")]), c(2L, 4L, 5L))
    expect_false("other" %in% names(by_role))
    expect_identical(sum(kit331Terms(record)$parameters), record$parameters)
    expect_identical(record$redundant_columns, character())
    # the planned count with k = 4 equals the exact one on the same design, and says it is planned
    planned <- daModelResidualDfPlanned(kit331Layout(), "~ 0 + group + batch", 4L, "group", "batch")
    expect_true(planned$planned)
    expect_identical(c(planned$samples, planned$parameters, planned$residual_df), c(12L, 11L, 1L))
    expect_false(planned$saturated)
    # above the samples the planned value is what was requested, not a rank capped at the samples
    saturated <- daModelResidualDfPlanned(kit331Layout(), "~ 0 + group + batch", 8L, "group", "batch")
    expect_true(saturated$saturated)
    expect_identical(saturated$parameters, 15L)
    expect_identical(saturated$residual_df, -3L)
})

test_that("T1 the legacy route's removed factors leave the df, an aliased column is reported once, other terms are named, an absent term is not computable", {
    design <- kit331Layout()
    plain <- daModelResidualDf(design, "~ 0 + group", "group")
    legacy <- daModelResidualDf(design, "~ 0 + group", "group", removed_k = 2L)
    expect_identical(c(plain$residual_df, legacy$residual_df, legacy$removed_k), c(10L, 8L, 2L))
    design$z <- as.numeric(design$group == "RPMI")
    aliased <- daModelResidualDf(design, "~ 0 + group + z", "group")
    expect_identical(aliased$parameters, 2L)
    expect_identical(aliased$redundant_columns, "z")
    expect_identical(kit331Terms(aliased)$parameters[kit331Terms(aliased)$term == "z"], 0L)
    design$age <- stats::rnorm(12)
    other <- daModelResidualDf(design, "~ 0 + group + age", "group")
    expect_identical(kit331Terms(other)$term[kit331Terms(other)$role == "other"], "age")
    expect_identical(other$residual_df, 9L)
    missing <- daModelResidualDf(design, "~ 0 + group + not_a_column", "group")
    expect_identical(missing$status, "not_computable")
    expect_true(nzchar(missing$reason))
    expect_null(missing$residual_df)
})

test_that("T2 the boundary: 3 left is low, 4 left is ok, 0 and below is none; the range is computed from qchisq", {
    expect_identical(vapply(c(3, 4, 0, -2), daResidualDfLevel, ""), c("low", "ok", "none", "none"))
    expect_identical(DA_RESIDUAL_DF_WARN_BELOW, 4L)
    for (df in c(1, 3, 4)) expect_equal(daResidualDfRange(df), df / stats::qchisq(c(0.975, 0.025), df))
    expect_equal(round(daResidualDfRange(3), 2), c(0.32, 13.9))
    expect_equal(round(daResidualDfRange(4), 2), c(0.36, 8.26))
    expect_null(daResidualDfRange(0))
    design <- data.frame(group = c("a", "a", "b"), row.names = c("x", "y", "z"))
    three <- daModelResidualDf(data.frame(group = rep(c("a", "b"), c(3, 2)), row.names = letters[1:5]), "~ 0 + group", "group")
    expect_identical(c(three$residual_df, three$level), c("3", "low"))
    expect_equal(c(three$range_low, three$range_high), 3 / stats::qchisq(c(0.975, 0.025), 3))
    four <- daModelResidualDf(data.frame(group = rep(c("a", "b"), c(3, 3)), row.names = letters[1:6]), "~ 0 + group", "group")
    expect_identical(c(four$residual_df, four$level), c("4", "ok"))
    zero <- daModelResidualDf(data.frame(group = c("a", "b"), row.names = c("x", "y")), "~ 0 + group", "group")
    expect_identical(c(zero$residual_df, zero$level), c("0", "none"))
    expect_null(zero$range_low)
    below <- daModelResidualDf(design, "~ 0 + group", "group", removed_k = 2L)
    expect_identical(c(below$residual_df, below$level), c("-1", "none"))
})

# ---- T3 records per route

kit331ClassicFixture <- function(seed = 20261208L, proteins = 120L, per_group = 6L) {
    set.seed(seed)
    groups <- rep(c("control", "treated"), each = per_group)
    n_samples <- length(groups)
    x <- matrix(stats::rnorm(proteins, 22, 2), proteins, n_samples) +
        outer(c(rep(1, 20), rep(0, proteins - 20)), as.numeric(groups == "treated")) +
        matrix(stats::rnorm(proteins * n_samples, 0, 0.4), proteins, n_samples)
    dimnames(x) <- list(sprintf("PG_%05d", seq_len(proteins)), sprintf("run_%03d", seq_len(n_samples)))
    design <- data.frame(Run = colnames(x), group = groups, replicates = seq_len(n_samples),
        tech_rep_group = paste0("u", seq_len(n_samples)), batch = rep(c("b1", "b2"), length.out = n_samples),
        stringsAsFactors = FALSE)
    rownames(design) <- design$Run
    list(x = x, design = design)
}
kit331ProteinObject <- function(fixture, design = fixture$design, args = list(globalParameters = list(workflow_type = "LFQ"))) {
    quant <- as.data.frame(c(list(Protein.Group = rownames(fixture$x)), as.data.frame(fixture$x)), check.names = FALSE,
        stringsAsFactors = FALSE)
    methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
        protein_id_table = data.frame(Protein.Group = rownames(fixture$x), stringsAsFactors = FALSE), design_matrix = design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group", args = args)
}
kit331ProteinDa <- function(object, formula = "~ 0 + group") {
    result <- NULL
    utils::capture.output(result <- suppressWarnings(suppressMessages(differentialAbundanceAnalysis(object,
        contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
        formula_string = formula, da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
        args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))))
    result
}
# the route's own fit: limma's residual df of the same matrix on complete data
kit331RouteDf <- function(x, design, formula) max(limma::lmFit(x, stats::model.matrix(stats::as.formula(formula), design))$df.residual)

test_that("T3 classic proteomics, factors in the model with the batch: the record equals the route's fit, itemised groups 2, factors 1, batch 1", {
    fixture <- kit331ClassicFixture()
    normalised <- kit331ProteinObject(fixture)
    factors <- suppressMessages(computeProtRuvModelFactors(normalised, ruv_k = 1L, ruv_k_rule = "user",
        ruv_grouping_variable = "group", ruv_batch_column = "batch"))
    corrected <- suppressMessages(ruvIII_C_Varying(protRuvGroupReplicateObject(normalised), ruv_grouping_variable = "group",
        ruv_number_k = factors$k, ctrl = factors$controls))
    state <- attachProtRuvModelFactors(corrected, normalised, factors)
    result <- kit331ProteinDa(state)
    record <- result$da_model$da_residual_df
    expect_identical(record$status, "ok")
    expect_identical(record$samples, 12L)
    expect_identical(record$parameters, 4L)
    expect_identical(record$residual_df, 8L)
    expect_identical(record$residual_df, as.integer(kit331RouteDf(fixture$x, state@design_matrix, "~ 0 + group + W1 + batch")))
    by_role <- tapply(kit331Terms(record)$parameters, kit331Terms(record)$role, sum)
    expect_identical(as.integer(by_role[c("groups", "ruv_factors", "batch")]), c(2L, 1L, 1L))
    expect_identical(sum(kit331Terms(record)$parameters), record$parameters)
    expect_identical(record$level, "ok")
    expect_identical(record$batch_tracking$k, 1L)
    expect_length(record$batch_tracking$associations, 1L)
    expect_equal(record$batch_tracking$level, 0.95)
})

test_that("T3 classic proteomics, batch alone and legacy: the legacy route's removed k is taken from the df, the others have none", {
    fixture <- kit331ClassicFixture()
    declared <- declareProtRuvNoFactors(kit331ProteinObject(fixture), list(ruv_design = "batch_in_model", ruv_batch_column = "batch"))
    alone <- kit331ProteinDa(declared)$da_model$da_residual_df
    expect_identical(c(alone$parameters, alone$residual_df, alone$removed_k), c(3L, 9L, 0L))
    expect_null(alone$batch_tracking)
    legacy_args <- list(globalParameters = list(workflow_type = "LFQ"), ruv_correction_applied = list(k = 2L, grouping = "group"))
    legacy <- kit331ProteinDa(kit331ProteinObject(fixture, args = legacy_args))$da_model$da_residual_df
    expect_identical(c(legacy$parameters, legacy$removed_k, legacy$residual_df), c(2L, 2L, 8L))
    expect_identical(legacy$residual_df, as.integer(kit331RouteDf(fixture$x, fixture$design, "~ 0 + group") - 2L))
    plain <- kit331ProteinDa(kit331ProteinObject(fixture))$da_model$da_residual_df
    expect_identical(c(plain$removed_k, plain$residual_df), c(0L, 10L))
})

kit331LimpaObject <- function(fixture, args) {
    ids <- rownames(fixture$x)
    nobs <- matrix(2L, nrow(fixture$x), ncol(fixture$x), dimnames = dimnames(fixture$x))
    elist <- methods::new("EList", list(E = fixture$x,
        genes = data.frame(NPrec = rep(2L, length(ids)), PropObs = rep(1, length(ids)), row.names = ids),
        other = list(standard.error = matrix(0.2, nrow(fixture$x), ncol(fixture$x), dimnames = dimnames(fixture$x)), n.observations = nobs)))
    object <- kit331ProteinObject(fixture, args = c(list(limpa_dpc_quant_results = list(quantified_elist = elist,
        standard_errors = elist$other$standard.error, n_observations = nobs)), args))
    object
}

test_that("T3 limpa dpcDE with the batch, and limpa's correction mode with its removed k: records equal the route's fit", {
    skip_if_not_installed("limpa")
    testthat::local_mocked_bindings(dpcDE = function(y, design, plot = TRUE, ...) limma::lmFit(y$E, design), .package = "limpa")
    fixture <- kit331ClassicFixture(proteins = 60L)
    batched <- kit331LimpaObject(fixture, list(ruvCovariates = list(k = 0L, ruv_mode = "none", ruv_k_rule = NA_character_,
        ruv_batch_column = "batch")))
    record <- kit331ProteinDa(batched)$da_model$da_residual_df
    expect_identical(c(record$samples, record$parameters, record$residual_df), c(12L, 3L, 9L))
    expect_identical(record$residual_df, as.integer(kit331RouteDf(fixture$x, fixture$design, "~ 0 + group + batch")))
    expect_identical(sum(kit331Terms(record)$parameters[kit331Terms(record)$role == "batch"]), 1L)
    correction <- kit331LimpaObject(fixture, list(ruvCovariates = list(k = 2L, ruv_mode = "correction",
        ruv_grouping_variable = "group")))
    removed <- kit331ProteinDa(correction)$da_model$da_residual_df
    expect_identical(c(removed$removed_k, removed$residual_df), c(2L, 8L))
    expect_identical(removed$residual_df, as.integer(kit331RouteDf(fixture$x, fixture$design, "~ 0 + group") - 2L))
})

test_that("T3 an omics fit's own matrix: rows the fit dropped are not counted, an aliased column is named, technical replicates give the unit count", {
    fixture <- omicsDaContrastsFixture("lipid")
    data <- as.matrix(fixture@lipid_data$pos[, fixture@design_matrix$Run])
    design <- fixture@design_matrix
    count <- function(fit, formula, ...) omicsDaResidualDfRecord(fit, design, formula, "Run", "group", ...)
    base <- kit331Quiet(fitLipidDaAssayModel(data, design, "~ 0 + group", "Run"))
    record <- count(base, "~ 0 + group")
    expect_identical(c(record$samples, record$parameters, record$residual_df), c(12L, 3L, 9L))
    expect_identical(record$residual_df, as.integer(max(base$df.residual)))
    # a design row absent from the data: the fit's own matrix has 11 rows
    absent <- kit331Quiet(fitLipidDaAssayModel(data[, -12L], design, "~ 0 + group", "Run"))
    expect_identical(count(absent, "~ 0 + group")$samples, 11L)
    expect_identical(count(absent, "~ 0 + group")$residual_df, as.integer(max(absent$df.residual)))
    # an NA in a formula variable: model.frame drops the row
    with_na <- design
    with_na$batch[3L] <- NA
    dropped <- kit331Quiet(fitLipidDaAssayModel(data, with_na, "~ 0 + group + batch", "Run"))
    dropped_record <- omicsDaResidualDfRecord(dropped, with_na, "~ 0 + group + batch", "Run", "group")
    expect_identical(c(dropped_record$samples, dropped_record$residual_df), c(11L, as.integer(max(dropped$df.residual))))
    expect_identical(kit331Terms(dropped_record)$term[kit331Terms(dropped_record)$role == "other"], "batch")
    # an aliased covariate
    design$z <- as.numeric(design$group == "A")
    aliased <- kit331Quiet(fitLipidDaAssayModel(data, design, "~ 0 + group + z", "Run"))
    aliased_record <- omicsDaResidualDfRecord(aliased, design, "~ 0 + group + z", "Run", "group")
    expect_identical(aliased_record$redundant_columns, "z")
    expect_identical(aliased_record$parameters, 3L)
    # technical replicates: 12 injections of 6 biological units, the units carry the test
    design$tech <- rep(paste0("u", 1:6), each = 2L)
    design$group <- rep(c("A", "B", "C"), each = 4L)
    # KIT-434: a unit effect keeps the consensus correlation well above 0.05, so the fit stays blocked (the units carry the test)
    set.seed(4341L)
    data <- data + matrix(stats::rnorm(nrow(data) * 6L, sd = 2), nrow = nrow(data))[, rep(1:6, each = 2L)]
    tech <- kit331Quiet(fitLipidDaAssayModel(data, design, "~ 0 + group", "Run", group_id = "group", technical_replicate_id = "tech"))
    tech_record <- omicsDaResidualDfRecord(tech, design, "~ 0 + group", "Run", "group", "tech")
    expect_identical(c(tech_record$residual_df, tech_record$units, tech_record$residual_df_units), c(9L, 6L, 3L))
    expect_identical(tech_record$level, "low")
})

test_that("T3 lipidomics and metabolomics through the shared kernel: one record per assay, with the batch as another term, formula covariate named", {
    for (omic in c("lipid", "metab")) {
        object <- omicsDaContrastsFixture(omic)
        owner <- omicsTestOwner(object, "da_input", env = environment())
        manager <- owner$state_manager
        wrapper <- if (identical(omic, "lipid")) runLipidReferenceDaAnalysis else runMetabReferenceDaAnalysis
        contrasts <- omicsDaContrastsTable()
        contrasts$full_format <- paste0(contrasts$friendly_names, "=", contrasts$contrasts)
        out <- kit331Quiet(utils::capture.output(run <- wrapper(manager, getWorkflowStateReference(manager),
            list(formula_string = "~ 0 + group + batch", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), contrasts)))
        records <- run$manifest$model$da_residual_df
        expect_identical(names(records), c("pos", "neg"), info = omic)
        for (assay in names(records)) {
            expect_identical(c(records[[assay]]$samples, records[[assay]]$parameters, records[[assay]]$residual_df),
                c(12L, 4L, 8L), info = paste(omic, assay))
            expect_identical(kit331Terms(records[[assay]])$term[kit331Terms(records[[assay]])$role == "other"], "batch", info = omic)
            expect_identical(sum(kit331Terms(records[[assay]])$parameters), 4L, info = omic)
        }
    }
})

test_that("T3 transcriptomics: the edgeR fit's own matrix, W_ factors and the batch", {
    skip_if_not_installed("edgeR")
    set.seed(3311L)
    n <- 12L
    counts <- matrix(stats::rnbinom(150L * n, mu = 200, size = 20), 150L, n,
        dimnames = list(sprintf("G%04d", 1:150), sprintf("run_%03d", seq_len(n))))
    pdata <- data.frame(Run = colnames(counts), group = factor(rep(c("control", "treated"), each = 6L)),
        batch = rep(c("b1", "b2", "b3"), 4L), W_1 = stats::rnorm(n), stringsAsFactors = FALSE)
    rownames(pdata) <- pdata$Run
    formula <- "~ 0 + group + W_1 + batch"
    fit <- kit331Quiet(trxDaFit(counts, pdata, formula))
    record <- omicsDaResidualDfRecord(fit, pdata, formula, "Run", "group", batch_column = "batch")
    expect_identical(c(record$samples, record$parameters, record$residual_df), c(12L, 5L, 7L))
    expect_identical(record$residual_df, as.integer(max(fit$df.residual)))
    by_role <- tapply(kit331Terms(record)$parameters, kit331Terms(record)$role, sum)
    expect_identical(as.integer(by_role[c("groups", "ruv_factors", "batch")]), c(2L, 1L, 2L))
    expect_identical(record$batch_tracking$k, 1L)
})

test_that("T3 the batch tracking equals ruvFactorGroupAssociations on the fitted factors and the reference at level 1 - 0.05 / k", {
    design <- kit331Layout()
    record <- daModelResidualDf(design, kit331Formula, "group", "batch")
    tracking <- record$batch_tracking
    expect_equal(tracking$associations, unname(ruvFactorGroupAssociations(design[, paste0("W", 1:4)], design$batch)))
    expect_equal(tracking$level, 1 - 0.05 / 4)
    expect_equal(tracking$reference, ruvDesignCorrelationReference(design$batch, 1L, level = 1 - 0.05 / 4))
    expect_identical(tracking$k, 4L)
    expect_identical(tracking$largest_factor, which.max(tracking$associations))
    # no factors, or a batch outside the model: no tracking
    expect_null(daModelResidualDf(design, "~ 0 + group + batch", "group", "batch")$batch_tracking)
    expect_null(daModelResidualDf(design, "~ 0 + group + W1", "group", "batch")$batch_tracking)
})

# ---- T8 report and record

kit331Texts <- function(features = "proteins") omicGuiRuvTexts(features)

test_that("T8 the report text is the same on the built record and on the record read back from JSON, per level", {
    design <- kit331Layout()
    cases <- list(low = daModelResidualDf(design, kit331Formula, "group", "batch"),
        ok = daModelResidualDf(design, "~ 0 + group", "group"),
        none = daModelResidualDf(design[c(1L, 7L), ], "~ 0 + group", "group"))
    for (level in names(cases)) {
        model <- list(model = "dpcDE", da_residual_df = cases[[level]])
        path <- withr::local_tempfile(fileext = ".json")
        jsonlite::write_json(list(analyses = list(differential_abundance = list(model = model))), path, auto_unbox = TRUE,
            digits = I(17), null = "null", na = "null", pretty = TRUE)
        read_back <- jsonlite::read_json(path, simplifyVector = FALSE)$analyses$differential_abundance$model
        built <- daResidualDfReportText(model, kit331Texts(), "proteins")
        expect_identical(daResidualDfReportText(read_back, kit331Texts(), "proteins"), built, info = level)
        expect_true(grepl("^Residual degrees of freedom of the differential model: ", built), info = level)
    }
    low <- daResidualDfReportText(list(da_residual_df = cases$low), kit331Texts(), "proteins")
    expect_match(low, "Residual degrees of freedom of the differential model: 1. 12 samples, minus 11 fitted values: 2 for the groups, 4 for the unwanted-variation factors, 5 for batch, 0 for other terms.", fixed = TRUE)
    expect_match(low, "Only 1 residual degree of freedom is left. The variance of each protein is then poorly known: with 1 the true variance can lie anywhere from 0.20 to 1,018 times the estimate (95 % range)", fixed = TRUE)
    expect_match(daResidualDfReportText(list(da_residual_df = cases$none), kit331Texts(), "proteins"),
        "The model fits 2 values to 2 samples, so nothing is left to estimate the spread of the data. The fold changes are reported and no test is run for this model.", fixed = TRUE)
    expect_false(grepl("Only", daResidualDfReportText(list(da_residual_df = cases$ok), kit331Texts(), "proteins")))
    expect_identical(daResidualDfReportText(list(model = "limma"), kit331Texts(), "proteins"), "")
    # the words are the same for two different values of one level, with the numbers masked
    plural <- function(rows) daResidualDfReportText(list(da_residual_df = daModelResidualDf(kit331Layout()[rows, ],
        "~ 0 + group + W1 + W2", "group")), kit331Texts(), "proteins")
    mask <- \(x) gsub("[0-9][0-9,.]*", "#", x)
    expect_match(plural(1:7), "Only 3 residual degrees of freedom are left", fixed = TRUE)
    expect_match(plural(c(1:5, 7L)), "Only 2 residual degrees of freedom are left", fixed = TRUE)
    expect_identical(mask(plural(1:7)), mask(plural(c(1:5, 7L))))
    # one block per assay for the omics with an entry per assay
    per_assay <- daResidualDfReportText(list(da_residual_df = list(pos = cases$low, neg = cases$ok)), kit331Texts("lipids"), "lipids")
    expect_match(per_assay, "^pos: Residual degrees of freedom.*\n\nneg: Residual degrees of freedom")
    expect_match(daResidualDfReportText(list(da_residual_df = daResidualDfNotComputable("a term is absent")), kit331Texts(), "proteins"),
        "could not be counted for this model (a term is absent)", fixed = TRUE)
})

test_that("T8 technical replicates: both numbers are shown and the smaller one decides the level", {
    record <- list(status = "ok", samples = 12L, parameters = 3L, removed_k = 0L, residual_df = 9L, residual_df_units = 3L, units = 6L,
        terms = list(list(role = "groups", term = "group", parameters = 3L)), level = "low", threshold = 4L)
    text <- daResidualDfReportText(list(da_residual_df = record), kit331Texts(), "proteins")
    expect_match(text, "With technical replicates the test is carried by 6 biological units, so the residual degrees of freedom counted between them are 3.", fixed = TRUE)
    expect_match(text, "Only 3 residual degrees of freedom are left.", fixed = TRUE)
})

test_that("T8 each report template makes one call to the shared paragraph and places it in the DA text", {
    templates <- c("proteomics/DIANN_limpa_report.rmd", "proteomics/DIANN_report.rmd", "proteomics/LFQ_report.rmd",
        "proteomics/TMT_report.rmd", "lipidomics/lipidomics_report.rmd", "metabolomics/metabolomics_report.rmd",
        "transcriptomics/transcriptomics_report.rmd")
    for (template in templates) {
        path <- system.file("reports", template, package = "MultiScholaR")
        skip_if(!nzchar(path), "report templates are not installed")
        lines <- readLines(path, warn = FALSE)
        expect_identical(sum(grepl("MultiScholaR:::daResidualDfReportParagraph", lines, fixed = TRUE)), 1L, info = template)
        if (!grepl("transcriptomics", template)) expect_true(any(grepl("{residual_df_text}", lines, fixed = TRUE)), info = template)
    }
})

test_that("T8 the paragraph is read from the analysis record beside the report, and a record without the field gives none", {
    dir <- withr::local_tempdir()
    expect_identical(daResidualDfReportParagraph(dir, "proteins"), "")
    model <- list(model = "dpcDE")
    write_record <- function(model) jsonlite::write_json(list(analyses = list(differential_abundance = list(model = model))),
        file.path(dir, "analysis_record.json"), auto_unbox = TRUE, digits = I(17), null = "null", na = "null")
    write_record(model)
    expect_identical(daResidualDfReportParagraph(dir, "proteins"), "")
    write_record(c(model, list(da_residual_df = daModelResidualDf(kit331Layout(), kit331Formula, "group", "batch"))))
    expect_match(daResidualDfReportParagraph(dir, "proteins"), "^\n\nResidual degrees of freedom of the differential model: 1\\.")
    expect_identical(daResidualDfReportParagraph(NULL, "proteins"), "")
})

test_that("G the new code is read by no pre-selection, availability rule or refusal", {
    for (name in c("omicNormRuvAvailabilityKey", "omicNormRuvMarkTable", "refuseNoBiologicalReplication")) {
        body <- paste(deparse(get(name, envir = asNamespace("MultiScholaR"))), collapse = "\n")
        expect_false(grepl("residual_df|ResidualDf", body), info = name)
    }
    expect_identical(DA_RESIDUAL_DF_WARN_BELOW, 4L)
})

test_that("T4 no residual degree of freedom: fold changes kept, statistics missing, in the lipid and metabolite kernels (VAL-814)", {
    skip_if_not_installed("limma")
    set.seed(3314L)
    data <- matrix(stats::rnorm(12), nrow = 6L, dimnames = list(sprintf("f%d", 1:6), c("S1", "S2")))
    design <- data.frame(Run = c("S1", "S2"), group = c("A", "B"), stringsAsFactors = FALSE)
    fits <- list(lipid = fitLipidDaAssayModel(data, design, "~ 0 + group", "Run"), metabolite = fitMetabDaAssayModel(data, design, "~ 0 + group", "Run"))
    expect_true(daFitHasNoResidualDf(fits$lipid))
    for (treat in list(NA, 0.5)) {
        applied <- list(lipid = kit331Quiet(applyLipidDaContrasts(fits$lipid, "groupB-groupA", treat)),
            metabolite = kit331Quiet(applyMetabDaContrasts(fits$metabolite, "groupB-groupA", treat)))
        for (name in names(applied)) {
            table <- applied[[name]]$results[["groupB-groupA"]]
            expect_identical(nrow(table), 6L, info = name)
            expect_equal(table$logFC, unname(data[rownames(table), "S2"] - data[rownames(table), "S1"]), info = name)
            expect_false(anyNA(table$AveExpr), info = name)
            expect_true(all(is.na(table$P.Value)), info = name)
            expect_true(all(is.na(table$fdr_qvalue)) && all(is.na(table$fdr_value_bh)), info = name)
        }
    }
    record <- omicsDaResidualDfRecord(fits$lipid, design, "~ 0 + group", "Run")
    expect_identical(record$level, "none")
    # a design with a degree of freedom left is tested as before (guard)
    more <- matrix(stats::rnorm(36), nrow = 6L, dimnames = list(sprintf("f%d", 1:6), sprintf("S%d", 1:6)))
    more_design <- data.frame(Run = colnames(more), group = rep(c("A", "B"), each = 3L), stringsAsFactors = FALSE)
    fit <- fitLipidDaAssayModel(more, more_design, "~ 0 + group", "Run")
    expect_false(daFitHasNoResidualDf(fit))
    expect_false(anyNA(kit331Quiet(applyLipidDaContrasts(fit, "groupB-groupA"))$results[["groupB-groupA"]]$P.Value))
})

test_that("T4 transcriptomics: a model with no residual degree of freedom keeps the log2 fold changes, tests nothing (VAL-814)", {
    skip_if_not_installed("edgeR")
    set.seed(3315L)
    counts <- matrix(stats::rpois(120L, 50), nrow = 30L, dimnames = list(sprintf("g%02d", 1:30), sprintf("S%d", 1:4)))
    pdata <- data.frame(group = c("A", "A", "B", "B"), W_1 = c(-1, 1, -1, 1), W_2 = c(1, 1, -1, -2), row.names = colnames(counts))
    fit <- kit331Quiet(trxDaFit(counts, pdata, "~ 0 + group + W_1 + W_2"))
    expect_true(isTRUE(fit$no_test))
    applied <- trxDaApply(fit, "BvsA = groupB - groupA")
    table <- applied$results[[1L]]$top_table
    expect_identical(rownames(table), rownames(counts))
    expect_false(anyNA(table$logFC))
    expect_true(all(is.na(table$PValue)) && all(is.na(table$FDR)))
    formatted <- trxDaFormat(applied$results[[1L]], "BvsA = groupB - groupA", "all", "BvsA", data.frame(GeneID = rownames(counts), GeneName = rownames(counts)),
        NULL, NULL, NULL, NULL, 0.05, 0)
    expect_true(all(formatted$significant == "NS"))
    expect_true(daFitHasNoResidualDf(fit))
})

test_that("T5 warning 2: a factor whose batch association is above the reference at level 1 - 0.05/k, never at the reference", {
    texts <- omicGuiRuvTexts("proteins")
    tracking <- list(k = 4L, reference = 0.93, associations = c(0.5, 0.95, 0.93, 0.1))
    lines <- daResidualDfBatchLines(tracking, texts)
    expect_length(lines, 1L)
    expect_match(lines, "Batch is in the model, and unwanted-variation factor 2 follows it closely: its association with batch is 0.95.", fixed = TRUE)
    expect_match(lines, "above 0.93 for any of the 4 factors (at most 4.9 in 100)", fixed = TRUE)
    expect_length(daResidualDfBatchLines(list(k = 4L, reference = 0.93, associations = c(0.5, 0.2, 0.93, 0.1)), texts), 0L)
    expect_length(daResidualDfBatchLines(NULL, texts), 0L)
    # the stored tracking reads the same after a JSON round trip (numbers as lists)
    expect_identical(daResidualDfBatchLines(jsonlite::fromJSON(jsonlite::toJSON(tracking, auto_unbox = TRUE), simplifyVector = FALSE), texts), lines)
    # the stored level and reference are those of 3.4
    record <- daModelResidualDf(kit331Layout(), kit331Formula, "group", "batch")
    expect_equal(record$batch_tracking$level, 1 - 0.05 / 4)
})

test_that("T6 the lines as tags: the df as plain text, the warnings in the alert; the plan before any factor and at the run's k", {
    layout <- kit331Layout()
    low <- daModelResidualDf(layout, kit331Formula, "group", "batch")
    ok <- daModelResidualDf(layout, "~ 0 + group", "group", "batch")
    html <- function(entry, batch = FALSE) as.character(daResidualDfTags(list(all = entry), omicGuiRuvTexts("proteins"), "proteins", batch = batch))
    expect_false(grepl("ruv-design-warning", html(ok), fixed = TRUE))
    expect_match(html(ok), "Residual degrees of freedom of the differential model: 10.", fixed = TRUE)
    expect_match(html(low), "ruv-design-warning", fixed = TRUE)
    expect_match(html(low), "Only 1 residual degree of freedom is left.", fixed = TRUE)
    # the design tab: the plan for the formula as typed, before any factor (k = 0 reads correctly)
    plan <- as.character(daPlannedResidualDfTags(layout, "~ 0 + group + batch", "lipids", batch_column = "batch", lead = omicGuiRuvTexts("lipids")[["da_df_planned_lead"]]))
    expect_match(plan, "Before any unwanted-variation factors are added: Residual degrees of freedom of the differential model: 5. 12 samples, minus 7 fitted values: 2 for the groups, 0 for the unwanted-variation factors, 5 for batch, 0 for other terms.", fixed = TRUE)
    # the design tab passes no batch column: a six-level batch in the formula still counts under batch, not under other terms
    tab_plan <- as.character(daPlannedResidualDfTags(layout, "~ 0 + group + batch", "lipids"))
    expect_match(tab_plan, "2 for the groups, 0 for the unwanted-variation factors, 5 for batch, 0 for other terms.", fixed = TRUE)
    expect_false(grepl("ruv-design-warning", plan, fixed = TRUE))
    expect_null(daPlannedResidualDfTags(layout, "", "lipids"))
    # no residual degree of freedom at k = 0: the words do not ask for fewer factors that are not there
    none <- as.character(daPlannedResidualDfTags(layout[c(1L, 7L), ], "~ 0 + group", "lipids"))
    expect_match(none, "The fold changes are reported and no test is run for this model.", fixed = TRUE)
    # the RUV tab: the run's k and the batch the option puts in the model, on the head's design
    result <- list(design = "batch_in_model", legacy = FALSE, assays = list(all = list(applied = TRUE, k = 4L)))
    head_design <- list(design = layout, group_id = "group") # the field the app's `omicNormRuvHeadDesign` returns
    tab <- as.character(omicNormRuvPlannedDfTags(result, head_design, omicGuiRuvTexts("features")))
    expect_match(tab, "Residual degrees of freedom of the differential model: 1. 12 samples, minus 11 fitted values: 2 for the groups, 4 for the unwanted-variation factors, 5 for batch, 0 for other terms.", fixed = TRUE)
    expect_match(tab, "Only 1 residual degree of freedom is left.", fixed = TRUE)
    expect_null(omicNormRuvPlannedDfTags(result, NULL, omicGuiRuvTexts("features")))
    expect_null(omicNormRuvPlannedDfTags(modifyList(result, list(legacy = TRUE)), head_design, omicGuiRuvTexts("features")))
    zero <- omicNormRuvPlannedDfTags(list(design = "groups_all_features", legacy = FALSE, assays = list(all = list(applied = TRUE, k = 0L))),
        head_design, omicGuiRuvTexts("features"))
    expect_match(as.character(zero), "0 for the unwanted-variation factors", fixed = TRUE)
    # the slots exist beside the formula boxes and the run button, ungated
    expect_match(paste(as.character(mod_prot_design_builder_ui("d")), collapse = ""), 'id="d-residual_df_line"', fixed = TRUE)
    expect_match(paste(as.character(mod_lipid_da_ui("da")), collapse = ""), 'id="da-da_residual_df_lines"', fixed = TRUE)
})

test_that("T7 every printed number goes through the one formatter and the words of a level do not change with the numbers", {
    texts <- omicGuiRuvTexts("genes")
    mask <- function(x) gsub("[0-9][0-9,.]*", "#", x)
    layout <- kit331Layout()
    two <- daModelResidualDf(layout[c(1:5, 7:11), ], "~ 0 + group + W1 + W2 + W3 + W4 + W1:W2 + W1:W3", "group")
    three <- daModelResidualDf(layout, "~ 0 + group + W1 + W2 + W3 + W4 + W1:W2 + W1:W3 + W1:W4", "group")
    expect_identical(two$level, three$level)
    expect_identical(mask(daResidualDfLines(two, texts, "genes")[-1L]), mask(daResidualDfLines(three, texts, "genes")[-1L]))
    expect_true(all(c("da_df_batch_followed", "da_df_planned_lead", "da_df_planned_lead_run") %in% names(texts)))
})

test_that("T4 every group one biological unit (Q-1): flagged, no test, fold changes kept, never taken as independent replicates (VAL-814)", {
    skip_if_not_installed("limma")
    set.seed(3316L)
    data <- matrix(stats::rnorm(36), nrow = 6L, dimnames = list(sprintf("f%d", 1:6), sprintf("S%d", 1:6)))
    design <- data.frame(Run = colnames(data), group = rep(c("A", "B"), each = 3L), rep = rep(c("A_1", "B_1"), each = 3L),
        stringsAsFactors = FALSE)
    fits <- list(lipid = fitLipidDaAssayModel(data, design, "~ 0 + group", "Run", "group", "rep"),
        metabolite = fitMetabDaAssayModel(data, design, "~ 0 + group", "Run", "group", "rep"))
    for (name in names(fits)) {
        expect_true(isTRUE(fits[[name]]$da_no_test), info = name)
        expect_false(isTRUE(fits[[name]]$uses_duplicate_correlation), info = name)
    }
    table <- kit331Quiet(applyLipidDaContrasts(fits$lipid, "groupB-groupA"))$results[["groupB-groupA"]]
    expect_false(anyNA(table$logFC))
    expect_true(all(is.na(table$P.Value)))
    record <- omicsDaResidualDfRecord(fits$lipid, design, "~ 0 + group", "Run", "group", "rep")
    expect_true(record$no_biological_replication && record$no_test)
    expect_match(daResidualDfLines(daResidualDfEntries(list(da_residual_df = record))[[1L]], omicGuiRuvTexts("lipids"), "lipids")[[2L]],
        "Every group is one biological sample measured several times", fixed = TRUE)
})

# audit R-1: 8 runs, groups A and B, units A_1, A_2, B_1, B_2 with two runs each (real technical replicates). With the two
# W columns the units have 0 df (4 units, 4 unit-mean columns) and the samples 4; without them the units have 2.
kit331ReuseBase <- function(with_w) {
    set.seed(3317L)
    runs <- sprintf("S%d", 1:8)
    data <- matrix(stats::rnorm(40L * 8L), nrow = 40L, dimnames = list(sprintf("f%02d", 1:40), runs))
    # KIT-434: a unit effect keeps the consensus correlation well above 0.05, so the fit stays blocked (the purpose of these tests)
    data <- data + matrix(stats::rnorm(40L * 4L, sd = 2), nrow = 40L)[, rep(1:4, each = 2L)]
    design <- data.frame(Run = runs, group = rep(c("A", "B"), each = 4L), replicates = rep(c("A_1", "A_2", "B_1", "B_2"), each = 2L),
        stringsAsFactors = FALSE)
    rownames(design) <- runs
    design_m <- stats::model.matrix(~ 0 + group, design)
    if (with_w) design_m <- cbind(design_m, W1 = stats::rnorm(8L), W2 = stats::rnorm(8L))
    stored <- kit331Quiet(fitProtDaBaseModel(data, design_m, design, rownames(design_m)))
    manager <- new.env()
    manager$.context <- list(store = NULL, software = NULL, da_reference_execution = TRUE)
    reference <- list(metadata = list(factors = stored[c("group_id", "technical_replicate_id", "block_reason",
        "uses_duplicate_correlation", "consensus_correlation")]))
    testthat::local_mocked_bindings(
        getDIAActiveManager = function(...) manager, usesDIAReferenceStates = function(...) TRUE,
        newWorkflowDiaBaseFitIdentity = function(...) "identity",
        findSavedWorkflowEntities = function(...) list(status = "hit", matches = list(list(metadata = list(factors = list())))),
        resolveSavedWorkflowEntity = function(...) list(status = "hit", reference = reference,
            value = list(fit = stored$fit, feature_ids = stored$feature_ids, sample_ids = stored$sample_ids,
                design_columns = stored$design_columns)),
        .package = "MultiScholaR")
    list(stored = stored, reused = kit331Quiet(fitDIAExecutionBaseModel(data, design_m, design, rownames(design_m), "~ 0 + group", NA)))
}

test_that("T4 audit R-1: a reused base fit of technical replicates with no unit df is given no duplicate-correlation flag", {
    skip_if_not_installed("limma")
    fit <- kit331ReuseBase(with_w = TRUE)
    expect_false(isTRUE(fit$stored$uses_duplicate_correlation))
    expect_true(is.na(fit$stored$consensus_correlation))
    expect_false(isTRUE(fit$reused$uses_duplicate_correlation))
    expect_true(is.na(fit$reused$consensus_correlation))
})

test_that("T4 audit R-1 control: with unit df left the stored flag is TRUE with a finite correlation, and the reused fit gives both unchanged", {
    skip_if_not_installed("limma")
    fit <- kit331ReuseBase(with_w = FALSE)
    expect_true(isTRUE(fit$stored$uses_duplicate_correlation))
    expect_true(is.finite(fit$stored$consensus_correlation))
    expect_true(isTRUE(fit$reused$uses_duplicate_correlation))
    expect_identical(fit$reused$consensus_correlation, fit$stored$consensus_correlation)
})

test_that("T4 correction mode with no df left (B-2): every feature is listed as not tested but no feature is added twice", {
    skip_if_not_installed("limma")
    set.seed(3317L)
    data <- matrix(stats::rnorm(24), nrow = 6L, dimnames = list(sprintf("f%d", 1:6), sprintf("S%d", 1:4)))
    fit <- limma::lmFit(data, stats::model.matrix(~ 0 + factor(c("A", "A", "B", "B"))))
    adjusted <- ruvAdjustFitForRemovedFactors(fit, 2L, drop = FALSE) # 4 samples - rank 2 - k 2 = 0
    expect_setequal(adjusted$ruv_not_tested, rownames(data))
    expect_true(daFitHasNoResidualDf(adjusted))
    table <- daNoTestTable(daNoTestModeratedFit(adjusted), 1L)
    appended <- appendProtDaUntestedRows(table, setdiff(adjusted$ruv_not_tested, rownames(table)))
    expect_identical(rownames(appended), rownames(data))
    expect_false(anyNA(appended$logFC))
    expect_false(anyNA(appended$AveExpr)) # the observed mean is kept
})

test_that("T6 B-3 and B-5: the design tab's slot renders in the app path (no namespace `config`), and the RUV tab reads the head design's own field", {
    payload <- module_ci_lipid_design_payload(layout = "lc_pair")
    shiny::testServer(mod_lipid_design_builder_server, args = list(data_tbl = function() payload$data_cln,
        config_list = shiny::reactive(payload$config_list), column_mapping = shiny::reactive(payload$column_mapping)), {
        session$flushReact()
        session$setInputs(formula_string = "~ 0 + group")
        html <- output$residual_df_line$html
        expect_false(grepl("subsettable|shiny-output-error", html))
        expect_match(html, "differential model|could not be counted")
    })
    expect_match(paste(deparse(omicNormRuvHeadDesign), collapse = " "), "group_id = ", fixed = TRUE)
    expect_match(paste(deparse(omicNormRuvPlannedDfTags), collapse = " "), "head_design$group_id", fixed = TRUE)
})
