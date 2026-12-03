# KIT-309 (F-01, F-02, C-3, C-4, C-5 of AUDIT-KIT-308). Failing-first on the base (staging 1198b7f4), by value.
# The application tests lipids and metabolites per contrast (`omicsDaContrastOperation`). That route did not read the correction
# RUV-III-C recorded: no k (VAL-499), no refusal (VAL-492), no note (VAL-500), no not-tested rows (VAL-525). It does now, and
# no tested feature's p-value or q-value differs from what the scripted route (`runLipidsDA`, `runMetabolitesDA`) gives on the
# same object.

kit309Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# the same two-assay, three-group object the per-contrast tests use (60 features per assay), with a RUV-III-C record:
# k = 3 in both assays; three features of `pos` measured in two samples per group (residual degrees of freedom 3, so none
# is left at k = 3); one id that RUV-III-C removed from the table ("gone_1").
kit309Object <- function(omic, record = TRUE, formula_terms = FALSE) {
    object <- omicsDaContrastsFixture(omic)
    slot_name <- if (identical(omic, "lipid")) "lipid_data" else "metabolite_data"
    assays <- methods::slot(object, slot_name)
    sparse <- paste0("F1_", 51:53)
    assays$pos[assays$pos[[1L]] %in% sparse, c("S3", "S4", "S7", "S8", "S11", "S12")] <- NA_real_
    methods::slot(object, slot_name) <- assays
    if (isTRUE(record)) {
        object@args$ruv_correction_applied <- list(k = list(pos = 3L, neg = 3L), grouping = "group",
            replicate_structure = NA_character_, uncorrected_features = list(pos = "gone_1", neg = character()))
    }
    object
}

kit309Settings <- function(formula = "~ 0 + group", lfc = 0) list(formula_string = formula, da_q_val_thresh = 0.05, treat_lfc_cutoff = lfc)

kit309Script <- function(omic, object, formula = "~ 0 + group", lfc = 0, contrasts = "groupB-groupA") {
    kit309Quiet(omicsDaKernel(omic)(theObject = object, contrasts_tbl = omicsDaContrastsTable(contrasts),
        formula_string = formula, da_q_val_thresh = 0.05, treat_lfc_cutoff = lfc))
}

kit309App <- function(omic, object, formula = "~ 0 + group", lfc = 0, env = parent.frame(), contrasts = "groupB-groupA") {
    workflow <- omicsTestOwner(object, "da_input", env = env)
    manager <- workflow$state_manager
    wrapper <- if (identical(omic, "lipid")) runLipidReferenceDaAnalysis else runMetabReferenceDaAnalysis
    run <- kit309Quiet(wrapper(manager, getWorkflowStateReference(manager), kit309Settings(formula, lfc),
        omicsDaContrastsTable(contrasts)))
    list(manager = manager, run = run)
}

for (omic in c("lipid", "metab")) {
    local({
        omic <- omic
        long_table <- if (identical(omic, "lipid")) "da_lipids_long" else "da_metabolites_long"
        id_col <- if (identical(omic, "lipid")) "lipid_id" else "metabolite_id"
        listed <- c("F1_51", "F1_52", "F1_53", "gone_1")

        test_that(sprintf("(KIT-309 T1) %s: the app's per-contrast route applies the recorded k and lists the not-tested rows, as the script route", omic), {
            for (lfc in c(0, 0.5)) {
                object <- kit309Object(omic)
                script <- kit309Script(omic, object, lfc = lfc)[[long_table]]
                out <- kit309App(omic, object, lfc = lfc)
                app <- out$run$results[[long_table]]
                # the same features, the same values: no tested feature's p or q differs between the routes
                expect_setequal(app[[id_col]], script[[id_col]])
                ids <- script[[id_col]]
                expect_equal(app$raw_pvalue[match(ids, app[[id_col]])], script$raw_pvalue, tolerance = 1e-12)
                expect_equal(app$fdr_qvalue[match(ids, app[[id_col]])], script$fdr_qvalue, tolerance = 1e-12)
                # the features RUV-III-C could not correct, and the ones with no residual degree of freedom left, are rows without values
                expect_true(all(listed %in% app[[id_col]]))
                expect_true(all(is.na(app$raw_pvalue[app[[id_col]] %in% listed])))
                expect_true(all(is.na(app$fdr_qvalue[app[[id_col]] %in% listed])))
                expect_true(sum(!is.na(app$raw_pvalue)) > 100L)
                # the record names them, per assay
                model <- out$run$manifest$results[["groupB-groupA"]]$model$ruv_df_adjustment$pos
                expect_identical(model$k_apply, 3L)
                expect_setequal(model$not_tested, listed)
                # KIT-309 (A-01): the manifest's model, and so the analysis record, carries the adjustment and the ids per assay
                expect_setequal(out$run$manifest$model$ruv_df_adjustment$pos$not_tested, listed)
                recorded <- buildWorkflowAnalysisRecord(out$manager)$analyses$differential_abundance$model$ruv_df_adjustment
                expect_setequal(recorded$pos$not_tested, listed)
                expect_identical(recorded$pos$k_apply, 3L)
                expect_identical(recorded$pos$status, "applied")
                expect_identical(recorded$neg$k_apply, 3L)
            }
            # KIT-309 (A-05): a second comparison reads the saved adjusted fit: adjusted, with the rows, as the script route
            object <- kit309Object(omic)
            two <- c("groupB-groupA", "groupC-groupA")
            script <- kit309Script(omic, object, contrasts = two)[[long_table]]
            app <- kit309App(omic, object, contrasts = two)$run$results[[long_table]]
            key <- function(table) paste(table[[id_col]], table$comparison)
            expect_setequal(key(app), key(script))
            expect_equal(app$raw_pvalue[match(key(script), key(app))], script$raw_pvalue, tolerance = 1e-12)
            expect_equal(app$fdr_qvalue[match(key(script), key(app))], script$fdr_qvalue, tolerance = 1e-12)
            expect_identical(sum(app[[id_col]] %in% listed), length(listed) * 2L)
            expect_true(all(is.na(app$raw_pvalue[app[[id_col]] %in% listed])))
        })

        test_that(sprintf("(KIT-309 T9, VAL-531) %s: the tab's not-tested line is split by reason, the two counts sum to the old count", omic), {
            object <- kit309Object(omic)
            slot_name <- if (identical(omic, "lipid")) "lipid_data" else "metabolite_data"
            assays <- methods::slot(object, slot_name)
            assays$pos[assays$pos[[1L]] == "F1_60", -1L] <- NA_real_ # a row that had no value before RUV
            methods::slot(object, slot_name) <- assays
            out <- kit309App(omic, object)
            results <- out$run$results
            expect_setequal(out$run$manifest$model$ruv_df_adjustment$pos$not_tested_by_ruv, listed)
            expect_setequal(results$ruv_not_tested$pos, listed)
            summary <- list(noun = "x", significance_label = "Q", not_tested = TRUE)
            comparison <- unique(results[[long_table]]$comparison)[1L]
            text <- omicDaSummaryText(results[[long_table]], comparison, "pos", 0.05, summary,
                ruv_ids = results$ruv_not_tested, id_column = id_col)
            old_total <- sum(is.na(results[[long_table]]$logFC[results[[long_table]]$assay == "pos"]))
            expect_identical(old_total, 5L)
            expect_match(text, "Not tested (no value in a compared group): 1", fixed = TRUE)
            expect_match(text, "Not tested (RUV could not correct them, because of missing values): 4", fixed = TRUE)
            # without the RUV ids the one line is what it was
            plain <- omicDaSummaryText(results[[long_table]], comparison, "pos", 0.05, summary)
            expect_match(plain, "Not tested (no value in a compared group): 5", fixed = TRUE)
            expect_false(grepl("RUV could not correct", plain, fixed = TRUE))
        })

        test_that(sprintf("(KIT-309 T2) %s: the app's route adjusts the degrees of freedom by the recorded k (VAL-499, a1)", omic), {
            adjusted <- kit309App(omic, kit309Object(omic))$run$results[[long_table]]
            plain <- kit309App(omic, kit309Object(omic, record = FALSE))$run$results[[long_table]]
            # without a record the removed id is not a row, and the three sparse features are tested like any other
            expect_false("gone_1" %in% plain[[id_col]])
            expect_true(all(c("F1_51", "F1_52", "F1_53") %in% plain[[id_col]]))
            expect_true(all(is.finite(plain$raw_pvalue[match(c("F1_51", "F1_52", "F1_53"), plain[[id_col]])])))
            # a feature with complete data: the adjusted p-value is larger than the unadjusted one
            p_adjusted <- adjusted$raw_pvalue[match("F1_20", adjusted[[id_col]])]
            p_plain <- plain$raw_pvalue[match("F1_20", plain[[id_col]])]
            expect_true(is.finite(p_adjusted) && is.finite(p_plain))
            expect_false(isTRUE(all.equal(p_adjusted, p_plain, tolerance = 1e-6)))
            # a plain object keeps today's table: no record, no rows, no change
            script_plain <- kit309Script(omic, kit309Object(omic, record = FALSE))[[long_table]]
            expect_equal(plain$raw_pvalue[match(script_plain[[id_col]], plain[[id_col]])], script_plain$raw_pvalue, tolerance = 1e-12)
        })

        test_that(sprintf("(KIT-309 T3) %s: a formula term outside RUV's replicate sets is refused on the app's route (VAL-492), as in the script", omic), {
            object <- kit309Object(omic)
            expect_error(kit309Script(omic, object, formula = "~ 0 + group + batch"), class = "ruv_legacy_formula_outside_replicate_sets")
            expect_error(kit309App(omic, object, formula = "~ 0 + group + batch"), "cannot use the remove-then-test option")
            # without a record the same formula runs
            expect_no_error(kit309App(omic, kit309Object(omic, record = FALSE), formula = "~ 0 + group + batch"))
        })

        test_that(sprintf("(KIT-309 T4) %s: with declared technical replicates the app's route does not adjust, with the note (VAL-500)", omic), {
            object <- kit309Object(omic)
            object@design_matrix$unit <- rep(c("a1", "a1", "a2", "a2", "b1", "b1", "b2", "b2", "c1", "c1", "c2", "c2"))
            object@technical_replicate_id <- "unit"
            status <- omicsLegacyRuvDaAdjustment(object, "pos", object@design_matrix, "~ 0 + group", if (identical(omic, "lipid")) "lipidomics" else "metabolomics")
            expect_identical(status$status, "technical_replicates_no_adjustment")
            expect_identical(status$k_apply, 0L)
            expect_identical(status$k_recorded, 3L)
            expect_match(status$note, "design declares technical replicates, so the test is not adjusted", fixed = TRUE)
            expect_identical(status$uncorrected, "gone_1")
            # no record, nothing decided
            none <- omicsLegacyRuvDaAdjustment(kit309Object(omic, record = FALSE), "pos", object@design_matrix, "~ 0 + group", "lipidomics")
            expect_identical(none$k_apply, 0L)
            expect_identical(none$uncorrected, character())
        })
    })
}

# --- F-02: the RUV step keeps the ids on its indirect branch --------------------------------------------------------------------

kit309RuvObject <- function(omic, empty_feature = FALSE) {
    set.seed(309101L)
    p <- 60L
    design <- data.frame(Sample_ID = sprintf("S%02d", 1:12), group = rep(c("A", "B"), each = 6L), stringsAsFactors = FALSE)
    f <- stats::residuals(stats::lm(stats::rnorm(12L) ~ factor(design$group)))
    f <- f / sqrt(mean(f^2))
    tables <- lapply(c(pos = "pos", neg = "neg"), function(assay) {
        effect <- c(rep(1, 6L), rep(-1, 6L), rep(0, p - 12L))
        y <- stats::rnorm(p, 20, 2) + outer(effect, as.numeric(design$group == "B")) + outer(stats::rnorm(p, sd = 0.6), f) +
            matrix(stats::rnorm(p * 12L, sd = 0.5), p)
        dimnames(y) <- list(sprintf("%s_f%03d", assay, seq_len(p)), design$Sample_ID)
        # three features measured in two samples per group: fewer residual dimensions than k = 3
        y[58:60, c(3:6, 9:12)] <- NA_real_
        if (isTRUE(empty_feature) && identical(assay, "pos")) y[57, ] <- NA_real_
        table <- tibble::as_tibble(as.data.frame(y, check.names = FALSE))
        table <- tibble::add_column(table, database_identifier = rownames(y), .before = 1L)
        tibble::add_column(table, name = rownames(y), .after = 1L)
    })
    if (identical(omic, "lipid")) {
        methods::new("LipidomicsAssayData", lipid_data = tables, lipid_id_column = "database_identifier", annotation_id_column = "name",
            design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
    } else {
        methods::new("MetaboliteAssayData", metabolite_data = tables, metabolite_id_column = "database_identifier", annotation_id_column = "name",
            design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
    }
}

for (omic in c("lipid", "metab")) {
    local({
        omic <- omic
        test_that(sprintf("(KIT-309 T5a, F-02) %s RUV step: the ids RUV-III-C cannot correct are recorded on the direct and the indirect branch, and the test lists them", omic), {
            for (empty in c(FALSE, TRUE)) {
                object <- kit309RuvObject(omic, empty_feature = empty)
                ctrl <- lapply(c(pos = "pos", neg = "neg"), function(a) sprintf("%s_f%03d", a, 1:40))
                corrected <- kit309Quiet(ruvIII_C_Varying(object, ruv_grouping_variable = "group", ruv_number_k = list(pos = 3L, neg = 3L), ctrl = ctrl))
                expect_identical(ruvRecordedK(corrected@args, "pos"), 3L)
                for (assay in c("pos", "neg")) {
                    expected <- sprintf("%s_f%03d", assay, 58:60)
                    expect_true(all(expected %in% ruvRecordedUncorrected(corrected@args, assay)),
                        label = sprintf("%s ids recorded (empty feature: %s)", assay, empty))
                }
                da <- kit309Quiet(omicsDaKernel(omic)(theObject = corrected, contrasts_tbl = omicsDaContrastsTable("groupB-groupA"),
                    formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0))
                table <- da[[if (identical(omic, "lipid")) "da_lipids_long" else "da_metabolites_long"]]
                id_col <- if (identical(omic, "lipid")) "lipid_id" else "metabolite_id"
                expect_true(all(sprintf("pos_f%03d", 58:60) %in% table[[id_col]]))
            }
        })
    })
}

# --- C-3: limpa's correction mode lists the proteins it cannot test --------------------------------------------------------------

test_that("(KIT-309 T6, C-3) limpa's correction mode lists the proteins left without a residual degree of freedom as not-tested rows", {
    skip_if_not_installed("limpa")
    set.seed(309102L)
    proteins <- 150L
    groups <- rep(c("control", "treated"), each = 6L)
    E <- matrix(stats::rnorm(proteins * 12L, 22, 1.5), proteins, 12L, dimnames = list(sprintf("PG_%05d", seq_len(proteins)), sprintf("run_%03d", 1:12)))
    E[1:20, 7:12] <- E[1:20, 7:12] + 1
    se <- matrix(stats::runif(proteins * 12L, 0.2, 0.6), proteins, 12L, dimnames = dimnames(E))
    nobs <- matrix(4L, proteins, 12L, dimnames = dimnames(E))
    elist <- methods::new("EList", list(E = E, other = list(standard.error = se, n.observations = nobs)))
    design <- data.frame(Run = colnames(E), group = groups, replicates = 1:12, tech_rep_group = paste0("u", 1:12), stringsAsFactors = FALSE)
    rownames(design) <- design$Run
    quant <- as.data.frame(c(list(Protein.Group = rownames(E)), as.data.frame(E)), check.names = FALSE, stringsAsFactors = FALSE)
    object <- methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
        protein_id_table = data.frame(Protein.Group = rownames(E), stringsAsFactors = FALSE), design_matrix = design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group",
        args = list(globalParameters = list(workflow_type = "LFQ"), limpa_dpc_quant_results = list(quantified_elist = elist),
            ruvCovariates = list(ruv_mode = "correction", k = 2L, ruv_grouping_variable = "group")))
    # the three proteins the adjustment leaves with no residual degree of freedom: what `ruvAdjustFitForRemovedFactors(drop = TRUE)`
    # does to a fit that has such proteins (a fit of this size has none by itself)
    gone <- rownames(E)[148:150]
    real <- ruvAdjustFitForRemovedFactors
    testthat::local_mocked_bindings(ruvAdjustFitForRemovedFactors = function(fit, k, drop = FALSE) {
        out <- real(fit, k, drop = drop)
        out <- out[!rownames(out$coefficients) %in% gone, ]
        out$ruv_removed_k <- k
        out$ruv_not_tested <- gone
        out
    }, .package = "MultiScholaR")
    result <- NULL
    utils::capture.output(result <- suppressWarnings(suppressMessages(differentialAbundanceAnalysis(object,
        contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
        formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
        args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))))
    table <- result$contrasts_results$results[[1L]]
    expect_true(all(gone %in% rownames(table)))
    expect_true(all(is.na(table[gone, "raw_pvalue"])))
    expect_true(all(is.na(table[gone, "fdr_qvalue"])))
    expect_identical(nrow(table), proteins)
    expect_setequal(result$da_model$ruv_df_adjustment$not_tested, gone)
    expect_setequal(result$contrasts_results$features_without_values, gone)
    # KIT-309b (VAL-535): limpa's second not-tested line states its own reason
    view <- kit309Quiet(diaDaSummaryStatsView(list(da_proteins_long = result$contrasts_results_table, da_model = result$da_model),
        unique(result$contrasts_results_table$comparison)[1L], 0.05, 0))
    expect_match(view, "Not tested (too few degrees of freedom left after RUV): 3", fixed = TRUE)
    expect_false(grepl("because of missing values", view, fixed = TRUE))
})

# --- C-4: the exported wrappers take the recorded k and the rows ---------------------------------------------------------------

kit309ProtObject <- function(record) {
    set.seed(309103L)
    proteins <- 60L
    x <- matrix(stats::rnorm(proteins * 12L, 22, 1.5), proteins, dimnames = list(sprintf("PG_%05d", seq_len(proteins)), sprintf("run_%03d", 1:12)))
    x[1:10, 7:12] <- x[1:10, 7:12] + 1
    x[57:60, c(3:6, 9:12)] <- NA_real_
    design <- data.frame(Run = colnames(x), group = rep(c("control", "treated"), each = 6L), replicates = 1:12,
        tech_rep_group = paste0("u", 1:12), stringsAsFactors = FALSE)
    quant <- as.data.frame(c(list(Protein.Group = rownames(x)), as.data.frame(x)), check.names = FALSE, stringsAsFactors = FALSE)
    methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
        protein_id_table = data.frame(Protein.Group = rownames(x), stringsAsFactors = FALSE), design_matrix = design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group",
        args = c(list(globalParameters = list(workflow_type = "LFQ")), if (!is.null(record)) list(ruv_correction_applied = record)))
}

test_that("(KIT-309 T7, C-4) protein_deAnalysisWrapperFunction and its alias take the recorded k and list the not-tested rows", {
    record <- list(k = 3L, grouping = "group", replicate_structure = "group", uncorrected_features = "gone_1")
    call <- function(fn, object) {
        messages <- character()
        value <- NULL
        withCallingHandlers(utils::capture.output(value <- suppressWarnings(fn(object,
            contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
            formula_string = "~ 0 + group", de_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE,
            eBayes_robust = TRUE, args_row_id = "Protein.Group"))),
            message = function(m) {
                messages <<- c(messages, conditionMessage(m))
                invokeRestart("muffleMessage")
            })
        list(value = value, messages = messages, table = value$contrasts_results$results[[1L]])
    }
    plain <- call(protein_deAnalysisWrapperFunction, kit309ProtObject(NULL))
    expect_false("gone_1" %in% rownames(plain$table))
    for (fn in list(protein_deAnalysisWrapperFunction, deAnalysisWrapperFunction)) {
        adjusted <- call(fn, kit309ProtObject(record))
        expect_true(any(grepl("allows for the 3 unwanted factors removed from each feature", adjusted$messages)))
        tbl <- adjusted$table
        listed <- c("gone_1", sprintf("PG_%05d", 57:60))
        expect_true(all(listed %in% rownames(tbl)))
        expect_true(all(is.na(tbl[listed, "raw_pvalue"])))
        expect_false(isTRUE(all.equal(tbl["PG_00020", "raw_pvalue"], plain$table["PG_00020", "raw_pvalue"], tolerance = 1e-6)))
    }
})

# --- C-5: the hint follows the producers' own wording --------------------------------------------------------------------------

# the first string literal of the one line of a producer that holds `anchor`, filled with `values`
kit309ProducerMessage <- function(file, anchor, values = list()) {
    path <- testthat::test_path("..", "..", "R", file)
    testthat::skip_if_not(file.exists(path))
    line <- grep(anchor, readLines(path, warn = FALSE), fixed = TRUE, value = TRUE)
    testthat::expect_length(line, 1L)
    template <- gsub('^"|"$', "", regmatches(line, regexpr('"[^"]*"', line)))
    do.call(sprintf, c(list(template), values))
}

test_that("(KIT-309 T8, C-5) the hint is added to the four refusals' own wording, in the app's notices, and not to a refusal that matched some", {
    hint <- omicGuiRuvTexts("features")[["control_list_none_matched"]]
    refusals <- c(
        kit309ProducerMessage("utils_workflow_dia_products.R", "listed control identifiers is a protein of this data set", list(3L)),
        kit309ProducerMessage("utils_workflow_dia_products.R", "none of the supplied control ids is in the protein table"),
        kit309ProducerMessage("utils_workflow_omics_declarations.R", "listed control identifiers is a feature of this assay", list("pos", 2L)),
        kit309ProducerMessage("func_trx_ruv.R", "supplied control ids are genes of the filtered counts; at least", list(0L, 50L, 10L)))
    expect_length(refusals, 4L)
    for (refusal in refusals) {
        expect_identical(omicNormRuvControlListHint(refusal), paste0(refusal, ". ", hint))
        # the managed route's core prefixes the step
        wrapped <- paste("Error applying normalization-ruv:", refusal)
        expect_identical(omicNormRuvControlListHint(wrapped), paste0(wrapped, ". ", hint))
    }
    # the same transcriptomics wording with some control ids matched is not "none matched"
    some <- kit309ProducerMessage("func_trx_ruv.R", "supplied control ids are genes of the filtered counts; at least", list(3L, 50L, 10L))
    expect_identical(omicNormRuvControlListHint(some), some)
    some <- kit309ProducerMessage("func_trx_ruv.R", "supplied control ids are genes of the filtered counts; at least", list(10L, 50L, 10L))
    expect_identical(omicNormRuvControlListHint(some), some)
})

# --- VAL-531: proteomics' summary, split by reason ------------------------------------------------------------------------------

test_that("(KIT-309 T10, VAL-531) the proteomics summary splits the not-tested line by reason; the second line only above 0", {
    long <- data.frame(Protein.Ids = paste0("P", 1:10), comparison = "C", fdr_qvalue = c(rep(0.5, 6), rep(NA, 4)),
        log2FC = 1, raw_pvalue = c(rep(0.5, 6), rep(NA, 4)), stringsAsFactors = FALSE)
    view <- function(model) kit309Quiet(diaDaSummaryStatsView(list(da_proteins_long = long, da_model = model), "C", 0.05, 0))
    split <- view(list(ruv_df_adjustment = list(not_tested_by_ruv = c("P8", "P9"))))
    expect_match(split, "Not tested (no value in a compared group): 2", fixed = TRUE)
    expect_match(split, "Not tested (RUV could not correct them, because of missing values): 2", fixed = TRUE)
    whole <- view(list())
    expect_match(whole, "Not tested (no value in a compared group): 4", fixed = TRUE)
    expect_false(grepl("RUV could not correct", whole, fixed = TRUE))
})

# --- R-03 of AUDIT-KIT-309: the ids are matched with their assay; no assay selected does not stop ------------------------------

test_that("(KIT-309b R-03) a name held by two assays moves no count between them, with All assays; a NULL assay does not stop", {
    long <- data.frame(lipid_id = c("L1", "L2", "L1", "L2"), assay = c("pos", "pos", "neg", "neg"), comparison = "B_vs_A",
        friendly_name = "B_vs_A", logFC = c(NA, 1, NA, NA), significant = "NS", stringsAsFactors = FALSE)
    summary <- list(noun = "x", significance_label = "Q", not_tested = TRUE)
    # L1 is on the RUV list of `pos` only: in `neg` it has no value in a compared group
    ids <- list(pos = "L1", neg = character())
    all_assays <- omicDaSummaryText(long, "B_vs_A", "All", 0.05, summary, ruv_ids = ids, id_column = "lipid_id")
    expect_match(all_assays, "Not tested (no value in a compared group): 2", fixed = TRUE)
    expect_match(all_assays, "Not tested (RUV could not correct them, because of missing values): 1", fixed = TRUE)
    neg <- omicDaSummaryText(long, "B_vs_A", "neg", 0.05, summary, ruv_ids = ids, id_column = "lipid_id")
    expect_match(neg, "Not tested (no value in a compared group): 2", fixed = TRUE)
    expect_false(grepl("RUV could not correct", neg, fixed = TRUE))
    expect_no_error(omicDaSummaryText(long, "B_vs_A", NULL, 0.05, summary, ruv_ids = ids, id_column = "lipid_id"))
})
