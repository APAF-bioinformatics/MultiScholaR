# VAL-1262: a feature that does not vary at all around the fitted model does not enter limma::duplicateCorrelation (its
# correlation is rounding noise, which changes with the order of the samples). It stays in the fit and the results.

# Features by samples on the log2 scale: two groups of four biological units, two technical replicates each, the
# replicates of one unit alike (so the estimate is above the 0.05 at which replicates are averaged).
rcrData <- function(constant = TRUE, n = 60L) {
    group <- rep(c("WT", "KO"), each = 8L)
    block <- paste(group, rep(rep(1:4, each = 2L), 2L), sep = "_")
    samples <- sprintf("s%02d", seq_along(group))
    data <- withr::with_seed(1262L, {
        units <- match(block, unique(block))
        matrix(stats::rnorm(n * 16L, 23, 0.3), n) + matrix(stats::rnorm(n * 8L, 0, 0.4), n)[, units] +
            outer(rep(c(1, 0, 0, 0, 0), length.out = n), as.numeric(group == "KO"))
    })
    dimnames(data) <- list(sprintf("F%02d", seq_len(n)), samples)
    if (constant) {
        data[1L, ] <- 23.123456789
        data[2L, ] <- 17.7654321
        data[3L, ] <- ifelse(group == "WT", 20.1, 22.3) # differs between groups, does not vary within them
    }
    design <- data.frame(Run = samples, group = group, replicates = block, tech_rep_group = block,
        stringsAsFactors = FALSE)
    rownames(design) <- samples
    list(data = data, design = design, model = stats::model.matrix(~ 0 + group, design), block = block)
}
rcrEarlier <- list(MultiScholaR.replicate_estimate_rule = "all_features")
rcrQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}
rcrFits <- function(x, order = seq_len(ncol(x$data))) {
    design <- x$design[order, ]
    data <- x$data[, order]
    list(prot = rcrQuiet(fitProtDaBaseModel(data, stats::model.matrix(~ 0 + group, design), design, colnames(data),
            technical_replicate_id = "tech_rep_group"))$fit,
        lipid = rcrQuiet(fitLipidDaAssayModel(data, design, "~ 0 + group", "Run", "group", "tech_rep_group")),
        metab = rcrQuiet(fitMetabDaAssayModel(data, design, "~ 0 + group", "Run", "group", "tech_rep_group")))
}
rcrCorrelation <- function(x, order = seq_len(ncol(x$data))) {
    design <- x$design[order, ]
    data <- x$data[, order]
    c(prot = rcrQuiet(fitProtDaBaseModel(data, stats::model.matrix(~ 0 + group, design), design, colnames(data),
            technical_replicate_id = "tech_rep_group"))$consensus_correlation,
        lipid = rcrQuiet(fitLipidDaAssayModel(data, design, "~ 0 + group", "Run", "group", "tech_rep_group"))$consensus_correlation,
        metab = rcrQuiet(fitMetabDaAssayModel(data, design, "~ 0 + group", "Run", "group", "tech_rep_group"))$consensus_correlation)
}

# Printed for the comparison with the build before (the runner runs this file on both): values only, no assertion.
test_that("digests of the fits, for the comparison with the build before", {
    plain <- rcrData(FALSE)
    single <- rcrData(TRUE)
    single$design$replicates <- single$design$tech_rep_group <- single$design$Run
    cases <- list(none = plain)
    for (method in c("cyclicloess", "scale", "quantile")) {
        x <- rcrData(method == "quantile")
        x$data[] <- limma::normalizeBetweenArrays(x$data, method = method)
        cases[[method]] <- x
    }
    cases$no_replicates_constant_rows <- single
    for (name in names(cases)) {
        fits <- rcrFits(cases[[name]])
        for (omic in names(fits)) cat(sprintf("RCRDIGEST %s %s %s\n", name, omic, digest::digest(
            unclass(fits[[omic]])[c("coefficients", "stdev.unscaled", "sigma", "df.residual")])), file = stderr())
    }
    expect_length(cases, 5L)
})

test_that("only features without variation are left out, whatever the scale of the data", {
    x <- rcrData()
    x$data[4L, ] <- 23 + 1e-6 * rep(c(1, 2, 4, 3), 4L) * seq(1, 2, length.out = 16L) # very small, real variation
    x$data[5L, 1:15] <- NA # one value: nothing to measure it by, kept as before
    x$data[6L, ] <- NA
    x$data[7L, ] <- 0
    x$data[8L, ] <- 21 * (1 + .Machine$double.eps * rep(c(1, -1, 0, 2), 4L)) # rounding only
    x$data[9L, 1:4] <- NA; x$data[9L, -(1:4)] <- 19.5
    x$data[10L, 1L] <- -Inf
    kept <- MultiScholaR:::replicateCorrelationRows(x$data, x$model)
    expect_identical(unname(which(!kept)), c(1L, 2L, 3L, 7L, 8L, 9L))
    for (scale in c(1e-6, 1e6)) expect_identical(unname(MultiScholaR:::replicateCorrelationRows(x$data[-10L, ] * scale,
        x$model)), unname(kept[-10L]))
})

test_that("the estimate is made on the varying features in any sample order, and says how many were left out", {
    x <- rcrData()
    shuffled <- withr::with_seed(7L, sample(16L))
    expected <- limma::duplicateCorrelation(x$data[-(1:3), ], x$model, block = x$block)$consensus.correlation
    expect_gt(expected, 0.05)
    expect_equal(rcrCorrelation(x), c(prot = expected, lipid = expected, metab = expected))
    expect_equal(rcrCorrelation(x, shuffled), rcrCorrelation(x), tolerance = 1e-7)
    for (fit in rcrFits(x)) expect_identical(nrow(fit$coefficients), 60L) # they stay in the fit
    expect_identical(rcrQuiet(fitLipidDaAssayModel(x$data, x$design, "~ 0 + group", "Run", "group",
        "tech_rep_group"))$replicate_averaging$n_invariant_left_out, 3L)
    # the rule of a record made before: every feature
    withr::with_options(rcrEarlier, {
        expect_equal(unname(rcrCorrelation(x)), rep(limma::duplicateCorrelation(x$data, x$model,
            block = x$block)$consensus.correlation, 3L))
        expect_null(rcrQuiet(fitMetabDaAssayModel(x$data, x$design, "~ 0 + group", "Run", "group",
            "tech_rep_group"))$replicate_averaging$n_invariant_left_out)
    })
})

test_that("without such a feature nothing changes, and where none varies the estimate is made as before", {
    estimate <- MultiScholaR:::estimateReplicateCorrelation
    plain <- rcrData(FALSE)
    expect_identical(estimate(plain$data, plain$model, plain$block),
        limma::duplicateCorrelation(plain$data, plain$model, block = plain$block))
    none <- rcrData()
    none$data[] <- rep(seq(10, 24, length.out = 60L), 16L)
    before <- tryCatch(suppressWarnings(limma::duplicateCorrelation(none$data, none$model, block = none$block)),
        error = conditionMessage)
    after <- tryCatch(suppressWarnings(estimate(none$data, none$model, none$block)), error = conditionMessage)
    expect_identical(after, before)
    # varying features that give no estimate (one value each): all features, as before
    few <- rcrData()
    few$data <- few$data[1:4, ]
    few$data[4L, -1L] <- NA
    before <- tryCatch(suppressWarnings(limma::duplicateCorrelation(few$data, few$model, block = few$block)),
        error = conditionMessage)
    after <- tryCatch(suppressWarnings(estimate(few$data, few$model, few$block)), error = conditionMessage)
    expect_identical(after, before)
})

test_that("the saved-fit identity, the record and the replay name the rule only where features are left out", {
    x <- rcrData()
    token <- MultiScholaR:::workflowReplicateEstimateToken
    expect_identical(token(x$data, x$model), "varying_features_only")
    expect_null(token(rcrData(FALSE)$data, x$model))
    withr::with_options(rcrEarlier, expect_null(token(x$data, x$model)))
    rule <- MultiScholaR:::workflowReplicateEstimateRule
    one <- list(replicates_averaged = FALSE, n_invariant_left_out = 1L)
    expect_identical(rule(one), "varying_features_only")
    expect_identical(rule(list(LCMS_Pos = list(replicates_averaged = TRUE), GCMS = one)), "varying_features_only")
    expect_null(rule(list(replicates_averaged = FALSE)))
    expect_null(rule(NULL))
    options_of <- MultiScholaR:::workflowDaReplayRuleOptions
    name <- "MultiScholaR.replicate_estimate_rule"
    expect_identical(options_of(list())[[name]], "all_features")
    expect_identical(options_of(list(replicate_estimate_rule = "varying_features_only"))[[name]], "varying_features_only")
    expect_error(options_of(list(replicate_estimate_rule = "another")), class = "workflow_replay_invalid")
    text <- MultiScholaR:::daReplicateLeftOutText
    expect_identical(text(one), paste("1 feature did not vary at all around the fitted model and was not used to",
        "estimate the correlation between technical replicates; it stays in the analysis and the results."))
    expect_match(text(list(LCMS_Pos = list(replicates_averaged = TRUE), GCMS = list(replicates_averaged = FALSE,
        n_invariant_left_out = 3L))), "^GCMS: 3 features did not vary")
    expect_identical(text(list(replicates_averaged = FALSE)), "")
    expect_identical(text(NULL), "")
})

# ---- saved fit, record, replay, report and study_parameters on a session owner ----------------------------------------

rcrBorrow <- function(file) {
    env <- new.env(parent = parent.frame())
    for (e in parse(testthat::test_path(file))) {
        if (is.call(e) && (identical(e[[1L]], as.name("<-")) || identical(e[[1L]], as.name("for")))) eval(e, env)
    }
    env
}

# A lipidomics owner whose two assays have replicates of one unit that are alike and, on request, features that do not
# vary; the DA is run under `options`, and `da()` runs it again on the same owner.
rcrLipid <- function(root, constant, options = list(), shuffle = FALSE) {
    object <- lipidDeclarationsObject()
    design <- object@design_matrix
    unit <- match(design$tech_rep_group, unique(design$tech_rep_group))
    for (assay in names(object@lipid_data)) {
        table <- object@lipid_data[[assay]]
        table <- table[!duplicated(table$LipidName), , drop = FALSE]
        values <- log2(as.matrix(table[design$Run]))
        values <- values + withr::with_seed(5L, matrix(stats::rnorm(nrow(values) * max(unit), 0, 0.5), nrow(values)))[, unit]
        if (constant) {
            values[1L, ] <- 14.123456789
            values[2L, ] <- 17.7654321
            values[3L, ] <- ifelse(design$group == "WT", 15.1, 16.3)
        }
        table[design$Run] <- values
        if (shuffle) table <- table[c(setdiff(names(table), design$Run), withr::with_seed(7L, sample(design$Run)))]
        object@lipid_data[[assay]] <- table
    }
    fixture <- lipidDeclarationsOwner(root, object = object)
    owner <- fixture$owner
    da <- function(options = list()) rcrQuiet(withr::with_options(options, runLipidReferenceDaAnalysis(owner,
        getWorkflowStateReference(owner), list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05,
            treat_lfc_cutoff = 0), fixture$workflow$contrasts_tbl)))
    da(options)
    store_root <- dirname(dirname(list.files(fixture$source_dir, "^store[.]json$", recursive = TRUE, all.files = TRUE,
        full.names = TRUE)[[1L]]))
    list(manager = owner, workflow = fixture$workflow, design = object@design_matrix, da = da, long_table = "da_lipids_long", paths = fixture$paths,
        preconditions = c("initial", "lipid_raw_data_s4"), source_dir = fixture$source_dir, store_root = store_root,
        inputs = c(lipid_assay_1 = file.path(fixture$source_dir, "import_sources", "LCMS_Neg_export.txt"),
            lipid_assay_2 = file.path(fixture$source_dir, "import_sources", "LCMS_Pos_export.txt"),
            design_file = file.path(fixture$source_dir, "design_matrix.tab")))
}

# A proteomics LFQ owner with technical replicates and features that do not vary.
rcrProt <- function(root, options = list()) {
    x <- rcrData()
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, basename(root), "LFQ"), WorkflowState$new(audit_enabled = FALSE))
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("LFQ")
    wide <- data.frame(Protein.Ids = rownames(x$data), x$data, check.names = FALSE, stringsAsFactors = FALSE)
    rownames(wide) <- NULL
    design <- x$design
    rownames(design) <- NULL
    object <- ProteinQuantitativeData(protein_quant_table = wide, protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = wide$Protein.Ids, stringsAsFactors = FALSE), design_matrix = design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group", args = list())
    setDIAStepProvenance(manager, "design_builder", fixed = list(pivot = "protein x run", transform = "log2(x); 0 missing"))
    manager$saveState("protein_s4_initial", object, list(), "design")
    workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list()))
    contrasts <- data.frame(contrasts = "KO.vs.WT", full_format = "KO.vs.WT=groupKO-groupWT", friendly_names = "KO.vs.WT",
        stringsAsFactors = FALSE)
    da <- function(options = list()) rcrQuiet(withr::with_options(options, withDIAStateScope(manager, function() {
        da_data <- new.env(parent = emptyenv())
        da_data$current_s4_object <- getDIAStateReference(manager)
        da_data$contrasts_available <- contrasts$contrasts
        workflow$contrasts_tbl <- contrasts
        runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0),
            da_data, workflow, list(), contrasts = contrasts, publish = FALSE)
    })))
    da(options)
    list(manager = manager, workflow = workflow, design = design, da = da, long_table = "da_proteins_long",
        preconditions = c("initial", "protein_s4_initial"), inputs = character())
}

test_that("lipidomics: shuffled sample columns give the same DA table when some features do not vary", {
    skip_if_not(workflowOwnerCapable())
    kit <- rcrBorrow("test-kit201-treat-moderation.R")
    tables <- lapply(c(FALSE, TRUE), function(shuffle) {
        session <- rcrLipid(withr::local_tempdir(), TRUE, shuffle = shuffle)
        withr::defer(closeDIAStateAdapter(session$manager))
        lapply(kit$kit201DaTables(session$manager, session$long_table)$tables, function(table) {
            table <- as.data.frame(table)
            table[do.call(order, unname(as.list(Filter(is.character, table)))), sort(names(table))]
        })
    })
    expect_gt(length(tables[[1L]]), 0L)
    expect_equal(tables[[2L]], tables[[1L]], ignore_attr = TRUE)
})

test_that("metabolomics: shuffled sample columns give the same fit and table when some features do not vary", {
    x <- rcrData()
    shuffled <- withr::with_seed(7L, sample(16L))
    run <- function(order) {
        fit <- rcrQuiet(fitMetabDaAssayModel(x$data[, order], x$design[order, ], "~ 0 + group", "Run", "group",
            "tech_rep_group"))
        rcrQuiet(applyMetabDaContrasts(fit, "groupKO-groupWT"))$results
    }
    expect_equal(run(shuffled), run(seq_len(16L)))
})

for (rcrOmic in c("lipidomics", "proteomics")) local({
    omic <- rcrOmic
    test_that(sprintf("%s: a fit saved before is not served, and each record replays with its own rule", omic), {
        skip_if_not(workflowOwnerCapable())
        kit <- rcrBorrow("test-kit201-treat-moderation.R")
        replay <- rcrBorrow("test-ux-fix-model-replay.R")
        make <- if (identical(omic, "lipidomics")) function(root, options) rcrLipid(root, TRUE, options) else rcrProt
        root_old <- withr::local_tempdir()
        old <- make(root_old, rcrEarlier) # as the build before computed it
        withr::defer(closeDIAStateAdapter(old$manager))
        replay_old <- replay$.uxmr_replay(old, root_old)
        expect_null(replay_old$record$analyses$differential_abundance$model$replicate_estimate_rule)
        expect_identical(replay_old$replayed$tables, replay_old$origin$tables)

        # the project opened in this build: every saved identity carries the build, so nothing of the earlier one is served
        old$manager$.context$software <- paste(old$manager$.context$software, "next build")
        old$da()
        again <- kit$kit201DaTables(old$manager, old$long_table)
        expect_identical(as.character(unlist(again$model$replicate_estimate_rule)), "varying_features_only")
        expect_false(isTRUE(all.equal(kit$kit201PValues(again$tables), kit$kit201PValues(replay_old$origin$tables))))

        root_new <- withr::local_tempdir()
        new <- make(root_new, list())
        withr::defer(closeDIAStateAdapter(new$manager))
        replay_new <- replay$.uxmr_replay(new, root_new)
        model <- replay_new$record$analyses$differential_abundance$model
        expect_identical(as.character(unlist(model$replicate_estimate_rule)), "varying_features_only")
        expect_match(MultiScholaR:::daReplicateLeftOutText(model$replicate_averaging), "3 features did not vary")
        expect_identical(replay_new$replayed$tables, replay_new$origin$tables)
        expect_equal(kit$kit201PValues(again$tables), kit$kit201PValues(replay_new$origin$tables))

        folder <- withr::local_tempdir()
        written <- NULL
        rcrQuiet(withDIAStateScope(new$manager, function() written <<- createWorkflowArgsFromConfig("left out",
            source_dir_path = folder, workflow_data = new$workflow, omic_type = omic)))
        expect_match(paste(readLines(written), collapse = "\n"), "3 features did not vary at all around the fitted model")

        # the report's own functions on the record written above (`analysis_record.json` in `root_new`)
        template <- system.file("reports", if (identical(omic, "lipidomics")) "lipidomics/lipidomics_report.rmd" else
            "proteomics/LFQ_report.rmd", package = "MultiScholaR")
        lines <- readLines(template, warn = FALSE, encoding = "UTF-8")
        env <- new.env(parent = asNamespace("MultiScholaR"))
        for (start in grep("^Report[A-Za-z]* <- function", lines)) {
            end <- start + which(grepl("^\\}", lines[-seq_len(start)]))[[1L]]
            eval(parse(text = lines[start:end]), env)
        }
        env$report_source_dir <- root_new
        facts <- env$ReportRecordFacts(new$design, list())
        clause <- env$ReportBlockClause(list(report_facts = facts), per_assay = identical(omic, "lipidomics"))
        expect_match(clause, "3 features did not vary at all around the fitted model")
    })
})

test_that("lipidomics without such a feature: record, saved tables and results are the same under both rules", {
    skip_if_not(workflowOwnerCapable())
    kit <- rcrBorrow("test-kit201-treat-moderation.R")
    session <- rcrLipid(withr::local_tempdir(), FALSE, rcrEarlier)
    withr::defer(closeDIAStateAdapter(session$manager))
    before <- kit$kit201DaTables(session$manager, session$long_table)
    session$da()
    after <- kit$kit201DaTables(session$manager, session$long_table)
    expect_identical(after, before)
    expect_null(after$model$replicate_estimate_rule)
})
