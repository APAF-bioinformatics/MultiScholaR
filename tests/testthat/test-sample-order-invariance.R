# Values follow the sample NAME, not the column position: the same input with its sample columns (or, for a long report,
# its runs) in another order gives the same normalised values per sample and the same differential analysis table. The
# design stays in its own order, so anything that pairs the two by position shows. Sums are taken in another order, hence
# the default tolerance of `expect_equal`. Transcriptomics is in test-trx-kernels.R (KIT-093, shuffled columns).

orderBorrow <- function(file) {
    env <- new.env(parent = parent.frame())
    for (e in parse(testthat::test_path(file))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
    }
    env
}
orderQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}
orderShuffled <- function(runs) {
    shuffled <- withr::with_seed(7L, sample(runs))
    stopifnot(!identical(shuffled, runs), !identical(shuffled, rev(runs)))
    shuffled
}
# Columns by name; a long result also has its rows put in the order of its text columns.
orderByName <- function(table, rows = FALSE) {
    table <- as.data.frame(table)
    table <- table[sort(names(table))]
    if (rows) {
        text <- Filter(function(column) is.character(column) || is.factor(column), table)
        table <- table[do.call(order, unname(as.list(text))), , drop = FALSE]
    }
    rownames(table) <- NULL
    table
}

# ---- lipidomics and metabolomics -------------------------------------------------------------------------------------

orderMoleculeRun <- function(omic, shuffle, env = parent.frame()) {
    lipid <- identical(omic, "lipidomics")
    slot_name <- if (lipid) "lipid_data" else "metabolite_data"
    object <- (if (lipid) lipidDeclarationsObject else metabDeclarationsObject)()
    runs <- object@design_matrix$Run
    if (shuffle) {
        order <- orderShuffled(runs)
        methods::slot(object, slot_name) <- lapply(methods::slot(object, slot_name), function(assay)
            assay[c(setdiff(names(assay), runs), order)])
    }
    for (assay in methods::slot(object, slot_name)) {
        stopifnot(identical(intersect(names(assay), runs), if (shuffle) orderShuffled(runs) else runs))
    }
    fixture <- (if (lipid) lipidDeclarationsOwner else metabDeclarationsOwner)(withr::local_tempdir(.local_envir = env), object)
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    journey <- orderQuiet((if (lipid) lipidDeclarationsJourney else metabDeclarationsJourney)(fixture))
    states <- setdiff(diaStateHistory(fixture$owner), "initial")
    values <- orderQuiet(lapply(stats::setNames(states, states), function(state)
        lapply(methods::slot(fixture$owner$getState(state), slot_name), orderByName)))
    list(values = values, da = orderByName(journey$da$results[[if (lipid) "da_lipids_long" else "da_metabolites_long"]], TRUE))
}

for (omic in c("lipidomics", "metabolomics")) {
    test_that(sprintf("%s: shuffled sample columns give the same values per sample and the same DA table", omic), {
        skip_if_not(workflowOwnerCapable())
        plain <- orderMoleculeRun(omic, FALSE)
        shuffled <- orderMoleculeRun(omic, TRUE)
        expect_true(any(grepl("_ruv", names(plain$values))))
        expect_identical(names(shuffled$values), names(plain$values))
        for (state in names(plain$values)) expect_equal(shuffled$values[[state]], plain$values[[state]], info = state)
        expect_gt(nrow(plain$da), 0L)
        expect_equal(shuffled$da, plain$da)
    })
}

# ---- proteomics ------------------------------------------------------------------------------------------------------

orderContrasts <- data.frame(contrasts = "treated.vs.control", full_format = "treated.vs.control=grouptreated-groupcontrol",
    friendly_names = "treated.vs.control", stringsAsFactors = FALSE)

# The head's protein table and, where the route has it, limpa's expression matrix.
orderProteinValues <- function(fixture) {
    manager <- fixture$manager
    withDIAStateScope(manager, function() {
        object <- resolveDIAStateValue(manager$.context, getDIAStateReference(manager))$data
        if (!isS4(object)) object <- rebuildDIACheckpointObject(manager$.context, object, TRUE, list())
        table <- as.data.frame(object@protein_quant_table)
        expression <- object@args$limpa_dpc_quant_results$quantified_elist$E
        list(table = orderByName(table[order(table[[object@protein_id_column]]), ]),
            expression = if (!is.null(expression)) expression[sort(rownames(expression)), sort(colnames(expression))])
    })
}

orderProteinDa <- function(fixture) {
    da <- new.env(parent = emptyenv())
    fixture$workflow$contrasts_tbl <- orderContrasts
    da$contrasts_available <- orderContrasts$contrasts
    da$current_s4_object <- withDIAStateScope(fixture$manager, function() getDIAStateReference(fixture$manager))
    orderQuiet(withDIAStateScope(fixture$manager, function() {
        manifest <- runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05,
            treat_lfc_cutoff = 0), da, fixture$workflow, fixture$paths, contrasts = orderContrasts, publish = FALSE)
        orderByName(readDIAContrastOutput(manifest$results[[1L]], "da_proteins_long")$da_proteins_long, TRUE)
    }))
}

# Label-free, TMT and classic DIA: the protein table's sample columns shuffled before quality control, then the tab's
# normalisation with RUV-III, the correlation filter and the differential analysis.
orderClassicRun <- function(prot, type, shuffle, env = parent.frame()) {
    fixture <- prot$kit225Owner(type, envir = env)
    runs <- fixture$original@design_matrix$Run
    if (shuffle) {
        table <- fixture$original@protein_quant_table
        fixture$original@protein_quant_table <- table[c(setdiff(names(table), runs), orderShuffled(runs))]
    }
    stopifnot(identical(intersect(names(fixture$original@protein_quant_table), runs),
        if (shuffle) orderShuffled(runs) else runs))
    orderQuiet(prot$kit225LabelFreeChain(fixture))
    norm <- new.env(parent = emptyenv())
    prot$kit225Click(fixture, norm, "manual")
    prot$kit225Correlation(fixture, norm)
    list(history = prot$kit225History(fixture), values = orderProteinValues(fixture), da = orderProteinDa(fixture))
}

for (type in c("DIA", "LFQ", "TMT")) {
    test_that(sprintf("proteomics %s: shuffled sample columns give the same values per sample and the same DA table", type), {
        skip_if_not(workflowOwnerCapable())
        prot <- orderBorrow("test-kit225-prot-norm-reset-source.R")
        plain <- orderClassicRun(prot, type, FALSE)
        shuffled <- orderClassicRun(prot, type, TRUE)
        expect_true("ruv_corrected" %in% plain$history)
        expect_identical(shuffled$history, plain$history)
        expect_equal(shuffled$values, plain$values)
        expect_gt(nrow(plain$da), 0L)
        expect_equal(shuffled$da, plain$da)
    })
}

# DIA with limpa: the runs of the precursor report in another order, then the rollup, limpa's quantification, the
# normalisation tab (pass-through, correlation filter, RUV-III covariates) and the differential analysis.
orderLimpaRun <- function(limpa, shuffle, env = parent.frame()) {
    precursors <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    runs <- precursors@design_matrix$Run
    if (shuffle) {
        report <- precursors@peptide_data
        precursors@peptide_data <- report[order(match(report$Run, orderShuffled(runs))), ]
    }
    stopifnot(identical(unique(precursors@peptide_data$Run), if (shuffle) orderShuffled(runs) else runs))
    limpa$k276Cache$quantified <- orderQuiet(proteinMissingValueImputationLimpa(log2TransformPeptideMatrix(
        calcPeptideMatrix(rollUpPrecursorToPeptide(precursors, core_utilisation = NA))), dpc_slope = 0.8, verbose = FALSE,
        chunk = 1000, engine = "limpa"))
    fixture <- limpa$k276Start("in process", envir = env)
    norm <- new.env(parent = emptyenv())
    limpa$k276Journey(fixture, norm, "in process", c("P", "C", "K"))
    list(history = limpa$k276History(fixture), values = orderProteinValues(fixture), da = orderProteinDa(fixture))
}

test_that("proteomics DIA with limpa: shuffled runs give the same values per sample and the same DA table", {
    skip_if_not(workflowOwnerCapable())
    skip_if_not_installed("limpa")
    skip_if_not_installed("mixOmics")
    limpa <- orderBorrow("test-kit276-ruv-superseded.R")
    plain <- orderLimpaRun(limpa, FALSE)
    shuffled <- orderLimpaRun(limpa, TRUE)
    expect_false(is.null(plain$values$expression))
    expect_identical(shuffled$history, plain$history)
    expect_equal(shuffled$values, plain$values)
    expect_gt(nrow(plain$da), 0L)
    expect_equal(shuffled$da, plain$da)
})
