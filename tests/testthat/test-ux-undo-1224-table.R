# UX review round two, G1-06: after an Undo no later step may use the undone table. Synthetic data, the DIA with
# limpa owner of helper-prot-norm-core.R. Undo below the saved design's table is stopped (G1-34, the floor).

undo1224Quiet <- function(code) suppressWarnings(suppressMessages(code))

# Normalisation and the correlation Skip on the limpa owner, as the tab runs them.
undo1224Normalised <- function(envir = parent.frame()) {
    fixture <- protNormW1LimpaOwner(envir = envir)
    norm <- new.env(parent = emptyenv())
    undo1224Quiet(runDIAReferenceLimpaNormalisationPassThrough(list(), fixture$workflow, norm,
        function(reference) invisible(NULL)))
    undo1224Correlate(fixture, norm)
    fixture$norm <- norm
    fixture
}
undo1224Correlate <- function(fixture, norm) undo1224Quiet(withDIAStateScope(fixture$manager, function() {
    source <- diaCorrelationSource(fixture$manager, norm)
    commit <- diaCorrelationCommit(fixture$manager, source, 0.5, TRUE)
    if (!is.null(commit)) commitDIAReferenceState(fixture$manager, commit$state_name, commit$checkpoint,
        commit$config, commit$description)
    norm$correlation_filtered_obj <- source
    norm$correlation_filtering_complete <- TRUE
}))
undo1224Head <- function(fixture) withDIAStateScope(fixture$manager, function() getDIAStateReference(fixture$manager))
undo1224Components <- function(fixture, reference) withDIAStateScope(fixture$manager, function()
    readDIAStateMetadata(fixture$manager, reference)$data$components)

# The Peptide Count Filter undone and applied again, stricter until the table differs from the one used before.
undo1224Refilter <- function(fixture) {
    before <- undo1224Components(fixture, fixture$norm$normalization_input_reference)
    for (threshold in 2:20) {
        undo1224Quiet(withDIAStateScope(fixture$manager, function() {
            selectDIAStateReference(fixture$manager, "protein_normalised")
            value <- computeDIAReferenceProteinPeptideCountFilter(fixture$manager, getDIAStateReference(fixture$manager),
                list(num_peptides_per_protein_thresh = threshold, num_peptidoforms_per_protein_thresh = threshold))
            setDIAStepProvenance(fixture$manager, "protein_peptide_count_filter", "whole",
                c("num_peptides_per_protein_thresh", "num_peptidoforms_per_protein_thresh"), NULL, values = value$config[1:2])
            finishDIAReferenceProteinStep(fixture$workflow, value, publish = FALSE)
        }))
        if (!identical(undo1224Components(fixture, undo1224Head(fixture)), before)) return(invisible(threshold))
    }
    stop("no threshold changes the fixture's table")
}

# "Run Normalization & RUV" on DIA with limpa: the tab first leaves an undone table's results behind.
undo1224Normalise <- function(fixture) undo1224Quiet({
    withDIAStateScope(fixture$manager, function() returnDIALimpaToQcTable(fixture$manager, fixture$norm))
    runDIAReferenceLimpaNormalisationPassThrough(list(), fixture$workflow, fixture$norm,
        function(reference) invisible(NULL))
})

# The covariates button with the RUV choice "skip" or "covariates"; what the page was told.
undo1224Press <- function(fixture, mode) {
    said <- new.env(parent = emptyenv())
    said$notes <- character()
    undo1224Quiet(runProtNormRuvCovariatesObserver(list(ruv_mode = mode), new.env(parent = emptyenv()),
        fixture$workflow, fixture$norm, fixture$paths, "proteomics", "core", function(...) NULL, function() "group",
        renderTextFn = function(expr, ...) expr,
        showNotificationFn = function(ui, ...) said$notes <- c(said$notes, paste(ui, collapse = " ")),
        messageFn = function(...) invisible(NULL)))
    said$notes
}

test_that("G1-06: after a filter is redone, the covariates step refuses and keeps the current table (limpa)", {
    for (mode in c("covariates", "skip")) {
        fixture <- undo1224Normalised()
        undo1224Refilter(fixture)
        head <- undo1224Head(fixture)
        notes <- undo1224Press(fixture, mode)
        expect_match(paste(notes, collapse = " "), "has changed since normalisation was last run", info = mode)
        expect_false(any(grepl("Ready for differential expression", notes)), info = mode)
        expect_identical(fixture$manager$current_state, "peptide_count_filtered", info = mode)
        expect_identical(undo1224Head(fixture)$entity_id, head$entity_id, info = mode)
        expect_null(fixture$norm$ruv_covariates_input_reference, info = mode)
    }
    # Nothing is stored either when the source alone is asked for.
    fixture <- undo1224Normalised()
    undo1224Refilter(fixture)
    expect_error(withDIAStateScope(fixture$manager, function() diaRuvCovariatesSource(fixture$manager, fixture$norm)),
        "has changed since")
    # Normalising again is not enough: the correlation filter has to be applied to the new table too.
    undo1224Normalise(fixture)
    expect_error(withDIAStateScope(fixture$manager, function() diaRuvCovariatesSource(fixture$manager, fixture$norm)),
        "has changed since")
    undo1224Correlate(fixture, fixture$norm)
    source <- withDIAStateScope(fixture$manager, function() diaRuvCovariatesSource(fixture$manager, fixture$norm))
    expect_identical(undo1224Components(fixture, source), undo1224Components(fixture,
        fixture$norm$normalization_input_reference))
})

test_that("G1-06: a project that already used the undone table is repaired by normalising again", {
    fixture <- undo1224Normalised()
    old <- fixture$norm$normalization_input_reference
    undo1224Refilter(fixture)
    current <- undo1224Head(fixture)
    # What the earlier version stored: a RUV state made from the old table on top of the new one.
    undo1224Quiet(withDIAStateScope(fixture$manager, function() fixture$manager$saveState("ruv_covariates",
        resolveDIAStateValue(fixture$manager$.context, old)$data, list(), "undone table")))
    undo1224Normalise(fixture)
    expect_identical(fixture$norm$normalization_input_reference$entity_id, current$entity_id)
    expect_false("ruv_covariates" %in% diaStateHistory(fixture$manager))
})

test_that("G1-06: with every step undone, normalisation refuses instead of taking the remembered table", {
    fixture <- protNormCoreOwner()
    norm <- new.env(parent = emptyenv())
    norm$normalization_input_reference <- undo1224Head(fixture)
    fixture$manager$state_history <- list("initial")
    fixture$manager$current_state <- "initial"
    expect_error(withDIAStateScope(fixture$manager, function() diaNormalizationSource(fixture$manager, norm)),
        "All Quality Control steps were undone, so there is no table to normalise")
})

test_that("G1-06, G1-34: Undo stops at the saved design's table", {
    fake <- function(history) list(getHistory = function() as.list(history))
    for (design in c("raw_data_s4", "protein_s4_initial")) {
        expect_null(qcUndoPlan(fake(c("initial", design))), info = design)
        expect_identical(qcUndoLabel(fake(c("initial", design))), "Nothing to undo on this tab", info = design)
    }
    expect_identical(qcUndoPlan(fake(c("initial", "raw_data_s4", "qvalue_filtered")))$back, "raw_data_s4")
})
