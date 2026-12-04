# KIT-312 audit I-01 and I-05 (VAL-553, ticket section 3.5 and T5): in transcriptomics the supplied controls leave every
# reader after the RUVs step (the RUVIII export, the integration input, the integration export file, the stage matrices),
# and the RUVs step's kept-through-the-filters count is carried by its outcomes. By value, on the KIT-040 edge corpus.
# Needs the corpus manifest note (MULTISCHOLAR_TRX_MANIFEST_NOTE=1 from the run request; I-14).

k312TrxQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

k312TrxOwner <- function(env, protected = NULL) {
    skipWithoutTrxDeclReference()
    reference <- trxDeclReference("trx_edge_12", env = env)
    fixture <- trxDeclarationsOwner(withr::local_tempdir(.local_envir = env), reference$dir)
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    k312TrxQuiet(runTrxReferenceExpressionFilter(fixture$owner, list(), protected_features = protected))
    commitWorkflowOmicsStoreStep(fixture$owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC processing complete - ready for normalization")
    c(fixture, list(dir = reference$dir))
}

test_that("(KIT-312 T5 trx, I-01) the supplied controls are in no reader after the RUVs step; the RUVs outcomes count those the filters kept", {
    skip_if_not_installed("sva")
    probe <- k312TrxOwner(environment())
    filtered <- rownames(trxAssayInputs(readTrxWorkflowState(probe$owner, getWorkflowStateReference(probe$owner)))$counts)
    raw <- vroom::vroom(file.path(probe$dir, "counts.tsv"), show_col_types = FALSE)
    raw_ids <- as.character(raw[[1L]])
    values <- as.matrix(raw[, vapply(raw, is.numeric, NA), drop = FALSE])
    lost <- setdiff(raw_ids, filtered)
    lost <- lost[!is.na(lost)]
    lost <- lost[apply(values[match(lost, raw_ids), , drop = FALSE], 1L, stats::var) > 0]
    skip_if(length(lost) < 1L, "the corpus's filter removes no gene with variation")
    listed <- c(filtered[seq(1L, length(filtered), by = 7L)], utils::head(lost, 3L))
    listed <- listed[!is.na(listed) & nzchar(listed)]
    fixture <- k312TrxOwner(environment(), protected = listed)
    owner <- fixture$owner
    design <- trxRuvDesignParameters("supplied_controls", 2L, "user", ruv_control_ids = listed)
    run <- k312TrxQuiet(runTrxReferenceRuvs(owner, NULL, list(), design_parameters = design))
    removed <- run$value$outcomes$ruv_controls_removed
    expect_gt(length(removed), 0L)
    expect_true(all(removed %in% listed))
    # the kept count is a field of the RUVs outcomes (I-05), and is the rescued controls the filter recorded
    expect_gte(run$value$outcomes$ruv_control_count_kept_by_exemption, 1L)
    # the RUVIII export
    export <- k312TrxQuiet(runTrxReferenceRuviiiExport(owner, "group"))
    newY <- withWorkflowStateScope(owner, function() hydrateSavedWorkflowEntity(owner$.context$store, export$reference)$value$newY)
    expect_false(any(removed %in% colnames(newY)))
    expect_gt(ncol(newY), 0L)
    withWorkflowStateScope(owner, function() {
        source <- getWorkflowStateReference(owner)
        # the integration input, the corrected and the uncorrected matrix, with RUV applied
        input <- trxIntegrationInputSource(owner)
        expect_false(any(removed %in% input$corrected$feature_id))
        expect_false(any(removed %in% input$matrix$feature_id))
        expect_false(any(removed %in% input$features$feature_id))
        # the stage matrices after RUV hold one feature set
        x <- trxAssayInputs(readTrxWorkflowState(owner, source))
        for (stage in c("tmm", "ruvs", "ruviii")) expect_false(any(removed %in% rownames(trxStageMatrix(owner, source, stage, x))), info = stage)
        expect_identical(sort(rownames(trxStageMatrix(owner, source, "tmm", x))), sort(rownames(trxStageMatrix(owner, source, "ruviii", x))))
        # the integration export file
        path <- tempfile(fileext = ".tsv")
        trxWriteIntegrationExport(owner, list(), path)
        file_genes <- setdiff(names(vroom::vroom(path, show_col_types = FALSE, n_max = 1L)), "Run")
        expect_false(any(removed %in% file_genes))
        expect_identical(sort(file_genes), sort(colnames(newY)))
        # k of 0: the readers that take the TMM logCPM directly (the state's own branch is read as not applied)
        state <- trxIntegrationRuvState(owner)
        local_mocked_bindings(trxIntegrationRuvState = function(manager) utils::modifyList(state, list(applied = FALSE)))
        zero <- trxIntegrationInputSource(owner)
        expect_false(any(removed %in% zero$matrix$feature_id))
        expect_identical(sort(zero$matrix$feature_id), sort(input$corrected$feature_id))
        trxWriteIntegrationExport(owner, list(), path)
        expect_false(any(removed %in% setdiff(names(vroom::vroom(path, show_col_types = FALSE, n_max = 1L)), "Run")))
    })
})

test_that("(KIT-312 T5 trx) the helpers drop only what the step recorded: nothing for a state without the record", {
    m <- matrix(1:6, 3L, 2L, dimnames = list(c("a", "b", "c"), c("r1", "r2")))
    expect_identical(trxWithoutRemovedControls(m, character()), m)
    expect_identical(rownames(trxWithoutRemovedControls(m, c("b", "zz"))), c("a", "c"))
    expect_identical(trxRemovedControls(list(outcomes = list())), character())
    expect_identical(trxRemovedControls(list(outcomes = list(ruv_controls_removed = c("a", "b")))), c("a", "b"))
})
