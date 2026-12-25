exprs <- parse("test-kit320-batch-exact-se.R", keep.source = FALSE)
for (e in exprs) if (!(is.call(e) && as.character(e[[1L]])[1L] %in% c("test_that", "for"))) eval(e)

prDiff <- function(a, b, path = "") {
    if (identical(a, b)) return(character())
    if (is.list(a) && is.list(b) && !is.data.frame(a)) {
        keys <- union(names(a), names(b))
        if (length(keys)) {
            out <- unlist(lapply(keys, function(k) prDiff(a[[k]], b[[k]], paste0(path, "/", k))))
            if (length(out)) return(out)
        }
    }
    show <- function(x) paste(utils::capture.output(utils::str(x, give.attr = TRUE)), collapse = " ")
    sprintf("%s | origin: %s | replay: %s", path, substr(show(a), 1L, 300L), substr(show(b), 1L, 300L))
}

prCase <- function(omic, label, parameters, env, empty_config = FALSE) {
    binding <- omicsDeclarationBindings()[[omic]]
    fixture <- kit320OwnerFixture(omic, env)
    ruv <- kit320Quiet(runWorkflowOmicsReferenceRuv(binding, fixture$owner, parameters, if (empty_config) list() else fixture$workflow$config_list))
    kit320Quiet(runWorkflowOmicsReferenceDaAnalysis(binding, fixture$owner, ruv$reference, kit320DaSettings, fixture$contrasts))
    history <- unlist(fixture$owner$.context$snapshot$state_history)
    json <- file.path(withr::local_tempdir(.local_envir = env), "analysis_record.json")
    writeWorkflowAnalysisRecord(fixture$owner, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    harness <- new.env(parent = globalenv())
    sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), harness)
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    copy <- withr::local_tempdir(.local_envir = env)
    stopifnot(system2("cp", c("-a", file.path(fixture$source_dir, "."), copy)) == 0L)
    store_root <- dirname(dirname(list.files(fixture$source_dir, "^store[.]json$", recursive = TRUE, all.files = TRUE, full.names = TRUE)[[1L]]))
    copy_root <- file.path(copy, substring(store_root, nchar(fixture$source_dir) + 2L))
    prepared <- harness$kitPrepareReplayProject(copy_root, history[1:2], api)
    files <- list.files(fixture$source_dir, recursive = TRUE, full.names = TRUE)
    inputs <- Filter(function(input) is.character(input$basename) && any(basename(files) == input$basename), record$inputs)
    inputs <- stats::setNames(vapply(inputs, function(input) files[basename(files) == input$basename][[1L]], ""),
        vapply(inputs, function(input) input$role, ""))
    replay <- kit320Quiet(harness$kitReplayJourney(record, prepared, store_root, inputs, fixture$paths, withr::local_tempdir(.local_envir = env), api))
    identity <- readSavedStoreIdentity(file.path(prepared, ".workflow-entities", "store.json"))
    reopened <- newDIAStateAdapter(newWorkflowEntityStore(prepared, identity$project_id, identity$workflow_id), reopen = TRUE)
    withr::defer(closeDIAStateAdapter(reopened), envir = env)
    cat("\nPR|", omic, label, "| mismatches:", paste(replay$mismatches, collapse = ", "), "\n")
    for (state in unique(sub("/.*", "", replay$mismatches))) {
        read <- function(manager) {
            r <- hydrateSavedWorkflowCheckpoint(manager$.context$store, manager$.context$snapshot$states[[state]])
            config <- r$config
            if (is.list(config)) config$fasta_sha256 <- NULL
            list(slots = harness$kitCanonical(r$data$slots), dimensions = r$data$dimensions, config = harness$kitCanonical(config))
        }
        for (line in prDiff(read(fixture$owner), read(reopened))) cat("PR|", omic, label, "| differs:", line, "\n")
    }
    da <- identical(kit320DaTables(fixture$owner, binding$long_table), kit320DaTables(reopened, binding$long_table))
    cat("PR|", omic, label, "| DA tables identical:", da, "\n")
}

for (omic in c("lipidomics", "metabolomics")) test_that(paste("probe", omic), {
    env <- environment()
    factors <- function(design, k, rule) utils::modifyList(kit320BatchParameters, list(ruv_design = design, ruv_k = k, ruv_k_rule = rule),
        keep.null = TRUE)
    cases <- list(batch_in_model = kit320BatchParameters,
        factors_typed = factors("groups_all_features", 1L, "user")[setdiff(names(kit320BatchParameters), "ruv_batch_column")],
        factors_batch_typed = factors("groups_all_features_batch", 1L, "user"))
    estimated <- function(design) {
        out <- factors(design, NULL, NULL)
        out[c("ruv_k", "ruv_k_rule", "ruv_k_seed")] <- list(NULL)
        out
    }
    cases$factors_estimated <- estimated("groups_all_features")[setdiff(names(kit320BatchParameters), "ruv_batch_column")]
    cases$factors_batch_estimated <- estimated("groups_all_features_batch")
    for (label in names(cases)) for (empty in c(FALSE, TRUE)) {
        name <- paste0(label, if (empty) " (empty config)" else "")
        tryCatch(prCase(omic, name, cases[[label]], env, empty),
            error = function(error) cat("\nPR|", omic, name, "| ERROR:", conditionMessage(error), "\n"))
    }
    expect_true(TRUE)
})
