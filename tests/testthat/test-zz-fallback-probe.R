# Throwaway probe: does the run's internal-standard normalisation take ISTD-annotated rows when the pattern is ^IS_?
for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    lipid <- identical(omic, "lipidomics")
    test_that(paste("probe:", omic), {
        root <- withr::local_tempdir()
        fixture <- if (lipid) lipidDeclarationsOwner(file.path(root, "o")) else metabDeclarationsOwner(file.path(root, "o"))
        withr::defer(closeDIAStateAdapter(fixture$owner))
        owner <- fixture$owner
        config <- fixture$workflow$config_list
        binding <- omicsDeclarationBindings()[[omic]]
        prefix <- if (lipid) "lipid" else "metab"
        suppressWarnings(utils::capture.output({
            if (lipid) {
                runLipidReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE)
                runLipidReferenceDuplicateResolution(owner, config, hydrate = FALSE)
                commitLipidReferenceStoreStep(owner, "lipid_qc_finalize", "lipid_qc_complete", config, "QC processing complete")
            } else {
                runMetabReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE)
                runMetabReferenceDuplicateResolution(owner, config, hydrate = FALSE)
                commitMetabReferenceStoreStep(owner, "metab_qc_finalize", "metab_qc_complete", config, "QC processing complete")
            }
        }))
        count <- omicsItsdCountBeforeRun(binding, owner, getWorkflowStateReference(owner), NULL)
        messages <- character()
        withCallingHandlers(utils::capture.output({
            if (lipid) runLipidReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE) else
                runMetabReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE)
        }), message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") },
            warning = function(w) { messages <<- c(messages, conditionMessage(w)); invokeRestart("muffleWarning") })
        object <- readWorkflowOmicsState(binding, owner, owner$current_state)
        ids <- lapply(methods::slot(object, binding$data_slot), function(t) as.character(t[[methods::slot(object, binding$id_slot)]]))
        cat(sprintf("\nPROBE %s: count before run %s; state %s; IS_ rows left %s\n", omic, paste(count, collapse = " "),
            owner$current_state, paste(vapply(ids, function(x) sum(startsWith(x, "IS_")), 0L), collapse = " ")))
        cat(paste("PROBE message:", grep("ITSD", messages, value = TRUE), collapse = ""), sep = "\n")
        expect_true(TRUE)
    })
})
