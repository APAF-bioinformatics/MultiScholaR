# S-5 / VAL-1252: the run, the count before it, the quality-control figure and the integration input take the same
# internal standards: the pattern in the annotation column, with no built-in name patterns.

g116cRun <- function(omic, object, root) {
    lipid <- identical(omic, "lipidomics")
    fixture <- if (lipid) lipidDeclarationsOwner(root, object) else metabDeclarationsOwner(root, object)
    owner <- fixture$owner
    config <- fixture$workflow$config_list
    binding <- omicsDeclarationBindings()[[omic]]
    quiet <- function(code) {
        utils::capture.output(value <- suppressWarnings(suppressMessages(code)))
        value
    }
    quiet(if (lipid) {
        runLipidReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE)
        runLipidReferenceDuplicateResolution(owner, config, hydrate = FALSE)
        commitLipidReferenceStoreStep(owner, "lipid_qc_finalize", "lipid_qc_complete", config, "QC processing complete")
    } else {
        runMetabReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE)
        runMetabReferenceDuplicateResolution(owner, config, hydrate = FALSE)
        commitWorkflowOmicsStoreStep(owner, "metab_qc_finalize", "metab_qc_complete", config, "QC processing complete")
    })
    before <- readWorkflowOmicsState(binding, owner, owner$current_state)
    id <- methods::slot(before, binding$id_slot)
    ids <- function(object) lapply(methods::slot(object, binding$data_slot), function(table) as.character(table[[id]]))
    count <- omicsItsdCountBeforeRun(binding, owner, getWorkflowStateReference(owner), NULL)
    figure <- quiet(if (lipid) computeLipidFilteringMetrics(before) else computeMetabFilteringMetrics(before))
    marks <- omicsIntegrationInputStandards(binding, owner, list(), before)
    integration <- lapply(stats::setNames(names(ids(before)), names(ids(before))), function(assay) {
        table <- as.data.frame(methods::slot(before, binding$data_slot)[[assay]], check.names = FALSE)
        ids(before)[[assay]][marks$mark(assay, table, ids(before)[[assay]])]
    })
    quiet(if (lipid) runLipidReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE) else
        runMetabReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE))
    after <- readWorkflowOmicsState(binding, owner, owner$current_state)
    closeDIAStateAdapter(owner)
    list(count = unname(count),
        # The standards the run used are the rows it removed from the data.
        run = Map(function(had, has) sort(setdiff(had, has)), ids(before), ids(after)),
        figure = lapply(figure$metrics_list_this_step, function(assay) sort(as.character(assay$is_metrics$is_id))),
        integration = lapply(integration, sort))
}

for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    lipid <- identical(omic, "lipidomics")
    annotation <- if (lipid) "LipidClass" else "Ontology"
    object <- function() if (lipid) lipidDeclarationsObject() else metabDeclarationsObject()

    test_that(sprintf("%s: annotation ISTD with pattern ^IS_ is a standard nowhere (the figure fails before)", omic), {
        seen <- g116cRun(omic, object(), file.path(withr::local_tempdir(), "owner"))
        expect_identical(seen$count, c(0L, 0L))
        for (place in c("run", "figure", "integration")) {
            expect_identical(unname(lengths(seen[[place]])), c(0L, 0L), info = place)
        }
    })

    test_that(sprintf("%s: the run, the count, the figure and the integration input name the same standards (fails before)", omic), {
        named <- object()
        binding <- omicsDeclarationBindings()[[omic]]
        tables <- methods::slot(named, binding$data_slot)
        id <- methods::slot(named, binding$id_slot)
        expected <- lapply(tables, function(table) {
            sort(c(grep("^IS_.*_[12]$", table[[id]], value = TRUE)))
        })
        for (assay in names(tables)) {
            tables[[assay]][[annotation]][tables[[assay]][[id]] %in% expected[[assay]]] <- "IS_class"
        }
        methods::slot(named, binding$data_slot) <- tables
        seen <- g116cRun(omic, named, file.path(withr::local_tempdir(), "owner"))
        expect_identical(seen$count, c(2L, 2L))
        for (place in c("run", "figure", "integration")) expect_identical(seen[[place]], expected, info = place)
    })
})

for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    lipid <- identical(omic, "lipidomics")
    test_that(sprintf("%s: the filtering figure says in one sentence that no standard was found (fails before)", omic), {
        update <- if (lipid) updateLipidFiltering else updateMetaboliteFiltering
        object <- if (lipid) lipidDeclarationsObject() else metabDeclarationsObject()
        utils::capture.output(plots <- suppressWarnings(suppressMessages(update(object, "g116c_step", return_grid = FALSE,
            overwrite = TRUE))))
        expect_identical(plots$is_cv$labels$title, "Internal Standards CV")
        expect_match(gsub("\n", " ", plots$is_cv$layers[[1L]]$aes_params$label %||% ""),
            "^No internal standards were found, so there is nothing")
    })
})
