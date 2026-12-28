# G1-29 (VAL-1248): the Protein Replicate Filter requires values in as many groups as the Protein Intensity Filter's
# "Min Groups Required"; 2 when that filter was not applied, was undone or ran in strict mode.
library(testthat)

g129Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# Three groups of three runs. P_one has values in group a only, P_two in groups a and b, the others everywhere.
g129Object <- function(groups = c("a", "b", "c")) {
    group <- rep(groups, each = 3L)
    runs <- paste0(group, "_", seq_len(3L))
    design <- data.frame(Run = runs, group = group, replicates = runs, stringsAsFactors = FALSE)
    ids <- c(sprintf("P%03d", 1:20), "P_one", "P_two")
    values <- 20 + outer(seq_along(ids), seq_along(runs), \(i, j) (i - 1) / 10 + ((7 * i + 3 * j) %% 10) / 100)
    dimnames(values) <- list(ids, runs)
    values["P_one", group != groups[[1L]]] <- NA
    values["P_two", !group %in% utils::head(groups, 2L)] <- NA
    table <- data.frame(Protein.Ids = ids, values, row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
    ProteinQuantitativeData(protein_quant_table = table, design_matrix = design, sample_id = "Run", group_id = "group",
        technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = ids, stringsAsFactors = FALSE),
        args = list(globalParameters = list(workflow_type = "LFQ")))
}

g129Owner <- function(object, env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, paste0("g129-", basename(root)), "LFQ"),
        WorkflowState$new(audit_enabled = FALSE))
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("LFQ")
    paths <- list(protein_qc_dir = file.path(root, "pqc"), time_dir = file.path(root, "time"))
    for (path in paths) dir.create(path, showWarnings = FALSE)
    manager$.context$experiment_paths <- paths
    manager$saveState("protein_accession_cleaned", object, list(), "fixture")
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager
}

g129Workflow <- function(manager) list2env(list(state_manager = manager, qc_params = list(protein_qc = list())))

g129Intensity <- function(manager, min_groups, strict = FALSE) {
    g129Quiet(finishDIAReferenceProteinStep(g129Workflow(manager), computeDIAReferenceProteinIntensityFilter(manager,
        getDIAStateReference(manager), list(strict_mode = strict, min_reps_per_group = 2L, min_groups = min_groups,
            proteins_intensity_cutoff_percentile = 1)), publish = FALSE))
    manager$getState("protein_intensity_filtered")
}

g129Replicate <- function(manager, variant = "rows") {
    value <- g129Quiet(computeDIAReferenceProteinReplicateFilter(manager, getDIAStateReference(manager),
        list(grouping_variable = "group", parallel_cores = 1L), variant = variant))
    g129Quiet(completeDIAProteinAction(g129Workflow(manager), value, publish = FALSE))
    list(value = value, ids = sort(as.character(manager$getState("protein_replicate_filtered")@protein_quant_table$Protein.Ids)))
}

test_that("the replicate filter requires the groups of the intensity filter's Min Groups Required", {
    for (variant in c("rows", "whole")) {
        for (required in 1:3) {
            manager <- g129Owner(g129Object())
            g129Intensity(manager, required)
            result <- g129Replicate(manager, variant)
            info <- paste(variant, required)
            expect_identical("P_one" %in% result$ids, required <= 1L, info = info)
            expect_identical("P_two" %in% result$ids, required <= 2L, info = info)
            expect_true(all(sprintf("P%03d", 1:20) %in% result$ids), info = info)
            expect_match(paste(result$value$text, collapse = ""),
                sprintf("Groups required with at least 2 values: %d", required), fixed = TRUE, info = info)
        }
    }
})

test_that("the removed count counts proteins, not rows of a duplicated protein", {
    object <- g129Object()
    table <- object@protein_quant_table
    object@protein_quant_table <- rbind(table, table[table$Protein.Ids == "P_one", ])
    for (variant in c("rows", "whole")) {
        manager <- g129Owner(object)
        g129Intensity(manager, 3L)
        said <- paste(g129Replicate(manager, variant)$value$text, collapse = "")
        expect_match(said, "Removed: 2 proteins, 1 of them measured in one group only.", fixed = TRUE, info = variant)
    }
})

test_that("the start value 2 records nothing new; only another value is written to the object", {
    manager <- g129Owner(g129Object())
    filtered <- g129Intensity(manager, 2L)
    expect_null(filtered@args$removeProteinsWithOnlyOneReplicate$min_groups)
    manager <- g129Owner(g129Object())
    filtered <- g129Intensity(manager, 1L)
    expect_identical(filtered@args$removeProteinsWithOnlyOneReplicate$min_groups, 1L)
})

test_that("a skipped, strict or undone intensity filter leaves 2, and a rerun takes the latest value", {
    manager <- g129Owner(g129Object())
    skipped <- g129Replicate(manager)
    expect_false("P_one" %in% skipped$ids)
    expect_true("P_two" %in% skipped$ids)

    manager <- g129Owner(g129Object())
    g129Intensity(manager, 1L, strict = TRUE)
    expect_null(manager$getState("protein_intensity_filtered")@args$removeProteinsWithOnlyOneReplicate$min_groups)

    manager <- g129Owner(g129Object())
    g129Intensity(manager, 1L)
    selectDIAStateReference(manager, "protein_accession_cleaned")
    expect_null(manager$getState("protein_accession_cleaned")@args$removeProteinsWithOnlyOneReplicate$min_groups)
    expect_false("P_one" %in% g129Replicate(manager)$ids)

    manager <- g129Owner(g129Object())
    g129Intensity(manager, 1L)
    selectDIAStateReference(manager, "protein_accession_cleaned")
    g129Intensity(manager, 3L)
    expect_identical(g129Replicate(manager)$ids, sprintf("P%03d", 1:20))
})

test_that("with one group the start value still removes every protein and 1 keeps them", {
    manager <- g129Owner(g129Object("a"))
    expect_length(g129Replicate(manager)$ids, 0L)
    manager <- g129Owner(g129Object("a"))
    g129Intensity(manager, 1L)
    expect_length(g129Replicate(manager)$ids, 22L)
})

test_that("a record made before this version replays with 2 groups; a new one with its own number", {
    marker <- workflowReplayRuleMarkers$replicate_filter_groups
    expect_identical(marker$current, "intensity_filter")
    expect_true("replicate_filter_groups" %in% names(workflowOperationEntry("protein_intensity_filter")$declaration$fixed))
    manager <- g129Owner(g129Object())
    withr::with_options(stats::setNames(list(marker$earlier), marker$option), g129Intensity(manager, 1L))
    expect_null(manager$getState("protein_intensity_filtered")@args$removeProteinsWithOnlyOneReplicate$min_groups)
    expect_false("P_one" %in% g129Replicate(manager)$ids)
})

test_that("both tabs say that the number is shared", {
    replicate <- paste(as.character(mod_prot_qc_protein_replicate_ui("r")), collapse = " ")
    intensity <- paste(as.character(mod_prot_qc_protein_intensity_ui("q")), collapse = " ")
    expect_match(replicate, "'Min Groups Required' on the Protein Intensity Filter tab", fixed = TRUE)
    expect_match(intensity, "The last QC step, Protein Replicate Filter, uses this number too", fixed = TRUE)
    expect_false("replicate_filter" %in% vapply(getProtQcProteinModuleSpecs("DIA_LIMPA"), \(spec) spec$id, ""))
})

test_that("the replicate step records the number it used, also when it is 2 or the filter was strict", {
    for (run in list(list(groups = 1L, strict = FALSE, used = 1L), list(groups = 2L, strict = FALSE, used = 2L),
        list(groups = 1L, strict = TRUE, used = 2L))) {
        manager <- g129Owner(g129Object())
        g129Intensity(manager, run$groups, strict = run$strict)
        g129Replicate(manager)
        expect_identical(readDIAStateMetadata(manager)$config$outcomes$replicate_min_groups, run$used)
    }
})

test_that("the result says how many proteins were removed and how many were measured in one group only", {
    for (variant in c("rows", "whole")) {
        said <- function(manager) paste(g129Replicate(manager, variant)$value$text, collapse = "")
        # no intensity filter: P_one has values in one group only and goes
        manager <- g129Owner(g129Object())
        expect_match(said(manager), "Removed: 1 protein, 1 of them measured in one group only.",
            fixed = TRUE, info = variant)
        # one group in the data: every protein goes, and every one was measured in one group (the whole-object
        # control arm cannot hold a result with no protein)
        if (variant == "rows") {
            manager <- g129Owner(g129Object("a"))
            expect_match(said(manager), "Removed: 22 proteins, 22 of them measured in one group only.", fixed = TRUE)
        }
        # after the intensity filter has asked for three groups there is nothing left to remove
        manager <- g129Owner(g129Object())
        g129Intensity(manager, 3L)
        expect_match(said(manager), "Removed: no proteins.", fixed = TRUE, info = variant)
    }
})
