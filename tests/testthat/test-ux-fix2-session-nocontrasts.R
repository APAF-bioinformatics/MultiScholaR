library(testthat)

# A proteomics design saved without comparisons compared every pair of groups until 29 Dec 2026. Such a session must open again, in
# its own project and in an empty one, with no comparisons and the same differential values. Made-up data only.
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-ux-fix2-session-prot.R",
    "test-kit273-limpa-ruv-delivery.R")) {
    for (e in parse(testthat::test_path(file))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
    }
}

# A native owner holding a protein table: DIA with iq, DIA with limpa, TMT or label-free (the KIT-273 fixtures).
uxnOwner <- function(route, envir = parent.frame()) {
    if (identical(route, "DIA_LIMPA")) {
        fixture <- k273LimpaOwner(envir)
        fixture$manager$.context$session_format <- "native_v1"
        fixture$workflow$design_matrix <- k273Object(fixture, k273HeadRef(fixture))@design_matrix
    } else {
        fixture <- k273Owner(route, envir)
        fixture$manager$saveState("protein_replicate_filtered",
            makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small")), list(), "source")
    }
    fixture
}

# Every pair of groups, as the Differential abundance page offers them where the design names no comparison.
uxnPairs <- function(design) {
    utils::combn(paste0("group", unique(design$group)), 2L, function(x) paste0(x[[1L]], "-", x[[2L]]))
}

# The differential analysis as the tab runs it: the comparisons tested and every comparison's whole table.
uxnDa <- function(workflow, paths, design) {
    settings <- list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
    manager <- workflow$state_manager
    protNormCoreQuiet(withDIAStateScope(manager, function() {
        data <- new.env(parent = emptyenv())
        data$current_s4_object <- getDIAStateReference(manager)
        data$contrasts_available <- uxnPairs(design)
        manifest <- runDIAReferenceDaAnalysis(settings, data, workflow, paths, publish = FALSE)
        list(comparisons = manifest$contrasts$contrasts,
            tables = lapply(manifest$results, function(result) as.data.frame(materializeDIATable(manager$.context,
                result$tables$da_proteins_long, result$columns))))
    }))
}

uxnDaPaths <- function(paths) {
    paths$da_output_dir <- paths$da_output_dir %||% file.path(dirname(paths$protein_qc_dir), "da_proteins")
    paths
}

uxnEmptyProject <- function(envir = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = envir)
    paths <- list(source_dir = file.path(root, "scripts", "proteomics"),
        protein_qc_dir = file.path(root, "results", "proteomics", "protein_qc"),
        peptide_qc_dir = file.path(root, "results", "proteomics", "peptide_qc"),
        publication_graphs_dir = file.path(root, "results", "proteomics", "publication_graphs"))
    for (path in paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    paths
}

uxnExported <- function(route, envir = parent.frame(), contrasts = NULL) {
    fixture <- uxnOwner(route, envir)
    fixture$workflow$contrasts_tbl <- contrasts
    norm <- new.env(parent = emptyenv())
    if (identical(route, "DIA_LIMPA")) {
        stopifnot(is.na(k273Press(fixture, norm)), is.na(k273Correlate(fixture, norm, "in-process", 0.5)$error))
        k273RuvSkip(fixture, norm)
    } else uxaNormaliseWith(fixture, norm, "quantile")
    writeLines("Study Parameters", file.path(fixture$paths$source_dir, "study_parameters.txt"))
    exported <- uxaExport(fixture, norm)
    if (!length(list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$"))) print(list(route, exported,
        fixture$manager$current_state, list.files(fixture$paths$source_dir)))
    fixture$archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    stopifnot(length(fixture$archive) == 1L)
    fixture
}

for (route in c("DIA", "DIA_LIMPA", "TMT", "LFQ")) local({
    route <- route
    test_that(sprintf("%s: a session without comparisons opens in its own and in an empty project, same values", route), {
        uxfShiny()
        fixture <- uxnExported(route)
        design <- fixture$workflow$design_matrix
        localOldNoComparisonRun(as.vector(uxnPairs(design)))
        made <- uxnDa(fixture$workflow, uxnDaPaths(fixture$paths), design)
        expect_true(length(made$tables) > 0L && nrow(made$tables[[1L]]) > 0L)
        expect_identical(made$comparisons, as.vector(uxnPairs(design)))
        archive <- uxpHeld(fixture)
        for (where in list(fixture$paths, uxnEmptyProject())) {
            own <- identical(where, fixture$paths)
            session <- new.env(parent = emptyenv())
            session$userData <- new.env(parent = emptyenv())
            session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
            workflow <- new.env(parent = emptyenv())
            workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
            imported <- protNormCoreQuiet(openDIANativeSession(archive, where$source_dir))
            view <- protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, where$source_dir, where,
                replace = TRUE))
            withr::defer(closeDIAStateAdapter(workflow$state_manager))
            expect_null(view$contrasts_tbl, info = own)
            expect_false(file.exists(file.path(where$source_dir, "contrast_strings.tab")), info = own)
            workflow$contrasts_tbl <- view$contrasts_tbl
            workflow$design_matrix <- view$design_matrix
            workflow$config_list <- view$config_list
            loaded <- uxnDa(workflow, uxnDaPaths(where), view$design_matrix)
            expect_identical(loaded$comparisons, made$comparisons, info = own)
            expect_identical(loaded$tables, made$tables, info = own)
        }
    })
})

test_that("an empty comparisons table is accepted; one that is present is checked in full", {
    uxfShiny()
    fixture <- uxnExported("DIA", contrasts = data.frame(contrasts = character()))
    object <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    session <- list(current_s4_object = object, design_matrix = object@design_matrix,
        final_protein_count = 1L, final_sample_count = 1L)
    expect_true(validateProtDaFilteredSession(session))
    expect_true(validateProtDaFilteredSession(c(session, list(contrasts_tbl = data.frame()))))
    expect_true(validateProtDaFilteredSession(c(session, list(contrasts_tbl = data.frame(contrasts = character())))))
    expect_error(validateProtDaFilteredSession(c(session, list(contrasts_tbl = "grouptreated-groupcontrol"))),
        "valid contrasts table", fixed = TRUE)
    expect_error(validateProtDaFilteredSession(c(session, list(contrasts_tbl = data.frame(contrasts = "")))),
        "empty contrast", fixed = TRUE)
    expect_error(validateProtDaFilteredSession(c(session, list(contrasts_tbl = data.frame(contrasts =
        c("groupa-groupb", "groupa-groupb"))))), "duplicate", fixed = TRUE)
    loaded <- uxpOpen(uxnEmptyProject(), uxpHeld(fixture), replace = TRUE)
    expect_identical(loaded$status, "loaded", info = loaded$message)
})

# A project whose design was saved with comparisons after the session was exported without them: the session does not
# take those comparisons on.
test_that("comparisons added to the project after the export refuse the load, nothing changed", {
    uxfShiny()
    fixture <- uxnExported("DIA")
    archive <- uxpHeld(fixture)
    file <- file.path(fixture$paths$source_dir, "contrast_strings.tab")
    writeLines("grouptreated-groupcontrol", file)
    before <- uxpTree(fixture$paths)
    refused <- uxpOpen(fixture$paths, archive, replace = TRUE)
    expect_identical(refused$status, "refused", info = refused$message)
    expect_match(refused$message, "list of comparisons", fixed = TRUE)
    expect_identical(uxpTree(fixture$paths), before)
})

# A session of an earlier version (no record of the project's files) without comparisons, beside a list made since.
test_that("an earlier session without comparisons takes the project's list out of use and keeps a copy", {
    source_dir <- withr::local_tempdir()
    writeLines("Run\tgroup", file.path(source_dir, "design_matrix.tab"))
    writeLines("groupb-groupa", file.path(source_dir, "contrast_strings.tab"))
    said <- alignDIAEarlierSessionDesign(list(contrasts_tbl = NULL), source_dir)
    expect_match(paste(said, collapse = " "), paste("The session has none.", protDaNoComparisonText()), fixed = TRUE)
    expect_false(file.exists(file.path(source_dir, "contrast_strings.tab")))
    expect_true(file.exists(file.path(source_dir, "design_matrix.tab")))
    kept <- list.files(source_dir, "^earlier_design_", full.names = TRUE)
    expect_identical(readLines(file.path(kept, "contrast_strings.tab")), "groupb-groupa")
    expect_length(alignDIAEarlierSessionDesign(list(contrasts_tbl = NULL), source_dir), 1L)
})

test_that("results of a session without comparisons belong only to every pair of its groups", {
    session <- list(design_matrix = data.frame(Run = paste0("r", 1:6), group = rep(c("a", "b", "c"), 2)))
    results <- function(x) list(parameters = list(formula = "~ 0 + group", qvalue = 0.05, lfc = 0), contrasts = data.frame(contrasts = x))
    every <- c("groupa-groupb", "groupa-groupc", "groupb-groupc")
    expect_true(diaSessionResultsBelong(results(every), session, "~ 0 + group"))
    expect_false(diaSessionResultsBelong(results("groupb-groupa"), session, "~ 0 + group"))
    expect_false(diaSessionResultsBelong(results(every[1:2]), session, "~ 0 + group"))
    # the fitted table's order of groups decides the direction of each pair
    reordered <- session$design_matrix[6:1, ]
    expect_true(diaSessionResultsBelong(results(c("groupc-groupb", "groupc-groupa", "groupb-groupa")), session,
        "~ 0 + group", reordered))
})

test_that("an earlier version's .rds without comparisons sets the project's list aside", {
    withr::local_options(multischolar.dia_native_sessions = TRUE)
    for (file in c("test-workflow-native-session.R", "test-ux-fix2-session-prot.R")) {
        for (e in parse(testthat::test_path(file))) {
            if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
        }
    }
    paths <- makeDIANativeGuiPaths(withr::local_tempdir())
    value <- uxpLegacy()
    value$contrasts_tbl <- NULL
    file <- file.path(paths$source_dir, "contrast_strings.tab")
    writeLines("grouptreated-groupcontrol", file)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    loaded <- protNormCoreQuiet(ingestDIANativeLegacySession(value, workflow, makeDIANativeFixtureSession(),
        paths$source_dir, paths, FALSE, FALSE))
    withr::defer(closeDIAStateAdapter(workflow$state_manager))
    expect_false(file.exists(file))
    kept <- list.files(paths$source_dir, "^earlier_design_", full.names = TRUE)
    expect_length(kept, 1L)
    expect_identical(readLines(file.path(kept, "contrast_strings.tab")), "grouptreated-groupcontrol")
    expect_match(paste(attr(loaded, "note")), protDaNoComparisonText(), fixed = TRUE)
})

test_that("in the window that exported, comparisons all removed since refuse the load; elsewhere they are written", {
    folder <- withr::local_tempdir()
    view <- list(design_matrix = data.frame(Run = "r1", group = "a"),
        contrasts_tbl = data.frame(contrasts = "groupa-groupb"), project_inputs = list(contrasts = "held"))
    expect_true(assertDIASessionDesignCurrent(view, folder))
    expect_error(assertDIASessionDesignCurrent(view, folder, openHere = TRUE), "No comparison is saved", fixed = TRUE)
})

test_that("a refusal over the comparisons alone names a way that works; none saved says to add one", {
    folder <- withr::local_tempdir()
    view <- list(design_matrix = data.frame(Run = "r1", group = "a"),
        contrasts_tbl = data.frame(contrasts = "groupa-groupb"),
        project_inputs = list(contrasts = "held", project = normalizePath(folder, winslash = "/")))
    # reopened after the application was closed: all comparisons removed since the file was written, the design kept
    utils::write.table(view$design_matrix, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE,
        quote = FALSE)
    expect_error(assertDIASessionDesignCurrent(view, folder), "make a new, empty project and load this session there",
        fixed = TRUE)
    expect_error(assertDIASessionDesignCurrent(view, folder, openHere = TRUE),
        paste("Nothing was changed.", protDaNoComparisonText()), fixed = TRUE)
    writeLines("groupb-groupa", file.path(folder, "contrast_strings.tab"))
    expect_error(assertDIASessionDesignCurrent(view, folder, openHere = TRUE),
        "Nothing was changed. The analysis can go on with the comparisons on the Design page.", fixed = TRUE)
})

test_that("an emptied or re-made project of the same folder name takes the session; a saved design without comparisons does not", {
    root <- withr::local_tempdir()
    folder <- file.path(root, "project")
    dir.create(folder)
    view <- list(design_matrix = data.frame(Run = "r1", group = "a"),
        contrasts_tbl = data.frame(contrasts = "groupa-groupb"),
        project_inputs = list(design = "held", contrasts = "held",
            project = normalizePath(folder, winslash = "/")))
    # Overwrite Project: the folder is there and holds nothing of the analysis
    expect_true(assertDIASessionDesignCurrent(view, folder))
    # data imported, no design saved yet
    writeLines("[general]", file.path(folder, "config.ini"))
    expect_true(assertDIASessionDesignCurrent(view, folder))
    # deleted and made again
    unlink(folder, recursive = TRUE)
    dir.create(folder)
    expect_true(assertDIASessionDesignCurrent(view, folder))
    # a saved design whose comparisons were all removed
    utils::write.table(view$design_matrix, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE,
        quote = FALSE)
    view$project_inputs$design <- NULL
    refusal <- tryCatch(assertDIASessionDesignCurrent(view, folder), saved_entity_conflict = conditionMessage)
    refusal <- cli::ansi_strip(refusal)
    expect_match(refusal, "The list of comparisons in this project changed", fixed = TRUE)
    expect_match(refusal, "make a new, empty project and load this session there", fixed = TRUE)
    expect_false(grepl("Quality Control", refusal, fixed = TRUE))
})
