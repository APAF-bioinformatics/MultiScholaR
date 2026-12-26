# VAL-1254, proteomics: a saved session is loaded into an empty project or into its own analysis, after asking where files
# differ; another analysis is refused with nothing changed. The fixtures are those of the export repairs' tests.
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R")) {
    for (e in parse(testthat::test_path(file))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
    }
}

uxpExported <- function(envir = parent.frame(), method = "quantile") {
    fixture <- uxfOwner(envir)
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, method)
    writeLines("Study Parameters", file.path(fixture$paths$source_dir, "study_parameters.txt"))
    uxaExport(fixture, norm)
    fixture$norm <- norm
    fixture$archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    stopifnot(length(fixture$archive) == 1L)
    fixture
}

# Load a session file into the project of `paths`; `held` is the owner of the analysis that is open there.
uxpOpen <- function(paths, archive, replace = FALSE, held = WorkflowState$new(audit_enabled = FALSE), envir = parent.frame()) {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- held
    out <- list(status = "loaded", message = NULL)
    tryCatch({
        imported <- protNormCoreQuiet(openDIANativeSession(archive, paths$source_dir))
        arguments <- list(imported, workflow, session, paths$source_dir, paths)
        if (replace) arguments$replace <- TRUE
        out$view <- protNormCoreQuiet(do.call(adoptDIANativeSession, arguments))
        withr::defer(closeDIAStateAdapter(workflow$state_manager), envir = envir)
    }, prot_session_confirm = function(condition) {
        out$status <<- "asked"
        out$message <<- conditionMessage(condition)
    }, error = function(error) {
        out$status <<- "refused"
        out$message <<- cli::ansi_strip(conditionMessage(error))
    })
    out
}

uxpTree <- function(paths) {
    folders <- unique(unlist(paths[intersect(c("source_dir", "protein_qc_dir", "results_summary_dir"), names(paths))]))
    files <- unlist(lapply(folders, list.files, recursive = TRUE, all.files = TRUE, full.names = TRUE))
    files <- files[!grepl("[.]dia-native|[.]workflow", files)]
    stats::setNames(unname(tools::md5sum(files)), files)
}

uxpHeld <- function(fixture) {
    copy <- file.path(withr::local_tempdir(.local_envir = parent.frame()), basename(fixture$archive))
    file.copy(fixture$archive, copy)
    copy
}

# A real project's session archive carries no design file, and its analysis holds the id of its design table.
uxpDesigned <- function(envir = parent.frame(), design = "A", identity = NULL) {
    fixture <- uxfOwner(envir)
    if (!is.null(identity)) writeLines(identity, file.path(fixture$paths$source_dir, "session_project_id.txt"))
    withDIAStateScope(fixture$manager, function() {
        reference <- saveDIAOwnedValue(data.frame(Run = "s1", group = design), "design-cleaned-data", fixture$manager)
        snapshot <- fixture$manager$.context$snapshot
        snapshot$design_current <- reference
        publishDIAStateHead(fixture$manager$.context, snapshot)
    })
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    uxaExport(fixture, norm)
    fixture$archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    fixture
}

test_that("a project reopens its own session after it has normalised again, asking first", {
    uxfShiny()
    fixture <- uxpExported()
    table <- list.files(fixture$paths$protein_qc_dir, "normalised_results.*[.]tsv$", full.names = TRUE)[[1L]]
    saved <- unname(tools::md5sum(table))
    archive <- uxpHeld(fixture)
    uxaNormaliseWith(fixture, fixture$norm, "cyclicloess")
    later <- unname(tools::md5sum(table))
    expect_false(identical(later, saved))
    before <- uxpTree(fixture$paths)
    asked <- uxpOpen(fixture$paths, archive)
    expect_identical(asked$status, "asked")
    expect_match(asked$message, "moves those files into a folder named replaced_by_session_load", fixed = TRUE)
    expect_match(asked$message, "come from a later analysis", fixed = TRUE)
    expect_identical(uxpTree(fixture$paths), before)
    loaded <- uxpOpen(fixture$paths, archive, replace = TRUE)
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_identical(unname(tools::md5sum(table)), saved)
    aside <- list.files(fixture$paths$source_dir, "^replaced_by_session_load_", full.names = TRUE)
    expect_length(aside, 1L)
    expect_true(later %in% unname(tools::md5sum(list.files(aside, recursive = TRUE, full.names = TRUE))))
    expect_match(loaded$view$moved_aside_note, "were moved aside into", fixed = TRUE)
})

test_that("a session file without an identity is its project's own by its result tables", {
    uxfShiny()
    testthat::local_mocked_bindings(ensureTrxSessionProject = function(source_dir) NULL)
    fixture <- uxpExported()
    figure <- file.path(fixture$paths$protein_qc_dir, "proteomics_composite_QC_figure.png")
    writeLines("a figure made after the export", figure)
    Sys.setFileTime(figure, Sys.time() + 3600)
    loaded <- uxpOpen(fixture$paths, uxpHeld(fixture))
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_identical(readLines(figure), "a figure made after the export")
})

test_that("files that only add to the newest session ask nothing and stay; a table it does not hold is asked about", {
    uxfShiny()
    fixture <- uxpExported()
    summary_dir <- fixture$paths$results_summary_dir <- file.path(fixture$root, "results_summary", "proteomics")
    fixture$paths$da_output_dir <- file.path(fixture$root, "results", "proteomics", "da_proteins")
    added <- c(file.path(summary_dir, "Publication_tables", "copied.tsv"),
        file.path(summary_dir, "report.docx"), file.path(fixture$paths$protein_qc_dir, "a_later_figure.png"))
    for (path in added) {
        dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
        writeLines("added after the session was saved", path)
        Sys.setFileTime(path, Sys.time() + 3600)
    }
    before <- uxpTree(fixture$paths)
    loaded <- uxpOpen(fixture$paths, uxpHeld(fixture))
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_true(all(file.exists(added)))
    expect_identical(uxpTree(fixture$paths)[names(before)], before)
    expect_length(list.files(fixture$paths$source_dir, "^replaced_by_session_load"), 0L)
    later <- file.path(fixture$paths$da_output_dir, "a_later_comparison.tsv")
    dir.create(dirname(later), recursive = TRUE, showWarnings = FALSE)
    writeLines("protein\tq", later)
    Sys.setFileTime(later, Sys.time() + 3600)
    asked <- uxpOpen(fixture$paths, uxpHeld(fixture))
    expect_identical(asked$status, "asked", info = asked$message)
    expect_match(asked$message, "come from a later analysis", fixed = TRUE)
    expect_match(asked$message, "where they are kept", fixed = TRUE)
})

test_that("a session loads into an empty project, which then holds its identity", {
    uxfShiny()
    fixture <- uxpDesigned()
    paths <- fixture$paths
    root <- withr::local_tempdir()
    for (field in c("source_dir", "protein_qc_dir")) {
        paths[[field]] <- file.path(root, field)
        dir.create(paths[[field]])
    }
    # Every folder of the new project is its own, the figures' too.
    for (field in setdiff(grep("_dir$", names(paths), value = TRUE), c("source_dir", "protein_qc_dir"))) {
        paths[[field]] <- file.path(root, field)
        dir.create(paths[[field]])
    }
    loaded <- uxpOpen(paths, uxpHeld(fixture))
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_identical(list.files(paths$source_dir, "^replaced_by_session_load_"), character())
    # The project keeps an identity of its own and names, on a second line, the project whose analysis it took.
    lines <- readLines(file.path(paths$source_dir, "session_project_id.txt"))
    source_id <- readLines(file.path(fixture$paths$source_dir, "session_project_id.txt"), n = 1L)
    expect_false(identical(lines[[1L]], source_id))
    expect_true(startsWith(lines[[2L]], source_id))
    # So it takes the same session again after it has normalised again, asking first.
    table <- list.files(paths$protein_qc_dir, "normalised_results.*[.]tsv$", full.names = TRUE)[[1L]]
    write("another run", table, append = TRUE)
    again <- uxpOpen(paths, uxpHeld(fixture))
    expect_identical(again$status, "asked", info = again$message)
})

test_that("a project with another analysis and an extra figure refuses the session and changes nothing", {
    uxfShiny()
    fixture <- uxpExported()
    archive <- uxpHeld(fixture)
    paths <- fixture$paths
    root <- withr::local_tempdir()
    for (field in c("source_dir", "protein_qc_dir")) {
        paths[[field]] <- file.path(root, field)
        dir.create(paths[[field]])
    }
    writeLines(strrep("b", 64L), file.path(paths$source_dir, "session_project_id.txt"))
    writeLines("another project's figure", file.path(paths$protein_qc_dir, "another_analysis.png"))
    before <- uxpTree(paths)
    refused <- uxpOpen(paths, archive)
    expect_identical(refused$status, "refused")
    expect_match(refused$message, "holds a different analysis", fixed = TRUE)
    expect_match(refused$message, "another_analysis.png", fixed = TRUE)
    expect_match(refused$message, "Start another project", fixed = TRUE)
    expect_identical(uxpTree(paths), before)
    expect_identical(uxpOpen(paths, archive, replace = TRUE)$status, "refused")
    expect_identical(uxpTree(paths), before)
})

test_that("an empty project takes the same archive again without a design file, and no other analysis", {
    uxfShiny()
    fixture <- uxpDesigned()
    other <- uxpDesigned()
    identity <- readLines(file.path(fixture$paths$source_dir, "session_project_id.txt"), n = 1L)
    changed <- uxpDesigned(design = "B", identity = identity)
    paths <- fixture$paths
    root <- withr::local_tempdir()
    for (field in grep("_dir$", names(paths), value = TRUE)) {
        paths[[field]] <- file.path(root, field)
        dir.create(paths[[field]])
    }
    loaded <- uxpOpen(paths, uxpHeld(fixture))
    expect_identical(loaded$status, "loaded", info = loaded$message)
    # the session's design is written where the project has none
    expect_identical(list.files(paths$source_dir, "^(design_matrix|data_cln).*[.]tab$"), "design_matrix.tab")
    # As a new normalisation does: no result table is left that is byte-identical to the session's.
    for (table in list.files(c(paths$protein_qc_dir, paths$peptide_qc_dir, paths$da_output_dir), "[.]tsv$",
        full.names = TRUE, recursive = TRUE)) write("another run", table, append = TRUE)
    before <- uxpTree(paths)
    # Another project's session, and this project's identity with another design, are other analyses.
    for (archive in list(uxpHeld(other), uxpHeld(changed))) {
        refused <- uxpOpen(paths, archive)
        expect_identical(refused$status, "refused", info = refused$message)
        expect_identical(uxpTree(paths), before)
    }
    again <- uxpOpen(paths, uxpHeld(fixture))
    expect_identical(again$status, "asked", info = again$message)
    expect_identical(uxpTree(paths), before)
    # A design saved in this project since writes its own tables: the archive no longer matches.
    writeLines(c("Run\tgroup", "s1\tC"), file.path(paths$source_dir, "design_matrix.tab"))
    expect_identical(uxpOpen(paths, uxpHeld(fixture))$status, "refused")
})

# The `.rds` route (sessions written before the session archive): parity with lipidomics and metabolomics.
for (e in parse(testthat::test_path("test-workflow-native-session.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}

uxpLegacy <- function(envir = parent.frame()) {
    fixture <- makeDIANativeSessionFixture(withr::local_tempdir(.local_envir = envir))
    withr::defer(closeDIAStateAdapter(fixture$manager), envir = envir)
    value <- c(fixture$metadata, list(r6_complete_states = fixture$manager$states,
        r6_state_history = fixture$manager$getHistory(), r6_current_state_name = fixture$manager$current_state,
        current_s4_object = fixture$final, correlation_filtered_s4 = fixture$final))
    value$ruv_mode <- "automatic"
    value$export_timestamp <- Sys.time()
    value
}

uxpIngest <- function(value, paths, workflow = NULL, replace = FALSE, own = FALSE, envir = parent.frame()) {
    if (is.null(workflow)) {
        workflow <- new.env(parent = emptyenv())
        workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    }
    out <- list(status = "loaded", message = NULL, workflow = workflow)
    tryCatch({
        protNormCoreQuiet(ingestDIANativeLegacySession(value, workflow, makeDIANativeFixtureSession(), paths$source_dir,
            paths, replace, own))
        withr::defer(closeDIAStateAdapter(workflow$state_manager), envir = envir)
    }, prot_session_confirm = function(condition) {
        out$status <<- "asked"
        out$message <<- conditionMessage(condition)
    }, error = function(error) {
        out$status <<- "refused"
        out$message <<- cli::ansi_strip(conditionMessage(error))
    })
    out
}

test_that("an .rds loaded into an empty project writes the report's design files and keeps the run's RUV choice", {
    withr::local_options(multischolar.dia_native_sessions = TRUE)
    paths <- makeDIANativeGuiPaths(withr::local_tempdir())
    value <- uxpLegacy()
    loaded <- uxpIngest(value, paths)
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_true(file.exists(file.path(paths$source_dir, "design_matrix.tab")))
    expect_true(file.exists(file.path(paths$source_dir, "contrast_strings.tab")))
    manager <- loaded$workflow$state_manager
    metadata <- resolveDIAStateValue(manager$.context, manager$.context$native_metadata_reference)
    expect_identical(metadata$ruv_run_inputs, list(ruv_mode = "automatic"))
    expect_true(isTRUE(loaded$workflow$rds_session_loaded))
    # A later import's table is asked about and set aside.
    later <- file.path(paths$source_dir, "data_cln_second.tab")
    writeLines("a second import", later)
    Sys.setFileTime(later, Sys.time() + 3600)
    asked <- uxpIngest(value, paths, workflow = loaded$workflow, own = TRUE)
    expect_identical(asked$status, "asked", info = asked$message)
    again <- uxpIngest(value, paths, workflow = loaded$workflow, own = TRUE, replace = TRUE)
    expect_identical(again$status, "loaded", info = again$message)
    expect_false(file.exists(later))
})

# A session without a record opens unless its design differs from the project's (this project holds no design).
test_that("an .rds without a record opens beside a figure of no known analysis, which stays", {
    withr::local_options(multischolar.dia_native_sessions = TRUE)
    paths <- makeDIANativeGuiPaths(withr::local_tempdir())
    writeLines("another analysis", file.path(paths$protein_qc_dir, "another_analysis.png"))
    other <- file.path(paths$protein_qc_dir, "another_analysis.png")
    loaded <- uxpIngest(uxpLegacy(), paths)
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_identical(readLines(other), "another analysis")
})

test_that("an .rds whose design is another table is refused, and a failed attach keeps the open analysis", {
    withr::local_options(multischolar.dia_native_sessions = TRUE)
    paths <- makeDIANativeGuiPaths(withr::local_tempdir())
    value <- uxpLegacy()
    bad <- value
    bad$design_matrix <- mtcars
    before <- uxpTree(paths)
    refused <- uxpIngest(bad, paths)
    expect_identical(refused$status, "refused", info = refused$message)
    expect_identical(uxpTree(paths), before)
    loaded <- uxpIngest(value, paths)
    open <- loaded$workflow$state_manager
    testthat::local_mocked_bindings(attachDIAStateSession = function(...) stop("attach failed"))
    failed <- uxpIngest(value, paths, workflow = loaded$workflow, own = TRUE, replace = TRUE)
    expect_identical(failed$status, "refused")
    expect_identical(loaded$workflow$state_manager, open)
    expect_false(open$.context$store$closed)
})
