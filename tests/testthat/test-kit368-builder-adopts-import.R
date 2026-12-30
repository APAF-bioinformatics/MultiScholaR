# KIT-368: after a committed import of a design (Import Existing Design: the design-only import and the two resume
# imports) the design builder shows and holds the imported design. Before, the builder was seeded only when the data
# changed or on Reset, so it kept its old table. The frame's import signal (`signalOmicsDesignImported`) is set by the
# import routes only (never by a builder Save); the builder adopts the design: its table on the runs of the data, the
# groups and factors in the recorded group order (KIT-359), the contrasts. Reset is unchanged.

kit368Events <- function(env = parent.frame()) {
    seen <- new.env(parent = emptyenv())
    seen$events <- character()
    testthat::local_mocked_bindings(
        showNotification = function(ui, ..., type = "default", duration = 5, id = NULL) {
            seen$events <- c(seen$events, sprintf("%s: %s", type, paste(as.character(ui), collapse = " ")))
            invisible(NULL)
        },
        removeNotification = function(id, ...) invisible(NULL),
        showModal = function(ui, ...) invisible(NULL),
        removeModal = function(...) invisible(NULL),
        .package = "shiny", .env = env)
    seen
}

# A design table as the builder holds it: `group` is also factor1; replicate numbers count within a group.
kit368Design <- function(runs, groups) {
    tibble::tibble(Run = runs, group = groups, factor1 = groups, factor2 = NA_character_, factor3 = NA_character_,
        batch = NA_character_, replicates = as.integer(stats::ave(seq_along(runs), groups, FUN = seq_along)),
        tech_reps = NA_integer_)
}

# What an import route does once its design is committed: the bus holds the design, the signal is set.
kit368Import <- function(signal, design, order, contrasts = NULL, design_rv = NULL) {
    bus <- new.env(parent = emptyenv())
    bus$design_matrix <- design
    bus$contrasts_tbl <- contrasts
    if (!is.null(design_rv)) design_rv(design)
    signalOmicsDesignImported(signal, bus, order)
}

# The shared builder under the transcriptomics configuration (a wide omic), over tables and an existing design that the
# test sets as the session does: `tables`, `design` and `signal` are reactiveVals.
kit368WideBuilder <- function(runs, omic = "transcriptomics", table_runs = runs, owned = FALSE, env = parent.frame()) {
    h <- new.env(parent = emptyenv())
    # `owned`: the builder holds its tables by reference in the session's owner, as in the app (I368-10)
    h$owner <- if (owned) omicsTestOwner(omic_type = "lipidomics", bind = FALSE, env = env)
    h$runs <- runs
    h$assays <- list(counts = cbind(data.frame(GeneID = c("G1", "G2"), GeneName = c("N1", "N2")),
        as.data.frame(matrix(seq_len(2L * length(table_runs)), nrow = 2L, dimnames = list(NULL, table_runs)))))
    h$tables <- shiny::reactiveVal(NULL)
    h$design <- shiny::reactiveVal(NULL)
    h$signal <- shiny::reactiveVal(NULL)
    mapping <- list(lipid_id_col = "GeneID", annotation_col = "GeneName", sample_columns = runs)
    h$args <- list(data_tbl = function() h$tables(),
        config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
        column_mapping = shiny::reactive(mapping), existing_design_matrix = h$design,
        config = omicGuiConfig(omic), design_imported = h$signal)
    if (owned) h$args$state_owner <- function() h$owner$state_manager
    h
}

# The user's own Save in the builder: Ctrl for the first five runs, Trt for the rest.
kit368UserSave <- function(set, runs) {
    set(new_factor = "Ctrl"); set(add_factor = 1L)
    set(new_factor = "Trt"); set(add_factor = 2L)
    set(selected_runs = runs[1:5], factor1_select = "Ctrl", factor2_select = "", factor3_select = "",
        replicate_start = 1L)
    set(assign_metadata = 1L)
    set(selected_runs = runs[6:8], factor1_select = "Trt", replicate_start = 1L)
    set(assign_metadata = 2L)
    set(formula_string = "~ 0 + group")
    set(save_results = 1L)
}

# --- the pieces ----------------------------------------------------------------------------------------------------

test_that("KIT-368: the factor list that gives a recorded group order, and the first-appearance list when none does", {
    design <- data.frame(Run = paste0("s", 1:4), group = c("Ctrl", "Ctrl", "Trt", "Trt"),
        factor1 = c("Ctrl", "Ctrl", "Trt", "Trt"), stringsAsFactors = FALSE)
    expect_identical(omicsDesignFactorsForOrder(design, c("Trt", "Ctrl"), c("Ctrl", "Trt")), c("Trt", "Ctrl"))
    expect_identical(trxDesignGroupLevels(design, c("Trt", "Ctrl")), c("Trt", "Ctrl"))
    # no recorded order: the list as it was
    expect_identical(omicsDesignFactorsForOrder(design, NULL, c("Ctrl", "Trt")), c("Ctrl", "Trt"))
    # two factors: the values are walked group by group, factor1 then factor2
    two <- data.frame(Run = paste0("s", 1:4), group = c("WT_a", "WT_b", "KO_a", "KO_b"),
        factor1 = c("WT", "WT", "KO", "KO"), factor2 = c("a", "b", "a", "b"), stringsAsFactors = FALSE)
    order <- c("KO_a", "KO_b", "WT_a", "WT_b")
    derived <- omicsDesignFactorsForOrder(two, order, c("WT", "KO", "a", "b"))
    expect_identical(trxDesignGroupLevels(two, derived), order)
    # an order that no factor list reproduces (a design edited outside the app) keeps the list as it was
    expect_identical(omicsDesignFactorsForOrder(two, c("WT_a", "KO_a", "WT_b", "KO_b"), "kept"), "kept")
})

test_that("KIT-368: the design adopted is on the runs of the data; a run of the data not in the design is unassigned, a run of the file not in the data is left out", {
    initial <- list(sample_names = paste0("S", 1:4), design_matrix = tibble::tibble(Run = paste0("S", 1:4)))
    imported <- kit368Design(c("S2", "S1", "X9"), c("B", "A", "A"))
    adopted <- adoptOmicsDesignImport(initial, list(design_matrix = imported, contrasts_tbl = NULL,
        group_order = c("A", "B")))
    expect_identical(as.character(adopted$design_matrix$Run), c("S2", "S1", "S3", "S4"))
    expect_identical(as.character(adopted$design_matrix$group), c("B", "A", NA, NA))
    expect_identical(adopted$left_out, "X9")
    expect_identical(adopted$groups, c("A", "B"))
    expect_identical(adopted$factors, c("A", "B"))
    expect_identical(nrow(adopted$contrasts), 0L)
    # a design with no recorded order keeps the first-appearance groups and factors
    plain <- adoptOmicsDesignImport(initial, list(design_matrix = imported, group_order = NULL))
    expect_identical(plain$groups, c("B", "A"))
    expect_identical(plain$factors, c("B", "A"))
    # the runs of the table are those of the data when the table has no sample list (proteomics' initial state)
    byTable <- adoptOmicsDesignImport(list(design_matrix = tibble::tibble(Run = c("S1", "S2"))),
        list(design_matrix = kit368Design("S1", "A")))
    expect_identical(as.character(byTable$design_matrix$Run), c("S1", "S2"))
})

test_that("KIT-368: only an import sets the signal, and it carries the design, the contrasts and the group order", {
    signal <- shiny::reactiveVal(NULL)
    expect_null(signalOmicsDesignImported(NULL, new.env(), "A"))
    design <- kit368Design(c("S1", "S2"), c("A", "B"))
    kit368Import(signal, design, c("B", "A"), contrasts = data.frame(contrasts = "groupB-groupA"))
    expect_identical(shiny::isolate(signal())$count, 1L)
    expect_identical(shiny::isolate(signal())$design_matrix, design)
    expect_identical(shiny::isolate(signal())$group_order, c("B", "A"))
    kit368Import(signal, design, NULL)
    expect_identical(shiny::isolate(signal())$count, 2L)
})

# --- the wide omics (R1-368-3, 368-2) ------------------------------------------------------------------------------

test_that("KIT-368: a wide-omics builder follows a design-only import that comes after a Save, in the recorded group order", {
    kit368Events()
    runs <- paste0("S", 1:8)
    h <- kit368WideBuilder(runs)
    imported <- kit368Design(runs, c(rep("Ctrl", 4L), rep("Trt", 4L)))
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
        h$tables(h$assays)
        session$flushReact()
        kit368UserSave(function(...) session$setInputs(...), runs)
        first <- shiny::isolate(session$returned())
        expect_identical(as.character(first$design_matrix$group), c(rep("Ctrl", 5L), rep("Trt", 3L)))
        # the design file, recorded order Trt then Ctrl (not the order of the file)
        kit368Import(h$signal, imported, c("Trt", "Ctrl"), design_rv = h$design)
        session$flushReact()
        shown <- shiny::isolate(design_matrix())
        expect_identical(as.character(shown$Run), runs)
        expect_identical(as.character(shown$group), imported$group)
        expect_identical(shiny::isolate(groups()), c("Trt", "Ctrl"))
        expect_identical(shiny::isolate(factors()), c("Trt", "Ctrl"))
        # Save straight after the import records the import's order
        session$setInputs(save_results = 2L)
        saved <- shiny::isolate(session$returned())
        expect_identical(as.character(saved$design_matrix$group), imported$group)
        expect_identical(saved$group_levels, c("Trt", "Ctrl"))
        expect_identical(omicsDesignGroupOrderEntry(saved)$group_levels, list("Trt", "Ctrl"))
    })
})

test_that("KIT-368 (K359-5): a full reopen of a wide omic keeps the restored group order through the next Save", {
    kit368Events()
    runs <- paste0("S", 1:8)
    h <- kit368WideBuilder(runs)
    imported <- kit368Design(runs, c(rep("Ctrl", 4L), rep("Trt", 4L)))
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
        session$flushReact()
        expect_null(shiny::isolate(design_matrix()))
        # a fresh session: the full import brings the data and the design together, and the signal carries the order
        h$tables(h$assays)
        kit368Import(h$signal, imported, c("Trt", "Ctrl"), design_rv = h$design)
        session$flushReact()
        expect_identical(as.character(shiny::isolate(design_matrix())$group), imported$group)
        expect_identical(shiny::isolate(factors()), c("Trt", "Ctrl"))
        session$setInputs(formula_string = "~ 0 + group")
        session$setInputs(save_results = 1L)
        saved <- shiny::isolate(session$returned())
        expect_identical(saved$group_levels, c("Trt", "Ctrl"))
        expect_identical(omicsDesignGroupOrderEntry(saved)$group_levels, list("Trt", "Ctrl"))
    })
})

test_that("KIT-368: a run of the file that is not in the data is left out and counted; a run of the data the file lacks is unassigned", {
    seen <- kit368Events()
    runs <- paste0("S", 1:8)
    h <- kit368WideBuilder(runs)
    imported <- kit368Design(c(runs[1:7], "X9"), c(rep("Ctrl", 4L), rep("Trt", 4L)))
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
        h$tables(h$assays)
        session$flushReact()
        kit368Import(h$signal, imported, c("Ctrl", "Trt"), design_rv = h$design)
        session$flushReact()
        shown <- shiny::isolate(design_matrix())
        expect_identical(as.character(shown$Run), runs)
        expect_identical(as.character(shown$group), c(imported$group[1:7], NA))
        expect_false("X9" %in% shown$Run)
    })
    expect_true(any(grepl("1 run in the design file is not in your data and was left out: X9.", seen$events, fixed = TRUE)),
        info = paste(seen$events, collapse = " | "))
})

test_that("KIT-368: Reset is unchanged after an import, and a session without data ignores the signal", {
    kit368Events()
    runs <- paste0("S", 1:8)
    h <- kit368WideBuilder(runs)
    imported <- kit368Design(runs, c(rep("Ctrl", 4L), rep("Trt", 4L)))
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
        # no data in the session: the signal changes nothing and the builder stays empty
        kit368Import(h$signal, imported, c("Trt", "Ctrl"), design_rv = h$design)
        session$flushReact()
        expect_null(shiny::isolate(design_matrix()))
        h$tables(h$assays)
        session$flushReact()
        kit368Import(h$signal, imported, c("Trt", "Ctrl"), design_rv = h$design)
        session$flushReact()
        expect_identical(shiny::isolate(factors()), c("Trt", "Ctrl"))
        # A scoped reset changes its own part only; "All changes" returns to the imported sample list (P-4)
        # (pressing Reset alone changes nothing; the confirmed reset of everything rebuilds it)
        session$setInputs(reset_scope = "removed_samples", reset_changes = 1L)
        session$flushReact()
        expect_identical(shiny::isolate(factors()), c("Trt", "Ctrl"))
        session$setInputs(confirm_reset = 1L)
        session$flushReact()
        # a scoped reset leaves the factors and the groups as they were
        expect_identical(shiny::isolate(factors()), c("Trt", "Ctrl"))
        expect_identical(as.character(shiny::isolate(design_matrix())$group), imported$group)
        session$setInputs(reset_scope = "all", reset_changes = 2L)
        session$flushReact()
        expect_identical(shiny::isolate(factors()), c("Trt", "Ctrl"))
        session$setInputs(confirm_reset = 2L)
        session$flushReact()
        # Owner decision P-4: "All changes" returns to the imported sample list, without groups.
        expect_true(all(is.na(shiny::isolate(design_matrix())$group)))
        expect_identical(shiny::isolate(factors()), character(0))
    })
})

# --- proteomics (the DIA table's builder) --------------------------------------------------------------------------

# A DIA owner holding a freshly imported peptide table (test-kit256-tech-rep-selection-cleared.R, kit256ProtOwner), copied.
kit368ProtOwner <- function(label, runs, envir = parent.frame()) {
    owner <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(.local_envir = envir), label, "DIA"),
        WorkflowState$new(audit_enabled = FALSE))
    owner$.context$reference_states <- TRUE
    withr::defer(closeDIAStateAdapter(owner), envir = envir)
    rows <- sprintf("%s\tP1\t%d", runs, seq_along(runs))
    table <- prepareDIAParserTable(readr::read_tsv(I(paste0("Run\tProtein.Group\tPrecursor.Normalised\n",
        paste(rows, collapse = "\n"), "\n")), show_col_types = FALSE))
    mapping <- list(run_col = "Run", protein_col = "Protein.Group", quantity_col = "Precursor.Normalised")
    settings <- list(deAnalysisParameters = list(formula_string = "~ 0 + group"))
    references <- prepareDIAGUIReferences(owner, list(data_tbl = table, data_cln = table, data_type = "peptide",
        column_mapping = mapping, config_list = settings))
    owner$.context$design_adoption_pending <- NULL
    list(manager = owner, reference = references$data_tbl, mapping = mapping, settings = settings)
}

test_that("KIT-368: the proteomics builder shows the imported design, lists every run of the data, and Save commits that design", {
    events <- kit368Events()
    runs <- paste0("S", 1:8)
    owner <- kit368ProtOwner("kit368-prot", runs)
    reference <- shiny::reactiveVal(owner$reference)
    provider <- function() resolveDIAOwnedValue(reference())
    attr(provider, "dia_reference") <- reference
    signal <- shiny::reactiveVal(NULL)
    # S8 is in the data and not in the file (an empty group there)
    imported <- kit368Design(runs[1:7], c(rep("Ctrl", 4L), rep("Trt", 3L)))
    suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = provider,
        config_list = shiny::reactiveVal(owner$settings), column_mapping = shiny::reactiveVal(owner$mapping),
        config = omicGuiConfig("proteomics"), design_imported = signal), {
        session$userData$dia_capacity_manager <- owner$manager
        session$flushReact()
        expect_true(all(is.na(shiny::isolate(design_matrix())$group)))
        kit368Import(signal, imported, c("Trt", "Ctrl"), contrasts = data.frame(contrasts = "groupTrt-groupCtrl"))
        session$flushReact()
        shown <- shiny::isolate(design_matrix())
        expect_setequal(as.character(shown$Run), runs)
        expect_identical(as.character(shown$group[match(imported$Run, shown$Run)]), imported$group)
        expect_true(is.na(shown$group[shown$Run == "S8"]))
        expect_identical(shiny::isolate(factors()), c("Trt", "Ctrl"))
        expect_identical(shiny::isolate(contrasts())$contrast_name, "Trt.vs.Ctrl")
        # Save right after the import commits the imported design, with the import's group order
        session$setInputs(formula_string = "~ 0 + group")
        # A rename onto an existing name is refused (UX review A18): the design is unchanged.
        before_rename <- shiny::isolate(design_matrix())
        session$setInputs(sample_to_rename = "S1", new_sample_name = "S2")
        session$setInputs(rename_sample = 1L)
        expect_identical(shiny::isolate(design_matrix()), before_rename)
        expect_true(any(grepl("same name: S2", events$events, fixed = TRUE)))
        # S8 has no group: Save refuses it, naming it (UX review A6), and returns nothing.
        session$setInputs(save_results = 1L)
        expect_null(shiny::isolate(session$returned()))
        expect_true(any(grepl("These samples have no group: S8", events$events, fixed = TRUE)))
        # then it is removed and the save goes through
        session$setInputs(samples_to_remove = "S8")
        session$setInputs(remove_samples = 1L)
        session$setInputs(save_results = 2L)
        saved <- shiny::isolate(session$returned())
        expect_setequal(as.character(saved$design_matrix$Run), runs[1:7])
        expect_identical(as.character(saved$design_matrix$group[match(imported$Run, saved$design_matrix$Run)]),
            imported$group)
        expect_identical(saved$group_order, c("Trt", "Ctrl"))
        # Reset is unchanged: back to an unassigned table
        session$setInputs(reset_scope = "all", reset_changes = 1L)
        session$flushReact()
        expect_false(all(is.na(shiny::isolate(design_matrix())$group)))
        session$setInputs(confirm_reset = 1L)
        session$flushReact()
        expect_true(all(is.na(shiny::isolate(design_matrix())$group)))
        expect_identical(nrow(shiny::isolate(design_matrix())), 8L)
    }))
})

test_that("KIT-368: the proteomics builder module passes the signal on only when it has one", {
    workflow <- list(data_tbl = 1, config_list = 1, column_mapping = 1)
    reactiveFn <- function(value) function() value
    # a builder function without the argument is called as before
    expect_identical(registerProtDesignBuilderModule(workflow, builderServerExists = TRUE, reactiveFn = reactiveFn,
        builderServerFn = function(id, data_tbl, config_list, column_mapping) "unchanged"), "unchanged")
    passed <- registerProtDesignBuilderModule(workflow, builderServerExists = TRUE, reactiveFn = reactiveFn,
        builderServerFn = function(id, data_tbl, config_list, column_mapping, design_imported = NULL) design_imported,
        designImported = "signal")
    expect_identical(passed, "signal")
})

# --- the routes set the signal after a committed import ----------------------------------------------------------------

kit368Folder <- function(design, contrasts = NULL) {
    folder <- tempfile("kit368-import-")
    dir.create(folder)
    utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    if (!is.null(contrasts)) writeLines(contrasts, file.path(folder, "contrast_strings.tab"))
    folder
}

test_that("KIT-368: the design-only import sets the signal after the commit, and a refused import sets nothing", {
    kit368Events()
    payload <- module_ci_metab_design_payload(layout = "lc_pair")
    workflow <- module_ci_metab_design_workflow(payload)
    paths <- module_ci_metab_design_paths()
    paths$source_dir <- tempfile("kit368-source-")
    dir.create(paths$source_dir)
    config <- omicGuiConfig("metabolomics")
    session <- shiny::MockShinySession$new()
    refused <- shiny::reactiveVal(NULL)
    result <- shiny::withReactiveDomain(session, runOmicsDesignOnlyImport(workflow, paths,
        kit368Folder(data.frame(Run = "not_a_run", group = "A")), NULL, config, session, designImported = refused))
    expect_false(result$ok)
    expect_null(shiny::isolate(refused()))
    signal <- shiny::reactiveVal(NULL)
    result <- shiny::withReactiveDomain(session, runOmicsDesignOnlyImport(workflow, paths,
        kit368Folder(payload$design_matrix, contrasts = "groupWT-groupKO"), NULL, config, session,
        designImported = signal))
    expect_true(result$ok)
    sent <- shiny::isolate(signal())
    expect_identical(sent$count, 1L)
    expect_identical(as.character(sent$design_matrix$Run), as.character(payload$design_matrix$Run))
    expect_identical(as.character(sent$design_matrix$group), as.character(payload$design_matrix$group))
    expect_identical(sent$group_order, omicsDesignGroupOrder(payload$design_matrix)$levels)
    expect_identical(sent$contrasts_tbl, workflow$contrasts_tbl)
})

kit368ProtFolder <- function(env = parent.frame()) {
    testthat::local_mocked_bindings(
        writeDIADesignTable = function(manager, reference, path, ...) {
            utils::write.table(reference, file = path, sep = "\t", row.names = FALSE, quote = FALSE)
        },
        .env = env)
    folder <- tempfile("kit368-prot-saved-")
    dir.create(folder)
    runs <- c("WT_1", "WT_2", "KO_1", "KO_2")
    data <- data.frame(Protein.Ids = rep(c("P1", "P2"), each = 4L), Run = rep(runs, 2L), stringsAsFactors = FALSE)
    data$Intensity <- c(10, 11, 20, 21, 30, 31, 40, 41)
    design <- data.frame(Run = runs, group = rep(c("WT", "KO"), each = 2L), replicates = rep(1:2, 2L),
        stringsAsFactors = FALSE)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$state_manager$setWorkflowType("LFQ")
    workflow$config_list <- ini::read.ini(system.file("config", "config.ini", package = "MultiScholaR"))
    results <- list(design_matrix = design, data_reference = data, group_order = c("KO", "WT"),
        contrasts_tbl = data.frame(contrasts = "groupKO-groupWT", stringsAsFactors = FALSE))
    suppressMessages(persistProtDesignBuilderArtifacts(results, workflow, folder))
    folder
}

test_that("KIT-368: the proteomics resume import sets the signal once it is committed, with the folder's group order", {
    kit368Events()
    folder <- kit368ProtFolder()
    source_dir <- tempfile("kit368-prot-fresh-")
    dir.create(source_dir)
    file.copy(system.file("config", "config.ini", package = "MultiScholaR"), file.path(source_dir, "config.ini"))
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$column_mapping <- NULL
    artifacts <- suppressMessages(loadProtDesignImportedConfigAndTables(workflow, list(source_dir = source_dir),
        file.path(folder, "design_matrix.tab"), file.path(folder, "data_cln.tab"),
        file.path(folder, "contrast_strings.tab"),
        readConfig = function(file) readConfigFile(file, create_workers = FALSE),
        showNotification = function(ui, ...) invisible(NULL)))
    expect_identical(artifacts$importedGroupOrder, c("KO", "WT"))
    testthat::local_mocked_bindings(
        recordDIAWorkflowInputs = function(...) invisible(NULL),
        rememberOmicsDesignCommit = function(...) invisible(NULL),
        notifyProtDesignLog2Counts = function(...) invisible(NULL))
    signal <- shiny::reactiveVal(NULL)
    session <- new.env(parent = emptyenv())
    suppressMessages(runProtDesignImportConfirmationFlowNow(workflow, list(source_dir = source_dir),
        list(importPath = folder, fastaPath = NULL, designFile = file.path(folder, "design_matrix.tab")),
        artifacts, 9606L, "Homo sapiens", session, NULL, "done", "importing_design",
        hydrateFastaSidecar = function(...) invisible(NULL), hydrateUniprotSidecar = function(...) invisible(NULL),
        initializeWorkflowState = function(...) {
            workflow$design_matrix <- artifacts$importedDesign
            workflow$contrasts_tbl <- artifacts$importedContrasts
            "LFQ"
        },
        buildStateCheckpointFn = function(...) "protein_s4_initial",
        completePostCheckpointFn = function(...) invisible(NULL), designImported = signal))
    sent <- shiny::isolate(signal())
    expect_identical(sent$count, 1L)
    expect_identical(sent$group_order, c("KO", "WT"))
    expect_identical(as.character(sent$design_matrix$Run), c("WT_1", "WT_2", "KO_1", "KO_2"))
    # the import does not bring the data: a fresh session still has no data table, so the builder stays hidden
    expect_null(workflow$data_tbl)
})

# --- second correction pass (I368-01 .. I368-04) -------------------------------------------------------------------------

test_that("KIT-368 (I368-01): the wide commit signals only once the design is committed, not before the user confirms", {
    kit368Events()
    gate <- new.env(parent = emptyenv())
    gate$commit <- NULL
    called <- 0L
    testthat::local_mocked_bindings(
        compareOmicsDesignResult = function(...) "changed",
        omicsDesignCompared = function(...) NULL,
        omicsDesignLaterStates = function(...) "later",
        runOmicsDesignResaveGate = function(session, verdict, later, commit, ...) {
            gate$commit <- commit
            invisible("asked")
        })
    manager <- new.env(parent = emptyenv())
    workflow <- list(state_manager = manager)
    config <- omicGuiConfig("transcriptomics")
    results <- list(design_matrix = kit368Design("S1", "A"))
    runOmicsDesignCommit(results, workflow, list(source_dir = tempdir()), NULL, config, session = NULL,
        onCommitted = function() called <<- called + 1L)
    # the question is open: nothing is signalled, however long the user takes
    expect_identical(called, 0L)
    expect_true(is.function(gate$commit))
    # the user confirms and the commit is refused or fails: still no signal
    testthat::local_mocked_bindings(runOmicsDesignCommitNow = function(...) invisible(NULL))
    gate$commit(cut = TRUE)
    expect_identical(called, 0L)
    # the user confirms and the design is committed: the signal is set once
    testthat::local_mocked_bindings(runOmicsDesignCommitNow = function(...) invisible(TRUE))
    gate$commit(cut = TRUE)
    expect_identical(called, 1L)
})

test_that("KIT-368 (I368-01): the proteomics design-only import signals from its commit, not when the commit is handed over", {
    kit368Events()
    shell <- new.env(parent = emptyenv())
    shell$flow <- NULL
    saved_by_flow <- TRUE
    testthat::local_mocked_bindings(
        omicsDesignSessionData = function(...) list(),
        omicsDesignImportPickFile = function(...) list(ok = TRUE, file = "design_matrix.tab"),
        buildOmicsDesignOnlyResults = function(...) list(design_matrix = kit368Design("S1", "A"),
            group_order = "A", group_order_note = NULL),
        runProtDesignBuilderObserverShell = function(results, workflowData, experimentPaths, session, qcTrigger,
                                                     runBuilderSaveFlow, ...) {
            shell$flow <- runBuilderSaveFlow
            invisible(NULL)
        },
        runProtDesignBuilderSaveFlow = function(...) saved_by_flow,
        recordDIAWorkflowInputs = function(...) invisible(NULL))
    signal <- shiny::reactiveVal(NULL)
    workflow <- list(state_manager = NULL)
    runOmicsDesignOnlyImport(workflow, list(source_dir = tempdir()), tempdir(), NULL, omicGuiConfig("proteomics"),
        session = NULL, designImported = signal)
    # the commit has only been handed to the builder's save flow (which may ask first): nothing is signalled
    expect_null(shiny::isolate(signal()))
    expect_true(is.function(shell$flow))
    saved_by_flow <- FALSE
    shell$flow(results = list(), workflowData = workflow, experimentPaths = list(), session = NULL)
    expect_null(shiny::isolate(signal()))
    saved_by_flow <- TRUE
    shell$flow(results = list(), workflowData = workflow, experimentPaths = list(), session = NULL)
    expect_identical(shiny::isolate(signal())$count, 1L)
    expect_identical(shiny::isolate(signal())$group_order, "A")
})

test_that("KIT-368 (I368-02): an import undoes a rename made in the builder before it, in the table and in the sample names", {
    kit368Events()
    runs <- paste0("S", 1:8)
    h <- kit368WideBuilder(runs)
    imported <- kit368Design(runs, c(rep("Ctrl", 4L), rep("Trt", 4L)))
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
        h$tables(h$assays)
        session$flushReact()
        session$setInputs(sample_to_rename = "S1", new_sample_name = "Z1")
        session$setInputs(rename_sample = 1L)
        expect_true("Z1" %in% shiny::isolate(sample_names_reactive()))
        kit368Import(h$signal, imported, c("Ctrl", "Trt"), design_rv = h$design)
        session$flushReact()
        expect_identical(shiny::isolate(sample_names_reactive()), runs)
        expect_identical(as.character(shiny::isolate(design_matrix())$Run), runs)
        session$setInputs(formula_string = "~ 0 + group")
        session$setInputs(save_results = 1L)
        saved <- shiny::isolate(session$returned())
        expect_identical(as.character(saved$design_matrix$Run), runs)
        expect_false(any(grepl("Z1", unlist(lapply(saved$data_cln, names)), fixed = TRUE)))
    })
})

test_that("KIT-368 (I368-03): the runs of an imported design are the data tables' own columns, not the column mapping's", {
    kit368Events()
    # the mapping still lists S7 and S8 (as a folder saved after runs were removed does); the tables hold S1 to S6
    runs <- paste0("S", 1:8)
    h <- kit368WideBuilder(runs, table_runs = runs[1:6])
    imported <- kit368Design(runs[1:6], c(rep("Ctrl", 3L), rep("Trt", 3L)))
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
        h$tables(h$assays)
        session$flushReact()
        kit368Import(h$signal, imported, c("Ctrl", "Trt"), design_rv = h$design)
        session$flushReact()
        expect_identical(as.character(shiny::isolate(design_matrix())$Run), runs[1:6])
        expect_identical(as.character(shiny::isolate(design_matrix())$group), imported$group)
    })
})

# --- the wide builder with the session's owner, as in the app (I368-10) ----------------------------------------------

test_that("KIT-368 (I368-10): with the session's owner the wide builder adopts the imported design (an owner keeps the tables by reference)", {
    seen <- kit368Events()
    runs <- paste0("S", 1:8)
    h <- kit368WideBuilder(runs, owned = TRUE)
    imported <- kit368Design(runs, c(rep("Ctrl", 4L), rep("Trt", 4L)))
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
        expect_no_warning({
            h$tables(h$assays)
            session$flushReact()
            kit368Import(h$signal, imported, c("Trt", "Ctrl"), design_rv = h$design)
            session$flushReact()
        })
        shown <- shiny::isolate(design_matrix())
        expect_identical(as.character(shown$Run), runs, info = paste(seen$events, collapse = " | "))
        expect_identical(as.character(shown$group), imported$group)
        expect_identical(shiny::isolate(groups()), c("Trt", "Ctrl"))
    })
    expect_false(any(grepl("left out", seen$events, fixed = TRUE)), info = paste(seen$events, collapse = " | "))
})

test_that("KIT-368 (I368-10, K359-5): with the session's owner a full reopen keeps the restored group order through the next Save", {
    kit368Events()
    runs <- paste0("S", 1:8)
    h <- kit368WideBuilder(runs, owned = TRUE)
    imported <- kit368Design(runs, c(rep("Ctrl", 4L), rep("Trt", 4L)))
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
        session$flushReact()
        h$tables(h$assays)
        kit368Import(h$signal, imported, c("Trt", "Ctrl"), design_rv = h$design)
        session$flushReact()
        expect_identical(as.character(shiny::isolate(design_matrix())$group), imported$group)
        expect_identical(shiny::isolate(factors()), c("Trt", "Ctrl"))
        session$setInputs(formula_string = "~ 0 + group")
        session$setInputs(save_results = 1L)
        saved <- shiny::isolate(session$returned())
        expect_identical(as.character(saved$design_matrix$group), imported$group)
        expect_identical(saved$group_levels, c("Trt", "Ctrl"))
    })
})

test_that("KIT-368 (I368-12): an error while the builder adopts an import is logged and shown, not raised", {
    seen <- kit368Events()
    runs <- paste0("S", 1:8)
    h <- kit368WideBuilder(runs)
    imported <- kit368Design(runs, c(rep("Ctrl", 4L), rep("Trt", 4L)))
    testthat::local_mocked_bindings(adoptOmicsDesignImport = function(...) stop("simulated failure"))
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
        h$tables(h$assays)
        session$flushReact()
        expect_no_error({
            kit368Import(h$signal, imported, c("Ctrl", "Trt"), design_rv = h$design)
            session$flushReact()
        })
    })
    expect_true(any(grepl("could not show it", seen$events, fixed = TRUE)), info = paste(seen$events, collapse = " | "))
})

test_that("KIT-368 (KIT-392 re-audit R5): an import empties every selection box, and the selection observer does not refill it in the same flush", {
    kit368Events()
    rec <- new.env(parent = emptyenv())
    rec$calls <- list()
    testthat::local_mocked_bindings(
        updateSelectizeInput = function(session, inputId, label = NULL, choices = NULL, selected = NULL, ...) {
            rec$calls[[length(rec$calls) + 1L]] <- list(id = inputId, selected = selected)
            invisible(NULL)
        }, .package = "shiny")
    runs <- paste0("S", 1:8)
    h <- kit368WideBuilder(runs)
    imported <- kit368Design(runs, c(rep("Ctrl", 4L), rep("Trt", 4L)))
    last <- function(id) {
        mine <- Filter(function(call) identical(call$id, id), rec$calls)
        mine[[length(mine)]]$selected
    }
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
        h$tables(h$assays)
        session$flushReact()
        session$setInputs(selected_runs = c("S1", "S2"), sample_to_rename = "S3", samples_to_remove = "S4")
        session$flushReact()
        rec$calls <- list()
        kit368Import(h$signal, imported, c("Ctrl", "Trt"), design_rv = h$design)
        session$flushReact()
        # the last message each box received empties it
        expect_false(any(c("S1", "S2") %in% last("selected_runs")))
        expect_false(any(c("S3", "S4") %in% c(last("sample_to_rename"), last("samples_to_remove"))))
    })
})

# --- the frame wired to the builder, one test per builder type (I368-04) ---------------------------------------------

kit368Saved <- "Design matrix and comparisons saved successfully!"

test_that("KIT-368 (I368-04): in the wide frame a Save, an import and a Save commit three times, and the bus holds the design file", {
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
    seen <- kit368Events()
    payload <- module_ci_lipid_design_payload(kind = "three_group", layout = "lc_pair")
    # the app's bus: a reactiveValues holding the session's owner, already bound to the route by the data import (the
    # import binds it before the tables are held by reference; a first design commit that bound it would invalidate the
    # builder's references, as the diagnosis of the sixth pass showed)
    owner <- omicsTestOwner(omic_type = "lipidomics", bind = TRUE, env = environment())
    bus <- shiny::reactiveValues(data_tbl = payload$data_cln, data_cln = NULL, design_matrix = NULL,
        contrasts_tbl = NULL, column_mapping = payload$column_mapping, config_list = payload$config_list,
        tab_status = list(setup_import = "complete", design_matrix = "pending", quality_control = "disabled"),
        state_manager = owner$state_manager)
    file_design <- payload$design_matrix
    folder <- kit368Folder(file_design)
    # A save without comparisons has its own sentence; both are a committed save.
    saves <- function() sum(grepl(kit368Saved, seen$events, fixed = TRUE) | grepl("Design saved without comparisons.", seen$events, fixed = TRUE))
    runs <- as.character(file_design$Run)
    shiny::testServer(mod_lipid_design_server, args = list(workflow_data = bus,
        experiment_paths = module_ci_lipid_design_paths()), {
        expect_no_warning({
            session$flushReact()
            # a Save of a different design (A: the first three runs, B: the rest)
            session$setInputs(`builder-new_factor` = "A"); session$setInputs(`builder-add_factor` = 1L)
            session$setInputs(`builder-new_factor` = "B"); session$setInputs(`builder-add_factor` = 2L)
            session$setInputs(`builder-selected_runs` = runs[1:3], `builder-factor1_select` = "A",
                `builder-factor2_select` = "", `builder-factor3_select` = "", `builder-replicate_start` = 1L)
            session$setInputs(`builder-assign_metadata` = 1L)
            session$setInputs(`builder-selected_runs` = runs[4:6], `builder-factor1_select` = "B")
            session$setInputs(`builder-assign_metadata` = 2L)
            session$setInputs(`builder-formula_string` = "~ 0 + group")
            session$setInputs(`builder-save_results` = 1L)
            session$flushReact()
        })
        expect_identical(saves(), 1L, info = paste(seen$events, collapse = " | "))
        expect_setequal(unique(as.character(shiny::isolate(bus$design_matrix$group))), c("A", "B"))
        expect_no_warning({
            session$setInputs(import_dir = folder)
            session$setInputs(confirm_import = 1L)
            session$flushReact()
        })
        expect_identical(saves(), 2L, info = paste(seen$events, collapse = " | "))
        expect_identical(as.character(shiny::isolate(bus$design_matrix$group)[match(runs,
            shiny::isolate(bus$design_matrix$Run))]), as.character(file_design$group))
        expect_no_warning({
            session$setInputs(`builder-save_results` = 2L)
            session$flushReact()
        })
        # the builder held the imported design, so this Save committed it (it did not commit the design of the first Save)
        expect_identical(saves(), 3L, info = paste(seen$events, collapse = " | "))
        saved <- shiny::isolate(bus$design_matrix)
        expect_setequal(as.character(saved$Run), runs)
        expect_identical(as.character(saved$group[match(runs, saved$Run)]), as.character(file_design$group))
    })
})

test_that("KIT-368 (I368-04): in the proteomics frame an imported design reaches the builder, and the next Save commits it", {
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
    kit368Events()
    runs <- paste0("S", 1:8)
    owner <- kit368ProtOwner("kit368-frame", runs)
    workflow <- shiny::reactiveValues(data_tbl = owner$reference, data_cln = owner$reference,
        config_list = owner$settings, column_mapping = owner$mapping, design_matrix = NULL, contrasts_tbl = NULL,
        state_manager = owner$manager, tab_status = list(design_matrix = "pending"))
    # the design-only import takes a file that lists exactly the runs of the data
    imported <- kit368Design(runs, c(rep("Ctrl", 4L), rep("Trt", 4L)))
    folder <- kit368Folder(imported)
    flows <- list()
    # the save flow is recorded, not run; the hydration of the builder's result is the app's own
    testthat::local_mocked_bindings(
        runProtDesignBuilderSaveFlow = function(results, ...) {
            flows[[length(flows) + 1L]] <<- results
            TRUE
        },
        recordDIAWorkflowInputs = function(...) invisible(NULL))
    shiny::testServer(mod_prot_design_server, args = list(workflow_data = workflow,
        experiment_paths = list(source_dir = tempdir()), volumes = c(Home = tempdir())), {
        session$userData$dia_capacity_manager <- owner$manager
        session$flushReact()
        # the proteomics import window names the folder in `import_dir_text` in test mode
        session$setInputs(import_dir_text = folder)
        session$setInputs(confirm_import = 1L)
        session$flushReact()
        expect_length(flows, 1L)
        session$setInputs(`builder-formula_string` = "~ 0 + group")
        session$setInputs(`builder-save_results` = 1L)
        session$flushReact()
        expect_length(flows, 2L)
        design <- flows[[2L]]$design_matrix
        expect_setequal(as.character(design$Run), runs)
        expect_identical(as.character(design$group[match(imported$Run, design$Run)]), imported$group)
    })
})

# VAL-1253 (fifth audit): in proteomics too, an "ordinary" answer does not reach other data with the same sample names,
# nor survive Reset all.
test_that("(fifth audit) proteomics: after new data or Reset all, samples moved to a Pool group are asked about again", {
    for (way in c("new data", "reset all")) {
        kit368Events()
        runs <- paste0("S", 1:8)
        first <- kit368ProtOwner("kit368-kept-first", runs)
        second <- kit368ProtOwner("kit368-kept-second", runs)
        reference <- shiny::reactiveVal(first$reference)
        provider <- function() resolveDIAOwnedValue(reference())
        attr(provider, "dia_reference") <- reference
        signal <- shiny::reactiveVal(NULL)
        imported <- kit368Design(runs, rep(c("Ctrl", "Trt"), each = 4L))
        imported$sample_role <- "sample"
        suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = provider,
            config_list = shiny::reactiveVal(first$settings), column_mapping = shiny::reactiveVal(first$mapping),
            config = omicGuiConfig("proteomics"), design_imported = signal), {
            session$userData$dia_capacity_manager <- first$manager
            session$flushReact()
            session$setInputs(sample_role_runs = "S1", sample_role_type = "sample", set_sample_role = 1L)
            if (way == "new data") {
                session$userData$dia_capacity_manager <- second$manager
                reference(second$reference)
            } else {
                session$setInputs(reset_scope = "all", reset_changes = 1L)
                session$setInputs(confirm_reset = 1L)
            }
            session$flushReact()
            expect_null(shiny::isolate(design_matrix())$sample_role, info = way)
            kit368Import(signal, imported, c("Ctrl", "Trt"))
            session$flushReact()
            session$setInputs(new_factor = "Pool")
            session$setInputs(add_factor = 1L)
            session$setInputs(selected_runs = c("S1", "S2"), factor1_select = "Pool", factor2_select = "",
                factor3_select = "", replicate_start = 1L)
            session$setInputs(assign_metadata = 1L)
            session$flushReact()
            design <- shiny::isolate(design_matrix())
            moved <- design[match(c("S1", "S2"), design$Run), ]
            expect_identical(as.character(moved$group), c("Pool", "Pool"), info = way)
            expect_identical(as.character(moved$sample_role), c(NA_character_, NA_character_), info = way)
        }))
    }
})

# The comparisons-only import (design and data unchanged): the builder takes the comparisons and keeps the rest.
# An import whose design and data are the ones held: comparisons entered and not saved, and a formula typed and not
# saved, give way to the imported ones with one line; other entries stay.
.kit368_replaced <- list(
    "nothing unsaved" = list(said = NULL),
    "an unsaved comparison" = list(add = TRUE,
        said = "Comparisons you had not saved were replaced by the imported ones."),
    "an unsaved removal" = list(remove = TRUE,
        said = "Comparisons you had not saved were replaced by the imported ones."),
    "the unsaved comparison is the imported one" = list(same = TRUE, said = NULL),
    "an unsaved formula" = list(formula = TRUE,
        said = "The model formula you had not saved was replaced by the imported one."),
    "an unsaved comparison and formula" = list(add = TRUE, formula = TRUE,
        said = "The comparisons and model formula you had not saved were replaced by the imported ones."))

for (case in names(.kit368_replaced)) local({
    case <- case
    test_that(paste("an import of comparisons or a formula replaces them and keeps the other entries:", case), {
        set <- .kit368_replaced[[case]]
        seen <- kit368Events()
        runs <- paste0("s", 1:8)
        h <- kit368WideBuilder(runs, "lipidomics")
        design <- kit368Design(runs, rep(c("Ctrl", "Trt"), c(5L, 3L)))
        shiny::testServer(mod_omic_design_builder_server, args = h$args, {
            session$flushReact()
            h$tables(h$assays)
            session$flushReact()
            kit368Import(h$signal, design, c("Ctrl", "Trt"),
                data.frame(contrasts = "groupTrt-groupCtrl"), design_rv = h$design)
            session$flushReact()
            listed <- function() paste(contrasts()$numerator, contrasts()$denominator)
            expect_identical(listed(), "Trt Ctrl")
            session$setInputs(new_factor = "typed")
            session$setInputs(add_factor = 1L)
            session$setInputs(formula_string = if (isTRUE(set$formula)) "~ 0 + group + batch" else "~ 0 + group")
            if (isTRUE(set$add)) contrasts(rbind(contrasts(), data.frame(contrast_name = "Ctrl.vs.typed",
                numerator = "Ctrl", denominator = "typed")))
            if (isTRUE(set$remove)) contrasts(contrasts()[0L, ])
            if (isTRUE(set$same)) contrasts(data.frame(contrast_name = "Ctrl.vs.Trt", numerator = "Ctrl",
                denominator = "Trt"))
            removed_samples("s8")
            session$flushReact()
            seen$events <- character()
            bus <- new.env(parent = emptyenv())
            bus$design_matrix <- design
            bus$contrasts_tbl <- data.frame(contrasts = "groupCtrl-groupTrt")
            signalOmicsDesignImported(h$signal, bus, kept = list(comparisons = TRUE,
                previous = data.frame(contrasts = "groupTrt-groupCtrl"), previousFormula = "~ 0 + group",
                formula = if (isTRUE(set$formula)) "~ 0 + group + replicates"))
            session$flushReact()
            expect_identical(listed(), "Ctrl Trt")
            expect_true("typed" %in% factors())
            expect_identical(removed_samples(), "s8")
        })
        expect_identical(grep("not saved", seen$events, value = TRUE),
            if (is.null(set$said)) character(0) else paste("warning:", set$said))
    })
})

test_that("an error while the builder takes imported comparisons is shown, not raised", {
    seen <- kit368Events()
    runs <- paste0("s", 1:8)
    h <- kit368WideBuilder(runs, "lipidomics")
    design <- kit368Design(runs, rep(c("Ctrl", "Trt"), c(5L, 3L)))
    testthat::local_mocked_bindings(adoptOmicsDesignComparisons = function(...) stop("broken"))
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
        session$flushReact()
        h$tables(h$assays)
        session$flushReact()
        bus <- new.env(parent = emptyenv())
        bus$design_matrix <- design
        signalOmicsDesignImported(h$signal, bus, kept = list(comparisons = TRUE))
        expect_no_error(session$flushReact())
    })
    expect_true(any(grepl("the builder could not show it", seen$events, fixed = TRUE)))
})
