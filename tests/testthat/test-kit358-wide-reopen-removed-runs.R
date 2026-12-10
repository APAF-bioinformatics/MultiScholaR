# KIT-358: a lipidomics or metabolomics folder the design builder saved after removing a run is saved and reopens; a
# column that is still in the saved tables but not in the design is still refused (as KIT-354, transcriptomics).

kit358Events <- function(env = parent.frame()) {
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

# Six runs in two groups, one removed: the builder's payload (tables trimmed to the kept runs, the import's mapping
# unchanged), committed as the Save button commits it.
kit358Samples <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")

kit358Payload <- function(omic) {
    prefix <- if (identical(omic, "lipidomics")) "lipid" else "metab"
    call <- function(name, ...) get(sprintf("module_ci_%s_design_%s", prefix, name))(...)
    design <- call("matrix", samples = kit358Samples)
    list(design_matrix = design, data_cln = call("assays", layout = "lc_pair", samples = kit358Samples),
        contrasts_tbl = NULL, config_list = call("config"), column_mapping = call("column_mapping", kit358Samples),
        workflow = function(payload) call("workflow", payload))
}

kit358Save <- function(omic, removed = "KO_3") {
    payload <- kit358Payload(omic)
    config <- omicGuiConfig(omic)
    config$design$design_import$qc_baseline <- function(...) invisible(NULL)
    workflow <- payload$workflow(payload)
    root <- tempfile("kit358-")
    dir.create(root)
    results <- buildOmicsDesignSavePayload(payload$design_matrix, removed, payload$data_cln, payload$column_mapping, NULL,
        payload$config_list, "~ 0 + group", idKey = config$design$id_mapping_key)
    shiny::withReactiveDomain(omicsOwnerSession(), commitOmicsDesign(workflow, results, root, config))
    list(folder = root, payload = payload, config = config)
}

kit358Reopen <- function(saved) {
    workflow <- saved$payload$workflow(saved$payload)
    shiny::withReactiveDomain(omicsOwnerSession(), runOmicsDesignImport(workflow, list(source_dir = saved$folder),
        saved$folder, NULL, saved$config))
    workflow
}

for (omic in c("lipidomics", "metabolomics")) {
    local({
        omic <- omic
        test_that(sprintf("KIT-358: a %s save with a run removed is saved and reopens", omic), {
            skip_if_not(workflowOwnerCapable())
            seen <- kit358Events()
            saved <- kit358Save(omic)
            expect_false(any(grepl("^error", seen$events)), info = paste(seen$events, collapse = " | "))
            expect_false("KO_3" %in% utils::read.delim(file.path(saved$folder, "design_matrix.tab"))$Run)
            reopened <- kit358Reopen(saved)
            expect_false(any(grepl("^error", seen$events)), info = paste(seen$events, collapse = " | "))
            expect_false("KO_3" %in% reopened$design_matrix$Run)
            expect_setequal(reopened$design_matrix$Run, setdiff(kit358Samples, "KO_3"))
            tables <- getWorkflowOmicsBusTables(reopened, "data_cln")
            expect_false(any(vapply(tables, function(table) "KO_3" %in% names(table), logical(1))))
        })

        test_that(sprintf("KIT-358: a %s column that is in the saved tables but not in the design is still refused", omic), {
            skip_if_not(workflowOwnerCapable())
            seen <- kit358Events()
            saved <- kit358Save(omic)
            designFile <- file.path(saved$folder, "design_matrix.tab")
            edited <- utils::read.delim(designFile, stringsAsFactors = FALSE)
            utils::write.table(edited[edited$Run != "WT_3", ], designFile, sep = "\t", row.names = FALSE, quote = FALSE)
            reopened <- kit358Reopen(saved)
            expect_true(any(grepl("^error.*WT_3", seen$events)), info = paste(seen$events, collapse = " | "))
            expect_null(reopened$design_matrix)
        })
    })
}
