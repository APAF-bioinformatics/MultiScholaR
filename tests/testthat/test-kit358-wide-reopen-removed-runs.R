# KIT-358: a lipidomics or metabolomics folder the design builder saved after removing runs is saved, and reopens as the
# saved object (same samples, same tables); a column that is still in the saved tables but not in the design is still
# refused (as KIT-354, transcriptomics).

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

# Eight runs in two groups, two removed (one per group): the builder's payload (tables trimmed to the kept runs, the
# import's mapping unchanged), committed as the Save button commits it.
kit358Samples <- c("WT_1", "WT_2", "WT_3", "WT_4", "KO_1", "KO_2", "KO_3", "KO_4")
kit358Removed <- c("WT_4", "KO_4")

kit358Payload <- function(omic) {
    prefix <- if (identical(omic, "lipidomics")) "lipid" else "metab"
    helper <- function(name, ...) get(sprintf("module_ci_%s_design_%s", prefix, name))(...)
    list(design_matrix = helper("matrix", samples = kit358Samples),
        data_cln = helper("assays", layout = "lc_pair", samples = kit358Samples),
        config_list = helper("config"), column_mapping = helper("column_mapping", kit358Samples),
        workflow = function(payload) helper("workflow", payload))
}

# The assay tables of a lipid or metab object.
kit358Tables <- function(object) {
    if (methods::is(object, "LipidomicsAssayData")) object@lipid_data else object@metabolite_data
}

kit358Save <- function(omic, removed = kit358Removed) {
    payload <- kit358Payload(omic)
    config <- omicGuiConfig(omic)
    config$design$design_import$qc_baseline <- function(...) invisible(NULL)
    workflow <- payload$workflow(payload)
    root <- tempfile("kit358-")
    dir.create(root)
    results <- buildOmicsDesignSavePayload(payload$design_matrix, removed, payload$data_cln, payload$column_mapping, NULL,
        payload$config_list, "~ 0 + group", idKey = config$design$id_mapping_key)
    committed <- shiny::withReactiveDomain(omicsOwnerSession(), commitOmicsDesign(workflow, results, root, config))
    list(folder = root, payload = payload, config = config, object = committed$object)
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
        test_that(sprintf("KIT-358: a %s save with two runs removed is saved and reopens as saved", omic), {
            skip_if_not(workflowOwnerCapable())
            seen <- kit358Events()
            saved <- kit358Save(omic)
            expect_false(any(grepl("^error", seen$events)), info = paste(seen$events, collapse = " | "))
            kept <- setdiff(kit358Samples, kit358Removed)
            expect_setequal(saved$object@design_matrix$Run, kept)
            reopened <- kit358Reopen(saved)
            expect_false(any(grepl("^error", seen$events)), info = paste(seen$events, collapse = " | "))
            expect_setequal(reopened$design_matrix$Run, kept)
            object <- reopened$state_manager$getState(saved$config$design$state_name)
            expect_setequal(object@design_matrix$Run, saved$object@design_matrix$Run)
            expect_identical(names(kit358Tables(object)), names(kit358Tables(saved$object)))
            for (assay in names(kit358Tables(object))) {
                again <- as.data.frame(kit358Tables(object)[[assay]])
                was <- as.data.frame(kit358Tables(saved$object)[[assay]])
                expect_false(any(kit358Removed %in% names(again)))
                expect_identical(names(again), names(was))
                expect_equal(again, was, ignore_attr = TRUE)
            }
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
