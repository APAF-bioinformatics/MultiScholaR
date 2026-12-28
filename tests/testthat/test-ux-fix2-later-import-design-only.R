# A design file on its own is checked against the sample columns chosen at import: a numeric annotation column (m.z,
# retention time) is not a sample.

uxdoImport <- function(design_of) {
    testthat::local_mocked_bindings(showNotification = function(...) NULL, removeNotification = function(...) NULL,
        showModal = function(...) NULL, removeModal = function(...) NULL, .package = "shiny")
    payload <- module_ci_metab_design_payload(layout = "lc_pair")
    payload$data_cln <- lapply(payload$data_cln, function(table) {
        table$m.z <- seq_len(nrow(table)) + 100.5
        table$Retention.Time <- seq_len(nrow(table)) / 10
        table
    })
    folder <- tempfile("uxdo-folder-")
    dir.create(folder)
    utils::write.table(design_of(payload$design_matrix), file.path(folder, "design_matrix.tab"), sep = "\t",
        row.names = FALSE, quote = FALSE)
    paths <- module_ci_metab_design_paths()
    paths$source_dir <- tempfile("uxdo-source-")
    dir.create(paths$source_dir)
    workflow <- module_ci_metab_design_workflow(payload)
    session <- shiny::MockShinySession$new()
    result <- shiny::withReactiveDomain(session,
        runOmicsDesignOnlyImport(workflow, paths, folder, NULL, omicGuiConfig("metabolomics"), session))
    list(result = result, workflow = workflow, samples = payload$design_matrix$Run)
}

test_that("a correct design file is taken although the tables hold numeric annotation columns", {
    imported <- uxdoImport(identity)
    expect_true(imported$result$ok, info = imported$result$errorMessage)
    expect_setequal(as.character(imported$workflow$design_matrix$Run), imported$samples)
})

test_that("a sample missing from the design file is still refused by name", {
    imported <- uxdoImport(function(design) design[-1L, ])
    expect_false(imported$result$ok)
    expect_match(imported$result$errorMessage, paste0("not in the design file (1): ", imported$samples[[1L]], "."),
        fixed = TRUE)
    expect_no_match(imported$result$errorMessage, "Retention.Time", fixed = TRUE)
})
