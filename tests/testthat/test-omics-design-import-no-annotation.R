# A design folder saved from data without an annotation column: the design save writes `"annotation_col":{}`, which
# read back as an empty list and stopped the import with "missing value where TRUE/FALSE needed".

# A folder as the design save writes it (the real writer), from a payload whose tables name no annotation column.
noAnnotationFolder <- function(root, payload) {
    annotation <- payload$column_mapping$annotation_col
    tables <- lapply(payload$data_cln, function(table) table[setdiff(names(table), annotation)])
    mapping <- payload$column_mapping
    mapping["annotation_col"] <- list(NULL)
    suppressMessages(writeOmicsDesignArtifacts(root, list(design_matrix = payload$design_matrix, data_cln = tables,
        contrasts_tbl = payload$contrasts_tbl), mapping, NULL))
    mapping
}

for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    test_that(sprintf("a saved design without an annotation column imports (%s)", omic), {
        lipid <- identical(omic, "lipidomics")
        payload <- if (lipid) module_ci_lipid_design_payload(layout = "combined") else
            module_ci_metab_design_payload(layout = "combined")
        workflow <- if (lipid) module_ci_lipid_design_workflow(payload) else module_ci_metab_design_workflow(payload)
        paths <- if (lipid) module_ci_lipid_design_paths() else module_ci_metab_design_paths()
        root <- withr::local_tempdir(pattern = "no-annotation-")
        mapping <- noAnnotationFolder(root, payload)
        config <- validateOmicGuiConfig(omicGuiConfig(omic))
        config$design$design_import$qc_baseline <- function(...) invisible(NULL)

        result <- tryCatch(suppressWarnings(suppressMessages(shiny::withReactiveDomain(omicsOwnerSession(), {
            imported <- readOmicsDesignImport(root, config, paths$source_dir)
            commitOmicsDesignImport(workflow, imported, paths$source_dir, config)
        }))), error = function(error) error)

        expect_false(inherits(result, "error"), info = if (inherits(result, "error")) conditionMessage(result))
        expect_null(workflow$column_mapping$annotation_col)
        expect_identical(workflow$column_mapping$sample_columns, mapping$sample_columns)
        expect_length(workflow$state_manager$getHistory(), 2L)
    })
})

test_that("a saved design without an annotation column reads with no annotation value (transcriptomics)", {
    root <- withr::local_tempdir(pattern = "no-annotation-trx-")
    design <- data.frame(Run = c("A_1", "A_2", "B_1", "B_2"), group = c("A", "A", "B", "B"), replicates = c(1, 2, 1, 2))
    counts <- data.frame(gene = c("g1", "g2"), A_1 = 1:2, A_2 = 3:4, B_1 = 5:6, B_2 = 7:8)
    mapping <- list(lipid_id_col = "gene", annotation_col = NULL, sample_columns = design$Run, is_pattern = NA_character_)
    suppressMessages(writeOmicsDesignArtifacts(root, list(design_matrix = design, data_cln = list(counts = counts)),
        mapping, NULL))
    writeLines("[globalParameters]", file.path(root, "config.ini"))

    imported <- suppressMessages(readOmicsDesignImport(root, validateOmicGuiConfig(omicGuiConfig("transcriptomics")), root))

    expect_null(imported$column_mapping$annotation_col)
    expect_identical(imported$column_mapping$lipid_id_col, "gene")
    expect_identical(imported$column_mapping$sample_columns, design$Run)
})
