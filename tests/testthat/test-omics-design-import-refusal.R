# GUI audit R4, P-11 / A103-05 and A103-04: the design import's preflight, live for lipid and metab. An imported design
# the DA preflight finds invalid (no `group`, no `replicates`, a run the assays lack) is refused with
# "Invalid <omic> design import: ..." before the bus, the owner or the source directory is written. Before the repair
# the metab import ran no preflight: it wrote the configuration, mapping, design and contrasts, then failed.

designImportDropColumn <- function(column) {
    function(root) {
        path <- file.path(root, "design_matrix.tab")
        design <- utils::read.delim(path, check.names = FALSE)
        utils::write.table(design[setdiff(names(design), column)], path, sep = "\t", quote = FALSE, row.names = FALSE)
    }
}

designImportRefusalEdits <- list(
    no_group = list(edit = designImportDropColumn("group"), error = "Design matrix is missing group column 'group'."),
    no_replicates = list(edit = designImportDropColumn("replicates"),
        error = "Design matrix is missing required 'replicates' column."),
    drifted_run = list(edit = function(root) {
        path <- file.path(root, "design_matrix.tab")
        design <- utils::read.delim(path, check.names = FALSE)
        design$Run[[1L]] <- "ZZ_9"
        utils::write.table(design, path, sep = "\t", quote = FALSE, row.names = FALSE)
    }, error = "ZZ_9"))

for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    test_that(sprintf("P-11: an invalid imported design is refused before anything is written (%s)", omic), {
        for (case in names(designImportRefusalEdits)) {
            fixture <- designImportRefusalFixture(omic)
            before <- designImportRefusalWritten(fixture)
            run <- designImportRefusalRun(omic, fixture, designImportRefusalEdits[[case]]$edit)
            expect_s3_class(run$result, "omics_design_refused")
            expect_match(conditionMessage(run$result), sprintf("Invalid %s design import: ", omic), fixed = TRUE, info = case)
            expect_match(conditionMessage(run$result), designImportRefusalEdits[[case]]$error, fixed = TRUE, info = case)
            expect_identical(designImportRefusalWritten(fixture), before, info = case)
            expect_identical(before$history, "initial", info = case)
            expect_true(before$pending, info = case)
        }
    })
})

test_that("P-11: a valid metab import is as before: the contrasts are the file's, not the preflight's normalised table", {
    fixture <- designImportRefusalFixture("metabolomics")
    run <- designImportRefusalRun("metabolomics", fixture)
    expect_false(inherits(run$result, "error"))
    expect_identical(fixture$workflow$contrasts_tbl, readOmicsDesignImportContrasts(file.path(run$root, "contrast_strings.tab")))
    expect_identical(fixture$workflow$state_manager$getHistory(), c("initial", "metab_raw_data_s4"))
})

# VAL-1253: a row the file marks as blank or empty leaves before the checks, so it needs no group or replicate number.
test_that("an imported design is not refused for a blank row without a group", {
    mark <- function(root) {
        path <- file.path(root, "design_matrix.tab")
        design <- utils::read.delim(path, check.names = FALSE)
        design$sample_role <- "sample"
        design$sample_role[[nrow(design)]] <- "blank"
        design$group[[nrow(design)]] <- NA
        design$replicates[[nrow(design)]] <- NA
        utils::write.table(design, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    }
    for (omic in c("lipidomics", "metabolomics")) {
        fixture <- designImportRefusalFixture(omic)
        run <- designImportRefusalRun(omic, fixture, mark)
        expect_false(inherits(run$result, "error"), info = omic)
        written <- utils::read.delim(file.path(run$root, "design_matrix.tab"), check.names = FALSE)
        blank <- written$Run[[nrow(written)]]
        expect_identical(as.character(fixture$workflow$design_matrix$Run), as.character(utils::head(written$Run, -1L)),
            info = omic)
        for (table in getWorkflowOmicsBusTables(fixture$workflow, "data_cln")) {
            expect_false(blank %in% names(table), info = omic)
        }
    }
})
