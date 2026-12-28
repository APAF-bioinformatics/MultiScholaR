# Two row filters of the LFQ import that are off unless ticked: MaxQuant's "Only identified by site" rows and FragPipe's
# contaminant rows. Synthetic values only.
library(testthat)

s24Table <- function(table) {
    path <- tempfile(fileext = ".tsv")
    utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    path
}
s24MaxQuant <- function() {
    s24Table(data.frame(`Protein IDs` = sprintf("P%02d", 1:8), `LFQ intensity A1` = 1:8 + 0.5,
        `LFQ intensity B1` = 1:8 + 1.5, `Potential contaminant` = c("+", rep("", 7)),
        `Only identified by site` = c("+", "+", "+", rep("", 5)), check.names = FALSE))
}
s24FragPipe <- function() {
    s24Table(data.frame(Protein = c("sp|P01|A", "contam_sp|P02|B", "sp|P03|C", "contam_sp|P04|D"),
        `Protein ID` = sprintf("P%02d", 1:4), `A1 MaxLFQ Intensity` = 1:4 + 0.5, `B1 MaxLFQ Intensity` = 1:4 + 1.5,
        check.names = FALSE))
}
s24Quiet <- function(x) suppressWarnings(suppressMessages(x))
s24Ids <- function(result) sort(unique(as.character(result$data$Protein.Ids)))

test_that("MaxQuant rows only identified by site stay unless the box is ticked, and are counted when it is", {
    path <- s24MaxQuant()
    off <- s24Quiet(importMaxQuantData(path))
    expect_identical(s24Ids(off), sprintf("P%02d", 2:8))
    expect_false("only_identified_by_site" %in% names(off$import_options))
    on <- s24Quiet(importMaxQuantData(path, filter_identified_by_site = TRUE))
    expect_identical(s24Ids(on), sprintf("P%02d", 4:8))
    # P01 is a contaminant as well: it is counted once, with the contaminants
    expect_identical(on$import_options$only_identified_by_site, list(column_found = TRUE, rows_removed = 2L))
    kept <- off$data[off$data$Protein.Ids %in% s24Ids(on), ]
    expect_identical(as.data.frame(on$data), as.data.frame(kept))
    bare <- s24Table(data.frame(`Protein IDs` = "P01", `LFQ intensity A1` = 1, check.names = FALSE))
    expect_identical(s24Quiet(importMaxQuantData(bare, filter_identified_by_site = TRUE))$import_options$only_identified_by_site,
        list(column_found = FALSE, rows_removed = 0L))
})

test_that("FragPipe contaminant rows stay unless the box is ticked, and are counted when it is", {
    path <- s24FragPipe()
    off <- s24Quiet(importFragPipeData(path))
    expect_identical(s24Ids(off), sprintf("P%02d", 1:4))
    expect_false("fragpipe_contaminants" %in% names(off$import_options))
    on <- s24Quiet(importFragPipeData(path, filter_contaminants = TRUE))
    expect_identical(s24Ids(on), c("P01", "P03"))
    expect_identical(on$import_options$fragpipe_contaminants, list(column_found = TRUE, rows_removed = 2L))
})

test_that("the import hands the ticked boxes to the readers, and nothing new when they are off", {
    seen <- list()
    reader <- function(name) function(...) {
        seen[[name]] <<- names(list(...))
        list(data = NULL)
    }
    readers <- list(maxquant = reader("maxquant"), fragpipe = reader("fragpipe"))
    importProteomicsData("maxquant", "x", list(), readers)
    importProteomicsData("fragpipe", "x", list(), readers)
    expect_identical(seen$maxquant, c("filepath", "use_lfq", "filter_contaminants"))
    expect_identical(seen$fragpipe, c("filepath", "use_maxlfq"))
    on <- list(filter_identified_by_site = TRUE, filter_fragpipe_contaminants = TRUE)
    importProteomicsData("maxquant", "x", on, readers)
    importProteomicsData("fragpipe", "x", on, readers)
    expect_true("filter_identified_by_site" %in% seen$maxquant)
    expect_true("filter_contaminants" %in% seen$fragpipe)
})

test_that("the boxes start off and the page names the rows removed", {
    ui <- function(format) paste(as.character(buildProtImportFormatSpecificOptionsUi(format, shiny::NS("x"))), collapse = "")
    for (id in c("maxquant_filter_site", "fragpipe_filter_contaminants")) {
        html <- ui(if (startsWith(id, "maxquant")) "maxquant" else "fragpipe")
        box <- regmatches(html, regexpr(sprintf("<input[^>]*id=\"x-%s\"[^>]*>", id), html))
        expect_length(box, 1L)
        expect_false(grepl("checked", box, fixed = TRUE))
        expect_match(html, "stay in the data", fixed = TRUE)
    }
    said <- as.character(buildProtImportRowFilterUi(list(
        only_identified_by_site = list(column_found = TRUE, rows_removed = 2L))))
    expect_match(paste(said, collapse = ""), "Rows marked 'Only identified by site' removed: 2.", fixed = TRUE)
    expect_null(buildProtImportRowFilterUi(list(format = "maxquant")))
})

test_that("the record of a stored import holds the counts", {
    root <- withr::local_tempdir()
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "s24-record", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    result <- s24Quiet(importFragPipeData(s24FragPipe(), filter_contaminants = TRUE))
    recordDIAImportMetadata(manager, result$data, result, list(entity_id = "import-1"))
    path <- withr::local_tempfile(fileext = ".json")
    writeWorkflowAnalysisRecord(manager, path)
    back <- jsonlite::read_json(path, simplifyVector = FALSE)
    expect_identical(back$import_options$fragpipe_contaminants$rows_removed, 2L)
})

test_that("a pilot run with few peptides can be kept: the box allows 1 and still starts at 500", {
    html <- as.character(mod_prot_qc_peptide_sample_ui("x"))
    box <- regmatches(html, regexpr("<input[^>]*id=\"x-min_peptides_per_sample\"[^>]*>", html))
    for (attribute in c("value=\"500\"", "min=\"1\"", "step=\"1\"")) expect_match(box, attribute, fixed = TRUE)
})
