# A label-free or TMT table that lists a protein ID twice for a run is refused with a sentence; before, Save Design
# failed with "'list' object cannot be coerced to type 'double'". Synthetic data only.
library(testthat)

repeatedRuns <- c("s1", "s2", "s3", "s4")

repeatedFile <- function(table) {
    path <- tempfile(fileext = ".txt")
    utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    path
}

repeatedWide <- function(columns, ids) {
    values <- matrix(seq_len(length(ids) * 4L) * 1000, length(ids), dimnames = list(NULL, columns))
    cbind(ids, as.data.frame(values, check.names = FALSE))
}

repeatedMaxQuant <- function(ids, contaminant = NULL) {
    table <- repeatedWide(paste("LFQ intensity", repeatedRuns), ids)
    names(table)[[1L]] <- "Majority protein IDs"
    if (!is.null(contaminant)) table[["Potential contaminant"]] <- contaminant
    importMaxQuantData(repeatedFile(table))
}

repeatedFragPipe <- function(ids) {
    table <- repeatedWide(paste(repeatedRuns, "Intensity"), ids)
    names(table)[[1L]] <- "Protein ID"
    importFragPipeData(repeatedFile(table))
}

repeatedPd <- function(ids) {
    table <- repeatedWide(paste0("Abundance: F1: ", c("126", "127N", "127C", "128N"), ", Sample"), ids)
    names(table)[[1L]] <- "Accession"
    importProteomeDiscovererTMTData(repeatedFile(table))
}

# The design step up to the first thing it needs a project for: a table it can reshape gets that far.
repeatedSave <- function(read, type = "LFQ") {
    runs <- unique(read$data$Run)
    bus <- new.env()
    bus$design_matrix <- data.frame(Run = runs, group = rep(c("A", "B"), each = length(runs) / 2),
        replicates = rep(seq_len(length(runs) / 2), 2))
    bus$data_cln <- as.data.frame(read$data)
    bus$column_mapping <- read$column_mapping
    bus$config_list <- list()
    buildProtDesignStateCheckpoint(bus, type, "Save Design")
}

ids <- sprintf("P%05d", 1:6)
twice <- c(ids, "P00002")
blanks <- replace(ids, 2:4, "")
tail_text <- "MultiScholaR needs one row for each protein. Correct the file and import it again."

test_that("Save Design refuses a repeated ID and repeated blank IDs with a sentence", {
    cases <- list(
        list(repeatedMaxQuant(twice), "LFQ", "(for example P00002, on 2 rows)."),
        list(repeatedFragPipe(blanks), "LFQ", "This file has 3 rows without a protein ID."),
        list(repeatedMaxQuant(blanks), "LFQ", "This file has 3 rows without a protein ID."),
        list(repeatedPd(blanks), "TMT", "This file has 3 rows without a protein ID."))
    for (case in cases) {
        said <- tryCatch(repeatedSave(case[[1L]], case[[2L]]), error = conditionMessage)
        expect_match(said, case[[3L]], fixed = TRUE)
        expect_match(said, tail_text, fixed = TRUE)
    }
})

test_that("up to three repeated IDs are named, with their rows", {
    said <- tryCatch(repeatedSave(repeatedMaxQuant(c(ids, ids[1:4], ids[[1L]]))), error = conditionMessage)
    expect_match(said, "(for example P00001, on 3 rows; P00002, on 2 rows; P00003, on 2 rows).", fixed = TRUE)
    expect_false(grepl("P00004", said))
})

test_that("the import refuses the same tables, before anything is stored", {
    for (case in list(list(repeatedMaxQuant(twice), "maxquant"), list(repeatedFragPipe(blanks), "fragpipe"),
            list(repeatedPd(blanks), "pd_tmt"))) {
        expect_error(refuseProtImportRepeatedIds(case[[1L]], case[[2L]]), class = "prot_import_repeated_id")
    }
})

test_that("a FragPipe file with a repeated ID is still refused by its reader, in its own words", {
    expect_error(repeatedFragPipe(twice), "FragPipe peptide table", class = "prot_import_repeated_protein")
})

test_that("nothing that works today is refused", {
    spectronaut <- expand.grid(PG.ProteinGroups = ids, R.FileName = repeatedRuns, stringsAsFactors = FALSE)
    spectronaut$PG.Quantity <- seq_len(nrow(spectronaut)) * 10
    spectronaut$PG.Qvalue <- 0.001
    working <- list(
        list(repeatedMaxQuant(ids), "maxquant", "LFQ"),
        list(repeatedMaxQuant(replace(ids, 2L, "")), "maxquant", "LFQ"), # one row without an ID
        list(repeatedMaxQuant(twice, contaminant = c(rep("", 6L), "+")), "maxquant", "LFQ"), # filtered out
        list(repeatedFragPipe(replace(ids, 2L, "")), "fragpipe", "LFQ"),
        list(importSpectronautData(repeatedFile(rbind(spectronaut, spectronaut[2L, ]))), "spectronaut", "LFQ"),
        list(repeatedPd(ids), "pd_tmt", "TMT"))
    for (case in working) {
        expect_no_error(refuseProtImportRepeatedIds(case[[1L]], case[[2L]]))
        # Past the reshape: the next thing Save Design needs is the project's state.
        expect_error(repeatedSave(case[[1L]], case[[3L]]), class = "saved_entity_scope")
    }
    # With a mixed-species FASTA the organism filter may still remove the rows; DIA tables are peptide-level.
    expect_no_error(refuseProtImportRepeatedIds(repeatedMaxQuant(blanks), "maxquant", mixedSpeciesFasta = TRUE))
    expect_no_error(refuseProtImportRepeatedIds(list(data_type = "peptide"), "diann"))
})

test_that("a refused Save Design shows the sentence, not the general failure text", {
    notes <- character()
    testthat::local_mocked_bindings(persistProtDesignBuilderArtifacts = function(...) invisible(NULL),
        .package = "MultiScholaR")
    testthat::local_mocked_bindings(showNotification = function(ui, ...) {
        notes <<- c(notes, as.character(ui))
        invisible(NULL)
    }, .package = "shiny")
    read <- repeatedMaxQuant(twice)
    bus <- new.env()
    bus$state_manager <- list(workflow_type = "LFQ")
    bus$data_cln <- as.data.frame(read$data)
    bus$column_mapping <- read$column_mapping
    design <- data.frame(Run = repeatedRuns, group = c("A", "A", "B", "B"), replicates = c(1L, 2L, 1L, 2L))
    bus$design_matrix <- design
    saved <- suppressMessages(runProtDesignBuilderSaveFlow(
        results = list(design_matrix = design, contrasts_tbl = NULL, config_list = list()),
        workflowData = bus, experimentPaths = list(source_dir = withr::local_tempdir()), session = NULL))
    expect_false(saved)
    expect_identical(notes, paste("This file lists the same protein ID on more than one row (for example P00002,",
        "on 2 rows).", tail_text))
})
