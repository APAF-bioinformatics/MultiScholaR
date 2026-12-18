# KIT-410 (ledger row: sparse quantity columns, all omics): a sparse sample/quantity column (rows 1-1000 empty, numbers at rows 1003 and 1004, off the rows vroom
# samples: every 11th row from row 1 in a 1,100-row file) keeps its numbers in the metabolomics and lipidomics readers
# (vendor path, custom pattern, second assay), the transcriptomics refusal counts only the blank cells, the Proteome
# Discoverer .xlsx and the two saved-design reloads keep the numbers. Written first as the shared reproduction (run
# 49212373822: all of these failed on base 98e1b82c0).

k410Rows <- 1100L
k410Pair <- c(1003L, 1004L)
k410Values <- c(12345.5, 67890.25)

k410Sparse <- function() {
    out <- rep("", k410Rows)
    out[k410Pair] <- format(k410Values, nsmall = 2, trim = TRUE)
    out
}

k410Full <- function(offset = 0) format(seq(1000 + offset, by = 7.25, length.out = k410Rows), nsmall = 2, trim = TRUE)

k410Write <- function(table, env) {
    path <- withr::local_tempfile(fileext = ".tsv", .local_envir = env)
    utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    path
}

k410Kinds <- list(
    metab_msdial = list(omic = "metabolomics", key = "msdial", id = "Alignment ID", annotation = "Metabolite name"),
    metab_maf = list(omic = "metabolomics", key = "metabolights_maf", id = "metabolite", annotation = "metabolite_identification"),
    lipid_msdial = list(omic = "lipidomics", key = "msdial", id = "Alignment ID", annotation = "Lipid name"),
    lipid_lipidsearch = list(omic = "lipidomics", key = "lipidsearch", id = "LipidName", annotation = "LipidClass"))

k410Table <- function(kind, sparse = TRUE) {
    table <- data.frame(id = sprintf("F%05d", seq_len(k410Rows)), annotation = paste0("name", seq_len(k410Rows)),
        Sample_A = k410Full(), Sample_B = if (sparse) k410Sparse() else k410Full(3), Sample_C = k410Full(5),
        check.names = FALSE, stringsAsFactors = FALSE)
    names(table)[1:2] <- c(kind$id, kind$annotation)
    table
}

k410Reader <- function(kind) omicsImportReader(omicGuiConfig(kind$omic)$import$readers, kind$key)

k410Paths <- function(kind) {
    if (identical(kind$omic, "metabolomics")) module_ci_metab_import_paths() else module_ci_lipid_import_paths()
}

k410Request <- function(kind, assay, file, samples, vendor_format, assay2_file = NULL) {
    list(assay1_name = "LCMS_Pos", assay1_data = assay, assay1_file = file, assay2_file = assay2_file,
        assay2_name = if (is.null(assay2_file)) "" else "LCMS_Neg", vendor_format = vendor_format,
        detected_format = kind$key, id_col = kind$id, annotation_col = kind$annotation, sample_columns = samples,
        sanitize_names = FALSE, is_pattern = NULL, experiment_paths = k410Paths(kind))
}

# "kept", "sample omitted", "lost: ..." or "refused: <message>"
k410Outcome <- function(payload, assay = "LCMS_Pos") {
    if (inherits(payload, "error")) return(paste0("refused: ", substr(conditionMessage(payload), 1L, 200L)))
    if (!"Sample_B" %in% payload$sample_columns) return("sample omitted")
    value <- payload$assays[[assay]][["Sample_B"]][k410Pair]
    if (isTRUE(all.equal(as.numeric(value), k410Values))) "kept" else paste0("lost: ", paste(value, collapse = "/"))
}

k410Import <- function(kind, request) {
    tryCatch(suppressWarnings(suppressMessages(importOmicsTables(request, omicGuiConfig(kind$omic)))), error = identity)
}

k410Mode <- function(name, mode) {
    kind <- k410Kinds[[name]]
    env <- parent.frame()
    sparse_file <- k410Write(k410Table(kind), env)
    read <- function(path) suppressWarnings(suppressMessages(k410Reader(kind)(path)))
    if (identical(mode, "assay2")) {
        clean_file <- k410Write(k410Table(kind, sparse = FALSE), env)
        first <- read(clean_file)
        samples <- resolveOmicsImportSampleColumns(first$data, kind$key, NULL, first)
        payload <- k410Import(kind, k410Request(kind, first$data, clean_file, samples, kind$key, sparse_file))
        return(k410Outcome(payload, "LCMS_Neg"))
    }
    result <- read(sparse_file)
    vendor <- if (identical(mode, "custom")) "custom" else kind$key
    samples <- resolveOmicsImportSampleColumns(result$data, vendor, if (identical(mode, "custom")) "^Sample_", result)
    k410Outcome(k410Import(kind, k410Request(kind, result$data, sparse_file, samples, vendor)))
}

for (name in names(k410Kinds)) {
    for (mode in c("vendor", "custom", "assay2")) {
        local({
            name <- name
            mode <- mode
            test_that(paste0("KIT-410 repro: ", name, " (", mode, ") keeps the numbers of a sparse sample column"), {
                skip_if_not(workflowOwnerCapable())
                outcome <- k410Mode(name, mode)
                message("K410 PATH ", name, " ", mode, ": ", outcome)
                expect_identical(outcome, "kept")
            })
        })
    }
}

test_that("KIT-410 repro: transcriptomics refuses a sparse count column and counts only the blank cells", {
    skip_if_not(workflowOwnerCapable())
    table <- data.frame(GeneID = sprintf("G%05d", seq_len(k410Rows)), GeneName = paste0("gene", seq_len(k410Rows)),
        S1 = as.character(100L + seq_len(k410Rows)), S2 = rep("", k410Rows), stringsAsFactors = FALSE)
    table$S2[k410Pair] <- c("5", "7")
    file <- k410Write(table, environment())
    preview <- suppressWarnings(previewTrxCountsImport(file))
    request <- list(assay1_name = "counts", assay1_data = preview$assay_data, assay1_file = file, assay2_file = NULL,
        assay2_name = "", vendor_format = "trx_counts", detected_format = preview$detected_format,
        id_col = "GeneID", annotation_col = "GeneName", sample_columns = NULL, sanitize_names = FALSE,
        is_pattern = "", experiment_paths = module_ci_lipid_import_paths())
    outcome <- tryCatch(suppressWarnings(importOmicsTables(request, omicGuiConfig("transcriptomics"))), error = identity)
    expect_s3_class(outcome, "trx_counts_na")
    message("K410 PATH trx: ", if (inherits(outcome, "error")) conditionMessage(outcome) else "imported")
    expect_match(conditionMessage(outcome), "(1098 cell(s);", fixed = TRUE)
})

test_that("KIT-410 repro: PD .xlsx keeps the numbers of an abundance column empty in readxl's first 1,000 rows", {
    skip_if_not_installed("writexl")
    ids <- sprintf("P%05d", seq_len(k410Rows))
    sparse <- rep(NA_real_, k410Rows)
    sparse[c(1001L, 1002L)] <- k410Values
    table <- data.frame(Accession = ids, `Abundance: F1: 126, Sample_A` = sparse,
        `Abundance: F1: 127N, Sample_B` = seq(1000, by = 7.25, length.out = k410Rows), check.names = FALSE)
    path <- withr::local_tempfile(fileext = ".xlsx")
    writexl::write_xlsx(table, path)
    outcome <- tryCatch(suppressWarnings(suppressMessages(importProteomeDiscovererTMTData(path))), error = identity)
    result <- if (inherits(outcome, "error")) paste0("refused: ", substr(conditionMessage(outcome), 1L, 200L)) else {
        keep <- outcome$data$Run == "126_Sample_A"
        value <- outcome$data$Abundance[keep][match(ids[c(1001L, 1002L)], outcome$data$Protein.Ids[keep])]
        if (isTRUE(all.equal(as.numeric(value), k410Values))) "kept" else paste0("lost: ", paste(value, collapse = "/"))
    }
    message("K410 PATH pd_xlsx: ", result)
    expect_identical(result, "kept")
})

test_that("KIT-410 repro: the saved-design reload of an omics assay keeps a sparse column (readOmicsDesignTable)", {
    table <- data.frame(id = sprintf("F%05d", seq_len(k410Rows)), Sample_A = as.numeric(k410Full()),
        Sample_B = NA_real_, stringsAsFactors = FALSE)
    table$Sample_B[k410Pair] <- k410Values
    path <- withr::local_tempfile(fileext = ".tab")
    # as the import writes data_cln_<assay>.tab (writeOmicsImportArtifacts): write.table's default na = "NA"
    utils::write.table(table, file = path, sep = "\t", row.names = FALSE, quote = FALSE)
    read <- suppressWarnings(readOmicsDesignTable(path))
    value <- read$Sample_B[k410Pair]
    result <- if (isTRUE(all.equal(as.numeric(value), k410Values))) "kept" else {
        paste0("lost: ", paste(value, collapse = "/"), " (type ", typeof(read$Sample_B), ")")
    }
    message("K410 PATH reload_omics: ", result)
    expect_identical(result, "kept")
})

test_that("KIT-410 repro: the saved-design reload of proteomics keeps a sparse column (loadProtDesignImportedConfigAndTables)", {
    folder <- withr::local_tempdir()
    ini::write.ini(list(globalParameters = list(workflow_type = "LFQ")), file.path(folder, "config.ini"))
    table <- data.frame(Protein.Ids = sprintf("P%05d", seq_len(k410Rows)), Run = "S1",
        Intensity = NA_real_, stringsAsFactors = FALSE)
    table$Intensity[k410Pair] <- k410Values
    utils::write.table(table, file.path(folder, "data_cln.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    utils::write.table(data.frame(Run = "S1", group = "a"), file.path(folder, "design_matrix.tab"), sep = "\t",
        row.names = FALSE, quote = FALSE)
    workflow <- new.env(parent = emptyenv())
    artifacts <- suppressWarnings(suppressMessages(loadProtDesignImportedConfigAndTables(workflow,
        list(source_dir = folder), file.path(folder, "design_matrix.tab"), file.path(folder, "data_cln.tab"),
        file.path(folder, "contrast_strings.tab"), readConfig = function(file) list(globalParameters = list()),
        showNotification = function(...) NULL)))
    value <- artifacts$importedDataCln$Intensity[k410Pair]
    result <- if (isTRUE(all.equal(as.numeric(value), k410Values))) "kept" else {
        paste0("lost: ", paste(value, collapse = "/"), " (type ", typeof(artifacts$importedDataCln$Intensity), ")")
    }
    message("K410 PATH reload_prot: ", result)
    expect_identical(result, "kept")
})

for (name in names(k410Kinds)) {
    local({
        name <- name
        test_that(paste0("KIT-410 guards: ", name, " leaves an all-empty column out and keeps a numbers-and-text column as text, out of the samples"), {
            skip_if_not(workflowOwnerCapable())
            kind <- k410Kinds[[name]]
            table <- k410Table(kind)
            table$Comment <- ""
            table$Sample_D <- k410Sparse()
            table$Sample_D[k410Pair] <- c("abc", "12345.5")
            path <- k410Write(table, environment())
            result <- suppressWarnings(suppressMessages(k410Reader(kind)(path)))
            expect_true("Sample_B" %in% result$sample_columns)
            expect_false("Comment" %in% result$sample_columns)
            expect_false("Sample_D" %in% result$sample_columns)
            expect_type(result$data$Comment, "logical")
            # numbers and other text: kept as the text re-read (KIT-417 reports it); not a sample column
            expect_type(result$data$Sample_D, "character")
            expect_identical(result$data$Sample_D[k410Pair], c("abc", "12345.5"))
            expect_equal(result$data$Sample_B[k410Pair], k410Values)
        })
    })
}

test_that("KIT-410: the recovery reads a failed or misaligned second read as an error", {
    table <- data.frame(id = c("a", "b"), x = c("", ""), stringsAsFactors = FALSE)
    path <- k410Write(table, environment())
    data <- vroom::vroom(path, delim = "\t", show_col_types = FALSE)
    expect_error(recoverSparseNumericColumns(data, paste0(path, ".absent")), class = "import_column_reread_failed")
    expect_type(recoverSparseNumericColumns(data, path)$x, "logical")
    flags <- k410Write(data.frame(id = c("a", "b"), flag = c("", "TRUE"), stringsAsFactors = FALSE), environment())
    expect_type(recoverSparseNumericColumns(vroom::vroom(flags, delim = "\t", show_col_types = FALSE), flags)$flag, "logical")
})

test_that("VAL-1184 D1: a saved design's Run column is read as text by the design-only import and by Import existing design", {
    path <- withr::local_tempfile(fileext = ".tsv")
    utils::write.table(data.frame(Run = c("50590", "100000", "50591"), group = c("a", "b", "a")), path, sep = "\t", quote = FALSE,
        row.names = FALSE)
    expect_identical(readOmicsDesignTable(path)$Run, c("50590", "100000", "50591"))
    readTabular <- eval(formals(loadProtDesignImportedConfigAndTables)$readTabular)
    expect_identical(readTabular(path)$Run, c("50590", "100000", "50591"))
})
