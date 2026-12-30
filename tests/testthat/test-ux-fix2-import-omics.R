# Repairs of the full UX audit, lane import-omics: G1-02, G1-03, G1-10, G1-11, G1-28, G2-07, G2-14, G2-17, G2-18, G3-13.
# Made-up data only. The vendor headings are those of the vendors' exports; the numbers are invented.

uxfSamples <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")

uxfDir <- function(env = parent.frame()) {
    dir <- withr::local_tempdir(.local_envir = env)
    dir.create(file.path(dir, "source"))
    dir
}

uxfTable <- function(samples = uxfSamples, id = "Alignment ID", n = 4L) {
    table <- stats::setNames(data.frame(paste0("F", seq_len(n)), paste("Feature", seq_len(n))), c(id, "Name"))
    for (i in seq_along(samples)) table[[samples[[i]]]] <- seq_len(n) * 100 + i + 0.5
    table
}

uxfWrite <- function(table, dir, name, sep = "\t", dec = ".") {
    path <- file.path(dir, name)
    utils::write.table(table, path, sep = sep, dec = dec, row.names = FALSE, quote = FALSE)
    path
}

uxfImport <- function(omic) omicGuiConfig(omic)$import

uxfPreview <- function(path, omic) previewOmicsImport(path, uxfImport(omic))

uxfText <- function(output) paste(as.character(output$html %||% output), collapse = " ")

uxfServer <- function(omic, dir, code) {
    withr::local_options(multischolar.test_mode = TRUE)
    workflow <- shiny::reactiveValues(tab_status = list(setup_import = "pending", design_matrix = "disabled"),
        processing_log = list(), data_tbl = NULL)
    config <- omicGuiConfig(omic)
    shiny::testServer(mod_omic_import_server, args = list(id = "import", workflow_data = workflow,
        experiment_paths = list(source_dir = file.path(dir, "source")), config = config), {
        code(session, output, workflow)
    })
}

uxfChoose <- function(session, path, slot = "assay1") {
    value <- data.frame(name = basename(path), size = file.size(path), type = "text/plain", datapath = path)
    do.call(session$setInputs, stats::setNames(list(value), paste0(slot, "_file_std")))
}

uxfColumns <- function(session, omic, id = "Alignment ID", annotation = "Name") {
    values <- list(vendor_format = if (omic == "transcriptomics") "trx_counts" else "msdial",
        assay1_name = "LCMS_Pos", annotation_col = annotation, sanitize_names = FALSE, is_pattern = "",
        exclude_norm = TRUE, negative_handling = "missing", sample_cols_pattern = "")
    values[[if (omic == "metabolomics") "metabolite_id_col" else "lipid_id_col"]] <- id
    do.call(session$setInputs, values)
}

uxfBinary <- function(dir, seed) {
    set.seed(seed)
    path <- file.path(dir, sprintf("binary_%d.txt", seed))
    writeBin(as.raw(sample(0:255, 5000, TRUE)), path)
    path
}

test_that("G1-02: after an unreadable file nothing is imported, and the good file can be chosen again", {
    skip_if_not(workflowOwnerCapable())
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        dir <- uxfDir()
        id <- if (omic == "transcriptomics") "GeneID" else "Alignment ID"
        table <- uxfTable(id = id)
        if (omic == "transcriptomics") table[uxfSamples] <- round(table[uxfSamples])
        good <- uxfWrite(table, dir, "first_experiment.tsv")
        bad <- uxfBinary(dir, 1L)
        uxfServer(omic, dir, function(session, output, workflow) {
            uxfColumns(session, omic, id)
            uxfChoose(session, good)
            uxfChoose(session, bad)
            session$setInputs(process_import = 1)
            expect_null(workflow$processing_log$setup_import, info = omic)
            expect_length(list.files(file.path(dir, "source"), recursive = TRUE), 0L)
            text <- uxfText(output$read_error)
            expect_match(text, "This file was not read: binary_1.txt. Nothing has been imported from it.",
                fixed = TRUE, info = omic)
            expect_match(text, "binary_1.txt is not a text table", fixed = TRUE, info = omic)
            uxfChoose(session, good)
            session$setInputs(process_import = 2)
            expect_identical(workflow$processing_log$setup_import$n_samples, 6L, info = omic)
            expect_identical(list.files(file.path(dir, "source", "import_sources")), "assay1_first_experiment.tsv")
        })
    }
})

test_that("G2-07: files that are not text are refused with a sentence and nothing of their content", {
    dir <- uxfDir()
    paths <- c(vapply(1:10, function(seed) uxfBinary(dir, seed), ""),
        file.path(dir, c("book.xlsx", "table.parquet", "empty.csv", "blank.txt")))
    writeBin(c(charToRaw("PK"), as.raw(c(3, 4)), charToRaw("xl/workbook.xml")), paths[[11L]])
    writeBin(c(charToRaw("PAR1"), as.raw(c(21, 0, 250, 66))), paths[[12L]])
    file.create(paths[[13L]])
    writeLines(c("", "  "), paths[[14L]])
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        for (path in paths) {
            error <- tryCatch(uxfImport(omic)$preview(path, import = uxfImport(omic)), error = identity)
            expect_s3_class(error, "omics_import_invalid")
            message <- conditionMessage(error)
            expect_true(validUTF8(message) && !grepl("[^ -~]", message), info = paste(omic, basename(path)))
            # P-3: Excel is read now; a broken workbook and Parquet have their own sentences.
            expected <- switch(basename(path), empty.csv = , blank.txt = "This file is empty.",
                book.xlsx = "book.xlsx could not be opened as an Excel workbook",
                table.parquet = "table.parquet is a Parquet file, which cannot be read here.",
                paste(basename(path), "is not a text table, so it was not read."))
            expect_match(message, expected, fixed = TRUE, info = paste(omic, basename(path)))
        }
    }
})

test_that("G2-07: a table with accented letters saved as Latin-1 is read, and its names are valid text", {
    dir <- uxfDir()
    path <- file.path(dir, "latin.csv")
    writeBin(c(charToRaw("Alignment ID,Name,Konz "), as.raw(0xb5), charToRaw(",S_1\nF1,Caf"), as.raw(0xe9),
        charToRaw(",1.5,2.5\n")), path)
    preview <- uxfPreview(path, "metabolomics")
    expect_true(all(validUTF8(c(preview$headers, preview$assay_data$Name))))
    expect_identical(preview$assay_data$Name, "Caf\u00e9")
})

test_that("G2-18: tab, comma, semicolon with decimal comma and .tab give the same table", {
    dir <- uxfDir()
    table <- uxfTable(id = "LipidName")
    table$LipidClass <- "PC"
    paths <- c(uxfWrite(table, dir, "a.tsv"), uxfWrite(table, dir, "b.csv", sep = ","),
        uxfWrite(table, dir, "c.csv", sep = ";", dec = ","), uxfWrite(table, dir, "d.tab"),
        uxfWrite(table, dir, "e.txt", sep = ";"))
    for (omic in c("lipidomics", "metabolomics")) {
        first <- uxfPreview(paths[[1L]], omic)
        for (path in paths[-1L]) {
            other <- uxfPreview(path, omic)
            expect_identical(other$headers, first$headers, info = basename(path))
            expect_identical(other$import_result$sample_columns, uxfSamples, info = basename(path))
            expect_equal(as.data.frame(other$assay_data)[uxfSamples], as.data.frame(first$assay_data)[uxfSamples],
                info = basename(path))
        }
    }
    one <- file.path(dir, "one.csv")
    writeLines(c("onlyonecolumn", "1"), one)
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        expect_error(uxfImport(omic)$preview(one, import = uxfImport(omic)), "read as one single column")
    }
})

uxfMsdial <- function(dir) {
    heads <- c("Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name", "Adduct type",
        "Post curation result", "Fill %", "Isotope tracking parent ID", "Isotope tracking weight number",
        "Matched peaks count", "S/N average", "MS1 isotopic spectrum", "MS/MS spectrum")
    fixed <- c("0", "1.5", "200.1", "PC 1", "M+H", "null", "1", "0", "0", "3", "12.5", "null", "null")
    blank <- rep("", length(heads) - 1L)
    above <- function(label, values, tail) paste(c(blank, label, values, tail), collapse = "\t")
    groups <- rep(c("KO", "WT"), each = 3L)
    lines <- c(above("Class", groups, rep("NA", 4L)), above("File type", rep("Sample", 6L), rep("NA", 4L)),
        above("Injection order", 1:6, rep("NA", 4L)),
        above("Batch ID", rep(1, 6L), c("Average", "Average", "Stdev", "Stdev")),
        paste(c(heads, uxfSamples, "KO", "WT", "KO", "WT"), collapse = "\t"),
        paste(c(fixed, 101:106, 102, 105, 1, 1), collapse = "\t"),
        paste(c(replace(fixed, 1L, "1"), 201:206, 202, 205, 1, 1), collapse = "\t"))
    path <- file.path(dir, "alignment.txt")
    writeLines(lines, path)
    path
}

test_that("G2-14: an MS-DIAL alignment table as MS-DIAL writes it gives exactly its samples", {
    dir <- uxfDir()
    for (omic in c("lipidomics", "metabolomics")) {
        preview <- uxfPreview(uxfMsdial(dir), omic)
        expect_identical(preview$import_result$sample_columns, uxfSamples, info = omic)
        expect_identical(preview$headers[[1L]], "Alignment ID", info = omic)
        expect_identical(nrow(preview$assay_data), 2L, info = omic)
        expect_identical(preview$detected_format, "msdial", info = omic)
    }
})

test_that("G1-03: the known annotation columns of XCMS, Progenesis QI and Compound Discoverer are not samples", {
    dir <- uxfDir()
    vendor <- list(
        xcms = c("feature_id", "mzmed", "mzmin", "mzmax", "rtmed", "rtmin", "rtmax", "npeaks", "ms_level"),
        progenesis = c("Compound", "Neutral mass (Da)", "m/z", "Charge", "Retention time (min)",
            "Chromatographic peak width (min)", "Identifications", "Anova (p)", "Max Fold Change",
            "Maximum Abundance", "Minimum CV%", "Score", "Fragmentation Score", "Mass Error (ppm)",
            "Isotope Similarity", "Retention Time Error (mins)"),
        compound_discoverer = c("Name", "Annot. DeltaMass [ppm]", "Calc. MW", "m/z", "RT [min]", "Area (Max.)",
            "# ChemSpider Results", "mzCloud Best Match", "Group Area: KO", "Group Area: WT", "Group CV [%]: KO",
            "Ratio: (KO) / (WT)", "P-value: (KO) / (WT)"))
    for (format in names(vendor)) {
        table <- as.data.frame(stats::setNames(rep(list(c(1.5, 2.5)), length(vendor[[format]])), vendor[[format]]),
            check.names = FALSE)
        samples <- if (format == "compound_discoverer") sprintf("Area: %s.raw (F%d)", uxfSamples, 1:6) else uxfSamples
        for (i in seq_along(samples)) table[[samples[[i]]]] <- c(10, 20) + i
        path <- file.path(dir, paste0(format, ".csv"))
        utils::write.csv(table, path, row.names = FALSE)
        for (omic in c("lipidomics", "metabolomics")) {
            expect_identical(uxfPreview(path, omic)$import_result$sample_columns, samples,
                info = paste(format, omic))
        }
    }
})

test_that("G1-03 and G1-28: the list shows what will be imported, and an unticked column does not reach the design", {
    skip_if_not(workflowOwnerCapable())
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        dir <- uxfDir()
        id <- if (omic == "transcriptomics") "GeneID" else "Alignment ID"
        table <- uxfTable(c(uxfSamples, "Group_mean"), id)
        table[c(uxfSamples, "Group_mean")] <- round(table[c(uxfSamples, "Group_mean")])
        path <- uxfWrite(table, dir, "with_mean.tsv")
        uxfServer(omic, dir, function(session, output, workflow) {
            uxfColumns(session, omic, id)
            uxfChoose(session, path)
            expect_match(output$sample_count, "7 sample columns will be imported.", fixed = TRUE, info = omic)
            expect_match(uxfText(output$sample_columns_display), "Group_mean", fixed = TRUE, info = omic)
            session$setInputs(sample_tick = c(uxfSamples, "Group_mean"))
            session$setInputs(sample_tick = uxfSamples)
            expect_match(output$sample_count, "6 sample columns will be imported.", fixed = TRUE, info = omic)
            session$setInputs(process_import = 1)
            expect_identical(workflow$column_mapping$sample_columns, uxfSamples, info = omic)
        })
    }
})

test_that("G1-28: the list follows the name pattern and says when nothing matches it", {
    dir <- uxfDir()
    table <- uxfTable()
    table$m.z <- c(100.5, 101.5, 102.5, 103.5)
    path <- uxfWrite(table, dir, "pattern.tsv")
    uxfServer("metabolomics", dir, function(session, output, workflow) {
        uxfColumns(session, "metabolomics")
        uxfChoose(session, path)
        session$setInputs(vendor_format = "custom", metabolite_id_col_custom = "Alignment ID",
            annotation_col_custom = "Name", sample_cols_pattern = "^(KO|WT)_")
        expect_match(output$sample_count, "6 sample columns will be imported.", fixed = TRUE)
        expect_match(uxfText(output$sample_columns_display), "Not used as samples: Alignment ID, Name.", fixed = TRUE)
        session$setInputs(sample_cols_pattern = "nothing_like_this")
        expect_match(uxfText(output$sample_columns_display), "No column name matches this pattern.", fixed = TRUE)
    })
})

test_that("G1-10: counts without a gene-name column keep every sample, and the IDs are the names", {
    dir <- uxfDir()
    samples <- sprintf("RPMI_%02d_r%d", rep(1:4, each = 3L), rep(1:3, 4L))
    table <- data.frame(GeneID = paste0("ENSG", 1:5))
    for (i in seq_along(samples)) table[[samples[[i]]]] <- 1:5 + i
    path <- uxfWrite(table, dir, "counts.tsv")
    preview <- previewTrxCountsImport(path)
    expect_identical(preview$import_result$sample_columns, samples)
    expect_identical(preview$updates$annotation$selected, "")
    config <- omicGuiConfig("transcriptomics")
    payload <- importOmicsTables(list(assay1_name = "counts", assay1_data = preview$assay_data, assay1_file = path,
        vendor_format = "trx_counts", detected_format = "trx_counts", id_col = "GeneID", annotation_col = "",
        sanitize_names = FALSE, experiment_paths = list(source_dir = file.path(dir, "source"))), config)
    expect_identical(payload$sample_columns, samples)
    name <- payload$column_mapping$annotation_col
    expect_identical(payload$assays$counts[[name]], payload$assays$counts$GeneID)
    # A column of numbers after the ID is never proposed as the gene name; a column of text is.
    with_length <- data.frame(GeneID = table$GeneID, Length = 1000 + 1:5, Symbol = letters[1:5], table[samples],
        check.names = FALSE)
    preview <- previewTrxCountsImport(uxfWrite(with_length, dir, "length.tsv"))
    expect_identical(preview$updates$annotation$selected, "Symbol")
    expect_identical(preview$import_result$sample_columns, samples)
})

test_that("G1-11: a chosen second file is never left out", {
    dir <- uxfDir()
    second <- uxfWrite(uxfTable(), dir, "negative.tsv")
    for (omic in c("lipidomics", "metabolomics")) {
        expect_error(importOmicsTables(list(assay1_name = "LCMS_Pos", assay1_data = uxfTable(), assay2_file = second,
            assay2_name = "", vendor_format = "msdial", detected_format = "msdial", id_col = "Alignment ID",
            annotation_col = "Name", sample_columns = uxfSamples, sanitize_names = FALSE,
            experiment_paths = list(source_dir = file.path(dir, "source"))), omicGuiConfig(omic)),
            "You chose a second file but gave it no name.", fixed = TRUE, info = omic)
    }
    expect_length(list.files(file.path(dir, "source"), recursive = TRUE), 0L)
})

test_that("G1-11: a second file that cannot be read is named on the page and can be removed", {
    skip_if_not(workflowOwnerCapable())
    for (omic in c("lipidomics", "metabolomics")) {
        dir <- uxfDir()
        first <- uxfWrite(uxfTable(), dir, "positive.tsv")
        uxfServer(omic, dir, function(session, output, workflow) {
            uxfColumns(session, omic)
            uxfChoose(session, first)
            session$setInputs(assay2_name = "LCMS_Neg")
            uxfChoose(session, uxfBinary(dir, 2L), "assay2")
            expect_match(uxfText(output$read_error), paste("Assay 2 was not read: binary_2.txt. Choose another file,",
                "or remove it to import the first file only."), fixed = TRUE, info = omic)
            expect_match(uxfText(output$validation_summary), "Validation Failed", fixed = TRUE, info = omic)
            session$setInputs(process_import = 1)
            expect_null(workflow$processing_log$setup_import, info = omic)
            session$setInputs(remove_assay2 = 1, assay2_name = "", process_import = 2)
            expect_identical(workflow$processing_log$setup_import$n_assays, 1L, info = omic)
        })
    }
})

test_that("G2-17: the check is red when the import would stop, and names the samples", {
    skip_if_not(workflowOwnerCapable())
    for (omic in c("lipidomics", "metabolomics")) {
        dir <- uxfDir()
        first <- uxfWrite(uxfTable(), dir, "positive.tsv")
        second <- uxfWrite(uxfTable(paste0(uxfSamples, "_neg")), dir, "negative.tsv")
        uxfServer(omic, dir, function(session, output, workflow) {
            uxfColumns(session, omic)
            uxfChoose(session, first)
            session$setInputs(assay2_name = "LCMS_Neg")
            uxfChoose(session, second, "assay2")
            text <- uxfText(output$validation_summary)
            expect_match(text, "Validation Failed", fixed = TRUE, info = omic)
            expect_match(text, "These samples are in positive.tsv but not in negative.tsv: KO_1, KO_2", fixed = TRUE,
                info = omic)
            expect_no_match(text, "not blocked")
            expect_no_match(text, "No sample columns specified")
        })
    }
})

test_that("G3-13: the imported box names its file and says when a newer choice is not imported", {
    skip_if_not(workflowOwnerCapable())
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        dir <- uxfDir()
        id <- if (omic == "transcriptomics") "GeneID" else "Alignment ID"
        table <- uxfTable(id = id)
        table[uxfSamples] <- round(table[uxfSamples])
        old <- uxfWrite(table, dir, "old.tsv")
        new <- uxfWrite(table, dir, "new.tsv")
        uxfServer(omic, dir, function(session, output, workflow) {
            uxfColumns(session, omic, id)
            uxfChoose(session, old)
            session$setInputs(process_import = 1)
            expect_match(uxfText(output$import_status), "Imported: old.tsv", fixed = TRUE, info = omic)
            uxfChoose(session, new)
            expect_match(uxfText(output$import_status), paste("Imported so far: old.tsv (6 samples). The file",
                "choice now on this page is not imported yet. Press Process Imported Data."), fixed = TRUE, info = omic)
        })
    }
})
