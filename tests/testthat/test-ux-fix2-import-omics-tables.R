# Count tables as programs write them, text encodings, and proteomics cells that are not UTF-8. Made-up data only.

uxtSamples <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")

uxtWrite <- function(x, dir, name) {
    path <- file.path(dir, name)
    utils::write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
    path
}

uxtBytes <- function(lines, dir, name, encoding = NULL) {
    path <- file.path(dir, name)
    writeBin(unlist(lapply(lines, function(line) {
        c(charToRaw(if (is.null(encoding)) line else iconv(line, "UTF-8", encoding)), as.raw(10L))
    })), path)
    path
}

uxtCounts <- function(samples = uxtSamples) {
    x <- as.data.frame(stats::setNames(lapply(seq_along(samples), function(i) 100L * i + seq_len(5L)), samples),
        check.names = FALSE)
    x
}

uxtTables <- function() {
    ids <- paste0("ENSG", 1:5)
    feature <- data.frame(Geneid = ids, Chr = "chr1", Start = 1:5 * 100L, End = 1:5 * 100L + 50L, Strand = "+",
        Length = 1001:1005)
    name <- paste0("name", 1:5)
    biotype <- rep("protein_coding", 5L)
    list(
        featurecounts = list(table = cbind(feature, uxtCounts()), id = "Geneid", name = ""),
        gene_name_last = list(table = cbind(feature, uxtCounts(), gene_name = name), id = "Geneid", name = "gene_name"),
        gene_name_and_biotype = list(table = cbind(feature[1L], gene_biotype = biotype, gene_name = name, feature[-1L],
            uxtCounts()), id = "Geneid", name = "gene_name"),
        biotype_only = list(table = cbind(feature, gene_biotype = biotype, uxtCounts()), id = "Geneid", name = ""),
        length_only = list(table = cbind(data.frame(gene_id = ids, Length = 1001:1005), uxtCounts(uxtSamples[1:4])),
            id = "gene_id", name = "", samples = uxtSamples[1:4]),
        numeric_gene_name = list(table = cbind(data.frame(GeneID = ids, gene_name = 1:5 * 11L), uxtCounts()),
            id = "GeneID", name = "gene_name"),
        plain = list(table = cbind(data.frame(GeneID = ids, GeneName = name), uxtCounts()), id = "GeneID",
            name = "GeneName"),
        ids_only = list(table = cbind(data.frame(GeneID = ids), uxtCounts()), id = "GeneID", name = ""),
        row_numbers = list(table = cbind(data.frame(X = 1:5, gene_id = ids, Symbol = name), uxtCounts()), id = "X",
            name = "Symbol", samples = uxtSamples),
        two_names = list(table = cbind(data.frame(GeneID = ids, gene_symbol = name, external_gene_name = name),
            uxtCounts()), id = "GeneID", name = "gene_symbol"),
        upper_symbol = list(table = cbind(data.frame(Geneid = ids, Chr = "chr2"), uxtCounts(), SYMBOL = name),
            id = "Geneid", name = "SYMBOL"),
        other_text = list(table = cbind(data.frame(Geneid = ids, Chr = "chr2", Gene = name), uxtCounts()),
            id = "Geneid", name = "Gene"))
}

test_that("a count table's gene-name proposal and samples, on the shapes programs write", {
    dir <- withr::local_tempdir()
    for (shape in names(uxtTables())) {
        case <- uxtTables()[[shape]]
        preview <- previewTrxCountsImport(uxtWrite(case$table, dir, paste0(shape, ".tsv")))
        expect_identical(preview$updates$annotation$selected, case$name, info = shape)
        expect_true("" %in% preview$updates$annotation$choices, info = shape)
        if (!is.null(case$samples) && shape != "row_numbers") {
            expect_identical(preview$import_result$sample_columns, case$samples, info = shape)
        }
    }
})

test_that("the count of samples on the card is the number of samples imported", {
    skip_if_not(workflowOwnerCapable())
    withr::local_options(multischolar.test_mode = TRUE)
    check <- function(shape, case, annotation = NULL, untick = character()) {
        dir <- withr::local_tempdir()
        dir.create(file.path(dir, "source"))
        path <- uxtWrite(case$table, dir, paste0(shape, ".tsv"))
        preview <- previewTrxCountsImport(path)
        info <- paste(shape, annotation, paste(untick, collapse = ","))
        workflow <- shiny::reactiveValues(tab_status = list(setup_import = "pending", design_matrix = "disabled"),
            processing_log = list(), data_tbl = NULL)
        shiny::testServer(mod_omic_import_server, args = list(id = "import", workflow_data = workflow,
            experiment_paths = list(source_dir = file.path(dir, "source")),
            config = omicGuiConfig("transcriptomics")), {
            session$flushReact() # the app has flushed before a file can be chosen; the upload watcher skips that one
            session$setInputs(assay1_file_std = data.frame(name = basename(path), size = file.size(path),
                type = "text/plain", datapath = path))
            chosen <- annotation %||% preview$updates$annotation$selected
            session$setInputs(vendor_format = "trx_counts", assay1_name = "RNAseq", sanitize_names = FALSE,
                is_pattern = "", lipid_id_col = preview$updates$id$selected,
                annotation_col = if (nzchar(chosen)) chosen else "(none)", sample_cols_pattern = "")
            if (length(untick)) {
                offered <- setdiff(preview$import_result$sample_columns, untick)
                session$setInputs(sample_tick = offered)
            }
            card <- paste(as.character(output$format_detection_status$html), collapse = " ")
            expect_match(card, "alert-success", fixed = TRUE, info = info)
            shown <- as.integer(sub(".*, ([0-9]+) samples\\..*", "\\1", card))
            session$setInputs(process_import = 1)
            mapping <- jsonlite::read_json(file.path(dir, "source", "column_mapping.json"), simplifyVector = TRUE)
            expect_identical(shown, length(mapping$sample_columns), info = info)
            expected <- setdiff(case$samples %||% uxtSamples, untick)
            expect_setequal(mapping$sample_columns, expected)
        })
    }
    tables <- uxtTables()
    for (shape in names(tables)) check(shape, tables[[shape]])
    # "(None)" chosen although a name column is there: the name column is not a sample.
    check("gene_name_last", tables$gene_name_last, annotation = "")
    check("plain", tables$plain, annotation = "")
    check("featurecounts", tables$featurecounts, untick = "WT_3")
})

test_that("a file that is not UTF-8 is read as Windows-1252, as Latin-1 where it cannot be, and refused when mixed", {
    dir <- withr::local_tempdir()
    samples <- c("KO_\u00b5_1", "KO\u20132", "it\u2019s_3", "\u0160_\u20ac")
    lines <- c(paste(c("Alignment ID", "Name", samples), collapse = "\t"),
        paste(c("F1", "a", 1:4), collapse = "\t"), paste(c("F2", "b", 5:8), collapse = "\t"))
    windows <- uxtBytes(lines, dir, "windows.tsv", "WINDOWS-1252")
    expect_identical(omicsImportTextLayout(windows)$encoding, "windows-1252")
    preview <- previewOmicsImport(windows, omicGuiConfig("metabolomics")$import)
    expect_identical(preview$import_result$sample_columns, samples)
    expect_identical(omicsImportTextLayout(uxtBytes(lines, dir, "utf8.tsv"))$encoding, "UTF-8")
    latin <- uxtBytes("a\tb\nx\ty", dir, "latin.tsv")
    writeBin(c(charToRaw("Name\tS"), as.raw(0x81), charToRaw("\tT"), as.raw(0xb5), charToRaw("\nx\t1\t2\n")), latin)
    expect_identical(omicsImportTextLayout(latin)$encoding, "latin1")
    mixed <- file.path(dir, "mixed.tsv")
    writeBin(c(charToRaw("Name\tKO_\u00b5_1\n"), as.raw(c(0x61, 0xb5, 0x09, 0x31, 0x0a))), mixed)
    expect_error(omicsImportTextLayout(mixed), "mixes two text encodings", fixed = TRUE)
})

test_that("proteomics cells that are not UTF-8 are refused in a plain sentence, also in the second file of a zip", {
    dir <- withr::local_tempdir()
    good <- uxtBytes(c("Protein ID\tname", "P1\t\u00b5"), dir, "good.tsv")
    bad <- uxtBytes(c("Protein ID\tname", rep("P1\ta", 3L), "P2\t\u00b5"), dir, "bad.tsv", "latin1")
    expect_true(protImportCheckUtf8(good))
    expect_error(protImportCheckUtf8(bad), "Some text in bad.tsv is not UTF-8", fixed = TRUE)
    for (format in c("diann", "spectronaut", "fragpipe", "maxquant", "pd_tmt")) {
        expect_error(importProteomicsData(format, bad, logError = function(...) NULL),
            "Some text in bad.tsv is not UTF-8", fixed = TRUE, info = format)
    }
    skip_if(Sys.which("zip") == "")
    archive <- file.path(dir, "two.zip")
    withr::with_dir(dir, utils::zip(archive, c("good.tsv", "bad.tsv"), flags = "-q"))
    expect_error(importProteomeDiscovererTMTData(archive), "Some text in bad.tsv is not UTF-8", fixed = TRUE)
})

test_that("a mixed-encoding file keeps its reason on the page's preview, for the three omics", {
    dir <- withr::local_tempdir()
    mixed <- file.path(dir, "mixed.tsv")
    writeBin(c(charToRaw("Alignment ID\tName\tKO_\u00b5_1\tKO_2\n"), charToRaw("F1\t"), as.raw(0xb5),
        charToRaw("\t1\t2\n")), mixed)
    for (omic in c("metabolomics", "lipidomics", "transcriptomics")) {
        expect_error(omicImportFeatureTablePreview(mixed, omicGuiConfig(omic)), "mixes two text encodings",
            class = "omics_import_unreadable", fixed = TRUE, info = omic)
    }
})

test_that("mixed files are seen through three-byte UTF-8 letters, and Windows-1252 text is not taken for them", {
    dir <- withr::local_tempdir()
    stray <- as.raw(c(0x78, 0xe9, 0x0a))
    for (letter in c("\u2122", "\u20ac", "\u2082", "\u2265")) {
        path <- file.path(dir, "mixed.tsv")
        writeBin(c(charToRaw(enc2utf8(paste0("Name\t", letter, "\n"))), stray), path)
        expect_error(omicsImportTextLayout(path), "mixes two text encodings", fixed = TRUE, info = letter)
    }
    ordinary <- uxtBytes(c("Name\tCaf\u00e9\u2019s\tna\u00efve \u2013 r\u00e9sum\u00e9\u2026\tSIGN\u00c9\u201d",
        "x\t10\u00d710\u2076 \u00c5\u00b2 \u00b1 \u00b5M\t\u0160koda \u20ac5\u00b0\t\u00e0 \u00e9\u00ae \u00fc\u00df\u2122",
        "y\t\u00ab\u00a0caf\u00e9\u00a0\u00bb\t\u201ccaf\u00e9\u2026\u201d\tcaf\u00e9\u00ae\u2122"),
        dir, "windows.tsv")
    writeBin(iconv(list(readBin(ordinary, "raw", file.size(ordinary))), "UTF-8", "WINDOWS-1252", sub = "?",
        toRaw = TRUE)[[1L]], ordinary)
    expect_identical(omicsImportTextLayout(ordinary)$encoding, "windows-1252")
})

test_that("a numeric column under a gene-name spelling is warned about, and a text column can be unticked", {
    skip_if_not(workflowOwnerCapable())
    withr::local_options(multischolar.test_mode = TRUE)
    run <- function(table, code) {
        dir <- withr::local_tempdir()
        dir.create(file.path(dir, "source"))
        path <- uxtWrite(table, dir, "counts.tsv")
        preview <- previewTrxCountsImport(path)
        workflow <- shiny::reactiveValues(tab_status = list(setup_import = "pending", design_matrix = "disabled"),
            processing_log = list(), data_tbl = NULL)
        shiny::testServer(mod_omic_import_server, args = list(id = "import", workflow_data = workflow,
            experiment_paths = list(source_dir = file.path(dir, "source")),
            config = omicGuiConfig("transcriptomics")), {
            session$flushReact() # as above
            session$setInputs(assay1_file_std = data.frame(name = "counts.tsv", size = file.size(path),
                type = "text/plain", datapath = path))
            chosen <- preview$updates$annotation$selected
            session$setInputs(vendor_format = "trx_counts", assay1_name = "RNAseq", sanitize_names = FALSE,
                is_pattern = "", lipid_id_col = "GeneID",
                annotation_col = if (nzchar(chosen)) chosen else "(none)", sample_cols_pattern = "")
            code(session, output, file.path(dir, "source", "column_mapping.json"))
        })
    }
    ids <- paste0("ENSG", 1:5)
    # A sample called "symbol" in a table without a gene-name column is proposed as the names, with a warning.
    run(cbind(data.frame(GeneID = ids, symbol = 1:5 * 10L), uxtCounts()), function(session, output, mapping) {
        warned <- paste(as.character(output$validation_summary$html), collapse = " ")
        expect_match(warned, "symbol holds numbers and looks like a sample", fixed = TRUE)
        expect_match(warned, "tick it under", fixed = TRUE)
        # What the warning says to do makes it a sample.
        session$setInputs(annotation_col = "(none)")
        session$setInputs(extra_tick = "symbol")
        session$setInputs(process_import = 1)
        expect_setequal(jsonlite::read_json(mapping, simplifyVector = TRUE)$sample_columns, c("symbol", uxtSamples))
    })
    described <- cbind(data.frame(GeneID = ids, GeneName = paste0("n", 1:5), Description = "text"), uxtCounts())
    run(described, function(session, output, mapping) {
        card <- function() paste(as.character(output$format_detection_status$html), collapse = " ")
        expect_match(card(), "hold text, so they cannot be read as counts: Description. Untick", fixed = TRUE)
        session$setInputs(sample_tick = uxtSamples)
        expect_match(card(), "5 genes, 6 samples", fixed = TRUE)
        session$setInputs(process_import = 1)
        saved <- jsonlite::read_json(mapping, simplifyVector = TRUE)
        expect_setequal(saved$sample_columns, uxtSamples)
    })
})

uxtImportServer <- function(omic, table, code) {
    withr::local_options(multischolar.test_mode = TRUE)
    dir <- withr::local_tempdir()
    dir.create(file.path(dir, "source"))
    path <- uxtWrite(table, dir, "table.tsv")
    shown <- new.env(parent = emptyenv())
    shown$text <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) {
        shown$text <- c(shown$text, paste(as.character(ui), collapse = " "))
        invisible("id")
    }, .package = "shiny")
    workflow <- shiny::reactiveValues(tab_status = list(setup_import = "pending", design_matrix = "disabled"),
        processing_log = list(), data_tbl = NULL)
    shiny::testServer(mod_omic_import_server, args = list(id = "import", workflow_data = workflow,
        experiment_paths = list(source_dir = file.path(dir, "source")), config = omicGuiConfig(omic)), {
        session$flushReact() # as above
        session$setInputs(assay1_file_std = data.frame(name = "table.tsv", size = file.size(path),
            type = "text/plain", datapath = path))
        code(session, output, shown)
    })
}

test_that("Process says what is missing instead of doing nothing", {
    skip_if_not(workflowOwnerCapable())
    table <- cbind(data.frame(`Alignment ID` = paste0("F", 1:5), Name = letters[1:5], check.names = FALSE), uxtCounts())
    uxtImportServer("metabolomics", table, function(session, output, shown) {
        session$setInputs(vendor_format = "custom", metabolite_id_col_custom = "", annotation_col_custom = "",
            assay1_name = "LCMS_Pos", sanitize_names = FALSE, is_pattern = "", sample_cols_pattern = "",
            exclude_norm = TRUE, negative_handling = "missing")
        session$setInputs(process_import = 1)
        expect_true("Type or choose the ID column first." %in% shown$text)
    })
})

test_that("an entirely empty gene-name column is not said to hold numbers", {
    skip_if_not(workflowOwnerCapable())
    table <- cbind(data.frame(GeneID = paste0("ENSG", 1:5), GeneName = NA), uxtCounts())
    uxtImportServer("transcriptomics", table, function(session, output, shown) {
        session$setInputs(vendor_format = "trx_counts", assay1_name = "RNAseq", sanitize_names = FALSE, is_pattern = "",
            lipid_id_col = "GeneID", annotation_col = "GeneName", sample_cols_pattern = "")
        summary <- paste(as.character(output$validation_summary$html), collapse = " ")
        expect_match(summary, "Samples", fixed = TRUE)
        expect_no_match(summary, "holds numbers and looks like a sample", fixed = TRUE)
    })
})
