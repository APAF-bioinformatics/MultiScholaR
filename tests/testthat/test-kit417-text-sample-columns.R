# KIT-417 (VAL-943, VAL-944): in the metabolomics and lipidomics vendor readers, a column that is not annotation by the
# format's header rule, was read as text and holds both numbers and other text is reported (column, first value that is
# not a number, counts) and is not made a sample; late text cells in a sample column that vroom read as numbers are
# reported as read as missing. Small fixtures are read exactly by vroom (every row guessed); the 1,100-row fixtures
# have their late cells off the rows vroom samples (1 + 11k, KIT-410 F410-07).

k417Write <- function(table, env, ext = ".csv") {
    path <- withr::local_tempfile(fileext = ext, .local_envir = env)
    utils::write.table(table, path, sep = if (identical(ext, ".csv")) "," else "\t", quote = FALSE, row.names = FALSE, na = "")
    path
}

k417Msdial <- function(omic = "metabolomics", s3 = c("10", "<LOD", "12")) {
    id <- if (identical(omic, "metabolomics")) "Metabolite name" else "Lipid name"
    table <- data.frame(`Peak ID` = 1:3, name = c("a", "b", "c"), Height = c(5, 6, 7), S1 = c(1, 2, 3), S2 = c(4, 5, 6),
        S3 = s3, check.names = FALSE, stringsAsFactors = FALSE)
    names(table)[2] <- id
    table
}

k417Reader <- function(omic, key = "msdial") omicsImportReader(omicGuiConfig(omic)$import$readers, key)

k417Read <- function(omic, path, key = "msdial") suppressWarnings(suppressMessages(k417Reader(omic, key)(path)))

# ---- 1-2. the four readers report the column and keep sample_columns as it was ---------------------------------------------

test_that("KIT-417 check 1: metabolomics MS-DIAL reports a sample column of numbers and text", {
    path <- k417Write(k417Msdial("metabolomics"), environment())
    result <- k417Read("metabolomics", path)
    expect_equal(result$sample_columns, c("S1", "S2"))
    expect_equal(result$text_sample_columns$column, "S3")
    expect_equal(result$text_sample_columns$first_value, "<LOD")
    expect_equal(result$text_sample_columns$n_numbers, 2L)
    expect_equal(result$text_sample_columns$n_text, 1L)
})

test_that("KIT-417 check 2: lipidomics MS-DIAL and LipidSearch report it too", {
    path <- k417Write(k417Msdial("lipidomics"), environment())
    result <- k417Read("lipidomics", path)
    expect_equal(result$sample_columns, c("S1", "S2"))
    expect_equal(result$text_sample_columns$column, "S3")
    expect_equal(result$text_sample_columns$first_value, "<LOD")
    expect_equal(result$text_sample_columns$n_numbers, 2L)
    expect_equal(result$text_sample_columns$n_text, 1L)

    search <- data.frame(LipidClass = c("PC", "TG"), LipidName = c("PC 34:1", "TG 52:2"), LipidIon = c("[M+H]+", "[M+NH4]+"),
        BaseRt = c(1.2, 2.8), CalcMz = c(760.6, 880.8), Grade = c("A", "B"), Sample_A = c("125", "ND"), Sample_B = c(130, 60),
        stringsAsFactors = FALSE)
    result <- k417Read("lipidomics", k417Write(search, environment()), "lipidsearch")
    expect_equal(result$sample_columns, "Sample_B")
    expect_equal(result$text_sample_columns$column, "Sample_A")
    expect_equal(result$text_sample_columns$first_value, "ND")
    expect_equal(result$text_sample_columns$n_numbers, 1L)
    expect_equal(result$text_sample_columns$n_text, 1L)
})

test_that("KIT-417 check 2: the MetaboLights MAF reader reports a run of numbers and text", {
    table <- data.frame(metabolite = c("a", "b", "c"), metabolite_identification = c("A", "B", "unknown"),
        database_identifier = c("x", "y", "z"), chemical_formula = c("NA", "NA", "NA"), smiles = c("NA", "NA", "NA"),
        inchi = c("NA", "NA", "NA"), is_internal_standard = c(FALSE, TRUE, FALSE), `50913` = c(1, 2, 3),
        `50914` = c("3", "ND", "5"), check.names = FALSE, stringsAsFactors = FALSE)
    result <- k417Read("metabolomics", k417Write(table, environment(), ".tsv"), "metabolights_maf")
    expect_equal(result$sample_columns, "50913")
    expect_equal(result$text_sample_columns$column, "50914")
    expect_equal(result$text_sample_columns$first_value, "ND")
    expect_equal(result$text_sample_columns$n_numbers, 2L)
    expect_equal(result$text_sample_columns$n_text, 1L)
})

# ---- 3. guards (pass on base) ------------------------------------------------------------------------------------------

test_that("KIT-417 check 3: annotation columns and clean files report nothing", {
    # a text-only unlisted column; a listed annotation column with numbers and text
    table <- k417Msdial("metabolomics", s3 = c("7", "8", "9"))
    table$Links <- c("http://a", "http://b", "http://c")
    table$Comment <- c("5", "first", "7")
    result <- k417Read("metabolomics", k417Write(table, environment()))
    expect_null(result$text_sample_columns)
    expect_null(result$text_cells_read_as_missing)
    expect_equal(result$sample_columns, c("S1", "S2", "S3"))
    expect_true(all(c("Links", "Comment") %in% result$annotation_columns))
    result <- k417Read("lipidomics", k417Write(table, environment()))
    expect_null(result$text_sample_columns)

    # a default-reader layout (XCMS-like) with numeric samples
    xcms <- data.frame(featureid = c("F1", "F2"), mz = c(100.1, 200.2), rt = c(1.5, 2.5), isotopes = c("[M]+", "[M+1]+"),
        adduct = c("[M+H]+", "[M+Na]+"), S1 = c(1, 2), S2 = c(3, 4), stringsAsFactors = FALSE)
    result <- k417Read("metabolomics", k417Write(xcms, environment()))
    expect_null(result$text_sample_columns)
    expect_null(result$text_cells_read_as_missing)
    # the default reader takes mz and rt as samples (its patterns do not list them); as on base, unchanged by KIT-417
    expect_equal(result$sample_columns, c("mz", "rt", "S1", "S2"))
})

test_that("KIT-417 check 3: a standard MAF's listed annotation column with numbers and text is neither returned nor logged", {
    table <- data.frame(metabolite_identification = c("A", "B", "C"), database_identifier = c("x", "y", "z"),
        reliability = c("1", "2a", "1"), chemical_shift = c("1.2", "1.2|3.4", "5"), S1 = c(1, 2, 3), S2 = c(4, 5, 6),
        stringsAsFactors = FALSE)
    path <- k417Write(table, environment(), ".tsv")
    result <- k417Read("metabolomics", path, "metabolights_maf")
    expect_null(result$text_sample_columns)
    logged <- character()
    testthat::local_mocked_bindings(log_warn = function(...) logged <<- c(logged, paste(...)), .package = "logger")
    suppressWarnings(suppressMessages(previewOmicsImport(path, omicGuiConfig("metabolomics")$import)))
    expect_equal(logged, character())
    result <- k417Read("metabolomics", path)
    expect_null(result$text_sample_columns)
})

test_that("KIT-417 check 3: a clean file's result has the same elements as before", {
    result <- k417Read("metabolomics", k417Write(k417Msdial("metabolomics", s3 = c("7", "8", "9")), environment()))
    expect_equal(names(result), c("data", "headers", "detected_columns", "sample_columns", "annotation_columns", "format",
        "is_pattern"))
    result <- k417Read("lipidomics", k417Write(k417Msdial("lipidomics", s3 = c("7", "8", "9")), environment()))
    expect_equal(names(result), c("data", "headers", "detected_columns", "sample_columns", "annotation_columns", "format",
        "is_pattern"))
})

# ---- 4. the custom route and the second assay still refuse ------------------------------------------------------------

k417Request <- function(omic, assay, file, samples, vendor_format, assay2_file = NULL) {
    id <- if (identical(omic, "metabolomics")) "Metabolite name" else "Lipid name"
    list(assay1_name = "LCMS_Pos", assay1_data = assay, assay1_file = file, assay2_file = assay2_file,
        assay2_name = if (is.null(assay2_file)) "" else "LCMS_Neg", vendor_format = vendor_format, detected_format = "msdial",
        id_col = "Peak ID", annotation_col = id, sample_columns = samples, sanitize_names = FALSE, is_pattern = NULL,
        experiment_paths = module_ci_metab_import_paths())
}

test_that("KIT-417 check 4: a custom pattern that selects the column is refused with each omic's own message", {
    skip_if_not(workflowOwnerCapable())
    for (omic in c("metabolomics", "lipidomics")) {
        path <- k417Write(k417Msdial(omic), environment())
        result <- k417Read(omic, path)
        samples <- resolveOmicsImportSampleColumns(result$data, "custom", "^S", result)
        expect_equal(samples, c("S1", "S2", "S3"))
        refused <- tryCatch(suppressWarnings(suppressMessages(importOmicsTables(
            k417Request(omic, result$data, path, samples, "custom"), omicGuiConfig(omic)))), error = identity)
        expect_s3_class(refused, "error")
        expect_match(conditionMessage(refused), if (identical(omic, "metabolomics")) {
            "Assay 'LCMS_Pos' has non-numeric sample column(s): S3"
        } else {
            "Assay 'LCMS_Pos' has non-numeric sample columns: S3"
        }, fixed = TRUE)
    }
})

test_that("KIT-417 check 4: a column that is text in the second file and a sample in the first is refused, named", {
    skip_if_not(workflowOwnerCapable())
    clean <- k417Write(k417Msdial("metabolomics", s3 = c("7", "8", "9")), environment())
    text <- k417Write(k417Msdial("metabolomics"), environment())
    first <- k417Read("metabolomics", clean)
    refused <- tryCatch(suppressWarnings(suppressMessages(importOmicsTables(k417Request("metabolomics", first$data, clean,
        first$sample_columns, "msdial", text), omicGuiConfig("metabolomics")))), error = identity)
    expect_s3_class(refused, "error")
    expect_match(conditionMessage(refused), "Assay 'LCMS_Neg' has non-numeric sample column(s): S3", fixed = TRUE)
})

# ---- 5. the card, through the server ---------------------------------------------------------------------------------------

k417CardModule <- function(id, config) {
    shiny::moduleServer(id, function(input, output, session) {
        omicImportFeatureTableServer(input, output, session, workflow_data = list(tab_status = list()),
            experiment_paths = list(), volumes = character(), config = config, complete = function(...) invisible(NULL))
    })
}

k417Upload <- function(path) {
    data.frame(name = basename(path), size = file.size(path), type = "", datapath = path, stringsAsFactors = FALSE)
}

# The card's HTML for a first file (and a second one), with the inputs as the metabolomics panel sets them.
k417Card <- function(path, inputs = list(), path2 = NULL, omic = "metabolomics") {
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
    seen <- new.env(parent = emptyenv())
    suppressWarnings(suppressMessages(shiny::testServer(k417CardModule, args = list(id = "card", config = omicGuiConfig(omic)), {
        base <- list(vendor_format = "msdial", assay1_name = "LCMS_Pos", assay2_name = if (is.null(path2)) "" else "LCMS_Neg",
            metabolite_id_col = "Peak ID", metabolite_id_col_custom = "Peak ID", annotation_col = "Metabolite name",
            annotation_col_custom = "Metabolite name", sample_cols_pattern = "", exclude_norm = FALSE)
        do.call(session$setInputs, utils::modifyList(base, inputs))
        session$setInputs(assay1_file_std = k417Upload(path))
        if (!is.null(path2)) session$setInputs(assay2_file_std = k417Upload(path2))
        seen$html <- paste(as.character(output$validation_summary$html), collapse = "")
    })))
    seen$html
}

test_that("KIT-417 check 5: the green card shows the column as a warning", {
    html <- k417Card(k417Write(k417Msdial("metabolomics"), environment()))
    expect_match(html, "alert-success")
    expect_match(html, "was not imported as a sample", fixed = TRUE)
    expect_match(html, "Column 'S3'", fixed = TRUE)
    expect_match(html, "LOD", fixed = TRUE)
})

test_that("KIT-417 check 5: the red card shows the column among its errors", {
    table <- k417Msdial("metabolomics")[, c("Peak ID", "Metabolite name", "S3")]
    html <- k417Card(k417Write(table, environment()))
    expect_match(html, "alert-danger")
    expect_match(html, "Column 'S3'", fixed = TRUE)
    expect_match(html, "was not imported as a sample", fixed = TRUE)
})

test_that("KIT-417 check 5: a custom pattern that selects the column leaves the existing refusal to speak", {
    html <- k417Card(k417Write(k417Msdial("metabolomics"), environment()),
        list(vendor_format = "custom", sample_cols_pattern = "^S"))
    expect_no_match(html, "was not imported as a sample", fixed = TRUE)
})

test_that("KIT-417 check 5: the card shows 10 columns, then one line 'and N more'", {
    table <- k417Msdial("metabolomics", s3 = c("7", "8", "9"))
    for (i in 1:12) table[[sprintf("T%02d", i)]] <- c("1", "<LOD", "3")
    html <- k417Card(k417Write(table, environment()))
    expect_equal(lengths(regmatches(html, gregexpr("was not imported as a sample", html, fixed = TRUE))), 10L)
    expect_match(html, "and 2 more column(s) were not imported as samples", fixed = TRUE)
})

# ---- 6-7. late text cells read as missing (O2) ----------------------------------------------------------------------------

k417Rows <- 1100L

k417Late <- function() {
    table <- data.frame(`Peak ID` = seq_len(k417Rows), name = paste0("n", seq_len(k417Rows)), Height = 1,
        S1 = as.character(1000L + seq_len(k417Rows)), S2 = as.character(2000L + seq_len(k417Rows)),
        S3 = as.character(3000L + seq_len(k417Rows)), check.names = FALSE, stringsAsFactors = FALSE)
    names(table)[2] <- "Metabolite name"
    table$S2[c(1003L, 1004L)] <- c("<LOD", "ND")
    table$S3[700L] <- "n.d."
    table
}

test_that("KIT-417 check 6: late text cells are read as missing and reported per column with counts", {
    for (omic in c("metabolomics", "lipidomics")) {
        table <- k417Late()
        if (identical(omic, "lipidomics")) names(table)[2] <- "Lipid name"
        result <- k417Read(omic, k417Write(table, environment()))
        expect_equal(result$sample_columns, c("S1", "S2", "S3"))
        expect_null(result$text_sample_columns)
        expect_equal(result$text_cells_read_as_missing$column, c("S2", "S3"))
        expect_equal(result$text_cells_read_as_missing$first_value, c("<LOD", "n.d."))
        expect_equal(result$text_cells_read_as_missing$count, c(2L, 1L))
        expect_equal(result$data$S2[c(1L, 2L, 1002L, 1003L, 1004L, 1005L)], c(2001, 2002, 3002, NA, NA, 3005))
        expect_equal(result$data$S3[c(699L, 700L, 701L)], c(3699, NA, 3701))
        expect_equal(sum(is.na(result$data$S2)), 2L)
    }
})

test_that("KIT-417 check 6: the MAF reader keeps the read-as-missing report for its own samples", {
    table <- data.frame(metabolite = seq_len(k417Rows), metabolite_identification = paste0("n", seq_len(k417Rows)),
        database_identifier = "x", chemical_formula = "NA", smiles = "NA", inchi = "NA", is_internal_standard = FALSE,
        S1 = as.character(1000L + seq_len(k417Rows)), S2 = as.character(2000L + seq_len(k417Rows)), stringsAsFactors = FALSE)
    table$S2[1003L] <- "<LOD"
    result <- k417Read("metabolomics", k417Write(table, environment(), ".tsv"), "metabolights_maf")
    expect_equal(result$sample_columns, c("S1", "S2"))
    expect_equal(result$text_cells_read_as_missing$column, "S2")
    expect_equal(result$text_cells_read_as_missing$count, 1L)
})

test_that("KIT-417 check 6 guard: a ragged row is not reported as a text cell", {
    table <- k417Late()
    table$S2[c(1003L, 1004L)] <- c("2003", "2004")
    table$S3[700L] <- "3700"
    path <- k417Write(table, environment())
    lines <- readLines(path)
    lines[1052L] <- sub(",[^,]*$", "", lines[1052L])
    writeLines(lines, path)
    result <- k417Read("metabolomics", path)
    expect_null(result$text_cells_read_as_missing)
    expect_null(result$text_sample_columns)
})

# Check 7 and its guard depend on KIT-410's text re-read (in the base of this branch).
k417Sparse <- function(second) {
    table <- k417Late()
    table$S2 <- rep("", k417Rows)
    table$S2[c(1003L, 1004L)] <- c("12345.5", second)
    table
}

test_that("KIT-417 check 7: a sparse column with a late number and a late text cell is reported", {
    result <- k417Read("metabolomics", k417Write(k417Sparse("<LOD"), environment()))
    expect_equal(result$text_sample_columns$column, "S2")
    expect_equal(result$text_sample_columns$first_value, "<LOD")
    expect_equal(result$text_sample_columns$n_numbers, 1L)
    expect_equal(result$text_sample_columns$n_text, 1L)
    expect_false("S2" %in% result$sample_columns)
})

test_that("KIT-417 check 7 guard: a recovered sparse column of numbers only is not reported as read as missing", {
    result <- k417Read("metabolomics", k417Write(k417Sparse("67890.25"), environment()))
    expect_true("S2" %in% result$sample_columns)
    expect_equal(result$data$S2[c(1003L, 1004L)], c(12345.5, 67890.25))
    expect_false("S2" %in% result$text_cells_read_as_missing$column)
    expect_null(result$text_sample_columns)
})

test_that("KIT-417 check 5 (O2): the card shows the sample read as missing, for the first and the second file", {
    first <- k417Write(k417Late(), environment())
    second <- k417Write(k417Late(), environment())
    html <- k417Card(first, path2 = second)
    expect_match(html, "Sample 'S2': 2 cells are not a number and were read as missing", fixed = TRUE)
    expect_match(html, "Sample 'S3': 1 cell is not a number and was read as missing", fixed = TRUE)
    expect_match(html, paste0(basename(second), ": Sample 'S2'"), fixed = TRUE)
})

# ---- 8-9. the frozen digests and the processing log ----------------------------------------------------------------------

test_that("KIT-417 check 9: the processing log carries the entries only when the request does", {
    skip_if_not(workflowOwnerCapable())
    path <- k417Write(k417Msdial("metabolomics"), environment())
    result <- k417Read("metabolomics", path)
    request <- k417Request("metabolomics", result$data, path, result$sample_columns, "msdial")
    clean <- suppressWarnings(suppressMessages(importOmicsTables(request, omicGuiConfig("metabolomics"))))
    expect_null(clean$processing_log$text_sample_columns)
    expect_null(clean$processing_log$text_cells_read_as_missing)
    request$text_sample_columns <- result$text_sample_columns
    request$text_cells_read_as_missing <- data.frame(column = "S1", first_value = "ND", count = 1L, stringsAsFactors = FALSE)
    request$experiment_paths <- module_ci_metab_import_paths()
    reported <- suppressWarnings(suppressMessages(importOmicsTables(request, omicGuiConfig("metabolomics"))))
    expect_equal(reported$processing_log$text_sample_columns$column, "S3")
    expect_equal(reported$processing_log$text_cells_read_as_missing$column, "S1")
})
