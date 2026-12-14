# KIT-410: a proteomics quantity column that is empty in the rows vroom samples is typed logical, and the numbers in its
# other rows read as NA. The shared check reads such a column again as text, and the P-05 rule applies.
# vroom guesses a column's type from rows spread over the file: in a 1,100-row file it samples every 11th row from
# row 1 (run 49206045215: rows 1001 and 1002 kept, first loss at 1003, so row 1002 = 1 + 11 x 91 is sampled).
# Every late cell below sits off those rows, or the check loops over eleven placements of a pair of rows.

k410Rows <- 1100L
k410Values <- c(12345.5, 67890.25)
k410Readers <- c("diann", "spectronaut", "fragpipe", "maxquant", "pd_tmt")

k410Write <- function(table, ext, env) {
    path <- withr::local_tempfile(fileext = ext, .local_envir = env)
    utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    path
}

# A column of `k410Rows` cells, empty but for `cells` (a named list: row -> text).
k410Sparse <- function(cells = NULL) {
    out <- rep("", k410Rows)
    for (row in names(cells)) out[as.integer(row)] <- cells[[row]]
    out
}

k410Pair <- function(start) {
    stats::setNames(as.list(format(k410Values, nsmall = 2, trim = TRUE)), start + 0:1)
}

k410Full <- function() format(seq(1000, by = 7.25, length.out = k410Rows), nsmall = 2, trim = TRUE)

# The reader's fixture with `sparse` as the quantity column under test. `column` names that column as the reader
# gives it back; `extract(result)` gives a data frame (id, value) of it. `raw_sparse` (DIA-NN only) puts `sparse` in
# Precursor.Quantity and a full Precursor.Normalised.
k410Fixture <- function(reader, sparse, env = parent.frame(), raw_sparse = FALSE) {
    n <- k410Rows
    ids <- sprintf("P%05d", seq_len(n))
    switch(reader,
        diann = list(column = if (raw_sparse) "Precursor.Quantity" else "Precursor.Normalised",
            path = k410Write(data.frame(Protein.Group = ids, Stripped.Sequence = paste0("PEPTIDE", seq_len(n)),
                Run = rep(c("S1", "S2"), length.out = n),
                Precursor.Normalised = if (raw_sparse) k410Full() else sparse,
                Precursor.Quantity = if (raw_sparse) sparse else k410Full(),
                Q.Value = "0.001", PG.Q.Value = "0.001", check.names = FALSE), ".tsv", env),
            read = importDIANNData,
            extract = function(r) {
                data.frame(id = r$data$Protein.Group, value = r$data[[if (raw_sparse) "Precursor.Quantity" else "Precursor.Normalised"]])
            }),
        spectronaut = list(column = "PG.Quantity",
            path = k410Write(data.frame(PG.ProteinGroups = ids, R.FileName = rep(c("S1", "S2"), length.out = n),
                PG.Quantity = sparse, PG.Qvalue = "0.001", check.names = FALSE), ".tsv", env),
            read = function(path) importSpectronautData(path, quantity_type = "pg"),
            extract = function(r) data.frame(id = r$data$PG.ProteinGroups, value = r$data$PG.Quantity)),
        fragpipe = list(column = "S1 MaxLFQ Intensity",
            path = k410Write(data.frame(`Protein ID` = ids, `S1 MaxLFQ Intensity` = sparse,
                `S2 MaxLFQ Intensity` = k410Full(), check.names = FALSE), ".tsv", env),
            read = importFragPipeData,
            extract = function(r) {
                keep <- r$data$Run == "S1"
                data.frame(id = r$data$Protein.Ids[keep], value = r$data$Intensity[keep])
            }),
        maxquant = list(column = "LFQ intensity S1",
            path = k410Write(data.frame(`Majority protein IDs` = ids, `LFQ intensity S1` = sparse,
                `LFQ intensity S2` = k410Full(), `Potential contaminant` = "", Reverse = "", check.names = FALSE),
                ".txt", env),
            read = importMaxQuantData,
            extract = function(r) {
                keep <- r$data$Run == "S1"
                data.frame(id = r$data$Protein.Ids[keep], value = r$data$Intensity[keep])
            }),
        pd_tmt = list(column = "126_Sample_A",
            path = k410Write(data.frame(Accession = ids, `Abundance: F1: 126, Sample_A` = sparse,
                `Abundance: F1: 127N, Sample_B` = k410Full(), check.names = FALSE), ".tsv", env),
            read = importProteomeDiscovererTMTData,
            extract = function(r) {
                keep <- r$data$Run == "126_Sample_A"
                data.frame(id = r$data$Protein.Ids[keep], value = r$data$Abundance[keep])
            }))
}

# The value read for the rows `rows` of the sparse column.
k410At <- function(fixture, result, rows) {
    got <- fixture$extract(result)
    got$value[match(sprintf("P%05d", rows), got$id)]
}

# Read, capturing the missing-value notice (its counts) instead of printing it.
k410ReadNoticed <- function(fixture) {
    notice <- NULL
    result <- suppressWarnings(withCallingHandlers(fixture$read(fixture$path),
        prot_import_missing_tokens = function(m) {
            notice <<- m
            invokeRestart("muffleMessage")
        }))
    list(result = result, notice = notice)
}

for (reader in k410Readers) {
    local({
        reader <- reader
        test_that(paste0("KIT-410 check 1: ", reader, " reads the numbers of a sparse quantity column in every placement"), {
            for (k in 0:10) {
                start <- 1001L + k
                fixture <- k410Fixture(reader, k410Sparse(k410Pair(start)))
                result <- suppressWarnings(suppressMessages(fixture$read(fixture$path)))
                value <- k410At(fixture, result, start + 0:1)
                expect_equal(as.numeric(value), k410Values, info = sprintf("%s, start %d (type %s)", reader, start, typeof(value)))
            }
        })

        test_that(paste0("KIT-410 check 3: ", reader, " refuses a late non-numeric cell in a sparse quantity column"), {
            fixture <- k410Fixture(reader, k410Sparse(list("1003" = "abc", "1005" = "12345.5")))
            outcome <- tryCatch(suppressWarnings(suppressMessages(fixture$read(fixture$path))), error = identity)
            expect_s3_class(outcome, "prot_import_non_numeric_quantity")
            expect_match(conditionMessage(outcome), fixture$column, fixed = TRUE)
            expect_match(conditionMessage(outcome), "\"abc\"", fixed = TRUE)
        })

        test_that(paste0("KIT-410 check 4: ", reader, " counts late missing-value tokens in a sparse quantity column"), {
            fixture <- k410Fixture(reader, k410Sparse(list("1003" = "n.q.", "1004" = "Filtered", "1005" = "12345.5")))
            read <- k410ReadNoticed(fixture)
            expect_false(is.null(read$notice))
            expect_identical(sort(names(read$notice$counts)), c("Filtered", "n.q."))
            expect_equal(as.integer(read$notice$counts[c("n.q.", "Filtered")]), c(1L, 1L))
            expect_equal(as.numeric(k410At(fixture, read$result, 1005L)), 12345.5)
            expect_true(all(is.na(k410At(fixture, read$result, 1003:1004))))
        })
    })
}

test_that("KIT-410 check 2: Spectronaut returns PG.Quantity as double, not logical", {
    fixture <- k410Fixture("spectronaut", k410Sparse(k410Pair(1003L)))
    result <- suppressWarnings(suppressMessages(fixture$read(fixture$path)))
    expect_type(result$data$PG.Quantity, "double")
})

test_that("KIT-410 check 5: a genuinely empty quantity column imports as all-NA double with no notice", {
    fixture <- k410Fixture("spectronaut", k410Sparse())
    read <- k410ReadNoticed(fixture)
    expect_null(read$notice)
    expect_type(read$result$data$PG.Quantity, "double")
    expect_true(all(is.na(read$result$data$PG.Quantity)))
    expect_length(read$result$data$PG.Quantity, k410Rows)
})

test_that("KIT-410 check 6: a quantity column with numbers in the sampled rows is read as before", {
    fixture <- k410Fixture("spectronaut", k410Full())
    read <- k410ReadNoticed(fixture)
    expect_null(read$notice)
    expect_identical(read$result$data$PG.Quantity, as.numeric(k410Full()))
    expect_identical(read$result$data$Run, rep(c("S1", "S2"), length.out = k410Rows))
    expect_identical(names(read$result$data), c("PG.ProteinGroups", "Run", "PG.Quantity", "PG.Qvalue"))
})

test_that("KIT-410 check 6a: DIA-NN Precursor.Quantity, the raw column the rollup reads, keeps late numbers", {
    fixture <- k410Fixture("diann", k410Sparse(k410Pair(1003L)), raw_sparse = TRUE)
    result <- suppressWarnings(suppressMessages(fixture$read(fixture$path)))
    expect_equal(as.numeric(k410At(fixture, result, 1003:1004)), k410Values)
})

test_that("KIT-410 check 7: the entry point returns the numbers and keeps the refusal class", {
    fixture <- k410Fixture("spectronaut", k410Sparse(k410Pair(1003L)))
    result <- suppressWarnings(suppressMessages(importProteomicsData("spectronaut", fixture$path,
        options = list(quantity_type = "pg"))))
    expect_equal(as.numeric(k410At(fixture, result, 1003:1004)), k410Values)
    refused <- k410Fixture("spectronaut", k410Sparse(list("1003" = "abc")))
    expect_error(suppressWarnings(suppressMessages(importProteomicsData("spectronaut", refused$path,
        options = list(quantity_type = "pg")))), class = "prot_import_non_numeric_quantity")
})

test_that("KIT-410: a logical column is left as read when the check has no file", {
    fixture <- k410Fixture("spectronaut", k410Sparse(k410Pair(1003L)))
    data <- vroom::vroom(fixture$path, show_col_types = FALSE)
    expect_type(data$PG.Quantity, "logical")
    checked <- checkProtImportQuantityColumns(data, "PG.Quantity", path = NULL)
    expect_type(checked$PG.Quantity, "logical")
})

test_that("KIT-410: a failed or misaligned second read is an error, never a fallback", {
    fixture <- k410Fixture("spectronaut", k410Sparse(k410Pair(1003L)))
    data <- vroom::vroom(fixture$path, show_col_types = FALSE)
    expect_error(checkProtImportQuantityColumns(data, "PG.Quantity", path = paste0(fixture$path, ".absent")),
        class = "import_column_reread_failed")
    expect_error(readImportColumnsAsText(fixture$path, 3L, "\t", rows = k410Rows - 1L),
        class = "import_column_reread_failed")
    expect_identical(readImportColumnsAsText(fixture$path, 3L, "\t", rows = k410Rows)[[1L]][1003:1004],
        c("12345.50", "67890.25"))
})
