# D2 reproduction: a sparse quantity column whose vroom-sampled cells are all empty. vroom guesses a column's type from
# about 100 rows spread over the file; an all-empty sample is typed logical, and checkProtImportQuantityColumns skips
# logical columns. Here the first 1,000 rows of one quantity column are empty and two adjacent late rows hold numbers.
# The sample stride is not known exactly, so eleven placements of the pair (rows 1001+k, 1002+k, k = 0..10) are
# tried per reader; at least some miss the sample. Pass = the numbers come through, or the import is refused with an
# error. Failure = the numbers are NA with no error (silent loss).

d2Rows <- 1100L
d2Values <- c(12345.5, 67890.25)

d2Write <- function(table, ext, env) {
    path <- withr::local_tempfile(fileext = ext, .local_envir = env)
    utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    path
}

d2Sparse <- function(start) {
    out <- rep("", d2Rows)
    out[start + 0:1] <- format(d2Values, nsmall = 2, trim = TRUE)
    out
}

d2Full <- function() format(seq(1000, by = 7.25, length.out = d2Rows), nsmall = 2, trim = TRUE)

# Returns list(path, read, ids, extract) for the reader; extract(result) gives a data frame (id, value).
d2Fixture <- function(reader, start, env = parent.frame()) {
    n <- d2Rows
    ids <- sprintf("P%05d", seq_len(n))
    sparse <- d2Sparse(start)
    switch(reader,
        diann = list(path = d2Write(data.frame(Protein.Group = ids, Stripped.Sequence = paste0("PEPTIDE", seq_len(n)),
                Run = rep(c("S1", "S2"), length.out = n), Precursor.Normalised = sparse, Precursor.Quantity = d2Full(),
                Q.Value = "0.001", PG.Q.Value = "0.001", check.names = FALSE), ".tsv", env),
            read = importDIANNData,
            extract = function(r) data.frame(id = r$data$Protein.Group, value = r$data$Precursor.Normalised)),
        spectronaut = list(path = d2Write(data.frame(PG.ProteinGroups = ids, R.FileName = rep(c("S1", "S2"), length.out = n),
                PG.Quantity = sparse, PG.Qvalue = "0.001", check.names = FALSE), ".tsv", env),
            read = importSpectronautData,
            extract = function(r) data.frame(id = r$data$PG.ProteinGroups, value = r$data$PG.Quantity)),
        fragpipe = list(path = d2Write(data.frame(`Protein ID` = ids, `S1 MaxLFQ Intensity` = sparse,
                `S2 MaxLFQ Intensity` = d2Full(), check.names = FALSE), ".tsv", env),
            read = importFragPipeData,
            extract = function(r) {
                keep <- r$data$Run == "S1"
                data.frame(id = r$data$Protein.Ids[keep], value = r$data$Intensity[keep])
            }),
        maxquant = list(path = d2Write(data.frame(`Majority protein IDs` = ids, `LFQ intensity S1` = sparse,
                `LFQ intensity S2` = d2Full(), `Potential contaminant` = "", Reverse = "", check.names = FALSE), ".txt", env),
            read = importMaxQuantData,
            extract = function(r) {
                keep <- r$data$Run == "S1"
                data.frame(id = r$data$Protein.Ids[keep], value = r$data$Intensity[keep])
            }),
        pd_tmt = list(path = d2Write(data.frame(Accession = ids, `Abundance: F1: 126, Sample_A` = sparse,
                `Abundance: F1: 127N, Sample_B` = d2Full(), check.names = FALSE), ".tsv", env),
            read = importProteomeDiscovererTMTData,
            extract = function(r) {
                keep <- r$data$Run == "126_Sample_A"
                data.frame(id = r$data$Protein.Ids[keep], value = r$data$Abundance[keep])
            }))
}

d2Readers <- c("diann", "spectronaut", "fragpipe", "maxquant", "pd_tmt")

for (reader in d2Readers) {
    test_that(paste0("D2: ", reader, " does not silently lose numbers in a sparse quantity column"), {
        lost <- character()
        refused <- character()
        for (k in 0:10) {
            start <- 1001L + k
            fixture <- d2Fixture(reader, start)
            outcome <- tryCatch(suppressWarnings(suppressMessages(fixture$read(fixture$path))), error = function(e) e)
            if (inherits(outcome, "error")) {
                refused <- c(refused, sprintf("start %d: %s", start, substr(conditionMessage(outcome), 1L, 200L)))
                next
            }
            got <- fixture$extract(outcome)
            at <- match(sprintf("P%05d", start + 0:1), got$id)
            value <- got$value[at]
            if (!isTRUE(all.equal(as.numeric(value), d2Values))) {
                lost <- c(lost, sprintf("start %d: got %s (type %s)", start,
                    paste(value, collapse = "/"), typeof(got$value)))
            }
        }
        message(sprintf("D2 STATUS %s: placements lost=%d refused=%d ok=%d", reader, length(lost), length(refused),
            11L - length(lost) - length(refused)))
        if (length(refused)) message("D2 REFUSED ", reader, " first: ", refused[[1L]])
        expect_length(lost, 0L)
        if (length(lost)) fail(paste0("D2 DEFECT ", reader, " silent loss in ", length(lost), "/11 placements; e.g. ", lost[[1L]]))
    })
}
