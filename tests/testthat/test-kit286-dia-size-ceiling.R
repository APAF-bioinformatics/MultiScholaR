# KIT-286: the DIA size limits (option A of VAL-432). Tests T1 to T7 of the ticket (section 6.1).
# The ceilings are read from the package when it has them and fall back to the provisional values (40,000 protein
# groups, 240,000 peptide sequences), so that on the base commit each test fails by its value, not by a missing name.
# Failing on the base: T1, T3, T4, T5, T6, T7. T2 pins the radix; on the base it passes (its peptides times 10,000 stay
# below 2^31) and it is kept so that a later change of the radix is caught.

library(testthat)

k286Ceilings <- function() {
    list(proteins = get0("DIA_PROTEIN_CEILING", ifnotfound = 40000),
        peptides = get0("DIA_PEPTIDE_CEILING", ifnotfound = 240000))
}

k286Number <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

k286Prototype <- function(extra = character()) {
    columns <- c("Run", "Protein.Ids", "Stripped.Sequence", extra)
    stats::setNames(rep(list(character()), length(columns)), columns) |>
        as.data.frame(stringsAsFactors = FALSE)
}

k286Rows <- function(run, protein, peptide, group = NULL) {
    n <- max(length(run), length(protein), length(peptide), length(group))
    rows <- data.frame(Run = rep_len(run, n), Protein.Ids = rep_len(protein, n),
        Stripped.Sequence = rep_len(peptide, n), stringsAsFactors = FALSE)
    if (!is.null(group)) rows$Protein.Group <- group
    rows
}

# Push in pages of at most 10,000 rows, the stream contract of the accumulator.
k286Push <- function(accumulator, data) {
    for (first in seq(1L, nrow(data), by = 10000L))
        accumulator$push(data[first:min(nrow(data), first + 9999L), , drop = FALSE])
    invisible(accumulator)
}

# One build per refusal, computed on demand, so T4 and T6 read the same condition without depending on each other.
k286Memo <- local({
    cache <- list()
    function(name, build) {
        if (is.null(cache[[name]])) cache[[name]] <<- build()
        cache[[name]]
    }
})

k286Plain <- function(x) {
    x <- as.data.frame(x)
    rownames(x) <- NULL
    x
}

k286ExpectRefusal <- function(condition, kind, text) {
    expect_s3_class(condition, paste0("dia_limit_", kind))
    expect_s3_class(condition, "saved_entity_limit")
    expect_identical(conditionMessage(condition), text)
}

# T1 data: uneven peptide counts per protein, peptides shared between proteins, a few repeated rows.
k286UnevenData <- function(n_proteins, runs, pool) {
    count <- seq_len(n_proteins) %% 5L + 1L
    protein <- rep(seq_len(n_proteins), times = count)
    offset <- sequence(count) - 1L
    base <- data.frame(Protein.Ids = sprintf("PROT%05d", protein),
        Stripped.Sequence = sprintf("PEPTIDE%05d", (protein * 7L + offset * 13L) %% pool),
        stringsAsFactors = FALSE)
    parts <- lapply(seq_len(runs), function(run) {
        keep <- (protein + offset + run) %% 3L != 0L
        data.frame(Run = rep(sprintf("RUN%02d", run), sum(keep)), base[keep, , drop = FALSE],
            stringsAsFactors = FALSE)
    })
    data <- do.call(rbind, parts)
    data <- rbind(data, data[seq_len(500L), ])
    data <- data[order((seq_len(nrow(data)) * 7919) %% 10007), ]
    rownames(data) <- NULL
    data
}

# T2 data: 7 proteins, many distinct peptides, every third peptide in a second protein and a third run.
k286ManyPeptides <- function(n_peptides) {
    peptide <- seq_len(n_peptides)
    first <- k286Rows(ifelse(peptide %% 2L == 0L, "RUN1", "RUN2"), sprintf("PROT%d", peptide %% 7L + 1L),
        sprintf("PEPTIDE%06d", peptide))
    shared <- peptide[peptide %% 3L == 0L]
    second <- k286Rows("RUN3", sprintf("PROT%d", (shared + 3L) %% 7L + 1L), sprintf("PEPTIDE%06d", shared))
    rbind(first, second)
}

# The accumulator's finished counts against a plain dplyr group-by of the same frame.
k286ExpectGroupBy <- function(data) {
    counted <- k286Push(newDIAFilteringAccumulator(k286Prototype(), "Protein.Ids"), data)$finish()
    summary <- counted$summary
    pairs <- dplyr::distinct(data, Protein.Ids, Stripped.Sequence)
    expect_equal(k286Plain(summary$peptides_per_protein),
        k286Plain(dplyr::arrange(dplyr::count(pairs, Protein.Ids, name = "n_peptides"), Protein.Ids)))
    expect_equal(k286Plain(summary$proteins_per_run),
        k286Plain(dplyr::arrange(dplyr::count(dplyr::distinct(data, Run, Protein.Ids), Run, name = "n_proteins"), Run)))
    expect_equal(k286Plain(summary$peptides_per_run),
        k286Plain(dplyr::arrange(dplyr::count(dplyr::distinct(data, Run, Stripped.Sequence), Run,
            name = "n_peptides"), Run)))
    expect_equal(summary$total_peptides, nrow(pairs))
    expect_equal(summary$proteins, dplyr::n_distinct(data$Protein.Ids))
    expect_equal(counted$rows, nrow(data))
    invisible(counted)
}

test_that("T1: counts above 10,000 Protein.Ids entries equal a dplyr group-by (uneven, shared peptides)", {
    data <- k286UnevenData(n_proteins = 12500L, runs = 4L, pool = 3000L)
    expect_gt(dplyr::n_distinct(data$Protein.Ids), 10000L)
    expect_lt(dplyr::n_distinct(data$Stripped.Sequence), dplyr::n_distinct(data$Protein.Ids))
    pairs <- dplyr::count(dplyr::distinct(data, Protein.Ids, Stripped.Sequence), Protein.Ids)
    expect_gt(length(unique(pairs$n)), 3L)
    k286ExpectGroupBy(data)
})

test_that("T2: the pair key stays exact when distinct peptides times the radix exceed 2^31", {
    ceilings <- k286Ceilings()
    data <- k286ManyPeptides(60000L)
    expect_gt((60000 - 1) * ceilings$proteins, 2^31)
    counted <- k286ExpectGroupBy(data)
    expect_false(anyNA(counted$summary$peptides_per_protein$n_peptides))
})

k286RefuseWorkspace <- function() {
    # 1,030 runs: every page of 10,000 rows holds all of them and 10,000 new peptides. With the peptide ceiling at 240,000 the
    # peptide dictionary's capacity stops at 262,144, so the memory guard needs this many runs: from page 14 (140,000
    # distinct peptides) (1,032 x (1,024 + 262,144)) is above 268,435,456 bytes; page 13 (130,000, capacity 131,072) is not.
    row <- seq_len(150000L)
    data <- k286Rows(sprintf("RUN%04d", (row - 1L) %% 1030L + 1L), sprintf("PROT%04d", row %% 1000L + 1L),
        sprintf("PEPTIDE%06d", row))
    accumulator <- newDIAFilteringAccumulator(k286Prototype(), "Protein.Ids")
    tryCatch({
        k286Push(accumulator, data)
        NULL
    }, error = identity)
}

test_that("T3: 1,030 runs and 140,000 peptides are refused by the memory guard with a plain sentence", {
    expect_lte(140000, k286Ceilings()$peptides)
    condition <- k286Memo("workspace", k286RefuseWorkspace)
    expect_false(is.null(condition))
    # The guard fires on the page that takes the peptide dictionary past 131,072 values (capacity 262,144).
    k286ExpectRefusal(condition, "workspace", paste("This data set has 1,030 runs and 140,000 different peptide",
        "sequences, which together need more memory for the peptide counts than this step allows.",
        "Nothing from this step was saved."))
})

k286RefuseEntries <- function() {
    n <- k286Ceilings()$proteins
    accumulator <- newDIAFilteringAccumulator(k286Prototype(), "Protein.Ids")
    k286Push(accumulator, k286Rows("RUN1", sprintf("PROT%06d", seq_len(n)), "PEPTIDE"))
    tryCatch(accumulator$push(k286Rows("RUN1", sprintf("PROT%06d", n + 1), "PEPTIDE")), error = identity)
}

k286RefuseGroups <- function() {
    n <- k286Ceilings()$proteins
    accumulator <- newDIAFilteringAccumulator(k286Prototype("Protein.Group"), "Protein.Group")
    k286Push(accumulator, k286Rows("RUN1", "ACC", "PEPTIDE", group = sprintf("PG%06d", seq_len(n))))
    tryCatch(accumulator$push(k286Rows("RUN1", "ACC", "PEPTIDE", group = sprintf("PG%06d", n + 1))),
        error = identity)
}

k286RefusePeptides <- function() {
    n <- k286Ceilings()$peptides
    accumulator <- newDIAFilteringAccumulator(k286Prototype(), "Protein.Ids")
    k286Push(accumulator, k286Rows("RUN1", "PROT1", sprintf("PEPTIDE%07d", seq_len(n))))
    tryCatch(accumulator$push(k286Rows("RUN1", "PROT1", sprintf("PEPTIDE%07d", n + 1))), error = identity)
}

k286RefuseRuns <- function() {
    accumulator <- newDIAFilteringAccumulator(k286Prototype(), "Protein.Ids")
    k286Push(accumulator, k286Rows(sprintf("RUN%05d", 1:10000), "PROT1", "PEPTIDE"))
    tryCatch(accumulator$push(k286Rows("RUN10001", "PROT1", "PEPTIDE")), error = identity)
}

test_that("T4: the boundaries pass at the limit and refuse one beyond it", {
    # Each builder pushes exactly the limit (an error there fails the test) and then one more.
    expect_s3_class(k286Memo("entries", k286RefuseEntries), "saved_entity_limit")
    expect_s3_class(k286Memo("groups", k286RefuseGroups), "saved_entity_limit")
    expect_s3_class(k286Memo("peptides", k286RefusePeptides), "saved_entity_limit")
    expect_s3_class(k286Memo("runs", k286RefuseRuns), "saved_entity_limit")
    # More than the old limit of 10,000 entries is not refused.
    accumulator <- newDIAFilteringAccumulator(k286Prototype(), "Protein.Ids")
    expect_no_error(k286Push(accumulator, k286Rows("RUN1", sprintf("PROT%06d", 1:10001), "PEPTIDE")))
})

test_that("T5: the native lookup writer and the annotation reader take more than 10,000 protein groups", {
    skip_on_os("windows")
    skip_if_not_installed("fastduckdb")
    con <- fastduckdb::open_query_fast()
    class(con) <- "workflow_fast_query"
    on.exit(fastduckdb::close_query_fast(con), add = TRUE)
    groups <- 12500L
    workflowQueryExecute(con, paste0(
        "CREATE TEMP TABLE qc_input AS ",
        "SELECT 'PG' || lpad(CAST(g AS VARCHAR), 6, '0') AS \"Protein.Group\", ",
        "'ACC' || lpad(CAST(g AS VARCHAR), 6, '0') AS \"Protein.Ids\" FROM range(1, ", groups + 1L, ") t(g) ",
        "UNION ALL SELECT 'PG' || lpad(CAST(g AS VARCHAR), 6, '0'), ",
        "'ACC' || lpad(CAST(g AS VARCHAR), 6, '0') || 'B' FROM range(1, ", groups + 1L, ") t(g) WHERE g % 3 = 0"))
    lookup <- readDIARelationalAnnotations(list(connection = con), list(roles = list(protein = "Protein.Group")))
    g <- seq_len(groups)
    expected <- data.frame(Protein.Group = sprintf("PG%06d", g),
        Protein.Ids = ifelse(g %% 3L == 0L, sprintf("ACC%06d;ACC%06dB", g, g), sprintf("ACC%06d", g)),
        stringsAsFactors = FALSE)
    expect_identical(k286Plain(lookup), expected)
    expect_true(workflowQueryWriteLookup(con, "qc_annotations", lookup, temporary = TRUE))
    # query_data_fast collects at most 10,000 rows: read the stored lookup back in ordered pages of 10,000.
    totals <- workflowQueryCollect(con,
        'SELECT count(*) AS n, count(DISTINCT "Protein.Group") AS d FROM qc_annotations')
    expect_identical(as.numeric(totals$n), as.numeric(groups))
    expect_identical(as.numeric(totals$d), as.numeric(groups))
    stored <- do.call(rbind, lapply(seq(0L, groups - 1L, by = 10000L), function(offset) workflowQueryCollect(con,
        paste0('SELECT "Protein.Group", "Protein.Ids" FROM qc_annotations ORDER BY "Protein.Group" LIMIT 10000 OFFSET ',
            offset))))
    expect_identical(nrow(stored), groups)
    expect_identical(k286Plain(stored), expected)
})

test_that("T5: the annotation reader and the lookup writer refuse above the ceiling and per group", {
    n <- k286Ceilings()$proteins
    fake <- structure(list(), class = "workflow_fast_query")
    feed <- function(keys, entries) {
        function(con, query, consume) {
            for (first in seq(1L, length(keys), by = 10000L)) {
                at <- first:min(length(keys), first + 9999L)
                consume(data.frame(Protein.Group = keys[at], Protein.Ids = entries[at], stringsAsFactors = FALSE))
            }
        }
    }
    read <- function() readDIARelationalAnnotations(list(connection = fake), list(roles = list(protein = "Protein.Group")))
    keys <- sprintf("PG%06d", seq_len(n + 1))
    testthat::local_mocked_bindings(streamDIARelationalQuery = feed(keys[seq_len(n)], sprintf("ACC%06d", seq_len(n))),
        .package = "MultiScholaR")
    at_limit <- read()
    expect_identical(nrow(at_limit), as.integer(n))
    testthat::local_mocked_bindings(streamDIARelationalQuery = feed(keys, sprintf("ACC%06d", seq_len(n + 1))),
        .package = "MultiScholaR")
    expect_error(read(), class = "dia_limit_groups")
    testthat::local_mocked_bindings(streamDIARelationalQuery = feed(rep("PG000001", 10001L),
        sprintf("ACC%06d", 1:10001)), .package = "MultiScholaR")
    expect_error(read(), class = "dia_limit_group_entries")
    table <- data.frame(Protein.Group = keys, Protein.Ids = keys, stringsAsFactors = FALSE)
    expect_error(workflowQueryWriteLookup(fake, "qc_annotations", table), class = "dia_limit_groups")
})

test_that("T6: each refusal has its class and its plain sentence with the limit's number", {
    ceilings <- k286Ceilings()
    n <- k286Number(ceilings$proteins)
    m <- k286Number(ceilings$peptides)
    nothing <- "Nothing from this step was saved."
    k286ExpectRefusal(k286Memo("entries", k286RefuseEntries), "entries", paste0("The DIA-NN report has more than ",
        n, " different entries in its Protein.Ids column; this version of MultiScholaR handles DIA data with at most ",
        n, ". ", nothing))
    k286ExpectRefusal(k286Memo("groups", k286RefuseGroups), "groups", paste0("This data set has more than ", n,
        " protein groups; this version of MultiScholaR handles DIA data with at most ", n, " protein groups. ", nothing))
    k286ExpectRefusal(k286Memo("runs", k286RefuseRuns), "runs", paste("This data set has more than 10,000 runs;",
        "this version handles at most 10,000.", nothing))
    k286ExpectRefusal(k286Memo("peptides", k286RefusePeptides), "peptides", paste0("This data set has more than ", m,
        " different peptide sequences; this version handles at most ", m, ". ", nothing))
    fake <- structure(list(), class = "workflow_fast_query")
    huge <- data.frame(Protein.Group = "PG1", Protein.Ids = strrep("a", 33600000L), stringsAsFactors = FALSE)
    condition <- tryCatch(workflowQueryWriteLookup(fake, "qc_annotations", huge), error = identity)
    k286ExpectRefusal(condition, "annotation_bytes", paste("The protein annotation of this data set is too large",
        "for this step (more than 64 MiB).", nothing))
    testthat::local_mocked_bindings(streamDIARelationalQuery = function(con, query, consume) {
        consume(data.frame(Protein.Group = rep("PG1", 10000L), Protein.Ids = "a", stringsAsFactors = FALSE))
        consume(data.frame(Protein.Group = "PG1", Protein.Ids = "b", stringsAsFactors = FALSE))
    }, .package = "MultiScholaR")
    condition <- tryCatch(readDIARelationalAnnotations(list(connection = fake),
        list(roles = list(protein = "Protein.Group"))), error = identity)
    k286ExpectRefusal(condition, "group_entries", paste("One protein group lists more than 10,000 different protein",
        "entries; this version handles at most 10,000 per group.", nothing))
})

test_that("T7: the annotation step's detail is built from the ceiling and the 64 MiB branch has its own", {
    ceilings <- k286Ceilings()
    fake <- structure(list(), class = "workflow_fast_query")
    testthat::local_mocked_bindings(
        recordUniprotOutcome = function(...) invisible(NULL),
        uniprotRecordRows = function() 0L,
        getUniprotAnnotationsFull = function(data_tbl, ...) force(data_tbl),
        .package = "MultiScholaR")
    detail_of <- function(reader) {
        testthat::local_mocked_bindings(readDIAAnnotationIdentifiers = reader, .package = "MultiScholaR")
        condition <- tryCatch(retrieveProtDesignUniprotAnnotations(NULL, NULL, "Protein.Group", 9606,
            resultsDir = withr::local_tempdir()), error = identity)
        expect_s3_class(condition, "prot_annotation_uniprot_recorded")
        condition$detail
    }
    expect_identical(detail_of(function(...) abortDIASizeLimit("groups")),
        paste0("the data have more than ", k286Number(ceilings$proteins),
            " distinct protein groups, the most the annotation step reads"))
    expect_identical(detail_of(function(...) abortDIASizeLimit("annotation_bytes")),
        "the protein identifiers of the data are too large for the annotation step to read (more than 64 MiB)")
    # K286-29: any other saved_entity_limit (here a codec read limit) is not called "more than N protein groups".
    other <- detail_of(function(...) cli::cli_abort("table scratch inventory exceeds limits", class = "saved_entity_limit"))
    expect_false(grepl("protein groups", other, fixed = TRUE))
    expect_match(other, "exceeds limits", fixed = TRUE)
    # The reader itself: more than the ceiling is refused by count, an oversize table by bytes.
    testthat::local_mocked_bindings(
        newWorkflowTableReadScope = function(...) list(metadata = list(columns = "Protein.Group",
            column_metadata = list(Protein.Group = NULL), name_columns = list())),
        releaseWorkflowTableReadScope = function(...) invisible(NULL),
        readSavedWorkflowTablePrototype = function(scope) list(Protein.Group = character()),
        .package = "MultiScholaR")
    manager <- list(.context = list(store = NULL))
    n <- ceilings$proteins
    testthat::local_mocked_bindings(streamSavedWorkflowTable = function(scope, column, consume) {
        for (first in seq(1L, n + 1, by = 10000L)) {
            at <- seq(first, min(n + 1, first + 9999))
            consume(data.frame(Protein.Group = sprintf("PG%06d", at), stringsAsFactors = FALSE), 0L, NULL)
        }
    }, .package = "MultiScholaR")
    expect_error(readDIAAnnotationIdentifiers(manager, NULL, "Protein.Group"), class = "dia_limit_groups")
    testthat::local_mocked_bindings(streamSavedWorkflowTable = function(scope, column, consume)
        consume(data.frame(Protein.Group = strrep("a", 70000000L), stringsAsFactors = FALSE), 0L, NULL),
        .package = "MultiScholaR")
    expect_error(readDIAAnnotationIdentifiers(manager, NULL, "Protein.Group"), class = "dia_limit_annotation_bytes")
})

test_that("T8: the peptide ceiling is the owner's 240,000 (VAL-456): 240,000 distinct peptides are accepted, 240,001 refused", {
    expect_identical(get0("DIA_PEPTIDE_CEILING", ifnotfound = NA), 240000)
    # T4's builder pushes exactly the ceiling (an error there fails the test) and then one more.
    condition <- k286Memo("peptides", k286RefusePeptides)
    k286ExpectRefusal(condition, "peptides", paste("This data set has more than 240,000 different peptide sequences;",
        "this version handles at most 240,000. Nothing from this step was saved."))
})
