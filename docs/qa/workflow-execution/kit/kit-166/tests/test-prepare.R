# KIT-166 ticket tests of prepare.R (ticket section 10: T166-1 to T166-5 and T166-10, and the
# preparation's own checks). Synthetic fixtures only: no deposited file is read. Run by
# `val-tests.R --ticket <dir>` from the ticket folder; fails when prepare.R does not exist.

loadPrep <- function() {
    path <- normalizePath(file.path("..", "prepare.R"), mustWork = TRUE)
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    env
}

# |x - y| < tol (an absolute tolerance, unlike the relative one of expect_equal)
near <- function(x, y, tol) {
    expect_lt(abs(x - y), tol)
}

# ---------------------------------------------------------------------------------------------
# Synthetic world: 264 members (the laboratories of F3), eleven names with every mapping case
# ---------------------------------------------------------------------------------------------

SYN_NAMES <- c(
    "Glycine", "Gly2", "Alanine", "Serine", "Betaine", "Taurocholic acid", "Sulfadimethoxine",
    "Ornithine", "Unk1", "Comp1", "Odd1", "Orphan"
)
SYN_METINFO <- data.frame(
    metabolites = c(
        "Glycine", "Gly2", "Alanine", "Serine", "Taurocholic acid", "Ornithine", "Ornithine",
        "Unk1", "Comp1", "Odd1", "Unlisted", NA
    ),
    HMDBID = c(
        "HMDB0000123", "HMDB0000123", "HMDB0000161", "HMDB0000187", "HMDB0000036", "HMDB0000214",
        "HMDB0003374", "Unknown0001", "HMDB0000247/HMDB0000765", "HMDB000999", "HMDB0000001",
        "HMDB0000002"
    ),
    stringsAsFactors = FALSE
)

# The labs of F3: prefix, number, runs per material.
SYN_LABS <- data.frame(
    prefix = c("T", "T", "T", "T", "U", "U", "U"), n = c(1L, 4L, 5L, 6L, 1L, 2L, 3L),
    per_material = c(3L, 45L, 3L, 3L, 3L, 3L, 6L), stringsAsFactors = FALSE
)

synStems <- function() {
    do.call(rbind, lapply(seq_len(nrow(SYN_LABS)), \(i) {
        grid <- expand.grid(
            material = c("D5", "D6", "F7", "M8"), nn = seq_len(SYN_LABS$per_material[[i]]),
            stringsAsFactors = FALSE
        )
        grid$stem <- sprintf(
            "%s-L%d-%s-%02d", SYN_LABS$prefix[[i]], SYN_LABS$n[[i]], grid$material, grid$nn
        )
        grid
    }))
}

# The names a member reports: every name, but Sulfadimethoxine is absent from two T-L4 runs and
# Orphan is reported in odd-numbered runs only.
memberNamesFor <- function(stem, nn) {
    out <- SYN_NAMES
    if (stem %in% c("T-L4-D5-01", "T-L4-D5-02")) {
        out <- setdiff(out, "Sulfadimethoxine")
    }
    if (nn %% 2L == 0L) {
        out <- setdiff(out, "Orphan")
    }
    out
}

# A deposited value as text (positive, deterministic).
valueText <- function(stem, name) {
    sprintf("%.3f", 1 + (utf8ToInt(substr(stem, 6, 6)) + nchar(name) + utf8ToInt(substring(stem, 9, 9))) / 7)
}

writeMember <- function(dir, stem, nn, extra = character()) {
    names_m <- memberNamesFor(stem, nn)
    lines <- c(
        sprintf("\"metabolites\",\"%s\"", stem),
        sprintf("\"%s\",%s", names_m, vapply(names_m, \(n) valueText(stem, n), character(1L))),
        extra
    )
    writeLines(lines, file.path(dir, paste0(stem, ".csv")))
}

# Additional file 2: Tables S3 to S5 and S1, a title in row 1, the header in row 2.
SYN_IDS <- c("HMDB0000123", "HMDB0000161", "HMDB0000187", "HMDB0000043", sprintf("HMDB9%06d", 5:92))
SYN_REF_NAMES <- c("Glycine", "Alanine", "Serine", "Betaine", sprintf("Filler %d", 5:92))
SYN_CONTROLS <- c("Taurocholic acid", "Sulfadimethoxine", sprintf("Control %02d", 3:11))

synFoldChange <- function(i) {
    ifelse(i %% 3L == 0L, -(1.5 + i / 50), 1.3 + i / 50)
}

writeAf2 <- function(path, s3 = 1:47, s4 = c(1:30, 48:61), s5 = c(1:20, 62:92)) {
    wb <- openxlsx::createWorkbook()
    addSheet <- \(sheet, df) {
        openxlsx::addWorksheet(wb, sheet)
        openxlsx::writeData(wb, sheet, paste(sheet, "title"), startRow = 1, colNames = FALSE)
        openxlsx::writeData(wb, sheet, df, startRow = 2)
    }
    table <- \(idx) {
        data.frame(
            `HMDB ID` = SYN_IDS[idx], `Metabolite name` = SYN_REF_NAMES[idx],
            `Fold change` = synFoldChange(idx), `KEGG ID` = "C00000", Class = "x",
            check.names = FALSE, stringsAsFactors = FALSE
        )
    }
    addSheet("Table S1", data.frame(
        `No.` = seq_along(SYN_CONTROLS), `External controls` = SYN_CONTROLS,
        `Amount (pmol)` = 10, Comment = "", check.names = FALSE, stringsAsFactors = FALSE
    ))
    addSheet("Table S2", data.frame(Lab = "T-L4", Strategy = "targeted", stringsAsFactors = FALSE))
    addSheet("Table S3", table(s3))
    addSheet("Table S4", table(s4))
    addSheet("Table S5", table(s5))
    openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
}

# A data directory in the layout of the harness: <data_dir>/omix002260/<file>; the archive is a
# folder of CSV files (prepare.R accepts a folder).
makeDataDir <- function(prep, af2 = NULL, extra = list()) {
    data_dir <- withr::local_tempdir(.local_envir = parent.frame())
    root <- file.path(data_dir, prep$INPUT_DATASET)
    dir.create(root)
    archive <- file.path(root, prep$INPUT_FILES[["omix_zip"]])
    dir.create(archive)
    stems <- synStems()
    for (i in seq_len(nrow(stems))) {
        stem <- stems$stem[[i]]
        writeMember(archive, stem, stems$nn[[i]], extra = extra[[stem]] %||% character())
    }
    if (is.null(af2)) {
        writeAf2(file.path(root, prep$INPUT_FILES[["zhang_af2"]]))
    } else {
        af2(file.path(root, prep$INPUT_FILES[["zhang_af2"]]))
    }
    MetInfo <- SYN_METINFO
    save(MetInfo, file = file.path(root, prep$INPUT_FILES[["metqc_metinfo"]]))
    idx <- 1:45
    MetReference <- data.frame(
        HMDBID = c(SYN_IDS[idx], "HMDB8888888"),
        dataset = "D5toD6",
        Mean = c(log2(abs(synFoldChange(idx))) * sign(synFoldChange(idx)) + 0.01, 0.5),
        stringsAsFactors = FALSE
    )
    save(MetReference, file = file.path(root, prep$INPUT_FILES[["metqc_metreference"]]))
    data_dir
}

`%||%` <- function(x, y) if (is.null(x)) y else x

loadRunTable <- function(prep, data_dir) {
    archive <- file.path(data_dir, prep$INPUT_DATASET, prep$INPUT_FILES[["omix_zip"]])
    prep$k166RunTable(prep$k166ReadMembers(archive)$runs)
}

# ---------------------------------------------------------------------------------------------
# T166-1 members
# ---------------------------------------------------------------------------------------------

test_that("T166-1 a member: a duplicated name is kept, an empty or NA name is dropped and counted", {
    prep <- loadPrep()
    tab <- data.frame(
        metabolites = c("A", "B", "A", "NA", "", "C"),
        `T-L4-D5-01` = c("1.5", "2", "3", "4", "5", "6"),
        check.names = FALSE, stringsAsFactors = FALSE
    )
    got <- prep$k166ParseMember(tab, "T-L4-D5-01")
    expect_equal(got$table$metabolite, c("A", "B", "A", "C"))
    expect_equal(got$table$occurrence, c(1L, 1L, 2L, 1L))
    expect_equal(got$table$value, c("1.5", "2", "3", "6"))
    expect_equal(got$dropped, 2L)
})

test_that("T166-1 a header that is not metabolites,<stem>, a zero or a negative value is refused", {
    prep <- loadPrep()
    good <- data.frame(metabolites = "A", `T-L4-D5-01` = "1", check.names = FALSE)
    expect_error(prep$k166ParseMember(good, "T-L4-D5-02"), class = "k166_member_invalid")
    names(good) <- c("name", "T-L4-D5-01")
    expect_error(prep$k166ParseMember(good, "T-L4-D5-01"), class = "k166_member_invalid")
    for (bad in c("0", "-1", "", "x", "Inf")) {
        tab <- data.frame(metabolites = c("A", "B"), `T-L4-D5-01` = c("1", bad), check.names = FALSE)
        expect_error(prep$k166ParseMember(tab, "T-L4-D5-01"), class = "k166_member_invalid")
    }
})

test_that("T166-1 the archive: 264 members read, one row dropped per odd member, counts refused", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep, extra = list(
        `T-L4-D5-03` = "\"NA\",2.5", `T-L4-D6-05` = "\"\",1.5"
    ))
    archive <- file.path(data_dir, prep$INPUT_DATASET, prep$INPUT_FILES[["omix_zip"]])
    got <- prep$k166ReadMembers(archive)
    expect_equal(nrow(got$runs), 264L)
    expect_equal(sum(got$dropped), 2L)
    expect_equal(got$runs$lab[got$runs$run == "T-L4-D5-03"], "tl4")
    # a metabolite absent from a run has no row for it
    sulfa <- got$values[got$values$metabolite == "Sulfadimethoxine" & grepl("^T-L4", got$values$run), ]
    expect_equal(nrow(sulfa), 178L)
    expect_error(prep$k166ReadMembers(archive, expected_members = 263L), class = "k166_member_invalid")
    other <- withr::local_tempdir()
    writeLines(c("\"metabolites\",\"T-L4-D5-09\"", "\"A\",1"), file.path(other, "T-L4-D5-01.csv"))
    expect_error(prep$k166ReadMembers(other, expected_members = 1L), class = "k166_member_invalid")
})

# ---------------------------------------------------------------------------------------------
# T166-2 batches
# ---------------------------------------------------------------------------------------------

test_that("T166-2 batches: 1 to 45 give batches 1 to 15 and replicates 1 to 3", {
    prep <- loadPrep()
    got <- prep$k166Batches(1:45)
    expect_equal(got$batch, rep(1:15, each = 3L))
    expect_equal(got$replicate, rep(1:3, times = 15L))
    expect_equal(prep$k166Batches(c(3, 4, 6))$batch, c(1L, 2L, 2L))
})

test_that("T166-2 a supplied table overrides and a run number out of range is refused", {
    prep <- loadPrep()
    supplied <- data.frame(nn = 1:3, batch = c(7L, 7L, 8L), replicate = c(1L, 2L, 1L))
    got <- prep$k166Batches(c(3, 1), supplied = supplied)
    expect_equal(got$batch, c(8L, 7L))
    expect_equal(got$replicate, c(1L, 1L))
    expect_error(prep$k166Batches(46L), class = "k166_batch_unknown")
    expect_error(prep$k166Batches(0L), class = "k166_batch_unknown")
    expect_error(prep$k166Batches(4L, supplied = supplied), class = "k166_batch_unknown")
})

# ---------------------------------------------------------------------------------------------
# T166-3 name matching
# ---------------------------------------------------------------------------------------------

test_that("T166-3 map first, normalised reference name second, ambiguous before rule 2", {
    prep <- loadPrep()
    metinfo <- data.frame(
        name = c("Glycine", "Ornithine", "Ornithine", "Comp", "Unk", "Six", "NADH", "NADH", "Nom"),
        id = c("HMDB0000123", "HMDB0000214", "HMDB0003374", "HMDB0000247/HMDB0000765",
               "Unknown0007", "123456", "HMDB0000902", "HMDB0001487", NA),
        stringsAsFactors = FALSE
    )
    reference <- data.frame(
        name = c("Beta-ine", "Nom", "Comp", "Twin", "Twin"),
        hmdb = c("HMDB0000043", "HMDB0000900", "HMDB0000555", "HMDB0000601", "HMDB0000602"),
        stringsAsFactors = FALSE
    )
    got <- prep$k166MapNames(
        c("Glycine", "Ornithine", "Comp", "Unk", "Six", "NADH", "beta ine", "Nom", "twin", "Free"),
        metinfo, reference, flag_duplicates = FALSE
    )
    expect_equal(got$status, c("ok", "ambiguous", "ambiguous", "ambiguous", "ambiguous", "ambiguous",
                               "ok", "ambiguous", "ambiguous", "unmapped"))
    expect_equal(got$key[c(1L, 7L)], c("HMDB0000123", "HMDB0000043"))
    expect_equal(got$reason[c(2L, 3L, 4L, 5L, 6L)], c(
        "more_than_one_identifier", "composite_identifier", "unknown_identifier",
        "six_digit_identifier", "more_than_one_identifier"
    ))
    # rule 1c: Comp is ambiguous although the reference holds a Comp entry
    expect_equal(got$key[3L], "name:comp")
    # a name whose only MetInfo identifier is missing is ambiguous, never tried under rule 2
    expect_equal(got$reason[8L], "identifier_missing")
    expect_equal(got$key[10L], "name:free")
})

test_that("T166-3 two names to one identifier, and a repeated name, are duplicates; no synonym", {
    prep <- loadPrep()
    metinfo <- data.frame(
        name = c("Glycine", "Gly2", "Alanine"), id = c("HMDB0000123", "HMDB0000123", "HMDB0000161"),
        stringsAsFactors = FALSE
    )
    reference <- data.frame(name = character(), hmdb = character(), stringsAsFactors = FALSE)
    got <- prep$k166MapNames(c("Glycine", "Gly2", "Alanine", "Alanine", "Free", "free."), metinfo, reference)
    expect_equal(got$status, c("duplicate", "duplicate", "duplicate", "duplicate", "duplicate", "duplicate"))
    got1 <- prep$k166MapNames(c("Glycine", "Gly2", "Alanine"), metinfo, reference, flag_duplicates = FALSE)
    expect_equal(got1$status, c("ok", "ok", "ok"))
    # glycine is not an alias of Gly2 unless MetInfo says so: a name absent from MetInfo is unmapped
    expect_equal(prep$k166MapNames("Glycin", metinfo, reference)$status, "unmapped")
    # a control name absent from MetInfo and the reference is ok with a name key
    ctl <- prep$k166MapNames("Sulfa dimethoxine", metinfo, reference, controls = "Sulfadimethoxine")
    expect_equal(c(ctl$status, ctl$key), c("ok", "name:sulfadimethoxine"))
})

# ---------------------------------------------------------------------------------------------
# T166-4 the constructed confounded designs
# ---------------------------------------------------------------------------------------------

phiOf <- function(x, y) {
    stats::cor(as.numeric(x), as.numeric(y))
}

test_that("T166-4 allocation: 12 runs per material, phi over 48 runs and per contrast", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    rt <- loadRunTable(prep, data_dir)
    for (s in c(0, 2, 4)) {
        d <- prep$k166Confounded(rt, s, 3L)
        expect_equal(nrow(d), 48L)
        expect_true(all(table(d$material) == 12L))
        expect_equal(anyDuplicated(d$run), 0L)
        expected <- c(0, 0.2928, 0.6124)[match(s, c(0, 2, 4))]
        near(phiOf(d$material == "D6", d$side == "H"), expected, 1e-4)
        for (m in c("D5", "F7", "M8")) {
            sub <- d[d$material %in% c("D6", m), ]
            expect_equal(nrow(sub), 24L)
            near(phiOf(sub$material == "D6", sub$side == "H"), s / 6, 1e-9)
        }
    }
})

test_that("T166-4 D6 is in every batch at s = 0 and 2, once per L batch at s = 2", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    rt <- loadRunTable(prep, data_dir)
    for (i in 1:6) {
        for (s in c(0, 2)) {
            d <- prep$k166Confounded(rt, s, i)
            d6 <- d[d$material == "D6", ]
            expect_equal(length(unique(d6$batch)), 8L)
            expect_true(all(unique(d$batch) %in% d6$batch))
        }
        d2 <- prep$k166Confounded(rt, 2, i)
        l_counts <- table(d2$batch[d2$material == "D6" & d2$side == "L"])
        expect_true(all(l_counts == 1L))
        expect_equal(length(l_counts), 4L)
    }
})

test_that("T166-4 seeds: batch and run draws differ, same seed same design, batches paired across s", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    rt <- loadRunTable(prep, data_dir)
    expect_false(prep$SEED_BATCH_DRAW + 3L == prep$SEED_RUN_DRAW + 100L * 0 + 3L)
    expect_false(prep$SEED_RUN_DRAW + 100L * 0 + 3L == prep$SEED_RUN_DRAW + 100L * 2 + 3L)
    expect_identical(prep$k166Confounded(rt, 2, 3L), prep$k166Confounded(rt, 2, 3L))
    b0 <- sort(unique(prep$k166Confounded(rt, 0, 3L)$batch))
    b2 <- sort(unique(prep$k166Confounded(rt, 2, 3L)$batch))
    b4 <- sort(unique(prep$k166Confounded(rt, 4, 3L)$batch))
    expect_equal(b0, b2)
    expect_equal(b2, b4)
    expect_false(identical(b0, sort(unique(prep$k166Confounded(rt, 0, 4L)$batch))))
    expect_error(prep$k166Confounded(rt, 1, 1L), class = "val_error")
})

# ---------------------------------------------------------------------------------------------
# T166-5 the truth conversion and counts
# ---------------------------------------------------------------------------------------------

test_that("T166-5 theta = sign(v) log2 |v|; |v| below 1 is refused", {
    prep <- loadPrep()
    near(prep$k166Theta(-3.76), -1.9107, 1e-4)
    near(prep$k166Theta(1.26), 0.3334, 1e-4)
    expect_error(prep$k166Theta(0.9), class = "k166_truth_invalid")
    expect_error(prep$k166Theta(c(2, NA)), class = "k166_truth_invalid")
})

test_that("T166-5 the reference holds 47, 44, 51 entries of 92 metabolites; other counts refuse", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    tables <- prep$readReferenceTables(file.path(data_dir, prep$INPUT_DATASET,
                                                 prep$INPUT_FILES[["zhang_af2"]]))
    expect_equal(vapply(tables, nrow, integer(1L)), c("D5-D6" = 47L, "F7-D6" = 44L, "M8-D6" = 51L))
    expect_equal(length(unique(unlist(lapply(tables, \(t) t$hmdb)))), 92L)
    expect_silent(prep$checkReferenceCounts(tables))
    short <- makeDataDir(prep, af2 = \(path) writeAf2(path, s3 = 1:46))
    expect_error(
        prep$checkReferenceCounts(prep$readReferenceTables(
            file.path(short, prep$INPUT_DATASET, prep$INPUT_FILES[["zhang_af2"]])
        )),
        class = "k166_truth_invalid"
    )
    # a fold change below 1 in absolute value in the file
    low <- makeDataDir(prep, af2 = \(path) {
        writeAf2(path)
        wb <- openxlsx::loadWorkbook(path)
        openxlsx::writeData(wb, "Table S3", 0.9, startRow = 3, startCol = 3, colNames = FALSE)
        openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
    })
    expect_error(
        prep$readReferenceTables(file.path(low, prep$INPUT_DATASET, prep$INPUT_FILES[["zhang_af2"]])),
        class = "k166_truth_invalid"
    )
})

test_that("T166-5 the truth tables: classes, expected values, statuses, one table per contrast", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    truth <- prep$buildTruth(data_dir)
    expect_equal(names(truth), c("D5-D6", "F7-D6", "M8-D6"))
    d5 <- truth[["D5-D6"]]
    expect_equal(sort(d5$key[d5$class == "reference"]),
                 sort(c("HMDB0000123", "HMDB0000161", "HMDB0000187", "HMDB0000043")))
    expect_equal(d5$expected[d5$key == "HMDB0000123"], log2(synFoldChange(1L)))
    expect_equal(sort(d5$key[d5$class == "spike"]), c("HMDB0000036", "name:sulfadimethoxine"))
    expect_true(all(d5$expected[d5$class == "spike"] == 0))
    expect_equal(d5$truth_status[d5$key == "name:ornithine"], "ambiguous")
    expect_equal(d5$truth_status[d5$key == "name:orphan"], "not_scored")
    expect_equal(d5$class[d5$key == "name:orphan"], "other")
    expect_true(all(d5$truth_status[d5$class %in% c("reference", "spike")] == "scored"))
    expect_false(anyDuplicated(d5$key) > 0L)
})

# ---------------------------------------------------------------------------------------------
# T166-10 the split halves
# ---------------------------------------------------------------------------------------------

test_that("T166-10 splits are 7 + 7 disjoint over the pool; the same seed gives the same split", {
    prep <- loadPrep()
    for (i in 1:10) {
        sp <- prep$k166Splits(prep$SEED_SPLIT + i)
        expect_equal(length(sp$a), 7L)
        expect_equal(length(sp$b), 7L)
        expect_equal(intersect(sp$a, sp$b), integer())
        expect_equal(sort(c(sp$a, sp$b)), 2:15)
    }
    expect_identical(prep$k166Splits(166101L), prep$k166Splits(166101L))
    expect_false(identical(prep$k166Splits(166101L), prep$k166Splits(166102L)))
    # a named reference batch j* replaces batch 1: the pool is the 14 other batches
    sp <- prep$k166Splits(166101L, pool = setdiff(1:15, 4L))
    expect_equal(sort(c(sp$a, sp$b)), setdiff(1:15, 4L))
})

# ---------------------------------------------------------------------------------------------
# The preparation end to end on the synthetic archive
# ---------------------------------------------------------------------------------------------

test_that("prepareInputs: the sets of ticket 4.6, the unit table, the files and the counts", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep, extra = list(
        `T-L4-D5-03` = "\"NA\",2.5", `T-L4-D6-05` = "\"\",1.5"
    ))
    work_dir <- withr::local_tempdir()
    out <- prep$prepareInputs(data_dir, work_dir)
    units <- out$units
    expect_equal(length(units), 1L + 15L + 105L + 2L + 20L + 22L + 45L)
    expect_equal(units[["A15"]]$n_runs, 180L)
    expect_equal(units[["Z168"]]$n_runs, 168L)
    expect_equal(units[["Z156"]]$n_runs, 156L)
    expect_equal(units[["L07"]]$n_runs, 168L)
    expect_equal(units[["K03_07"]]$n_runs, 156L)
    expect_equal(units[["H04a"]]$n_runs, 84L)
    expect_equal(units[["H04b"]]$n_runs, 84L)
    expect_equal(units[["C2_05"]]$n_runs, 48L)
    expect_equal(sum(startsWith(names(units), "B_")), 22L)
    expect_true(all(vapply(units[startsWith(names(units), "B_")], \(u) u$n_runs, integer(1L)) == 12L))
    expect_equal(units[["B_ul3_02"]]$assays, "ul3")

    ut <- out$unit_table
    expect_equal(nrow(ut), 1L + 15L + 210L + 2L + 20L + 22L + 45L)
    expect_equal(sum(ut$unit_role == "deletion"), 210L)
    expect_equal(length(unique(ut$run[ut$unit_role == "deletion"])), 105L)
    expect_equal(ut$run[ut$unit == "L03-del07"], "K03_07")
    expect_equal(ut$run[ut$unit == "L07-del03"], "K03_07")
    expect_equal(ut$group_of[ut$unit == "L03-del07"], "L03")
    expect_true(all(ut$unit_role[ut$class == "primary" & ut$form == "block"] %in% c("full", "deletion")))
    expect_true(all(ut$unit_role[startsWith(ut$unit, "H") | startsWith(ut$unit, "C")] == "dependent"))
    expect_true(file.exists(file.path(work_dir, "units-tl4.tsv")))
    expect_true(file.exists(file.path(work_dir, "prepare-counts.tsv")))
    expect_true(file.exists(file.path(work_dir, "mapping-hashes.tsv")))

    # the table of A15: header, order of the runs inside a batch, missing values empty
    tab <- utils::read.delim(units[["A15"]]$files$assay1, colClasses = "character",
                             na.strings = character(), check.names = FALSE)
    expect_equal(names(tab)[1:6], c("metabolite", "hmdb", "tl4_b01_d5_1", "tl4_b01_d6_1",
                                    "tl4_b01_f7_1", "tl4_b01_m8_1"))
    expect_equal(ncol(tab), 2L + 180L)
    expect_equal(nrow(tab), length(SYN_NAMES))
    expect_equal(tab$hmdb[tab$metabolite == "Betaine"], "HMDB0000043")
    expect_equal(tab$hmdb[tab$metabolite == "Orphan"], "")
    expect_equal(tab$hmdb[tab$metabolite == "Comp1"], "HMDB0000247/HMDB0000765")
    expect_equal(tab[["tl4_b01_d5_1"]][tab$metabolite == "Sulfadimethoxine"], "")
    expect_equal(tab[["tl4_b01_d5_1"]][tab$metabolite == "Glycine"], valueText("T-L4-D5-01", "Glycine"))
    expect_true(all(c("metabolite", "tl4_b01_d5_1") %in% names(utils::read.delim(
        units[["A15"]]$files$baseline_quant, check.names = FALSE
    ))))
    expect_false("hmdb" %in% names(utils::read.delim(units[["A15"]]$files$baseline_quant)))

    # the designs: A has no tech_rep_group, B declares <batch>_<material>
    expect_false("tech_rep_group" %in% names(units[["A15"]]$design))
    expect_equal(names(units[["A15"]]$design)[1:3], c("sample", "group", "batch"))
    db <- units[["A15"]]$design_b
    expect_equal(db$tech_rep_group[db$sample == "tl4_b02_d6_3"], "b02_d6")
    expect_equal(db$replicates[db$sample == "tl4_b15_f7_2"], 15L)
    expect_equal(sort(unique(units[["C0_01"]]$design$side)), c("H", "L"))

    # import settings, the empty standard pattern, the contrasts
    iv <- units[["A15"]]$import_values
    expect_identical(iv[["import-is_pattern"]], "")
    expect_equal(iv[["import-sample_cols_pattern"]], "^tl4_b[0-9]{2}_")
    expect_equal(units[["A15"]]$contrasts, c("D5-D6", "F7-D6", "M8-D6"))
    call_b <- prep$workflowCall(units[["A15"]], design = "B")
    expect_true(call_b$technical_replicates)
    expect_true("tech_rep_group" %in% names(call_b$design))
    expect_equal(call_b$script_args$route, "metab_lc")
    expect_false(prep$workflowCall(units[["A15"]])$technical_replicates)

    # the counts
    cnt <- stats::setNames(out$counts$value, out$counts$item)
    expect_equal(cnt[["members"]], 264)
    expect_equal(cnt[["runs_tl4"]], 180)
    expect_equal(cnt[["metabolites_tl4"]], length(SYN_NAMES))
    expect_equal(cnt[["metabolites_complete_tl4"]], length(SYN_NAMES) - 2)
    expect_equal(cnt[["rows_dropped_tl4"]], 2)
    expect_equal(cnt[["truth_entries"]], 142)
    expect_equal(cnt[["truth_metabolites"]], 92)
    expect_equal(cnt[["controls"]], 11)
    expect_equal(cnt[["controls_present"]], 2)
    expect_equal(cnt[["controls_complete"]], 1)
    expect_equal(cnt[["controls_in_reference"]], 0)
    expect_equal(cnt[["tl4_names_ok"]], 7)
    expect_equal(cnt[["tl4_names_ambiguous"]], 4)
    expect_equal(cnt[["tl4_names_unmapped"]], 1)
    expect_equal(cnt[["tl4_names_sharing_a_key"]], 2)
    expect_equal(cnt[["tl4_entries_matched"]], 12)
    expect_equal(cnt[["tl4_metabolites_matched"]], 4)
    expect_equal(cnt[["metreference_shared"]], 45)
    expect_equal(cnt[["metreference_only_metreference"]], 1)
    near(cnt[["metreference_max_abs_difference"]], 0.01, 1e-9)
    expect_equal(cnt[["metreference_sign_disagreements"]], 0)

    # the universe, featureKey and the supplied controls
    expect_equal(sort(unique(out$features$assay)), c("tl1", "tl4", "tl5", "tl6", "ul1", "ul2", "ul3"))
    fk <- prep$featureKey(c("Glycine", "Gly2", "Orphan", "Ornithine", "Nope"), NA_character_)
    expect_equal(fk$status, c("ok", "ok", "unmapped", "ambiguous", "unmapped"))
    expect_equal(fk$key[1:2], c("HMDB0000123", "HMDB0000123"))
    sc <- prep$suppliedControls(c(SYN_NAMES, "Extra"))
    expect_equal(sc$n_matched, 2L)
    expect_equal(sort(sc$controls), c("Sulfadimethoxine", "Taurocholic acid"))
    near(sc$share_matched, 2 / 11, 1e-12)
    expect_equal(length(sc$unmatched), 9L)
    expect_false(any(sc$table$is_control[sc$table$feature_id == "Glycine"]))
})

test_that("prepareInputs: a declared mapping hash that differs is refused; the same is accepted", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    work_dir <- withr::local_tempdir()
    first <- prep$prepareInputs(data_dir, work_dir, sets = "A15")
    again <- prep$prepareInputs(data_dir, work_dir, sets = "A15",
                                expected_mapping_hashes = first$mapping_hashes)
    expect_equal(again$mapping_hashes, first$mapping_hashes)
    wrong <- c(A15 = strrep("0", 64L))
    expect_error(
        prep$prepareInputs(data_dir, work_dir, sets = "A15", expected_mapping_hashes = wrong),
        class = "k166_mapping_changed"
    )
})

test_that("prepareInputs: the C levels and designs the runner asks for, a named reference batch", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    work_dir <- withr::local_tempdir()
    out <- prep$prepareInputs(data_dir, work_dir, sets = c("C", "H"), c_levels = c(0L, 2L), c_n = 10L,
                              reference_batch = 4L)
    expect_equal(sum(startsWith(names(out$units), "C")), 20L)
    expect_equal(sum(startsWith(names(out$units), "H")), 20L)
    t4 <- loadRunTable(prep, data_dir)
    batches_in <- \(id) sort(unique(t4$batch[match(
        utils::read.delim(out$units[[id]]$design_path, stringsAsFactors = FALSE)$run, t4$run
    )]))
    expect_false(4L %in% batches_in("H03a"))
    expect_false(4L %in% batches_in("H03b"))
    expect_error(prep$prepareInputs(data_dir, work_dir, sets = "X"))
})
