# KIT-160 ticket tests of prepare.R (ticket section 10 (a) to (e), (g), (h), (m), (o), and the
# preparation's own refusals). Synthetic fixtures only: no deposited file is read. Run by
# `val-tests.R --ticket <dir>` from the ticket folder; fails when prepare.R does not exist.

# |x - y| < tol (an absolute tolerance, unlike the relative one of expect_equal)
near <- function(x, y, tol) {
    expect_lt(abs(x - y), tol)
}

loadPrep <- function() {
    path <- normalizePath(file.path("..", "prepare.R"), mustWork = TRUE)
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    env
}

SYN_MIXES <- c(
    "H1E-A", "H1E-B", "H1E-C", "H1E-D", "H1E-E", "H1E-F", "H2E-A", "H2E-E", "H3E-A", "H3E-E",
    "H4E-C", "H4E-E"
)

# A run name of section 2.1.
runName <- function(spd, load, mix, plate, row, col, runno, ext = ".d") {
    sprintf("T20240509_LS_QPT015_4_%s_DIA_%s_%s_%s-%s%d_1_%d%s", spd, load, mix, plate, row,
            col, runno, ext)
}

# The 288 runs of the deposit (192 at 200 SPD, 96 at 500 SPD), with their cell and well order n.
synRuns <- function(ext = "") {
    cells <- rbind(
        expand.grid(spd = 200L, load = c("15", "3", "1_5", "075"), mix = SYN_MIXES,
                    stringsAsFactors = FALSE),
        expand.grid(spd = 500L, load = c("15", "3"), mix = SYN_MIXES, stringsAsFactors = FALSE)
    )
    out <- do.call(rbind, lapply(seq_len(nrow(cells)), \(i) {
        n <- (i - 1L) * 4L + 0:3
        data.frame(
            run = runName(cells$spd[[i]], cells$load[[i]], cells$mix[[i]],
                          sprintf("S%d", 1L + n %/% 96L), LETTERS[1L + (n %% 96L) %/% 12L],
                          1L + n %% 12L, 4000L + n, ext),
            spd = cells$spd[[i]], load = cells$load[[i]], mix = cells$mix[[i]], n = n,
            stringsAsFactors = FALSE
        )
    }))
    out[rev(seq_len(nrow(out))), , drop = FALSE]
}

# Amounts of the twelve mixes: the five mixes of section 5.3.1 as printed, the others as filler
# with the yeast to E. coli ratios the lifecycle check names.
sheetAmounts <- function(prep) {
    am <- data.frame(mix = prep$SHEET_MIXES, k562 = 15, ecoli = 1.5, hela = 0, yeast = 1.5,
                     ratio = 1, stringsAsFactors = FALSE)
    ref <- prep$TRUTH_AMOUNTS
    at <- match(ref$mix, am$mix)
    am[at, c("k562", "ecoli", "hela", "yeast", "ratio")] <- ref[, c("k562", "ecoli", "hela",
                                                                       "yeast", "ratio")]
    ratios <- c(H1E_F = 1.7217, H3E_E = 4.9637, H2E_E = 4.9456, H2E_A = 0)
    for (mix in names(ratios)) {
        am$yeast[am$mix == mix] <- ratios[[mix]] * am$ecoli[am$mix == mix]
        am$ratio[am$mix == mix] <- ratios[[mix]]
    }
    am
}

writeSheet <- function(am, path, sheet = "Sample preparation") {
    m <- matrix(NA_real_, nrow = 60L, ncol = 14L)
    m[49:60, 10:14] <- as.matrix(am[, c("k562", "ecoli", "hela", "yeast", "ratio")])
    writexl::write_xlsx(stats::setNames(list(as.data.frame(m)), sheet), path, col_names = FALSE)
}

writeFasta <- function(path, accessions, species) {
    lines <- unlist(lapply(accessions, \(a) c(sprintf(">sp|%s|%s_%s test", a, a, species), "MKV")))
    writeLines(lines, path)
}

# A data directory in the layout of the harness: <data_dir>/pxd055981/<file>.
makeDataDir <- function(prep, runs = synRuns(), am = sheetAmounts(prep)) {
    data_dir <- withr::local_tempdir(.local_envir = parent.frame())
    dir.create(file.path(data_dir, prep$INPUT_DATASET))
    files <- prep$INPUT_FILES
    path <- \(role) file.path(data_dir, prep$INPUT_DATASET, files[[role]])
    writeFasta(path("fasta_human"), c("A1", "A2"), "HUMAN")
    writeFasta(path("fasta_yeast"), "B1", "YEAST")
    writeFasta(path("fasta_ecoli"), "C1", "ECOLI")
    writeSheet(am, path("design_sheet"))
    proteins <- c("A1", "B1", "C1")
    report <- do.call(rbind, lapply(seq_len(nrow(runs)), \(i) {
        data.frame(
            Run = runs$run[[i]], Protein.Group = proteins, Protein.Ids = proteins,
            Q.Value = 0.001, Global.Q.Value = 0.001, Global.PG.Q.Value = 0.001,
            PG.Q.Value = 0.001, PG.MaxLFQ = 1000 + runs$n[[i]] + 0:2,
            Precursor.Quantity = 50 + 0:2, Precursor.Charge = 2L + 0:2,
            Stripped.Sequence = c("AAK", "BBK", "CCK"), stringsAsFactors = FALSE
        )
    }))
    arrow::write_parquet(report, path("diann_report"))
    list(data_dir = data_dir, report = report)
}

# The key state of a hand-made Protein.Group table, installed as the process state.
installState <- function(prep, pairs, fasta_sets) {
    dir <- withr::local_tempdir(.local_envir = parent.frame())
    state <- prep$buildKeyState(pairs, fasta_sets)
    prep$.k160$data_dir <- dir
    prep$.k160$key_state[[normalizePath(dir, mustWork = FALSE)]] <- state
    prep$.k160$fasta_acc <- fasta_sets
    state
}

HAND_PAIRS <- data.frame(
    Protein.Group = c("A1;A2", "A3", "B1", "C1", "A1;B1", "Z9", "A4;A5", "A4;A5", "A7", "A7;A8"),
    Protein.Ids = c("A1;A2", "A3-2;A3", "B1", "C1", "A1;B1", "Z9", "A4;A5", "A4;A5;A6", "A7",
                    "A7;A8"),
    stringsAsFactors = FALSE
)
HAND_FASTA <- list(
    human = c("A1", "A2", "A3", "A4", "A5", "A7", "A8"), yeast = c("B1", "A6"), ecoli = "C1"
)

test_that("(a) the run-name parser reads 12 hand-written names and refuses a malformed one", {
    prep <- loadPrep()
    runs <- c(
        runName(200, "15", "H1E-B", "S3", "E", 6, 4099),
        runName(200, "3", "H1E-C", "S1", "A", 1, 4151),
        runName(200, "1_5", "H2E-A", "S2", "B", 12, 4200),
        runName(200, "075", "H3E-E", "S2", "F", 9, 4270),
        runName(500, "15", "H4E-C", "S4", "H", 2, 5000),
        runName(500, "3", "H1E-F", "S4", "C", 3, 5100),
        runName(200, "15", "H1E-D", "S3", "E", 7, 4107, ext = ""),
        runName("200SPD", "15", "H1E-E", "S3", "E", 8, 4111),
        runName(200, "075", "H1E-B", "S10", "A", 1, 4300),
        runName(200, "1_5", "H4E-E", "S9", "H", 12, 4400),
        runName(500, "3", "H3E-A", "S1", "G", 5, 5200),
        paste0("/some/folder/", runName(200, "3", "H2E-E", "S2", "D", 4, 4500))
    )
    got <- prep$parseRunNames(runs)
    expect_equal(got$spd, c(200L, 200L, 200L, 200L, 500L, 500L, 200L, 200L, 200L, 200L, 500L, 200L))
    expect_equal(got$load_ng, c(15, 3, 1.5, 0.75, 15, 3, 15, 15, 0.75, 1.5, 3, 3))
    expect_equal(got$mix[1:3], c("H1E_B", "H1E_C", "H2E_A"))
    expect_equal(got$plate[c(1, 9)], c("S3", "S10"))
    expect_equal(got$well_row[c(1, 3, 5)], c("E", "B", "H"))
    expect_equal(got$well_col[c(1, 3, 6)], c(6L, 12L, 3L))
    expect_equal(got$run_number[c(1, 2, 4)], c(4099L, 4151L, 4270L))
    expect_error(
        prep$parseRunNames(runName(200, "20", "H1E-B", "S3", "E", 6, 4099)),
        class = "val_spec_invalid"
    )
    underscore <- "T20240509_LS_QPT015_4_200_DIA_15_H1E_F_S2-B9_1_4115"   # the deposited spelling of the mix
    got_u <- prep$parseRunNames(underscore)
    expect_equal(got_u$mix, "H1E_F")
    expect_equal(c(got_u$plate, got_u$well_row, got_u$well_col, got_u$run_number), c("S2", "B", "9", "4115"))
    expect_error(prep$parseRunNames(c(runs[[1L]], "not_a_run.d")), class = "val_spec_invalid")
    expect_error(prep$parseRunNames(c(runs[[1L]], runs[[1L]])), class = "val_spec_invalid")
})

test_that("(a) exactly 288 runs and 4 per cell are required", {
    prep <- loadPrep()
    runs <- synRuns()
    parsed <- prep$parseRunNames(runs$run)
    expect_equal(nrow(prep$checkRunDesign(parsed)), 288L)
    expect_error(prep$checkRunDesign(parsed[-1L, ]), class = "val_spec_invalid")
    wrong <- parsed
    wrong$mix[[1L]] <- "H1E_A"
    expect_error(prep$checkRunDesign(wrong), class = "val_spec_invalid")
})

test_that("(b) the replicate index is the rank of the well; slots drop one replicate per group", {
    prep <- loadPrep()
    wells <- list(c("S10", "A", 1), c("S9", "H", 12), c("S9", "A", 2), c("S9", "A", 10))
    runs <- vapply(seq_along(wells), \(i) {
        w <- wells[[i]]
        runName(200, "15", "H1E-B", w[[1L]], w[[2L]], as.integer(w[[3L]]), 4100L + i)
    }, character(1L))
    got <- prep$assignReplicates(prep$parseRunNames(runs))
    expect_equal(got$replicate, c(4L, 3L, 1L, 2L))
    full <- prep$parseRunNames(synRuns()$run) |> prep$assignReplicates()
    cell <- full[full$spd == 200L & full$load_ng == 15 & full$mix == "H1E_C", ]
    expect_setequal(cell$replicate, 1:4)
    expect_equal(order(cell$run_number), order(cell$replicate))
    skip_if_not_installed("msrval")
    full$sample <- prep$sampleNames(full$run)
    sel <- full[full$spd == 200L & full$load_ng == 15 &
                    full$mix %in% c("H1E_B", "H1E_C", "H1E_D", "H1E_E"), ]
    design <- prep$unitDesign(sel, c("H1E_B", "H1E_C", "H1E_D", "H1E_E"))
    expect_equal(nrow(design), 16L)
    expect_equal(design$group[1:5], c("H1E_B", "H1E_B", "H1E_B", "H1E_B", "H1E_C"))
    for (r in 1:4) {
        sets <- prep$dropSlot(design, r)
        expect_equal(nrow(sets), 12L)
        expect_false(r %in% sets$replicate)
        expect_equal(as.integer(table(sets$group)), rep(3L, 4L))
    }
})

test_that("(c) expected log2 values from a synthetic sheet; a disagreeing sheet is refused", {
    prep <- loadPrep()
    am <- data.frame(mix = c("m1", "m2", "m3"), k562 = c(10, 10, 10), ecoli = c(1, 2, 1),
                     hela = c(0, 0, 5), yeast = c(0.5, 4, 2), ratio = NA_real_,
                     stringsAsFactors = FALSE)
    one <- prep$contrastExpected(am, "m2", "m1")
    expect_equal(one$yeast, log2((4 / 2) / (0.5 / 1)), tolerance = 1e-12)
    expect_equal(one$human, log2((10 / 2) / (10 / 1)), tolerance = 1e-12)
    expect_equal(one$ecoli, 0)
    two <- prep$contrastExpected(am, "m3", "m1")
    expect_equal(two$yeast, log2(2 / 0.5), tolerance = 1e-12)
    expect_equal(two$human, log2(15 / 10), tolerance = 1e-12)
    expect_error(prep$contrastExpected(am, "m3", "absent"), class = "val_truth_invalid")
    am$yeast[[1L]] <- 0
    expect_true(is.na(prep$contrastExpected(am, "m3", "m1")$yeast))
    full <- sheetAmounts(prep)
    expect_silent(prep$checkAmounts(full))
    expect_silent(prep$checkLifecycleAmounts(full))
    bad <- full
    bad$yeast[bad$mix == "H1E_E"] <- bad$yeast[bad$mix == "H1E_E"] + 1e-9
    expect_error(prep$checkAmounts(bad), class = "val_truth_invalid")
    short <- full[full$mix != "H4E_E", ]
    expect_error(prep$checkAmounts(short), class = "val_truth_invalid")
    off <- full
    off$yeast[off$mix == "H1E_F"] <- off$yeast[off$mix == "H1E_F"] * 1.2
    expect_error(prep$checkLifecycleAmounts(off), class = "val_truth_invalid")
})

test_that("(c) the printed contrasts of 5.3.2 follow from the five weighed mixes", {
    prep <- loadPrep()
    am <- sheetAmounts(prep)
    yeast <- \(g1, g2) prep$contrastExpected(am, g1, g2)$yeast
    near(yeast("H1E_C", "H1E_B"), 1.8004, 6e-5)
    near(yeast("H1E_D", "H1E_B"), 2.7938, 6e-5)
    near(yeast("H1E_E", "H1E_B"), 3.3526, 6e-5)
    near(yeast("H1E_D", "H1E_C"), 0.9935, 6e-5)
    near(yeast("H1E_E", "H1E_C"), 1.5522, 6e-5)
    near(yeast("H1E_E", "H1E_D"), 0.5587, 6e-5)
    near(yeast("H4E_E", "H1E_C"), 1.5353, 6e-5)
    expect_identical(prep$contrastExpected(am, "H1E_E", "H1E_C")$human, 0)
    near(yeast("H1E_F", "H2E_E"), -1.522, 1e-3)
    near(yeast("H3E_E", "H2E_E"), 0.005, 1e-3)
    expect_true(is.na(yeast("H2E_A", "H2E_E")))
})

test_that("(c) the sheet is read from J49:N60 and refused when it is not that block", {
    prep <- loadPrep()
    am <- sheetAmounts(prep)
    path <- file.path(withr::local_tempdir(), "design.xlsx")
    writeSheet(am, path)
    got <- prep$readSheetAmounts(path)
    expect_equal(got$mix, prep$SHEET_MIXES)
    expect_equal(got$yeast, am$yeast, tolerance = 1e-12)
    expect_equal(got$k562, am$k562, tolerance = 1e-12)
    wrong_sheet <- file.path(withr::local_tempdir(), "design.xlsx")
    writeSheet(am, wrong_sheet, sheet = "Other")
    expect_error(prep$readSheetAmounts(wrong_sheet), class = "val_truth_invalid")
    blank <- am
    blank$hela[[3L]] <- NA_real_
    blank_path <- file.path(withr::local_tempdir(), "design.xlsx")
    writeSheet(blank, blank_path)
    expect_error(prep$readSheetAmounts(blank_path), class = "val_truth_invalid")
})

test_that("(e) species by FASTA membership over the union of Protein.Ids of the whole report", {
    prep <- loadPrep()
    state <- installState(prep, HAND_PAIRS, HAND_FASTA)
    sp <- state$species
    at <- \(key) sp[match(key, sp$key), ]
    expect_equal(at("A1;A2")$species, "human")
    expect_equal(at("A3")$species, "human")
    expect_equal(at("B1")$species, "yeast")
    expect_equal(at("C1")$species, "ecoli")
    expect_equal(at("A1;B1")$truth_status, "ambiguous")
    expect_equal(at("A1;B1")$reason, "multi-species protein group")
    expect_equal(at("Z9")$truth_status, "excluded")
    expect_equal(at("Z9")$reason, "not in search FASTA")
    # A4;A5 is human by its string but A6 (yeast) joins it through the second row's Protein.Ids.
    expect_equal(at("A4;A5")$truth_status, "ambiguous")
    only <- state$species_group_only
    expect_equal(only$species[match("A4;A5", only$key)], "human")
    expect_equal(sum(state$species$truth_status == "scored"), 6L)
    both <- prep$accessionSpecies(list(human = c("A1", "X"), yeast = c("A1", "Y")))
    expect_equal(unname(both[["A1"]]), "multi")
    acc <- prep$keyAccessions(HAND_PAIRS)
    expect_setequal(acc$accession[acc$key == "A4;A5"], c("A4", "A5", "A6"))
    expect_setequal(acc$accession[acc$key == "A3"], "A3")
})

test_that("(d) featureKey maps a workflow arm's accession to one key, none, or several", {
    prep <- loadPrep()
    installState(prep, HAND_PAIRS, HAND_FASTA)
    got <- prep$featureKey(c("A2", "A3-2", "Q0000", "A7", "A1", "C1"), "D-legacy")
    expect_equal(got$status, c("ok", "ok", "unmapped", "ambiguous", "ambiguous", "ok"))
    expect_equal(got$key[c(1, 2, 6)], c("A1;A2", "A3", "C1"))
    expect_equal(nrow(got), 6L)
    expect_false(anyNA(got$key))
    expect_true(all(is.na(got$reason[got$status == "ok"])))
    expect_match(got$reason[[3L]], "no protein group")
    expect_match(got$reason[[4L]], "2 protein groups")
    ids <- c("A1;A2", "Z9")
    base <- prep$featureKey(ids, "baseline-asis")
    expect_equal(base$key, ids)
    expect_equal(base$status, c("ok", "ok"))
    universe <- prep$featureKey(ids, NA)
    expect_equal(universe$key, ids)
    expect_equal(prep$featureKey(character(0), "D-legacy")$status, character(0))
})

test_that("(d) controls are the single-species E. coli groups of a pre-RUV state", {
    prep <- loadPrep()
    installState(prep, HAND_PAIRS, HAND_FASTA)
    ids <- c("C1", "A2", "B1", "Q0000", "A1", "Z9")
    got <- prep$suppliedControls(ids)
    expect_equal(got$controls, "C1")
    expect_equal(got$n_matched, 1L)
    expect_equal(got$share_matched, 1 / 6)
    expect_equal(got$table$feature_id, ids)
    expect_equal(sum(got$table$is_control), 1L)
    expect_false(anyNA(got$table$reason[!got$table$is_control]))
})

test_that("(o) inTaxon is TRUE only when every accession is in the declared taxon's FASTA", {
    prep <- loadPrep()
    prep$.k160$fasta_acc <- HAND_FASTA
    keys <- c("A1;A2", "A1;B1", "Z9", "A3-2", "A3-2;A4", "")
    expect_equal(prep$inTaxon(keys, 9606), c(TRUE, FALSE, FALSE, TRUE, TRUE, FALSE))
    expect_equal(prep$inTaxon("B1", "559292"), TRUE)
    expect_equal(prep$inTaxon("B1", 9606), FALSE)
    expect_error(prep$inTaxon("A1", 1), class = "val_spec_invalid")
    fresh <- loadPrep()
    expect_error(fresh$inTaxon("A1", 9606), class = "val_spec_invalid")
})

test_that("(g) the baseline input applies DIA-NN's protein filter and refuses two PG.MaxLFQ", {
    prep <- loadPrep()
    row <- \(run, pg, lfq, q = 0.001, gq = 0.001, gpq = 0.001, pgq = 0.001) {
        data.frame(Run = run, Protein.Group = pg, PG.MaxLFQ = lfq, Q.Value = q,
                   Global.Q.Value = gq, Global.PG.Q.Value = gpq, PG.Q.Value = pgq,
                   stringsAsFactors = FALSE)
    }
    rows <- rbind(
        row("r1", "g1", 100), row("r1", "g1", 100), row("r2", "g1", 110, q = 0.02),
        row("r1", "g2", 200, gpq = 0.011), row("r2", "g2", 210),
        row("r2", "g3", 300, pgq = 0.05), row("r1", "g3", 310, pgq = 0.0501),
        row("r1", "g4", 0)
    )
    got <- prep$buildBaselineQuant(rows, c(r1 = "s1", r2 = "s2"))
    expect_equal(names(got), c("Protein.Group", "s1", "s2"))
    expect_equal(got$Protein.Group, c("g1", "g2", "g3", "g4"))
    expect_equal(got$s1, c(100, NA, NA, 0))
    expect_equal(got$s2, c(NA, 210, 300, NA))
    twice <- rbind(rows, row("r1", "g1", 101))
    expect_error(prep$buildBaselineQuant(twice, c(r1 = "s1", r2 = "s2")),
                 class = "val_spec_invalid")
    expect_error(prep$buildBaselineQuant(rows[, -1L], c(r1 = "s1")))
})

test_that("(h) a unit's report keeps every column and every row of its runs, unfiltered", {
    prep <- loadPrep()
    runs <- synRuns()
    dd <- makeDataDir(prep, runs)
    report <- dd$report
    report$Q.Value[1:5] <- 0.5
    path <- file.path(dd$data_dir, prep$INPUT_DATASET, prep$INPUT_FILES[["diann_report"]])
    arrow::write_parquet(report, path)
    ds <- arrow::open_dataset(path, format = "parquet")
    unit_runs <- runs$run[runs$spd == 200L & runs$load == "15" & runs$mix == "H1E-B"]
    parsed <- prep$parseRunNames(unit_runs)
    parsed <- prep$assignReplicates(parsed)
    parsed$sample <- prep$sampleNames(parsed$run)
    design <- prep$unitDesign(parsed, "H1E_B")
    table <- dplyr::compute(dplyr::filter(ds, Run %in% unit_runs))
    work <- withr::local_tempdir()
    unit <- prep$writeUnit("u1", "ds1", design, table, "H1E_B-H1E_B", work,
                           file.path(work, "search.fasta"), "A1")
    back <- as.data.frame(arrow::read_parquet(unit$files$search_results))
    want <- report[report$Run %in% unit_runs, ]
    expect_equal(names(back), names(report))
    expect_equal(nrow(back), nrow(want))
    expect_equal(sort(back$PG.MaxLFQ), sort(want$PG.MaxLFQ))
    expect_equal(sort(back$Q.Value), sort(want$Q.Value))
    quant <- utils::read.delim(unit$files$baseline_quant, check.names = FALSE)
    expect_equal(names(quant), c("Protein.Group", design$sample))
    expect_equal(unit$design$sample, design$sample)
    expect_true(file.exists(unit$design_path))
})

test_that("prepareInputs builds units, designs, contrasts and key universe from a 288-run report", {
    prep <- loadPrep()
    skip_if_not_installed("msrval")
    dd <- makeDataDir(prep)
    work <- file.path(withr::local_tempdir(), "work")
    got <- prep$prepareInputs(dd$data_dir, work, datasets = c("p15", "p15ce", "vbg", "lc"))
    expect_equal(
        names(got$units),
        c("p15-full", sprintf("p15-del%d", 1:4), "p15ce-full", "vbg-full", "lc-full", "lc-del1")
    )
    expect_equal(nrow(got$units[["p15-full"]]$design), 16L)
    expect_equal(nrow(got$units[["p15-del3"]]$design), 12L)
    expect_false(3L %in% got$units[["p15-del3"]]$design$replicate)
    expect_equal(nrow(got$units[["p15ce-full"]]$design), 8L)
    expect_equal(nrow(got$units[["lc-del1"]]$design), 12L)
    p15 <- got$units[["p15-full"]]
    expect_equal(p15$contrasts[[1L]], "H1E_E-H1E_C")
    expect_length(p15$contrasts, 6L)
    expect_equal(p15$contrast_pairs[[1L]], c("H1E_E", "H1E_C"))
    expect_equal(got$units[["vbg-full"]]$contrasts, "H4E_E-H1E_C")
    expect_equal(got$units[["lc-full"]]$contrasts[[3L]], "H2E_A-H2E_E")
    expect_setequal(unique(p15$design$group), c("H1E_B", "H1E_C", "H1E_D", "H1E_E"))
    expect_equal(p15$design$sample, janitor::make_clean_names(p15$design$run))
    expect_true(all(file.exists(unlist(p15$files))))
    quant <- utils::read.delim(p15$files$baseline_quant, check.names = FALSE)
    expect_equal(names(quant), c("Protein.Group", p15$design$sample))
    expect_equal(nrow(quant), 3L)
    expect_equal(got$features$feature_id, c("A1", "B1", "C1"))
    expect_equal(unique(got$features$assay), "all")
    counts <- utils::read.delim(file.path(work, "prepare-counts.tsv"))
    expect_equal(counts$value[counts$item == "protein_groups"], 3)
    expect_equal(counts$value[counts$item == "runs_parsed"], 288)
    expect_true(file.exists(file.path(work, "key-species.tsv")))
    fasta <- readLines(file.path(work, "search.fasta"))
    expect_equal(grep("^>", fasta, value = TRUE),
                 c(">sp|A1|A1_HUMAN test", ">sp|A2|A2_HUMAN test", ">sp|B1|B1_YEAST test",
                   ">sp|C1|C1_ECOLI test"))
    call <- prep$workflowCall(p15, "prot_dia_limpa")
    expect_equal(call$script_args$route, "prot_dia_limpa")
    expect_equal(call$script_args$import_tool, "diann")
    expect_equal(names(call$files), c("search_results", "fasta"))
    expect_equal(names(call$design), c("sample", "group"))
    expect_true(call$forced_inputs$mixed_species_fasta)
    expect_true(nzchar(attr(call$forced_inputs, "reason")))
    expect_error(prep$prepareInputs(dd$data_dir, work, datasets = "nope"))
})

test_that("prepareInputs refuses a report that does not hold the 288 runs of the deposit", {
    prep <- loadPrep()
    runs <- synRuns()
    dd <- makeDataDir(prep, runs[-1L, ])
    expect_error(
        prep$prepareInputs(dd$data_dir, file.path(withr::local_tempdir(), "w"), datasets = "p15"),
        class = "val_spec_invalid"
    )
})

test_that("(m) the truth tables carry the yeast, E. coli and human values and are blindable", {
    prep <- loadPrep()
    dd <- makeDataDir(prep)
    truth <- prep$buildTruth(dd$data_dir)
    expect_equal(names(truth), prep$TRUTH_CONTRASTS)
    expect_length(truth, 10L)
    primary <- truth[["H1E_E-H1E_C"]]
    expect_equal(primary$key, c("A1", "B1", "C1"))
    expect_equal(primary$class, c("null", "changed", "null"))
    near(primary$expected[[2L]], 1.5522, 6e-5)
    expect_equal(primary$expected[c(1, 3)], c(0, 0))
    expect_equal(primary$truth_status, rep("scored", 3L))
    first <- truth[["H1E_F-H2E_E"]]
    near(first$expected[[2L]], -1.522, 1e-3)
    second <- truth[["H3E_E-H2E_E"]]
    near(second$expected[[2L]], 0.005, 1e-3)
    third <- truth[["H2E_A-H2E_E"]]
    expect_equal(third$class[[2L]], "changed")
    expect_true(is.na(third$expected[[2L]]))
    vbg <- truth[["H4E_E-H1E_C"]]
    expect_equal(vbg$truth_status, c("not_scored", "scored", "scored"))
    near(vbg$expected[[2L]], 1.5353, 6e-5)
    expect_error(prep$buildTruth(file.path(withr::local_tempdir(), "empty")),
                 class = "val_spec_invalid")
    skip_if_not_installed("msrval")
    cols <- c("key", "class", "expected", "truth_status")
    blind <- msrval::valBlindTruth(first[, cols], 20261107L)
    expect_equal(sort(blind$class), sort(first$class))
    expect_equal(sort(blind$expected), sort(first$expected))
})

test_that("a sheet that disagrees with section 5.3.1 stops buildTruth", {
    prep <- loadPrep()
    am <- sheetAmounts(prep)
    am$ecoli[am$mix == "H1E_C"] <- am$ecoli[am$mix == "H1E_C"] + 0.01
    dd <- makeDataDir(prep, am = am)
    expect_error(prep$buildTruth(dd$data_dir), class = "val_truth_invalid")
})
