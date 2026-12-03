# KIT-165 ticket tests of prepare.R (ticket section 10: T165-1 to T165-5, and the preparation's own
# refusals and outputs). Synthetic fixtures only: no deposited file is read. Run by
# `val-tests.R --ticket <dir>` from the ticket folder; fails when prepare.R does not exist.
# T165-6 to T165-13 belong to score-k165.R, the coverage regimes and the post-cell hook.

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

# ---------------------------------------------------------------------------------------------
# Synthetic inputs in the layout of the deposit and of Supplementary Data 7
# ---------------------------------------------------------------------------------------------

# The names of one polarity: the declared standards, then endogenous lipids.
synthNames <- function(prep, pol, n_endo = 5L) {
    c(prep$ITSD_NAMES[[pol]], prep$LBL_NAMES[[pol]], sprintf("PC 16:%d_18:1", seq_len(n_endo)))
}

# Areas of `n` features by 64 extracts: distinct rows, decimals, one empty and one zero cell.
synthAreas <- function(n) {
    m <- outer(seq_len(n), 1:64, function(i, j) 1000 + 37 * i + 11 * j + ((i * j) %% 7) / 10)
    m[3, 5] <- NA
    m[4, 6] <- 0
    m
}

asText <- function(m) {
    txt <- format(m, digits = 15, trim = TRUE)
    txt[is.na(m)] <- ""
    txt
}

# The deposit table (as text) of one polarity: the block rows (all named rows and one row the
# supplement lacks), an all-zero block row, and a row of another block (a value outside the 64).
depositTable <- function(prep, pol) {
    nm <- synthNames(prep, pol)
    n <- length(nm)
    areas <- synthAreas(n + 1L)
    block <- rbind(areas, rep(0, 64))
    outside <- rep(NA_real_, 64)
    cols <- sprintf("220826_%s repetiton3_R%d", pol, 1:64)
    tab <- data.frame(
        `m/z_RT` = c(sprintf("%.5f_%.2f", (if (pol == "pos") 500 else 200) + seq_len(n + 1L),
                             1 + seq_len(n + 1L) / 10),
                     "Z_0.00", "O_0.00"),
        other = c(rep("", n + 2L), "55.5"),
        asText(rbind(block, outside)),
        check.names = FALSE, stringsAsFactors = FALSE
    )
    names(tab) <- c("m/z_RT", sprintf("210813 P 1_%s", pol), cols)
    tab
}

# One area sheet of the supplement as text: a blank row, the header row, the repetition rows (the
# named rows and one row the deposit lacks), then a calibration table with its own `Name` header.
sd7Frame <- function(prep, pol, order = 1:64) {
    nm <- synthNames(prep, pol)
    n <- length(nm)
    areas <- synthAreas(n + 1L)
    areas[n + 1L, ] <- areas[n + 1L, ] + 9000
    header <- c("Name", "m/z meas.", "M meas.", "Ions", "RT [min]", "CCS",
                sprintf("220826.%d_%s repetiton_R%d", ifelse(1:64 <= 32, 1L, 2L), pol, 1:64))
    body <- cbind(c(nm, "Only in the supplement"), NA, NA, "[M+H]+", NA, NA, asText(areas))
    cal <- rbind(
        c("Name", rep(NA, 5), sprintf("220826.1_%s cal %d", pol, 1:21), rep(NA, 43)),
        c("CAL 1", rep(NA, 5), as.character(seq_len(21)), rep(NA, 43))
    )
    frame <- rbind(rep(NA, 70), header, body, cal)
    rownames(frame) <- NULL
    frame <- as.data.frame(frame, stringsAsFactors = FALSE)
    frame[, c(1:6, 6L + order)]
}

# A data directory in the layout of the harness: <data_dir>/st002402/<file>.
makeDataDir <- function(prep) {
    data_dir <- withr::local_tempdir(.local_envir = parent.frame())
    dir.create(file.path(data_dir, prep$INPUT_DATASET))
    path <- \(role) file.path(data_dir, prep$INPUT_DATASET, prep$INPUT_FILES[[role]])
    for (pol in prep$POL) {
        utils::write.table(depositTable(prep, pol), path(prep$DEPOSIT_ROLES[[pol]]), sep = "\t",
                           quote = FALSE, row.names = FALSE, na = "")
    }
    sheets <- stats::setNames(
        lapply(prep$POL, \(p) { f <- sd7Frame(prep, p); names(f) <- paste0("V", seq_along(f)); f }),
        prep$SD7_SHEETS[prep$POL]
    )
    writexl::write_xlsx(sheets, path("lerner_sd7"), col_names = FALSE)
    data_dir
}

# ---------------------------------------------------------------------------------------------
# T165-1: k165ReadBlock
# ---------------------------------------------------------------------------------------------

test_that("(T165-1) k165ReadBlock keeps the block's rows and drops zero-only and outside rows", {
    prep <- loadPrep()
    tab <- depositTable(prep, "neg")
    blk <- prep$k165ReadBlock(tab, "neg")
    n <- length(synthNames(prep, "neg"))
    expect_equal(length(blk$key), n + 1L)
    expect_false(any(c("Z_0.00", "O_0.00") %in% blk$key))
    expect_equal(dim(blk$num), c(n + 1L, 64L))
    expect_equal(colnames(blk$num), prep$SAMPLES)
    expect_equal(blk$columns[[1L]], "220826_neg repetiton3_R1")
    expect_true(is.na(blk$num[3L, 5L]))
    expect_equal(unname(blk$num[4L, 6L]), 0)
    expect_equal(unname(blk$chr[3L, 5L]), "")
})

test_that("(T165-1) a block row with a value in another block is refused", {
    prep <- loadPrep()
    tab <- depositTable(prep, "neg")
    tab[2L, 2L] <- "12.5"
    expect_error(prep$k165ReadBlock(tab, "neg"), class = "k165_block_overlap")
})

test_that("(T165-1) a block that lacks a column of R1 to R64 is refused", {
    prep <- loadPrep()
    tab <- depositTable(prep, "pos")
    tab <- tab[, names(tab) != "220826_pos repetiton3_R64"]
    expect_error(prep$k165ReadBlock(tab, "pos"), class = "k165_mapping_changed")
})

test_that("the block columns are mapped by R number whatever their order in the table", {
    prep <- loadPrep()
    tab <- depositTable(prep, "neg")
    shuffled <- tab[, c(1:2, 2L + rev(1:64))]
    expect_equal(prep$k165ReadBlock(shuffled, "neg")$num, prep$k165ReadBlock(tab, "neg")$num)
})

# ---------------------------------------------------------------------------------------------
# The supplement's repetition table
# ---------------------------------------------------------------------------------------------

test_that("k165ReadSd7 reads the rows between the first two Name headers, mapped by R number", {
    prep <- loadPrep()
    frame <- sd7Frame(prep, "pos")
    sd7 <- prep$k165ReadSd7(frame, "pos")
    n <- length(synthNames(prep, "pos"))
    expect_equal(length(sd7$name), n + 1L)
    expect_false("CAL 1" %in% sd7$name)
    expect_equal(sd7$columns[c(1L, 32L, 33L, 64L)], c(
        "220826.1_pos repetiton_R1", "220826.1_pos repetiton_R32",
        "220826.2_pos repetiton_R33", "220826.2_pos repetiton_R64"
    ))
    expect_equal(sd7$row, seq(sd7$row[[1L]], by = 1L, length.out = n + 1L))
    shuffled <- sd7Frame(prep, "pos", order = rev(1:64))
    expect_equal(prep$k165ReadSd7(shuffled, "pos")$num, sd7$num)
})

test_that("a supplement whose plate token disagrees with the R number is refused", {
    prep <- loadPrep()
    frame <- sd7Frame(prep, "neg")
    hdr <- which(frame[[1L]] %in% "Name")[[1L]]
    frame[hdr, 7L] <- "220826.2_neg repetiton_R1"
    expect_error(prep$k165ReadSd7(frame, "neg"), class = "k165_mapping_changed")
    expect_error(prep$k165ReadSd7(frame[-hdr, ], "neg"), class = "k165_mapping_changed")
})

# ---------------------------------------------------------------------------------------------
# T165-2: k165MatchNames and the G-L8 comparison
# ---------------------------------------------------------------------------------------------

test_that("(T165-2) names are matched by equality of all 64 truncated areas", {
    prep <- loadPrep()
    v <- \(i) 100 * i + (1:64) + 0.5
    dep <- rbind(v(1), v(2), v(3), v(4))
    dep[3L, 7L] <- NA
    sd7 <- rbind(v(1), v(2), v(3), v(4), v(4))
    sd7[2L, 5L] <- sd7[2L, 5L] + 1
    sd7[3L, 7L] <- 0
    m <- prep$k165MatchNames(dep, sd7, c("n1", "n2", "n3", "n4", "n5"))
    expect_equal(m$status, c("matched", "unmatched", "matched", "ambiguous"))
    expect_equal(m$sd7_index, c(1L, NA, 3L, NA))
    expect_equal(m$name, c("n1", NA, "n3", NA))
})

test_that("(T165-2) an empty cell equals only an empty or zero cell", {
    prep <- loadPrep()
    dep <- rbind((1:64) + 0.5)
    sd7 <- rbind((1:64) + 0.5)
    dep[1L, 3L] <- NA
    expect_equal(prep$k165MatchNames(dep, sd7, "x")$status, "unmatched")
    sd7[1L, 3L] <- 0.4
    expect_equal(prep$k165MatchNames(dep, sd7, "x")$status, "unmatched")
    sd7[1L, 3L] <- 0
    expect_equal(prep$k165MatchNames(dep, sd7, "x")$status, "matched")
})

test_that("(G-L8) the comparison counts unequal cells and the largest absolute difference", {
    prep <- loadPrep()
    v <- \(i) 100 * i + (1:64) + 0.5
    dep <- rbind(v(1), v(3))
    dep[2L, 7L] <- NA
    sd7 <- rbind(v(1) + 0.4, v(3))
    sd7[2L, 7L] <- 0
    match <- data.frame(status = c("matched", "matched"), sd7_index = c(1L, 2L))
    same <- prep$k165CompareAreas(dep, sd7, match)
    expect_equal(same$equal, 128L)
    expect_equal(same$unequal, 0L)
    near(same$max_abs_diff, 0.4, 1e-9)
    sd7[1L, 9L] <- sd7[1L, 9L] + 2
    off <- prep$k165CompareAreas(dep, sd7, match)
    expect_equal(off$unequal, 1L)
    near(off$max_abs_diff, 2.4, 1e-9)
})

# ---------------------------------------------------------------------------------------------
# T165-3: the standards
# ---------------------------------------------------------------------------------------------

test_that("(T165-3) ITSD_ names match the package's candidate pattern and ^ITSD_; LBL_ and endogenous do not", {
    prep <- loadPrep()
    package_pattern <- "(?i)itsd|istd|internal.?standard"
    itsd <- paste0("ITSD_", c(prep$ITSD_NAMES$neg, prep$ITSD_NAMES$pos))
    others <- c(paste0("LBL_", c(prep$LBL_NAMES$neg, prep$LBL_NAMES$pos)), "LBL_PC 17:0_14:1 d5",
                "PC 16:0_18:1", "UNANNOTATED_neg_3")
    expect_true(all(grepl(package_pattern, itsd, perl = TRUE)))
    expect_true(all(grepl("^ITSD_", itsd)))
    expect_false(any(grepl(package_pattern, others, perl = TRUE)))
    expect_false(any(grepl("^ITSD_", others)))
})

test_that("the declared lists have 12 normalisers per polarity and 10 and 11 other labelled standards", {
    prep <- loadPrep()
    expect_equal(lengths(prep$ITSD_NAMES), c(neg = 12L, pos = 12L))
    expect_equal(lengths(prep$LBL_NAMES), c(neg = 10L, pos = 11L))
})

test_that("k165Standards resolves every declared name to one row and refuses otherwise", {
    prep <- loadPrep()
    nm <- synthNames(prep, "neg")
    role <- prep$k165Standards(nm, "neg")
    expect_equal(sum(role == "itsd"), 12L)
    expect_equal(sum(role == "lbl"), 10L)
    expect_equal(sum(role == "other"), 5L)
    expect_error(prep$k165Standards(nm[-1L], "neg"), class = "k165_standards_unresolved")
    expect_error(prep$k165Standards(c(nm, nm[[1L]]), "neg"), class = "k165_standards_unresolved")
})

# ---------------------------------------------------------------------------------------------
# T165-4: allocations
# ---------------------------------------------------------------------------------------------

test_that("(T165-4) an allocation is 6 and 6 with phi = s / 3 and no extract in both groups", {
    prep <- loadPrep()
    for (s in 0:3) {
        alloc <- prep$k165Allocate(s, prep$unitSeed(s, 1L))
        plate <- prep$EXTRACT_PLATE[alloc$extract]
        expect_equal(nrow(alloc), 12L)
        expect_equal(sum(alloc$group == "A"), 6L)
        expect_equal(sum(alloc$group == "B"), 6L)
        expect_false(anyDuplicated(alloc$extract) > 0L)
        expect_equal(sum(alloc$group == "A" & plate == 2L), 3L + s)
        expect_equal(sum(alloc$group == "A" & plate == 3L), 3L - s)
        expect_equal(sum(alloc$group == "B" & plate == 2L), 3L - s)
        expect_equal(prep$k165Phi(alloc), s / 3)
    }
})

test_that("(T165-4) the same seed gives the same allocation, another seed another", {
    prep <- loadPrep()
    a <- prep$k165Allocate(1L, 165001L)
    expect_identical(a, prep$k165Allocate(1L, 165001L))
    expect_false(identical(a$extract, prep$k165Allocate(1L, 165002L)$extract))
    expect_error(prep$k165Allocate(4L, 1L))
})

test_that("(T165-4) the lifecycle seeds are disjoint from the counted seeds", {
    prep <- loadPrep()
    counted <- c(
        unlist(lapply(0:3, \(s) prep$unitSeed(s, 1:250))), 165900:165904, 165990L, 165991L, 165992L,
        165500L + 1:100
    )
    lifecycle <- c(
        unlist(lapply(0:3, \(s) prep$unitSeed(s, c(921L, 922L)))), 166421L, 166422L
    )
    expect_equal(length(intersect(counted, lifecycle)), 0L)
    expect_equal(prep$unitSeed(1L, 10L), 166010L)
})

test_that("a full-set split is 32 and 32, 16 per plate and group, phi 0", {
    prep <- loadPrep()
    alloc <- prep$k165AllocateFull(165900L)
    plate <- prep$EXTRACT_PLATE[alloc$extract]
    expect_equal(alloc$extract, 1:64)
    expect_equal(sum(alloc$group == "A" & plate == 2L), 16L)
    expect_equal(sum(alloc$group == "A" & plate == 3L), 16L)
    expect_equal(sum(alloc$group == "B"), 32L)
    near(prep$k165Phi(alloc), 0, 1e-12)
    expect_identical(alloc, prep$k165AllocateFull(165900L))
})

test_that("the unit table: ids, seeds, roles and the set of the full splits", {
    prep <- loadPrep()
    u <- prep$unitSpec("lipid_s2", 7L)
    expect_equal(u$unit, "lipid_s2-u007")
    expect_equal(u$seed, 167007L)
    expect_equal(u$role, "draw")
    near(u$phi, 2 / 3, 1e-12)
    f <- prep$unitSpec("lipid_full", 5L)
    expect_equal(f$unit, "lipid_full-sp5")
    expect_equal(f$seed, 165904L)
    expect_equal(f$role, "dependent")
})

# ---------------------------------------------------------------------------------------------
# T165-5: the planted-level helpers
# ---------------------------------------------------------------------------------------------

test_that("(T165-5) k165PlantScale is 2 x the median pooled within-plate SD after median centring", {
    prep <- loadPrep()
    z <- rep(rep(c(-1, 1), 16L), 2L)
    o <- seq(-2, 2, length.out = 64L)
    cc <- 0.3
    x <- rbind(A = o + cc * z, B = o, C = o - cc * z, D = o, E = o)
    x["D", 3:24] <- NA
    areas <- 2^x
    scored <- c(TRUE, TRUE, TRUE, TRUE, FALSE)
    got <- prep$k165PlantScale(areas, prep$EXTRACT_PLATE, scored)
    expect_equal(got$n_features, 3L)
    near(got$delta, 2 * cc * sqrt(32 / 31), 1e-12)
})

test_that("(T165-5) the planted set is round(0.2 n) features with ceiling(m / 2) positive", {
    prep <- loadPrep()
    d <- prep$k165PlantDraw(c(LCMS_Neg = 190L, LCMS_Pos = 319L), 165501L)
    expect_equal(lengths(lapply(d, `[[`, "index")), c(LCMS_Neg = 38L, LCMS_Pos = 64L))
    expect_equal(sum(d$LCMS_Neg$sign == 1), 19L)
    expect_equal(sum(d$LCMS_Pos$sign == 1), 32L)
    expect_false(anyDuplicated(d$LCMS_Pos$index) > 0L)
    expect_equal(length(prep$k165PlantDraw(c(a = 187L), 1L)$a$index), 37L)
    expect_identical(d, prep$k165PlantDraw(c(LCMS_Neg = 190L, LCMS_Pos = 319L), 165501L))
})

test_that("(T165-5) k165Plant multiplies group B of the planted scored features only", {
    prep <- loadPrep()
    num <- matrix(1000, nrow = 25L, ncol = 6L)
    num[, 6L] <- 500
    scored <- c(rep(TRUE, 20L), rep(FALSE, 5L))
    group <- rep(c("A", "B"), 3L)
    draw <- prep$k165PlantDraw(c(a = 20L), 165502L)$a
    planted_rows <- which(scored)[draw$index]
    num[planted_rows[[1L]], 6L] <- NA
    matched <- prep$k165Plant(num, scored, draw, group, 1.5)
    nominal <- prep$k165Plant(num, scored, draw, group, 1)
    expect_equal(matched[, group == "A"], num[, group == "A"])
    expect_equal(matched[21:25, ], num[21:25, ])
    other <- setdiff(seq_len(20L), planted_rows)
    expect_equal(matched[other, ], num[other, ])
    expect_true(is.na(matched[planted_rows[[1L]], 6L]))
    expect_equal(matched[planted_rows[[2L]], 2L], num[planted_rows[[2L]], 2L] * 2^(draw$sign[[2L]] * 1.5))
    expect_equal(nominal[planted_rows[[3L]], 4L], num[planted_rows[[3L]], 4L] * 2^draw$sign[[3L]])
    expect_equal(sign(matched[planted_rows, 2L] / num[planted_rows, 2L] - 1), draw$sign)
    expect_equal(sign(nominal[planted_rows, 2L] / num[planted_rows, 2L] - 1), draw$sign)
})

# ---------------------------------------------------------------------------------------------
# The preparation end to end on synthetic inputs
# ---------------------------------------------------------------------------------------------

test_that("prepareInputs builds units, designs, tables and counts; the supplement is the input", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    work_dir <- withr::local_tempdir()
    res <- prep$prepareInputs(
        data_dir, work_dir, datasets = c("lipid_s1", "lipid_full"),
        unit_indices = list(lipid_s1 = 1:2, lipid_full = 1L)
    )
    expect_equal(names(res$units), c("lipid_s1-u001", "lipid_s1-u002", "lipid_full-sp1"))
    expect_equal(res$source, "sd7")
    u <- res$units[["lipid_s1-u002"]]
    expect_equal(u$seed, 166002L)
    expect_equal(u$unit_role, "draw")
    expect_equal(u$import_tool, "custom")
    expect_equal(u$assays, c("LCMS_Neg", "LCMS_Pos"))
    expect_equal(nrow(u$design), 12L)
    expect_equal(names(u$design), c("sample", "group"))
    expect_equal(sort(unique(u$design_full$plate)), c(2L, 3L))
    expect_equal(sum(u$design_full$group == "A" & u$design_full$plate == 2L), 4L)
    expect_equal(u$contrast_pairs, list(c("B", "A")))
    expect_true(all(file.exists(unlist(u$files))))
    full <- res$units[["lipid_full-sp1"]]
    expect_equal(nrow(full$design), 64L)
    expect_equal(full$unit_role, "dependent")
    neg <- utils::read.delim(u$files$assay1, check.names = FALSE, stringsAsFactors = FALSE,
                             na.strings = character(), colClasses = "character")
    expect_equal(names(neg)[1:2], c("feature_id", "annotation"))
    expect_equal(names(neg)[-(1:2)], u$design$sample)
    expect_equal(sum(startsWith(neg$annotation, "ITSD_")), 12L)
    expect_equal(sum(startsWith(neg$annotation, "LBL_")), 10L)
    expect_true(all(grepl("^neg_[0-9]+$", neg$feature_id)))
    pos <- utils::read.delim(u$files$assay2, check.names = FALSE, stringsAsFactors = FALSE)
    expect_equal(sum(startsWith(pos$annotation, "LBL_")), 11L)
    expect_equal(names(pos)[-(1:2)], names(neg)[-(1:2)])
    counts <- res$counts
    get <- \(item, assay) counts$value[counts$item == item & counts$assay == assay]
    expect_equal(get("block_rows", "LCMS_Neg"), 28)
    expect_equal(get("block_rows", "LCMS_Pos"), 29)
    expect_equal(get("named", "LCMS_Neg"), 27)
    expect_equal(get("unmatched", "LCMS_Neg"), 1)
    expect_equal(get("ambiguous", "LCMS_Pos"), 0)
    expect_equal(get("labelled", "LCMS_Neg"), 22)
    expect_equal(get("labelled", "LCMS_Pos"), 23)
    expect_equal(get("normalisers", "LCMS_Pos"), 12)
    expect_equal(get("controls", "LCMS_Neg"), 10)
    expect_equal(get("scored_features", "LCMS_Neg"), 5)
    expect_equal(get("sd7_table_rows", "LCMS_Neg"), 28)
    expect_equal(get("gl8_cells_unequal", "LCMS_Neg"), 0)
    expect_equal(get("areas_input_sd7", "none"), 1)
    expect_equal(get("units", "none"), 3)
    expect_true(is.finite(get("delta", "LCMS_Pos")))
    expect_equal(nrow(res$features), 27L + 28L)
    expect_equal(names(res$features), c("assay", "feature_id"))
    for (f in c("prepare-counts.tsv", "colmap.tsv", "ruv-controls.txt", "unit-table.tsv")) {
        expect_true(file.exists(file.path(work_dir, f)))
    }
    expect_equal(length(readLines(file.path(work_dir, "ruv-controls.txt"))), 21L)
    written <- utils::read.delim(file.path(work_dir, "prepare-counts.tsv"))
    expect_equal(names(written), c("item", "assay", "value"))
    expect_equal(nrow(written), nrow(counts))
})

test_that("the deposit as the areas input keeps every block row; an unmatched row is UNANNOTATED", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    work_dir <- withr::local_tempdir()
    res <- prep$prepareInputs(
        data_dir, work_dir, datasets = "lipid_s0", areas_source = "deposit",
        unit_indices = list(lipid_s0 = 1L)
    )
    expect_equal(res$source, "deposit")
    expect_equal(nrow(res$features), 28L + 29L)
    u <- res$units[[1L]]
    neg <- utils::read.delim(u$files$assay1, check.names = FALSE, stringsAsFactors = FALSE,
                             colClasses = "character")
    expect_equal(sum(startsWith(neg$annotation, "UNANNOTATED_")), 1L)
    expect_equal(sum(startsWith(neg$annotation, "ITSD_")), 12L)
    inp <- prep$currentInputs()
    expect_equal(sum(inp$features$class == "unannotated"), 2L)
    expect_equal(sum(inp$features$class == "endogenous"), 10L)
    expect_equal(sum(inp$features$class == "standard"), 45L)
    cmp <- prep$compareCounts(res$counts)
    expect_equal(nrow(cmp), 14L)
    expect_true(all(c("value_expected", "value_observed", "equal") %in% names(cmp)))
})

test_that("a standard that the supplement lacks stops the preparation", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    path <- file.path(data_dir, prep$INPUT_DATASET, prep$INPUT_FILES[["lerner_sd7"]])
    sheets <- stats::setNames(
        lapply(prep$POL, \(p) {
            f <- sd7Frame(prep, p)
            f[f[[1L]] %in% prep$LBL_NAMES[[p]][[1L]], 1L] <- "renamed"
            names(f) <- paste0("V", seq_along(f))
            f
        }),
        prep$SD7_SHEETS[prep$POL]
    )
    writexl::write_xlsx(sheets, path, col_names = FALSE)
    expect_error(prep$prepareInputs(data_dir, withr::local_tempdir(), datasets = "lipid_s0",
                                    unit_indices = list(lipid_s0 = 1L)),
                 class = "k165_standards_unresolved")
})

test_that("a missing input stops the preparation", {
    prep <- loadPrep()
    expect_error(prep$prepareInputs(file.path(withr::local_tempdir(), "empty"),
                                    withr::local_tempdir()), class = "val_spec_invalid")
})

test_that("compareCounts reads the ticket's counts; the scored features depend on the input", {
    prep <- loadPrep()
    ok <- rbind(prep$EXPECTED_COUNTS, data.frame(
        item = c("scored_features", "scored_features", "areas_input_sd7"),
        assay = c("LCMS_Neg", "LCMS_Pos", "none"), value = c(187, 319, 1)
    ))
    cmp <- prep$compareCounts(ok)
    expect_true(all(cmp$equal))
    ok$value[ok$item == "areas_input_sd7"] <- 0
    expect_false(all(prep$compareCounts(ok)$equal))
})

# ---------------------------------------------------------------------------------------------
# Truth, keys, controls, the workflow call
# ---------------------------------------------------------------------------------------------

test_that("the truth is all null: standards excluded, every other feature expected 0", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    prep$prepareInputs(data_dir, withr::local_tempdir(), datasets = "lipid_s0",
                       unit_indices = list(lipid_s0 = 1L))
    truth <- prep$buildTruth(data_dir)
    expect_equal(names(truth), "null")
    t0 <- truth$null
    expect_equal(names(t0), c("key", "class", "expected", "truth_status", "reason"))
    expect_false(anyDuplicated(t0$key) > 0L)
    expect_true(all(grepl("^LCMS_(Neg|Pos):(neg|pos)_[0-9]+$", t0$key)))
    expect_equal(sum(t0$truth_status == "excluded"), 45L)
    expect_equal(unique(t0$reason[t0$truth_status == "excluded"]), "standard")
    expect_equal(t0$expected[t0$truth_status == "scored"], rep(0, 10L))
    expect_true(all(is.na(t0$expected[t0$truth_status == "excluded"])))
    expect_equal(sort(unique(t0$class)), c("endogenous", "standard"))
    skip_if_not_installed("msrval")
    blind <- msrval::valBlindTruth(t0[, c("key", "class", "expected", "truth_status")], 20261107L)
    expect_equal(sort(blind$class), sort(t0$class))
})

test_that("featureKey maps an id to its assay key, after name cleaning, or reports it", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    prep$prepareInputs(data_dir, withr::local_tempdir(), datasets = "lipid_s0",
                       areas_source = "deposit", unit_indices = list(lipid_s0 = 1L))
    f <- prep$currentInputs()$features
    id <- f$feature_id[f$assay == "LCMS_Pos"][[2L]]
    got <- prep$featureKey(c(id, "no_such_feature"), NA_character_)
    expect_equal(got$key[[1L]], paste0("LCMS_Pos:", id))
    expect_equal(got$status, c("ok", "unmapped"))
    expect_equal(got$key[[2L]], "no_such_feature")
    clean <- janitor::make_clean_names(id, allow_dupes = TRUE)
    expect_false(identical(clean, id))
    cleaned <- prep$featureKey(clean, "ruv_legacy")
    expect_equal(cleaned$status, "ok")
    expect_equal(cleaned$key, paste0("LCMS_Pos:", id))
    expect_equal(nrow(prep$featureKey(character(), NA_character_)), 0L)
})

test_that("suppliedControls finds the LBL_ rows of a pre-RUV state and names those it lacks", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    prep$prepareInputs(data_dir, withr::local_tempdir(), datasets = "lipid_s0",
                       unit_indices = list(lipid_s0 = 1L))
    f <- prep$currentInputs()$features
    state <- f$feature_id
    all <- prep$suppliedControls(state)
    expect_equal(all$n_expected, 21L)
    expect_equal(all$n_matched, 21L)
    expect_equal(all$share_matched, 1)
    expect_setequal(all$controls, f$feature_id[f$role == "lbl"])
    gone <- f$feature_id[f$role == "lbl"][1:2]
    some <- prep$suppliedControls(setdiff(state, gone))
    expect_equal(some$n_matched, 19L)
    expect_equal(sum(!some$table$found), 2L)
    expect_equal(unique(some$table$reason[!some$table$found]), "not in the pre-RUV state")
    by_name <- prep$suppliedControls(f$annotation)
    expect_equal(by_name$n_matched, 21L)
})

test_that("workflowCall gives the files, the design and the import settings of a unit", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    res <- prep$prepareInputs(data_dir, withr::local_tempdir(), datasets = "lipid_s3",
                              unit_indices = list(lipid_s3 = 1L))
    call <- prep$workflowCall(res$units[[1L]])
    expect_equal(call$script_args$route, "lipid_canonical")
    expect_equal(call$script_args$import_tool, "custom")
    expect_equal(call$script_args$assays, c("LCMS_Neg", "LCMS_Pos"))
    expect_equal(call$script_args$contrasts, list(c("B", "A")))
    expect_equal(names(call$script_args$import_values), names(prep$IMPORT_VALUES))
    expect_equal(call$script_args$import_values[["import-is_pattern"]], "^ITSD_")
    expect_equal(names(call$files), c("assay1", "assay2"))
    expect_true(all(file.exists(unlist(call$files))))
    expect_equal(names(call$design), c("sample", "group"))
    expect_equal(names(call$forced_inputs), "lipid_id_col_custom")
    expect_equal(call$forced_inputs[["lipid_id_col_custom"]], "feature_id")
    expect_false("import-metabolite_id_col_custom" %in% names(call$script_args$import_values))
})
