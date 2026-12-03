# KIT-163 ticket tests of prepare.R (ticket sections 4.3, 5.2, 5.10; KIT-297 3.2 to 3.4). Synthetic
# fixtures only: no deposited file is read. Run by `val-tests.R --ticket <dir>` from the ticket
# folder; fails when prepare.R does not exist. Batch and gene names are those of the ticket text;
# every count and value is made up.

loadPrep <- function() {
    path <- normalizePath(file.path("..", "prepare.R"), mustWork = TRUE)
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    env
}

makeTarGz <- function(dir, name, path) {
    withr::with_dir(dir, utils::tar(path, files = name, compression = "gzip", tar = "internal"))
}

# The 21 batch names of v0.2.4's quality table (7 polyA, 14 RiboZero).
SYN_BATCHES <- c(
    "P_BGI_L3_B1", "P_BGI_L6_B1", "P_ILM_L1_B1", "P_ILM_L2_B1", "P_ILM_L5_B1", "P_ILM_L6_B1",
    "P_ILM_L8_B1", "R_BGI_L3_B1", "R_BGI_L6_B1", "R_BGI_L7_B1", "R_ILM_L1_B1", "R_ILM_L2_B1",
    "R_ILM_L2_B2", "R_ILM_L4_B1", "R_ILM_L4_B2", "R_ILM_L4_B3", "R_ILM_L5_B1", "R_ILM_L5_B2",
    "R_ILM_L5_B3", "R_ILM_L6_B1", "R_ILM_L8_B1"
)

synLibraries <- function(batches = SYN_BATCHES) {
    grid <- expand.grid(rep = 1:3, donor = c("D5", "D6", "F7", "M8"), batch = batches,
                        stringsAsFactors = FALSE)
    sprintf("%s_%s_%d", grid$batch, grid$donor, grid$rep)
}

# A Quartet fixture: counts csv (quoted header, empty first field), the v0.2.4 reference tables.
writeQuartet <- function(data_dir, ids = sprintf("ENSG%011d", 1:5)) {
    q_dir <- file.path(data_dir, "transcriptomics_quartet")
    ref_dir <- file.path(q_dir, "quartet-rseqc-report_v0.2.4")
    dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)
    libs <- synLibraries()
    body <- vapply(seq_along(ids), \(i) {
        paste0('"', ids[[i]], '",', paste(((i + seq_along(libs)) %% 7L) + 1L, collapse = ","))
    }, character(1L))
    writeLines(c(paste0('"",', paste0('"', libs, '"', collapse = ",")), body),
               file.path(q_dir, "OMIX002254-01.csv"))
    writeLines(c("batch,SNR,RC,total_score,MCC_of_refDEG,Quality",
                 sprintf("%s,10,0.9,5,0.6,%s", SYN_BATCHES,
                         ifelse(seq_along(SYN_BATCHES) %% 2L == 0L, "High quality", "Low quality"))),
               file.path(ref_dir, "ref_data_qc_value.csv"))
    invisible(libs)
}

test_that("Quartet library names parse and a wrong design is refused", {
    env <- loadPrep()
    parsed <- env$parseQuartetLibraries(synLibraries())
    expect_equal(nrow(parsed), 252L)
    expect_equal(length(unique(parsed$batch)), 21L)
    expect_equal(parsed$protocol[parsed$library == "R_ILM_L4_B2_F7_3"], "R")
    expect_equal(parsed$lab[parsed$library == "R_ILM_L4_B2_F7_3"], 4L)
    expect_equal(parsed$time[parsed$library == "R_ILM_L4_B2_F7_3"], 2L)
    expect_error(env$parseQuartetLibraries(c(synLibraries(), "X_1")), class = "val_spec_invalid")
    expect_error(env$parseQuartetLibraries(synLibraries()[-1L]), class = "val_spec_invalid")
    expect_error(env$parseQuartetLibraries(rep(synLibraries()[[1L]], 2L)), class = "val_spec_invalid")
})

test_that("pair classes follow the names and the first pair of each class is the lexicographic one", {
    env <- loadPrep()
    expect_equal(env$quartetPairClass("P_ILM_L1_B1", "R_ILM_L1_B1"), "cross_protocol")
    expect_equal(env$quartetPairClass("P_BGI_L3_B1", "P_ILM_L1_B1"), "cross_platform")
    expect_equal(env$quartetPairClass("P_ILM_L1_B1", "P_ILM_L2_B1"), "cross_laboratory")
    expect_equal(env$quartetPairClass("R_ILM_L2_B1", "R_ILM_L2_B2"), "cross_time")
    pairs <- env$quartetPairs(SYN_BATCHES)
    expect_equal(pairs$class, c("cross_time", "cross_laboratory", "cross_platform", "cross_protocol"))
    expect_equal(pairs$a, c("R_ILM_L2_B1", "P_BGI_L3_B1", "P_BGI_L3_B1", "P_BGI_L3_B1"))
    expect_equal(pairs$b, c("R_ILM_L2_B2", "P_BGI_L6_B1", "P_ILM_L1_B1", "R_BGI_L3_B1"))
    # a class with no pair is refused: four batches that differ only in protocol
    expect_error(env$quartetPairs(c("P_ILM_L1_B1", "R_ILM_L1_B1")), class = "val_spec_invalid")
})

test_that("the Quartet units: 21 batch units, one balanced unit, 12 pair units; counts as written", {
    env <- loadPrep()
    data_dir <- withr::local_tempdir()
    work_dir <- withr::local_tempdir()
    writeQuartet(data_dir)
    prep <- env$prepareInputs(data_dir, work_dir,
                              datasets = c("quartet_batch", "quartet_bal", "quartet_pairs"))
    expect_equal(length(prep$units), 21L + 1L + 12L)
    batch_unit <- prep$units[["qbatch-P_ILM_L1_B1"]]
    expect_equal(nrow(batch_unit$design), 6L)
    expect_equal(sort(unique(batch_unit$design$group)), c("D5", "D6"))
    expect_equal(batch_unit$contrasts, "D5-D6")
    expect_equal(batch_unit$import_tool, "trx_counts")
    expect_equal(nrow(prep$units[["qbal"]]$design), 126L)
    pair_unit <- prep$units[["qpair-cross_time-D5"]]
    expect_equal(sort(pair_unit$design$sample), sort(c(
        sprintf("R_ILM_L2_B1_D6_%d", 1:3), sprintf("R_ILM_L2_B2_D5_%d", 1:3)
    )))
    expect_equal(pair_unit$contrasts, "D5-D6")
    written <- utils::read.delim(batch_unit$files$counts, check.names = FALSE)
    expect_equal(names(written), c("GeneID", "GeneName", batch_unit$design$sample))
    expect_equal(nrow(written), 5L)
    # values equal the fixture's: gene i, library j holds ((i + j) %% 7) + 1
    libs <- synLibraries()
    first <- batch_unit$design$sample[[1L]]
    expect_equal(written[[first]], ((1:5 + match(first, libs)) %% 7L) + 1L)
    counts <- stats::setNames(prep$counts$value, prep$counts$item)
    expect_equal(unname(counts[["quartet_rows"]]), 5)
    expect_equal(unname(counts[["quartet_libraries"]]), 252)
    expect_equal(unname(counts[["quartet_rows_ercc_named"]]), 0)
    expect_equal(unname(counts[["quartet_rows_five_digit"]]), 0)
    expect_true(file.exists(file.path(work_dir, "prepare-counts.tsv")))
    # ten of the 21 batches are labelled "High quality" in the fixture, six libraries each
    expect_equal(sum(prep$units[["qbal"]]$design$reference_batch), 60L)
})

test_that("ERCC rows of a count table are counted and become the supplied controls", {
    env <- loadPrep()
    data_dir <- withr::local_tempdir()
    work_dir <- withr::local_tempdir()
    writeQuartet(data_dir, ids = c("ENSG00000000001", "ERCC-00002", "ENSG00000000003"))
    prep <- env$prepareInputs(data_dir, work_dir, datasets = "quartet_batch")
    counts <- stats::setNames(prep$counts$value, prep$counts$item)
    expect_equal(unname(counts[["quartet_rows_ercc_named"]]), 1)
    expect_equal(unname(counts[["quartet_rows_not_ensembl"]]), 1)
    unit <- prep$units[[1L]]
    controls <- env$suppliedControls(c("ENSG00000000001", "ERCC-00002"), unit)
    expect_true(controls$applicable)
    expect_equal(controls$controls, "ERCC-00002")
    expect_equal(controls$n_matched, 1L)
    # no ERCC rows: not applicable, nothing forced
    none <- env$suppliedControls("ENSG00000000001", list(dataset = "quartet_bal", ercc_ids = character()))
    expect_false(none$applicable)
    expect_equal(length(none$controls), 0L)
    # SEQC: the ExFold table is not an input
    seqc <- env$suppliedControls("1", list(dataset = "seqc", ercc_ids = "ERCC-00002"))
    expect_false(seqc$applicable)
})

test_that("a repeated or empty Quartet gene id is refused", {
    env <- loadPrep()
    data_dir <- withr::local_tempdir()
    writeQuartet(data_dir, ids = c("ENSG00000000001", "ENSG00000000001"))
    expect_error(env$prepareInputs(data_dir, withr::local_tempdir(), datasets = "quartet_batch"),
                 class = "k163_input_unparseable")
})

test_that("the Quartet reference: R+ with direction, Rr not null, conflicting and missing excluded", {
    env <- loadPrep()
    ref <- data.frame(
        gene = c("g1", "g2", "g3", "g1", "g2", "g4"),
        compare = c("D5/D6", "D5/D6", "D5/D6", "F7/D6", "F7/D6", "M8/D6"),
        medianP = 0.01, meanlogFC = c(1.2, 0.3, 0.9, -1.4, 0.1, 2),
        DEGtype = c("up", "non-DEG", "conflicting", "down", "non-DEG", "up"),
        stringsAsFactors = FALSE
    )
    tables <- env$quartetTruthTables(ref, c("g1", "g2", "g3", "g5"))
    expect_equal(names(tables), c("D5-D6", "F7-D6", "M8-D6"))
    d5 <- tables[["D5-D6"]]
    expect_equal(d5$class[d5$key == "g1"], "changed")
    expect_equal(d5$direction[d5$key == "g1"], "up")
    expect_equal(d5$expected[d5$key == "g1"], 1.2)
    expect_equal(d5$class[d5$key == "g2"], "reference_negative")
    expect_equal(d5$truth_status[d5$key == "g2"], "scored")
    expect_equal(d5$truth_status[d5$key == "g3"], "excluded")
    expect_equal(d5$reason[d5$key == "g3"], "conflicting reference calls")
    expect_equal(d5$truth_status[d5$key == "g5"], "excluded")
    expect_equal(d5$reason[d5$key == "g5"], "no reference value")
    f7 <- tables[["F7-D6"]]
    expect_equal(f7$direction[f7$key == "g1"], "down")
    # a reference gene absent from the counts stays in the table
    expect_true("g4" %in% tables[["M8-D6"]]$key)
    bad <- ref
    bad$DEGtype[[1L]] <- "sideways"
    expect_error(env$quartetTruthTables(bad, "g1"), class = "k163_input_unparseable")
})

# ---- SEQC ----------------------------------------------------------------------------------------

synSeqcSite <- function(libs = 1:5) {
    grid <- expand.grid(lane = c("L01", "L02"), lib = libs, sample = c("A", "B", "C", "D"),
                        stringsAsFactors = FALSE)
    cols <- sprintf("%s_%d_%s_FCX", grid$sample, grid$lib, grid$lane)
    tab <- data.frame(
        EntrezID = c("1", "2", NA, "4"), Symbol = c("G1", "G2", "ERCC-00002", "G4"),
        Length = c(1000, 2000, 500, 700), ERCC = c(0, 0, 1, 0), stringsAsFactors = FALSE
    )
    for (j in seq_along(cols)) {
        tab[[cols[[j]]]] <- c(10L, 20L, 5L, 7L) + j
    }
    tab
}

test_that("a SEQC site table parses and its unit sums lanes through tech_rep_group", {
    env <- loadPrep()
    parsed <- env$parseSeqcSite(synSeqcSite(), "AGR")
    expect_equal(parsed$ids, c("1", "2", "ERCC-00002", "4"))
    expect_equal(parsed$ercc_flag, c(FALSE, FALSE, TRUE, FALSE))
    expect_equal(nrow(parsed$columns), 40L)
    work_dir <- withr::local_tempdir()
    unit <- env$seqcSiteUnit("AGR", parsed, work_dir)
    expect_equal(nrow(unit$design), 32L)
    expect_false(any(unit$design$library == 5L))
    expect_equal(unit$design$tech_rep_group[unit$design$sample == "A_1_L02_FCX"], "AGR_A_1")
    expect_equal(length(unique(unit$design$tech_rep_group)), 16L)
    expect_equal(unit$contrasts, c("A-B", "A-C", "C-D", "D-B"))
    expect_equal(unit$ercc_ids, "ERCC-00002")
    record <- env$seqcSiteRecord("AGR", parsed)
    expect_equal(unname(record[["seqc_AGR_rows"]]), 4)
    expect_equal(unname(record[["seqc_AGR_rows_ercc_flag"]]), 1)
    expect_equal(unname(record[["seqc_AGR_libraries_1to4"]]), 16)
    expect_equal(unname(record[["seqc_AGR_columns_library5_up"]]), 8)
    call <- env$workflowCall(unit)
    expect_equal(names(call$design), c("sample", "group", "tech_rep_group"))
    expect_equal(names(call$files), "counts")
    expect_equal(call$script_args$route, "trx_screen")
    # a site with a missing library is refused
    expect_error(
        env$seqcSiteUnit("AGR", env$parseSeqcSite(synSeqcSite(libs = 1:3), "AGR"), work_dir),
        class = "k163_input_unparseable"
    )
})

test_that("TaqMan truth: present in 3 of 4, shared ids excluded, sign reversed for cycle numbers", {
    env <- loadPrep()
    mk <- \(a, b) {
        v <- matrix(NA_real_, 1L, 16L,
                    dimnames = list(NULL, paste0(rep(c("A", "B", "C", "D"), each = 4L), 1:4)))
        v[, paste0("A", 1:4)] <- 2^a
        v[, paste0("B", 1:4)] <- 2^b
        v[, paste0("C", 1:4)] <- 2
        v[, paste0("D", 1:4)] <- 2
        v
    }
    values <- rbind(mk(3, 1), mk(2, 2), mk(1, 3), mk(5, 5), mk(0, 0))
    calls <- matrix("P", 5L, 16L, dimnames = list(NULL, paste0(colnames(values), "_call")))
    calls[4L, c("A1_call", "A2_call")] <- "A"
    tab <- data.frame(Entrez = c("1", "2", "3", "4", "2"), Symbol = letters[1:5],
                      as.data.frame(values), as.data.frame(calls), stringsAsFactors = FALSE)
    res <- env$taqmanTruth(tab, "expression")
    expect_equal(res$table$key, c("1", "3"))
    expect_equal(res$table$expected, c(2, -2))
    expect_equal(res$table$class, c("changed", "changed"))
    expect_equal(unname(res$record[["seqc_taqman_kept"]]), 2)
    expect_equal(unname(res$record[["seqc_taqman_shared_id_excluded"]]), 2)
    expect_equal(env$taqmanTruth(tab, "cycle")$table$expected, c(-2, 2))
    expect_error(env$taqmanTruth(tab[, 1:10], "expression"), class = "k163_input_unparseable")
    # the deposited layout: A1_value ... D4_value and A1_detection ... D4_detection (levels A, P), factors for the call columns
    tab2 <- tab
    names(tab2) <- sub("_call$", "_detection", sub("^([A-D][1-4])$", "\\1_value", names(tab2)))
    tab2[, grep("_detection$", names(tab2))] <- lapply(tab2[, grep("_detection$", names(tab2))], factor)
    expect_equal(env$taqmanTruth(tab2, "expression")$table$expected, c(2, -2))
})

test_that("qPCR classes: changed above 1 and near-equal below 0.2, each centred; grey counted", {
    env <- loadPrep()
    classes <- env$qpcrClasses(c(-2, 0, 2, 0.1, 0.5))
    expect_equal(classes$centred, c(-2.1, -0.1, 1.9, 0, 0.4))
    expect_equal(classes$class, c("changed", "near_equal", "changed", "near_equal", "grey"))
    expect_equal(classes$truth_status, c("scored", "scored", "scored", "scored", "grey"))
})

test_that("PrimePCR truth: Cq below 35 in A and B, t = Cq_B - Cq_A", {
    env <- loadPrep()
    path <- withr::local_tempfile(fileext = ".txt.gz")
    con <- gzfile(path, "w")
    writeLines(c(
        paste("EntrezID", "SEQC_RTPCR_A", "SEQC_RTPCR_B", "SEQC_RTPCR_C", "SEQC_RTPCR_D", sep = "\t"),
        paste("1", 20, 22, 21, 21, sep = "\t"),
        paste("2", 36, 22, 21, 21, sep = "\t"),
        paste("3", 25, 23, 24, 24, sep = "\t")
    ), con)
    close(con)
    res <- env$primepcrTruth(path)
    expect_equal(res$table$key, c("1", "3"))
    expect_equal(res$table$expected, c(2, -2))
    expect_equal(unname(res$record[["seqc_primepcr_kept"]]), 2)
})

test_that("seqc objects are read from a tarball without installing it", {
    env <- loadPrep()
    data_dir <- withr::local_tempdir()
    src <- withr::local_tempdir()
    dir.create(file.path(src, "seqc", "data"), recursive = TRUE)
    for (site in env$SEQC_SITES) {
        obj <- synSeqcSite()
        assign(paste0("ILM_refseq_gene_", site), obj)
        save(list = paste0("ILM_refseq_gene_", site),
             file = file.path(src, "seqc", "data", paste0("ILM_refseq_gene_", site, ".rda")))
    }
    taqman <- data.frame(x = 1)
    save(taqman, file = file.path(src, "seqc", "data", "taqman.rda"))
    dir.create(file.path(data_dir, "transcriptomics_seqc"))
    makeTarGz(src, "seqc", file.path(data_dir, "transcriptomics_seqc", "seqc_1.46.0.tar.gz"))
    work_dir <- withr::local_tempdir()
    prep <- env$prepareInputs(data_dir, work_dir, datasets = "seqc")
    expect_equal(names(prep$units), paste0("seqc-", env$SEQC_SITES))
    counts <- stats::setNames(prep$counts$value, prep$counts$item)
    expect_equal(unname(counts[["seqc_NVS_rows_ercc_flag"]]), 1)
    expect_equal(unname(counts[["seqc_exfold_table_present"]]), 0)
    # an archive without the objects is refused
    env2 <- loadPrep()
    other <- withr::local_tempdir()
    dir.create(file.path(other, "seqc", "data"), recursive = TRUE)
    junk <- 1
    save(junk, file = file.path(other, "seqc", "data", "junk.rda"))
    data_dir2 <- withr::local_tempdir()
    dir.create(file.path(data_dir2, "transcriptomics_seqc"))
    makeTarGz(other, "seqc", file.path(data_dir2, "transcriptomics_seqc", "seqc_1.46.0.tar.gz"))
    expect_error(env2$readSeqcObjects(data_dir2), class = "k163_input_unparseable")
})

# ---- Schurch -------------------------------------------------------------------------------------

writeSchurch <- function(data_dir) {
    s_dir <- file.path(data_dir, "transcriptomics_schurch")
    dir.create(s_dir, recursive = TRUE)
    genes <- c("YAL001C", "YAL002W", "YOR290C", "ERCC-00002", "no_feature", "ambiguous",
               "too_low_aQual", "not_aligned", "alignment_not_unique")
    for (strain in c("WT", "Snf2")) {
        src <- withr::local_tempdir(.local_envir = parent.frame())
        dir.create(file.path(src, strain))
        for (r in 1:48) {
            body <- data.frame(gene = genes, count = (seq_along(genes) * r) %% 11L + 1L)
            utils::write.table(
                body, file.path(src, strain, sprintf("%s_rep%02d_MID1_tophat2.0.5.bam.gbgout", strain, r)),
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
            )
        }
        makeTarGz(src, strain, file.path(s_dir, paste0(strain, "_countdata.tar.gz")))
    }
    writeLines(c(sprintf("WT_rep%02d_MID1_tophat2.0.5.bam.gbgout", c(1, 5, 9, 13, 17, 21)),
                 sprintf("Snf2_rep%02d_MID1_tophat2.0.5.bam.gbgout", c(2, 6, 10, 14))),
               file.path(s_dir, "exclude.lst"))
}

test_that("Schurch: summary rows dropped, exclusion applied, 42 and 44 kept, ERCC rows counted", {
    env <- loadPrep()
    data_dir <- withr::local_tempdir()
    writeSchurch(data_dir)
    s <- env$readSchurch(data_dir)
    expect_equal(dim(s$counts), c(4L, 86L))
    expect_equal(length(s$wt), 42L)
    expect_equal(length(s$snf2), 44L)
    expect_false("WT_rep01" %in% colnames(s$counts))
    expect_false("Snf2_rep14" %in% colnames(s$counts))
    expect_equal(unname(s$record[["schurch_summary_rows_dropped"]]), 5)
    expect_equal(unname(s$record[["schurch_rows_ercc_named"]]), 1)
    expect_equal(unname(s$record[["schurch_cells_not_whole"]]), 0)
    # an exclusion list that does not leave 42 and 44 is refused
    writeLines("WT_rep01_x", file.path(data_dir, "transcriptomics_schurch", "exclude.lst"))
    expect_error(env$readSchurch(data_dir), class = "val_spec_invalid")
})

test_that("the draw seeds are 1630000 + 1000 n + d and a draw is reproducible and in range", {
    env <- loadPrep()
    expect_equal(env$schurchSeed(6L, 3L), 1636003L)
    expect_equal(env$schurchSeed(3L, 100L), 1633100L)
    wt <- sprintf("WT_rep%02d", 1:42)
    snf2 <- sprintf("Snf2_rep%02d", 1:44)
    a <- env$schurchDraw(wt, snf2, 6L, 1L)
    b <- env$schurchDraw(wt, snf2, 6L, 1L)
    expect_identical(a, b)
    expect_equal(lengths(a), c(WT = 6L, Snf2 = 6L))
    expect_true(all(a$WT %in% wt) && all(a$Snf2 %in% snf2))
    expect_false(identical(a, env$schurchDraw(wt, snf2, 6L, 2L)))
    expect_identical(a$WT, wt[wt %in% a$WT])
})

test_that("the Schurch units: one full unit of 86 libraries and ten 6-against-6 draws", {
    env <- loadPrep()
    data_dir <- withr::local_tempdir()
    writeSchurch(data_dir)
    prep <- env$prepareInputs(data_dir, withr::local_tempdir(), datasets = c("schurch_full", "schurch_n6"))
    expect_equal(names(prep$units), c("schurch-full", sprintf("schurch-n6-d%d", 1:10)))
    expect_equal(nrow(prep$units[["schurch-full"]]$design), 86L)
    d1 <- prep$units[["schurch-n6-d1"]]
    expect_equal(nrow(d1$design), 12L)
    expect_equal(sum(d1$design$group == "WT"), 6L)
    expect_equal(sum(d1$design$group == "Snf2"), 6L)
    expect_equal(d1$seed, 1636001L)
    expect_equal(d1$contrasts, "Snf2-WT")
    expect_equal(d1$contrast_pairs, list(c("Snf2", "WT")))
    expect_true(file.exists(d1$all_counts_path))
    expect_equal(d1$ercc_ids, "ERCC-00002")
})

test_that("tool states and the two-of-three gold standard follow the declared rules", {
    env <- loadPrep()
    expect_equal(
        env$toolState(c(0.01, 0.2, NA, 0.01, 0.01), c(1, 1, 1, NA, -1)),
        c("up", "none", "missing", "undirected", "down")
    )
    states <- data.frame(
        a = c("up", "up", "none", "none", "down", "up", "up", "up"),
        b = c("up", "none", "none", "none", "down", "down", "up", "down"),
        c = c("none", "none", "none", "missing", "down", "none", "undirected", "down"),
        stringsAsFactors = FALSE
    )
    gs <- env$goldStandardFromStates(states)
    expect_equal(gs$class, c("changed", NA, "null", NA, "changed", NA, NA, NA))
    expect_equal(gs$direction, c("up", NA, NA, NA, "down", NA, NA, NA))
    expect_equal(gs$truth_status, c("scored", "grey", "scored", "grey", "scored", "grey", "grey", "grey"))
})

test_that("a published file's sign is fixed by YOR290C, else by its script", {
    env <- loadPrep()
    mk <- \(v) data.frame(GeneID = c("YAL001C", "YOR290C"), log2foldchange = c(1, v))
    expect_equal(env$publishedSign(mk(-2.5), "gs_limma"), list(sign = 1, source = "YOR290C"))
    expect_equal(env$publishedSign(mk(3), "gs_edgerglm"), list(sign = -1, source = "YOR290C"))
    expect_equal(env$publishedSign(mk(0), "gs_limma"), list(sign = -1, source = "script"))
    expect_equal(env$publishedSign(mk(0)[1L, ], "gs_deseq2"), list(sign = 1, source = "script"))
})

test_that("the hold-out gold standard calls a very large fold change and returns its columns", {
    skip_if_not_installed("edgeR")
    skip_if_not_installed("DESeq2")
    skip_if_not_installed("limma")
    env <- loadPrep()
    wt <- sprintf("WT_rep%02d", 1:14)
    snf2 <- sprintf("Snf2_rep%02d", 1:14)
    genes <- sprintf("G%03d", 1:300)
    counts <- withr::with_seed(7L, {
        mu <- matrix(200, 300L, 28L, dimnames = list(genes, c(wt, snf2)))
        mu[1L, snf2] <- 200 * 64
        matrix(stats::rnbinom(length(mu), mu = mu, size = 30), 300L, 28L, dimnames = dimnames(mu))
    })
    path <- withr::local_tempfile(fileext = ".tsv")
    utils::write.table(cbind(GeneID = genes, as.data.frame(counts, check.names = FALSE)), path,
                       sep = "\t", quote = FALSE, row.names = FALSE)
    unit <- list(all_counts_path = path, design = data.frame(sample = c(wt[1:3], snf2[1:3])))
    gs <- env$gsHoldout(unit)
    expect_equal(names(gs), c("key", "class", "expected", "direction", "truth_status", "reason"))
    expect_equal(gs$class[gs$key == "G001"], "changed")
    expect_equal(gs$direction[gs$key == "G001"], "up")
    expect_true(all(gs$key %in% genes))
})
