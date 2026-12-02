# KIT-168 ticket tests of prepare.R (ticket V5 and section 12: `prepareInputs`, `buildTruth`,
# `featureKey`, and the preparation's own refusals). Synthetic fixtures only: no deposited file is
# read. Run by `val-tests.R --ticket <dir>` from the ticket folder; fails when prepare.R does not
# exist. The fixtures need SummarizedExperiment and GenomicRanges (suggests-only in the lockfile);
# a test skips when they are not installed.

loadPrep <- function() {
    path <- normalizePath(file.path("..", "prepare.R"), mustWork = TRUE)
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    env
}

needBioc <- function() {
    for (pkg in c("SummarizedExperiment", "GenomicRanges", "IRanges", "S4Vectors")) {
        testthat::skip_if_not_installed(pkg)
    }
}

SYN_SYMBOLS <- c("FKBP5", "TSC22D3", "PER1", "KLF15", "ZBTB16", "DUSP1", "OTHER1", "OTHER2")
SYN_RUNS <- sprintf("SRR10395%02d", c(8, 9, 12, 13, 16, 17, 20, 21))

# A synthetic airway object: eight genes with the declared symbols, eight samples (four cell lines
# x untreated and dexamethasone), exons per gene as a GRangesList whose first two exons overlap, so
# that the union (14 + 20 + i bases for gene i) differs from the sum (10 + 10 + 20 + i).
makeAirway <- function(symbols = SYN_SYMBOLS, dex = rep(c("untrt", "trt"), 4),
                       cell = rep(c("N1", "N2", "N3", "N4"), each = 2), counts = NULL,
                       ids = NULL, rd_column = "symbol") {
    n <- length(symbols)
    ids <- ids %||% sprintf("ENSG%011d", seq_len(n))
    exons <- lapply(seq_len(n), \(i) {
        GenomicRanges::GRanges(
            "1", IRanges::IRanges(start = c(1L, 5L, 100L), width = c(10L, 10L, 20L + i)),
            strand = "+"
        )
    })
    grl <- GenomicRanges::GRangesList(exons)
    names(grl) <- ids
    md <- S4Vectors::DataFrame(gene_id = ids)
    md[[rd_column]] <- symbols
    S4Vectors::mcols(grl) <- md
    if (is.null(counts)) {
        counts <- matrix(
            as.integer(seq_len(n * 8L) %% 23L) + 1L, nrow = n, ncol = 8L,
            dimnames = list(ids, SYN_RUNS)
        )
    }
    cd <- S4Vectors::DataFrame(
        Run = SYN_RUNS, cell = cell, dex = factor(dex, levels = c("untrt", "trt")),
        row.names = SYN_RUNS
    )
    SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = counts), rowRanges = grl, colData = cd
    )
}

# A data directory in the layout of the harness: the member extracted under
# <data_dir>/airway/airway_data-members/<member>.
makeDataDir <- function(prep, se = makeAirway()) {
    data_dir <- withr::local_tempdir(.local_envir = parent.frame())
    member <- file.path(data_dir, prep$INPUT_DATASET, paste0(prep$INPUT_ROLE, "-members"),
                        prep$INPUT_MEMBER)
    dir.create(dirname(member), recursive = TRUE)
    env <- new.env()
    assign(prep$OBJECT_NAME, se, envir = env)
    save(list = prep$OBJECT_NAME, envir = env, file = member)
    data_dir
}

test_that("the exported length is the bases in the union of each gene's exons", {
    needBioc()
    prep <- loadPrep()
    len <- prep$geneLengths(makeAirway())
    expect_equal(unname(len), 34 + seq_len(8L))
    expect_equal(names(len), sprintf("ENSG%011d", 1:8))
})

test_that("a rowRanges that is not a GRangesList is refused", {
    needBioc()
    prep <- loadPrep()
    se <- makeAirway()
    flat <- GenomicRanges::GRanges("1", IRanges::IRanges(1L, width = 10L))[rep(1L, 8L)]
    SummarizedExperiment::rowRanges(se) <- flat
    expect_error(prep$geneLengths(se), class = "val_spec_invalid")
})

test_that("featureKey removes a version, maps an empty identifier to unmapped, ignores the arm", {
    prep <- loadPrep()
    fk <- prep$featureKey(c("ENSG00000096060.12", "ENSG00000096060", "", NA), arm = NA)
    expect_equal(fk$key[1:3], c("ENSG00000096060", "ENSG00000096060", ""))
    expect_equal(fk$status, c("ok", "ok", "unmapped", "unmapped"))
    expect_true(all(is.na(fk$reason[1:2])))
    same <- prep$featureKey(c("ENSG00000096060.12", "X"), arm = "baseline-none")
    arm <- prep$featureKey(c("ENSG00000096060.12", "X"), arm = "auto")
    expect_equal(same, arm)
    expect_equal(nrow(prep$featureKey(character(), NA)), 0L)
})

test_that("the design is four cell lines x two groups, replicate by order, labels without hyphen", {
    needBioc()
    prep <- loadPrep()
    d <- prep$designFromColData(SummarizedExperiment::colData(makeAirway()))
    expect_equal(d$sample, SYN_RUNS)
    expect_equal(d$group, rep(c("untrt", "dex"), 4))
    expect_equal(d$replicate, rep(1:4, each = 2))
    expect_equal(d$cell, rep(c("N1", "N2", "N3", "N4"), each = 2))
    expect_false(any(grepl("-", d$group, fixed = TRUE)))
    expect_equal(prep$contrastPairs(prep$CONTRAST), list(c("dex", "untrt")))
})

test_that("a design that is not the eight-sample paired layout is refused", {
    needBioc()
    prep <- loadPrep()
    cd <- \(se) SummarizedExperiment::colData(se)
    three <- makeAirway(dex = c(rep("untrt", 2), rep("trt", 2), rep("untrt", 2), "trt", "trt"))
    expect_error(prep$designFromColData(cd(three)), class = "val_spec_invalid")
    one_level <- makeAirway(dex = rep("untrt", 8))
    expect_error(prep$designFromColData(cd(one_level)), class = "val_spec_invalid")
    five_cells <- makeAirway(cell = c("N1", "N1", "N2", "N2", "N3", "N3", "N4", "N5"))
    expect_error(prep$designFromColData(cd(five_cells)), class = "val_spec_invalid")
    short <- SummarizedExperiment::colData(makeAirway())[1:6, ]
    expect_error(prep$designFromColData(short), class = "val_spec_invalid")
})

test_that("counts must be whole, finite and non-negative with unique identifiers", {
    needBioc()
    prep <- loadPrep()
    ok <- prep$extractCounts(makeAirway())
    expect_type(ok, "integer")
    expect_equal(dim(ok), c(8L, 8L))
    ids <- sprintf("ENSG%011d", 1:8)
    bad <- \(f) {
        m <- matrix(2, nrow = 8L, ncol = 8L, dimnames = list(ids, SYN_RUNS))
        m <- f(m)
        prep$extractCounts(makeAirway(counts = m))
    }
    expect_error(bad(\(m) `[<-`(m, 1, 1, 1.5)), class = "val_spec_invalid")
    expect_error(bad(\(m) `[<-`(m, 1, 1, -1)), class = "val_spec_invalid")
    expect_error(bad(\(m) `[<-`(m, 1, 1, NA)), class = "val_spec_invalid")
    dup <- makeAirway(ids = c(sprintf("ENSG%011d.1", 1:7), "ENSG00000000001.2"))
    expect_error(prep$extractCounts(dup), class = "val_spec_invalid")
})

test_that("prepareInputs writes the integer count table, lengths, design and one unit", {
    needBioc()
    prep <- loadPrep()
    se <- makeAirway()
    data_dir <- makeDataDir(prep, se)
    work_dir <- withr::local_tempdir()
    res <- prep$prepareInputs(data_dir, work_dir)
    expect_equal(names(res$units), "airway-full")
    unit <- res$units[["airway-full"]]
    counts <- utils::read.delim(unit$files$counts, check.names = FALSE, stringsAsFactors = FALSE)
    ids <- sprintf("ENSG%011d", 1:8)
    expect_equal(names(counts), c("GeneID", "GeneName", SYN_RUNS))
    expect_equal(counts$GeneID, ids)
    expect_equal(counts$GeneName, counts$GeneID)
    expect_false("Length" %in% names(counts))
    expected <- SummarizedExperiment::assay(se, "counts")
    expect_equal(unname(as.matrix(counts[, SYN_RUNS])), unname(expected))
    expect_true(all(vapply(counts[, SYN_RUNS], is.integer, logical(1))))
    lens <- utils::read.delim(unit$files$lengths, stringsAsFactors = FALSE)
    expect_equal(names(lens), c("GeneID", "length", "length_source"))
    expect_equal(lens$length, 34 + 1:8)
    expect_true(all(lens$length_source == "airway_rowRanges_union_exon"))
    expect_equal(unit$design$group, rep(c("untrt", "dex"), 4))
    expect_equal(unit$contrasts, "dex-untrt")
    expect_equal(unit$contrast_pairs, list(c("dex", "untrt")))
    expect_equal(unit$import_tool, "trx_counts")
    expect_equal(unit$nuisance, "cell")
    expect_true(file.exists(unit$design_path))
    expect_equal(res$features, data.frame(assay = "all", feature_id = ids, stringsAsFactors = FALSE))
    summary <- utils::read.delim(file.path(work_dir, "prepare-counts.tsv"), stringsAsFactors = FALSE)
    value <- stats::setNames(summary$value, summary$count)
    expect_equal(unname(value[c("samples", "cell_lines", "samples_dex", "samples_untrt", "genes")]),
                 c(8, 4, 4, 4, 8))
    expect_equal(unname(value[["declared_genes_found"]]), 6)
    expect_equal(unname(value[["genes_all_zero"]]), 0)
})

test_that("prepareInputs keeps no gene out of the exported table, zero rows included", {
    needBioc()
    prep <- loadPrep()
    ids <- sprintf("ENSG%011d", 1:8)
    m <- matrix(3L, nrow = 8L, ncol = 8L, dimnames = list(ids, SYN_RUNS))
    m[2L, ] <- 0L
    data_dir <- makeDataDir(prep, makeAirway(counts = m))
    res <- prep$prepareInputs(data_dir, withr::local_tempdir())
    counts <- utils::read.delim(res$units[[1L]]$files$counts, stringsAsFactors = FALSE)
    expect_equal(nrow(counts), 8L)
    expect_equal(sum(res$counts$value[res$counts$count == "genes_all_zero"]), 1)
})

test_that("a version on the identifier is removed and two ids that meet are refused", {
    needBioc()
    prep <- loadPrep()
    versioned <- makeAirway(ids = sprintf("ENSG%011d.3", 1:8))
    res <- prep$prepareInputs(makeDataDir(prep, versioned), withr::local_tempdir())
    expect_equal(res$features$feature_id, sprintf("ENSG%011d", 1:8))
    meet <- makeAirway(ids = c(sprintf("ENSG%011d.1", 1:7), "ENSG00000000001.2"))
    expect_error(prep$prepareInputs(makeDataDir(prep, meet), withr::local_tempdir()),
                 class = "val_spec_invalid")
})

test_that("prepareInputs refuses a directory with no airway input", {
    prep <- loadPrep()
    expect_error(prep$prepareInputs(withr::local_tempdir(), withr::local_tempdir()),
                 class = "val_spec_invalid")
})

test_that("the member is read from the tarball when it has not been extracted", {
    needBioc()
    prep <- loadPrep()
    root <- withr::local_tempdir()
    member <- file.path(root, prep$INPUT_MEMBER)
    dir.create(dirname(member), recursive = TRUE)
    env <- new.env()
    assign(prep$OBJECT_NAME, makeAirway(), envir = env)
    save(list = prep$OBJECT_NAME, envir = env, file = member)
    data_dir <- withr::local_tempdir()
    dir.create(file.path(data_dir, prep$INPUT_DATASET))
    withr::with_dir(root, utils::tar(
        file.path(data_dir, prep$INPUT_DATASET, prep$INPUT_TARBALL), files = "airway",
        compression = "gzip", tar = "internal"
    ))
    res <- prep$prepareInputs(data_dir, withr::local_tempdir())
    expect_equal(nrow(res$features), 8L)
})

test_that("the truth holds the six declared genes found by symbol and the declared term", {
    needBioc()
    prep <- loadPrep()
    truth <- prep$buildTruth(makeDataDir(prep))
    expect_equal(names(truth), c("declared_genes", "declared_term"))
    genes <- truth$declared_genes
    expect_equal(genes$symbol, c("FKBP5", "TSC22D3", "PER1", "KLF15", "ZBTB16", "DUSP1"))
    expect_equal(genes$key, sprintf("ENSG%011d", 1:6))
    expect_equal(genes$expected, rep(1, 6))
    expect_equal(truth$declared_term$key, "GO:0051384")
    for (id in names(truth)) {
        expect_true(all(c("key", "class", "expected", "truth_status") %in% names(truth[[id]])))
        expect_false(anyDuplicated(truth[[id]]$key) > 0L)
    }
    skip_if_not_installed("msrval")
    cols <- c("key", "class", "expected", "truth_status")
    blind <- msrval::valBlindTruth(genes[, cols], 20261123L)
    expect_equal(sort(blind$key), sort(genes$key))
})

test_that("the truth falls back to gene_name and refuses a missing or repeated symbol", {
    needBioc()
    prep <- loadPrep()
    named <- prep$buildTruth(makeDataDir(prep, makeAirway(rd_column = "gene_name")))
    expect_equal(nrow(named$declared_genes), 6L)
    absent <- makeAirway(symbols = c("FKBP5", "TSC22D3", "PER1", "KLF15", "ZBTB16", "X1", "O1", "O2"))
    expect_error(prep$buildTruth(makeDataDir(prep, absent)), class = "val_truth_invalid")
    twice <- makeAirway(symbols = c("FKBP5", "TSC22D3", "PER1", "KLF15", "ZBTB16", "DUSP1", "DUSP1",
                                    "O2"))
    expect_error(prep$buildTruth(makeDataDir(prep, twice)), class = "val_truth_invalid")
    other <- makeAirway(rd_column = "other_column")
    expect_error(prep$buildTruth(makeDataDir(prep, other)), class = "val_truth_invalid")
})

test_that("workflowCall gives the counts file, the sample and group design and no forced input", {
    needBioc()
    prep <- loadPrep()
    res <- prep$prepareInputs(makeDataDir(prep), withr::local_tempdir())
    call <- prep$workflowCall(res$units[["airway-full"]])
    expect_equal(call$script_args$route, "trx_screen")
    expect_equal(call$script_args$import_tool, "trx_counts")
    expect_equal(call$script_args$contrasts, list(c("dex", "untrt")))
    expect_equal(names(call$files), "counts")
    expect_equal(names(call$design), c("sample", "group"))
    expect_length(call$forced_inputs, 0L)
    expect_error(prep$workflowCall(res$units[[1L]], "prot_dia"))
})
