# KIT-161 ticket tests of prepare.R (ticket section 10: species rules on hand-made headers and
# organism strings, both IonStar truths and the total-protein frame to 1e-12, featureKey, the
# preparation's designs, units and refusals). Synthetic fixtures only: no deposited file is read.
# Run by `val-tests.R --ticket <dir>` from the ticket folder; fails when prepare.R does not exist.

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
# Fixtures
# ---------------------------------------------------------------------------------------------

HU <- \(a) sprintf("sp|%s|%s_HUMAN Name OS=Homo sapiens", a, a)
EC <- \(a) sprintf("sp|%s|%s_ECOLI Name OS=Escherichia coli (strain K12)", a, a)
YE <- \(a) sprintf("sp|%s|%s_YEAST Name OS=Saccharomyces cerevisiae", a, a)
joined <- \(...) paste(c(...), collapse = ";")

writeTable <- function(df, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

# The 14 rows of a MaxQuant proteinGroups.txt, one per rule of section 5.3.3.
coxRows <- function() {
    data.frame(
        id = as.character(0:13),
        ids = c("P1;P2", "P3;P4", "Q1", "P5;Q2", "X1", "P6;X2", "P7;P8;P9", "REV__P10",
                "CON__P02768", "P11;REV__P12", "P13;CON__P14", "P15", "P16", "Q3-2;Q3"),
        majority = c("P1;P2", "P3", "Q1", "P5;Q2", "X1", "P6;X2", "P7;P8", "REV__P10",
                     "CON__P02768", "P11", "P13", "P15", "P16", "Q3-2"),
        headers = c(
            joined(HU("P1"), HU("P2")), joined(HU("P3"), EC("P4")), EC("Q1"),
            joined(HU("P5"), EC("Q2")), YE("X1"), joined(HU("P6"), YE("X2")), HU("P7"),
            HU("P10"), HU("P02768"), joined(HU("P11"), HU("P12")), joined(HU("P13"), HU("P14")),
            HU("P15"), "", joined(EC("Q3-2"), EC("Q3"))
        ),
        reverse = c(rep("", 7), "+", rep("", 6)),
        contaminant = c(rep("", 8), "+", rep("", 5)),
        site = c(rep("", 11), "+", "", ""),
        stringsAsFactors = FALSE
    )
}

# The table of proteinGroups.txt: the names the MaxQuant file carries (`check.names = FALSE`).
coxTable <- function(rows = coxRows()) {
    samples <- c("H1", "H2", "H3", "L1", "L2", "L3")
    out <- data.frame(
        id = rows$id, `Protein IDs` = rows$ids, `Majority protein IDs` = rows$majority,
        `Fasta headers` = rows$headers, `Fraction 1` = "1", check.names = FALSE,
        stringsAsFactors = FALSE
    )
    for (s in samples) {
        out[[paste("Experiment", s)]] <- "e"
    }
    for (j in seq_along(samples)) {
        out[[paste("LFQ intensity", samples[[j]])]] <- as.character(1000L * seq_len(nrow(rows)) + j)
    }
    out[["Only identified by site"]] <- rows$site
    out[["Reverse"]] <- rows$reverse
    out[["Contaminant"]] <- rows$contaminant
    out
}

ION_SAMPLES <- paste0(rep(LETTERS[1:5], each = 4L), "_", rep(1:4, times = 5L))

# Nine rows of a FragPipe combined_protein.tsv, one per rule of section 5.3.3.
ionRows <- function() {
    data.frame(
        protein = c("sp|P1|AAA_HUMAN", "sp|Q1|RECA_ECOLI", "sp|B1|ALBU_BOVIN",
                    "contam_sp|P2|KRT_HUMAN", "sp|P3|X_HUMAN", "sp|P4|Y_HUMAN", "sp|P5|Z_HUMAN",
                    "Cont_sp|P6|K_HUMAN", "sp|R1-2|RECB_ECOLI"),
        id = c("P1", "Q1", "B1", "contam_P2", "P3", "P4", "P5", "P6", "R1-2"),
        organism = c("Homo sapiens", "Escherichia coli (strain K12)", "Bos taurus",
                     "Homo sapiens", "Homo sapiens", "Homo sapiens", "Homo sapiens",
                     "Homo sapiens", "Escherichia coli (strain K12)"),
        indist = c("sp|P1b|BBB_HUMAN, sp|P1c|CCC_HUMAN", "", "", "", "contam_sp|P3b|Y_HUMAN",
                   "sp|P4b|Z_ECOLI", "see (note) 123", "", ""),
        stringsAsFactors = FALSE
    )
}

ionTable <- function(rows = ionRows(), samples = ION_SAMPLES) {
    out <- data.frame(
        Protein = rows$protein, `Protein ID` = rows$id, `Entry Name` = "e",
        Organism = rows$organism, check.names = FALSE, stringsAsFactors = FALSE
    )
    for (s in samples) {
        out[[paste(s, "Spectral Count")]] <- "1"
    }
    for (j in seq_along(samples)) {
        out[[paste(samples[[j]], "MaxLFQ Intensity")]] <- as.character(100L * seq_len(nrow(rows)) + j)
    }
    out[["Indistinguishable Proteins"]] <- rows$indist
    out
}

ionAnnotation <- function(samples = ION_SAMPLES) {
    data.frame(
        file = sprintf("raw_%02d.raw", seq_along(samples)), sample = seq_along(samples),
        sample_name = samples, condition = substr(samples, 1L, 1L),
        replicate = as.integer(sub("^.*_", "", samples)), stringsAsFactors = FALSE
    )
}

writeFasta <- function(path, accessions, species) {
    lines <- unlist(lapply(accessions, \(a) c(sprintf(">sp|%s|%s_%s test", a, a, species), "MKV")))
    writeLines(lines, path)
}

# A data directory in the layout of the harness: <data_dir>/<dataset>/<role>-members/<member>.
makeDataDir <- function(cox = coxTable(), ion = ionTable(), annotation = ionAnnotation()) {
    data_dir <- withr::local_tempdir(.local_envir = parent.frame())
    writeTable(cox, file.path(data_dir, "pxd000279", "cox_zip-members", "proteinGroups.txt"))
    base <- file.path(data_dir, "pxd057758", "ionstar_zip-members", "IonStar_Results-FragPipe")
    for (folder in c("IonQuant_Normed_Pip1", "IonQuant_Normed_NoPip")) {
        writeTable(ion, file.path(base, folder, "combined_protein.tsv"))
        writeTable(annotation, file.path(base, folder, "experiment_annotation.tsv"))
    }
    writeFasta(file.path(data_dir, "pxd057758", "uniprot_HSapiens_80k_03_2024.fasta"),
               c("P1", "P3"), "HUMAN")
    writeFasta(file.path(data_dir, "pxd057758", "uniprot_Ecoli_4k_03_2024.fasta"), "Q1", "ECOLI")
    data_dir
}

work <- function() file.path(withr::local_tempdir(.local_envir = parent.frame()), "work")

# ---------------------------------------------------------------------------------------------
# Species of a key (section 5.3.3)
# ---------------------------------------------------------------------------------------------

test_that("Cox species: human, E. coli, both, none, neither, truncated, flagged and unflagged decoys", {
    prep <- loadPrep()
    cls <- prep$classifyCox(coxTable())
    expect_equal(cls$key, as.character(0:13))
    expect_equal(
        cls$truth_status,
        c("scored", "scored", "scored", "ambiguous", "excluded", "excluded", "excluded",
          "excluded", "excluded", "excluded", "excluded", "excluded", "excluded", "scored")
    )
    expect_equal(cls$species[c(1, 2, 3, 14)], c("human", "human", "ecoli", "ecoli"))
    expect_true(all(is.na(cls$species[c(4:13)])))
    expect_equal(
        cls$reason[4:13],
        c("human and E. coli members", "no species in headers", "member of neither species",
          "header missing", "decoy", "contaminant", "decoy or contaminant member",
          "decoy or contaminant member", "only identified by site", "header missing")
    )
    # row 1 (id 1): the header of the majority member P3 is human although P4 is E. coli
    expect_equal(cls$annotation_species[2], "human")
    expect_equal(cls$annotation_species[12], "human")
    expect_true(cls$reverse[8] && cls$contaminant[9] && cls$site[12] && cls$decoy_member[10])
})

test_that("Cox: a newer file's Potential contaminant column is read as the contaminant flag", {
    prep <- loadPrep()
    tbl <- coxTable()
    names(tbl)[names(tbl) == "Contaminant"] <- "Potential contaminant"
    cls <- prep$classifyCox(tbl)
    expect_equal(cls$reason[9], "contaminant")
})

test_that("IonStar species: organism, contam_ names, members of another species, Cont_ counted only", {
    prep <- loadPrep()
    cls <- prep$classifyIon(ionTable())
    expect_equal(cls$key, ionRows()$id)
    expect_equal(
        cls$truth_status,
        c("scored", "scored", "excluded", "excluded", "excluded", "ambiguous", "scored",
          "scored", "scored")
    )
    expect_equal(cls$species[c(1, 2, 7, 8, 9)], c("human", "ecoli", "human", "human", "ecoli"))
    expect_equal(
        cls$reason[c(3, 4, 5, 6)],
        c("contaminant species", "contaminant", "contaminant", "member of another species")
    )
    expect_equal(which(cls$contam_prefix), c(4L, 5L))
    expect_equal(which(cls$cont_prefix), 8L)
})

test_that("a table without a required column or with a repeated key is refused", {
    prep <- loadPrep()
    tbl <- coxTable()
    expect_error(prep$classifyCox(tbl[, names(tbl) != "Fasta headers"]), class = "val_spec_invalid")
    ion <- ionTable()
    ion[["Protein ID"]][[2L]] <- "P1"
    expect_error(prep$buildKeyState("ion1", ion), class = "val_spec_invalid")
})

# ---------------------------------------------------------------------------------------------
# Truth (section 5.3)
# ---------------------------------------------------------------------------------------------

test_that("both IonStar truths match the printed table and an independent form to 1e-12", {
    prep <- loadPrep()
    contrasts <- c("B-A", "C-A", "D-A", "E-A", "C-B", "D-B", "E-B", "D-C", "E-C", "E-D")
    share_printed <- c(0.6074, 1.0453, 1.3905, 1.6771, 0.4379, 0.7830, 1.0696, 0.3451, 0.6318,
                       0.2866)
    fold_printed <- c(0.5850, 1.0000, 1.3219, 1.5850, 0.4150, 0.7370, 1.0000, 0.3219, 0.5850,
                      0.2630)
    p <- c(A = 0.03, B = 0.045, C = 0.06, D = 0.075, E = 0.09)
    f <- c(A = 1, B = 1.5, C = 2, D = 2.5, E = 3)
    for (i in seq_along(contrasts)) {
        ends <- strsplit(contrasts[[i]], "-", fixed = TRUE)[[1L]]
        p_j <- p[[ends[[1L]]]]
        p_i <- p[[ends[[2L]]]]
        share <- prep$contrastTheta("ionstar", "share", contrasts[[i]])
        fold <- prep$contrastTheta("ionstar", "fold", contrasts[[i]])
        total <- prep$contrastTheta("ionstar", "total", contrasts[[i]])
        near(share$ecoli, log2(p_j * (1 - p_i) / ((1 - p_j) * p_i)), 1e-12)
        near(fold$ecoli, log2(f[[ends[[1L]]]] / f[[ends[[2L]]]]), 1e-12)
        near(total$ecoli, fold$ecoli, 1e-12)
        near(total$human, log2((1 - p_j) / (1 - p_i)), 1e-12)
        expect_equal(c(share$human, fold$human), c(0, 0))
        near(share$ecoli, share_printed[[i]], 6e-5)
        near(fold$ecoli, fold_printed[[i]], 6e-5)
    }
    near(prep$contrastTheta("ionstar", "total", "E-A")$human, -0.0921, 6e-5)
    near(
        prep$contrastTheta("ionstar", "share", "E-A")$ecoli -
            prep$contrastTheta("ionstar", "fold", "E-A")$ecoli,
        0.0921, 6e-5
    )
})

test_that("the Cox truth is E. coli at log2(30/10) and human null", {
    prep <- loadPrep()
    theta <- prep$contrastTheta("cox", "human_constant", "H-L")
    near(theta$ecoli, log2(3), 1e-12)
    expect_equal(theta$human, 0)
})

test_that("the truth tables carry the classes, expected values and the statuses of the species rule", {
    prep <- loadPrep()
    dd <- makeDataDir()
    truth <- prep$buildTruth(dd, datasets = c("cox", "ion1"))
    expect_equal(sum(startsWith(names(truth), "cox:")), 1L)
    expect_equal(sum(startsWith(names(truth), "ion1:")), 30L)
    expect_true("cox:H-L:human_constant" %in% names(truth))
    expect_true(all(c("ion1:E-A:share", "ion1:E-A:fold", "ion1:E-A:total") %in% names(truth)))
    cox <- truth[["cox:H-L:human_constant"]]
    expect_equal(cox$key, as.character(0:13))
    expect_equal(cox$class[c(1, 2, 3, 14)], c("null", "null", "changed", "changed"))
    expect_equal(cox$expected[c(1, 3)], c(0, log2(3)))
    expect_equal(cox$truth_status[4], "ambiguous")
    expect_true(is.na(cox$class[4]) && is.na(cox$expected[4]))
    expect_equal(cox$reason[8], "decoy")
    share <- truth[["ion1:E-A:share"]]
    expect_equal(share$class, c("null", "changed", NA, NA, NA, NA, "null", "null", "changed"))
    near(share$expected[[2L]], 1.6771, 6e-5)
    total <- truth[["ion1:E-A:total"]]
    expect_equal(total$class[c(1, 2)], c("changed", "changed"))
    near(total$expected[[1L]], -0.0921, 6e-5)
    near(total$expected[[2L]], 1.5850, 6e-5)
    for (id in names(truth)) {
        expect_equal(anyDuplicated(truth[[id]]$key), 0L)
        expect_equal(
            names(truth[[id]]), c("key", "class", "expected", "truth_status", "reason")
        )
    }
    expect_error(prep$buildTruth(file.path(withr::local_tempdir(), "empty"), "cox"),
                 class = "val_spec_invalid")
    skip_if_not_installed("msrval")
    scored <- share[share$truth_status == "scored", c("key", "class", "expected", "truth_status")]
    blind <- msrval::valBlindTruth(scored, 161004L)
    expect_equal(sort(blind$expected), sort(scored$expected))
})

# ---------------------------------------------------------------------------------------------
# featureKey, inTaxon, controls (section 5.3.5, 4.1; KIT-295 4.6)
# ---------------------------------------------------------------------------------------------

test_that("Cox featureKey maps by accession: one, none, several; isoforms; decoy entries dropped", {
    prep <- loadPrep()
    dd <- makeDataDir()
    prep$loadKeyState(dd, "cox")
    got <- prep$featureKey(
        c("P1", "P1-2", "Q1", "ZZ", "P2;REV__P99;CON__P98", "P1;P3", "P10"), "legacy", "cox"
    )
    expect_equal(got$key[1:6], c("0", "0", "2", "ZZ", "0", "P1;P3"))
    expect_equal(got$status, c("ok", "ok", "ok", "unmapped", "ok", "ambiguous", "unmapped"))
    expect_equal(got$key[7], "P10")
    expect_true(all(!is.na(got$reason[got$status != "ok"])))
    base <- prep$featureKey(c("5", "6"), "baseline-asis", "cox")
    expect_equal(base$key, c("5", "6"))
    expect_equal(base$status, c("ok", "ok"))
    expect_equal(prep$featureKey("x", NA)$status, "ok")
})

test_that("IonStar featureKey maps to the row's Protein ID, tolerating an isoform suffix", {
    prep <- loadPrep()
    dd <- makeDataDir()
    prep$loadKeyState(dd, "ion1")
    got <- prep$featureKey(c("P1", "R1", "R1-2", "ZZ"), "legacy", "ion1")
    expect_equal(got$key[1:3], c("P1", "R1-2", "R1-2"))
    expect_equal(got$status, c("ok", "ok", "ok", "unmapped"))
    # a member of another row's Indistinguishable Proteins is not a key of its own
    expect_equal(prep$featureKey("P1b", "legacy", "ion1")$status, "unmapped")
})

test_that("featureKey needs the data set when several are built, and reads the declared one", {
    prep <- loadPrep()
    dd <- makeDataDir()
    prep$loadKeyState(dd, "cox")
    prep$loadKeyState(dd, "ion1")
    expect_error(prep$featureKey("P1", "legacy"), class = "val_spec_invalid")
    prep$useDataset("cox")
    expect_equal(prep$featureKey("P1", "legacy")$key, "0")
    prep$useDataset("ion1")
    expect_equal(prep$featureKey("P1", "legacy")$key, "P1")
    expect_equal(prep$featureKey("P1", "legacy", "cox")$key, "0")
    fresh <- loadPrep()
    expect_error(fresh$featureKey("P1", "legacy"), class = "val_spec_invalid")
})

test_that("inTaxon is TRUE only for a row whose organism annotation is human and not a decoy", {
    prep <- loadPrep()
    dd <- makeDataDir()
    prep$loadKeyState(dd, "cox")
    prep$loadKeyState(dd, "ion1")
    cox <- prep$inTaxon(c("P1", "P3", "Q1", "P5", "P1;P3", "ZZ", "P15", "P11", "P13"), "cox", 9606)
    expect_equal(cox, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE))
    ion <- prep$inTaxon(c("P1", "Q1", "B1", "contam_P2", "P3", "P4", "P6", "ZZ"), "ion1", "9606")
    expect_equal(ion, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE))
    expect_error(prep$inTaxon("P1", "cox", 559292), class = "val_spec_invalid")
})

test_that("controls are the single-species human rows of a pre-RUV state, none dropped silently", {
    prep <- loadPrep()
    dd <- makeDataDir()
    prep$loadKeyState(dd, "cox")
    ids <- c("P1", "P3", "Q1", "P5", "ZZ", "P1;P3")
    got <- prep$suppliedControls(ids, "cox")
    expect_equal(got$controls, c("P1", "P3"))
    expect_equal(got$n_matched, 2L)
    near(got$share_matched, 2 / 6, 1e-12)
    expect_equal(nrow(got$table), 6L)
    expect_equal(got$table$is_control, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
    expect_true(all(nzchar(got$table$reason[!got$table$is_control])))
    expect_equal(got$table$status[c(4, 5, 6)], c("ambiguous", "unmapped", "ambiguous"))
})

# ---------------------------------------------------------------------------------------------
# Designs, units and files (section 4.3, 5.2, 5.5.4, 5.8)
# ---------------------------------------------------------------------------------------------

test_that("columns of omitted samples are recognised without touching neighbours", {
    prep <- loadPrep()
    got <- prep$omittedColumns(
        c("LFQ intensity H3", "Experiment H3", "Fraction 3", "LFQ intensity H1", "iBAQ"),
        "cox", "H3"
    )
    expect_equal(got, c(TRUE, TRUE, FALSE, FALSE, FALSE))
    got <- prep$omittedColumns(
        c("A_1 MaxLFQ Intensity", "A_10 MaxLFQ Intensity", "Combined Total Peptides"),
        "ionstar", "A_1"
    )
    expect_equal(got, c(TRUE, FALSE, FALSE))
    expect_equal(prep$omittedColumns(c("a", "b"), "cox", character()), c(FALSE, FALSE))
})

test_that("the IonStar design is read from the table and the annotation and refused when they differ", {
    prep <- loadPrep()
    design <- prep$ionDesign(ionTable(), ionAnnotation())
    expect_equal(design$sample, ION_SAMPLES)
    expect_equal(design$group, rep(LETTERS[1:5], each = 4L))
    expect_equal(design$replicate, rep(1:4, times = 5L))
    expect_equal(design$raw_file[[1L]], "raw_01.raw")
    bad <- ionAnnotation()
    bad$sample_name[[1L]] <- "A_01"
    expect_error(prep$ionDesign(ionTable(), bad), class = "val_spec_invalid")
    expect_error(
        prep$ionDesign(ionTable(samples = ION_SAMPLES[-1L]), ionAnnotation()),
        class = "val_spec_invalid"
    )
    cox <- prep$coxDesign(coxTable())
    expect_equal(cox$group, c("H", "H", "H", "L", "L", "L"))
    expect_equal(cox$replicate, c(1L, 2L, 3L, 1L, 2L, 3L))
    short <- coxTable()
    short[["LFQ intensity H2"]] <- NULL
    expect_error(prep$coxDesign(short), class = "val_spec_invalid")
})

test_that("prepareInputs builds the Cox units, files, baseline input and counts", {
    prep <- loadPrep()
    skip_if_not_installed("msrval")
    dd <- makeDataDir()
    w <- work()
    got <- prep$prepareInputs(dd, w, datasets = "cox")
    expect_equal(names(got$units), c("cox-full", "cox-d1", "cox-d2", "cox-d3"))
    full <- got$units[["cox-full"]]
    expect_equal(nrow(full$design), 6L)
    expect_equal(full$contrasts, "H-L")
    expect_equal(full$contrast_pairs[[1L]], c("H", "L"))
    expect_equal(full$route, "prot_lfq")
    expect_equal(full$import_tool, "maxquant")
    expect_equal(full$unit_role, "full")
    expect_true(all(file.exists(unlist(full$files))))
    source_path <- file.path(dd, "pxd000279", "cox_zip-members", "proteinGroups.txt")
    expect_equal(unname(tools::md5sum(full$files$search_results)), unname(tools::md5sum(source_path)))
    d3 <- got$units[["cox-d3"]]
    expect_equal(d3$unit_role, "deletion")
    expect_equal(d3$slot, 3L)
    expect_equal(d3$design$sample, c("H1", "H2", "L1", "L2"))
    cols <- names(utils::read.delim(d3$files$search_results, check.names = FALSE, nrows = 1L))
    expect_false(any(c("LFQ intensity H3", "Experiment L3") %in% cols))
    expect_true(all(c("LFQ intensity H1", "LFQ intensity L2", "Fraction 1", "id") %in% cols))
    expect_equal(nrow(utils::read.delim(d3$files$search_results, colClasses = "character")), 14L)
    quant <- utils::read.delim(
        full$files$baseline_quant, check.names = FALSE, colClasses = "character"
    )
    expect_equal(names(quant), c("key", prep$COX_SAMPLES))
    expect_equal(quant$key, as.character(c(0:6, 9, 10, 12, 13)))
    expect_equal(quant$H1[[1L]], "1001")
    design <- utils::read.delim(full$design_path, colClasses = "character")
    expect_equal(names(design), c("run", "sample", "group", "replicate", "raw_file"))
    expect_equal(got$features$assay, rep("cox", 14L))
    expect_equal(got$features$feature_id, as.character(0:13))
    counts <- utils::read.delim(file.path(w, "prepare-counts.tsv"), stringsAsFactors = FALSE)
    expect_equal(names(counts), c("dataset", "item", "value"))
    pick <- \(item) counts$value[counts$dataset == "cox" & counts$item == item]
    expect_equal(pick("protein_groups"), 14)
    expect_equal(c(pick("keys_human"), pick("keys_ecoli"), pick("keys_ambiguous")), c(2, 2, 1))
    expect_equal(pick("keys_excluded"), 9)
    expect_equal(pick("reason: header missing"), 2)
    expect_equal(c(pick("rows_reverse"), pick("rows_contaminant"), pick("rows_site")), c(1, 1, 1))
    expect_equal(pick("units"), 4)
    expect_true(file.exists(file.path(w, "cox", "key-species.tsv")))
    call <- prep$workflowCall(full)
    expect_equal(call$script_args$route, "prot_lfq")
    expect_equal(call$script_args$import_tool, "maxquant")
    expect_equal(names(call$files), c("search_results", "fasta"))
    expect_equal(names(call$design), c("sample", "group"))
    expect_true(call$forced_inputs$mixed_species_fasta)
    expect_true(nzchar(attr(call$forced_inputs, "reason")))
    expect_error(prep$workflowCall(full, "prot_lfq_fragpipe"), class = "val_spec_invalid")
    fasta <- readLines(file.path(w, "search.fasta"))
    expect_equal(
        grep("^>", fasta, value = TRUE),
        c(">sp|P1|P1_HUMAN test", ">sp|P3|P3_HUMAN test", ">sp|Q1|Q1_ECOLI test")
    )
})

test_that("prepareInputs builds the IonStar units: full, four deletions, two halves; ten contrasts", {
    prep <- loadPrep()
    skip_if_not_installed("msrval")
    dd <- makeDataDir()
    w <- work()
    got <- prep$prepareInputs(dd, w, datasets = c("cox", "ion1"))
    ion <- got$units[startsWith(names(got$units), "ion1")]
    expect_equal(
        names(ion), c("ion1-full", sprintf("ion1-d%d", 1:4), "ion1-h12", "ion1-h34")
    )
    full <- ion[["ion1-full"]]
    expect_equal(nrow(full$design), 20L)
    expect_length(full$contrasts, 10L)
    expect_equal(full$contrasts[[1L]], "E-A")
    expect_equal(full$contrast_pairs[[1L]], c("E", "A"))
    expect_equal(full$route, "prot_lfq_fragpipe")
    expect_equal(full$import_tool, "fragpipe")
    expect_equal(nrow(ion[["ion1-d2"]]$design), 15L)
    expect_false(2L %in% ion[["ion1-d2"]]$design$replicate)
    expect_equal(ion[["ion1-d2"]]$slot, 2L)
    h12 <- ion[["ion1-h12"]]
    expect_equal(nrow(h12$design), 10L)
    expect_setequal(h12$design$replicate, 1:2)
    expect_equal(h12$unit_role, "half")
    expect_setequal(ion[["ion1-h34"]]$design$replicate, 3:4)
    cols <- names(utils::read.delim(h12$files$search_results, check.names = FALSE, nrows = 1L))
    expect_false(any(c("A_3 MaxLFQ Intensity", "E_4 Spectral Count") %in% cols))
    expect_true(all(c("A_1 MaxLFQ Intensity", "Protein ID", "Indistinguishable Proteins") %in% cols))
    quant <- utils::read.delim(
        h12$files$baseline_quant, check.names = FALSE, colClasses = "character"
    )
    expect_equal(names(quant), c("key", h12$design$sample))
    expect_equal(nrow(quant), 9L)
    expect_equal(sort(unique(got$features$assay)), c("cox", "ion1"))
    expect_equal(sum(got$features$assay == "ion1"), 9L)
    counts <- utils::read.delim(file.path(w, "prepare-counts.tsv"), stringsAsFactors = FALSE)
    pick <- \(item) counts$value[counts$dataset == "ion1" & counts$item == item]
    expect_equal(pick("protein_groups"), 9)
    expect_equal(c(pick("keys_human"), pick("keys_ecoli"), pick("keys_ambiguous")), c(3, 2, 1))
    expect_equal(pick("keys_excluded"), 3)
    expect_equal(c(pick("rows_contam_prefix"), pick("rows_cont_prefix")), c(2, 1))
    expect_equal(pick("units"), 7)
    ids <- utils::read.delim(
        file.path(w, "ion1", "key-species.tsv"), colClasses = "character", na.strings = ""
    )
    expect_equal(ids$truth_status[[3L]], "excluded")
    expect_error(
        prep$prepareInputs(dd, w, datasets = "nope")
    )
})

test_that("prepareInputs refuses an annotation that disagrees with the table", {
    prep <- loadPrep()
    skip_if_not_installed("msrval")
    bad <- ionAnnotation()
    bad$sample_name[[20L]] <- "E_5"
    dd <- makeDataDir(annotation = bad)
    expect_error(prep$prepareInputs(dd, work(), datasets = "ion1"), class = "val_spec_invalid")
})
