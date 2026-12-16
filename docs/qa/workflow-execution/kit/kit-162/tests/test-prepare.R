# KIT-162 ticket tests of prepare.R (ticket section 11, the preparation's part: each roll-up step on
# a hand-built PSM table, the variants, buildTruth, the unit generator, inTaxon, the key and control
# helpers, and the preparation's refusals; KIT-296 3.3's per-injection roll-up). Synthetic fixtures
# only: no deposited file is read. Run by `val-tests.R --ticket <dir>` from the ticket folder; fails
# when prepare.R does not exist. The tests of the scoring code (P1, G-cal, the decision rule,
# `qcCountsHook`, `truthSourceCheck`, the published arm's pre-filters, the reproduction count) belong
# to `score-k162.R` and `published-k162.R` and are not here.

CH <- c("126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131")

loadPrep <- function() {
    path <- normalizePath(file.path("..", "prepare.R"), mustWork = TRUE)
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    env
}

# The annotation file of ticket 2.1: 5 mixtures x 3 runs x 10 channels, the channel layout printed
# there (126 and 131 are the reference channels).
LAYOUT <- list(
    c("0.667", "0.125", "0.5", "1", "0.125", "0.5", "1", "0.667"),
    c("0.5", "1", "0.667", "0.125", "1", "0.667", "0.125", "0.5"),
    c("0.125", "0.667", "1", "0.5", "0.5", "0.125", "0.667", "1"),
    c("1", "0.5", "0.125", "0.667", "0.667", "1", "0.5", "0.125"),
    c("0.667", "0.125", "0.5", "1", "0.125", "0.5", "1", "0.667")
)

synAnnotationFile <- function() {
    rows <- list()
    for (m in 1:5) {
        for (t in 1:3) {
            cond <- c("Norm", LAYOUT[[m]], "Norm")
            rows[[length(rows) + 1L]] <- data.frame(
                Run = sprintf("Mixture%d_0%d", m, t), Fraction = "1", TechRepMixture = as.character(t),
                Channel = CH, Condition = cond, Mixture = sprintf("Mixture%d", m),
                BioReplicate = paste0(cond, "_", m), stringsAsFactors = FALSE
            )
        }
    }
    do.call(rbind, rows)
}

# One PSM, with the columns of the deposited export (the ones the roll-up reads and the ones the
# file also holds).
psmRow <- function(m = 1L, t = 1L, scan = 1, acc = "P1", n = 1L, amb = "Unambiguous", marked = "",
                   q = 0.001, interf = 10, sn = 20, vals = 100 * (1:10), file = NULL) {
    row <- data.frame(
        Checked = "False", `PSM Ambiguity` = amb, `Annotated Sequence` = "[K].AAAK.[R]",
        Modifications = "", `Marked as` = marked, `# Proteins` = n,
        `Master Protein Accessions` = acc, `Protein Accessions` = acc, Charge = 2L,
        `Isolation Interference [%]` = interf, `Average Reporter S/N` = sn, `First Scan` = scan,
        `Spectrum File` = if (is.null(file)) sprintf("Mixture%d_0%d.raw", m, t) else file,
        `Ions Score` = 30, `Percolator q-Value` = q,
        check.names = FALSE, stringsAsFactors = FALSE
    )
    for (i in seq_along(CH)) {
        row[[paste0("Abundance: ", CH[[i]])]] <- vals[[i]]
    }
    row
}

bind <- function(rows) {
    do.call(rbind, rows)
}

# The hand table of the roll-up tests: mixture 1 only (three runs), about 25 rows.
handPsms <- function() {
    bind(list(
        psmRow(t = 1, scan = 1, acc = "P1", vals = 100 * (1:10)),
        psmRow(t = 2, scan = 2, acc = "P1", vals = 200 * (1:10)),
        psmRow(t = 3, scan = 3, acc = "P1", vals = 300 * (1:10)),
        psmRow(scan = 10, acc = "P2", amb = "Rejected"),
        psmRow(scan = 11, acc = "P3;P4", n = 2L),
        psmRow(scan = 20, acc = "P5"),
        psmRow(scan = 20, acc = "P6"),
        psmRow(scan = 21, acc = "P7", vals = 10 * (1:10)),
        psmRow(scan = 21, acc = "P7", vals = 20 * (1:10)),
        psmRow(scan = 30, acc = "U1ups", marked = ""),
        psmRow(scan = 31, acc = "P8", marked = "Sigma UPS"),
        psmRow(scan = 32, acc = "U2ups", marked = "Sigma UPS;UPS Unique"),
        psmRow(scan = 40, acc = "P9", interf = 50),
        psmRow(scan = 41, acc = "P10", interf = 50.1),
        psmRow(scan = 42, acc = "P11", interf = NA_real_),
        psmRow(scan = 50, acc = "P12", vals = c(100, NA, 100 * (3:10))),
        psmRow(scan = 51, acc = "P13", vals = c(0, 100 * (2:10))),
        psmRow(scan = 60, acc = "P14", sn = 10),
        psmRow(scan = 61, acc = "P15", sn = 9.99),
        psmRow(scan = 70, acc = "P16", vals = c(100 * (1:5), rep(NA_real_, 5))),
        psmRow(scan = 71, acc = "P17", vals = c(100 * (1:6), rep(NA_real_, 4))),
        psmRow(t = 1, scan = 80, acc = "M1", vals = 100 * (1:10)),
        psmRow(t = 2, scan = 80, acc = "M1", vals = c(300, 150, 500, 80, 220, 90, 410, 60, 130, 200))
    ))
}

annotationOf <- function(prep, mixtures = 1L) {
    ann <- prep$parseAnnotation(synAnnotationFile())
    ann[ann$mixture %in% mixtures, , drop = FALSE]
}

# The abundance vector of one accession in a table.
vals <- function(tab, acc) {
    unname(unlist(tab[tab$Accession == acc, -1L]))
}

# PSMs removed in one step (reason pattern) in one class, over all plexes.
dropped <- function(steps, step, pattern, cl) {
    row <- steps[steps$step == step & grepl(pattern, steps$reason) & steps$class == cl &
                     steps$plex == "all", , drop = FALSE]
    expect_equal(nrow(row), 1L)
    row$psms_in - row$psms_out
}

test_that("the spectrum file parser reads the run names and refuses any other", {
    prep <- loadPrep()
    got <- prep$parseSpectrumFile(c(
        "Mixture1_01.raw", "/data/x/Mixture5_03.raw", "161117_SILAC_Mixture3_2.raw", "Mixture2_02"
    ))
    expect_equal(got$mixture, c(1L, 5L, 3L, 2L))
    expect_equal(got$run, c(1L, 3L, 2L, 2L))
    expect_error(prep$parseSpectrumFile("Mixture6_01.raw"), class = "val_spec_invalid")
    expect_error(prep$parseSpectrumFile("Mixture1_04.raw"), class = "val_spec_invalid")
    expect_error(prep$parseSpectrumFile("other.raw"), class = "val_spec_invalid")
})

test_that("the annotation parser gives the five groups and refuses an incomplete layout", {
    prep <- loadPrep()
    ann <- prep$parseAnnotation(synAnnotationFile())
    expect_equal(nrow(ann), 150L)
    expect_setequal(unique(ann$group), c("L0125", "L05", "L0667", "L1", "Norm"))
    expect_equal(ann$group[ann$mixture == 1L & ann$run == 1L & ann$channel == "127N"], "L0667")
    expect_equal(ann$group[ann$mixture == 2L & ann$run == 3L & ann$channel == "130C"], "L05")
    bad <- synAnnotationFile()
    bad$Condition[[2L]] <- "0.7"
    expect_error(prep$parseAnnotation(bad), class = "val_spec_invalid")
    expect_error(prep$parseAnnotation(synAnnotationFile()[-1L, ]), class = "val_spec_invalid")
    swapped <- synAnnotationFile()
    swapped$Condition[swapped$Mixture == "Mixture1" & swapped$Channel == "126"] <- "1"
    expect_error(prep$parseAnnotation(swapped), class = "val_spec_invalid")
    differing <- synAnnotationFile()
    differing$Condition[differing$Mixture == "Mixture2" & differing$TechRepMixture == "2" &
                            differing$Channel == "127N"] <- "1"
    expect_error(prep$parseAnnotation(differing), class = "val_spec_invalid")
})

test_that("R1 and R2: the run set is the annotation's and a q-value above 0.01 is refused", {
    prep <- loadPrep()
    ann <- annotationOf(prep)
    expect_error(
        prep$rollupTmtPsms(psmRow(t = 1), ann), class = "val_spec_invalid"
    )
    expect_error(
        prep$rollupTmtPsms(bind(list(handPsms(), psmRow(file = "Mixture9_01.raw"))), ann),
        class = "val_spec_invalid"
    )
    over <- bind(list(handPsms(), psmRow(scan = 999, acc = "P99", q = 0.02)))
    expect_error(prep$rollupTmtPsms(over, ann), class = "val_spec_invalid")
})

test_that("R0 on the hand table: each step keeps and drops what the ticket says", {
    prep <- loadPrep()
    roll <- prep$rollupTmtPsms(handPsms(), annotationOf(prep))
    tab <- roll$tables$mixture1
    expect_equal(
        tab$Accession, c("M1", "P1", "P10", "P11", "P14", "P15", "P7", "P9", "U2ups")
    )
    # R9: a sum over the three technical runs, by hand (100 + 200 + 300 per channel unit).
    expect_equal(vals(tab, "P1"), 600 * (1:10))
    # R5: the duplicate with one accession keeps the first in file order; different accessions: both go.
    expect_equal(vals(tab, "P7"), 10 * (1:10))
    expect_false(any(c("P5", "P6") %in% tab$Accession))
    # R3, R4, R6, R8: rejected, two proteins, UPS status against Marked as, a missing or zero reporter.
    expect_false(any(c("P2", "P3;P4", "P8", "U1ups", "P12", "P13", "P16", "P17") %in% tab$Accession))
    expect_true("U2ups" %in% tab$Accession)
    # R7: no cut in R0, a missing interference value is kept.
    expect_true(all(c("P10", "P11") %in% tab$Accession))
    # The other mixtures exist and are empty.
    expect_equal(nrow(roll$tables$mixture2), 0L)
    expect_equal(
        names(tab), c("Accession", sprintf("Abundance: F1: %s, Sample", CH))
    )
    # Counts by step, class and plex.
    st <- roll$steps
    expect_equal(dropped(st, "R3", "Rejected", "HeLa"), 1)
    expect_equal(dropped(st, "R4", "single accession", "HeLa"), 1)
    expect_equal(dropped(st, "R5", "different accessions", "HeLa"), 2)
    expect_equal(dropped(st, "R5", "one accession twice", "HeLa"), 1)
    expect_equal(dropped(st, "R6", "UPS status", "UPS"), 1)
    expect_equal(dropped(st, "R6", "UPS status", "HeLa"), 1)
    expect_equal(dropped(st, "R8", "reporters", "HeLa"), 4)
    expect_equal(dropped(st, "R2", "q-value", "HeLa"), 0)
})

test_that("the variants change one rule each (ticket 5.2)", {
    prep <- loadPrep()
    ann <- annotationOf(prep)
    psms <- handPsms()
    acc <- \(v, per = FALSE) prep$rollupTmtPsms(psms, ann, v, per)$tables$mixture1$Accession
    # R1-50 and R2-30: 50 kept, 50.1 dropped, a missing interference value dropped.
    expect_true("P9" %in% acc("R1-50"))
    expect_false(any(c("P10", "P11") %in% acc("R1-50")))
    expect_false("P9" %in% acc("R2-30"))
    # R3-sn: 10 kept, 9.99 dropped.
    expect_true("P14" %in% acc("R3-sn"))
    expect_false("P15" %in% acc("R3-sn"))
    # R5-partial: five reporters dropped, six kept; missing cells stay missing.
    partial <- prep$rollupTmtPsms(psms, ann, "R5-partial")$tables$mixture1
    expect_false("P16" %in% partial$Accession)
    expect_equal(vals(partial, "P17"), c(100 * (1:6), rep(NA_real_, 4)))
    expect_true(all(c("P12", "P13") %in% partial$Accession))
    # R6-present: the sum over the channels present; a channel with none stays missing.
    present <- prep$rollupTmtPsms(psms, ann, "R6-present")$tables$mixture1
    expect_equal(vals(present, "P16"), c(100 * (1:5), rep(NA_real_, 5)))
    expect_equal(vals(present, "P12"), c(100, NA, 100 * (3:10)))
    expect_equal(vals(present, "P13"), c(NA, 100 * (2:10)))
    # T1: technical run 1 only; the sum is the run 1 rows.
    t1 <- prep$rollupTmtPsms(psms, ann, "T1")$tables$mixture1
    expect_equal(vals(t1, "P1"), 100 * (1:10))
    # R4-mp: the median polish of log2 over the PSM by channel matrix, by hand with stats::medpolish.
    mp <- prep$rollupTmtPsms(psms, ann, "R4-mp")$tables$mixture1
    m1 <- rbind(100 * (1:10), c(300, 150, 500, 80, 220, 90, 410, 60, 130, 200))
    fit <- stats::medpolish(log2(m1), trace.iter = FALSE)
    expect_equal(vals(mp, "M1"), 2^(fit$overall + fit$col), tolerance = 1e-12)
    expect_error(prep$rollupTmtPsms(psms, ann, "R9-x"), class = "val_spec_invalid")
})

test_that("the roll-up is byte-identical on a second call and writes the R11 layout and hashes", {
    prep <- loadPrep()
    ann <- annotationOf(prep)
    first <- withr::local_tempdir()
    second <- withr::local_tempdir()
    h1 <- prep$writeRollup(prep$rollupTmtPsms(handPsms(), ann), first, "R0")
    h2 <- prep$writeRollup(prep$rollupTmtPsms(handPsms(), ann), second, "R0")
    for (f in c(paste0("mixture", 1:5, ".tsv"), "steps.tsv", "rollup-hashes.tsv")) {
        a <- readBin(file.path(first, f), "raw", 1e6)
        b <- readBin(file.path(second, f), "raw", 1e6)
        expect_identical(a, b)
    }
    expect_identical(h1, h2)
    expect_equal(nrow(h1), 5L)
    expect_equal(
        h1$sha256[[1L]], digest::digest(file = file.path(first, "mixture1.tsv"), algo = "sha256")
    )
    header <- strsplit(readLines(file.path(first, "mixture1.tsv"), n = 1L), "\t", fixed = TRUE)[[1L]]
    expect_equal(header, c("Accession", sprintf("Abundance: F1: %s, Sample", CH)))
})

test_that("the per-injection roll-up keeps the three technical runs apart (KIT-296 3.3)", {
    prep <- loadPrep()
    roll <- prep$rollupTmtPsms(handPsms(), annotationOf(prep), "R0", per_injection = TRUE)
    expect_length(roll$tables, 15L)
    expect_equal(
        names(roll$tables)[1:4], c("mixture1_run1", "mixture1_run2", "mixture1_run3", "mixture2_run1")
    )
    expect_equal(vals(roll$tables$mixture1_run1, "P1"), 100 * (1:10))
    expect_equal(vals(roll$tables$mixture1_run2, "P1"), 200 * (1:10))
    expect_equal(vals(roll$tables$mixture1_run3, "P1"), 300 * (1:10))
    expect_equal(nrow(roll$tables$mixture3_run2), 0L)
})

# A state with 20 UPS accessions (Q0001ups to Q0020ups), five of whose bases are also seen as HeLa
# proteins, and two further HeLa proteins; mixture 1 only.
truthPsms <- function() {
    rows <- list()
    for (i in 1:20) {
        rows[[length(rows) + 1L]] <- psmRow(
            scan = i, acc = sprintf("Q%04dups", i),
            marked = if (i <= 10) "Sigma UPS;UPS Unique" else "Sigma UPS"
        )
    }
    for (i in 1:5) {
        rows[[length(rows) + 1L]] <- psmRow(scan = 100 + i, acc = sprintf("Q%04d", i))
    }
    rows <- c(rows, list(
        psmRow(scan = 200, acc = "H1"), psmRow(scan = 201, acc = "H2"),
        psmRow(t = 2, scan = 1, acc = "H1"), psmRow(t = 3, scan = 1, acc = "H1")
    ))
    bind(rows)
}

installState <- function(prep, state) {
    dir <- withr::local_tempdir(.local_envir = parent.frame())
    prep$.k162$state[[normalizePath(dir, mustWork = FALSE)]] <- state
    prep$.k162$data_dir <- dir
    dir
}

test_that("the truth: every UPS key is a positive, the unique subset by marker and by rule", {
    prep <- loadPrep()
    state <- prep$buildState(truthPsms(), annotationOf(prep))
    tables <- prep$truthTables(state)
    expect_equal(names(tables), prep$CONTRASTS)
    tab <- tables[["L1-L05"]]
    expect_equal(nrow(tab), 27L)
    expect_equal(sum(tab$ups), 20L)
    expect_true(all(tab$class[tab$ups] == "changed"))
    expect_true(all(tab$class[!tab$ups] == "null"))
    expect_true(all(tab$expected[!tab$ups] == 0))
    expect_equal(tab$expected[tab$ups][[1L]], 1)
    # The flags: marker on the first ten, the rule false where the base accession is also seen.
    ups <- tab[tab$ups, ]
    expect_equal(sum(ups$unique_marker), 10L)
    expect_equal(sum(ups$unique_rule), 15L)
    expect_false(any(ups$unique_rule[ups$key %in% sprintf("Q%04dups", 1:5)]))
    expect_true(all(is.na(tab$unique_fasta)))
    expect_equal(tab$accuracy_positive, tab$unique_marker)
    expect_equal(
        tables[["L1-L05"]]$accuracy_positive,
        prep$truthTables(state, "marker")[["L1-L05"]]$accuracy_positive
    )
    expect_equal(prep$truthTables(state, "rule")[["L1-L05"]]$accuracy_positive, tab$unique_rule)
    expect_error(prep$truthTables(state, "fasta"), class = "val_truth_invalid")
    # Expected values: the log2 of the weighed amounts (ticket 6.3, to the five decimals printed there).
    exp1 <- \(contrast) tables[[contrast]]$expected[tables[[contrast]]$ups][[1L]]
    expect_equal(exp1("L0667-L05"), log2(333 / 250))
    expect_lt(abs(exp1("L0667-L05") - 0.41359), 1e-5)
    expect_lt(abs(exp1("L1-L0667") - 0.58641), 1e-5)
    expect_equal(exp1("L05-L0125"), 2)
    expect_lt(abs(exp1("L0667-L0125") - 2.41359), 1e-5)
    expect_equal(exp1("L1-L0125"), 3)
    # The authors' list, when available.
    with_fasta <- prep$buildState(truthPsms(), annotationOf(prep), sprintf("Q%04dups", 8:12))
    fa <- prep$truthTables(with_fasta, "fasta")[["L1-L05"]]
    expect_equal(sum(fa$unique_fasta), 5L)
    expect_equal(fa$accuracy_positive, fa$unique_fasta)
})

test_that("the floor of 15 scored positives stops the preparation (ticket 6.3)", {
    prep <- loadPrep()
    few <- bind(list(
        bind(lapply(1:10, \(i) psmRow(scan = i, acc = sprintf("Q%04dups", i), marked = "Sigma UPS"))),
        psmRow(scan = 50, acc = "H1"), psmRow(t = 2, scan = 1, acc = "H1"),
        psmRow(t = 3, scan = 1, acc = "H1")
    ))
    state <- prep$buildState(few, annotationOf(prep))
    expect_error(prep$truthTables(state), class = "val_truth_invalid")
})

test_that("inTaxon, featureKey and suppliedControls follow the accession naming", {
    prep <- loadPrep()
    expect_equal(prep$inTaxon(c("P12345", "P02768ups", "P02768"), 9606), c(TRUE, FALSE, TRUE))
    expect_error(prep$inTaxon("P12345", 10090), class = "val_spec_invalid")
    installState(prep, prep$buildState(truthPsms(), annotationOf(prep)))
    mapped <- prep$featureKey(c("Q0001ups", "H1", "ZZ9"), "legacy")
    expect_equal(mapped$status, c("ok", "ok", "unmapped"))
    expect_equal(mapped$key, c("Q0001ups", "H1", "ZZ9"))
    expect_equal(prep$featureKey("ZZ9", "baseline")$status, "ok")
    expect_equal(prep$featureKey("ZZ9", NA_character_)$status, "ok")
    ctl <- prep$suppliedControls(c("Q0001ups", "H1", "H2", "Q0003", "ZZ9"))
    expect_equal(ctl$controls, c("H1", "H2", "Q0003"))
    expect_equal(ctl$n_matched, 3L)
    expect_equal(ctl$share_matched, 3 / 5)
    expect_false(ctl$table$is_control[[1L]])
    expect_true(all(nzchar(ctl$table$reason[!ctl$table$is_control])))
    expect_equal(ctl$table$class[[5L]], NA_character_)
})

test_that("the design: importer run names, groups, replicates and the 150-sample variant", {
    prep <- loadPrep()
    ann <- annotationOf(prep, 1:5)
    d <- prep$tmtDesign(ann, 1:5)
    expect_equal(nrow(d), 50L)
    expect_equal(as.vector(table(d$group)[prep$GROUPS]), rep(10L, 5L))
    expect_equal(d$run[d$sample == "b1_126_sample"], "b1_126_Sample")
    expect_equal(d$group[d$sample == "b2_127n_sample"], "L05")
    expect_equal(d$group[d$sample == "b5_131_sample"], "Norm")
    expect_setequal(d$replicate[d$group == "L1"], 1:10)
    expect_false("tech_rep_group" %in% names(d))
    tech <- prep$tmtDesign(ann, 1:5, per_injection = TRUE)
    expect_equal(nrow(tech), 150L)
    expect_equal(max(tech$batch), 15L)
    # b4 is the first injection of mixture 2 (files in mixture, run order).
    expect_equal(unique(tech$mixture[tech$batch == 4L]), 2L)
    expect_equal(unique(tech$injection[tech$batch == 4L]), 1L)
    blocks <- table(tech$tech_rep_group)
    expect_length(blocks, 50L)
    expect_true(all(blocks == 3L))
    # The three injections of a unit share one replicate number.
    per_block <- tapply(tech$replicates, tech$tech_rep_group, \(x) length(unique(x)))
    expect_true(all(per_block == 1L))
    expect_equal(nrow(prep$tmtDesign(ann[ann$mixture != 3L, ], c(1L, 2L, 4L, 5L))), 40L)
})

test_that("the unit generator: five deletion units drop one mixture each, and the lifecycle units", {
    prep <- loadPrep()
    specs <- prep$UNIT_SPECS
    expect_equal(specs$unit, c("R0-full", paste0("R0-m", 1:5), "l30", "l30-m3"))
    del <- specs[specs$unit_role == "deletion", ]
    expect_equal(del$group_of, c(rep("R0-full", 5), "l30"))
    for (m in 1:5) {
        kept <- as.integer(strsplit(specs$mixtures[specs$unit == paste0("R0-m", m)], ";")[[1L]])
        expect_equal(kept, setdiff(1:5, m))
    }
    expect_equal(specs$mixtures[specs$unit == "l30"], "1;2;3")
    expect_equal(specs$mixtures[specs$unit == "l30-m3"], "1;2")
    expect_equal(specs$class[specs$unit %in% c("l30", "l30-m3")], c("lifecycle", "lifecycle"))
    # Each deletion drops both channels of every group of one mixture (2 per group).
    ann <- annotationOf(prep, 1:5)
    full <- prep$tmtDesign(ann, 1:5)
    gone <- prep$tmtDesign(ann[ann$mixture != 3L, ], c(1L, 2L, 4L, 5L))
    expect_equal(as.vector(table(full$group)) - as.vector(table(gone$group)), rep(2L, 5))
})

test_that("the search FASTA copies the human entry under the UPS accession, or takes the deposit", {
    prep <- loadPrep()
    data_dir <- withr::local_tempdir()
    dir.create(file.path(data_dir, prep$INPUT_DATASET))
    human <- file.path(data_dir, prep$INPUT_DATASET, prep$INPUT_FILES[["fasta_human"]])
    writeLines(c(">sp|Q0001|AAAA_HUMAN Some protein OS=Homo sapiens", "MKV", "LLK",
                 ">sp|Q0002|BBBB_HUMAN Another OS=Homo sapiens", "MAA"), human)
    work <- withr::local_tempdir()
    out <- prep$writeSearchFasta(data_dir, work, c("Q0001ups", "Q0009ups"))
    lines <- readLines(out$path)
    expect_equal(out$source, "fallback")
    expect_equal(out$missing, "Q0009ups")
    expect_true(">sp|Q0001ups|AAAA_HUMAN_UPS Some protein OS=Homo sapiens" %in% lines)
    expect_equal(lines[which(lines == ">sp|Q0001ups|AAAA_HUMAN_UPS Some protein OS=Homo sapiens") + 1L], "MKV")
    expect_equal(sum(grepl("^>", lines)), 3L)
    # The deposited file, when it holds every UPS accession.
    writeLines(c(">sp|Q0001ups|AAAA_HUMAN_UPS x", "MKV", ">sp|Q0009ups|ZZZZ_HUMAN_UPS y", "MAA"),
               file.path(data_dir, prep$INPUT_DATASET, prep$INPUT_FILES[["fasta_ups"]]))
    dep <- prep$writeSearchFasta(data_dir, work, c("Q0001ups", "Q0009ups"), "deposited")
    expect_equal(dep$source, "deposited")
    expect_equal(sum(grepl("^>", readLines(dep$path))), 4L)
    nope <- prep$writeSearchFasta(data_dir, work, c("Q0001ups", "Q0777ups"), "deposited")
    expect_match(nope$source, "^fallback")
})

# A data directory in the layout of the harness: <data_dir>/zenodo14767905/<file>, with 15 runs and
# 20 UPS plus 5 HeLa accessions in every run.
makeDataDir <- function(prep) {
    data_dir <- withr::local_tempdir(.local_envir = parent.frame())
    folder <- file.path(data_dir, prep$INPUT_DATASET)
    dir.create(folder)
    ups <- sprintf("Q%04dups", 1:20)
    hela <- sprintf("H%d", 1:5)
    utils::write.csv(synAnnotationFile(), file.path(folder, prep$INPUT_FILES[["annotation"]]),
                     row.names = FALSE)
    rows <- list()
    scan <- 0
    for (m in 1:5) {
        for (t in 1:3) {
            for (i in seq_along(c(ups, hela))) {
                scan <- scan + 1
                rows[[length(rows) + 1L]] <- psmRow(
                    m = m, t = t, scan = scan, acc = c(ups, hela)[[i]],
                    marked = if (i <= 20) "Sigma UPS" else "",
                    vals = 1000 + 10 * i + (1:10)
                )
            }
        }
    }
    utils::write.table(bind(rows), file.path(folder, prep$INPUT_FILES[["psms"]]), sep = "\t",
                       quote = FALSE, row.names = FALSE)
    writeLines(
        c(">sp|Q0001|AAAA_HUMAN Some protein OS=Homo sapiens", "MKV", ">sp|H1|HHHH_HUMAN x", "MAA"),
        file.path(folder, prep$INPUT_FILES[["fasta_human"]])
    )
    data_dir
}

test_that("prepareInputs builds the units, the files and the counts (end to end, synthetic)", {
    prep <- loadPrep()
    data_dir <- makeDataDir(prep)
    work <- withr::local_tempdir()
    res <- prep$prepareInputs(data_dir, work)
    expect_equal(names(res$units), c("R0-full", "tmt_tech-full"))
    expect_equal(nrow(res$features), 25L)
    counts <- stats::setNames(res$counts$value, res$counts$item)
    expect_equal(counts[["protein_groups"]], 25)
    expect_equal(counts[["keys_ups"]], 20)
    expect_equal(counts[["runs_parsed"]], 15)
    expect_true(file.exists(file.path(work, "prepare-counts.tsv")))
    expect_true(file.exists(file.path(work, "units-R0.tsv")))
    expect_true(file.exists(file.path(work, "search.fasta")))
    full <- res$units[["R0-full"]]
    tech <- res$units[["tmt_tech-full"]]
    expect_equal(sort(utils::unzip(full$files$search_results, list = TRUE)$Name),
                 paste0("mixture", 1:5, ".tsv"))
    expect_length(utils::unzip(tech$files$search_results, list = TRUE)$Name, 15L)
    expect_equal(nrow(full$design), 50L)
    expect_equal(nrow(tech$design), 150L)
    expect_equal(full$import_tool, "pd_tmt")
    # The runner's call: no technical replicates for the main set, the declared block for tmt_tech.
    call_full <- prep$workflowCall(full)
    expect_equal(call_full$script_args$route, "prot_tmt")
    expect_equal(names(call_full$design), c("sample", "group"))
    expect_true(call_full$forced_inputs$mixed_species_fasta)
    expect_false(call_full$technical_replicates)
    expect_length(call_full$script_args$contrasts, 6L)
    expect_equal(call_full$script_args$contrasts[[1L]], c("L1", "L05"))
    call_tech <- prep$workflowCall(tech)
    expect_equal(names(call_tech$design), c("sample", "group", "tech_rep_group", "replicates"))
    expect_true(call_tech$technical_replicates)
    # The baseline input has one column per sample and one row per accession.
    quant <- utils::read.delim(full$files$baseline_quant, check.names = FALSE)
    expect_equal(dim(quant), c(25L, 51L))
    expect_setequal(names(quant)[-1L], full$design$sample)
    # The key universe is scored through featureKey and the accession rule through inTaxon.
    expect_true(all(prep$featureKey(res$features$feature_id, "legacy")$status == "ok"))
    expect_equal(sum(prep$inTaxon(res$features$feature_id, 9606)), 5L)
    # Deletion and lifecycle units are built when named; the batch numbers follow the file order.
    more <- prep$prepareInputs(data_dir, work, datasets = "tmt", unit_ids = c("R0-m3", "l30-m3"))
    expect_equal(nrow(more$units[["R0-m3"]]$design), 40L)
    expect_equal(nrow(more$units[["l30-m3"]]$design), 20L)
    expect_equal(more$units[["R0-m3"]]$group_of, "R0-full")
    expect_true("b4_131_sample" %in% more$units[["R0-m3"]]$design$sample)
    expect_error(
        prep$prepareInputs(data_dir, work, unit_ids = "nope"), class = "val_spec_invalid"
    )
})

