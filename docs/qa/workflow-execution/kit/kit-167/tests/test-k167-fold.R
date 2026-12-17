# The mapping audit's fold-ins (K167M-01, 02, 03, 10, 13, 15), written to fail on the code before them
# (shown in the same run by the split against the commit before the fold-ins).

sc <- k167Source("score-k167.R")
ck <- k167Source("checks.R")
gen <- k167Source("construct-v8.R")

test_that("T-M01-1: a construction's truth class carries the rate and the indel of each divergent protein", {
    ref <- toyReference()
    elig <- ref[nchar(ref$sequence) >= 30L, ]
    main <- gen$k167Construct(ref, seed = 20261124L, kind = "main", groups = gen$k167Groups(elig))
    tr <- main$truth
    kind <- sub("\\|.*$", "", tr$class)
    div <- kind %in% c("a", "b", "c_orig", "c_copy", "e", "f", "grp")
    expect_true(any(kind == "a") && any(kind == "c_orig"))
    expect_identical(sc$k167ClassRate(tr$class[div]), tr$rate[div])
    expect_identical(sc$k167ClassIndel(tr$class[div]), as.integer(tr$indel[div]))
    expect_true(all(is.na(sc$k167ClassRate(tr$class[kind == "d"]))))
    expect_identical(sub("^.*\\|", "", tr$class), tr$source)
})

test_that("T-M01-2: E8a and E8c count only the rates up to 10 percent; the per-rate rows carry the 20 percent", {
    calls <- data.frame(
        key = sprintf("s%d", 1:6),
        class = c("a|r02|i0|P1", "a|r10|i1|P2", "a|r20|i0|P3", "a|r20|i1|P4", "c_orig|r05|i0|P5", "a|r05|i0|P6"),
        called = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE), partner = c("P1", "Q", "Q", "P4", "P5", NA),
        pident = c(99, 90, 70, 70, 95, NA), status = "x", cand = NA, stringsAsFactors = FALSE)
    a <- sc$k167E8a(calls)
    expect_identical(c(a$calls, a$wrong), c(3L, 1L))                 # r02, r10, c_orig r05; not the two r20 calls
    expect_identical(a$fields[["calls_r20"]], 2L)
    expect_identical(a$fields[["wrong_r20"]], 1L)
    expect_identical(a$fields[["calls_i1"]], 1L)                      # indel rows: rates up to 10 percent
    c1 <- sc$k167E8c(calls)
    expect_identical(c(c1$n, c1$right), c(4L, 2L))                    # r02, r10, r05 and the uncalled r05; not r20
    expect_identical(c1$fields[["n_r20"]], 2L)
    expect_identical(c1$fields[["right_r20"]], 1L)
    st <- sc$k167FieldText(a$fields)
    expect_match(st, "calls_r20=2;wrong_r20=1")
    expect_identical(unname(sc$k167ParseCounts(paste0("calls=3;wrong=1;events=1;", st))[["wrong_r20"]]), 1L)
})

test_that("T-M02-1: in the disjoint construction members of identical and contained groups are class grp, outside E8h", {
    ref <- toyReference()
    elig <- ref[nchar(ref$sequence) >= 30L, ]
    groups <- gen$k167Groups(elig)
    seen_grp <- FALSE
    for (seed in 20261124:20261140) {
        d <- gen$k167Construct(ref, seed = seed, kind = "disjoint", groups = groups)
        kind <- sub("\\|.*$", "", d$truth$class)
        src <- sub("^.*\\|", "", d$truth$class)
        expect_false(any(kind == "h1" & src %in% groups$accession))
        expect_true(all(kind[src %in% groups$accession] == "grp"))
        seen_grp <- seen_grp || any(kind == "grp")
        calls <- data.frame(key = d$truth$key, class = d$truth$class, called = TRUE, partner = "R1", pident = 99,
                            status = "one_to_one", cand = NA, stringsAsFactors = FALSE)
        expect_identical(sc$k167E8h(calls)$n, sum(kind == "h1"))
    }
    expect_true(seen_grp)                                             # the check is not vacuous
})

test_that("T-M10-1: the V8 kernel carries map_status (and a candidate top hit) in call_statistic; E8d reads it", {
    env <- k167Source("checks.R")
    env$k167ReferenceList <- function(...) list()
    seen <- NULL
    env$k167Map <- function(strain_faa, reference, header_classes = NULL, ...) {
        seen <<- header_classes
        list(mapping = data.frame(
            strain_accession = c("s1", "s2", "s3"), map_status = c("one_to_one", "below_threshold", "many_to_one"),
            reference_accession_used = c("P1", NA, "P2"), pident = c(90, NA, 80),
            top_hit_is_candidate = c(TRUE, FALSE, TRUE), stringsAsFactors = FALSE))
    }
    env$k167AccOrder <- sc$k167AccOrder
    out <- env$k167KernelV8("s.faa", "r.faa", "x")
    expect_identical(out$call_statistic, c("one_to_one|cand", "below_threshold", "many_to_one|cand"))
    expect_identical(seen, "plain")                                   # V8's constructions have plain headers (K167M-03)
    rows <- data.frame(key = c("s1", "s2", "s3"), class = c("c_orig|r05|i0|X", "f|r05|i0|Y", "c_copy|r05|i0|X"),
                       estimate = c(1L, NA, 2L), called_own = out$called_own, p = out$p,
                       call_statistic = out$call_statistic, stringsAsFactors = FALSE)
    calls <- sc$k167RowsToCalls(rows)
    expect_identical(calls$status, c("one_to_one", "below_threshold", "many_to_one"))
    expect_identical(calls$cand, c(TRUE, FALSE, TRUE))
    d <- sc$k167E8d(calls)
    expect_identical(sum(d$n), 3L)
    expect_identical(sum(d$n_as_expected), 3L)                        # c_orig one_to_one, f below_threshold, c_copy many_to_one
})

test_that("T-M03-1: k167Map leaves the header classes to the package unless an arm names them", {
    got <- list()
    fake <- function(...) { got[[length(got) + 1L]] <<- names(list(...)); "ok" }
    ck$k167Map("s.faa", list(), resolver = fake)
    ck$k167Map("s.faa", list(), header_classes = "uniprot", resolver = fake)
    expect_false("header_classes" %in% got[[1L]])
    expect_true("header_classes" %in% got[[2L]])
})

test_that("T-M13-1: V1 (ii) excludes the contained protein only; a container that is not self-paired is counted", {
    prot <- data.frame(accession = c("P4", "P5"), length = c(90L, 100L), stringsAsFactors = FALSE)
    groups <- data.frame(accession = c("P4", "P5"), group = "CP4", kind = "contained", stringsAsFactors = FALSE)
    mp <- data.frame(strain_accession = c("P4", "P5"), reference_accession = c("P5", NA),
                     reference_accession_used = c("P5", NA), map_status = c("one_to_one", "many_to_one"),
                     stringsAsFactors = FALSE)
    v <- ck$k167V1(mp, groups, prot)
    expect_identical(v$self_missing, 1L)             # P5, the container, is not one_to_one with itself
    expect_identical(v$wrong_partner, 1L)            # P4 (contained) is paired with P5: a wrong partner, outside (ii)
})

test_that("T-M15-1: V9's control restores the caller's random state", {
    set.seed(99)
    before <- .Random.seed
    ref_order <- sprintf("L%02d", 1:40)
    pairs <- data.frame(strain = sprintf("S%02d", 1:40), ref = ref_order, stringsAsFactors = FALSE)
    invisible(sc$k167V9Control(pairs, sprintf("S%02d", 1:40), ref_order, seed = 5L))
    expect_identical(.Random.seed, before)
})

test_that("T-M10-2: the counted units table has 40 units and no seed 0; the lifecycle table holds only SF370 seed 0", {
    cu <- gen$k167CountedUnits()
    lu <- gen$k167LifecycleUnits()
    expect_identical(nrow(cu), 40L)
    expect_false(any(cu$seed_index == 0L))
    expect_identical(anyDuplicated(cu$unit), 0L)
    expect_identical(sort(unique(cu$reference)), sort(gen$K167_V8_REFERENCES))
    expect_identical(lu$unit, c("UP000000750_s0_main", "UP000000750_s0_disjoint"))
    expect_identical(length(intersect(cu$unit, lu$unit)), 0L)
    expect_identical(gen$k167ConstructionSeed(4L, 0L), 20261163L)
})

test_that("T-M10-3: a construction has four LF-byte hashed files, the arm check passes on a regeneration and stops on a changed byte", {
    ref <- toyReference()
    elig <- ref[nchar(ref$sequence) >= 30L, ]
    g <- gen$k167Groups(elig)
    con <- gen$k167Construct(ref, seed = 20261124L, kind = "main", groups = g)
    h <- gen$k167ConstructionHashes(con, "UP000000750", 2L, "main")
    expect_identical(h$role, c("strain", "reference", "truth", "removed"))
    expect_identical(h$file[[1L]], "UP000000750_s2_main.strain.faa")
    expect_false(any(grepl("\r", unlist(gen$k167ConstructionText(con)), fixed = TRUE)))
    expect_identical(h$sha256, gen$k167ConstructionHashes(
        gen$k167Construct(ref, seed = 20261124L, kind = "main", groups = g), "UP000000750", 2L, "main")$sha256)
    expect_silent(gen$k167VerifyConstruction(con, h, "UP000000750", 2L, "main"))
    con$truth$class[[1L]] <- paste0(con$truth$class[[1L]], "x")
    expect_error(gen$k167VerifyConstruction(con, h, "UP000000750", 2L, "main"), "truth")
    d <- tempfile()
    w <- gen$k167WriteConstruction(gen$k167Construct(ref, seed = 20261124L, kind = "main", groups = g), d,
                                   "UP000000750", 2L, "main")
    expect_identical(unname(vapply(file.path(d, w$file), function(f) digest::digest(file = f, algo = "sha256"), "")),
                     w$sha256)
})

test_that("T-M10-4: k167E8Decide takes its units from the counted units table", {
    f7 <- k167Source("gate-f7.R")
    tab <- tempfile(fileext = ".tsv")
    utils::write.table(data.frame(unit = c("u01", "u02")), tab, sep = "\t", quote = FALSE, row.names = FALSE)
    p <- tempfile(fileext = ".tsv")
    rows <- data.frame(unit = c("u01", "u02", "u99"), metric = "e8c", status = c("n=100;right=99", "n=100;right=98", "n=100;right=10"),
                       stringsAsFactors = FALSE)
    utils::write.table(rows, p, sep = "\t", quote = FALSE, row.names = FALSE)
    a <- f7$k167E8Decide(p, units = tab)
    b <- f7$k167E8Decide(p, units = c("u01", "u02"))
    expect_identical(a$e8c$n, 200L)
    expect_identical(a$e8c$x, b$e8c$x)
})
