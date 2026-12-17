# B4: hand-computed cases for score-k167.R and checks.R, written before them (section 12, 6.4,
# K167P-09): the ten-protein construction with a class (b) protein paired one_to_one with a class
# (g) paralogue (E8b, not E8a); V9's share and its 20 delete-one values on a 40-locus case with two
# inversions; V1 on a three-protein group.

sc <- k167Source("score-k167.R")

tenCalls <- function() {
    data.frame(
        key = sprintf("s%02d", 1:10),
        class = c("a|r05|i0|P01", "a|r05|i0|P02", "a|r10|i1|P03", "a|r10|i0|P04", "a|r02|i0|P05",
                  "a|r02|i1|P06", "b|r05|i0|P07", "b|r05|i0|P08", "c_orig|r05|i0|P09", "c_copy|r05|i0|P09"),
        called = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE),
        partner = c("P01", "P02", "P03", "P05", "P04", NA, "G1", NA, "P09", NA),
        pident = c(99, 98, 97, 96, 95, NA, 55, NA, 94, NA),
        status = c("one_to_one", "one_to_one", "one_to_one", "one_to_one", "one_to_one", "one_way",
                   "one_to_one", "below_threshold", "one_to_one", "many_to_one"),
        stringsAsFactors = FALSE)
}

test_that("T-HAND-1: the class (b) protein paired with a class (g) paralogue is in E8b and not in E8a", {
    calls <- tenCalls()
    a <- sc$k167E8a(calls)
    expect_identical(a$calls, 6L)          # s01..s05 and the c original s09
    expect_identical(a$wrong, 2L)          # s04 and s05, a swap
    expect_identical(a$events, 1L)
    expect_setequal(a$wrong_keys, c("s04", "s05"))
    expect_false("s07" %in% a$wrong_keys)
    b <- sc$k167E8b(calls, paralogue_left = "s07")
    expect_identical(b$n, 2L)
    expect_identical(b$called, 1L)
    expect_identical(b$n_left, 1L)
    expect_identical(b$called_left, 1L)
    c1 <- sc$k167E8c(calls)
    expect_identical(c1$n, 7L)             # s01..s06 and s09
    expect_identical(c1$right, 4L)         # s01, s02, s03, s09
})

test_that("T-HAND-2: wrong-partner events are the components over the source accessions; the limit is over events", {
    a <- sc$k167E8a(tenCalls())
    ev <- sc$k167EventLimit(n_calls = 4695L, n_wrong = 14L, events = 7L)
    expect_equal(ev$m, 2)
    expect_identical(ev$n_eff, 2347L)
    expect_equal(ev$upper, stats::qbeta(0.975, 8, 2347 - 7), tolerance = 1e-12)
    expect_equal(sc$k167ExactUpper(0L, 4695L), 0.000786, tolerance = 0.01)   # 0.079 percent (6.4)
    expect_equal(sc$k167ExactUpper(14L, 4695L), 0.004998, tolerance = 0.005)   # 0.4998 percent (6.4)
    expect_equal(a$events, 1L)
    # three wrong calls in a chain of three sources are one event, an unrelated one is another
    wr <- data.frame(source = c("A", "B", "C", "X"), partner = c("B", "C", "A", "Y"))
    expect_identical(sc$k167WrongEvents(wr), 2L)
    cp <- sc$k167ExactCI(2L, 6L)
    expect_equal(cp[["lower"]], stats::qbeta(0.025, 2, 5), tolerance = 1e-12)
    expect_equal(cp[["upper"]], stats::qbeta(0.975, 3, 4), tolerance = 1e-12)
})

test_that("T-HAND-3: E8h counts every call and the identity floors, E8d the expected statuses", {
    h <- data.frame(key = c("h1", "h2", "h3", "h4"), class = paste0("h1|X", 1:4),
                    called = c(TRUE, TRUE, TRUE, FALSE), partner = c("R1", "R2", "R3", NA),
                    pident = c(45, 70, 90, NA), status = c("one_to_one", "one_to_one", "one_to_one", "no_hit"),
                    stringsAsFactors = FALSE)
    e <- sc$k167E8h(h)
    expect_identical(c(e$n, e$called), c(4L, 3L))
    expect_identical(vapply(c(40, 60, 80), function(f) sc$k167E8h(h, floor = f)$called, 1L), c(3L, 2L, 1L))
    d <- sc$k167E8d(tenCalls())
    expect_identical(sum(d$n), 2L)                       # c_orig and c_copy; no d, e, f here
    expect_identical(sum(d$n_as_expected), 2L)
    bad <- tenCalls()
    bad$status[10L] <- "one_to_one"
    expect_identical(sum(sc$k167E8d(bad)$n_as_expected), 1L)
})

# 40 loci in a circle; the strain order has two inversions ([5..12] and [25..30]); genes 7 and 21
# have no one_to_one partner; gene 20 is re-paired to locus 35 (a wrong pair).
v9Case <- function() {
    ref_order <- sprintf("L%02d", 1:40)
    idx <- c(1:4, 12:5, 13:24, 30:25, 31:40)
    strain_order <- sprintf("S%02d", idx)
    pairs <- data.frame(strain = sprintf("S%02d", setdiff(1:40, c(7, 21))), stringsAsFactors = FALSE)
    pairs$ref <- sub("S", "L", pairs$strain)
    pairs$ref[pairs$strain == "S20"] <- "L35"
    list(pairs = pairs, strain_order = strain_order, ref_order = ref_order)
}

test_that("T-HAND-4: V9's support and its 20 delete-one values on the 40-locus, two-inversion case", {
    x <- v9Case()
    v <- sc$k167V9(x$pairs, x$strain_order, x$ref_order, blocks = 20L)
    expect_identical(v$n, 38L)
    supported <- x$pairs$strain[v$support %in% TRUE]
    expect_identical(sort(setdiff(x$pairs$strain, supported)), "S20")
    expect_equal(v$share, 37 / 38, tolerance = 1e-12)
    expect_identical(length(v$deletions), 20L)
    want <- rep(35 / 36, 20L)
    want[c(5L, 11L)] <- 36 / 37        # blocks holding the unpaired genes 7 and 21 (one pair each)
    want[10L] <- 1                     # the block holding the unsupported pair (genes 19 and 20)
    expect_equal(v$deletions, want, tolerance = 1e-12)
    expect_identical(v$blocks[x$pairs$strain == "S20"], 10L)
})

test_that("T-HAND-5: a pair with fewer than two one_to_one neighbours is outside V9", {
    ref_order <- sprintf("L%02d", 1:4)
    strain_order <- sprintf("S%02d", 1:4)
    pairs <- data.frame(strain = c("S01", "S02"), ref = c("L01", "L02"), stringsAsFactors = FALSE)
    v <- sc$k167V9(pairs, strain_order, ref_order, blocks = 2L)
    expect_identical(v$n, 0L)
    expect_true(is.na(v$share))
})

test_that("T-HAND-6: V1 on a three-protein group (P2 and P3 identical)", {
    ck <- k167Source("checks.R")
    prot <- data.frame(accession = c("P1", "P2", "P3"), length = c(120L, 90L, 90L), stringsAsFactors = FALSE)
    groups <- data.frame(accession = c("P2", "P3"), group = "g1", kind = "identical", stringsAsFactors = FALSE)
    ok <- data.frame(strain_accession = c("P1", "P2", "P3"), reference_accession = c("P1", "P2;P3", "P2;P3"),
                     reference_accession_used = c("P1", NA, NA), map_status = c("one_to_one", "tie", "tie"),
                     stringsAsFactors = FALSE)
    v <- ck$k167V1(ok, groups, prot)
    expect_identical(v$wrong_partner, 0L)
    expect_identical(v$self_missing, 0L)
    expect_identical(v$group_not_tie, 0L)
    expect_identical(v$unlisted_long, 0L)
    swapped <- ok
    swapped$reference_accession_used[1L] <- "P2"
    expect_identical(ck$k167V1(swapped, groups, prot)$wrong_partner, 1L)
    notie <- ok
    notie$map_status[2L] <- "one_to_one"
    notie$reference_accession_used[2L] <- "P2"
    expect_identical(ck$k167V1(notie, groups, prot)$group_not_tie, 1L)
    nohit <- ok
    nohit$map_status[1L] <- "no_hit"
    nohit$reference_accession_used[1L] <- NA
    r <- ck$k167V1(nohit, groups, prot)
    expect_identical(r$unlisted_long, 1L)          # P1 has 120 residues: over the 50-residue bound
    expect_identical(r$no_self_hit$accession, "P1")
})
