# B1's generator invariants (K167P-09), written before construct-v8.R: class membership, the
# disjoint halves, class sizes, rate and indel shares, copy divergence, determinism, hidden sources.

ref <- toyReference()
elig <- ref[nchar(ref$sequence) >= 30L, ]
gen <- k167Source("construct-v8.R")
groups <- gen$k167Groups(elig)
main <- gen$k167Construct(ref, seed = 20261124L, kind = "main", groups = groups)
disj <- gen$k167Construct(ref, seed = 20261124L, kind = "disjoint", groups = groups)
srcOf <- function(tr) sub("^.*\\|", "", tr$class)
kindOf <- function(tr) sub("\\|.*$", "", tr$class)

test_that("T-GEN-1: class (b) sources are absent from R' and present in S; class (g) are absent from S", {
    rem <- main$removed
    expect_true(all(rem$accession[rem$class == "b"] %in% setdiff(elig$accession, main$reference$accession)))
    expect_false(any(rem$accession[rem$class == "g"] %in% setdiff(elig$accession, main$reference$accession)))
    expect_true(all(rem$accession[rem$class == "b"] %in% srcOf(main$truth)[kindOf(main$truth) == "b"]))
    expect_false(any(rem$accession[rem$class == "g"] %in% unlist(strsplit(srcOf(main$truth), ";"))))
    expect_true(all(rem$accession[rem$class == "g"] %in% main$reference$accession))
    expect_true(all(srcOf(main$truth)[kindOf(main$truth) == "a"] %in% main$reference$accession))
})

test_that("T-GEN-2: the disjoint halves partition the eligible reference", {
    s <- unique(srcOf(disj$truth))
    r <- disj$reference$accession
    expect_identical(length(intersect(s, r)), 0L)
    expect_setequal(c(s, r), elig$accession)
    expect_true(all(kindOf(disj$truth) %in% c("h1", "grp")))
    expect_true(abs(length(s) - length(r)) <= 1L)
})

test_that("T-GEN-3: class sizes follow 6.4 and short proteins are left out", {
    n <- nrow(elig)
    expect_identical(sum(main$removed$class == "b"), as.integer(round(0.1 * n)))
    expect_identical(sum(main$removed$class == "g"), as.integer(round(0.1 * n)))
    k <- kindOf(main$truth)
    expect_identical(sum(k == "c_copy"), 50L)
    expect_identical(sum(k == "c_orig"), 50L)
    expect_identical(sum(k == "d"), 25L)
    expect_identical(sum(k == "e"), 50L)
    expect_identical(sum(k == "f"), 25L)
    expect_false(any(unlist(strsplit(srcOf(main$truth), ";")) %in% ref$accession[nchar(ref$sequence) < 30L]))
    expect_true(all(nchar(main$strain$sequence) >= 1L))
    gm <- k == "grp"
    expect_true(all(srcOf(main$truth)[gm] %in% groups$accession))
    expect_false(any(srcOf(main$truth)[!gm & k != "d"] %in% groups$accession))
})

test_that("T-GEN-4: each rate and the indel share are within a binomial tolerance", {
    single <- main$truth[kindOf(main$truth) %in% c("a", "b", "c_orig", "grp"), ]
    n <- nrow(single)
    tol <- function(p) 4 * sqrt(n * p * (1 - p))
    for (r in c(0.02, 0.05, 0.1, 0.2)) {
        expect_lt(abs(sum(single$rate == r) - n / 4), tol(0.25))
    }
    expect_lt(abs(sum(single$indel) - 0.2 * n), tol(0.2))
})

test_that("T-GEN-5: a class (a) copy differs from its source at the assigned rate", {
    a <- main$truth[kindOf(main$truth) == "a" & !main$truth$indel, ]
    a <- a[seq_len(60L), ]
    srcseq <- stats::setNames(ref$sequence, ref$accession)
    ss <- stats::setNames(main$strain$sequence, main$strain$id)
    d <- vapply(seq_len(nrow(a)), function(i) hamming(ss[[a$key[[i]]]], srcseq[[srcOf(a)[[i]]]]), 1)
    want <- round(a$rate * nchar(srcseq[srcOf(a)]))
    expect_identical(as.integer(d), as.integer(want))
    co <- main$truth[kindOf(main$truth) == "c_copy", ]
    orig <- main$truth[kindOf(main$truth) == "c_orig", ]
    i <- match(srcOf(co), srcOf(orig))
    d2 <- vapply(seq_len(nrow(co)), function(j) hamming(ss[[co$key[[j]]]], ss[[orig$key[[i[[j]]]]]]), 1)
    expect_identical(as.integer(d2), as.integer(round(0.05 * nchar(ss[co$key]))))
})

test_that("T-GEN-6: same seed, same construction; another seed, another; strain ids hide the source", {
    again <- gen$k167Construct(ref, seed = 20261124L, kind = "main", groups = groups)
    expect_identical(again$strain, main$strain)
    expect_identical(again$truth, main$truth)
    other <- gen$k167Construct(ref, seed = 20261125L, kind = "main", groups = groups)
    expect_false(identical(other$strain$sequence, main$strain$sequence))
    expect_false(any(main$strain$id %in% ref$accession))
    expect_identical(gen$k167ConstructionSeed(4L, 0L), 20261163L)
    expect_identical(gen$k167ConstructionSeed(1L, 1L), 20261134L)
})

test_that("T-GEN-7: the disjoint copies differ from their sources at 2 percent", {
    srcseq <- stats::setNames(ref$sequence, ref$accession)
    ss <- stats::setNames(disj$strain$sequence, disj$strain$id)
    t1 <- disj$truth[seq_len(40L), ]
    d <- vapply(seq_len(nrow(t1)), function(i) hamming(ss[[t1$key[[i]]]], srcseq[[srcOf(t1)[[i]]]]), 1)
    expect_identical(as.integer(d), as.integer(round(0.02 * nchar(srcseq[srcOf(t1)]))))
})
