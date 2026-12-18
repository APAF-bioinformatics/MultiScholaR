# The check arms (arms-k167.R, K167M-17): pure parts on toy data; the mapping-bound arms are rehearsed on a runner
# (rehearse-arms.R) before the lifecycle.

arms <- k167Source("arms-k167.R")

test_that("T-A1: every check unit has roles and a check, and the metric reads the arm's text", {
    ck <- arms$k167CheckUnits()
    expect_identical(anyDuplicated(ck$unit), 0L)
    for (u in ck$unit) expect_gt(length(arms$k167CheckRoles(u)), 1L)
    row <- arms$k167ChkRow("v1_UP000000750", arms$k167ChkText(0L, list(self_missing = 3L, proteins = 1690L)))
    expect_identical(row$call_statistic, "primary=0;self_missing=3;proteins=1690")
    expect_identical(row$feature_id, "v1_UP000000750|result")
    tr <- arms$k167CheckTruth("v1_UP000000750")
    expect_identical(tr$key, row$feature_id)
    expect_identical(row$log2fc, 0)                      # the primary count rides in the estimate (the scored table has no call_statistic)
    m <- arms$k167MetricCheck(data.frame(class = tr$class, estimate = row$log2fc))
    expect_identical(m$value, 0)
    expect_identical(m$status, "primary=0")
    na <- arms$k167MetricCheck(data.frame(class = "a|r02|i0|P1", estimate = 3))
    expect_true(is.na(na$value))
    expect_identical(na$status, "not_applicable")
})

test_that("T-A2: the toy annotation has the counts it is built to have, through the package's own parsers", {
    skip_if_not_installed("MultiScholaR")
    ids <- sprintf("M%06d", 1:40)
    dir <- tempfile("toy-"); dir.create(dir)
    toy <- arms$k167ToyAnnotation(ids, dir)
    ns <- asNamespace("MultiScholaR")
    g <- get("readGff3Cds", ns)(toy$gff)$rows
    t <- get("readGtfCds", ns)(toy$gtf)$rows
    cds <- g[g$type == "CDS", ]
    with <- cds[!is.na(cds$protein_id), ]
    expect_identical(nrow(cds), 53L)
    expect_identical(nrow(with), 43L)
    expect_identical(sum(is.na(cds$protein_id)), 10L)
    expect_identical(length(unique(with$protein_id)), 40L)
    expect_identical(sum(t$type == "CDS"), 53L)
    expect_identical(unname(toy$expected[["gff_cds_rows"]]), 53L)
})

test_that("T-A3: the ticket wiring offers the check units, their features and their truth", {
    src <- readLines(file.path(k167Dir(), "ticket.R"))
    expect_true(any(grepl("k167CheckUnits(K167_CHECK_SET)", src, fixed = TRUE)))
    expect_true(any(grepl("^chkArm <- function", src)))
})

test_that("T-A3b: the arms read the engine path from their inputs, not from the parent's registry (lifecycle run 50136909999)", {
    src <- readLines(file.path(k167Dir(), "ticket.R"))
    body <- function(name) {
        i <- grep(paste0("^", name, " <- function"), src)
        j <- which(src == "}" & seq_along(src) > i)[1L]
        src[i:j]
    }
    for (nm in c("mapArm", "chkArm")) {
        b <- body(nm)
        expect_false(any(grepl("valInputPath", b, fixed = TRUE)), info = nm)
        expect_true(any(grepl("inputs$files$diamond", b, fixed = TRUE)), info = nm)
    }
    p <- body("prepareInputs")
    expect_true(any(grepl("diamond <- msrval::valInputPath(\"engine_linux\", \"diamond\")", p, fixed = TRUE)))
    expect_equal(sum(grepl("diamond = diamond", p, fixed = TRUE)), 2L)
})

# ---- the vectorised V9 support equals the per-gene loop it replaced (K167 V9 coverage cost: 1 s per study at n = 4500) ----
k167V9SupportLoop <- function(pairs, strain_order, ref_order, window = 2L, as_replicons) {
    s_rep <- as_replicons(strain_order)
    r_rep <- as_replicons(ref_order)
    partner <- stats::setNames(pairs$ref, pairs$strain)
    r_where <- do.call(rbind, lapply(names(r_rep), function(nm) {
        data.frame(ref = r_rep[[nm]], rep = nm, pos = seq_along(r_rep[[nm]]), len = length(r_rep[[nm]]),
                   stringsAsFactors = FALSE)
    }))
    near <- function(a, b) {
        ia <- match(a, r_where$ref)
        ib <- match(b, r_where$ref)
        if (is.na(ia) || is.na(ib) || r_where$rep[[ia]] != r_where$rep[[ib]]) return(FALSE)
        d <- abs(r_where$pos[[ia]] - r_where$pos[[ib]])
        min(d, r_where$len[[ia]] - d) <= window
    }
    support <- stats::setNames(rep(NA, nrow(pairs)), pairs$strain)
    for (v in s_rep) {
        pv <- v[v %in% pairs$strain]
        m <- length(pv)
        if (m < 2L) next
        for (q in seq_len(m)) {
            idx <- ((q - 1L + c(-2L, -1L, 1L, 2L)) %% m) + 1L
            nb <- unique(pv[idx[idx != q]])
            if (length(nb) < 2L) next
            r <- partner[[pv[[q]]]]
            support[[pv[[q]]]] <- any(vapply(partner[nb], near, NA, b = r))
        }
    }
    unname(support[pairs$strain])
}

test_that("T-A4: k167V9Support equals the per-gene loop on random replicon sets, including small replicons and unmatched partners", {
    sc <- k167Source("score-k167.R")
    for (seed in 1:6) {
        set.seed(seed)
        n <- c(60L, 200L, 40L, 90L, 300L, 25L)[[seed]]
        genes <- sprintf("S%04d", seq_len(n))
        cut <- sort(sample(seq_len(n - 1L), 2L))
        strain_order <- list(a = genes[1:cut[[1L]]], b = genes[(cut[[1L]] + 1L):cut[[2L]]], c = genes[(cut[[2L]] + 1L):n])
        paired <- sort(sample(genes, floor(0.8 * n)))
        refs <- sprintf("L%04d", seq_len(n + 10L))
        ref_order <- list(r1 = refs[1:(n %/% 2L)], r2 = refs[(n %/% 2L + 1L):(n + 8L)])   # two loci are in no replicon
        pairs <- data.frame(strain = paired, ref = sample(refs, length(paired), replace = TRUE), stringsAsFactors = FALSE)
        for (w in c(1L, 2L, 5L)) {
            expect_identical(sc$k167V9Support(pairs, strain_order, ref_order, window = w),
                             k167V9SupportLoop(pairs, strain_order, ref_order, window = w, as_replicons = sc$as_replicons))
        }
    }
})

test_that("T-L1: the stage folder's code copies equal the kit's files", {
    stage <- file.path(k167Dir(), "evidence", "lifecycle")
    skip_if_not(dir.exists(stage))
    for (f in c("ticket.R", "arms-k167.R", "construct-v8.R", "score-k167.R", "checks.R", "constructions-lifecycle.R",
                "coverage-k167.R", "gate-f7.R", "gate-v9.R")) {
        expect_true(file.exists(file.path(stage, f)), info = f)
        # gate-f7.R (K167C-03) and score-k167.R (E8d status, K167S-02): the stage copy is the lifecycle pin; the kit's file is
        # the counted version (listed in changes_from_lifecycle). Every stage copy still equals its declared pin.
        decl <- jsonlite::fromJSON(file.path(stage, "declaration.json"), simplifyVector = FALSE)
        pin <- Filter(function(x) identical(x$path, f), decl$code)[[1L]]$sha256
        expect_identical(digest::digest(file = file.path(stage, f), algo = "sha256"), pin, info = f)
        if (f %in% c("gate-f7.R", "score-k167.R", "ticket.R", "arms-k167.R", "gate-v9.R", "checks.R")) next   # counted versions (K167D-03 changes_from_lifecycle)
        expect_identical(unname(tools::md5sum(file.path(stage, f))), unname(tools::md5sum(file.path(k167Dir(), f))), info = f)
    }
    cu <- read.delim(file.path(stage, "units-checks.tsv"), colClasses = "character")$unit
    expect_identical(cu, k167Source("arms-k167.R")$k167CheckUnits()$unit)
})
