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
    m <- arms$k167MetricCheck(data.frame(class = tr$class, call_statistic = row$call_statistic))
    expect_identical(m$value, 0)
    expect_identical(m$status, "primary=0;self_missing=3;proteins=1690")
    na <- arms$k167MetricCheck(data.frame(class = "a|r02|i0|P1", call_statistic = "x"))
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
