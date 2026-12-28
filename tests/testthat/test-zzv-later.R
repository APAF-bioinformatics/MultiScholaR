source(testthat::test_path("zzt.R"), local = TRUE)
test_that("probe: other comparisons saved after an enrichment", ztLater("prot_lfq", "lfqv", if (nzchar(Sys.getenv("ZZ_PART"))) "saved" else c("saved", "none")))
