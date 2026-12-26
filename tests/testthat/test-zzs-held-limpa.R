library(testthat)
source(testthat::test_path("zzs.R"), local = TRUE)
test_that("ZZS held-limpa", { a <- zsApp("held-limpa", "prot_dia_limpa", "KO_vs_WT"); local({
  d <- prep(); files("after the export"); look("first export")
  part("1", { da(d, "1. analysis"); copy(d, "1. copy", save = TRUE); files("after the first copy"); look("first copy", "first export") })
  part("2", { change(d, c("HET_vs_WT", "HET_vs_KO"), "2. other comparisons saved"); da(d, "2. analysis"); typed(d, "KO_vs_WT"); copy(d, "2. copy", save = TRUE); files("after the second copy"); look("second copy", "first copy") })
  part("3", { copy(d, "3. nothing changed", save = TRUE); files("nothing changed"); change(d, character(0), "3. every comparison removed"); da(d, "3. analysis"); copy(d, "3. copy", save = TRUE); files("after the third copy"); look("third copy", "first copy") })
}, envir = new.env(parent = a)); expect_true(TRUE) })
