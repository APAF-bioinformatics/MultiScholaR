library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR q-limpa-other", { zrGo("q-limpa-other", "prot_dia_limpa", c("KO_vs_WT"), c("HET_vs_WT"), "copied", "own", "delall", reopen = FALSE, report = TRUE, change = TRUE, quiet = "yes") })
