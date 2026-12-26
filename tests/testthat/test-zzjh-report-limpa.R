options(chromote.timeout = 90)
library(testthat)
source(testthat::test_path("zzjh-report-body.R"), local = TRUE)
test_that("ZZJ report limpa: a session loaded into an empty project", { plr_journey("prot_dia_limpa") })
