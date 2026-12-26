library(testthat)
source(testthat::test_path("audit-role-body.R"), local = TRUE)
.main <- function(a, given, groups, applet) .role_run(a, given, groups, save = FALSE)
test_that("ROLE applet", { .applet() })
