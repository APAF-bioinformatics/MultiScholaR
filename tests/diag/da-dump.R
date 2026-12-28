# Diagnostic: the DA module characterisation's recorded and present values, saved for comparison. Synthetic data only.
Sys.setenv(NOT_CRAN = "true")
out <- file.path(normalizePath("."), "diag-da")
dir.create(out, showWarnings = FALSE)
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
Sys.setenv(TESTTHAT = "true")
setwd("tests/testthat")
env <- new.env(parent = globalenv())
env$test_that <- function(...) invisible(NULL)
library(testthat, warn.conflicts = FALSE)
sys.source("test-omic-da-module.R", envir = env, chdir = TRUE)
save <- function(x, name) saveRDS(x, file.path(out, paste0(name, ".bin")))
try(save(list(actual = lapply(env$omicDaW1Uis(), env$omicDaW1UiParts),
    html = lapply(env$omicDaW1Uis(), env$omicDaW1Html), frozen = env$omicDaW1FrozenUi), "ui"))
for (case in names(env$omicDaW1Frozen)) {
    seen <- tryCatch(env$omicDaW1Case(case)$captures, error = function(e) conditionMessage(e))
    save(list(seen = seen, frozen = env$omicDaW1Frozen[[case]]), paste0("case-", case))
    cat(case, "saved\n")
}
