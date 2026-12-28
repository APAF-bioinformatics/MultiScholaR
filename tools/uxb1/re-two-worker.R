# usage: re-two-worker.R <library> <make|open> <folder> <out.rds> [name of the build]   the INSTALLED build of <library>
a <- commandArgs(TRUE); .libPaths(c(a[1], .libPaths())); suppressPackageStartupMessages(library(MultiScholaR, lib.loc = a[1])); ns <- asNamespace("MultiScholaR"); cat("package from", dirname(system.file(package = "MultiScholaR")), "; has the new rule:", exists("replicateCorrelationRows", ns), "\n")
E <- new.env(parent = globalenv()); for (n in ls(ns, all.names = TRUE)) assign(n, get(n, ns), E)
for (h in list.files("tests/testthat", "^helper.*[.]R$", full.names = TRUE)) tryCatch(sys.source(h, E), error = function(e) cat("helper", basename(h), ":", conditionMessage(e), "\n"))
options(multischolar.dia_native_sessions = TRUE, multischolar.capture_test_checkpoints = FALSE, width = 200)
E$borrow <- function(file) { env <- new.env(parent = E); for (e in parse(file.path("tests/testthat", file))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env); env }
E$MODE <- a[2]; E$ROOT <- a[3]; E$OUT <- a[4]; sys.source("tools/uxb1/re-two-body.R", E)
