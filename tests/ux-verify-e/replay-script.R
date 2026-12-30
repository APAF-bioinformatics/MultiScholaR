# audit tooling: the correlation filter's press orders on the repository's fixtures, each record replayed for real
out <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR", "ux-out"); dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out); sink(file.path(out, "replay.txt"), split = TRUE)
package <- normalizePath("."); suppressMessages(pkgload::load_all(".", helpers = TRUE, quiet = TRUE)); library(testthat); source("tests/ux-verify-e/replay-check.R")
for (e in parse("tests/testthat/test-kit254-omics-correlation-skip.R")) if (is.call(e) && identical(e[[1]], as.name("<-"))) eval(e, globalenv())
setwd("tests/testthat"); Sys.setenv(TESTTHAT = "true")
orders <- list(script = c("hi lo", "hi skip lo", "hi skip lo skip", "hi skip skip lo", "hi ruv lo", "hi skip ruv lo", "skip hi skip", "skip skip lo", "skip hi", "hi skip"),
  app = c("hi", "hi skip lo", "lo skip hi", "hi skip undo lo", "hi undo lo", "skip hi", "skip hi skip", "hi skip skip lo", "hi reset run lo", "hi skip reset run hi", "hi skip reset run lo skip hi"))
test_that("orders", { local_edition(3); seen <- kit254Notes()
  for (class in c("lipid", "metab")) for (way in names(orders)) for (order in orders[[way]]) { label <- paste(class, way, order); cat("=====", label, "\n"); tryCatch({
    q <- kit254Ran(withr::local_tempdir(), class); fx <- q$fx; nd <- q$nd; T <- kit254T[[class]]
    for (s in strsplit(order, " ")[[1]]) if (way == "script") { if (s == "ruv") kit172Quiet(runWorkflowOmicsReferenceRuv(fx$binding, kit254Owner(fx), list(ruv_design = "groups_all_features", ruv_grouping_variable = "group", ruv_k = 1L, ruv_k_rule = "user", ruv_k_seed = 1L), fx$workflow$config_list)) else kit254Scripted(fx, list(if (s == "skip") "skip" else T[[s]])) } else switch(s,
      skip = kit254Skip(fx, nd), undo = { h <- kit254History(fx); selectWorkflowStateReference(kit254Owner(fx), h[[length(h) - 1L]]) }, reset = kit172Quiet(shiny::isolate(resetOmicNorm(fx$workflow, nd, fx$addLog, fx$config))), run = kit254Run(fx, nd), kit254Apply(fx, nd, threshold = T[[s]]))
    cat("  history", kit254History(fx), "\n"); try(kit254Da(fx)); replay_check(fx$source_dir, label, fx$binding) }, error = function(e) cat("SEQUENCE ERROR", conditionMessage(e), "\n")) } })
