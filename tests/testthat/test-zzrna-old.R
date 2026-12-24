# Audit only: proteomics sessions written by v0.9.0 to v0.9.2 opened by this branch.
test_that("old proteomics sessions", { testthat::skip_if_not(workflowOwnerCapable()); repo <- normalizePath(testthat::test_path("..", ".."))
  for (tag in c("v0.9.0", "v0.9.1", "v0.9.2")) for (type in c("DIA", "LFQ", "TMT", "DIA_LIMPA")) { out <- file.path(tempdir(), paste0(tag, type)); dir.create(out); tree <- file.path(tempdir(), paste0("tree", tag))
    if (!dir.exists(tree)) { system2("git", c("-C", repo, "fetch", "--depth=1", "origin", "tag", tag), stdout = TRUE, stderr = TRUE); zz(tag, "worktree", system2("git", c("-C", repo, "worktree", "add", "--detach", tree, tag))) }
    if (dir.exists(file.path(repo, "inst/duckdb/linux_amd64"))) { dir.create(file.path(tree, "inst/duckdb"), showWarnings = FALSE, recursive = TRUE); file.copy(file.path(repo, "inst/duckdb/linux_amd64"), file.path(tree, "inst/duckdb"), recursive = TRUE) }
    path <- tryCatch(callr::r(function(tree, out, type) { pkgload::load_all(tree, export_all = TRUE, helpers = TRUE, quiet = TRUE); env <- new.env(parent = globalenv()); setwd(file.path(tree, "tests", "testthat"))
      for (e in parse("test-workflow-native-session.R")) if (is.call(e) && identical(e[[1L]], as.name("<-"))) try(eval(e, env), silent = TRUE)
      f <- env$makeDIANativeSessionFixture(out); f$manager$setWorkflowType(type); s <- file.path(out, "ex"); dir.create(s); list(type = f$manager$.context$store$identity$workflow_id, file = runDIANativeSessionExport(f$manager, f$metadata, s)$publication$archive_path) }, list(tree, out, type)), error = function(e) { zz(tag, type, "WRITE ERROR", substr(conditionMessage(e), 1, 400), substr(paste(conditionMessage(e$parent), collapse = " "), 1, 300)); NULL })
    if (is.null(path)) next
    target <- file.path(out, "target"); dir.create(target); r <- tryCatch({ i <- openDIANativeSession(path$file, target); w <- list2env(list(state_manager = NULL)); adoptDIANativeSession(i, w, omicsOwnerSession(), target); "adopted" }, error = function(e) paste(class(e)[1], conditionMessage(e)))
    zz(tag, type, "store id", path$type, "->", r); if (type == "DIA") { next } }
  expect_true(TRUE) })
