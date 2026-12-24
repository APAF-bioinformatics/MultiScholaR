# Audit, question 6: integrations saved by v0.9.0 to v0.9.2 opened by base and by head. Driver and child in one file.
args <- commandArgs(TRUE)
root <- normalizePath("."); out <- file.path(root, "audit-out"); dir.create(out, showWarnings = FALSE)
me <- file.path(root, "tests/audit-integ/oldproj.R")
if (!length(args)) {
  work <- tempfile("old"); dir.create(work)
  trees <- c(v090 = "v0.9.0", v091 = "v0.9.1", v092 = "v0.9.2", base = "47ae2d9bb", head = "7031575356a958ab2bd4cfc57958b983cf2fc0d5")
  for (n in names(trees)) stopifnot(system2("git", c("worktree", "add", "--detach", file.path(work, n), trees[[n]])) == 0L)
  for (n in c("v090", "v091", "v092")) {
    cat("MAKE", n, system2("Rscript", c("--vanilla", me, "make", file.path(work, n), file.path(work, paste0("p-", n)), file.path(out, paste0(n, "-made.rds")))), "\n")
    for (m in c("base", "head")) {
      copy <- file.path(work, paste0("p-", n, "-", m)); # same path for both readers: work on a copy moved into place
      system2("cp", c("-a", file.path(work, paste0("p-", n)), copy))
      cat("OPEN", n, m, system2("Rscript", c("--vanilla", me, "open", file.path(work, m), file.path(work, paste0("p-", n)), file.path(out, paste0(n, "-", m, ".rds")))), "\n")
      unlink(file.path(work, paste0("p-", n)), recursive = TRUE); file.rename(copy, file.path(work, paste0("p-", n)))
    }
    a <- tryCatch(readRDS(file.path(out, paste0(n, "-base.rds"))), error = function(e) NULL)
    b <- tryCatch(readRDS(file.path(out, paste0(n, "-head.rds"))), error = function(e) NULL)
    m <- tryCatch(readRDS(file.path(out, paste0(n, "-made.rds"))), error = function(e) NULL)
    for (k in union(names(a), names(b))) cat("COMPARE", n, k, "base==head:", identical(a[[k]], b[[k]]),
      if (!identical(a[[k]], b[[k]])) paste(utils::head(all.equal(a[[k]], b[[k]]), 6), collapse = " | "), "\n")
    for (k in intersect(names(m), names(b))) cat("COMPARE", n, k, "made==head:", identical(m[[k]], b[[k]]),
      if (!identical(m[[k]], b[[k]])) paste(utils::head(all.equal(m[[k]], b[[k]]), 6), collapse = " | "), "\n")
  }
  quit(status = 0)
}
tree <- args[[2]]; project_dir <- args[[3]]; to <- args[[4]]
setwd(tree); suppressMessages({pkgload::load_all(tree, quiet = TRUE, export_all = TRUE, helpers = FALSE); library(testthat)})
e <- new.env(parent = asNamespace("MultiScholaR"))
setwd("tests/testthat")
for (h in list.files(".", "^helper.*\\.R$")) try(sys.source(h, e), silent = TRUE)
s <- readLines("test-integration-record.R"); p <- tempfile(); writeLines(s[seq_len(grep("^test_that\\(", s)[1L] - 1L)], p); sys.source(p, e)
e$intRecData <- function() file.path(tree, "tests", "testdata", "integration")
facts <- function(manager) withWorkflowStateScope(manager, function() {
  x <- manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]
  value <- hydrateSavedWorkflowEntity(manager$.context$store, x$reference)$value
  strip <- function(d) if (is.data.frame(d)) as.list(d) else d
  r <- integrationResults(value, integrationImportedObject(manager), list(), manager = manager, model_parameters = x$parameters)
  list(factors = strip(value$factors), r2 = strip(value$variance_explained), samples = strip(value$samples),
    association = strip(r$association)[c("factor", "r2_percent", "p_value", "p_adjusted")], top = strip(r$top_weights),
    advisories = r$advisories, saved_association = strip(as.data.frame(x$results$association)))
})
if (args[[1]] == "make") {
  keep <- new.env()
  environment(e$intRecProject) <- e
  dir.create(project_dir)
  unlockBinding("local_tempdir", asNamespace("withr")); assign("local_tempdir", function(...) project_dir, envir = asNamespace("withr"))
  project <- e$intRecProject(); journey <- e$intRecJourney(project, .local_envir = keep)
  v <- facts(journey$manager); saveRDS(v, to)
  store <- dirname(journey$manager$.context$store$directory); writeLines(store, file.path(project_dir, "store.txt"))
  closeWorkflowStateOwner(journey$manager)
  cat("tables:", list.files(file.path(project_dir, "results"), recursive = TRUE), "\n")
} else {
  store <- readLines(file.path(project_dir, "store.txt"))
  replay <- tryCatch(suppressWarnings(replayIntegrationProject(store, file.path(project_dir, "replay"), trainer = e$intRecTrainer(),
    current_versions = e$intRecVersions)), error = function(err) { cat("REPLAY ERROR", class(err)[1], conditionMessage(err), "\n"); NULL })
  v <- list(replay_comparison = replay$comparison, replay_results = lapply(replay$results[c("association", "variance", "top_weights")], as.list),
    record = { r <- replay$record$analyses$integration_mofa_model; r })
  opened <- tryCatch({ keep <- body(replayIntegrationProject); NULL }, error = function(err) NULL)
  saveRDS(v, to); cat("replay equal:", replay$comparison$equal, "identical:", replay$comparison$identical, "notes:", replay$notes, "\n")
}
