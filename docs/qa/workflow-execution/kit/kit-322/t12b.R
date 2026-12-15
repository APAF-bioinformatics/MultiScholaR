# KIT-322 T12b (VAL-699 H4, VAL-700 N1(c)): the path without a supplied list is unchanged across builds. Two trees (the base
# and the head) are checked out; each runs, in its own R process, (1) the synthetic no-list chain (accession clean-up, protein
# intensity and replicate filters, classic normalisation; helper-kit322.R) and (2) the GUI entry lanes prot_lfq,
# prot_lfq_fragpipe and prot_tmt (the three routes whose accession clean-up rewrites the key). Each writes a masked
# dump; the dumps are compared by sha256 and, where they differ, step by step.
# Usage (package root, full history): Rscript t12b.R <out dir> base=<commit> head=<commit>
arguments <- commandArgs(trailingOnly = TRUE)
chain_only <- identical(arguments[length(arguments)], "chain-only")
if (chain_only) arguments <- arguments[-length(arguments)]
stopifnot(length(arguments) == 3L)
out <- arguments[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
refs <- stats::setNames(sub("^[^=]*=", "", arguments[-1L]), sub("=.*$", "", arguments[-1L]))
stopifnot(setequal(names(refs), c("base", "head")))
trees <- character()
for (name in names(refs)) {
    tree <- file.path(tempdir(), paste0("tree-", name))
    stopifnot(system2("git", c("worktree", "add", "--detach", tree, refs[[name]])) == 0L)
    trees[[name]] <- tree
}
child <- '
arguments <- commandArgs(trailingOnly = TRUE)
tree <- arguments[[1L]]; target <- arguments[[2L]]; chain_only <- length(arguments) > 2L
setwd(tree)
suppressMessages(pkgload::load_all(tree, quiet = TRUE, export_all = TRUE, helpers = TRUE))
dir.create(target, recursive = TRUE, showWarnings = FALSE)
mask <- function(x) {
    if (is.list(x)) {
        x <- x[!names(x) %in% c("build", "source_commit", "committed_at", "defaults_sha256", "timestamp", "output_file")]
        return(lapply(x, mask))
    }
    x
}
test_that <- testthat::test_that
# (1) the no-list chain
runChain <- function() {
    out <- kit322Chain(kit322Object(), kit322Fasta(), listed = NULL, ruv = TRUE, env = environment())
    value <- out$run$value
    list(states = guiEntryStateDigests(out$manager),
        provenance = mask(out$manager$.context$snapshot$step_provenance),
        configs = mask(list(out$cleanup$config, out$intensity$config, out$replicate$config)),
        run = list(best_k = value$best_k, controls = value$controls, percentage = value$percentage, parameters = value$parameters,
            ruv_model = value$ruv_model[intersect(names(value$ruv_model), c("control_count", "k", "ruv_design"))],
            ruv_result = value$ruv_result[setdiff(names(value$ruv_result), c("best_cancor_plot"))]),
        final = guiEntryDigest(out$final))
}
chain <- runChain()
writeLines(c(sprintf("total\\t%s", digest::digest(guiEntryCanonical(chain), algo = "sha256")),
    sprintf("%s\\t%s", names(chain$states), unlist(chain$states, use.names = FALSE)),
    sprintf("provenance\\t%s", digest::digest(guiEntryCanonical(chain$provenance), algo = "sha256")),
    sprintf("configs\\t%s", digest::digest(guiEntryCanonical(chain$configs), algo = "sha256")),
    sprintf("run\\t%s", digest::digest(guiEntryCanonical(chain$run), algo = "sha256")),
    sprintf("final\\t%s", chain$final)), file.path(target, "chain.tsv"))
# (2) the lanes
for (lane in if (chain_only) character() else c("prot_lfq", "prot_lfq_fragpipe", "prot_tmt")) {
    file <- file.path(tree, "tests", "testthat", "test-zz-kit322-lane.R")
    writeLines(c("test_that(\\"lane\\", {", "  record <- guiEntryRunLane(Sys.getenv(\\"K322_LANE\\"))",
        "  saveRDS(guiEntryComparable(record), Sys.getenv(\\"K322_TARGET\\"))", "  expect_true(TRUE)", "})"), file)
    Sys.setenv(K322_LANE = lane, K322_TARGET = file.path(target, paste0(lane, ".rds")))
    result <- tryCatch(testthat::test_file(file, reporter = testthat::SilentReporter$new(), stop_on_failure = FALSE),
        error = function(e) conditionMessage(e))
    cat(lane, if (file.exists(file.path(target, paste0(lane, ".rds")))) "written" else "NOT written", "\\n")
}
'
script <- file.path(tempdir(), "kit322-t12b-child.R")
writeLines(child, script)
for (name in names(trees)) {
    target <- file.path(out, name)
    status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script, trees[[name]], target, if (chain_only) "chain-only"),
        stdout = file.path(out, paste0("child-", name, ".txt")), stderr = file.path(out, paste0("child-", name, ".txt")))
    cat(sprintf("%s (%s): child exit %s\n", name, refs[[name]], status))
}
rows <- list()
add <- function(item, base, head) rows[[length(rows) + 1L]] <<- data.frame(item = item, base = base, head = head,
    same = identical(base, head), stringsAsFactors = FALSE)
chain <- lapply(c(base = "base", head = "head"), function(side) {
    file <- file.path(out, side, "chain.tsv")
    if (file.exists(file)) strsplit(readLines(file), "\t", fixed = TRUE) else list()
})
keys <- union(vapply(chain$base, `[[`, "", 1L), vapply(chain$head, `[[`, "", 1L))
look <- function(side, key) {
    hit <- Filter(function(x) identical(x[[1L]], key), chain[[side]])
    if (length(hit)) hit[[1L]][[2L]] else "<absent>"
}
for (key in keys) add(paste0("chain/", key), look("base", key), look("head", key))
for (lane in if (chain_only) character() else c("prot_lfq", "prot_lfq_fragpipe", "prot_tmt")) {
    read <- function(side) {
        file <- file.path(out, side, paste0(lane, ".rds"))
        if (file.exists(file)) readRDS(file) else NULL
    }
    base <- read("base"); head <- read("head")
    sha <- function(x) if (is.null(x)) "<absent>" else digest::digest(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "string", digits = NA), algo = "sha256")
    add(paste0("lane/", lane), sha(base), sha(head))
    if (!is.null(base) && !is.null(head)) for (step in union(names(base), names(head))) {
        add(paste0("lane/", lane, "/", step), sha(base[[step]]), sha(head[[step]]))
    }
}
table <- do.call(rbind, rows)
utils::write.table(table, file.path(out, "t12b.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("t12b: %d items, %d different\n", nrow(table), sum(!table$same)))
