# KIT-443 PRE-3 dry run on a runner (run-tests `scripts` entry; cwd = the package root, MultiScholaR installed): builds the KIT-436
# fixture's saved integration store with a stand-in trainer, then runs pre3-panel-e.R on it in a separate R process, as the owner
# will, and records the exit codes of the run and of four refusals. Synthetic data only. Output: out/kit443-pre3/.
suppressMessages(library(MultiScholaR))
ns <- asNamespace("MultiScholaR")
helper <- new.env(parent = ns)
sys.source("tests/testthat/helper-kit436-coregulation.R", envir = helper)
out <- file.path("out", "kit443-pre3")
dir.create(out, recursive = TRUE)
root <- tempfile("kit443-pre3-store-")
dir.create(root)
trainer <- function(views, options) {
    samples <- colnames(views[[1L]])
    k <- options$num_factors
    labels <- paste0("Factor", seq_len(k))
    list(factors = matrix(seq_len(length(samples) * k) / 10, length(samples), k, dimnames = list(samples, labels)),
        weights = lapply(views, function(v) matrix(rep(rev(seq_len(nrow(v))) / 10, k), nrow(v), k, dimnames = list(rownames(v), labels))),
        r2_per_factor = matrix(1, k, length(views), dimnames = list(labels, names(views))),
        r2_total = stats::setNames(seq_along(views) + 0.25, names(views)), elbo = c(-20, -10, NaN), iterations = 2L,
        options = options, versions = list(MOFA2 = "stand-in"), messages = character(),
        model_file = list(bytes = as.raw(1:3), sha256 = strrep("a", 64L), size = 3))
}
build <- function() {
    imported <- helper$k436CoregulationImport(root, env = environment())
    get("runIntegrationModel", ns)(imported$manager, list(), trainer = trainer)
    invisible(NULL)
}
build()
store <- file.path(root, "project")
script <- "docs/qa/workflow-execution/kit/kit-443/pre3-panel-e.R"
# The fixture's one comparison is B higher than A with ~ 0 + group; the wrapper declares that and nothing else changes. The plain
# script keeps the declared Sera, RPMI and ~ 0 + group + batch and refuses the fixture.
wrapper <- tempfile(fileext = ".R")
writeLines(c(sprintf('script <- "%s"', normalizePath(script)), "env <- new.env(parent = globalenv())", "sys.source(script, envir = env)",
    'env$KIT443_PRE3$higher_in <- "B"; env$KIT443_PRE3$than <- "A"; env$KIT443_PRE3$formula <- "~ 0 + group"',
    "status <- tryCatch({ env$kit443Pre3Run(commandArgs(TRUE), script = script); 0L }, kit443_pre3_refusal = function(e) { message(\"REFUSED: \", conditionMessage(e)); 2L })",
    "quit(status = status, save = \"no\")"), wrapper)
run <- function(args, plain = FALSE) {
    log <- system2("Rscript", c("--vanilla", if (plain) script else wrapper, args), stdout = TRUE, stderr = TRUE)
    list(status = attr(log, "status") %||% 0L, log = log)
}
`%||%` <- function(x, y) if (is.null(x)) y else x
cases <- list(
    run = c("--store", store, "--out", file.path(out, "figure")),
    refuse_missing_store = c("--store", file.path(root, "nope"), "--out", file.path(out, "r1")),
    refuse_out_inside_store = c("--store", store, "--out", file.path(store, "results")),
    refuse_factor = c("--store", store, "--out", file.path(out, "r3"), "--factor", "Factor2"),
    refuse_top_n = c("--store", store, "--out", file.path(out, "r4"), "--top-n", "20"),
    refuse_declared_comparison = c("--store", store, "--out", file.path(out, "r5")))
lines <- character()
for (name in names(cases)) {
    r <- run(cases[[name]], plain = identical(name, "refuse_declared_comparison"))
    lines <- c(lines, sprintf("== %s: exit %d", name, r$status), r$log, "")
}
writeLines(lines, file.path(out, "dry-run-console.txt"))
cat(lines, sep = "\n")
if (!file.exists(file.path(out, "figure", "pre3-record.tsv"))) stop("the run wrote no record")

# The test file in its own process (pkgload as the runner's test jobs do), so that one runner job holds the whole dry run.
expr <- paste('pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE);',
    'r <- testthat::test_file("tests/testthat/test-kit443-pre3-panel-e.R", reporter = "summary", stop_on_failure = FALSE);',
    'd <- as.data.frame(r)[, c("test", "nb", "failed", "skipped", "error", "warning")];',
    sprintf('write.table(d, "%s", sep = "\\t", quote = FALSE, row.names = FALSE);', file.path(out, "tests-result.tsv")),
    'quit(status = if (any(d$failed > 0L | d$error)) 1L else 0L)')
status <- system2("Rscript", c("--vanilla", "-e", shQuote(expr)))
cat("test file exit status:", status, "\n")
if (!identical(status, 0L)) stop("the test file failed")
