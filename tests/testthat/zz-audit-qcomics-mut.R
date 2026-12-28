library(testthat); suppressMessages(library(MultiScholaR))
Sys.setenv(NOT_CRAN = "true"); dir.create("layout-screens", showWarnings = FALSE)
ns <- asNamespace("MultiScholaR")
put <- function(n, f) for (e in list(ns)) { if (bindingIsLocked(n, e)) unlockBinding(n, e); assign(n, f, e) }
swap <- function(n, from, to) { f <- get(n, ns); s <- paste(deparse(body(f), width.cutoff = 500), collapse = "\n"); stopifnot(grepl(from, s, fixed = TRUE)); body(f) <- parse(text = sub(from, to, s, fixed = TRUE))[[1]]; environment(f) <- ns; f }
muts <- list(
 none = NULL,
 kept_wrong = list("omicQcKeptLine", quote(function(title, stats, noun, samples = NULL) "Intensity Filter done: ")),
 failure_never = list("omicQcFailureOf", quote(function(failed, title, history) NULL)),
 busy_never = list("omicQcBusyReason", quote(function(session, own = NULL, prefix) NULL)),
 head_never = list("omicQcHeadReason", quote(function(workflow_data, config) NULL)),
 not_done = list("omicQcCardHead", quote(function(headline, lines = NULL) if (grepl("^Undone", headline)) shiny::tags$h3("No result yet") else shiny::tagList(shiny::tags$h3(headline), lapply(Filter(nzchar, lines), shiny::tags$p)))),
 flat_plot = list("omicQcShowPlot", quote(function(plot) NULL)),
 pooled = list("omicsPooledNoteLine", quote(function(design, sample_id = "Run") "Pooled samples not counted: 99")),
 finish_holds = list("omicQcFinishHolds", quote(function(workflow_data, history, prefix) paste0(prefix, "_qc_complete") %in% history)),
 finish_counts = list("omicQcFinishCounts", quote(function(config, manager) list(total = 1, samples = 6L, assays = "Pos"))),
 refusal_rule = list("omicsSampleRemovalRefusal", quote(function(...) NULL)),
 found = list("omicQcDuplicatesFound", quote(function(searched, history) NULL)),
 undone = list("omicQcUndone", quote(function(undone, history) undone$line)),
 empty = list("omicQcEmptyOf", quote(function(empty, history) NULL)),
 dup_card = list("omicQcDuplicateRule", quote(function(prefix) "a random row"))
)
for (m in names(muts)) {
  old <- NULL
  if (!is.null(muts[[m]])) { n <- muts[[m]][[1]]; old <- get(n, ns); f <- eval(muts[[m]][[2]], ns); put(n, f) }
  t <- Sys.time()
  r <- as.data.frame(testthat::test_local(".", filter = "^ux-layout-qc-(states|page)$", load_package = "installed", reporter = "silent", stop_on_failure = FALSE))
  cat(file = "layout-screens/mut.txt", append = TRUE, "MUT", m, "failed", sum(r$failed), "errors", sum(r$error), "skipped", sum(r$skipped), "of", sum(r$nb), round(as.numeric(Sys.time() - t, units = "secs")), "s;", paste(r$test[r$failed > 0 | r$error], collapse = " / "), "\n")
  if (!is.null(old)) put(n, old)
}
