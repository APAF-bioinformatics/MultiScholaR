# Audit: which tests fail when the new title code is undone or broken? Each mutant replaces a function in the installed
# namespace of a fresh R process and runs the affected test files (run-tests script).
files <- c("ux-figure-fit", "ux-fix3-heatmap-legends", "general-heatmap-support-direct-shared", "ux-fix2-da-pdf-greek",
    "ux-layout3-rna", "ux-layout3-rna-audit", "omic-da-module", "trx-norm-module", "trx-norm-core", "workflow-figure-paths")
mutants <- list(
    control = "",
    fits_always = "omicsHeatmapTitleFits <- function(plot, args) TRUE",
    fits_never = "omicsHeatmapTitleFits <- function(plot, args) FALSE",
    figure_never_wrapped = "omicsFitFigureTitle <- function(figure, width, height) figure",
    save_uses_plain_draw = "swap('save_heatmap_products', 'if (methods::is(heatmap_obj, \"Heatmap\")) ', 'if (FALSE) ')",
    rna_figures_plain = "swap('computeWorkflowTrxQcFiguresAction', 'omicsFitFigureTitle(note(figure), width, 6)', 'note(figure)')",
    screen_plain = "omicsDrawHeatmap <- function(plot, args = list(), keep_if_fits = FALSE) if (methods::is(plot, 'Heatmap')) ComplexHeatmap::draw(plot, merge_legend = TRUE) else plot",
    scratch_left_open = "swap('omicsOnScratchDevice', 'grDevices::dev.off()', 'NULL')",
    no_wrap = "omicsWrapText <- function(text, room, width) text")
out <- file.path(getwd(), "mutants-out")
dir.create(out, showWarnings = FALSE)
Sys.setenv(NOT_CRAN = "true")
rows <- list()
for (name in names(mutants)) {
    script <- tempfile(fileext = ".R")
    writeLines(c("library(testthat)", "library(MultiScholaR)", "ns <- asNamespace('MultiScholaR')",
        "put <- function(name, value) { environment(value) <- ns; unlockBinding(name, ns); assign(name, value, ns); lockBinding(name, ns); if (name %in% getNamespaceExports('MultiScholaR')) { e <- as.environment('package:MultiScholaR'); unlockBinding(name, e); assign(name, value, e) } }",
        "swap <- function(name, from, to) { text <- paste(deparse(get(name, ns), width.cutoff = 500L), collapse = '\\n'); new <- gsub(from, to, text, fixed = TRUE); if (identical(new, text)) stop('mutant changes nothing: ', name); put(name, eval(parse(text = new))) }",
        if (grepl("^swap", mutants[[name]])) mutants[[name]] else if (nzchar(mutants[[name]])) {
            target <- sub(" <- .*", "", mutants[[name]])
            c(mutants[[name]], sprintf("put('%s', %s)", target, target), sprintf("rm(%s)", target))
        },
        sprintf("result <- as.data.frame(testthat::test_local('.', filter = '^(%s)$', load_package = 'installed', stop_on_failure = FALSE, reporter = 'summary'))",
            paste(files, collapse = "|")),
        "result$bad <- result$failed > 0 | result$error",
        sprintf("utils::write.table(result[c('file', 'test', 'nb', 'failed', 'skipped', 'error', 'bad')], '%s', sep = '\\t', row.names = FALSE, quote = FALSE)",
            file.path(out, paste0(name, ".tsv")))), script)
    log <- file.path(out, paste0(name, ".log"))
    status <- system2(file.path(R.home("bin"), "Rscript"), script, stdout = log, stderr = log)
    table <- tryCatch(utils::read.delim(file.path(out, paste0(name, ".tsv")), quote = ""), error = function(e) NULL)
    cat("MUTANT", name, "| exit", status, "| blocks", if (is.null(table)) "none" else nrow(table), "| bad:",
        if (is.null(table)) "?" else paste(paste0(table$file, " # ", table$test)[table$bad], collapse = " ;; "), "\n")
}
