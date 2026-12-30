# The same Integration journey in the real app on the base commit and on this tree, then every saved file compared
# (run-tests script; args: the base commit). A stand-in replaces MOFA2 and returns the stored reference factors and
# weights. Writes integration-hashes/{files.tsv,summary.txt}.
base_commit <- commandArgs(TRUE)[[1L]]
out <- file.path(getwd(), "integration-hashes")
dir.create(out, showWarnings = FALSE)
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1")
library(testthat)

head_tree <- getwd()
base_tree <- tempfile("base-")
dir.create(base_tree)
stopifnot(system(sprintf("git archive %s | tar -x -C %s", shQuote(base_commit), shQuote(base_tree))) == 0L)
libraries <- list(base = tempfile("lib-base-"), head = .libPaths()[[1L]])
dir.create(libraries$base)
stopifnot(system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-docs", paste0("--library=", libraries$base),
    base_tree)) == 0L)

journey <- function(side, tree) {
    here <- new.env()
    for (helper in list.files(file.path(tree, "tests", "testthat"), pattern = "^helper.*[.]R$", full.names = TRUE)) {
        setwd(file.path(tree, "tests", "testthat"))
        sys.source(helper, envir = here, chdir = TRUE)
    }
    setwd(file.path(tree, "tests", "testthat"))
    on.exit(setwd(head_tree))
    reference <- file.path(tree, "tests", "testdata", "integration", "mofa_reference")
    app <- tempfile("intapp-")
    dir.create(app)
    writeLines(c(
        sprintf(".libPaths(c(%s, .libPaths()))", deparse(libraries[[side]])),
        "library(MultiScholaR)",
        sprintf("reference <- %s", deparse(reference)),
        "stored <- function(name) utils::read.delim(file.path(reference, paste0(name, '.tsv')), stringsAsFactors = FALSE)",
        "trainer <- function(views, options) {",
        "    factors <- stored('factors'); f <- as.matrix(factors[-1L]); rownames(f) <- factors$biological_sample",
        "    f <- f[colnames(views[[1L]]), , drop = FALSE]; w <- stored('weights')",
        "    weights <- lapply(stats::setNames(names(views), names(views)), function(view) {",
        "        rows <- w[w$view == view, , drop = FALSE]; m <- as.matrix(rows[-(1:2)])",
        "        rownames(m) <- paste(view, rows$feature_id, sep = ':'); m[rownames(views[[view]]), , drop = FALSE] })",
        "    v <- stored('variance_explained')",
        "    r2 <- matrix(v$r2_percent, nrow = length(unique(v$factor)), dimnames = list(unique(v$factor), unique(v$view)))",
        "    r2 <- r2[, names(views), drop = FALSE]",
        "    list(factors = f, weights = weights, r2_per_factor = r2, r2_total = colSums(r2), elbo = c(-2, -1),",
        "        iterations = 186L, options = options, versions = list(MOFA2 = 'stored reference'), messages = character(),",
        "        model_file = list(bytes = as.raw(1:3), sha256 = strrep('d', 64L), size = 3))",
        "}",
        "utils::assignInNamespace('integrationTrainMofa', trainer, 'MultiScholaR')",
        "utils::assignInNamespace('integrationMofaCapability', function(...) list(available = TRUE, reason = NA_character_),",
        "    'MultiScholaR')",
        "MultiScholaR::run_app(test_mode = TRUE)"), file.path(app, "app.R"))
    driver <- shinytest2::AppDriver$new(app, width = 1366L, height = 768L, timeout = 30000L, load_timeout = 180000L)
    on.exit(driver$stop(), add = TRUE)
    press <- function(testid) {
        driver$run_js(sprintf("document.querySelector('[data-testid=\"%s\"]').click()", testid))
        Sys.sleep(20)
    }
    tab <- function(value) {
        driver$run_js(sprintf("$(\"ul[id$='integration_tabs'] a[data-value='%s']\").tab('show')", value))
        Sys.sleep(10)
    }
    root <- tempfile("journey-")
    dir.create(root)
    here$e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    here$e2e_select_omics(driver, c("proteomics", "metabolomics", "lipidomics", "transcriptomics"), timeout = 60000L)
    here$e2e_complete_project_setup(driver, "ux-layout-hashes", root, timeout = 60000L)
    Sys.sleep(10)
    driver$run_js("$(\"a[data-value='integration_tab']\").tab('show')")
    Sys.sleep(10)
    folders <- list.dirs(root)
    integration <- folders[basename(folders) == "integration" & !grepl("/(results|scripts)/", folders)]
    target <- integration[basename(dirname(integration)) == "ux-layout-hashes"][[1L]]
    experiment <- dirname(target)
    for (omic in list.dirs(file.path(tree, "tests", "testdata", "integration", "corpus"), recursive = FALSE)) {
        dir.create(file.path(target, basename(omic)), showWarnings = FALSE, recursive = TRUE)
        file.copy(list.files(omic, full.names = TRUE), file.path(target, basename(omic)), overwrite = TRUE)
    }
    tab("import")
    press("integration-import-rescan")
    press("integration-import-commit")
    tab("alignment")
    press("integration-alignment-confirm")
    tab("model")
    press("integration-model-run")
    tab("results")
    Sys.sleep(20)
    press("integration-results-save")
    Sys.sleep(30)
    tab("record")
    press("integration-record-save")
    Sys.sleep(60)
    files <- list.files(experiment, recursive = TRUE, all.files = TRUE)
    # The app's own store and logs have random names; they are not what the user keeps.
    files <- files[!grepl("[.]integration-native-|[.]log$|/logs?/", files)]
    # Times, the project's folder and the package's commit differ between two runs whatever the code does.
    content <- function(path) {
        if (!grepl("[.](tsv|csv|txt|json)$", path)) return(digest::digest(file = file.path(experiment, path), algo = "sha256"))
        text <- readLines(file.path(experiment, path), warn = FALSE)
        text <- gsub(root, "<project>", text, fixed = TRUE)
        text <- gsub("\\d{4}-\\d{2}-\\d{2}[T ]\\d{2}:\\d{2}(:\\d{2}([.]\\d+)?)?(Z|[+-]\\d{2}:?\\d{2})?", "<time>", text)
        writeLines(text, file.path(out, paste0(side, "__", gsub("/", "__", path))))
        digest::digest(text)
    }
    data.frame(path = files, sha = vapply(files, content, ""), stringsAsFactors = FALSE)
}

sides <- list(base = journey("base", base_tree), head = journey("head", head_tree))
both <- merge(sides$base, sides$head, by = "path", all = TRUE, suffixes = c("_base", "_head"))
both$same <- !is.na(both$sha_base) & !is.na(both$sha_head) & both$sha_base == both$sha_head
utils::write.table(both, file.path(out, "files.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
summary <- c(sprintf("base %s: %d files; head: %d files; same: %d", base_commit, nrow(sides$base), nrow(sides$head),
    sum(both$same)), "Different or on one side only:", both$path[!both$same])
writeLines(summary, file.path(out, "summary.txt"))
writeLines(summary)
# Only the files that differ are worth keeping.
for (path in both$path[both$same]) unlink(file.path(out, paste0(c("base__", "head__"), gsub("/", "__", path))))
# a file that differs, or is on one side only, ends the script as failed
if (!all(both$same)) quit(status = 1L)
