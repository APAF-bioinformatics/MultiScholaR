# KIT-361 A361-10 / D361-B: the one runner timing job (no key, no STRING call; run-tests `scripts`, package installed).
# Usage: Rscript tools/kit361-timing/timing.R <out-dir>     (run from the package root)
#
# Part 1 (A361-10): the main-process cost of phase A and phase B of the STRING split on the integration fixture, phase B
#   with a small answer and with one synthetic large answer (about 106 MB of results text, the size KIT-347 met), the
#   answer given through the same function the tab uses (`integrationStringReplay`). STRING is a mock: no request leaves.
#   Both phases run in the app's process: the window does not redraw during them; it keeps drawing while the child runs.
# Part 2 (D361-B): limma's camera and the pre-ranked GSEA on a real-sized public metabolomics view: the values of
#   Metabolomics Workbench ST002402 AN003914 (1798 features x 478 samples, downloaded here from its public URL, SHA-256
#   checked; never KC data), with KEGG compound identifiers of human pathways assigned to the features so that the sets
#   overlap; KEGG's own pathway tables are downloaded from rest.kegg.jp (public, no key).
# No pass threshold; the numbers are reported as measured.
args <- commandArgs(TRUE)
out <- if (length(args)) args[[length(args)]] else file.path(tempdir(), "kit361-timing")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, winslash = "/")
rows <- list()
note <- function(measure, value, unit = "", detail = "") {
    rows[[length(rows) + 1L]] <<- data.frame(measure = measure, value = value, unit = unit, detail = detail,
        stringsAsFactors = FALSE)
    cat(sprintf("%s\t%s\t%s\t%s\n", measure, format(value), unit, detail))
    utils::write.table(do.call(rbind, rows), file.path(out, "timing.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
proc <- function(field) {
    line <- grep(paste0("^", field, ":"), readLines("/proc/self/status"), value = TRUE)
    round(as.numeric(gsub("[^0-9]", "", line)) / 1024, 1)
}
timed <- function(expr) {
    start <- Sys.time()
    value <- tryCatch(expr, error = function(e) e)
    list(value = value, seconds = as.numeric(difftime(Sys.time(), start, units = "secs")))
}
note("r_version", as.character(getRversion()))
note("cpu", sub("^.*: ", "", grep("model name", readLines("/proc/cpuinfo"), value = TRUE)[[1L]]))

suppressPackageStartupMessages({ library(testthat); library(MultiScholaR) })
ns <- asNamespace("MultiScholaR")
root <- normalizePath(getwd())
Sys.setenv(TESTTHAT = "true")
setwd(file.path(root, "tests", "testthat"))
tenv <- new.env(parent = ns)
sys.source("helper-integration-string.R", envir = tenv)
borrow <- function(file) {
    for (expr in parse(file)) if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr, envir = tenv)
}
borrow("test-integration-enrichment.R")

# ---- Part 1 ----
part1 <- function() {
    request <- list(factor = "Factor1", view = "proteomics", database = "string")
    mock <- tenv$newStringMock(results_tsv = tenv$intEnrTerms)
    tenv$localNetworkFailure()
    httr2::local_mocked_responses(mock$handler)
    run <- function(label, answer = NULL) {
        fixture <- tenv$intEnrModel(tenv$intEnrProject())
        manager <- fixture$manager
        a <- timed(withCallingHandlers(
            tryCatch(runIntegrationEnrichment(manager, request, api_key = NULL, query = integrationStringCapture),
                integration_string_captured = function(captured) captured), warning = function(w) invokeRestart("muffleWarning")))
        captured <- a$value
        note(paste0("phaseA_", label), round(a$seconds, 3), "s", "main thread, no redraw; capture only (model read, ranking, mapping)")
        note(paste0("phaseA_", label, "_peak_rss"), proc("VmHWM"), "MiB", "process peak so far")
        body <- integrationStringBackgroundBody(list(ranked = captured$ranked, species = captured$species,
            options = utils::modifyList(captured$options, list(poll_interval_seconds = 0)), api_key = "timing-not-a-real-key"), NULL)
        response <- body$response
        if (!is.null(answer)) {
            response$response$results_tsv <- answer
            response$terms <- integrationStringTermsTable(answer)
            note(paste0("answer_", label), round(nchar(answer, "bytes") / 1024^2, 1), "MiB", paste(nrow(response$terms), "rows"))
        }
        b <- timed(runIntegrationEnrichment(manager, request, api_key = NULL, query = integrationStringReplay(response)))
        note(paste0("phaseB_", label), round(b$seconds, 3), "s", if (inherits(b$value, "error")) paste("ERROR:", conditionMessage(b$value)) else "main thread, no redraw; replay check, record rows, stored answer, head entry")
        note(paste0("phaseB_", label, "_peak_rss"), proc("VmHWM"), "MiB", "process peak so far")
        invisible(NULL)
    }
    run("small")
    template <- "KEGG\thsa%06d\tpathway %d\t5\t105\t1.5\ttop\t0.001\tafc\tP1,P2,P3,P4\tG1,G2\tG1,G2\t0.5_1\t1_1"
    per_row <- nchar(sprintf(template, 1234567L, 1234567L)) + 1L
    n <- ceiling(106e6 / per_row)
    answer <- paste0(paste(tenv$INT_STRING_ANSWER_HEADER, collapse = "\t"), "\n",
        paste(sprintf(template, seq_len(n), seq_len(n)), collapse = "\n"), "\n")
    run("large", answer)
}
environment(part1) <- tenv
p1 <- tryCatch(part1(), error = function(e) note("part1_error", conditionMessage(e)))

# ---- Part 2 ----
part2 <- function() {
    url <- "https://www.metabolomicsworkbench.org/studydownload/ST002402_AN003914_Results.txt"
    file <- tempfile(fileext = ".txt")
    utils::download.file(url, file, mode = "wb", quiet = TRUE)
    sha <- digest::digest(file, algo = "sha256", file = TRUE)
    note("ST002402_AN003914_sha256_ok", identical(sha, "247bbeab67c1ec99599204e90c8dd9249cff1a0d6bb4557cc7fea77e42217e12"), "", sha)
    x <- utils::read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
    x <- x[nzchar(x[[1L]]), , drop = FALSE]
    m <- as.matrix(x[-1L]); mode(m) <- "numeric"
    unlink(file)
    keep <- rowSums(!is.na(m) & m > 0) >= 10L
    m <- m[keep, , drop = FALSE]
    for (i in seq_len(nrow(m))) { bad <- is.na(m[i, ]) | m[i, ] <= 0; if (any(bad)) m[i, bad] <- min(m[i, !bad]) / 2 }
    y <- log2(m)
    note("view_features", nrow(y), "", "features kept (measured in at least 10 samples; the table is sparse, missing values set to half the feature's minimum)")
    note("view_samples", ncol(y), "")
    kegg <- timed(integrationDownloadKeggMapping("hsa"))
    if (inherits(kegg$value, "error")) stop("KEGG download: ", conditionMessage(kegg$value))
    note("kegg_download", round(kegg$seconds, 1), "s", kegg$value$release)
    table <- kegg$value$table
    compounds <- sort(unique(sub("^cpd:", "", table$compound)))
    set.seed(361L)
    n <- min(nrow(y), length(compounds))
    y <- y[sample.int(nrow(y), n), , drop = FALSE]
    rownames(y) <- sample(compounds, n)
    note("view_features_with_kegg_id", n, "", paste(length(compounds), "KEGG compounds in human pathways"))
    f <- as.numeric(scale(rank(colSums(m))))
    design <- cbind(`(Intercept)` = 1, factor = f)
    values <- list(y = y, design = design, f = f, counts = list(samples = ncol(y), features = nrow(y)))
    settings <- integrationGseaSettings()
    release <- kegg$value$release
    pathway_compounds <- table[c("pathway", "compound")]
    pathway_names <- unique(table[c("pathway", "name")])
    for (test in c("camera", "gsea")) {
        ranked <- data.frame(identifier = rownames(y), value = as.numeric(stats::cor(t(y), f)), stringsAsFactors = FALSE)
        r <- timed(integrationKeggEnrichment(ranked, pathway_compounds, pathway_names, "hsa", release, 361L, settings,
            test = test, values = if (test == "gsea") NULL else values))
        detail <- if (inherits(r$value, "error")) paste("ERROR:", class(r$value)[[1L]], conditionMessage(r$value)) else
            paste(nrow(r$value$terms), "sets tested")
        note(paste0("kegg_", test), round(r$seconds, 2), "s", paste(detail, "| main thread in the app; limit 120 s (VAL-97 (4))"))
        note(paste0("kegg_", test, "_peak_rss"), proc("VmHWM"), "MiB", "process peak so far")
    }
}
environment(part2) <- tenv
p2 <- tryCatch(part2(), error = function(e) note("part2_error", conditionMessage(e)))
cat("done\n")
