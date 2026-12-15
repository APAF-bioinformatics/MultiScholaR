# KIT-357: a STRING answer of any size is saved in the integration store (the codec refuses a row above 64 MiB; the
# KIT-347 lifecycle met a 106 MB answer), and one data set's refusal no longer discards the other data sets'
# enrichments. The limit is mocked small: no test allocates a large answer.

kit357Answer <- function(results_tsv) {
    list(service = "STRING", method = "valuesranks_enrichment", version = list(string_version = "12.5"),
        request = list(host = "https://string.example", species = "9606", identifiers = 3L),
        response = list(submission = list(job_id = "kit357"), status = list(status = "success"), results_tsv = results_tsv),
        terms = utils::read.delim(text = results_tsv, sep = "\t", quote = "", check.names = FALSE,
            stringsAsFactors = FALSE, comment.char = ""))
}

kit357Terms <- function(rows) {
    paste0("category\tterm\tdescription\tmembers\n",
        paste(sprintf("KEGG\thsa%05d\tpathway %d é\tP1,P2,P3,P4", seq_len(rows), seq_len(rows)), collapse = "\n"), "\n")
}

kit357Owner <- function(.local_envir = parent.frame()) {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    manager <- newIntegrationStateOwner(file.path(withr::local_tempdir(.local_envir = .local_envir), "store"))
    withr::defer(closeWorkflowStateOwner(manager), envir = .local_envir)
    manager
}

kit357Roundtrip <- function(manager, answer) {
    withWorkflowStateScope(manager, function() {
        stored <- integrationStoreServiceResponse(manager$.context, answer)
        table <- materializeWorkflowTable(manager$.context, stored$reference)
        list(stored = stored, table = table, back = integrationServiceResponseFromTable(table))
    })
}

test_that("KIT-357: an answer above the row limit is saved in pieces and read back byte-identically", {
    manager <- kit357Owner()
    answer <- kit357Answer(kit357Terms(60L))
    testthat::local_mocked_bindings(integrationServiceAnswerChunkChars = function() 500L, .package = "MultiScholaR")
    out <- kit357Roundtrip(manager, answer)
    pieces <- grep("^results_tsv\\.", out$table$part, value = TRUE)
    expect_gt(length(pieces), 2L)
    expect_lte(max(nchar(out$table$text, type = "chars")), 500L)
    expect_identical(out$back$response$results_tsv, answer$response$results_tsv)
    expect_identical(charToRaw(out$back$response$results_tsv), charToRaw(answer$response$results_tsv))
    expect_identical(out$back$terms, answer$terms)
    expect_identical(out$back$request, answer$request)
})

test_that("KIT-357: an answer under the limit keeps its saved form and its identity", {
    manager <- kit357Owner()
    answer <- kit357Answer(kit357Terms(3L))
    out <- kit357Roundtrip(manager, answer)
    expect_identical(as.character(out$table$part), c("service", "method", "version", "request", "submission", "status",
        "results_tsv"))
    json <- function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE, digits = NA, null = "null", na = "null"))
    logical_table <- data.frame(part = c("service", "method", "version", "request", "submission", "status", "results_tsv"),
        text = c("STRING", "valuesranks_enrichment", json(answer$version), json(answer$request),
            json(answer$response$submission), json(answer$response$status), answer$response$results_tsv),
        stringsAsFactors = FALSE)
    expect_identical(out$stored$sha256, digest::digest(lapply(as.list(logical_table), as.character), algo = "sha256"))
    expect_identical(out$back$response$results_tsv, answer$response$results_tsv)
})

test_that("KIT-357: the identity of an answer does not depend on the form it is saved in", {
    manager <- kit357Owner()
    answer <- kit357Answer(kit357Terms(60L))
    whole <- kit357Roundtrip(manager, answer)
    testthat::local_mocked_bindings(integrationServiceAnswerChunkChars = function() 500L, .package = "MultiScholaR")
    pieces <- kit357Roundtrip(manager, answer)
    expect_identical(pieces$stored$sha256, whole$stored$sha256)
    expect_identical(pieces$back$response, whole$back$response)
    expect_identical(pieces$back$terms, whole$back$terms)
})

test_that("KIT-357: a recorded answer saved in pieces replays equal to the original", {
    manager <- kit357Owner()
    answer <- kit357Answer(kit357Terms(60L))
    testthat::local_mocked_bindings(integrationServiceAnswerChunkChars = function() 500L, .package = "MultiScholaR")
    back <- kit357Roundtrip(manager, answer)$back
    expect_true(integrationCompareTable("terms", as.data.frame(answer$terms), as.data.frame(back$terms),
        1e-5)$within_tolerance)
    expect_identical(back$service, answer$service)
    expect_identical(back$method, answer$method)
    expect_identical(back$response$results_tsv, answer$response$results_tsv)
})

# integrationEnrichFactor on stand-ins for the store and the runs: three data sets, one refusing each way.
kit357Enrich <- function(run, download = function(...) list(database = "stand-in")) {
    testthat::local_mocked_bindings(
        integrationApiAssertProject = function(project) invisible(TRUE),
        integrationImportedObject = function(manager, ...) NULL,
        integrationViewOmics = function(object) c(rna = "transcriptomics", prot = "proteomics", met = "metabolomics"),
        runIntegrationEnrichment = run,
        integrationDownloadKeggMapping = download,
        integrationDownloadReactomeMapping = function(...) list(database = "stand-in"),
        integrationEnrichmentSummary = function(value, ...) list(tests = nrow(value$terms)),
        .package = "MultiScholaR", .env = parent.frame())
    integrationEnrichFactor(list(manager = NULL), list(factor = "Factor1", results = list(views = c("rna", "prot", "met"))),
        api_key = "stand-in-key", id_columns = list(met = "kegg_id"))
}

kit357Fake <- function() list(run = list(value = list(terms = data.frame(ID = "x", stringsAsFactors = FALSE))), entry = NULL)

test_that("KIT-357: one data set's refusal leaves the others' enrichments and is listed in skipped", {
    out <- kit357Enrich(function(manager, request, ...) {
        if (identical(request$view, "rna")) {
            integrationEnrichmentRefuse("integration_enrichment_service_failed", "STRING unreachable")
        }
        kit357Fake()
    })
    expect_setequal(names(out$enrichments), c("prot string", "met kegg", "met reactome"))
    expect_length(out$skipped, 1L)
    expect_match(out$skipped, "^rna, string: .*STRING unreachable.* \\(integration_enrichment_service_failed\\)$")
})

test_that("KIT-357: a store-level limit is not skipped and stops the call with its own message", {
    expect_error(kit357Enrich(function(manager, request, ...) {
        cli::cli_abort("metadata index is full", class = "saved_entity_limit")
    }), "metadata index is full", class = "saved_entity_limit")
})

test_that("KIT-357: replaying again, a refused download is that row's note and other errors are raised", {
    recorded <- list(`F|met|kegg` = list(entry = list(settings = list(factor = "Factor1", view = "met", database = "kegg",
        kegg_organism = "hsa", id_column = "kegg_id"))))
    testthat::local_mocked_bindings(
        integrationDownloadKeggMapping = function(...) {
            integrationEnrichmentRefuse("integration_enrichment_download_failed", "KEGG unreachable")
        },
        .package = "MultiScholaR")
    out <- integrationReplayEnrichment(NULL, recorded, mode = "query_again")
    expect_identical(nrow(out), 1L)
    expect_match(out$note, "KEGG unreachable")
    expect_false(out$terms_equal)
    testthat::local_mocked_bindings(integrationDownloadKeggMapping = function(...) stop("kit357 unexpected"),
        .package = "MultiScholaR")
    expect_error(integrationReplayEnrichment(NULL, recorded, mode = "query_again"), "kit357 unexpected")
})

test_that("KIT-357: a refused mapping download skips that database only, with its class", {
    out <- kit357Enrich(function(manager, request, ...) kit357Fake(),
        download = function(...) integrationEnrichmentRefuse("integration_enrichment_download_failed", "KEGG unreachable"))
    expect_setequal(names(out$enrichments), c("rna string", "prot string", "met reactome"))
    expect_length(out$skipped, 1L)
    expect_match(out$skipped, "^met, kegg: .*KEGG unreachable.* \\(integration_enrichment_download_failed\\)$")
})

test_that("KIT-357: an unexpected error is not caught", {
    expect_error(kit357Enrich(function(manager, request, ...) stop("kit357 unexpected")), "kit357 unexpected")
})
