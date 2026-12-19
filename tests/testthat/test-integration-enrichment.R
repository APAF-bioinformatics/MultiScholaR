# KIT-141: the integration enrichment kernels (R/utils_integration_enrichment.R). STRING is mocked with httr2's
# mocked responses, and httr2's transfer function is replaced by one that fails as a refused connection: no network
# and no real key. The key used here is an invented sentinel string.

SENTINEL_KEY <- "kit141-sentinel-not-a-real-key-Zq7w"
STRING_HOST <- "https://version-12-5.string-db.org"

stringRanked <- function(n = 12L) {
    data.frame(identifier = sprintf("P%05d", seq_len(n)), value = seq(2, -2, length.out = n),
        stringsAsFactors = FALSE)
}

stringEndpoint <- function(request) sub("[?].*$", "", sub("^.*/", "", httr2::req_get_url(request)))

stringFields <- function(request) {
    body <- httr2::req_get_body(request)
    if (is.null(body)) return(list())
    lapply(body, \(value) utils::URLdecode(as.character(value)))
}

# A STRING double: answers each endpoint, records every request, and (as a real call does) leaves the request in
# httr2's own record of the last request, which the client must clear.
newStringMock <- function(states = c("running", "success"), download_url = paste0(STRING_HOST,
    "/api/tsv/download?networkId=abc"), status_message = "done", results_tsv = paste0(
    intStringAnswer("KEGG", "hsa00010", "Glycolysis", 1.5, 0.001)), overrides = list(), known = NULL,
    duplicate_rows = FALSE) {
    log <- new.env()
    log$requests <- list()
    log$lookups <- list()
    log$hits <- integer()
    log$polls <- 0L
    json <- function(x, status = 200L) {
        httr2::response(status_code = status, headers = list(`Content-Type` = "application/json"),
            body = charToRaw(as.character(jsonlite::toJSON(x, auto_unbox = TRUE))))
    }
    # httr2 requires the mock's argument to be named `req`.
    handler <- function(req) {
        log$requests[[length(log$requests) + 1L]] <- req
        assign("last_request", req, envir = get("the", envir = asNamespace("httr2")))
        endpoint <- stringEndpoint(req)
        if (is.function(overrides[[endpoint]])) return(overrides[[endpoint]](req))
        switch(endpoint,
            version = json(list(list(string_version = "12.5", string_stable_address = STRING_HOST))),
            # KIT-429: the name look-up: one row per identifier STRING knows (`known`: NULL = every one sent); a
            # duplicated row for each when `duplicate_rows`.
            get_string_ids = {
                ids <- strsplit(stringFields(req)$identifiers, "\r", fixed = TRUE)[[1L]]
                log$lookups[[length(log$lookups) + 1L]] <- ids
                hit <- if (is.null(known)) ids else if (is.function(known)) known(ids) else ids[ids %in% known]
                log$hits <- c(log$hits, length(hit))
                rows <- lapply(hit, \(id) list(queryItem = id, queryIndex = match(id, ids) - 1L, stringId = paste0("9606.", id)))
                json(if (duplicate_rows) c(rows, rows) else rows)
            },
            valuesranks_enrichment_submit = json(list(list(job_id = "job42", status = "submitted"))),
            valuesranks_enrichment_status = {
                log$polls <- log$polls + 1L
                json(list(list(job_id = "job42", status = states[[min(log$polls, length(states))]],
                    message = status_message, page_url = paste0(STRING_HOST, "/cgi/network?networkId=abc"),
                    download_url = download_url, graph_url = paste0(STRING_HOST, "/api/image/x"))))
            },
            download = httr2::response(status_code = 200L,
                headers = list(`Content-Type` = "text/tab-separated-values"), body = charToRaw(results_tsv)),
            stop("unexpected endpoint ", endpoint)
        )
    }
    list(handler = handler, log = log)
}

# A network failure one level below httr2's mocked responses (run-tests 44783719082: a double that only declined the
# request reached no failure inside the client). Two layers, both in place in every STRING test, so no request can leave
# the machine:
#   - httr2's send function `req_perform` is replaced: for the endpoints named failing it does what httr2 does on a
#     refused connection (it keeps the request as its last request, builds its own failure, class `httr2_failure`,
#     with the curl error as parent, attaches the request, and with it the key in the body, and signals it); for any
#     other endpoint it calls httr2's own `req_perform`, which answers from the STRING double;
#   - httr2's transfer function `curl_fetch` (the call into curl) fails as a refused connection does, should a request
#     ever get past the double.
# `network$sent` counts the failures the send function raised, `network$transfers` the requests that reached the
# transfer function (none expected).
network <- new.env()
network$failing <- character()
network$sent <- 0L
network$transfers <- 0L
curlConnectError <- function(url) {
    structure(class = c("curl_error_couldnt_connect", "curl_error", "error", "condition"), list(
        message = sprintf("Failed to connect to %s port 443 after 0 ms: Could not connect to server",
            httr2::url_parse(url)$hostname), call = NULL))
}
curlConnectFailure <- function(handle, url, path) {
    network$transfers <- network$transfers + 1L
    stop(curlConnectError(url))
}
httr2Perform <- httr2::req_perform
failingPerform <- function(req, path = NULL, verbosity = NULL, mock = getOption("httr2_mock", NULL),
    error_call = rlang::current_env()) {
    if (!stringEndpoint(req) %in% network$failing) {
        return(httr2Perform(req, path = path, verbosity = verbosity, mock = mock, error_call = error_call))
    }
    network$sent <- network$sent + 1L
    the <- get("the", envir = asNamespace("httr2"))
    assign("last_request", req, envir = the)
    assign("last_response", NULL, envir = the)
    condition <- get("curl_cnd", envir = asNamespace("httr2"))(curlConnectError(httr2::req_get_url(req)))
    condition$request <- req
    rlang::cnd_signal(condition)
}
localNetworkFailure <- function(failing = character(), env = parent.frame()) {
    network$failing <- failing
    network$sent <- 0L
    network$transfers <- 0L
    # A third guard: a proxy that refuses every connection, so curl cannot reach the network either.
    withr::local_envvar(c(https_proxy = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9",
        http_proxy = "http://127.0.0.1:9", ALL_PROXY = "http://127.0.0.1:9", no_proxy = "", NO_PROXY = ""), .local_envir = env)
    testthat::local_mocked_bindings(curl_fetch = curlConnectFailure, req_perform = failingPerform, .package = "httr2",
        .env = env)
}
networkFailure <- function(req) NULL

runString <- function(mock, ranked = stringRanked(), key = SENTINEL_KEY, options = integrationStringOptions(
    poll_interval_seconds = 0), failing = character()) {
    localNetworkFailure(failing)
    httr2::local_mocked_responses(mock$handler)
    integrationStringRankedEnrichment(ranked, key, 9606, options)
}

containsSentinel <- function(x) length(grepRaw(SENTINEL_KEY, serialize(x, NULL), fixed = TRUE)) > 0L

test_that("the network-failure double raises httr2's own failure, carrying the request and its key", {
    skip_if_not_installed("httr2")
    withr::defer(integrationForgetHttpRequest())
    request <- httr2::request(paste0(STRING_HOST, "/api/json/valuesranks_enrichment_submit")) |>
        httr2::req_body_form(api_key = SENTINEL_KEY)
    # The send function's failure, and httr2's own failure from a refused transfer, carry the request and its key.
    local({
        localNetworkFailure("valuesranks_enrichment_submit")
        condition <- tryCatch(httr2::req_perform(request), error = \(e) e)
        expect_identical(network$sent, 1L)
        expect_s3_class(condition, "httr2_failure")
        expect_s3_class(condition$parent, "curl_error_couldnt_connect")
        expect_true(containsSentinel(condition$request))
        expect_true(containsSentinel(httr2::last_request()))
    })
    local({
        localNetworkFailure()
        condition <- tryCatch(httr2::req_perform(request), error = \(e) e)
        expect_identical(network$transfers, 1L)
        expect_s3_class(condition, "httr2_failure")
        expect_s3_class(condition$parent, "curl_error_couldnt_connect")
        expect_true(containsSentinel(condition))
    })
})

test_that("the STRING client sends the documented requests and returns the release, a request summary and the response", {
    skip_if_not_installed("httr2")
    mock <- newStringMock()
    ranked <- stringRanked()
    result <- runString(mock, ranked)

    requests <- mock$log$requests
    expect_identical(vapply(requests, stringEndpoint, ""), c("version", "get_string_ids", "valuesranks_enrichment_submit",
        "valuesranks_enrichment_status", "valuesranks_enrichment_status", "download"))
    expect_true(all(startsWith(vapply(requests, httr2::req_get_url, ""), paste0(STRING_HOST, "/api/"))))
    expect_identical(vapply(requests, httr2::req_get_method, ""), c("GET", "POST", "POST", "POST", "POST", "GET"))

    submit <- stringFields(requests[[3L]])
    expect_setequal(names(submit), c("species", "caller_identity", "identifiers", "api_key", "ge_fdr",
        "ge_enrichment_rank_direction"))
    expect_identical(submit$species, "9606")
    expect_identical(submit$caller_identity, "MultiScholaR")
    expect_identical(submit$identifiers, paste(ranked$identifier, ranked$value, sep = "\t", collapse = "\n"))
    expect_identical(submit$ge_fdr, "0.05")
    expect_identical(submit$ge_enrichment_rank_direction, "-1")
    expect_setequal(names(stringFields(requests[[4L]])), c("api_key", "job_id"))
    expect_identical(stringFields(requests[[4L]])$job_id, "job42")

    expect_identical(result$service, "STRING")
    expect_identical(result$version, list(string_version = "12.5", string_stable_address = STRING_HOST))
    expect_identical(result$request$species, "9606")
    expect_identical(result$request$identifiers, 12L)
    expect_identical(result$request$polls, 2L)
    expect_identical(result$request$identifiers_sha256,
        digest::digest(submit$identifiers, algo = "sha256", serialize = FALSE))
    expect_false("api_key" %in% names(result$request))
    expect_identical(result$response$submission$job_id, "job42")
    expect_identical(result$response$status$status, "success")
    expect_s3_class(result$terms, "data.frame")
    expect_identical(result$terms$termID, "hsa00010")
    expect_identical(result$terms$falseDiscoveryRate, 0.001)
})

test_that("the STRING key travels only in POST bodies, never in an address or a header", {
    skip_if_not_installed("httr2")
    # The service's download address carries a key: the client takes it out of the address and posts it instead.
    mock <- newStringMock(download_url = paste0(STRING_HOST, "/api/tsv/download?networkId=abc&api_key=",
        SENTINEL_KEY))
    runString(mock)
    for (request in mock$log$requests) {
        expect_false(grepl(SENTINEL_KEY, httr2::req_get_url(request), fixed = TRUE))
        expect_false(containsSentinel(unclass(request$headers)))
        expect_false(containsSentinel(request$options))
        fields <- stringFields(request)
        if (SENTINEL_KEY %in% unlist(fields)) {
            expect_identical(httr2::req_get_method(request), "POST")
            expect_identical(fields$api_key, SENTINEL_KEY)
        }
    }
    with_key <- vapply(mock$log$requests, \(request) identical(stringFields(request)$api_key, SENTINEL_KEY), TRUE)
    expect_identical(vapply(mock$log$requests, stringEndpoint, "")[with_key],
        c("get_string_ids", "valuesranks_enrichment_submit", "valuesranks_enrichment_status",
            "valuesranks_enrichment_status", "download"))
    download <- mock$log$requests[[6L]]
    expect_identical(httr2::req_get_url(download), paste0(STRING_HOST, "/api/tsv/download?networkId=abc"))
})

test_that("a planted sentinel key appears in no returned value, message, warning, condition, httr2 record or file", {
    skip_if_not_installed("httr2")
    work <- withr::local_tempdir()
    withr::local_dir(work)
    scanned_text <- character()
    scanned_conditions <- list()
    capture <- function(code) {
        withCallingHandlers(code,
            message = function(m) {
                scanned_text <<- c(scanned_text, conditionMessage(m))
                scanned_conditions <<- c(scanned_conditions, list(m))
                invokeRestart("muffleMessage")
            },
            warning = function(w) {
                scanned_text <<- c(scanned_text, conditionMessage(w))
                scanned_conditions <<- c(scanned_conditions, list(w))
                invokeRestart("muffleWarning")
            })
    }
    # The service echoes the key everywhere it could: in the download address, the status message, the table.
    echo <- newStringMock(download_url = paste0(STRING_HOST, "/api/tsv/download?networkId=abc&api_key=",
        SENTINEL_KEY), status_message = paste("job of key", SENTINEL_KEY, "finished"),
        results_tsv = intStringAnswer("KEGG", "hsa00010", paste("submitted with", SENTINEL_KEY), 1.5, 0.001))
    result <- capture(runString(echo))
    expect_false(containsSentinel(result))
    expect_true(grepl("[removed]", result$response$status$message, fixed = TRUE))

    # A refusal whose service message carries the key.
    refused <- newStringMock(overrides = list(valuesranks_enrichment_submit = function(request) {
        httr2::response(status_code = 200L, headers = list(`Content-Type` = "application/json"),
            body = charToRaw(sprintf('[{"status":"error","message":"key %s is not valid"}]', SENTINEL_KEY)))
    }))
    condition <- capture(tryCatch(runString(refused), integration_enrichment_service_failed = \(e) e))
    expect_s3_class(condition, "integration_enrichment_service_failed")
    expect_false(containsSentinel(condition))
    expect_false(grepl(SENTINEL_KEY, conditionMessage(condition), fixed = TRUE))
    expect_null(condition$parent)
    # A network failure at the submission, which carries the key: httr2's own failure holds the request.
    unreachable <- newStringMock(overrides = list(valuesranks_enrichment_submit = networkFailure))
    condition <- capture(tryCatch(runString(unreachable, failing = "valuesranks_enrichment_submit"),
        integration_enrichment_service_unreachable = \(e) e))
    expect_s3_class(condition, "integration_enrichment_service_unreachable")
    # The failure came from the send function, after the key was in the request, and nothing reached the transfer.
    expect_gte(network$sent, 1L)
    expect_identical(network$transfers, 0L)
    # The double answered the version; the submission never reached it (the send function failed first).
    expect_identical(vapply(unreachable$log$requests, stringEndpoint, ""), c("version", "get_string_ids"))
    expect_false(containsSentinel(condition))
    expect_null(condition$parent)
    expect_false(grepl(SENTINEL_KEY, conditionMessage(condition), fixed = TRUE))

    expect_false(containsSentinel(scanned_text))
    expect_false(containsSentinel(scanned_conditions))
    expect_null(httr2::last_request())
    expect_null(httr2::last_response())
    files <- c(list.files(work, recursive = TRUE, full.names = TRUE, all.files = TRUE),
        list.files(tempdir(), recursive = TRUE, full.names = TRUE, all.files = TRUE))
    sizes <- file.info(files)$size
    files <- files[!is.na(sizes) & sizes < 64 * 1024^2]
    on_disk <- vapply(files, \(path) length(grepRaw(SENTINEL_KEY, readBin(path, "raw", file.info(path)$size),
        fixed = TRUE)) > 0L, TRUE)
    expect_identical(sum(on_disk), 0L)
})

# KIT-375 (375-4): with the log file's stderr appender active, the planted key reaches the captured stderr stream in
# neither the refusal nor the network-failure case. A guard for the new sink, not expected to fail on base.
test_that("with setup_shiny_logger() active, a planted sentinel key does not appear on stderr", {
    skip_if_not_installed("httr2")
    withr::local_dir(withr::local_tempdir())
    withr::defer({
        logger::log_appender(logger::appender_console)
        logger::log_layout(logger::layout_simple)
        logger::log_formatter(logger::formatter_glue_or_sprintf)
        logger::log_threshold(logger::INFO)
        logger::delete_logger_index(index = 2)
    })
    setup_shiny_logger()
    refused <- newStringMock(overrides = list(valuesranks_enrichment_submit = function(request) {
        httr2::response(status_code = 200L, headers = list(`Content-Type` = "application/json"),
            body = charToRaw(sprintf('[{"status":"error","message":"key %s is not valid"}]', SENTINEL_KEY)))
    }))
    unreachable <- newStringMock(overrides = list(valuesranks_enrichment_submit = networkFailure))
    echo <- newStringMock(download_url = paste0(STRING_HOST, "/api/tsv/download?networkId=abc&api_key=",
        SENTINEL_KEY), status_message = paste("job of key", SENTINEL_KEY, "finished"))
    stream <- utils::capture.output({
        logger::log_info("kit375 guard canary")
        suppressWarnings(suppressMessages(try(runString(echo), silent = TRUE)))
        try(runString(refused), silent = TRUE)
        try(runString(unreachable, failing = "valuesranks_enrichment_submit"), silent = TRUE)
    }, type = "message")
    expect_true(any(grepl("kit375 guard canary", stream, fixed = TRUE)))
    expect_false(any(grepl(SENTINEL_KEY, stream, fixed = TRUE)))
})

test_that("KIT-360: STRING is polled up to 90 times, 10 s apart, and a timeout keeps its elapsed time and last status", {
    skip_if_not_installed("httr2")
    defaults <- integrationStringOptions()
    expect_identical(defaults$max_polls, 90L)
    expect_identical(defaults$poll_interval_seconds, 10)
    # The default ceiling is reached: 90 status queries, all answered "running" (no waiting between them).
    mock <- newStringMock(states = "running")
    localNetworkFailure()
    httr2::local_mocked_responses(mock$handler)
    condition <- expect_error(integrationStringRankedEnrichment(stringRanked(), SENTINEL_KEY, 9606,
        integrationStringOptions(poll_interval_seconds = 0)), class = "integration_enrichment_service_timeout")
    expect_identical(sum(vapply(mock$log$requests, stringEndpoint, "") == "valuesranks_enrichment_status"), 90L)
    expect_match(conditionMessage(condition), "asked 90 times over [0-9]+ seconds", perl = TRUE)
    expect_match(conditionMessage(condition), "last status was \"running\"", fixed = TRUE)
    expect_identical(condition$polls, 90L)
    expect_identical(condition$last_status, "running")
    expect_true(is.numeric(condition$elapsed_seconds) && condition$elapsed_seconds >= 0)
    expect_false(grepl(SENTINEL_KEY, conditionMessage(condition), fixed = TRUE))
})

test_that("KIT-360: the timeout's elapsed seconds are measured, and a status reply holding the key is redacted", {
    skip_if_not_installed("httr2")
    # The clock cannot be mocked (Sys.time is a base function with no binding in the package), so the wait is real:
    # two polls one second apart make at least 2 s, and the message and the condition state the same figure.
    mock <- newStringMock(states = "running")
    localNetworkFailure()
    httr2::local_mocked_responses(mock$handler)
    condition <- expect_error(integrationStringRankedEnrichment(stringRanked(), SENTINEL_KEY, 9606,
        integrationStringOptions(poll_interval_seconds = 1, max_polls = 2L)),
        class = "integration_enrichment_service_timeout")
    expect_identical(condition$polls, 2L)
    expect_gte(condition$elapsed_seconds, 2)
    expect_lt(condition$elapsed_seconds, 30)
    expect_match(conditionMessage(condition), sprintf("asked 2 times over %d seconds", as.integer(condition$elapsed_seconds)),
        fixed = TRUE)
    # A status reply that contains the key: it is removed from the message and from every field of the condition.
    leaking <- function(request) {
        httr2::response(status_code = 200L, headers = list(`Content-Type` = "application/json"),
            body = charToRaw(as.character(jsonlite::toJSON(list(list(job_id = "job42",
                status = paste("running", SENTINEL_KEY))), auto_unbox = TRUE))))
    }
    mock <- newStringMock(overrides = list(valuesranks_enrichment_status = leaking))
    httr2::local_mocked_responses(mock$handler)
    # Captured as the redaction test above does (tryCatch on the class), not through expect_error's returned value.
    condition <- tryCatch(integrationStringRankedEnrichment(stringRanked(), SENTINEL_KEY, 9606,
        integrationStringOptions(poll_interval_seconds = 0, max_polls = 2L)),
        integration_enrichment_service_timeout = \(e) e)
    expect_s3_class(condition, "integration_enrichment_service_timeout")
    expect_match(conditionMessage(condition), "[removed]", fixed = TRUE)
    expect_false(grepl(SENTINEL_KEY, conditionMessage(condition), fixed = TRUE))
    expect_false(containsSentinel(condition))
    expect_false(containsSentinel(condition$last_status))
    expect_match(condition$last_status, "[removed]", fixed = TRUE)
})

test_that("STRING failures are classed refusals with no partial result", {
    skip_if_not_installed("httr2")
    status <- function(code) function(request) httr2::response(status_code = code)
    expect_refusal <- function(mock, class, options = integrationStringOptions(poll_interval_seconds = 0),
        key = SENTINEL_KEY, failing = character()) {
        condition <- expect_error(runString(mock, key = key, options = options, failing = failing), class = class)
        expect_s3_class(condition, "integration_refused")
        expect_s3_class(condition, "integration_enrichment_refused")
        mock
    }
    mock <- expect_refusal(newStringMock(overrides = list(version = status(500L))),
        "integration_enrichment_service_failed")
    expect_length(mock$log$requests, 1L)
    mock <- expect_refusal(newStringMock(overrides = list(version = networkFailure)),
        "integration_enrichment_service_unreachable", failing = "version")
    expect_length(mock$log$requests, 0L)
    expect_identical(network$sent, 1L)
    expect_identical(network$transfers, 0L)
    expect_refusal(newStringMock(overrides = list(version = function(request) {
        httr2::response(status_code = 200L, body = charToRaw("not json"))
    })), "integration_enrichment_service_failed")
    mock <- expect_refusal(newStringMock(states = "failed"), "integration_enrichment_service_failed")
    expect_false("download" %in% vapply(mock$log$requests, stringEndpoint, ""))
    mock <- expect_refusal(newStringMock(states = "running"), "integration_enrichment_service_timeout",
        options = integrationStringOptions(poll_interval_seconds = 0, max_polls = 2L))
    expect_identical(sum(vapply(mock$log$requests, stringEndpoint, "") == "valuesranks_enrichment_status"), 2L)
    expect_refusal(newStringMock(overrides = list(download = status(404L))), "integration_enrichment_service_failed")
    expect_refusal(newStringMock(download_url = "http://version-12-5.string-db.org/api/tsv/download?x=1"),
        "integration_enrichment_service_failed")
    mock <- expect_refusal(newStringMock(), "integration_enrichment_key_missing", key = "")
    expect_length(mock$log$requests, 0L)
    mock <- newStringMock()
    localNetworkFailure()
    httr2::local_mocked_responses(mock$handler)
    expect_error(integrationStringRankedEnrichment(stringRanked(), SENTINEL_KEY, "human",
        integrationStringOptions(poll_interval_seconds = 0)), class = "integration_enrichment_parameters_invalid")
    expect_error(integrationStringRankedEnrichment(stringRanked(), SENTINEL_KEY, 9606,
        integrationStringOptions(host = "http://string-db.org")), class = "integration_enrichment_parameters_invalid")
    expect_length(mock$log$requests, 0L)
})

test_that("identifiers are mapped by the declared rule of each omic and counted", {
    accessions <- c("Q9Y261", "P04637", "P38398", "O15111", "Q13315", "P00533", "P01116", "P31749", "Q00987",
        "P42336")
    ranked <- data.frame(feature_id = c("P11111;Q22222", "P11111-2", "sp|P33333|ABC_HUMAN", "not_an_accession",
        "P44444", accessions), value = c(3, -5, 1, 2, NA, seq(1, 10)), stringsAsFactors = FALSE)
    mapped <- integrationEnrichmentMapIdentifiers(ranked, "proteomics")
    expect_identical(mapped$counts, list(features = 15L, mapped = 12L, unmapped = 1L, duplicated = 1L,
        missing_value = 1L))
    expect_identical(mapped$table$identifier, c("P11111", "P33333", accessions))
    expect_identical(mapped$table$feature_id[[1L]], "P11111-2")
    expect_identical(mapped$mapping$status, c("duplicated", "mapped", "mapped", "unmapped", "missing_value",
        rep("mapped", 10L)))
    expect_identical(mapped$rule$id_type, "uniprot")
    expect_identical(mapped$rule$minimum_mapped, 10L)

    # A tie of absolute values keeps the first in input order.
    tied <- data.frame(feature_id = c("P11111", "P11111-3", accessions), value = c(2, -2, seq(1, 10)))
    expect_identical(integrationEnrichmentMapIdentifiers(tied, "proteomics")$table$feature_id[[1L]], "P11111")

    genes <- data.frame(feature_id = c("ENSG00000141510.17", "TP53", sprintf("GENE%02d", 1:8), " "),
        value = c(1:10, 11))
    gene_map <- integrationEnrichmentMapIdentifiers(genes, "transcriptomics")
    expect_identical(gene_map$table$identifier[1:2], c("ENSG00000141510", "TP53"))
    expect_identical(gene_map$counts$unmapped, 1L)

    features <- sprintf("m%02d", 1:12)
    metabolites <- data.frame(feature_id = features, value = seq(-6, 5))
    annotation <- data.frame(feature_id = rev(features), chebi = rev(c("CHEBI:15377", "15903", "chebi:0017234", "",
        "CHEBI:15377; CHEBI:1", sprintf("CHEBI:%d", 100:106))), kegg = rev(c("cpd:C00031", sprintf("C%05d", 1:10),
        "x")), stringsAsFactors = FALSE)
    chebi <- integrationEnrichmentMapIdentifiers(metabolites, "metabolomics", "chebi", annotation, "chebi")
    expect_identical(chebi$mapping$identifier[1:5], c("CHEBI:15377", "CHEBI:15903", "CHEBI:17234", NA,
        "CHEBI:15377"))
    expect_identical(chebi$counts[c("mapped", "unmapped", "duplicated")], list(mapped = 10L, unmapped = 1L,
        duplicated = 1L))
    expect_identical(chebi$rule$id_column, "chebi")
    kegg <- integrationEnrichmentMapIdentifiers(metabolites, "lipidomics", "kegg", annotation, "kegg")
    expect_identical(kegg$table$identifier[[1L]], "C00031")
    expect_identical(kegg$counts$mapped, 11L)

    expect_error(integrationEnrichmentMapIdentifiers(metabolites, "metabolomics", "chebi"),
        class = "integration_enrichment_parameters_invalid")
    expect_error(integrationEnrichmentMapIdentifiers(ranked, "proteomics", "chebi"),
        class = "integration_enrichment_parameters_invalid")
    expect_error(integrationEnrichmentMapIdentifiers(ranked, "glycomics"),
        class = "integration_enrichment_parameters_invalid")
})

test_that("fewer than 10 mapped identifiers is refused with the counts", {
    ranked <- data.frame(feature_id = c(sprintf("P%05d", 10001:10009), "unknown"), value = 1:10)
    condition <- expect_error(integrationEnrichmentMapIdentifiers(ranked, "proteomics"),
        class = "integration_enrichment_too_few_mapped")
    expect_s3_class(condition, "integration_refused")
    expect_identical(condition$counts$mapped, 9L)
    expect_identical(condition$counts$unmapped, 1L)
    expect_match(conditionMessage(condition), "9 of 10 features have an identifier in the right form", fixed = TRUE)
    expect_false(grepl("matched", conditionMessage(condition), fixed = TRUE))
    ranked$feature_id[[10L]] <- "P10010"
    expect_identical(integrationEnrichmentMapIdentifiers(ranked, "proteomics")$counts$mapped, 10L)
})

pathwayFixture <- function() {
    ids <- sprintf("G%02d", 1:60)
    ranked <- data.frame(identifier = ids, value = seq(3, -3, length.out = 60), stringsAsFactors = FALSE)
    term2gene <- data.frame(term = rep(c("top", "bottom", "spread", "middle"), c(10, 10, 10, 15)),
        gene = c(ids[1:10], ids[51:60], ids[seq(1, 60, by = 6)], ids[21:35]), stringsAsFactors = FALSE)
    term2name <- data.frame(term = c("top", "bottom", "spread", "middle"), name = c("Top set", "Bottom set",
        "Spread set", "Middle set"), stringsAsFactors = FALSE)
    list(ranked = ranked, term2gene = term2gene, term2name = term2name)
}

test_that("the pathway test is deterministic with its seed and leaves the caller's random state alone", {
    skip_if_not_installed("clusterProfiler")
    fixture <- pathwayFixture()
    requireNamespace("clusterProfiler", quietly = TRUE)
    set.seed(7)
    before <- .Random.seed
    first <- integrationEnrichmentGsea(fixture$ranked, fixture$term2gene, fixture$term2name, seed = 11L)
    expect_identical(.Random.seed, before)
    second <- integrationEnrichmentGsea(fixture$ranked, fixture$term2gene, fixture$term2name, seed = 11L)
    expect_identical(first, second)
    expect_identical(first$method, "gsea")
    expect_identical(first$seed, 11L)
    expect_identical(first$settings, integrationGseaSettings())
    expect_true(all(c("ID", "pvalue", "p.adjust") %in% names(first$terms)))
    expect_setequal(first$terms$ID, c("top", "bottom", "spread", "middle"))
    expect_equal(first$terms$p.adjust, stats::p.adjust(first$terms$pvalue, "BH"))

    jittered <- integrationGseaSettings(p_adjust_method = "bonferroni", tie_jitter = 1e-4)
    third <- integrationEnrichmentGsea(fixture$ranked, fixture$term2gene, fixture$term2name, 5L, jittered)
    expect_identical(third, integrationEnrichmentGsea(fixture$ranked, fixture$term2gene, fixture$term2name, 5L,
        jittered))
    expect_identical(third$settings$p_adjust_method, "bonferroni")
    expect_equal(third$terms$p.adjust, stats::p.adjust(third$terms$pvalue, "bonferroni"))

    expect_error(integrationEnrichmentGsea(fixture$ranked, fixture$term2gene, fixture$term2name, seed = 1.5),
        class = "integration_enrichment_parameters_invalid")
    expect_error(integrationEnrichmentGsea(fixture$ranked, fixture$term2gene, fixture$term2name, 1L,
        integrationGseaSettings(p_adjust_method = "made-up")), class = "integration_enrichment_parameters_invalid")
})

test_that("an error of the pathway test is refused and no other test is run in its place", {
    skip_if_not_installed("clusterProfiler")
    fixture <- pathwayFixture()
    enricher_calls <- 0L
    local_mocked_bindings(
        GSEA = function(...) stop("the engine broke"),
        enricher = function(...) {
            enricher_calls <<- enricher_calls + 1L
            stop("the over-representation test must not run")
        },
        .package = "clusterProfiler"
    )
    condition <- expect_error(integrationEnrichmentGsea(fixture$ranked, fixture$term2gene, fixture$term2name, 1L),
        class = "integration_enrichment_method_failed")
    expect_s3_class(condition, "integration_refused")
    expect_match(condition$engine_message, "the engine broke", fixed = TRUE)
    expect_identical(enricher_calls, 0L)
})

test_that("the legacy Reactome helper keeps its fallback to over-representation on an error of the test", {
    skip_if_not_installed("clusterProfiler")
    fixture <- pathwayFixture()
    data_dir <- withr::local_tempdir()
    chebi <- sprintf("CHEBI:%d", 1:60)
    utils::write.table(data.frame(chebi_id = chebi[match(fixture$term2gene$gene, fixture$ranked$identifier)],
        reactome_id = paste0("R-HSA-", fixture$term2gene$term), reactome_term = fixture$term2name$name[
            match(fixture$term2gene$term, fixture$term2name$term)], organism = "Homo sapiens"),
        file.path(data_dir, "chebi_to_reactome.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
    local_mocked_bindings(getProjectPaths = function(omic_type, experiment_label) list(data_dir = data_dir))
    local_mocked_bindings(GSEA = function(...) stop("the engine broke"), .package = "clusterProfiler")
    expect_message(
        result <- runReactomeEnrichment(stats::setNames(fixture$ranked$value, chebi), mapping_table = NULL,
            project_dirs = list(), omic_type = "metabolomics", experiment_label = "demo", assay_name = "assay",
            reactome_organism = "Homo sapiens"),
        "Trying enricher instead", fixed = TRUE
    )
    expect_identical(names(result), c("termDescription", "enrichmentScore", "falseDiscoveryRate", "genesMapped",
        "mappedIDs", "comparison"))
    expect_true(nrow(result) >= 1L)
    expect_true("Top set" %in% result$termDescription)
    expect_equal(result$enrichmentScore, -log10(result$falseDiscoveryRate))
})

test_that("the KEGG kernel declares organism and release and returns its mapping tables", {
    skip_if_not_installed("clusterProfiler")
    fixture <- pathwayFixture()
    compounds <- sprintf("C%05d", 1:60)
    ranked <- data.frame(identifier = compounds, value = fixture$ranked$value, stringsAsFactors = FALSE)
    numbers <- c(top = "00010", bottom = "00020", spread = "00030", middle = "00040")
    gene <- compounds[match(fixture$term2gene$gene, fixture$ranked$identifier)]
    pathway_compounds <- data.frame(
        pathway = c(paste0("path:hsa", numbers[fixture$term2gene$term]), "path:mmu00010", "path:hsa00050"),
        compound = c(paste0("cpd:", gene), "cpd:C00001", "cpd:C99999"), stringsAsFactors = FALSE)
    pathway_names <- data.frame(pathway = paste0("path:map", numbers), name = fixture$term2name$name,
        stringsAsFactors = FALSE)
    result <- integrationKeggEnrichment(ranked, pathway_compounds, pathway_names, "hsa", "KEGG 116.0", 3L)
    expect_identical(result$database, "KEGG")
    expect_identical(result$organism, "hsa")
    expect_identical(result$release, "KEGG 116.0")
    expect_true(all(grepl("^path:hsa", result$term2gene$term)))
    expect_true(all(result$term2gene$gene %in% compounds))
    expect_false("path:hsa00050" %in% result$term2gene$term)
    expect_identical(sort(result$term2name$name), sort(fixture$term2name$name))
    expect_identical(result, integrationKeggEnrichment(ranked, pathway_compounds, pathway_names, "hsa",
        "KEGG 116.0", 3L))
    expect_error(integrationKeggEnrichment(ranked, pathway_compounds, pathway_names, "HSA", "KEGG 116.0", 3L),
        class = "integration_enrichment_parameters_invalid")
    expect_error(integrationKeggEnrichment(ranked, pathway_compounds, pathway_names, "hsa", "", 3L),
        class = "integration_enrichment_parameters_invalid")
    expect_error(integrationKeggEnrichment(ranked, pathway_compounds, pathway_names, "eco", "KEGG 116.0", 3L),
        class = "integration_enrichment_no_overlap")
})

test_that("the Reactome kernel resolves the organism and returns its mapping tables", {
    skip_if_not_installed("clusterProfiler")
    fixture <- pathwayFixture()
    chebi <- sprintf("CHEBI:%d", 1:60)
    ranked <- data.frame(identifier = chebi, value = fixture$ranked$value, stringsAsFactors = FALSE)
    gene <- chebi[match(fixture$term2gene$gene, fixture$ranked$identifier)]
    mapping <- data.frame(chebi_id = c(gene, gene[[1L]], "CHEBI:1"),
        reactome_id = c(paste0("R-HSA-", fixture$term2gene$term), "R-HSA-top", "R-MMU-1"),
        reactome_term = c(fixture$term2name$name[match(fixture$term2gene$term, fixture$term2name$term)], "Top set",
            "Mouse set"), organism = c(rep("Homo sapiens", nrow(fixture$term2gene) + 1L), "Mus musculus"),
        stringsAsFactors = FALSE)
    result <- integrationReactomeEnrichment(ranked, mapping, "homo sapiens", "Reactome 94", 3L)
    expect_identical(result$database, "Reactome")
    expect_identical(result$organism, "Homo sapiens")
    expect_identical(result$release, "Reactome 94")
    expect_identical(nrow(result$term2gene), nrow(fixture$term2gene))
    expect_false(anyDuplicated(result$term2gene) > 0L)
    expect_false("R-MMU-1" %in% result$term2gene$term)
    expect_identical(result, integrationReactomeEnrichment(ranked, mapping, "Homo sapiens", "Reactome 94", 3L))
    expect_error(integrationReactomeEnrichment(ranked, mapping, "Klebsiella pneumoniae", "Reactome 94", 3L),
        class = "multischolar_reactome_organism")
    no_overlap <- data.frame(identifier = sprintf("CHEBI:%d", 1001:1012), value = 1:12)
    expect_error(integrationReactomeEnrichment(no_overlap, mapping, "Homo sapiens", "Reactome 94", 3L),
        class = "integration_enrichment_no_overlap")
})

# ------------------------------------------------------------------------------------------------
# KIT-141 part 2: enrichment of a trained model's factor (INT-18, INT-19; audits ENG-07, ENG-09, ENG-15, SCI-08,
# SCI-09). The model is the stored double-precision reference (tests/testdata/integration/mofa_reference) returned by a
# stand-in trainer on the tier-1 corpus imported into a store, as test-integration-outputs.R. STRING is the double above
# (no network, the sentinel key); KEGG and Reactome tables are small fixtures. Declared before the run:
#   - every measured feature of the data set is ranked (not only the model's), each by its correlation with the factor,
#     equal (1e-12) to an independent computation on the whole matrix; read in pages of any size, the same ranking;
#   - the factor is oriented so that its largest absolute weight over all data sets is positive;
#   - the key appears in no returned value, the head, any file of the project (its store decoded), R's temporary folder
#     or the record bundle; the scan finds a planted copy; the key given as a setting is refused before anything runs;
#   - the record, its sheets, the study parameters, the methods paragraph and the report describe the enrichment; the
#     project reopens and a replay repeats it offline from the recorded answer, and "query again" reports differences;
#   - a result is not reused after the settings or the model change;
#   - KEGG/Reactome: identifiers from the chosen column, several features on one compound collapsed to the largest
#     absolute correlation, pathways sized by measured mapped compounds, refused when none is testable; downloads labelled
#     with the release read before and after, a release changed in between refused.
# ------------------------------------------------------------------------------------------------

intEnrData <- function() normalizePath(testthat::test_path("..", "testdata", "integration"), mustWork = FALSE)
intEnrStored <- function(name) utils::read.delim(file.path(intEnrData(), "mofa_reference", paste0(name, ".tsv")),
    check.names = FALSE, stringsAsFactors = FALSE)

intEnrTrainer <- function() {
    function(views, options) {
        factors <- intEnrStored("factors")
        f <- as.matrix(factors[-1L])
        rownames(f) <- factors$biological_sample
        f <- f[colnames(views[[1L]]), , drop = FALSE]
        w <- intEnrStored("weights")
        weights <- lapply(stats::setNames(names(views), names(views)), function(view) {
            rows <- w[w$view == view, , drop = FALSE]
            m <- as.matrix(rows[-(1:2)])
            rownames(m) <- paste(view, rows$feature_id, sep = ":")
            m[rownames(views[[view]]), , drop = FALSE]
        })
        v <- intEnrStored("variance_explained")
        r2 <- matrix(v$r2_percent, nrow = length(unique(v$factor)), dimnames = list(unique(v$factor), unique(v$view)))
        r2 <- r2[, names(views), drop = FALSE]
        list(factors = f, weights = weights, r2_per_factor = r2, r2_total = colSums(r2), elbo = c(-2, -1), iterations = 186L,
            options = options, versions = list(MOFA2 = "stored reference"), messages = character(),
            model_file = list(bytes = as.raw(1:3), sha256 = strrep("d", 64L), size = 3))
    }
}

intEnrProject <- function(.local_envir = parent.frame()) {
    testthat::skip_if_not(dir.exists(file.path(intEnrData(), "corpus")), "the tier-1 corpus is not present")
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    testthat::skip_if_not_installed("httr2")
    root <- withr::local_tempdir(.local_envir = .local_envir)
    results_dir <- file.path(root, "results", "integration")
    paths <- list(base_dir = root, integration_dir = file.path(root, "integration"),
        source_dir = file.path(root, "scripts", "integration"), results_dir = results_dir,
        mofa_tables_dir = file.path(results_dir, "mofa", "tables"), mofa_plots_dir = file.path(results_dir, "mofa", "plots"))
    dir.create(paths$source_dir, recursive = TRUE)
    for (omic in c("lipidomics", "metabolomics", "proteomics", "transcriptomics")) {
        dir <- file.path(paths$integration_dir, omic)
        dir.create(dir, recursive = TRUE)
        stopifnot(all(file.copy(list.files(file.path(intEnrData(), "corpus", omic), full.names = TRUE), dir)))
    }
    paths
}

intEnrModel <- function(paths, close = TRUE, .local_envir = parent.frame()) {
    manager <- newIntegrationStateOwner(file.path(paths$source_dir, paste0("store-", basename(tempfile()))))
    if (close) withr::defer(closeWorkflowStateOwner(manager), envir = .local_envir)
    scan <- integrationScanProject(paths$integration_dir)
    integrationCommitImport(manager, integrationImportRequest(scan, scan$views$view))
    run <- runIntegrationModel(manager, trainer = intEnrTrainer())
    list(manager = manager, run = run)
}

intEnrTerms <- intStringAnswer(c("KEGG", "Process"), c("hsa00010", "GO:0008150"), c("Glycolysis", "biological_process"),
    c(1.5, -1.2), c(0.001, 0.01))

# The STRING double active in the caller's scope: every request answered, nothing can reach the network.
intEnrLocalString <- function(results_tsv = intEnrTerms, env = parent.frame()) {
    mock <- newStringMock(results_tsv = results_tsv)
    localNetworkFailure(env = env)
    httr2::local_mocked_responses(mock$handler, env = env)
    mock
}

intEnrQuery <- function(ranked, api_key, species, options) {
    options$poll_interval_seconds <- 0
    integrationStringRankedEnrichment(ranked, api_key, species, options)
}

# Every file under the folders that holds the sentinel: as bytes, and decoded (qs2, Parquet, RDS) so that a compressed
# copy in the store is found too.
intEnrFilesHoldingKey <- function(dirs) {
    files <- unique(unlist(lapply(dirs[dir.exists(dirs)], list.files, recursive = TRUE, full.names = TRUE, all.files = TRUE)))
    files <- files[file.exists(files) & !dir.exists(files)]
    hit <- vapply(files, function(path) {
        size <- file.info(path)$size
        if (is.na(size) || size > 256 * 1024^2) return(FALSE)
        if (length(grepRaw(SENTINEL_KEY, readBin(path, "raw", size), fixed = TRUE))) return(TRUE)
        decoded <- tryCatch(if (grepl("\\.qs2$", path)) qs2::qs_read(path) else if (grepl("\\.parquet$", path))
            as.data.frame(arrow::read_parquet(path)) else if (grepl("\\.rds$", path)) readRDS(path) else NULL,
            error = function(error) NULL)
        !is.null(decoded) && containsSentinel(decoded)
    }, logical(1))
    files[hit]
}

# The ranking computed independently on the whole matrix: runs averaged per biological sample, the oriented factor,
# the correlation over the samples where both are observed, at least `min_samples` of them.
intEnrIndependentRanking <- function(manager, value, factor, view, min_samples = 5L, method = "pearson") {
    object <- integrationImportedObject(manager)
    table <- object@views[[view]]
    m <- as.matrix(table[-1L])
    design <- object@design_matrix
    design <- design[design$omic == integrationViewOmics(object)[[view]], , drop = FALSE]
    key <- design$biological_sample[match(colnames(m), design$run)]
    weights <- integrationModelWeights(manager, value)
    i <- which.max(abs(weights[[factor]]))
    sign <- if (weights[[factor]][[i]] < 0) -1 else 1
    samples <- value$factors$biological_sample
    f <- sign * value$factors[[factor]]
    x <- vapply(samples, function(s) {
        cols <- which(key == s)
        if (!length(cols)) return(rep(NA_real_, nrow(m)))
        out <- rowMeans(m[, cols, drop = FALSE], na.rm = TRUE)
        out[is.nan(out)] <- NA_real_
        out
    }, numeric(nrow(m)))
    r <- vapply(seq_len(nrow(m)), function(j) {
        ok <- !is.na(x[j, ]) & !is.na(f)
        if (sum(ok) < min_samples || stats::var(x[j, ok]) == 0) return(NA_real_)
        stats::cor(x[j, ok], f[ok], method = method)
    }, numeric(1))
    list(feature_id = as.character(table$feature_id), correlation = r, sign = as.integer(sign),
        anchor = list(view = weights$view[[i]], feature_id = weights$feature_id[[i]]))
}

test_that("KIT-141: every measured feature is ranked by its correlation with the oriented factor, read in pages", {
    paths <- intEnrProject()
    fixture <- intEnrModel(paths)
    manager <- fixture$manager
    intEnrLocalString()
    out <- runIntegrationEnrichment(manager, list(factor = "Factor1", view = "proteomics", database = "string"),
        api_key = SENTINEL_KEY, query = intEnrQuery)
    ranking <- out$ranking$value
    independent <- intEnrIndependentRanking(manager, fixture$run$value, "Factor1", "proteomics")
    object <- integrationImportedObject(manager)
    expect_identical(nrow(ranking$ranking), nrow(object@views$proteomics))
    expect_gt(nrow(ranking$ranking), fixture$run$value$view_summary$features_model[fixture$run$value$view_summary$view == "proteomics"] - 1L)
    expect_identical(ranking$ranking$feature_id, independent$feature_id)
    expect_equal(ranking$ranking$correlation, independent$correlation, tolerance = 1e-12)
    expect_identical(ranking$ranking$status == "ranked", !is.na(independent$correlation))
    expect_identical(ranking$direction$sign, independent$sign)
    expect_identical(ranking$direction[c("view", "feature_id")], independent$anchor)
    expect_identical(ranking$direction$rule, "largest_absolute_weight_positive")
    expect_identical(ranking$counts$features, nrow(ranking$ranking))
    # Pages of 37 rows give the same ranking.
    pages <- function(view, columns, kernel) {
        table <- object@views[[view]][columns]
        for (start in seq.int(1L, nrow(table), by = 37L)) kernel(table[start:min(nrow(table), start + 36L), , drop = FALSE], start - 1L)
    }
    export <- manager$.context$snapshot$exports$integration_mofa_model
    paged <- integrationEnrichmentRank(integrationImportedObject(manager, fields = c("features", "design_matrix", "inputs")),
        manager, export$source, fixture$run$value, export$parameters, "Factor1", "proteomics", "pearson", 5L, pages = pages)
    expect_identical(paged$ranking, ranking$ranking)
    # Spearman, and a higher minimum, are declared settings of their own (another ranking).
    spearman <- runIntegrationEnrichment(manager, list(factor = "Factor1", view = "proteomics", database = "string",
        correlation_method = "spearman", min_samples = 15L), api_key = SENTINEL_KEY, query = intEnrQuery)
    expect_false(identical(spearman$ranking$reference$entity_id, out$ranking$reference$entity_id))
    independent <- intEnrIndependentRanking(manager, fixture$run$value, "Factor1", "proteomics", 15L, "spearman")
    expect_equal(spearman$ranking$value$ranking$correlation, independent$correlation, tolerance = 1e-12)
    expect_identical(spearman$ranking$value$counts$too_few_samples, sum(spearman$ranking$value$ranking$status == "too_few_samples"))
})

test_that("KIT-429: the look-up counts are saved with the answer and read back; an older answer reads as not recorded", {
    paths <- intEnrProject()
    fixture <- intEnrModel(paths)
    manager <- fixture$manager
    mock <- newStringMock(results_tsv = intEnrTerms, known = \(ids) ids[seq_along(ids) %% 2L == 0L])
    localNetworkFailure()
    httr2::local_mocked_responses(mock$handler)
    request <- list(factor = "Factor1", view = "proteomics", database = "string")
    out <- runIntegrationEnrichment(manager, request, api_key = SENTINEL_KEY, query = intEnrQuery)
    lookup <- out$run$value$service$identifier_lookup
    # I429-04: the name look-up is recorded as an external resource beside the values/ranks call.
    resources <- Filter(\(r) identical(r$service, "string-db"), manager$.context$snapshot$external_resources)
    summaries <- vapply(resources, \(r) as.character(r$query_summary), "")
    expect_identical(sum(startsWith(summaries, "name look-up")), 1L)
    expect_identical(sum(startsWith(summaries, "values/ranks enrichment")), 1L)
    expect_identical(lookup$state, "recorded")
    expect_identical(lookup$sent, sum(lengths(mock$log$lookups)))
    expect_identical(lookup$recognised, sum(mock$log$hits))
    expect_identical(lookup$unrecognised, lookup$sent - lookup$recognised)
    expect_identical(lookup$sent, as.integer(out$run$value$mapping_counts$mapped))
    # Saved and read back: the same counts, and they reach the summary.
    table <- withWorkflowStateScope(manager, function()
        materializeWorkflowTable(manager$.context, out$entry$stored$reference))
    back <- integrationServiceResponseFromTable(table)
    expect_identical(integrationStringLookupCounts(back$request), lookup)
    texts <- integrationGuiTexts()
    expect_true(sprintf(texts[["enrich_string_lookup"]], lookup$sent, lookup$recognised, lookup$unrecognised) %in%
        integrationEnrichmentSummary(out$run$value, texts, out$entry))
    # An answer saved before the look-up (no `lookup` in its request) reads as not recorded and keeps its old checksum;
    # a new answer has a new one, because the counts are part of the saved answer (the product itself is unchanged).
    old <- table
    row <- old$part == "request"
    parsed <- jsonlite::fromJSON(old$text[row], simplifyVector = FALSE)
    parsed$lookup <- NULL
    old$text[row] <- as.character(jsonlite::toJSON(parsed, auto_unbox = TRUE, digits = NA, null = "null", na = "null"))
    expect_identical(integrationStringLookupCounts(integrationServiceResponseFromTable(old)$request)$state, "not_recorded")
    expect_false(identical(integrationEnrichmentTableSha256(old), out$entry$stored$sha256))
    replayed <- runIntegrationEnrichment(manager, request, response = integrationServiceResponseFromTable(old))
    expect_null(replayed$run$value$service$identifier_lookup)
    expect_identical(replayed$run$value$terms, out$run$value$terms)
    expect_true(texts[["enrich_string_lookup_not_recorded"]] %in% integrationEnrichmentSummary(replayed$run$value, texts))
})

test_that("KIT-141: the STRING key reaches no returned value, head, project file, temporary file or record; given as a setting it is refused", {
    paths <- intEnrProject()
    fixture <- intEnrModel(paths, close = FALSE)
    manager <- fixture$manager
    mock <- intEnrLocalString()
    texts <- integrationRecordTexts()
    messages <- character()
    out <- withCallingHandlers(runIntegrationEnrichment(manager, list(factor = "Factor2", view = "transcriptomics",
        database = "string"), api_key = SENTINEL_KEY, query = intEnrQuery),
        message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") },
        warning = function(w) { messages <<- c(messages, conditionMessage(w)); invokeRestart("muffleWarning") })
    # The key was sent (the double saw it) and kept nowhere.
    expect_true(any(vapply(mock$log$requests, \(request) identical(stringFields(request)$api_key, SENTINEL_KEY), TRUE)))
    expect_false(containsSentinel(out))
    expect_false(containsSentinel(messages))
    expect_false(containsSentinel(manager$.context$snapshot))
    expect_false(containsSentinel(manager$.context$pending_provenance))
    expect_null(httr2::last_request())
    # The STRING release and the answer are kept: the answer as a table of the store, its reference on the head.
    entry <- manager$.context$snapshot$exports$integration_mofa_model$enrichment[["Factor2|transcriptomics|string"]]
    expect_true(isWorkflowTableReference(entry$stored$reference))
    expect_no_error(collectWorkflowNativeReferences(entry))
    expect_identical(out$run$value$service$version$string_version, "12.5")
    expect_identical(out$run$value$terms$termID, c("hsa00010", "GO:0008150"))
    # The record bundle (report renderer stood in) and the whole project folder, its store decoded, and R's temporary
    # folder hold no copy.
    bundle <- integrationWriteRecordBundle(manager, file.path(paths$base_dir, "report"), format = "html",
        renderFn = function(record_path, output_dir, format) writeLines("report", file.path(output_dir, "integration_report.html")))
    expect_true(file.exists(bundle$files[[1L]]))
    expect_identical(intEnrFilesHoldingKey(c(paths$base_dir, tempdir())), character())
    # The scan finds a planted copy, stored in a table of a store or in a qs2 file.
    planted <- newIntegrationStateOwner(file.path(paths$base_dir, "planted"))
    withWorkflowStateScope(planted, function() saveWorkflowOwnedTable(planted$.context, data.frame(x = SENTINEL_KEY)))
    closeWorkflowStateOwner(planted)
    qs2::qs_save(list(key = SENTINEL_KEY), file.path(paths$base_dir, "planted", "planted.qs2"), compress_level = 3L)
    expect_gte(length(intEnrFilesHoldingKey(file.path(paths$base_dir, "planted"))), 2L)
    unlink(file.path(paths$base_dir, "planted"), recursive = TRUE)
    # The key given as a setting: refused before anything is computed or kept.
    entries <- length(list.files(manager$.context$store$directory, recursive = TRUE))
    expect_error(runIntegrationEnrichment(manager, list(factor = "Factor2", view = "transcriptomics", database = "string",
        api_key = SENTINEL_KEY), query = intEnrQuery), class = "integration_enrichment_parameters_invalid")
    expect_identical(length(list.files(manager$.context$store$directory, recursive = TRUE)), entries)
    expect_identical(intEnrFilesHoldingKey(c(paths$base_dir, tempdir())), character())
    closeWorkflowStateOwner(manager)
})

test_that("KIT-141: the record, its sheets, study parameters, methods paragraph and report describe the enrichment; a reopened project replays it offline", {
    paths <- intEnrProject()
    fixture <- intEnrModel(paths, close = FALSE)
    manager <- fixture$manager
    texts <- integrationRecordTexts()
    local({
        intEnrLocalString()
        runIntegrationEnrichment(manager, list(factor = "Factor1", view = "proteomics", database = "string"),
            api_key = SENTINEL_KEY, query = intEnrQuery)
    })
    record <- buildWorkflowAnalysisRecord(manager)
    block <- record$analyses$integration_mofa_model$integration
    expect_length(block$enrichment, 1L)
    json <- file.path(paths$base_dir, "record.json")
    jsonlite::write_json(record, json, auto_unbox = TRUE, digits = I(17), null = "null", na = "null")
    read <- jsonlite::read_json(json, simplifyVector = FALSE)
    tables <- integrationRecordTables(read)
    expect_true(all(c("integration_enrichment", "integration_enrichment_terms") %in% names(tables)))
    summary <- tables$integration_enrichment
    expect_identical(nrow(summary), 1L)
    expect_identical(summary[[texts[["col_enrich_database"]]]], "STRING")
    expect_match(summary[[texts[["col_enrich_release"]]]], "STRING 12.5 (https://version-12-5.string-db.org)", fixed = TRUE)
    expect_identical(tables$integration_enrichment_terms[[texts[["col_enrich_term"]]]], c("hsa00010", "GO:0008150"))
    methods <- integrationMethodsText(read)
    expect_identical(integrationMethodsText(record), methods)
    for (fragment in c("every measured feature of a data set", "values/ranks", "STRING 12.5", "Benjamini-Hochberg")) {
        expect_true(grepl(fragment, methods, fixed = TRUE), info = fragment)
    }
    lines <- integrationStudyParameterLines(read)
    expect_true(all(texts[c("section_enrichment", "section_enrichment_terms")] %in% lines))
    if (rmarkdown::pandoc_available()) {
        report <- renderIntegrationReport(json, paths$base_dir, "html")
        html <- paste(readLines(report, warn = FALSE), collapse = "\n")
        expect_match(html, texts[["section_enrichment"]], fixed = TRUE)
        expect_match(html, "GO:0008150", fixed = TRUE)
    }
    # Reopened and replayed: offline from the recorded answer (the STRING client must not be called).
    root <- dirname(manager$.context$store$directory)
    closeWorkflowStateOwner(manager)
    no_query <- function(...) stop("STRING was queried during an offline replay")
    localNetworkFailure()
    replay <- suppressWarnings(replayIntegrationProject(root, file.path(paths$base_dir, "replay"), trainer = intEnrTrainer(),
        enrichment_query = no_query))
    comparison <- replay$enrichment_comparison
    expect_identical(comparison$enrichment, "Factor1|proteomics|string")
    expect_identical(comparison$mode, "recorded")
    expect_true(comparison$ranking_equal)
    expect_true(comparison$terms_identical)
    expect_identical(network$sent + network$transfers, 0L)
    # Query again: STRING asked anew (the double answers with another table); the differences are reported.
    local({
        intEnrLocalString(results_tsv = intStringAnswer("KEGG", c("hsa00010", "hsa00020"), c("Glycolysis", "TCA cycle"), c(1.5, 1.1),
            c(0.001, 0.02)))
        again <- suppressWarnings(replayIntegrationProject(root, file.path(paths$base_dir, "replay-again"),
            trainer = intEnrTrainer(), enrichment_mode = "query_again", enrichment_api_key = SENTINEL_KEY,
            enrichment_query = intEnrQuery))
        cmp <- again$enrichment_comparison
        expect_identical(cmp$mode, "query_again")
        expect_false(cmp$terms_identical)
        expect_identical(cmp$terms_only_recorded, 1L)
        expect_identical(cmp$terms_only_repeated, 1L)
        expect_false(containsSentinel(again))
    })
})

test_that("KIT-141: the record's workbook reads back, every sheet, without and with an enrichment (run-tests 44799395381)", {
    paths <- intEnrProject()
    fixture <- intEnrModel(paths)
    manager <- fixture$manager
    texts <- integrationRecordTexts()
    readBack <- function(name) {
        record <- buildWorkflowAnalysisRecord(manager)
        tables <- workflowAnalysisRecordTables(record)
        path <- file.path(paths$base_dir, paste0(name, ".xlsx"))
        writeWorkflowAnalysisRecordWorkbook(record, path)
        sheets <- openxlsx::getSheetNames(path)
        expect_true(all(INTEGRATION_RECORD_SHEETS %in% sheets))
        for (sheet in sheets) {
            expect_no_error(suppressWarnings(openxlsx::read.xlsx(path, sheet = sheet, colNames = FALSE)))
        }
        for (sheet in INTEGRATION_RECORD_SHEETS) {
            expect_false(anyNA(names(tables[[sheet]])), info = sheet)
            cells <- openxlsx::read.xlsx(path, sheet = sheet, colNames = FALSE, skipEmptyRows = FALSE)
            expect_identical(unname(unlist(cells[1L, ])), names(tables[[sheet]]), info = sheet)
        }
        lapply(c("integration_enrichment", "integration_enrichment_terms"), function(sheet)
            # sep.names = " ": openxlsx otherwise reads the blanks of a header as dots ("Term.or.pathway").
            openxlsx::read.xlsx(path, sheet = sheet, check.names = FALSE, sep.names = " "))
    }
    none <- readBack("without")
    expect_identical(none[[1L]][[texts[["col_factor"]]]], texts[["none_recorded"]])
    expect_identical(none[[2L]][[texts[["col_factor"]]]], texts[["none_recorded"]])
    local({
        intEnrLocalString()
        runIntegrationEnrichment(manager, list(factor = "Factor1", view = "proteomics", database = "string"),
            api_key = SENTINEL_KEY, query = intEnrQuery)
    })
    enriched <- readBack("with")
    expect_identical(enriched[[1L]][[texts[["col_factor"]]]], "Factor1")
    expect_identical(enriched[[1L]][[texts[["col_enrich_database"]]]], "STRING")
    expect_identical(enriched[[2L]][[texts[["col_enrich_term"]]]], c("hsa00010", "GO:0008150"))
})

test_that("KIT-141: no enrichment result is reused after its settings or the model change", {
    paths <- intEnrProject()
    fixture <- intEnrModel(paths)
    manager <- fixture$manager
    intEnrLocalString()
    first <- runIntegrationEnrichment(manager, list(factor = "Factor1", view = "proteomics", database = "string"),
        api_key = SENTINEL_KEY, query = intEnrQuery)
    again <- runIntegrationEnrichment(manager, list(factor = "Factor1", view = "proteomics", database = "string"),
        api_key = SENTINEL_KEY, query = intEnrQuery)
    expect_identical(again$ranking$status, "hit")
    other <- runIntegrationEnrichment(manager, list(factor = "Factor1", view = "proteomics", database = "string",
        string_fdr = 0.01), api_key = SENTINEL_KEY, query = intEnrQuery)
    expect_false(identical(other$run$reference$entity_id, first$run$reference$entity_id))
    # A saved answer for another list of features is refused.
    response <- integrationServiceResponseFromTable(withWorkflowStateScope(manager, function()
        materializeWorkflowTable(manager$.context, first$entry$stored$reference)))
    expect_error(runIntegrationEnrichment(manager, list(factor = "Factor2", view = "proteomics", database = "string"),
        response = response), class = "integration_enrichment_response_mismatch")
    # A new model starts without the earlier model's enrichments.
    runIntegrationModel(manager, list(seed = 7L), trainer = intEnrTrainer())
    expect_null(manager$.context$snapshot$exports$integration_mofa_model$enrichment)
})

test_that("KIT-141: the tab's request carries no key; the tab and its texts are behind the gate", {
    request <- integrationEnrichmentRequest(list(factor = "Factor1", view = "metabolomics_GCMS", database = "kegg",
        id_column = "kegg", string_key = SENTINEL_KEY, min_samples = 5L))
    expect_false(containsSentinel(request))
    expect_identical(request$id_column, "kegg")
    withr::local_options(MultiScholaR.integration_gui = TRUE)
    html <- as.character(htmltools::renderTags(mod_integration_enrichment_ui("integration_enrichment"))$html)
    for (id in c("integration-enrichment-run", "integration-enrichment-download", "integration-enrichment-terms")) {
        expect_match(html, sprintf('data-testid="%s"', id), fixed = TRUE)
    }
    expect_match(html, 'type="password"', fixed = TRUE)
    expect_match(html, "free for academic use only", fixed = TRUE)
})

# KEGG and Reactome on a small data set of compounds (no model needed): the kernel on a ranking product.
intEnrPathwayFixture <- function() {
    ids <- sprintf("m%02d", 1:40)
    features <- data.frame(feature_id = ids, display_name = ids,
        kegg = c("C00001", "C00001", sprintf("C%05d", 3:40)), chebi = c("15377", "CHEBI:15377", sprintf("%d", 1003:1040)),
        stringsAsFactors = FALSE)
    object <- methods::new("IntegrationViewsData", views = list(metabolomics_LC = data.frame(feature_id = character())),
        features = list(metabolomics_LC = features), design_matrix = data.frame(),
        inputs = list(metabolomics = list(omic = "metabolomics", views = "metabolomics_LC")))
    correlation <- seq(0.9, -0.9, length.out = 40)
    correlation[[2L]] <- -0.95
    ranking <- list(direction = list(rule = "largest_absolute_weight_positive", sign = 1L), counts = list(features = 40L),
        ranking = data.frame(feature_id = ids, n_samples = 20L, correlation = correlation, status = "ranked",
            stringsAsFactors = FALSE))
    compounds <- sprintf("C%05d", c(1, 3:40))
    sets <- list(`00010` = compounds[1:8], `00020` = compounds[30:39], `00030` = compounds[c(2, 12, 22, 32, 36)], `00040` = compounds[1:3])
    kegg <- data.frame(pathway = paste0("path:hsa", rep(names(sets), lengths(sets))), compound = paste0("cpd:", unlist(sets)),
        name = paste("pathway", rep(names(sets), lengths(sets))), stringsAsFactors = FALSE)
    list(object = object, ranking = ranking, kegg = kegg)
}

test_that("KIT-141: KEGG pathways: identifiers from the chosen column, collapse to the largest absolute correlation, set sizes declared", {
    skip_if_not_installed("clusterProfiler")
    fixture <- intEnrPathwayFixture()
    p <- list(factor = "Factor1", view = "metabolomics_LC", omic = "metabolomics", database = "kegg", id_type = "kegg",
        id_column = "kegg", correlation_method = "pearson", min_samples = 5L, kegg_organism = "hsa", min_set_size = 5L,
        max_set_size = 500L, seed = 20261121L)
    meta <- list(database = "KEGG", release = "KEGG Release 116.0", sha256 = strrep("a", 64L), url = "fixture",
        downloaded_at = "2026-11-21")
    value <- integrationEnrichmentKernel(fixture$object, list(p = p, ranking_value = fixture$ranking,
        mapping_table = fixture$kegg, mapping_meta = meta))
    # m01 and m02 share C00001: m02 (|-0.95|) is kept.
    mapping <- value$mapping
    expect_identical(mapping$status[1:2], c("duplicated", "mapped"))
    expect_identical(value$mapping_counts$mapped, 39L)
    expect_identical(value$mapping_counts$duplicated, 1L)
    # Pathways with 5 to 500 measured mapped compounds: 00010 (8), 00020 (10), 00030 (5); 00040 (3) is not tested.
    expect_identical(value$service$pathways_testable, 3L)
    expect_setequal(value$terms$ID, c("path:hsa00010", "path:hsa00020", "path:hsa00030"))
    expect_equal(value$terms$p.adjust, stats::p.adjust(value$terms$pvalue, "BH"))
    expect_identical(value$service$release, "KEGG Release 116.0")
    expect_identical(value, integrationEnrichmentKernel(fixture$object, list(p = p, ranking_value = fixture$ranking,
        mapping_table = fixture$kegg, mapping_meta = meta)))
    # A minimum no pathway reaches: refused in words.
    p$min_set_size <- 11L
    expect_error(integrationEnrichmentKernel(fixture$object, list(p = p, ranking_value = fixture$ranking,
        mapping_table = fixture$kegg, mapping_meta = meta)), class = "integration_enrichment_no_testable_set")
})

test_that("KIT-141: Reactome pathways from ChEBI identifiers of the chosen column", {
    skip_if_not_installed("clusterProfiler")
    fixture <- intEnrPathwayFixture()
    chebi <- c(15377, 1003:1040)
    sets <- list(`R-HSA-1` = chebi[1:8], `R-HSA-2` = chebi[30:39], `R-MMU-1` = chebi[1:10])
    table <- data.frame(chebi_id = as.character(unlist(sets)), reactome_id = rep(names(sets), lengths(sets)),
        reactome_term = rep(names(sets), lengths(sets)), organism = rep(c("Homo sapiens", "Homo sapiens", "Mus musculus"),
            lengths(sets)), stringsAsFactors = FALSE)
    p <- list(factor = "Factor1", view = "metabolomics_LC", omic = "metabolomics", database = "reactome", id_type = "chebi",
        id_column = "chebi", correlation_method = "pearson", min_samples = 5L, reactome_organism = "homo sapiens",
        min_set_size = 5L, max_set_size = 500L, seed = 1L)
    meta <- list(database = "Reactome", release = "Reactome 94", sha256 = strrep("b", 64L), url = "fixture", downloaded_at = "x")
    value <- integrationEnrichmentKernel(fixture$object, list(p = p, ranking_value = fixture$ranking, mapping_table = table,
        mapping_meta = meta))
    expect_identical(value$mapping$identifier[1:2], c("CHEBI:15377", "CHEBI:15377"))
    expect_setequal(value$terms$ID, c("R-HSA-1", "R-HSA-2"))
    expect_identical(value$service$organism, "Homo sapiens")
})

test_that("KIT-141: the pathway tables are downloaded with their release read before and after; a change in between is refused", {
    calls <- character()
    replies <- list(
        "https://reactome.org/ContentService/data/database/version" = c("94", "94"),
        "https://reactome.org/download/current/ChEBI2Reactome_All_Levels.txt" =
            "15377\tR-HSA-1\thttps://reactome.org/x\tGlycolysis\tIEA\tHomo sapiens\n17234\tR-HSA-1\thttps://reactome.org/x\tGlycolysis\tTAS\tHomo sapiens\n",
        "https://rest.kegg.jp/info/kegg" = c("kegg   Kyoto Encyclopedia\n                 Release 116.0+/11-21, Nov 25\n",
            "kegg   Kyoto Encyclopedia\n                 Release 116.0+/11-21, Nov 25\n"),
        "https://rest.kegg.jp/link/compound/pathway" = "path:map00010\tcpd:C00031\npath:map00010\tcpd:C00022\npath:map99999\tcpd:C00001\n",
        "https://rest.kegg.jp/list/pathway/hsa" = "hsa00010\tGlycolysis / Gluconeogenesis - Homo sapiens (human)\n")
    seen <- list()
    download <- function(url, timeout_seconds = 300) {
        calls <<- c(calls, url)
        n <- (seen[[url]] %||% 0L) + 1L
        seen[[url]] <<- n
        charToRaw(replies[[url]][[min(n, length(replies[[url]]))]])
    }
    reactome <- integrationDownloadReactomeMapping(download)
    expect_identical(reactome$release, "Reactome 94")
    expect_identical(calls[c(1L, 3L)], rep("https://reactome.org/ContentService/data/database/version", 2L))
    expect_identical(reactome$table$organism, rep("Homo sapiens", 2L))
    expect_identical(reactome$sha256, digest::digest(charToRaw(replies[[2L]]), algo = "sha256", serialize = FALSE))
    kegg <- integrationDownloadKeggMapping("hsa", download)
    expect_identical(kegg$release, "KEGG Release 116.0+/11-21")
    expect_identical(kegg$table$pathway, c("path:hsa00010", "path:hsa00010"))
    expect_identical(kegg$table$compound, c("cpd:C00031", "cpd:C00022"))
    expect_identical(kegg$table$name, rep("Glycolysis / Gluconeogenesis - Homo sapiens (human)", 2L))
    # A release that changes during the download is refused.
    seen <- list()
    replies[["https://reactome.org/ContentService/data/database/version"]] <- c("94", "95")
    expect_error(integrationDownloadReactomeMapping(download), class = "integration_enrichment_release_changed")
    # A failed download is refused in words.
    expect_error(integrationDownloadKeggMapping("hsa", function(url, ...) integrationEnrichmentRefuse(
        "integration_enrichment_download_failed", url)), class = "integration_enrichment_download_failed")
})

# KIT-357 I04 (owner decision D12, 2026-12-14): the analysis record keeps STRING's short columns per term, no member
# lists, and the category "Publications" as a count; the saved answer and the product keep everything. The header is
# STRING's own 14 columns (helper-integration-string.R); the member lists are its five protein* columns, filled here
# with invented identifiers of a realistic width.
intEnrWideAnswer <- function(publications = 30L, others = 3L, members = 120L) {
    n <- publications + others
    intStringAnswer(category = c(rep("Publications", publications), rep(c("KEGG", "Process", "Reactome"), length.out = others)),
        termID = c(paste0("PMID:", seq_len(publications)), paste0("TERM:", seq_len(others))),
        termDescription = paste("description of term", seq_len(n)), enrichmentScore = round(seq_len(n) / 7, 3),
        falseDiscoveryRate = round(seq_len(n) / 1000, 4), direction = rep(c("top", "bottom"), length.out = n), members = members)
}
intEnrMemberColumns <- c("proteinIDs", "proteinLabels", "proteinInputLabels", "proteinInputValues", "proteinRanks")

# Bytes per column of a table as text (UTF-8 bytes of every cell and one separator), and the size of the record's rows.
intEnrBytesPerColumn <- function(terms) vapply(terms, function(x) sum(nchar(as.character(x), type = "bytes") + 1L), numeric(1))
intEnrRowsJsonBytes <- function(rows) nchar(as.character(jsonlite::toJSON(unname(lapply(seq_len(nrow(rows)), function(i)
    as.list(rows[i, , drop = FALSE]))), auto_unbox = TRUE, digits = I(17))), type = "bytes")

test_that("KIT-357 I04: the record keeps the short columns, drops the member lists, and counts Publications; bytes per column measured", {
    answer <- intEnrWideAnswer()
    terms <- integrationStringTermsTable(answer)
    expect_identical(names(terms), INT_STRING_ANSWER_HEADER)
    kept <- integrationRecordStringTerms(terms)
    expect_identical(names(kept$rows), c("category", "termID", "termDescription", "genesMapped", "genesInSet", "enrichmentScore",
        "direction", "falseDiscoveryRate", "method"))
    expect_identical(kept$columns_dropped, intEnrMemberColumns)
    expect_identical(nrow(kept$rows), 3L)
    expect_false("Publications" %in% kept$rows$category)
    expect_identical(kept$publications_terms, 30L)
    expect_identical(kept$terms_returned, 33L)
    expect_identical(kept$terms_by_category, list(KEGG = 1L, Process = 1L, Publications = 30L, Reactome = 1L))
    # The size of the answer's table, as text: exact for this answer.
    expect_equal(kept$answer_bytes, nchar(answer, type = "bytes"))
    # The measurement behind the decision (a fixture; the real answer's figures come from the lifecycle run).
    per_column <- intEnrBytesPerColumn(terms)
    before <- intEnrRowsJsonBytes(terms)
    after <- intEnrRowsJsonBytes(kept$rows)
    message("KIT-357 I04 bytes per column (fixture, ", nrow(terms), " terms): ",
        paste(names(per_column), per_column, sep = "=", collapse = " "))
    message("KIT-357 I04 record terms JSON bytes (fixture): before=", before, " after=", after,
        " bytes_per_term_before=", round(before / nrow(terms), 1))
    expect_gt(sum(per_column[intEnrMemberColumns]), 0.8 * sum(per_column))
    expect_lt(after, 0.02 * before)
    # An answer without Publications keeps its rows; without member columns it keeps every column named by STRING.
    plain <- integrationStringTermsTable(intEnrTerms)
    same <- integrationRecordStringTerms(plain)
    expect_identical(same$rows, plain[names(same$rows)])
    expect_identical(same$publications_terms, 0L)
    expect_identical(same$columns_dropped, intEnrMemberColumns)
    # The sentence of the record (DRAFT wording): terms returned, terms per category, size.
    note <- integrationRecordStringNote(kept)
    expect_match(note, "STRING returned 33 terms (Publications: 30; KEGG: 1; Process: 1; Reactome: 1)", fixed = TRUE)
    expect_match(note, "The complete answer \\(about [0-9,]+ bytes\\)")
    expect_match(note, "publications are counted, not listed", fixed = TRUE)
})

test_that("KIT-357 I04: the stored answer and the product keep every row and column; the record is trimmed; replay is unchanged", {
    paths <- intEnrProject()
    fixture <- intEnrModel(paths, close = FALSE)
    manager <- fixture$manager
    results_tsv <- intEnrWideAnswer()
    first <- local({
        intEnrLocalString(results_tsv = results_tsv)
        runIntegrationEnrichment(manager, list(factor = "Factor1", view = "proteomics", database = "string"),
            api_key = SENTINEL_KEY, query = intEnrQuery)
    })
    # The product holds the whole answer.
    expect_identical(nrow(first$run$value$terms), 33L)
    expect_true(all(intEnrMemberColumns %in% names(first$run$value$terms)))
    # The record holds the short columns, the non-Publications rows, the counts and the sentence.
    record <- buildWorkflowAnalysisRecord(manager)
    entry <- record$analyses$integration_mofa_model$integration$enrichment[[1L]]
    expect_identical(entry$terms_in_table, 33L)
    expect_identical(entry$terms_returned, 33L)
    expect_identical(entry$publications_terms, 30L)
    expect_equal(entry$answer_bytes, nchar(results_tsv, type = "bytes"))
    expect_match(entry$terms_note, "STRING returned 33 terms", fixed = TRUE)
    expect_length(entry$terms, 3L)
    expect_false(any(intEnrMemberColumns %in% names(entry$terms[[1L]])))
    expect_identical(names(entry$terms[[1L]]), c("category", "termID", "termDescription", "genesMapped", "genesInSet",
        "enrichmentScore", "direction", "falseDiscoveryRate", "method"))
    expect_identical(entry$stored_sha256, first$entry$stored$sha256)
    # The record workbook's and the report's terms sheet read STRING's own column names (the old picks `term`,
    # `description`, `enrichment_score` and `false_discovery_rate` find nothing in a real header and give NA).
    json <- file.path(paths$base_dir, "record-i04.json")
    jsonlite::write_json(record, json, auto_unbox = TRUE, digits = I(17), null = "null", na = "null")
    texts <- integrationRecordTexts()
    tables <- integrationRecordTables(jsonlite::read_json(json, simplifyVector = FALSE))
    sheet <- tables$integration_enrichment_terms
    expect_identical(sheet[[texts[["col_enrich_term"]]]], c("TERM:1", "TERM:2", "TERM:3"))
    expect_identical(sheet[[texts[["col_enrich_description"]]]], paste("description of term", 31:33))
    expect_identical(sheet[[texts[["col_enrich_fdr"]]]], as.character(round(31:33 / 1000, 4)))
    expect_false(anyNA(sheet))
    expect_match(tables$integration_enrichment[[texts[["col_enrich_kept"]]]], "STRING returned 33 terms", fixed = TRUE)
    # Replay reads the store: the terms are identical to the recorded product's, offline.
    root <- dirname(manager$.context$store$directory)
    closeWorkflowStateOwner(manager)
    no_query <- function(...) stop("STRING was queried during an offline replay")
    localNetworkFailure()
    replay <- suppressWarnings(replayIntegrationProject(root, file.path(paths$base_dir, "replay"), trainer = intEnrTrainer(),
        enrichment_query = no_query))
    expect_true(replay$enrichment_comparison$terms_identical)
    expect_true(replay$enrichment_comparison$ranking_equal)
    expect_identical(intEnrFilesHoldingKey(c(paths$base_dir, tempdir())), character())
})
