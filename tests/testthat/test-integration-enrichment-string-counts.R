# KIT-429: STRING's name look-up counts. The identifiers sent, those STRING's name look-up has an entry for and those it
# has none for are counted before the submission, in chunks, recorded in the answer's request, with three states
# (recorded, unavailable, not recorded). The HTTP layer is httr2's mocked responses: no network and no real key (the
# key here is an invented sentinel string). The submission is the same with or without the look-up.

COUNTS_KEY <- "kit429-sentinel-not-a-real-key-Qm3x"
COUNTS_HOST <- "https://version-12-5.string-db.org"

countsRanked <- function(n = 12L) {
    data.frame(identifier = sprintf("P%05d", seq_len(n)), value = seq(2, -2, length.out = n), stringsAsFactors = FALSE)
}

countsEndpoint <- function(request) sub("[?].*$", "", sub("^.*/", "", httr2::req_get_url(request)))

countsFields <- function(request) lapply(httr2::req_get_body(request), \(value) utils::URLdecode(as.character(value)))

#' A STRING double: every endpoint answered; the name look-up knows `known` (NULL: every identifier sent), with a
#' duplicated row for each when `duplicate_rows`; `lookup` replaces its handler (a failure).
countsMock <- function(known = NULL, duplicate_rows = FALSE, lookup = NULL) {
    log <- new.env()
    log$endpoints <- character()
    log$chunks <- list()
    log$urls <- character()
    json <- function(x) httr2::response(status_code = 200L, headers = list(`Content-Type` = "application/json"),
        body = charToRaw(as.character(jsonlite::toJSON(x, auto_unbox = TRUE))))
    handler <- function(req) {
        endpoint <- countsEndpoint(req)
        log$endpoints <- c(log$endpoints, endpoint)
        log$urls <- c(log$urls, httr2::req_get_url(req))
        switch(endpoint,
            version = json(list(list(string_version = "12.5", string_stable_address = COUNTS_HOST))),
            get_string_ids = {
                ids <- strsplit(countsFields(req)$identifiers, "\r", fixed = TRUE)[[1L]]
                log$chunks[[length(log$chunks) + 1L]] <- ids
                if (is.function(lookup)) return(lookup(length(log$chunks), req))
                hit <- if (is.null(known)) ids else ids[ids %in% known]
                rows <- lapply(hit, \(id) list(queryItem = id, queryIndex = match(id, ids) - 1L, stringId = paste0("9606.", id)))
                json(if (duplicate_rows) c(rows, rows) else rows)
            },
            valuesranks_enrichment_submit = json(list(list(job_id = "job42", status = "submitted"))),
            valuesranks_enrichment_status = json(list(list(job_id = "job42", status = "success",
                download_url = paste0(COUNTS_HOST, "/api/tsv/download?networkId=abc")))),
            download = httr2::response(status_code = 200L, headers = list(`Content-Type` = "text/tab-separated-values"),
                body = charToRaw(intStringAnswer("KEGG", "hsa00010", "Glycolysis", 1.5, 0.001))),
            stop("unexpected endpoint ", endpoint))
    }
    list(handler = handler, log = log)
}

countsRun <- function(mock, ranked = countsRanked(), env = parent.frame()) {
    withr::local_envvar(c(https_proxy = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", no_proxy = "",
        NO_PROXY = ""), .local_envir = env)
    httr2::local_mocked_responses(mock$handler, env = env)
    integrationStringRankedEnrichment(ranked, COUNTS_KEY, 9606, integrationStringOptions(poll_interval_seconds = 0))
}

test_that("KIT-429 criterion 1: 12 identifiers sent, 9 known: the counts are in the request, a duplicated row counts once", {
    skip_if_not_installed("httr2")
    ranked <- countsRanked(12L)
    result <- countsRun(countsMock(known = ranked$identifier[1:9], duplicate_rows = TRUE), ranked)
    lookup <- result$request$lookup
    expect_identical(lookup$sent, 12L)
    expect_identical(lookup$recognised, 9L)
    expect_identical(lookup$unrecognised, 3L)
    expect_identical(lookup$state, "recorded")
    counts <- integrationStringLookupCounts(result$request)
    expect_identical(counts, list(sent = 12L, recognised = 9L, unrecognised = 3L, state = "recorded"))
    # The look-up goes before the submission and is one POST; the key never travels in an address.
    mock <- countsMock(known = ranked$identifier[1:9])
    countsRun(mock, ranked)
    expect_identical(mock$log$endpoints, c("version", "get_string_ids", "valuesranks_enrichment_submit",
        "valuesranks_enrichment_status", "download"))
    expect_false(any(grepl(COUNTS_KEY, mock$log$urls, fixed = TRUE)))
})

test_that("KIT-429 criterion 1: the summary states the counts and no longer says matched", {
    value <- list(database = "string", factor = "Factor1", view = "proteomics",
        service = list(version = list(string_version = "12.5"), identifiers = 12L,
            identifier_lookup = list(sent = 12L, recognised = 9L, unrecognised = 3L, state = "recorded")),
        ranking_counts = list(features = 12L, ranked = 12L, too_few_samples = 0L, no_variation = 0L, internal_standard = 0L),
        mapping_counts = list(mapped = 12L, unmapped = 0L, duplicated = 0L),
        direction = list(feature_id = "P1", view = "proteomics", sign = 1L), tests = 3L,
        terms = data.frame(category = c("KEGG", "Publications", "Publications")))
    texts <- integrationGuiTexts()
    summary <- integrationEnrichmentSummary(value, texts)
    expect_true(sprintf(texts[["enrich_string_lookup"]], 12L, 9L, 3L) %in% summary)
    expect_false(any(grepl("matched", summary, ignore.case = TRUE)))
})

test_that("KIT-429 criterion 3: a failed look-up is unavailable; the submission and the result are the same", {
    skip_if_not_installed("httr2")
    ranked <- countsRanked(12L)
    success <- countsRun(countsMock(), ranked)
    failures <- list(
        status = \(chunk, req) httr2::response(status_code = 500L, body = charToRaw("oops")),
        error = \(chunk, req) stop("timeout"))
    for (name in names(failures)) {
        mock <- countsMock(lookup = failures[[name]])
        result <- countsRun(mock, ranked)
        lookup <- result$request$lookup
        expect_identical(lookup$state, "unavailable", info = name)
        expect_identical(lookup$sent, 12L, info = name)
        expect_true(is.na(lookup$recognised) && is.na(lookup$unrecognised), info = name)
        expect_true("valuesranks_enrichment_submit" %in% mock$log$endpoints, info = name)
        expect_identical(result$terms, success$terms, info = name)
        expect_identical(result$request$identifiers_sha256, success$request$identifiers_sha256, info = name)
        expect_identical(integrationStringLookupCounts(result$request)$state, "unavailable", info = name)
    }
})

test_that("KIT-429 criterion 3: identifiers go in chunks below the limit; no chunk is sent after a failed one", {
    skip_if_not_installed("httr2")
    expect_identical(INTEGRATION_STRING_LOOKUP_CHUNK, 1000L)
    expect_identical(as.integer(ceiling(12934 / INTEGRATION_STRING_LOOKUP_CHUNK)), 13L)
    ranked <- countsRanked(2500L)
    mock <- countsMock()
    result <- countsRun(mock, ranked)
    expect_identical(lengths(mock$log$chunks), c(1000L, 1000L, 500L))
    expect_identical(unlist(mock$log$chunks), ranked$identifier)
    expect_identical(result$request$lookup$recognised, 2500L)
    # The second chunk fails: the third is never sent, and the whole call is unavailable, not a partial count.
    stop_at_two <- countsMock(lookup = \(chunk, req) if (chunk == 2L) httr2::response(status_code = 500L,
        body = charToRaw("oops")) else httr2::response(status_code = 200L, body = charToRaw("[]")))
    failed <- countsRun(stop_at_two, ranked)
    expect_identical(lengths(stop_at_two$log$chunks), c(1000L, 1000L))
    expect_identical(failed$request$lookup$state, "unavailable")
    expect_true(is.na(failed$request$lookup$recognised))
    expect_true("valuesranks_enrichment_submit" %in% stop_at_two$log$endpoints)
})

test_that("KIT-429 criterion 2: an answer saved without the look-up reads as not recorded", {
    old <- list(identifiers = 737L)
    expect_identical(integrationStringLookupCounts(old),
        list(sent = 737L, recognised = NA_integer_, unrecognised = NA_integer_, state = "not_recorded"))
    value <- list(database = "string", service = list(version = list(string_version = "12.5"), identifiers = 737L),
        mapping_counts = list(mapped = 737L))
    texts <- integrationGuiTexts()
    expect_identical(integrationEnrichmentFoundSentence(value, texts), texts[["enrich_string_lookup_not_recorded"]])
    value$service$identifier_lookup <- list(sent = 737L, recognised = NA_integer_, unrecognised = NA_integer_,
        state = "unavailable")
    expect_identical(integrationEnrichmentFoundSentence(value, texts),
        sprintf(texts[["enrich_string_lookup_unavailable"]], 737L))
})
