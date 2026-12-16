# KIT-444: the annotation query names the declared taxon with `taxonomy_id` (the taxon and its descendants), not
# `organism_id` (the entry's own taxon only). UniProt files S. cerevisiae entries under strain 559292, not species 4932.
# Mocked HTTP; no live UniProt. On the base the yeast case returns no entries (the query holds `organism_id:4932`).
library(testthat)

# One entry per accession, with the lineage UniProt would hold for it: own taxon first, then its ancestors.
kit444Entries <- list(
  P02309 = c(own = 559292L, up = 4932L),   # yeast histone H4, filed under strain S288C
  P12345 = c(own = 9606L))                 # a human entry, no strain level

kit444Double <- function(envir = parent.frame()) {
  log <- new.env(parent = emptyenv())
  log$queries <- character()
  withr::local_envvar(http_proxy = "http://127.0.0.1:9", https_proxy = "http://127.0.0.1:9",
    HTTP_PROXY = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", .local_envir = envir)
  httr2::local_mocked_responses(function(req) {
    query <- httr2::url_parse(req$url)$query$query
    log$queries <- c(log$queries, query)
    asked <- sub("accession:", "", regmatches(query, gregexpr("accession:[A-Z0-9]+", query))[[1L]])
    term <- regmatches(query, regexec("AND (organism_id|taxonomy_id):([0-9]+)", query))[[1L]]
    found <- Filter(function(acc) {
      lineage <- kit444Entries[[acc]]
      !is.null(lineage) && (length(term) == 0L ||
        if (identical(term[[2L]], "organism_id")) lineage[["own"]] == as.integer(term[[3L]])
        else as.integer(term[[3L]]) %in% lineage)
    }, asked)
    header <- paste("Entry", "Entry Name", "Protein names", "Gene Names", "Organism", "Length", "Gene Ontology IDs",
      "Reviewed", "Protein existence", "Annotation", sep = "\t")
    rows <- if (length(found)) paste(found, paste0("N_", found), paste("Protein", found), paste0("G", found),
      "Organism", "100", "GO:0005575", "reviewed", "Evidence at protein level", "5.0", sep = "\t")
    httr2::response(status_code = 200L, url = req$url, method = "GET", headers = list(`x-uniprot-release` = "2026_04"),
      body = charToRaw(paste(c(header, rows), collapse = "\n")))
  }, env = envir)
  log
}

kit444Download <- function(ids, taxon_id) {
  utils::capture.output(suppressMessages(value <- tryCatch(
    directUniprotDownload(
      input_tbl = data.frame(Protein.Ids = ids, stringsAsFactors = FALSE),
      output_path = withr::local_tempfile(fileext = ".tsv"), taxon_id = taxon_id, timeout = 60, api_delay = 0,
      batch_size = 100L),
    prot_annotation_uniprot_empty = function(cond) NULL)))
  value
}

test_that("KIT-444: a species whose UniProt entries sit under a strain taxon is annotated", {
  log <- kit444Double()
  out <- kit444Download("P02309", taxon_id = 4932L)
  expect_match(log$queries, "AND taxonomy_id:4932", fixed = TRUE)
  expect_no_match(log$queries, "organism_id", fixed = TRUE)
  expect_identical(nrow(out), 1L)
  # The strain taxon itself still finds its entry.
  kit444Double()
  expect_identical(nrow(kit444Download("P02309", taxon_id = 559292L)), 1L)
})

test_that("KIT-444: the double reproduces the defect, so the test can fail (old query string finds nothing)", {
  kit444Double()
  req <- buildUniprotSearchRequest("(accession:P02309) AND organism_id:4932", size = 100L)
  resp <- httr2::req_perform(req)
  expect_identical(nrow(utils::read.delim(text = httr2::resp_body_string(resp), quote = "")), 0L)
  req <- buildUniprotSearchRequest("(accession:P02309) AND taxonomy_id:4932", size = 100L)
  resp <- httr2::req_perform(req)
  expect_identical(nrow(utils::read.delim(text = httr2::resp_body_string(resp), quote = "")), 1L)
})

test_that("KIT-444: a species without strain entries gets the same rows, and another organism is still excluded", {
  log <- kit444Double()
  out <- kit444Download(c("P12345", "P02309"), taxon_id = 9606L)
  expect_match(log$queries, "AND taxonomy_id:9606", fixed = TRUE)
  expect_identical(out$Entry, "P12345")
})
