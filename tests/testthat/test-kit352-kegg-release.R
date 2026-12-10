# KIT-352: the KEGG release marker is read from KEGG's live `info/kegg` form (tab-separated database lines) as well as
# from the old `Release ...` line; a reply with neither is refused in words, never passed as a missing marker.

kit352Reply <- function(file) {
    path <- testthat::test_path("fixtures", file)
    paste(readLines(path, warn = FALSE), collapse = "\n")
}

kit352Download <- function(info) {
    replies <- list(
        "https://rest.kegg.jp/info/kegg" = info,
        "https://rest.kegg.jp/link/compound/pathway" = "path:map00010\tcpd:C00031\n",
        "https://rest.kegg.jp/list/pathway/hsa" = "hsa00010\tGlycolysis - Homo sapiens (human)\n")
    function(url, timeout_seconds = 300) {
        reply <- replies[[url]]
        charToRaw(if (is.function(reply)) reply() else reply)
    }
}

test_that("KIT-352: the live info/kegg form gives the pathway and compound marker", {
    live <- kit352Reply("kit352-kegg-info-live-20261210.txt")
    expect_false(grepl("Release", live, fixed = TRUE))
    # The defect first (KIT-347): the download of the live reply must not be refused.
    kegg <- integrationDownloadKeggMapping("hsa", kit352Download(live))
    expect_identical(kegg$release, "KEGG (pathway database: 588 entries as of 2026/12/04; compound database: 19710 entries as of 2026/12/09)")
    expect_identical(kegg$table$pathway, "path:hsa00010")
    expect_identical(integrationKeggReleaseMarker(live), "(pathway database: 588 entries as of 2026/12/04; compound database: 19710 entries as of 2026/12/09)")
})

test_that("KIT-352: the old Release line is still read first", {
    old <- "kegg   Kyoto Encyclopedia\n                 Release 116.0+/11-21, Nov 25\n"
    # Compatibility: passes on the code before KIT-352 as well (no new helper is called).
    expect_identical(integrationDownloadKeggMapping("hsa", kit352Download(old))$release, "KEGG Release 116.0+/11-21")
})

test_that("KIT-352: an unreadable reply is refused in words, and a change in the marker is still refused", {
    for (bad in c("", "<html>Service unavailable</html>", "kegg\tKEGG\npathway 588 2026/12/04\n")) {
        refused <- tryCatch(integrationDownloadKeggMapping("hsa", kit352Download(bad)), integration_enrichment_refused = identity)
        expect_s3_class(refused, "integration_enrichment_release_unreadable")
        expect_match(conditionMessage(refused), "could not be read", fixed = TRUE)
        expect_false(grepl("DRAFT", conditionMessage(refused), fixed = TRUE))
    }
    live <- kit352Reply("kit352-kegg-info-live-20261210.txt")
    n <- 0L
    changing <- function() {
        n <<- n + 1L
        if (n == 1L) live else sub("2026/12/04", "2026/12/10", live, fixed = TRUE)
    }
    expect_error(integrationDownloadKeggMapping("hsa", kit352Download(changing)), class = "integration_enrichment_release_changed")
})

test_that("KIT-352: a replay against an old marker does not fail and says the release differs", {
    old <- "KEGG Release 116.0+/11-21"
    now <- "KEGG (pathway database: 588 entries as of 2026/12/04; compound database: 19710 entries as of 2026/12/09)"
    expect_identical(integrationReplayReleaseNote(old, old), "")
    expect_identical(integrationReplayReleaseNote(NULL, now), "")
    expect_identical(integrationReplayReleaseNote(NA_character_, now), "")
    note <- integrationReplayReleaseNote(old, now)
    expect_match(note, "another release", fixed = TRUE)
    expect_match(note, old, fixed = TRUE)
    expect_match(note, now, fixed = TRUE)
})
