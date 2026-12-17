# KIT-446: the release metadata (CITATION.cff, inst/CITATION, .zenodo.json, DESCRIPTION, README) is consistent and, when
# the release gate is on, free of owner placeholders. Root files are not part of a built or installed package
# (.Rbuildignore), hence the skips, as in test-kit440-bundle-reference-blas.R. No yaml reader: the few CFF keys are read by regex.

rootFile <- function(...) testthat::test_path("..", "..", ...)

needFile <- function(...) {
    path <- rootFile(...)
    testthat::skip_if_not(file.exists(path), "root files are not part of the built or installed package")
    path
}

descriptionOf <- function() {
    path <- needFile("DESCRIPTION")
    as.list(read.dcf(path)[1L, ])
}

# The value of a top-level `key: value` line of the CFF, quotes removed; character(0) when absent.
cffValue <- function(lines, key) {
    hit <- grep(paste0("^", key, ":"), lines, value = TRUE)
    if (!length(hit)) return(character())
    gsub('^"|"$', "", trimws(sub(paste0("^", key, ":"), "", hit[[1L]])))
}

bareOrcid <- function(x) sub("^https://orcid\\.org/", "", x)

# The (family, given, ORCID) of the people of Authors@R with the role aut or cre.
descriptionPeople <- function(desc) {
    people <- eval(parse(text = desc[["Authors@R"]]))
    people <- people[vapply(unclass(people), function(p) any(c("aut", "cre") %in% p$role), logical(1))]
    sort(vapply(unclass(people), function(p) paste(p$family, p$given[[1L]], p$comment[["ORCID"]], sep = "|"), character(1)))
}

# The placeholder scan of the release gate: the lines holding an owner placeholder.
placeholderHits <- function(lines) grep("OWNER-INPUT|TODO\\(owner\\)", lines, value = TRUE)

test_that("KIT-446: CITATION.cff has the required CFF keys and agrees with DESCRIPTION and the licence", {
    cff <- readLines(needFile("CITATION.cff"), warn = FALSE)
    desc <- descriptionOf()
    for (key in c("cff-version", "message", "title", "type", "version", "license", "repository-code")) {
        expect_length(cffValue(cff, key), 1L)
    }
    expect_true(any(grepl("^authors:", cff)))
    expect_identical(cffValue(cff, "cff-version"), "1.2.0")
    expect_identical(cffValue(cff, "version"), desc[["Version"]])
    expect_identical(cffValue(cff, "license"), "LGPL-3.0-or-later")
    expect_match(desc[["License"]], "^LGPL \\(>= 3\\)")
    # a CFF date, when present, is an ISO date (an absent date is the committed state until the release commit)
    date <- cffValue(cff, "date-released")
    if (length(date)) expect_match(date, "^[0-9]{4}-(0[1-9]|1[012])-(0[1-9]|[12][0-9]|3[01])$")
    # every ORCID in the file has the URL form and a valid ISO 7064 check character
    orcids <- regmatches(cff, regexpr("https://orcid\\.org/[0-9]{4}-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9X]", cff))
    expect_gte(length(orcids), 1L)
    for (id in bareOrcid(orcids)) {
        digits <- strsplit(gsub("-", "", id), "")[[1L]]
        total <- 0
        for (d in digits[-16L]) total <- (total + as.integer(d)) * 2
        check <- (12 - total %% 11) %% 11
        expect_identical(digits[[16L]], if (check == 10) "X" else as.character(check), info = id)
    }
})

test_that("KIT-446: .Rbuildignore lists the two root metadata files and LICENSE states LGPL 3.0 or later", {
    ignore <- readLines(needFile(".Rbuildignore"), warn = FALSE)
    expect_true("^CITATION\\.cff$" %in% ignore)
    expect_true("^\\.zenodo\\.json$" %in% ignore)
    license_head <- paste(readLines(needFile("LICENSE"), n = 3L, warn = FALSE), collapse = " ")
    expect_match(license_head, "any later version", fixed = TRUE)
    path <- rootFile("packaging", "electron", "package.json")
    if (file.exists(path)) expect_identical(jsonlite::read_json(path)$license, "LGPL-3.0-or-later")
})

test_that("KIT-446: the same people (names and ORCIDs) are in Authors@R, CITATION.cff, .zenodo.json and inst/CITATION", {
    desc <- descriptionOf()
    expected <- descriptionPeople(desc)
    expect_gte(length(expected), 1L)

    cff <- readLines(needFile("CITATION.cff"), warn = FALSE)
    fam <- sub('^ *- family-names: *"?([^"]*)"?$', "\\1", grep("^ *- family-names:", cff, value = TRUE))
    giv <- sub('^ *given-names: *"?([^"]*)"?$', "\\1", grep("^ *given-names:", cff, value = TRUE))
    orc <- bareOrcid(sub('^ *orcid: *"?([^"]*)"?$', "\\1", grep("^ *orcid:", cff, value = TRUE)))
    expect_true(all(expected %in% paste(fam, giv, orc, sep = "|")))

    zenodo <- jsonlite::read_json(needFile(".zenodo.json"))
    z_people <- vapply(zenodo$creators, function(p) {
        parts <- strsplit(p$name, ", ", fixed = TRUE)[[1L]]
        paste(parts[[1L]], parts[[2L]], bareOrcid(p$orcid), sep = "|")
    }, character(1))
    expect_true(all(expected %in% z_people))
    expect_identical(zenodo$version, desc[["Version"]])
    expect_identical(zenodo$license, "lgpl-3.0-or-later")

    cit_path <- rootFile("inst", "CITATION")
    if (!file.exists(cit_path)) cit_path <- system.file("CITATION", package = "MultiScholaR")
    testthat::skip_if_not(nzchar(cit_path) && file.exists(cit_path), "no CITATION file to read")
    entry <- utils::readCitationFile(cit_path, meta = as.list(desc))
    expect_s3_class(entry, "bibentry")
    c_people <- vapply(unclass(entry$author), function(p) paste(p$family, p$given[[1L]], p$comment[["ORCID"]], sep = "|"), character(1))
    expect_true(all(expected %in% c_people))
    expect_match(format(entry, style = "text"), desc[["Version"]], fixed = TRUE)
})

test_that("KIT-446: DESCRIPTION states the minimum R, the URLs and no workbook wording", {
    desc <- descriptionOf()
    expect_identical(unname(gsub("\\s+", " ", desc[["Depends"]])), "R (>= 4.6.0)")
    expect_identical(desc[["URL"]], "https://github.com/APAF-bioinformatics/MultiScholaR")
    expect_identical(desc[["BugReports"]], "https://github.com/APAF-bioinformatics/MultiScholaR/issues")
    expect_false(grepl("R Markdown", desc[["Description"]], fixed = TRUE))
    expect_match(desc[["Description"]], "transcriptomics", fixed = TRUE)
    expect_false(grepl("\\bBest\\b", desc[["Title"]]))
})

test_that("KIT-446: the README states the released version and no stale claims", {
    readme <- readLines(needFile("README.md"), warn = FALSE)
    desc <- descriptionOf()
    expect_true(any(grepl(paste0("Version-", desc[["Version"]], "-"), readme, fixed = TRUE)))
    expect_false(any(grepl("0\\.5\\.0", readme)))
    expect_false(any(grepl("r markdown workflow", readme, ignore.case = TRUE)))
    expect_false(any(grepl("best-in-class|production-grade|publication-ready", readme, ignore.case = TRUE)))
    # macOS is named only to say that no build exists
    mac <- grep("\\bmac(os)?\\b", readme, ignore.case = TRUE, value = TRUE)
    expect_true(all(grepl("no build|none|\\bno\\b", mac, ignore.case = TRUE)))
    # metabolomics and lipidomics have no enrichment step (VAL-831)
    expect_false(any(grepl("MetEnrich|LipEnrich", readme)))
    expect_true(any(grepl("Transcriptomics", readme, fixed = TRUE)))
})

test_that("KIT-446: the placeholder scan refuses a placeholder and passes once it is replaced", {
    expect_length(placeholderHits(c("name: x", "affiliation: \"TODO(owner): affiliation\"")), 1L)
    expect_length(placeholderHits("orcid: OWNER-INPUT:orcid-1"), 1L)
    expect_length(placeholderHits(c("name: x", "affiliation: \"Macquarie University\"")), 0L)
})

test_that("KIT-446 release gate: no owner placeholder remains and the release date and versions agree", {
    testthat::skip_if_not(identical(Sys.getenv("MULTISCHOLAR_RELEASE_GATE"), "1"),
        "release gate: set MULTISCHOLAR_RELEASE_GATE=1 (the release request's env) to run it")
    files <- c("CITATION.cff", file.path("inst", "CITATION"), ".zenodo.json", "README.md", "DESCRIPTION")
    for (f in files) expect_identical(placeholderHits(readLines(needFile(f), warn = FALSE)), character(), info = f)
    cff <- readLines(needFile("CITATION.cff"), warn = FALSE)
    expect_match(cffValue(cff, "date-released"), "^[0-9]{4}-(0[1-9]|1[012])-(0[1-9]|[12][0-9]|3[01])$")
    path <- needFile("packaging", "electron", "package.json")
    expect_identical(cffValue(cff, "version"), jsonlite::read_json(path)$version)
})
