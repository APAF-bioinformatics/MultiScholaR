# KIT-446: the release metadata (CITATION.cff, inst/CITATION, .zenodo.json, DESCRIPTION, README) is consistent and, when
# the release gate is on, free of owner placeholders. Root files are not part of a built or installed package
# (.Rbuildignore), hence the skips, as in test-kit440-bundle-reference-blas.R. No yaml reader: the few CFF keys are read by regex.

rootFile <- function(...) testthat::test_path("..", "..", ...)

# In a source tree a missing root file is a failure; only a built or installed copy (no packaging/ directory) skips. Under the
# release gate nothing skips.
gateOn <- function() identical(Sys.getenv("MULTISCHOLAR_RELEASE_GATE"), "1")

needFile <- function(...) {
    path <- rootFile(...)
    if (!gateOn()) testthat::skip_if_not(dir.exists(rootFile("packaging")), "root files are not part of the built or installed package")
    expect_true(file.exists(path), info = paste(c(...), collapse = "/"))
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
# `POST-TAG(owner):` marks an item that is done after the tag (the DOI); the gate ignores it.
placeholderHits <- function(lines) grep("OWNER-INPUT|TODO\\(owner\\)", lines, value = TRUE)

isoDate <- "^[0-9]{4}-(0[1-9]|1[012])-(0[1-9]|[12][0-9]|3[01])$"

# What the release gate refuses in the tree under `root`: an absent file, a placeholder, a missing or malformed
# date-released, a CITATION.cff version that differs from packaging/electron/package.json.
gateIssues <- function(root) {
    issues <- character()
    for (f in c("CITATION.cff", file.path("inst", "CITATION"), ".zenodo.json", "README.md", "DESCRIPTION")) {
        path <- file.path(root, f)
        if (!file.exists(path)) {
            issues <- c(issues, paste("missing:", f))
            next
        }
        hits <- placeholderHits(readLines(path, warn = FALSE))
        if (length(hits)) issues <- c(issues, paste0("placeholder in ", f, ": ", hits))
    }
    cff_path <- file.path(root, "CITATION.cff")
    if (file.exists(cff_path)) {
        cff <- readLines(cff_path, warn = FALSE)
        date <- cffValue(cff, "date-released")
        if (!length(date) || !grepl(isoDate, date)) issues <- c(issues, "date-released is absent or not an ISO date")
        pkg <- file.path(root, "packaging", "electron", "package.json")
        if (!file.exists(pkg)) issues <- c(issues, "missing: packaging/electron/package.json")
        else if (!identical(cffValue(cff, "version"), jsonlite::read_json(pkg)$version)) issues <- c(issues, "CITATION.cff version differs from package.json")
    }
    issues
}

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

test_that("KIT-446: the placeholder scan refuses a placeholder, ignores a post-tag marker and passes once it is replaced", {
    expect_length(placeholderHits(c("name: x", "affiliation: \"TODO(owner): affiliation\"")), 1L)
    expect_length(placeholderHits("orcid: OWNER-INPUT:orcid-1"), 1L)
    expect_length(placeholderHits(c("name: x", "affiliation: \"Macquarie University\"")), 0L)
    expect_length(placeholderHits("# POST-TAG(owner): add the Zenodo DOI after the tag"), 0L)
})

test_that("KIT-446: the gate passes on a copy of the five files with the placeholders filled and refuses it before", {
    for (f in c("CITATION.cff", file.path("inst", "CITATION"), ".zenodo.json", "README.md", "DESCRIPTION", file.path("packaging", "electron", "package.json"))) {
        needFile(f)
    }
    copy <- withr::local_tempdir()
    for (f in c("CITATION.cff", file.path("inst", "CITATION"), ".zenodo.json", "README.md", "DESCRIPTION", file.path("packaging", "electron", "package.json"))) {
        dir.create(dirname(file.path(copy, f)), recursive = TRUE, showWarnings = FALSE)
        file.copy(rootFile(f), file.path(copy, f))
    }
    # before: a placeholder and no date-released are refused
    cff_path <- file.path(copy, "CITATION.cff")
    cff <- readLines(cff_path, warn = FALSE)
    writeLines(c(cff[!grepl("^date-released:", cff)], "# TODO(owner): x"), cff_path)
    issues <- gateIssues(copy)
    expect_true(any(grepl("placeholder in CITATION.cff", issues, fixed = TRUE)))
    expect_true(any(grepl("date-released", issues, fixed = TRUE)))
    # after: every placeholder filled, a date added
    for (f in c("CITATION.cff", file.path("inst", "CITATION"), ".zenodo.json", "README.md", "DESCRIPTION")) {
        path <- file.path(copy, f)
        writeLines(gsub("TODO\\(owner\\)|OWNER-INPUT", "filled", readLines(path, warn = FALSE)), path)
    }
    cff <- readLines(cff_path, warn = FALSE)
    writeLines(c(cff[!grepl("^date-released:", cff)], "date-released: 2026-12-26"), cff_path)
    expect_identical(gateIssues(copy), character())
})

test_that("KIT-446 release gate: no owner placeholder remains and the release date and versions agree", {
    testthat::skip_if_not(gateOn(), "release gate: set MULTISCHOLAR_RELEASE_GATE=1 (the release request's env) to run it")
    expect_identical(gateIssues(rootFile()), character())
})
