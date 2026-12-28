# A saved session whose project cannot be read for the check is asked about, never loaded unasked; a native archive is
# unpacked by R itself, so that a folder with accents or Greek letters is read on Windows too. Made-up files only.
test_that("a session the check cannot read is asked about", {
    root <- normalizePath(withr::local_tempdir(), winslash = "/")
    source_dir <- file.path(root, "open", "scripts", "proteomics")
    dir.create(source_dir, recursive = TRUE)
    for (name in c("cut.msdia.tar", "cut.rds")) {
        path <- file.path(root, name)
        writeLines("not a session", path)
        question <- suppressWarnings(sessionOriginQuestion(path, "open", source_dir))
        expect_identical(question, paste("It could not be checked whether this saved data belongs to this project: its",
            "project record could not be read. Loading it brings its data into the open project 'open'."), info = name)
    }
    expect_null(sessionOriginQuestion(file.path(root, "absent.msdia.tar"), "open", source_dir))
})

test_that("a native archive in a folder with accents and Greek letters is read without a system tar", {
    root <- file.path(normalizePath(withr::local_tempdir(), winslash = "/"), "essai étude αβγ")
    staged <- file.path(root, "staged")
    dir.create(staged, recursive = TRUE)
    jsonlite::write_json(list(origin = list(project = "essai étude αβγ", saved = "2026-12-20 14:05")),
        file.path(staged, "manifest.json"), auto_unbox = TRUE)
    archive <- file.path(root, "session.msdia.tar")
    withr::with_dir(staged, utils::tar(archive, "manifest.json", tar = "internal"))
    withr::local_envvar(TAR = "there-is-no-such-tar")
    # Neither a system tar nor `untar`, which reads the whole archive.
    testthat::local_mocked_bindings(untar = function(...) stop("untar was called"), .package = "utils")
    expect_identical(readSessionFileOrigin(archive),
        list(project = "essai étude αβγ", saved = "2026-12-20 14:05"))
})

test_that("transcriptomics asks about another project's saved data too", {
    root <- normalizePath(withr::local_tempdir(), winslash = "/")
    source_dir <- file.path(root, "open", "scripts", "transcriptomics")
    dir.create(source_dir, recursive = TRUE)
    writeLines("not a session", file.path(root, "cut.msdia.tar"))
    asked <- NULL
    testthat::local_mocked_bindings(loadOmicDaSession = function(session, workflowData, tab, experimentPaths, da, binding,
        chosen = NULL, replace = FALSE, ask = NULL, open_project = NULL) {
        asked <<- ask
        list(status = "asked")
    })
    bus <- shiny::reactiveValues(state_manager = NULL)
    tab <- shiny::reactiveValues(da_results_list = NULL)
    server <- function(input, output, session) registerOmicDaSessionLoad(input, session, bus, tab,
        list(source_dir = source_dir), list(session_load = list(handler = function(...) NULL,
            register = function(input, session) function() list(ok = TRUE, path = file.path(root, "cut.msdia.tar")))),
        list(omic_type = "transcriptomics"), "open")
    shiny::testServer(server, {
        session$setInputs(load_filtered_session = 1)
        expect_true(is.function(asked))
    })
})

test_that("a member of 2 GiB or more is read past: its size is not lost", {
    header <- raw(512L)
    put <- function(at, value) header[at + seq_along(charToRaw(value)) - 1L] <<- charToRaw(value)
    put(1L, "big.bin")
    put(125L, "20000000000")
    put(137L, "00000000000")
    put(157L, "0")
    put(258L, "ustar")
    archive <- withr::local_tempfile(fileext = ".tar")
    writeBin(header, archive)
    expect_identical(readDIANativeTarEntriesR(archive), c(big.bin = 2147483648))
    expect_null(readDIANativeTarEntriesR(archive, member = "manifest.json"))
})
