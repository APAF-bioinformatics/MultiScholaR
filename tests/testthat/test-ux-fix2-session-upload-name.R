library(testthat)

# 'Load Filtered Session' with the file chosen in an ordinary browser: the upload arrives under a name of Shiny's own
# ("0.tar"), so the kind of file is told by the name the user's file had. Made-up files only; the session opener is a
# stand-in that records what it was given.

.upload_name_load <- function(name, ask_first = FALSE, ext = tools::file_ext(name)) {
    root <- withr::local_tempdir()
    source_dir <- file.path(root, "source")
    dir.create(source_dir)
    member <- file.path(root, "member.bin")
    writeLines("made up", member)
    upload <- file.path(root, paste0("0.", ext))
    withr::with_dir(root, utils::tar(upload, "member.bin", tar = "internal"))
    seen <- new.env(parent = emptyenv())
    seen$archive <- seen$rds <- seen$notes <- seen$replace <- character()
    testthat::local_mocked_bindings(
        is_test_mode = function() TRUE, # the upload box, not the desktop file chooser
        sessionOriginQuestion = function(...) NULL,
        daSessionWindowHoldsWork = function(...) FALSE,
        openRefusableSessionArchive = function(archive, ...) {
            seen$archive <- c(seen$archive, basename(archive))
            list()
        },
        adoptDIANativeSession = function(imported, workflow_data, session, source_dir, paths, replace) {
            seen$replace <- c(seen$replace, as.character(replace))
            if (ask_first && !replace) rlang::abort("Files differ. Load it?", class = "prot_session_confirm")
            stop("stop after opening")
        },
        askOmicDaSessionReplace = function(session, message, load) load(),
        resolveDIAOwnedExport = function(manager, path) {
            # as the app's own: no export of this window, so another file than an `.rds` goes on to the reader
            if (!grepl("[.]rds$", path, ignore.case = TRUE)) return(NULL)
            seen$rds <- c(seen$rds, basename(path))
            stop("stop after reading the path")
        })
    testthat::local_mocked_bindings(
        showNotification = function(ui, ...) {
            seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " "))
            invisible("notification")
        }, withProgress = function(expr, ...) expr, incProgress = function(...) NULL, .package = "shiny")
    workflow <- shiny::reactiveValues(state_manager = NULL)
    da_data <- shiny::reactiveValues()
    utils::capture.output(suppressMessages(shiny::testServer(function(input, output, session) {
        da_server_load_session_handler(input, output, session, da_data, workflow, list(source_dir = source_dir))
    }, {
        session$setInputs(session_archive_standard = data.frame(name = name, datapath = upload))
        session$setInputs(load_filtered_session = 1)
    })))
    as.list(seen)
}

test_that("an uploaded session archive is opened by its own name, though the upload is called 0.tar", {
    seen <- .upload_name_load("filtered_session_20261228_101500.msdia.tar")
    expect_identical(seen$archive, "0.tar", info = paste(seen$notes, collapse = " | "))
})

test_that("the file asked about is still an archive when it is loaded after the question", {
    seen <- .upload_name_load("my session.msdia.tar", ask_first = TRUE)
    expect_identical(seen$archive, c("0.tar", "0.tar"), info = paste(seen$notes, collapse = " | "))
    expect_identical(seen$replace, c("FALSE", "TRUE"))
})

test_that("an uploaded file of another name is refused as before", {
    seen <- .upload_name_load("session.tar")
    expect_length(seen$archive, 0L)
    expect_match(seen$notes, "Choose a file whose name ends in .msdia.tar or .rds.", fixed = TRUE, all = FALSE)
})

test_that("an uploaded .rds is read as an .rds", {
    seen <- .upload_name_load("older.rds")
    expect_length(seen$archive, 0L)
    expect_identical(seen$rds, "0.rds")
})

test_that("an upload without a usable name is told by its path, as before", {
    for (name in list("", NA_character_)) {
        seen <- .upload_name_load(name, ext = "rds")
        expect_identical(seen$rds, "0.rds", info = paste(seen$notes, collapse = " | "))
        seen <- .upload_name_load(name, ext = "tar")
        expect_length(seen$archive, 0L)
        expect_match(seen$notes, "Choose a file whose name ends in .msdia.tar or .rds.", fixed = TRUE, all = FALSE)
    }
})

test_that("a second download and a name in capitals are still the user's session archive", {
    for (name in c("filtered_session_1.msdia (1).tar", "filtered_session_1.msdia(2).tar", "X.MSDIA.TAR")) {
        seen <- .upload_name_load(name)
        expect_identical(seen$archive, paste0("0.", tools::file_ext(name)), info = paste(name, seen$notes, collapse = " | "))
    }
})

test_that("a second download and a name in capitals are read as an .rds", {
    for (name in c("older (1).rds", "OLDER.RDS")) {
        seen <- .upload_name_load(name)
        expect_identical(seen$rds, paste0("0.", tools::file_ext(name)), info = paste(name, seen$notes, collapse = " | "))
        expect_length(seen$archive, 0L)
    }
})

test_that("the refusal of an unreadable file reads as a sentence", {
    seen <- .upload_name_load("session.tar")
    expect_match(seen$notes, "The saved session could not be loaded. This file is not a saved", fixed = TRUE, all = FALSE)
})

# Lipidomics, metabolomics and transcriptomics tell the kind of file by the upload's own ending, which keeps the user's
# capitals: the project a session archive records is read from "0.TAR" as from "0.tar".
test_that("an archive's project record is read whatever the case of its ending", {
    root <- withr::local_tempdir()
    writeLines('{"origin": {"project": "Made up", "saved": "2026-12-29 10:00"}}', file.path(root, "manifest.json"))
    for (file in c("0.tar", "0.TAR")) {
        withr::with_dir(root, utils::tar(file, "manifest.json", tar = "internal"))
        expect_identical(readSessionFileOrigin(file.path(root, file))$project, "Made up", info = file)
    }
})
