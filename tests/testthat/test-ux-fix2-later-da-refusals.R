# A2: a cut or wrong proteomics session or checkpoint file is refused as such, not blamed on the disk.

ldrFiles <- function(root) {
    text <- file.path(root, "text.msdia.tar")
    writeLines("this is a text file", text)
    member <- file.path(root, "member.bin")
    writeBin(as.raw(seq_len(200000L) %% 251L), member)
    wrong <- file.path(root, "wrong.msdia.tar")
    withr::with_dir(root, utils::tar(wrong, "member.bin", tar = "internal"))
    cut <- file.path(root, "cut.msdia.tar")
    writeBin(readBin(wrong, "raw", n = 20000L), cut)
    c(cut = cut, wrong = wrong, text = text)
}

# `answer`: whether the question about a file whose project record cannot be read is answered with 'Load it'; without
# it the user has pressed 'Cancel', which the server does not hear of.
ldrLoad <- function(file, source_dir, answer = TRUE) {
    seen <- new.env(parent = emptyenv())
    seen$notes <- seen$asked <- character()
    testthat::local_mocked_bindings(is_test_mode = function() TRUE) # the upload box, not the desktop file chooser
    testthat::local_mocked_bindings(
        showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL,
            type = c("default", "message", "warning", "error"), session = NULL) {
            seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " "))
            invisible("notification")
        }, showModal = function(ui, ...) seen$asked <- c(seen$asked, as.character(ui)),
        removeModal = function(...) invisible(NULL),
        withProgress = function(expr, ...) expr, incProgress = function(...) NULL, .package = "shiny")
    workflow <- shiny::reactiveValues(state_manager = NULL, design_matrix = NULL, contrasts_tbl = NULL)
    da_data <- shiny::reactiveValues()
    # As a browser upload: the file arrives under Shiny's own name, the user's beside it.
    upload <- file.path(withr::local_tempdir(), paste0("0.", tools::file_ext(file)))
    expect_true(file.copy(file, upload))
    utils::capture.output(suppressMessages(shiny::testServer(function(input, output, session) {
        da_server_load_session_handler(input, output, session, da_data, workflow, list(source_dir = source_dir))
    }, {
        session$setInputs(session_archive_standard = data.frame(name = basename(file), datapath = upload))
        session$setInputs(load_filtered_session = 1)
        expect_length(seen$asked, 1L)
        expect_match(seen$asked, "It could not be checked whether this saved data belongs to this project", fixed = TRUE)
        if (answer) session$setInputs(confirm_load_session = 1)
    })))
    expect_null(shiny::isolate(workflow$design_matrix))
    expect_null(shiny::isolate(workflow$contrasts_tbl))
    seen$notes
}

test_that("Load Filtered Session refuses a cut, wrong or text file as not a complete session", {
    for (kind in c("cut", "wrong", "text")) {
        root <- withr::local_tempdir()
        source_dir <- file.path(root, "source")
        dir.create(source_dir)
        notes <- ldrLoad(ldrFiles(root)[[kind]], source_dir)
        expect_identical(notes, trxSessionRefusalTexts("proteomics")$damaged, info = kind)
        expect_identical(list.files(source_dir, all.files = TRUE, no.. = TRUE), character(), info = kind)
    }
})

test_that("a file asked about and not confirmed is not read: nothing is loaded and nothing changes", {
    opened <- 0L
    testthat::local_mocked_bindings(openRefusableSessionArchive = function(...) opened <<- opened + 1L)
    root <- withr::local_tempdir()
    source_dir <- file.path(root, "source")
    dir.create(source_dir)
    expect_identical(ldrLoad(ldrFiles(root)[["wrong"]], source_dir, answer = FALSE), character())
    expect_identical(opened, 0L)
    expect_identical(list.files(source_dir, all.files = TRUE, no.. = TRUE), character())
})

test_that("a cut, wrong or text file is not opened as a peptide checkpoint, and nothing changes", {
    for (kind in c("cut", "wrong", "text")) {
        root <- withr::local_tempdir()
        source_dir <- file.path(root, "source")
        dir.create(source_dir)
        workflow <- new.env(parent = emptyenv())
        refused <- tryCatch(suppressMessages(openDIAPeptideCheckpoint(ldrFiles(root)[[kind]], workflow,
            list(userData = new.env()), list(source_dir = source_dir))), error = identity)
        expect_s3_class(refused, "trx_session_refused")
        expect_match(conditionMessage(refused), "could not be read as a complete peptide checkpoint", fixed = TRUE,
            info = kind)
        expect_identical(ls(workflow), character(), info = kind)
        expect_identical(list.files(source_dir, all.files = TRUE, no.. = TRUE), character(), info = kind)
    }
})

test_that("an archive of another omic is named as such and nothing of it stays", {
    root <- withr::local_tempdir()
    closed <- 0L
    testthat::local_mocked_bindings(
        openDIANativeSession = function(path, project_root) list(manager = list(.context = list(store = list(
            identity = list(workflow_id = "LIPIDOMICS"))))),
        closeDIAStateAdapter = function(manager) closed <<- closed + 1L)
    expect_identical(ldrLoad(ldrFiles(root)[["text"]], root),
        sprintf(trxSessionRefusalTexts("proteomics")$other, "lipidomics"))
    expect_identical(closed, 1L)
})

test_that("saving a peptide checkpoint of protein data says why nothing was saved", {
    manager <- list(workflow_type = "DIA", current_state = "protein_s4_created")
    refused <- tryCatch(saveDIAPeptideCheckpoint(list(state_manager = manager), list(userData = new.env()), list()),
        error = identity)
    expect_match(conditionMessage(refused), "No checkpoint was saved, because the data are no longer peptides",
        fixed = TRUE)
    # The button it names is the proteomics one.
    expect_match(gsub("[[:space:]]+", " ", conditionMessage(refused)),
        paste0("press '", omicGuiConfig("proteomics")$norm$panels$export$label, "'"), fixed = TRUE)
})

test_that("a good file that cannot be unpacked for lack of room is not called damaged or to be saved again", {
    for (route in c("checkpoint", "session")) {
        root <- withr::local_tempdir()
        source_dir <- file.path(root, "source")
        dir.create(source_dir)
        # The full disk: the unpacked file is short, the unpacking's report is lost, and no room is left.
        testthat::local_mocked_bindings(openDIANativeSession = function(path, project_root)
            cli::cli_abort("native session file integrity differs", class = "saved_entity_corrupt"))
        testthat::local_mocked_bindings(ps_disk_usage = function(paths = "/") data.frame(mountpoint = paths,
            total = 1e9, used = 1e9, available = 0, capacity = 1), .package = "ps")
        file <- ldrFiles(root)[["text"]]
        if (route == "checkpoint") {
            said <- tryCatch(suppressMessages(openDIAPeptideCheckpoint(file, new.env(), list(userData = new.env()),
                list(source_dir = source_dir))), error = conditionMessage)
            expect_identical(said, diaPeptideCheckpointRefusalTexts()$write)
        } else {
            expect_identical(ldrLoad(file, source_dir), trxSessionRefusalTexts("proteomics")$write)
        }
    }
})

test_that("a peptide checkpoint chosen as a saved session is named as one, in plain words", {
    testthat::local_mocked_bindings(isSavedWorkflowReference = function(value) TRUE,
        readDIAStateMetadata = function(manager, reference) list(data = list(class = "PeptideQuantitativeData")))
    said <- tryCatch(validateProtDaFilteredSession(list(current_s4_object = list())), error = conditionMessage)
    expect_match(said, "This file is a peptide checkpoint, but a saved session is expected here.", fixed = TRUE)
})
