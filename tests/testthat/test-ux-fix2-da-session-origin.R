# Loading a session file another project wrote is asked about first, naming the project and the date.

test_that("a session file of another project, or of no recorded project outside the folder, is named and asked about", {
    root <- normalizePath(withr::local_tempdir(), winslash = "/")
    source_dir <- file.path(root, "open", "scripts", "lipidomics")
    dir.create(source_dir, recursive = TRUE)
    expect_identical(sessionProjectName(source_dir), "open")
    write <- function(path, ...) {
        saveRDS(list(export_timestamp = as.POSIXct("2026-12-20 14:05"), ...), path)
        path
    }
    other <- write(file.path(source_dir, "other.rds"), experiment_label = "trial B")
    expect_identical(sessionOriginQuestion(other, "open", source_dir), paste(
        "This saved data comes from another project, 'trial B' (saved on 2026-12-20 14:05).",
        "Loading it brings its data into the open project 'open'."))
    expect_null(sessionOriginQuestion(write(file.path(source_dir, "own.rds"), experiment_label = "open"), "open", source_dir))
    expect_null(sessionOriginQuestion(write(file.path(source_dir, "old.rds")), "open", source_dir))
    expect_match(sessionOriginQuestion(write(file.path(root, "outside.rds")), "open", source_dir),
        "does not record which project it came from", fixed = TRUE)
    expect_null(sessionOriginQuestion(file.path(root, "absent.rds"), "open", source_dir))
})

test_that("a native archive's project is read from its manifest", {
    root <- normalizePath(withr::local_tempdir(), winslash = "/")
    staged <- file.path(root, "staged")
    dir.create(staged)
    jsonlite::write_json(list(origin = list(project = "trial B", saved = "2026-12-20 14:05")),
        file.path(staged, "manifest.json"), auto_unbox = TRUE)
    archive <- file.path(root, "session.msdia.tar")
    withr::with_dir(staged, utils::tar(archive, "manifest.json", tar = "internal"))
    expect_identical(readSessionFileOrigin(archive), list(project = "trial B", saved = "2026-12-20 14:05"))
})

test_that("the replace question says that saved files stay only for the omics where loading leaves them", {
    kept <- "Loading the saved data replaces the analysis that is open. Your differential results on this page will be cleared; the files already saved in the project folder stay."
    moved <- paste("Loading the saved data replaces the analysis that is open. Your differential results on this page will be cleared.",
        "Files in the project folder that differ from the saved data are moved into a folder named replaced_by_session_load; other files stay.")
    for (omic in c("lipidomics", "metabolomics")) {
        expect_identical(daSessionReplaceText(omic, "/p/lipid_filtered_session_data_latest.rds"), kept)
        expect_identical(daSessionReplaceText(omic, "/p/session.msdia.tar"), moved)
        expect_identical(daSessionReplaceText(omic, "/p/filtered_session_latest.json"), moved)
    }
    expect_identical(daSessionReplaceText("transcriptomics"),
        "Loading the saved data replaces the analysis that is open. Your differential results on this page will be cleared.")
})
