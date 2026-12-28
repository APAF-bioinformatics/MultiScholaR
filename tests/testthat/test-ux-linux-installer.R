# G6-05: the Linux installer (packaging/linux/install.sh, uninstall.sh) on a full disk, with a copy already open, with
# two versions and with a missing library. Each refusal is one clear message and nothing is left half-installed. The
# application here is a small system program, which is all the scripts need.

installerFolder <- testthat::test_path("..", "..", "packaging", "linux")

skipWithoutInstaller <- function() {
    skip_if_not(identical(Sys.info()[["sysname"]], "Linux"), "Linux only")
    skip_if_not(file.exists(file.path(installerFolder, "install.sh")), "the packaging folder is not part of the installed package")
    skip_if(identical(system2("id", "-u", stdout = TRUE), "0"), "the installer refuses to run as root")
    skip_if_not(file.exists("/usr/bin/which"), "the installer needs /usr/bin/which")
}

# An unpacked archive of one version.
makeArchive <- function(version, envir = parent.frame()) {
    folder <- withr::local_tempdir(.local_envir = envir)
    file.copy(file.path(installerFolder, c("install.sh", "uninstall.sh", "multischolar.desktop")), folder, copy.mode = TRUE)
    Sys.chmod(file.path(folder, c("install.sh", "uninstall.sh")), "755")
    writeLines(sprintf("{\n  \"release\": \"%s\"\n}", version), file.path(folder, "VERSION.json"))
    writeLines("notices", file.path(folder, "THIRD-PARTY-NOTICES.txt"))
    writeLines("icon", file.path(folder, "multischolar.png"))
    dir.create(file.path(folder, "app"))
    file.copy("/usr/bin/sleep", file.path(folder, "app", "multischolar"), copy.mode = TRUE)
    writeLines("resource", file.path(folder, "app", "resource.txt"))
    folder
}

runScript <- function(script, data, env = character()) {
    output <- suppressWarnings(system2("sh", shQuote(script), stdout = TRUE, stderr = TRUE,
        env = c(paste0("XDG_DATA_HOME=", shQuote(data)), env)))
    list(status = attr(output, "status") %||% 0L, output = as.character(output))
}

installedFiles <- function(data) sort(list.files(data, recursive = TRUE, all.files = TRUE))

menuEntry <- function(data) readLines(file.path(data, "applications", "multischolar.desktop"))

# The installer says one thing: its own sentences, not a line per file from the programs it calls.
expectOneMessage <- function(run, pattern) {
    expect_false(run$status == 0L)
    said <- run$output[!startsWith(run$output, "Installing MultiScholaR ")]
    expect_match(said[[1L]], "^install.sh: ")
    expect_match(paste(said, collapse = "\n"), pattern)
    expect_lte(length(said), 4L)
}

# Runs the installer with the data folder on a small file system of its own (no administrator rights: a user namespace).
# `options` are tmpfs mount options. The files are listed before the file system goes away.
onSmallDisk <- function(archive, options, envir = parent.frame()) {
    data <- withr::local_tempdir(.local_envir = envir)
    script <- withr::local_tempfile(.local_envir = envir)
    writeLines(c(sprintf("mount -t tmpfs -o %s none %s || exit 99", options, shQuote(data)),
        sprintf("XDG_DATA_HOME=%s sh %s", shQuote(data), shQuote(file.path(archive, "install.sh"))),
        "echo \"status $?\"", "echo files", sprintf("cd %s && find . -type f -o -name '*.partial'", shQuote(data))), script)
    output <- suppressWarnings(system2("unshare", c("--map-current-user", "--keep-caps", "--mount", "sh", shQuote(script)),
        stdout = TRUE, stderr = TRUE))
    if (!any(startsWith(output, "status "))) return(NULL)
    at <- which(startsWith(output, "status "))
    list(status = as.integer(sub("status ", "", output[[at]])), output = output[seq_len(at - 1L)],
        files = output[-seq_len(at + 1L)])
}

test_that("a disk without enough free space is refused before anything is written", {
    skipWithoutInstaller()
    archive <- makeArchive("1.0.0")
    data <- withr::local_tempdir()
    tools <- withr::local_tempdir()
    writeLines(c("#!/bin/sh", "echo 'Filesystem 1024-blocks Used Available Capacity Mounted'", "echo 'disk 1000 900 100 90% /'"),
        file.path(tools, "df"))
    Sys.chmod(file.path(tools, "df"), "755")
    run <- runScript(file.path(archive, "install.sh"), data, paste0("PATH=", shQuote(paste(tools, Sys.getenv("PATH"), sep = ":"))))
    expectOneMessage(run, "needs [0-9.]+ GB of free space in .*; there is [0-9.]+ GB")
    expect_identical(installedFiles(data), character())
})

test_that("a disk that fills up at any point of the installation leaves nothing of it behind", {
    skipWithoutInstaller()
    skip_if(!nzchar(Sys.which("unshare")), "unshare is not installed")
    archive <- makeArchive("1.0.0")
    skip_if(is.null(onSmallDisk(archive, "size=300m")), "this host does not allow a user namespace with its own disk")
    refused <- 0L
    complete <- NULL
    # Free space is there, but the number of files the disk can hold runs out one step later each time.
    for (files in 2:40) {
        run <- onSmallDisk(archive, sprintf("size=300m,nr_inodes=%d", files))
        if (run$status == 0L) {
            complete <- run
            break
        }
        refused <- refused + 1L
        expectOneMessage(run, "was not installed.*Check that the disk is not full")
        expect_identical(run$files, character(), info = paste("disk for", files, "files"))
    }
    expect_gt(refused, 5L)
    expect_true("./applications/multischolar.desktop" %in% complete$files)
})

test_that("a failed installation over the same version leaves that version as it was", {
    skipWithoutInstaller()
    archive <- makeArchive("1.0.0")
    data <- withr::local_tempdir()
    expect_identical(runScript(file.path(archive, "install.sh"), data)$status, 0L)
    before <- installedFiles(data)
    entry <- menuEntry(data)
    tools <- withr::local_tempdir()
    writeLines(c("#!/bin/sh", "echo 'sed: write error: No space left on device' >&2", "exit 4"), file.path(tools, "sed"))
    Sys.chmod(file.path(tools, "sed"), "755")
    # the version is read with sed too: the first call passes
    writeLines(c("#!/bin/sh", "case \"$*\" in *@EXEC@*) echo 'sed: write error: No space left on device' >&2; exit 4;; esac",
        "exec /usr/bin/sed \"$@\""), file.path(tools, "sed"))
    run <- runScript(file.path(archive, "install.sh"), data, paste0("PATH=", shQuote(paste(tools, Sys.getenv("PATH"), sep = ":"))))
    expectOneMessage(run, "was not installed.*No space left on device")
    expect_identical(installedFiles(data), before)
    expect_identical(menuEntry(data), entry)
})

test_that("an open copy stops both the installation and the removal", {
    skipWithoutInstaller()
    archive <- makeArchive("1.0.0")
    data <- withr::local_tempdir()
    expect_identical(runScript(file.path(archive, "install.sh"), data)$status, 0L)
    open <- processx::process$new(file.path(data, "multischolar", "1.0.0", "app", "multischolar"), "60")
    withr::defer(open$kill())
    Sys.sleep(0.5)
    before <- installedFiles(data)

    newer <- makeArchive("2.0.0")
    expectOneMessage(runScript(file.path(newer, "install.sh"), data), "MultiScholaR is open. Close it, then run install.sh again")
    removal <- runScript(file.path(data, "multischolar", "1.0.0", "uninstall.sh"), data)
    expect_false(removal$status == 0L)
    expect_match(removal$output, "MultiScholaR is open. Close it, then run uninstall.sh again", all = FALSE)
    expect_identical(installedFiles(data), before)
})

test_that("with two versions the menu starts the newest one left, and the last removal takes the entry away", {
    skipWithoutInstaller()
    data <- withr::local_tempdir()
    expect_identical(runScript(file.path(makeArchive("1.0.0"), "install.sh"), data)$status, 0L)
    second <- runScript(file.path(makeArchive("2.0.0"), "install.sh"), data)
    expect_identical(second$status, 0L)
    expect_match(second$output, "Another version is still installed: 1.0.0 .*uninstall.sh", all = FALSE)
    expect_match(menuEntry(data), "multischolar/2.0.0/multischolar", all = FALSE)

    removal <- runScript(file.path(data, "multischolar", "2.0.0", "uninstall.sh"), data)
    expect_identical(removal$status, 0L)
    expect_match(removal$output, "The applications menu now starts MultiScholaR 1.0.0", all = FALSE)
    expect_match(menuEntry(data), "multischolar/1.0.0/multischolar", all = FALSE)
    expect_identical(runScript(file.path(data, "multischolar", "1.0.0", "uninstall.sh"), data)$status, 0L)
    # the desktop database's own cache files may stay, where the host has that program
    expect_identical(grep("multischolar", installedFiles(data), value = TRUE), character())
})

test_that("a missing system library is named and nothing is installed", {
    skipWithoutInstaller()
    skip_if(!nzchar(Sys.which("gcc")), "no C compiler to make a program with a missing library")
    archive <- makeArchive("1.0.0")
    build <- withr::local_tempdir()
    writeLines("int msr_missing(void) { return 0; }", file.path(build, "lib.c"))
    writeLines("int msr_missing(void); int main(void) { return msr_missing(); }", file.path(build, "main.c"))
    withr::with_dir(build, {
        system2("gcc", c("-shared", "-fPIC", "-o", "libmsrmissing.so", "lib.c"))
        system2("gcc", c("-o", shQuote(file.path(archive, "app", "multischolar")), "main.c", "-L.", "-lmsrmissing"))
    })
    data <- withr::local_tempdir()
    expectOneMessage(runScript(file.path(archive, "install.sh"), data), "missing libraries.*\n +libmsrmissing.so")
    expect_identical(installedFiles(data), character())
})
