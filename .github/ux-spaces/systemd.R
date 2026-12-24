# The systemd route, launched as the installed application launches it. Usage: systemd.R <repository> <test tools library>
a <- commandArgs(TRUE)
.libPaths(c(.libPaths(), a[[2L]]))
repo <- normalizePath(a[[1L]])
failed <- FALSE
for (name in c("run-plain", "run  dir \u00e9")) {
    test_root <- tempfile("protocol-", tmpdir = "/var/tmp")
    dir.create(test_root)
    file.copy(file.path(repo, "tests"), test_root, recursive = TRUE)
    file.copy(file.path(repo, "ci", ".github", "ux-spaces", "systemd-test.R"),
        file.path(test_root, "tests", "testthat", "test-workflow-execution.R"), overwrite = TRUE)
    writeLines(repo, file.path(test_root, "repo.txt"))
    root <- file.path(tempfile("apps-", tmpdir = "/var/tmp"), name)
    dir.create(root, recursive = TRUE)
    cat("UXSPACES systemd launch in", encodeString(root), "\n")
    outcome <- tryCatch({
        config <- MultiScholaR:::launchWorkflowApplication(root, diagnostic = TRUE, mode = "protocol", test_root = test_root)
        system2("systemctl", c("--user", "stop", config$slice))
        "launched"
    }, error = function(error) conditionMessage(error))
    cat("UXSPACES systemd launch:", outcome, "\n")
    for (log in list.files(root, pattern = "[.]log$", full.names = TRUE)) {
        cat("---", basename(log), "---\n")
        writeLines(utils::tail(grep("UXSPACES|Fatal|Error|error|Fail|fail|R_TempDir|^ *[0-9]+:", readLines(log, warn = FALSE), value = TRUE), 120))
    }
    ok <- identical(outcome, "launched") && file.exists(file.path(root, "lifecycle-tests.rds")) && {
        table <- readRDS(file.path(root, "lifecycle-tests.rds"))
        sum(table$failed) == 0 && !any(table$error)
    }
    cat(sprintf("UXSPACES-RESULT systemd %s: %s\n", encodeString(name), if (ok) "passed" else "FAILED"))
    failed <- failed || !ok
}
quit(status = as.integer(failed))
