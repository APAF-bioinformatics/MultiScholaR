# The RNA display table: nothing is removed before the new one is in the project, and Copy takes the table of the
# name the run writes, not one left by an earlier run.

put <- function(folder, name) { dir.create(folder, showWarnings = FALSE); writeLines("x", file.path(folder, name)) }

test_that("the other name's table goes only once the new table is in the project", {
    staged <- withr::local_tempfile(); project <- withr::local_tempfile()
    put(staged, "normalised_log_values.tsv")
    put(project, "ruv_normalised_log_values.tsv")
    trxRemoveOtherDisplayTable(staged, project) # the new table is not in the project yet
    expect_true(file.exists(file.path(project, "ruv_normalised_log_values.tsv")))
    put(project, "normalised_log_values.tsv")
    trxRemoveOtherDisplayTable(staged, project)
    expect_identical(list.files(project), "normalised_log_values.tsv")
})

test_that("Copy does not prefer a leftover table of the other name", {
    qc <- withr::local_tempfile()
    put(qc, "normalised_log_values.tsv"); put(qc, "ruv_normalised_log_values.tsv")
    file <- function(dir, name, dest, label) list(name = name, label = label)
    expect_identical(trxResultsDisplayTable(file, qc, FALSE)$name, "ruv_normalised_log_values.tsv")
    expect_identical(trxResultsDisplayTable(file, qc, TRUE)$name, "normalised_log_values.tsv")
})
