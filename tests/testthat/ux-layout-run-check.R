# What a journey run script counts and prints: every expectation of every test. testthat's data frame marks an error only
# when it is a test's last result, so a warning raised after the error (while the test cleans up) hid it.
uxRunCounts <- function(result) {
    of <- function(kind) vapply(result, function(one) sum(vapply(one$results, inherits, logical(1),
        what = paste0("expectation_", kind))), integer(1))
    data.frame(test = vapply(result, function(one) as.character(one$test), character(1)), passed = of("success"),
        failed = of("failure"), errors = of("error"), skipped = of("skip"))
}

# Prints the counts and ends the script with status 1 on any failure or error, and when no test ran.
uxRunEnd <- function(result) {
    counts <- uxRunCounts(result)
    print(counts)
    if (!nrow(counts) || sum(counts$failed, counts$errors) > 0L) quit(status = 1L)
}
