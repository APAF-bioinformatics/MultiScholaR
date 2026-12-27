library(testthat)

# A lipid or metabolite `.rds` load over a project whose saved comparisons differ says so before and after, and names
# where the project's list went. Made-up data only.
local({
    for (e in parse(testthat::test_path("test-ux-fix-model.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
    }
})

.uxm_load <- function(fixture, replace) {
  suppressMessages(shiny::withReactiveDomain(omicsOwnerSession(), loadWorkflowOmicsDaSession(fixture$binding,
    fixture$bus, new.env(parent = emptyenv()), fixture$paths, fixture$session_load, replace = replace)))
}

test_that("the question and the message name other comparisons and where the earlier list went", {
  for (omic in c("lipid", "metab")) {
    fixture <- omicsDaCoreLikeFixture(omic, list(formula_string = "~ 0 + group"))
    path <- file.path(fixture$paths$source_dir, fixture$session_load$file)
    held <- readRDS(path)$contrasts_tbl$contrasts
    expect_true(length(held) > 0L, info = omic)
    file <- file.path(fixture$paths$source_dir, "contrast_strings.tab")
    writeLines("groupZ-groupA", file)
    asked <- .uxm_load(fixture, replace = FALSE)
    expect_identical(asked$status, "confirm", info = omic)
    expect_match(asked$message, "holds other comparisons than the ones saved in this project", info = omic)
    loaded <- .uxm_load(fixture, replace = TRUE)
    expect_identical(loaded$status, "success", info = omic)
    expect_match(loaded$message, "The session's comparisons are now in use.", fixed = TRUE, info = omic)
    folder <- sub(".*earlier contrast_strings.tab was moved to (.*)[.]$", "\\1", loaded$message)
    expect_identical(readLines(file.path(folder, "contrast_strings.tab")), "groupZ-groupA", info = omic)
    expect_identical(readLines(file), held, info = omic)
  }
})

test_that("nothing is said of the comparisons when they are the same, and one missing side is worded as such", {
  expect_null(omicsSessionComparisonsText(diaNativeComparisons("groupB-groupA"), "groupB-groupA"))
  expect_null(omicsSessionComparisonsText(character(), NULL))
  expect_null(omicsSessionComparisonsText(NULL, "groupB-groupA"))
  brought <- omicsSessionComparisonsText(character(), "groupB-groupA")
  expect_match(brought$ask, "No comparison is saved in this project", fixed = TRUE)
  expect_false(grepl("other comparisons", paste(c(brought$ask, brought$done(NULL)), collapse = " ")))
  none <- omicsSessionComparisonsText("B-A", NULL)
  expect_match(none$ask, "The session holds no comparisons", fixed = TRUE)
  expect_identical(none$done(NULL),
    c("The session holds no comparisons.", "The comparisons saved in this project are left as they are."))
})

test_that("a session without comparisons loaded over a window that holds some says that they stay in use", {
  for (omic in c("lipid", "metab")) {
    fixture <- omicsDaCoreLikeFixture(omic, list(formula_string = "~ 0 + group"))
    path <- file.path(fixture$paths$source_dir, fixture$session_load$file)
    value <- readRDS(path)
    value$contrasts_tbl <- NULL
    saveRDS(value, path)
    fixture$bus$contrasts_tbl <- data.frame(contrasts = "groupB-groupA")
    loaded <- .uxm_load(fixture, replace = TRUE)
    expect_identical(loaded$status, "success", info = omic)
    expect_match(loaded$message, "The comparisons on the page stay in use.", fixed = TRUE, info = omic)
    expect_identical(fixture$bus$contrasts_tbl$contrasts, "groupB-groupA", info = omic)
  }
})
