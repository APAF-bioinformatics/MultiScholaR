# UX review 2026-12-22, design package: A6, A7, A18, A19, A20, A38.
uxDesignMatrix <- function(runs = c("WT_1", "WT_2", "KO_1", "KO_2"), group = c("WT", "WT", "KO", "KO")) {
  data.frame(Run = runs, group = group, replicates = 1L, stringsAsFactors = FALSE)
}
uxFn <- function(name) get(name, envir = asNamespace("MultiScholaR"))

test_that("A6 proteomics save refuses runs without a group, naming them", {
  out <- uxFn("buildProtDesignSaveResultsPayload")(uxDesignMatrix(group = c("WT", NA, "KO", "")),
    character(0), data.frame(), NULL, list(), "~ 0 + group")
  expect_type(out, "character")
  expect_match(out, "These samples have no group: WT_2, KO_2", fixed = TRUE)
  # a removed run without a group is allowed (not refused as unassigned)
  out2 <- uxFn("omicsDesignUnassignedRuns")(uxDesignMatrix(group = c("WT", NA, "KO", "KO")), "WT_2")
  expect_length(out2, 0L)
})

test_that("A18 clashing or empty sample names are refused", {
  refuse <- uxFn("protDesignRenameRefusal")
  dm <- uxDesignMatrix()
  expect_null(refuse(dm, c(WT_1 = "A")))
  expect_match(refuse(dm, c(WT_1 = "X", WT_2 = "X")), "same name: X", fixed = TRUE)
  expect_match(refuse(dm, c(WT_1 = "KO_1")), "same name: KO_1", fixed = TRUE)
  expect_match(refuse(dm, c(WT_1 = NA_character_)), "no name", fixed = TRUE)
  expect_match(refuse(dm, c(WT_1 = "")), "no name", fixed = TRUE)
  out <- uxFn("buildProtDesignSaveResultsPayload")(uxDesignMatrix(runs = c("A", "A", "B", "C")),
    character(0), data.frame(), NULL, list(), "~ 0 + group")
  expect_match(out, "same name: A", fixed = TRUE)
})

test_that("A20 a design saved with no comparisons says so", {
  msg <- uxFn("protDesignSaveSuccessMessage")
  expect_match(msg(data.frame()), "saved without comparisons", fixed = TRUE)
  expect_match(msg(NULL), "compare every pair of groups", fixed = TRUE)
  expect_identical(msg(data.frame(a = 1)), "Design matrix and comparisons saved successfully!")
})

test_that("A38 the reset text uses plain names and says what is reset", {
  desc <- uxFn("protDesignResetDescription")
  for (scope in c("all", "sample_names", "removed_samples", "factors", "contrasts", "formula")) {
    expect_false(grepl("sample_names|removed_samples|factors", desc(scope)), info = scope)
  }
  expect_match(desc("factors"), "every group assignment", fixed = TRUE)
  html <- as.character(uxFn("protDesignResetModal")("factors", identity)$children)
  expect_false(grepl("<strong>factors", paste(html, collapse = "")))
  expect_false(grepl("sample_names", uxFn("protDesignResetToast")("sample_names")))
})

test_that("A7 and A19 the page words match what the code does", {
  html <- as.character(htmltools::renderTags(uxFn("mod_prot_design_builder_ui")("b"))$html)
  expect_match(html, "New group label (for example KO, WT, Control):", fixed = TRUE)
  expect_false(grepl("Genotype", html, fixed = TRUE))
  expect_false(grepl("End = 1: Text after the last underscore", html, fixed = TRUE))
  expect_match(html, "first part 2 and last part 3", fixed = TRUE)
  expect_identical(unname(extract_experiment("SampleA_T1_Rep1", mode = "range", start = 2, end = 3)), "T1_Rep1")
})

test_that("B1 the reset text of each scope says what is changed, and the sample names reset keeps assignments", {
  desc <- uxFn("protDesignResetDescription")
  # Owner decision P-4: "Sample names only" resets the names alone.
  expect_match(desc("sample_names"), "Groups, replicate numbers, removed samples", fixed = TRUE)
  expect_match(desc("removed_samples"), "Everything else is kept", fixed = TRUE)
})
