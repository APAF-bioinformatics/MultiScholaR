library(testthat)

# The push to GitHub sends no set-aside copy and no data table at any depth; everything else is sent as before. No row
# reaches GitHub or runs a real push: `gh::gh`, `gh::gh_token()` and `system()` are stood in.

uxPushBinding <- function(name, value, env = parent.frame()) {
  testthat::local_mocked_bindings(!!name := value, .package = "gh", .env = env)
}

# The files the push commits for a project whose script folder holds `files`.
uxPushSent <- function(files, before = function(scripts) NULL) {
  root <- withr::local_tempdir()
  scripts <- file.path(root, "scripts", "proteomics")
  dir.create(scripts, recursive = TRUE)
  for (name in c("report.rmd", files)) {
    dir.create(dirname(file.path(scripts, name)), recursive = TRUE, showWarnings = FALSE)
    writeLines(name, file.path(scripts, name))
  }
  before(scripts)
  withr::defer(Sys.chmod(list.dirs(root), "0700", use_umask = FALSE))
  id <- "uxpush"
  writeLines("Version: 1.0", file.path(root, paste0(id, ".Rproj")))
  withr::defer(unlink(file.path(tempdir(), id), recursive = TRUE, force = TRUE))
  uxPushBinding("gh", function(...) list())
  uxPushBinding("gh_token", function(...) "uxpush-not-a-token")
  sent <- NULL
  push <- pushProjectToGithub
  environment(push) <- list2env(list(Sys.which = function(...) c(git = "/usr/bin/git"),
    system = function(command, ...) {
      sent <<- base::system2("git", c("-C", shQuote(file.path(tempdir(), id)), "ls-files"), stdout = TRUE)
      character()
    }), parent = environment(pushProjectToGithub))
  utils::capture.output(suppressMessages(push(base_dir = root, source_dir = scripts, project_id = id,
    github_org = "uxpush-org", github_user_email = "uxpush@example.invalid", github_user_name = "uxpush")))
  sort(sub("^scripts/proteomics/", "", grep("^scripts/proteomics/", sent, value = TRUE)))
}

test_that("set-aside folders and data tables at any depth are not sent; every other file is", {
  testthat::skip_if_not_installed("git2r")
  testthat::skip_on_os("windows")
  kept <- c("design_matrix.tab", "data_cln_lipid_a.tab", "import_sources/input.tsv", "peptide-checkpoints/a/step.RDS",
    "reference_mapping/inputs/ref.tsv", "earlier_design_note.txt", "design-kept-note.txt")
  left <- c("data_cln.tab", "peptide-checkpoints/a/data_cln.tab", "design-kept-1a2b/data_cln.tab",
    "design-kept-1a2b/design_matrix.tab", "design-write-9f/before/data_cln.tab", "design-write-9f/new/design_matrix.tab",
    "earlier_design_20261226-101010/data_cln.tab", "earlier_design_20261226-101010/design_matrix.tab",
    "replaced_by_session_load_20261226_101010/results/table.tsv", "replaced_by_session_load_20261226_101010_2/x.txt",
    "import_sources/replaced_by_session_load/y.txt", "set_aside_before_copy_20261227_101010/da/table.xlsx")
  # report.rmd is the workflow file, sent under the project's name
  expect_identical(uxPushSent(c(kept, left)), sort(c(kept, "uxpush.Rmd")))
})

test_that("the import writes a new data table, never into the file a hard link holds", {
  testthat::skip_on_os("windows")
  dir <- withr::local_tempdir()
  path <- file.path(dir, "data_cln_a.tab")
  writeLines("earlier data", path)
  held <- file.path(dir, "held.tab")
  expect_true(file.link(path, held))
  writeOmicsImportArtifacts(list(a = data.frame(id = "x", s1 = 1)), list(), list(source_dir = dir), list(), "import_summary.tab")
  expect_identical(readLines(held), "earlier data")
  expect_identical(readLines(path), c("id\ts1", "x\t1"))
})

test_that("a set-aside folder that is read-only is left out as well", {
  testthat::skip_if_not_installed("git2r")
  testthat::skip_on_os("windows")
  sent <- uxPushSent(c("design_matrix.tab", "design-kept-1/data_cln_lipid_a.tab"),
    before = function(scripts) Sys.chmod(file.path(scripts, "design-kept-1"), "0500", use_umask = FALSE))
  expect_identical(sent, c("design_matrix.tab", "uxpush.Rmd"))
})

test_that("a set-aside folder that cannot be removed from the copy stops the push and is named", {
  testthat::skip_on_os("windows")
  staged <- withr::local_tempdir()
  holder <- file.path(staged, "import_sources")
  dir.create(file.path(holder, "design-kept-1"), recursive = TRUE)
  writeLines("x", file.path(holder, "design-kept-1", "data_cln_a.tab"))
  Sys.chmod(holder, "0500", use_umask = FALSE)
  withr::defer(Sys.chmod(holder, "0700", use_umask = FALSE))
  testthat::skip_if(file.access(holder, 2L) == 0L, "this user may write into a read-only folder")
  refusal <- tryCatch(unlinkStagedSetAside(staged, "/project/scripts/proteomics"), error = identity)
  expect_s3_class(refusal, "multischolar_github_set_aside_left")
  expect_match(conditionMessage(refusal), "import_sources/design-kept-1", fixed = TRUE)
  expect_match(conditionMessage(refusal), "nothing was created on GitHub", fixed = TRUE)
})

test_that("an assay named with a wildcard does not take the other assays' tables with it", {
  testthat::skip_on_os("windows")
  assays <- list(pos = data.frame(id = "pos", s1 = 1), neg = data.frame(id = "neg", s1 = 2),
    `*` = data.frame(id = "star", s1 = 3))
  expected <- list(pos = c("id\ts1", "pos\t1"), neg = c("id\ts1", "neg\t2"), `*` = c("id\ts1", "star\t3"))
  written <- function(dir) lapply(stats::setNames(nm = names(assays)), function(name) {
    path <- file.path(dir, paste0("data_cln_", name, ".tab"))
    if (file.exists(path)) readLines(path) else "no file"
  })
  imported <- withr::local_tempdir()
  writeOmicsImportArtifacts(assays, list(), list(source_dir = imported), list(), "import_summary.tab")
  expect_identical(written(imported), expected)
  saved <- withr::local_tempdir()
  writeOmicsDesignArtifacts(saved, list(design_matrix = data.frame(Run = "s1", group = "a"), data_cln = assays,
    contrasts_tbl = NULL), NULL, NULL)
  expect_identical(written(saved), expected)
})
