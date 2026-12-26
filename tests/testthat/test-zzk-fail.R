library(testthat)
# Audit probe (not for merge): failures while an earlier version's session without comparisons takes the project's list out of use.
for (e in parse(testthat::test_path("test-ux-fix2-session-nocontrasts.R"))) { if (is.call(e) && (identical(e[[1L]], as.name("<-")) || identical(e[[1L]], as.name("for")) && identical(e[[2L]], as.name("file")))) eval(e, environment()) }
say <- function(...) cat("\nZZF ", ..., "\n", sep = "")
listing <- function(p, tag) { f <- file.path(p$source_dir, "contrast_strings.tab"); say(tag, " | list: ", if (file.exists(f)) paste(readLines(f), collapse = " / ") else "<none>", " | folder: ", paste(grep("native-|^filtered|^study|^ruv", list.files(p$source_dir), invert = TRUE, value = TRUE), collapse = ", ")) }
test_that("ZZF", {
  uxfShiny(); ns <- asNamespace("MultiScholaR"); real <- list(rename = base::file.rename, write = get("writeOmicsDesignContrastsFile", ns), files = get("diaNativeWriteSessionFiles", ns), record = get("recordProtSessionLoaded", ns), attach = get("attachDIAStateSession", ns))
  make <- function(env = parent.frame()) { testthat::local_mocked_bindings(diaProjectInputFingerprint = function(...) NULL, .package = "MultiScholaR"); uxnExported("DIA", env, NULL) }
  fixture <- make(); archive <- uxpHeld(fixture); f <- file.path(fixture$paths$source_dir, "contrast_strings.tab"); utils::write.table(as.data.frame(fixture$workflow$design_matrix), file.path(fixture$paths$source_dir, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE); p <- fixture$paths
  try1 <- function(tag, ...) { unlink(list.files(p$source_dir, "^earlier_design", full.names = TRUE), recursive = TRUE); writeLines("grouptreated-groupcontrol", f); tree <- uxpTree(p); say("---- ", tag); local({ testthat::local_mocked_bindings(..., .package = "MultiScholaR"); x <- uxpOpen(p, archive, replace = TRUE); say(x$status, " ", substr(gsub("\\s+", " ", x$message %||% ""), 1, 700)) }); listing(p, "then"); say("project as before: ", identical(uxpTree(p), tree)); x <- uxpOpen(p, archive, replace = TRUE); say("next try without the fault: ", x$status); listing(p, "then") }
  try1("no fault", diaNativeWriteSessionFiles = real$files)
  try1("the list cannot be replaced", diaNativeWriteSessionFiles = function(...) stop("the disk is full"))
  try1("the set's new files cannot be written", writeOmicsDesignContrastsFile = function(...) stop("No space left on device"))
  try1("recording the load fails after the list was moved", recordProtSessionLoaded = function(...) stop("late failure"))
  try1("attaching the session fails after the list was moved", attachDIAStateSession = function(...) stop("later failure"))
  # the project's list cannot be deleted: its folder is read-only once the session is unpacked
  try1("the project folder becomes read-only before the list is moved", alignDIAEarlierSessionDesign = { align <- get("alignDIAEarlierSessionDesign", ns); function(view, sourceDir) { Sys.chmod(sourceDir, "555"); on.exit(Sys.chmod(sourceDir, "755")); align(view, sourceDir) } })
  try1("the folder becomes read-only after the copy was made", diaNativeWriteSessionFiles = function(view, sourceDir, ...) { Sys.chmod(sourceDir, "555"); on.exit(Sys.chmod(sourceDir, "755")); real$files(view, sourceDir, ...) })
  expect_true(TRUE)
})
