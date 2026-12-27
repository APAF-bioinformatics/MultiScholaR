library(testthat)
test_that("ZZN unit", {
  out <- character(); say <- function(...) out <<- c(out, paste0(...))
  words <- function(x) if (is.null(x)) "nothing said" else paste("ASK", x$ask, "| DONE", paste(x$done(NULL), collapse = " "))
  f <- withr::local_tempdir(); put <- function(...) writeLines(c(...), file.path(f, "contrast_strings.tab"))
  say("empty folder: ", if (is.null(omicsProjectComparisons(f))) "NULL" else "something"); say("no folder: ", if (is.null(omicsProjectComparisons(NULL))) "NULL" else "something")
  writeLines("Run\tgroup", file.path(f, "design_matrix.tab")); say("design without a list: ", length(omicsProjectComparisons(f)))
  try1 <- function(tag, file, held) { put(file); say(tag, ": ", words(omicsSessionComparisonsText(omicsProjectComparisons(f), held))) }
  try1("same", "groupB-groupA", "groupB-groupA"); try1("quoted", "\"groupB-groupA\"", "groupB-groupA"); try1("other order", c("groupB-groupA", "groupC-groupA"), c("groupC-groupA", "groupB-groupA"))
  try1("spaces", "groupB - groupA", "groupB-groupA"); try1("without the word group", "B-A", "groupB-groupA"); try1("twice", c("groupB-groupA", "groupB-groupA"), "groupB-groupA"); try1("reversed", "groupA-groupB", "groupB-groupA")
  try1("a group called group1", "groupgroup1-groupgroup2", "groupgroup1-groupgroup2"); try1("called group1 against 1", "groupgroup1-groupgroup2", "group1-group2"); try1("empty file", character(), NULL); try1("empty file, session with", character(), "groupB-groupA"); try1("file, session without", "groupB-groupA", NULL); try1("letter case", "groupb-groupa", "groupB-groupA"); try1("a dash in the name", "groupB-1-groupA", "groupB-1-groupA")
  # when Copy makes a session file again
  context <- new.env(); context$owned_export <- list(metadata_reference = "held", generation = "head"); manager <- structure(list(.context = context), class = "DIAStateAdapter"); made <- 0L; exported <- 0L; pending <- FALSE; native <- TRUE; state <- "current"; fails <- FALSE
  local_mocked_bindings(isDIANativeSession = function(...) native, isDIASessionOwnerPending = function(...) pending, diaNativeSessionFileState = function(...) state, resolveDIAStateValue = function(...) list(contrasts_tbl = data.frame(contrasts = "groupb-groupa")), protSummaryRefreshArchive = function(...) { made <<- made + 1L; if (fails) stop("no") })
  copy <- function(tag, contrasts = "groupa-groupb") { made <<- 0L; exported <<- 0L; protSummaryEnsureSessionFile(list(state_manager = manager, contrasts_tbl = data.frame(contrasts = contrasts), export_session_for_copy = function() exported <<- exported + 1L), f); say("Copy, ", tag, ": refreshed ", made, ", exported ", exported) }
  copy("changed"); copy("same", "groupb-groupa"); pending <- TRUE; copy("pending owner"); pending <- FALSE; native <- FALSE; copy("no owner"); native <- TRUE; context$owned_export <- NULL; copy("no export in this window"); context$owned_export <- list(metadata_reference = "held"); for (s in c("current", "older", "missing", "none", "unreadable")) { state <- s; copy(paste("file is", s)) }; state <- "current"; fails <- TRUE; copy("the refresh fails")
  # the flag
  g <- withr::local_tempdir(); writeLines("groupA-groupB", file.path(g, "contrast_strings.tab")); writeLines("Run\tgroup\nr1\tA", file.path(g, "design_matrix.tab")); win <- "groupB-groupA"; is <- function(x) if (is.null(x)) "none" else if (identical(x, diaComparisonsDigest(win))) "the window's" else if (identical(x, diaComparisonsDigest("groupA-groupB"))) "the file's" else "other"
  for (b in list(NULL, FALSE, TRUE)) { k <- new.env(); k$design_files_behind <- b; say("flag ", if (is.null(b)) "NULL" else b, ": records ", is(diaRecordedComparisons(k, win, g))) }; k <- new.env(); k$design_files_behind <- TRUE; say("flag TRUE, window without: ", is(diaRecordedComparisons(k, character(), g))); say("the Normalization export records: ", is(diaProjectInputFingerprint(g)$contrasts))
  cat(paste0("ZNU ", out), sep = "\n"); expect_true(TRUE)
})
