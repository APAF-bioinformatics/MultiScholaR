library(testthat)
# Audit probe (not for merge): sessions without comparisons, by value.
for (e in parse(testthat::test_path("test-ux-fix2-session-nocontrasts.R"))) { if (is.call(e) && (identical(e[[1L]], as.name("<-")) || identical(e[[1L]], as.name("for")) && identical(e[[2L]], as.name("file")))) eval(e, environment()) }
for (e in parse(testthat::test_path("test-ux-fix2-session-prot.R"))) if (is.call(e) && identical(e[[1L]], as.name("for"))  && identical(e[[2L]], as.name("e"))) eval(e, environment())
one <- function(x) tryCatch({ x; "accepted" }, error = function(e) paste("refused:", substr(gsub("\\s+", " ", cli::ansi_strip(conditionMessage(e))), 1, 220)))
say <- function(...) cat("\nZZK ", ..., "\n", sep = "")
listing <- function(p, tag) { f <- file.path(p$source_dir, "contrast_strings.tab"); say(tag, " | list: ", if (file.exists(f)) paste(readLines(f), collapse = " / ") else "<none>", " | folder: ", paste(list.files(p$source_dir), collapse = ", ")); for (k in list.files(p$source_dir, "^earlier_design|^replaced_by", full.names = TRUE)) cat("     ", basename(k), ": ", paste(list.files(k, recursive = TRUE), collapse = ", "), "\n", sep = "") }

test_that("ZZK 1 damaged tables: now and before", {
  before <- new.env(parent = asNamespace("MultiScholaR")); eval(parse(testthat::test_path("zzk-base-validation.txt")), before)
  object <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small")); s <- list(current_s4_object = object, design_matrix = object@design_matrix, final_protein_count = 1L, final_sample_count = 1L)
  g <- paste0("group", unique(object@design_matrix$group)); ok <- paste0(g[1], "-", g[2]); say("groups of the fixture: ", paste(g, collapse = ","))
  cases <- list(absent = NULL, "no rows, no columns" = data.frame(), "no rows, contrasts column" = data.frame(contrasts = character()), "no rows, other column" = data.frame(zzz = character()), "rows but no column" = data.frame(row.names = 1:2), good = data.frame(contrasts = ok), "good, tibble" = tibble::tibble(contrasts = ok), "NA" = data.frame(contrasts = NA_character_), blank = data.frame(contrasts = "  "), "good and blank" = data.frame(contrasts = c(ok, "")), duplicate = data.frame(contrasts = c(ok, ok)), "column of another name" = data.frame(zzz = ok), "numbers" = data.frame(contrasts = 1:2), "list()" = list(), "list of text" = list(contrasts = ok), "text" = ok, "empty text" = character(), "NA alone" = NA, "FALSE" = FALSE, "matrix" = matrix(ok), "matrix without rows" = matrix(character(), 0, 1), "unknown group" = data.frame(contrasts = "groupx-groupy"), "factor" = data.frame(contrasts = factor(ok)), "0 by 0 of a damaged list column" = data.frame(contrasts = I(list())))
  for (n in names(cases)) { v <- c(s, list(contrasts_tbl = cases[[n]])); if (is.null(cases[[n]])) v <- s; say("table ", n, " | now ", one(validateProtDaFilteredSession(v)), " | before ", one(before$validateProtDaFilteredSession(v))) }
  expect_true(TRUE)
})

test_that("ZZK 2 a session without a record beside a project's list: open, close, open again, failures", {
  uxfShiny()
  make <- function(contrasts = NULL, env = parent.frame()) { testthat::local_mocked_bindings(diaProjectInputFingerprint = function(...) NULL, .package = "MultiScholaR"); uxnExported("DIA", env, contrasts) }
  fixture <- make(); design <- fixture$workflow$design_matrix; made <- uxnDa(fixture$workflow, uxnDaPaths(fixture$paths), design); archive <- uxpHeld(fixture); say("groups ", paste(unique(design$group), collapse = ","), "; compared ", paste(made$comparisons, collapse = ","))
  f <- file.path(fixture$paths$source_dir, "contrast_strings.tab"); pair <- paste(rev(paste0("group", unique(design$group))[1:2]), collapse = "-"); listing(fixture$paths, "before")
  writeLines(pair, f); tree <- uxpTree(fixture$paths)
  asked <- uxpOpen(fixture$paths, archive); say("without the answer: ", asked$status, " ", substr(asked$message %||% "", 1, 500)); say("tree unchanged by the question: ", identical(uxpTree(fixture$paths), tree))
  # failures midway
  Sys.chmod(fixture$paths$source_dir, "555"); x <- uxpOpen(fixture$paths, archive, replace = TRUE); Sys.chmod(fixture$paths$source_dir, "755"); say("read-only folder: ", x$status, " ", substr(x$message %||% "", 1, 500)); listing(fixture$paths, "after the read-only folder"); say("tree unchanged: ", identical(uxpTree(fixture$paths), tree))
  local({ testthat::local_mocked_bindings(diaNativeWriteSessionFiles = function(...) stop("the disk is full"), .package = "MultiScholaR"); x <- uxpOpen(fixture$paths, archive, replace = TRUE); say("write fails: ", x$status, " ", substr(x$message %||% "", 1, 500)); listing(fixture$paths, "after the failed write"); say("tree unchanged: ", identical(uxpTree(fixture$paths), tree)) })
  local({ testthat::local_mocked_bindings(recordProtSessionLoaded = function(...) stop("late failure"), .package = "MultiScholaR"); x <- uxpOpen(fixture$paths, archive, replace = TRUE); say("a later step fails: ", x$status, " ", substr(x$message %||% "", 1, 300)); listing(fixture$paths, "after the late failure"); now <- uxpTree(fixture$paths); say("tree unchanged: ", identical(now, tree), "; gone: ", paste(basename(setdiff(names(tree), names(now))), collapse = ","), "; new: ", paste(basename(setdiff(names(now), names(tree))), collapse = ",")) })
  if (!file.exists(f)) writeLines(pair, f)
  for (k in 1:3) { x <- uxpOpen(fixture$paths, archive, replace = TRUE); say("opened, time ", k, ": ", x$status, " ", substr(x$message %||% "", 1, 300)); listing(fixture$paths, paste("after opening, time", k)); if (!is.null(x$view)) { say("comparisons of the view: ", if (is.null(x$view$contrasts_tbl)) "none" else paste(x$view$contrasts_tbl$contrasts, collapse = ",")) } }
  # its values
  s <- new.env(parent = emptyenv()); s$userData <- new.env(parent = emptyenv()); s$onFlush <- s$onFlushed <- s$onSessionEnded <- function(...) function() invisible(NULL); w <- new.env(parent = emptyenv()); w$state_manager <- WorkflowState$new(audit_enabled = FALSE)
  view <- protNormCoreQuiet(adoptDIANativeSession(protNormCoreQuiet(openDIANativeSession(archive, fixture$paths$source_dir)), w, s, fixture$paths$source_dir, fixture$paths, replace = TRUE)); withr::defer(closeDIAStateAdapter(w$state_manager)); say("notices: ", paste(w$state_manager$.context$session_notices, collapse = " || "))
  w$contrasts_tbl <- view$contrasts_tbl; w$design_matrix <- view$design_matrix; w$config_list <- view$config_list; got <- uxnDa(w, uxnDaPaths(fixture$paths), view$design_matrix); say("same values as the exporting window: ", identical(got, made))
  # the same with comparisons in the session and another list in the project: what a late failure leaves (the way it already was)
  g2 <- make(data.frame(contrasts = paste(paste0("group", unique(design$group))[1:2], collapse = "-"))); a2 <- uxpHeld(g2); writeLines(pair, file.path(g2$paths$source_dir, "contrast_strings.tab"))
  local({ testthat::local_mocked_bindings(recordProtSessionLoaded = function(...) stop("late failure"), .package = "MultiScholaR"); x <- uxpOpen(g2$paths, a2, replace = TRUE); say("session with comparisons, a later step fails: ", x$status); listing(g2$paths, "session with comparisons, after the late failure") })
  expect_true(TRUE)
})

test_that("ZZK 3 a session with a record", {
  uxfShiny(); fixture <- uxnExported("LFQ"); archive <- uxpHeld(fixture); f <- file.path(fixture$paths$source_dir, "contrast_strings.tab"); g <- paste0("group", unique(fixture$workflow$design_matrix$group))
  for (k in list(list("no list", NULL), list("blank list", ""), list("empty file", character()), list("a list", paste0(g[2], "-", g[1])))) { unlink(f); if (!is.null(k[[2]])) writeLines(k[[2]], f); x <- uxpOpen(fixture$paths, archive, replace = TRUE); say("record, project with ", k[[1]], ": ", x$status, " ", substr(x$message %||% "", 1, 900)); listing(fixture$paths, paste("then,", k[[1]])) }
  e <- uxnEmptyProject(); writeLines(paste0(g[2], "-", g[1]), file.path(e$source_dir, "contrast_strings.tab")); x <- uxpOpen(e, archive, replace = TRUE); say("record, another project holding only a list: ", x$status, " ", substr(x$message %||% "", 1, 500)); listing(e, "then")
  expect_true(TRUE)
})

test_that("ZZK 4 an older .rds of proteomics without comparisons beside an older list", {
  uxfShiny(); value <- uxpLegacy(); say("the .rds holds comparisons: ", paste(value$contrasts_tbl$contrasts, collapse = ","))
  for (when in c("older than the save", "newer than the save")) for (none in c(TRUE, FALSE)) { v <- value; if (none) v["contrasts_tbl"] <- list(NULL); e <- uxnEmptyProject(); g <- unique(v$design_matrix$group); f <- file.path(e$source_dir, "contrast_strings.tab"); writeLines(paste0("group", g[2], "-group", g[1]), f); Sys.setFileTime(f, Sys.time() + if (when == "older than the save") -86400 else 600)
    x <- uxpIngest(v, e, replace = TRUE, own = TRUE); say(".rds ", if (none) "without" else "with", " comparisons, the project's list ", when, ": ", x$status, " ", substr(x$message %||% "", 1, 400)); listing(e, "then") }
  expect_true(TRUE)
})

test_that("ZZK 5 lipid and metabolite .rds without comparisons into a window that holds some", {
  h <- new.env(parent = environment()); for (file in c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R", "test-ux-fix2-session-h2.R", "test-ux-fix2-session-rds.R")) for (e in parse(testthat::test_path(file))) if (is.call(e) && identical(e[[1]], as.name("<-"))) eval(e, h)
  for (omic in c("lipidomics", "metabolomics")) { case <- h$omicsSessionCase(omic); root <- withr::local_tempdir(); paths <- h$h2Project(case, file.path(root, "a")); file <- h$rdsFile(case, root, edit = function(v) { v["contrasts_tbl"] <- list(NULL); v }); w <- h$omicsSessionWorkflow(case, paths$source_dir, omicsOwnerSession(), commit = FALSE); w$contrasts_tbl <- data.frame(friendly_names = "EARLIER", contrasts = "groupA-groupB")
    x <- h$h2Load(case, paths, file, workflow = w); say(omic, " .rds: ", x$result$status, "; comparisons in the window: ", paste(x$workflow$contrasts_tbl$contrasts, collapse = ",")) }
  expect_true(TRUE)
})
