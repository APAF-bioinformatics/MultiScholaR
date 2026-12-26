library(testthat)
# Audit probe (not for merge): the repair's rules by value.
for (e in parse(testthat::test_path("test-ux-fix2-session-nocontrasts.R"))) { if (is.call(e) && (identical(e[[1L]], as.name("<-")) || identical(e[[1L]], as.name("for")) && identical(e[[2L]], as.name("file")))) eval(e, environment()) }
for (file in c("test-workflow-native-session.R", "test-ux-fix2-session-prot.R")) for (e in parse(testthat::test_path(file))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
say <- function(...) cat("\nZZR ", ..., "\n", sep = "")
flat <- function(x) substr(gsub("\\s+", " ", cli::ansi_strip(paste(x %||% "", collapse = " || "))), 1, 900)
listing <- function(p, tag) { f <- file.path(p$source_dir, "contrast_strings.tab"); say(tag, " | list: ", if (file.exists(f)) paste(readLines(f), collapse = " / ") else "<none>", " | folder: ", paste(grep("native-", list.files(p$source_dir), invert = TRUE, value = TRUE), collapse = ", ")); for (k in list.files(p$source_dir, "^earlier_design|^replaced_by", full.names = TRUE)) cat("     ", basename(k), ": ", paste(list.files(k, recursive = TRUE), collapse = ", "), "\n", sep = "") }
ingest <- function(v, p, replace = TRUE, own = TRUE, envir = parent.frame()) { w <- new.env(parent = emptyenv()); w$state_manager <- WorkflowState$new(audit_enabled = FALSE); o <- list(status = "loaded"); tryCatch({ x <- protNormCoreQuiet(ingestDIANativeLegacySession(v, w, makeDIANativeFixtureSession(), p$source_dir, p, replace, own)); o$message <- attr(x, "note"); withr::defer(closeDIAStateAdapter(w$state_manager), envir = envir) }, prot_session_confirm = function(e) { o$status <<- "asked"; o$message <<- conditionMessage(e) }, error = function(e) { o$status <<- "refused"; o$message <<- conditionMessage(e) }); o }
diffs <- function(a, b) { r <- function(x) sub("^.*/scripts/", "", x); s <- intersect(names(a), names(b)); paste0("same ", identical(a, b), "; gone [", paste(r(setdiff(names(a), names(b))), collapse = ", "), "] new [", paste(r(setdiff(names(b), names(a))), collapse = ", "), "] changed [", paste(r(s[a[s] != b[s]]), collapse = ", "), "]") }

test_that("ZZR 1 an older .rds without comparisons", {
  withr::local_options(multischolar.dia_native_sessions = TRUE); uxfShiny(); value <- uxpLegacy(); g <- unique(value$design_matrix$group); pair <- paste0("group", g[2], "-group", g[1]); none <- value; none["contrasts_tbl"] <- list(NULL); empty <- value; empty$contrasts_tbl <- value$contrasts_tbl[0, , drop = FALSE]; say("groups ", paste(g, collapse = ","), "; the .rds' own comparisons ", paste(value$contrasts_tbl$contrasts, collapse = ","))
  project <- function(age = -86400, text = pair, env = parent.frame()) { e <- uxnEmptyProject(env); f <- file.path(e$source_dir, "contrast_strings.tab"); if (!is.null(text)) { writeLines(text, f); Sys.setFileTime(f, Sys.time() + age) }; e }
  for (k in list(list("older list", none, -86400), list("newer list", none, 600), list("older list, zero-row table", empty, -86400), list("older list, the .rds has comparisons", value, -86400))) { e <- project(k[[3]]); b <- uxpTree(e); x <- ingest(k[[2]], e, replace = FALSE); say(k[[1]], ", not answered: ", x$status, " | ", flat(x$message), " | ", if (x$status != "loaded") diffs(b, uxpTree(e))); if (x$status != "loaded") { x <- ingest(k[[2]], e); say(k[[1]], ", answered yes: ", x$status, " | ", flat(x$message)) }; listing(e, "then"); x <- ingest(k[[2]], e); say(k[[1]], ", loaded once more: ", x$status, " | ", flat(x$message)); listing(e, "then") }
  for (k in c("", " ")) { e <- project(text = k); x <- ingest(none, e); say("blank list: ", x$status, " | ", flat(x$message)); listing(e, "then") }
  # a project of another analysis, and one with another design
  e <- project(); d <- value$design_matrix; d$group <- rev(as.character(d$group)); utils::write.table(d, file.path(e$source_dir, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE); b <- uxpTree(e); x <- ingest(none, e); say("another design in the project: ", x$status, " | ", flat(x$message), " | ", diffs(b, uxpTree(e)))
  e <- project(); writeLines("a\tb\n1\t2", file.path(e$protein_qc_dir, "other.tsv")); b <- uxpTree(e); x <- ingest(none, e, own = FALSE); say("another analysis in the project: ", x$status, " | ", flat(x$message), " | ", diffs(b, uxpTree(e)))
  # faults
  ns <- asNamespace("MultiScholaR"); files <- get("diaNativeWriteSessionFiles", ns)
  fault <- function(tag, v, ...) { e <- project(); b <- uxpTree(e); local({ testthat::local_mocked_bindings(..., .package = "MultiScholaR"); x <- ingest(v, e); say("FAULT ", tag, ": ", x$status, " | ", flat(x$message), " | ", diffs(b, uxpTree(e))) }); Sys.chmod(e$source_dir, "755"); listing(e, "then"); x <- ingest(v, e); say("   next try: ", x$status); listing(e, "then") }
  fault("the list cannot be replaced", none, diaNativeWriteSessionFiles = function(...) stop("the disk is full"))
  fault("no space for the set's files", none, writeOmicsDesignContrastsFile = function(...) stop("No space left on device"))
  fault("recording the load fails", none, recordProtSessionLoaded = function(...) stop("late failure"))
  fault("attaching fails", none, attachDIAStateSession = function(...) stop("later failure"))
  fault("recording fails, the .rds has comparisons (as before the repair)", value, recordProtSessionLoaded = function(...) stop("late failure"))
  expect_true(TRUE)
})

test_that("ZZR 2 when a load is refused for its comparisons, in the exporting window and elsewhere", {
  d <- data.frame(Run = c("r1", "r2"), group = c("a", "b")); one <- "groupa-groupb"; two <- "groupb-groupa"
  key <- function(x) { f <- withr::local_tempdir(); if (!is.null(x)) writeLines(x, file.path(f, "contrast_strings.tab")); diaProjectInputFingerprint(f)$contrasts }
  for (s in list(none = NULL, one = one)) for (r in c("record", "no record")) for (p in list(missing = NULL, blank = "", same = one, other = two)) for (here in c(TRUE, FALSE)) { f <- withr::local_tempdir(); if (!is.null(p)) writeLines(p, file.path(f, "contrast_strings.tab")); view <- list(design_matrix = d, contrasts_tbl = if (!is.null(s)) data.frame(contrasts = s), project_inputs = if (r == "record") list(design = "x", contrasts = key(s), project = normalizePath(f, winslash = "/"))); m <- tryCatch({ assertDIASessionDesignCurrent(view, f, openHere = here); "opens" }, error = function(e) paste("REFUSED", flat(conditionMessage(e)))); say("session ", if (is.null(s)) "without" else "with", " comparisons, ", r, "; project list ", if (is.null(p)) "missing" else if (p == "") "blank" else p, "; ", if (here) "exporting window" else "another window", ": ", m) }
  expect_true(TRUE)
})

test_that("ZZR 3 which results are shown for a session without comparisons", {
  r <- function(x) list(parameters = list(formula = "~ 0 + group"), contrasts = data.frame(contrasts = x)); say2 <- function(tag, x, s, ...) say(tag, ": ", paste(tryCatch(diaSessionResultsBelong(r(x), s, "~ 0 + group", ...), error = conditionMessage), collapse = " "))
  d <- data.frame(Run = paste0("r", 1:6), group = c("a", "a", "b", "b", "pool", "pool")); say("roles of the design: ", paste(omicsDesignSampleRoles(d), collapse = ",")); say("every pair: ", paste(diaAllComparisons(d), collapse = " "))
  d2 <- d; d2$sample_role <- c(rep("sample", 4), "pooled", "pooled"); say("columns with a role: ", paste(omicsDesignSampleRoles(d2), collapse = ","), "; every pair: ", paste(diaAllComparisons(d2), collapse = " "))
  s <- list(design_matrix = d[1:4, ]); say2("the pair", "groupa-groupb", s); say2("the other direction", "groupb-groupa", s); say2("without the prefix", "a-b", s); say2("one of three", "groupa-groupb", list(design_matrix = d)); say2("a design of one group", "groupa-groupb", list(design_matrix = d[1:2, ])); say2("no design", "groupa-groupb", list()); say2("listed", "groupb-groupa", list(design_matrix = d[1:4, ], contrasts_tbl = data.frame(contrasts = "groupb-groupa"))); say2("listed, other", "groupa-groupb", list(design_matrix = d[1:4, ], contrasts_tbl = data.frame(contrasts = "groupb-groupa")))
  expect_true(TRUE)
})
