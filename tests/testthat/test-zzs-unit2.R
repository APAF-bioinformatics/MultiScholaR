library(testthat)
# Audit probe (not for merge): the refreshed session file by value, its failures, and the refusal over comparisons.
for (e in parse(testthat::test_path("test-kit216-prot-session-after-enrichment.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
say <- function(...) cat("\nZZS ", ..., "\n", sep = "")
flat <- function(x) substr(gsub("\\s+", " ", cli::ansi_strip(paste(x, collapse = " || "))), 1, 700)
pairs <- function(...) { x <- c(...); if (!length(x)) return(NULL); data.frame(contrasts = x, full_format = paste0(gsub("-", "_vs_", gsub("group", "", x)), "=", x), friendly_names = gsub("-", "_vs_", gsub("group", "", x)), stringsAsFactors = FALSE) }
tc <- "grouptreated-groupcontrol"; ct <- "groupcontrol-grouptreated"
meta <- function(path) { root <- tempfile("zzs-open-"); dir.create(root); x <- tryCatch(protNormCoreQuiet(openDIANativeSession(path, root)), error = function(e) e); if (inherits(x, "error")) return(x); on.exit(closeDIAStateAdapter(x$manager)); s <- x$manager$.context$snapshot; list(m = x$metadata, states = vapply(s$states, function(z) paste(z$entity_id, z$payload$sha256), ""), extra = vapply(x$extra_references, function(z) paste(z$entity_id, z$payload$sha256), ""), deps = vapply(x$dependencies, function(z) paste(z$destination, unname(tools::md5sum(z$path))), "")) }
differ <- function(a, b) { n <- union(names(a), names(b)); n[!vapply(n, function(k) identical(a[[k]], b[[k]]), NA)] }
ready <- function(mode = "skip", env = parent.frame(), record = TRUE) { f <- k216Owner(env); norm <- new.env(parent = emptyenv()); k216Click(f, norm, mode); k216Correlation(f, norm); f$workflow$design_renames <- list(renames = c(old = "new"), from_original = TRUE); f$workflow$design_matrix <- f$workflow$design_matrix %||% k216Scope(f, function() readDIAExecutionComponents(f$manager, k216Head(f), fields = "design_matrix")@design_matrix)
  sd <- f$paths$source_dir; if (record) { utils::write.table(f$workflow$design_matrix, file.path(sd, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE); writeLines("a\tb", file.path(sd, "data_cln.tab")) }; f$norm <- norm; put(f, f$workflow$contrasts_tbl); log <- k216Export(f, norm, mode); if (length(log$errors)) say("EXPORT FAILED: ", flat(conditionMessage(log$errors[[1]]))); f }
put <- function(f, x) { f$workflow$contrasts_tbl <- x; writeOmicsDesignContrastsFile(f$paths$source_dir, x) }
latest <- function(f) { x <- jsonlite::read_json(file.path(f$paths$source_dir, "filtered_session_latest.json")); file.path(f$paths$source_dir, x$archive) }
check <- function(f, m, dir = f$paths$source_dir, ...) tryCatch({ assertDIASessionDesignCurrent(m, dir, ...); "opens" }, error = function(e) paste("REFUSED:", flat(conditionMessage(e))))
row <- function(f, tag, before) { a <- latest(f); x <- meta(a); if (inherits(x, "error")) { say(tag, ": CANNOT BE OPENED: ", flat(conditionMessage(x))); return(NULL) }
  say(tag, ": files ", length(k216Archives(f$paths)), "; rewritten ", !identical(basename(a), before$name), "; list {", paste(x$m$contrasts_tbl$contrasts, collapse = ", "), "} NULL ", is.null(x$m$contrasts_tbl), "; fields differing {", paste(differ(before$m, x$m), collapse = ", "), "}; record differing {", paste(differ(before$m$project_inputs, x$m$project_inputs), collapse = ", "), "}; names of the record ", paste(names(x$m$project_inputs), collapse = ","), "; states same ", identical(before$states, x$states), "; tables same ", identical(before$extra, x$extra), "; files differing {", paste(setdiff(x$deps, before$deps), collapse = ", "), "}; project says: ", check(f, x$m)); c(x, list(name = basename(a))) }
quiet <- function(x) tryCatch(protNormCoreQuiet(x), error = function(e) paste("ERROR", class(e)[1], flat(conditionMessage(e))))
refresh <- function(f) { r <- quiet(protSummaryRefreshArchive(f$workflow, f$paths$source_dir)); if (is.character(r)) r else "done" }
ensure <- function(f) { r <- quiet(protSummaryEnsureSessionFile(f$workflow, f$paths$source_dir)); if (is.character(r)) r else "done" }

limpa <- function(env = parent.frame()) { f <- protNormW1LimpaOwner(env); norm <- new.env(parent = emptyenv()); k216PassThrough(f, norm); k216RuvCovariates(f, norm, "covariates"); k216Correlation(f, norm); f$workflow$design_renames <- list(renames = c(old = "new"), from_original = TRUE); f$workflow$design_matrix <- k216Scope(f, function() readDIAExecutionComponents(f$manager, k216Head(f), fields = "design_matrix")@design_matrix)
  sd <- f$paths$source_dir; utils::write.table(f$workflow$design_matrix, file.path(sd, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE); writeLines("a\tb", file.path(sd, "data_cln.tab")); f$norm <- norm; put(f, k216Contrasts); log <- k216Export(f, norm, "covariates", "none"); if (length(log$errors)) say("EXPORT FAILED: ", flat(conditionMessage(log$errors[[1]]))); f }
test_that("ZZS 1 what a refresh writes", {
  for (mode in c("manual", "limpa")) { f <- if (mode == "limpa") limpa() else ready(mode); a <- meta(latest(f)); if (inherits(a, "error")) { say(mode, " first file: ", flat(conditionMessage(a))); next }; a$name <- basename(latest(f)); say(mode, ": first export; ruv ", a$m$ruv_mode, "/", a$m$ruv_applied, "; record ", paste(names(a$m$project_inputs), vapply(a$m$project_inputs, function(z) if (is.null(z)) "NULL" else substr(z, 1, 8), ""), collapse = " "), "; renames ", flat(unlist(a$m$design_renames)), "; project says: ", check(f, a$m))
    say("Save: ", refresh(f)); row(f, paste(mode, "nothing changed, Save"), a); ensure(f); row(f, paste(mode, "nothing changed, Copy"), a)
    put(f, pairs(tc, ct)); say("Save: ", refresh(f)); b <- row(f, paste(mode, "one added"), a); put(f, pairs(ct, tc)); refresh(f); if (!is.null(b)) row(f, paste(mode, "only the order changed"), b)
    put(f, pairs(ct)); refresh(f); row(f, paste(mode, "another one instead"), a); put(f, NULL); refresh(f); n <- row(f, paste(mode, "all removed"), a); refresh(f); if (!is.null(n)) row(f, paste(mode, "none, Save again"), n)
    put(f, pairs(tc)); refresh(f); row(f, paste(mode, "the first list again"), a); r <- k216Reopen(latest(f)); say(mode, " opened in a new project: stage ", r$stage, " ", if (!is.null(r$error)) flat(conditionMessage(r$error)))
    k216RealDa(f); refresh(f); row(f, paste(mode, "analysis run, list as at first"), a); put(f, pairs(ct)); refresh(f); row(f, paste(mode, "analysis run before the change"), a)
    # the window's list is changed and Copy alone is pressed, without a new analysis
    before <- c(meta(latest(f)), list(name = basename(latest(f)))); put(f, pairs(tc, ct)); say("Copy alone after a change without analysis: ", ensure(f)); row(f, paste(mode, "Copy alone"), before) }
  if (FALSE) f <- ready(record = FALSE)
  expect_true(TRUE)
})

