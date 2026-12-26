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

test_that("ZZS 1 what a refresh writes", {
  for (mode in c("skip", "automatic")) { f <- ready(mode); a <- meta(latest(f)); if (inherits(a, "error")) { say(mode, " first file: ", flat(conditionMessage(a))); next }; a$name <- basename(latest(f)); say(mode, ": first export; ruv ", a$m$ruv_mode, "/", a$m$ruv_applied, "; record ", paste(names(a$m$project_inputs), vapply(a$m$project_inputs, function(z) if (is.null(z)) "NULL" else substr(z, 1, 8), ""), collapse = " "), "; renames ", flat(unlist(a$m$design_renames)), "; project says: ", check(f, a$m))
    say("Save: ", refresh(f)); row(f, paste(mode, "nothing changed, Save"), a); ensure(f); row(f, paste(mode, "nothing changed, Copy"), a)
    put(f, pairs(tc, ct)); say("Save: ", refresh(f)); b <- row(f, paste(mode, "one added"), a); put(f, pairs(ct, tc)); refresh(f); if (!is.null(b)) row(f, paste(mode, "only the order changed"), b)
    put(f, pairs(ct)); refresh(f); row(f, paste(mode, "another one instead"), a); put(f, NULL); refresh(f); n <- row(f, paste(mode, "all removed"), a); refresh(f); if (!is.null(n)) row(f, paste(mode, "none, Save again"), n)
    put(f, pairs(tc)); refresh(f); row(f, paste(mode, "the first list again"), a); r <- k216Reopen(latest(f)); say(mode, " opened in a new project: stage ", r$stage, " ", if (!is.null(r$error)) flat(conditionMessage(r$error)))
    k216RealDa(f); refresh(f); row(f, paste(mode, "analysis run, list as at first"), a); put(f, pairs(ct)); refresh(f); row(f, paste(mode, "analysis run before the change"), a)
    # the window's list is changed and Copy alone is pressed, without a new analysis
    before <- c(meta(latest(f)), list(name = basename(latest(f)))); put(f, pairs(tc, ct)); say("Copy alone after a change without analysis: ", ensure(f)); row(f, paste(mode, "Copy alone"), before) }
  f <- ready(record = FALSE); a <- c(meta(latest(f)), list(name = basename(latest(f)))); put(f, pairs(ct)); refresh(f); row(f, "no design file at the export", a)
  expect_true(TRUE)
})

test_that("ZZS 2 failures", {
  step <- function(tag, target, how) { f <- ready(); a <- c(meta(latest(f)), list(name = basename(latest(f)))); put(f, pairs(ct)); p0 <- readLines(file.path(f$paths$source_dir, "filtered_session_latest.json"))
    args <- stats::setNames(list(function(...) stop("No space left on device")), target); said <- do.call(testthat::with_mocked_bindings, c(list(quote(if (how == "Save") refresh(f) else { k216RealDa(f); ensure(f) })), args, list(.package = "MultiScholaR")))
    say("FAULT ", tag, " by ", how, ": ", said, " | pointer unchanged ", identical(p0, readLines(file.path(f$paths$source_dir, "filtered_session_latest.json"))), " | pending ", !is.null(f$manager$.context$export_pending)); row(f, paste("after", tag, how), a); r <- k216Reopen(latest(f)); say("   that file in a new project: ", r$stage, " ", if (!is.null(r$error)) flat(conditionMessage(r$error)))
    say("   Copy's gate: ", quiet({ withDIAStateScope(f$manager, function() protSummaryCopyGate()); "open" })); put(f, pairs(tc, ct)); say("   next try, the list changed again: ", if (how == "Save") refresh(f) else ensure(f)); row(f, "   then", a); say("   and once more: ", if (how == "Save") refresh(f) else ensure(f)); row(f, "   then", a) }
  for (how in c("Save", "Copy")) for (t in c("collectDIANativeGuiFiles", "saveProtNormExportMetadataFiles", "stageDIANativeSession", "publishDIANativeSession")) tryCatch(step(t, t, how), error = function(e) say("PROBE FAULT ", t, " ", how, ": ", flat(conditionMessage(e))))
  # the table was reverted after the export and the list changed
  f <- ready(); a <- c(meta(latest(f)), list(name = basename(latest(f)))); put(f, pairs(ct)); s <- names(f$manager$.context$snapshot$states); say("states: ", paste(s, collapse = ", ")); quiet(k216Revert(f, "protein_replicate_filtered")); say("reverted, Save: ", refresh(f)); row(f, "reverted", a); say("reverted, Copy: ", ensure(f)); row(f, "reverted", a)
  expect_true(TRUE)
})

test_that("ZZS 3 the refusal over comparisons and the project's place", {
  f <- ready(); m <- meta(latest(f))$m; sd <- f$paths$source_dir; top <- f$root %||% dirname(dirname(sd)); copyto <- function(name) { to <- file.path(withr::local_tempdir(.local_envir = parent.frame()), name); dir.create(to); file.copy(list.files(sd, "[.]tab$", full.names = TRUE), to); to }
  places <- list(same = sd, slash = paste0(sd, "/"), dots = file.path(sd, "..", basename(sd)), copied = copyto("renamed")); link <- file.path(withr::local_tempdir(), "link"); if (file.symlink(sd, link)) places$link <- link; short <- dirname(sd); old <- setwd(short); on.exit(setwd(old)); places$relative <- basename(sd)
  for (list_now in list(removed = NULL, changed = ct, same = tc)) for (k in names(places)) for (here in c(FALSE, TRUE)) { d <- places[[k]]; writeOmicsDesignContrastsFile(d, pairs(list_now)); say("record of ", tc, "; now {", list_now, "}; place ", k, "; exporting window ", here, ": ", check(f, m, d, openHere = here)) }
  # the project folder was emptied (Overwrite Project, or deleted and made again under the same name)
  unlink(list.files(sd, "[.]tab$", full.names = TRUE)); say("same place, emptied: ", check(f, m), " | exporting window: ", check(f, m, openHere = TRUE)); say("another empty place: ", check(f, m, withr::local_tempdir()))
  v <- m; v["project_inputs"] <- list(NULL); say("no record, same place, emptied: ", check(f, v))
  v <- m; v$project_inputs["project"] <- list(NULL); say("a record without a place, emptied: ", check(f, v))
  # paths as Windows writes them, compared as text
  for (z in list(c("C:/Users/me/p/scripts/proteomics", "C:/Users/me/p/scripts/proteomics"), c("c:/Users/me/p", "C:/Users/me/p"), c("//server/share/p", "Z:/p"))) say("text comparison ", z[1], " and ", z[2], ": ", identical(z[1], z[2]))
  expect_true(TRUE)
})

test_that("ZZS 4 the same list written and held", {
  for (x in list(plain = tc, spaces = "groupA B-groupC", accent = "group\u00c4-groupB", greek = "group\u03b1-group\u03b2", latin = iconv("group\u00c4-groupB", "UTF-8", "latin1"), full = "treated_vs_control=grouptreated-groupcontrol", noprefix = "treated-control", number = "group1-group2")) { d <- withr::local_tempdir(); writeOmicsDesignContrastsFile(d, pairs(x)); held <- diaComparisonsDigest(x); file <- diaProjectInputFingerprint(d)$contrasts; view <- list(contrasts_tbl = pairs(x), project_inputs = list(contrasts = held, project = normalizePath(d)), design_matrix = data.frame(Run = "r", group = "a")); say(enc2utf8(x), " [", Encoding(x), "]: digests agree ", identical(held, file), "; opens: ", check(NULL, view, d)) }
  say("blank list: ", is.null(diaComparisonsDigest(c("", " ", NA))), " none: ", is.null(diaComparisonsDigest(NULL)), " factor: ", identical(diaComparisonsDigest(factor(tc)), diaComparisonsDigest(tc)))
  # an imported list that names a pooled group: the window leaves that comparison out, the file keeps it
  d <- data.frame(Run = paste0("r", 1:6), group = c("control", "control", "treated", "treated", "pool", "pool"), sample_role = c(rep("sample", 4), "pooled", "pooled")); all <- c(tc, "grouppool-groupcontrol"); held <- omicsOfferedContrasts(pairs(all), d); say("pooled: the window holds {", paste(held$contrasts, collapse = ", "), "}")
  f <- ready(); writeLines(all, file.path(f$paths$source_dir, "contrast_strings.tab")); f$workflow$contrasts_tbl <- held; k216RealDa(f); log <- k216Export(f, f$norm); a <- c(meta(latest(f)), list(name = basename(latest(f)))); say("pooled, exported: ", check(f, a$m)); k216RealDa(f); refresh(f); row(f, "pooled, analysis and Save", a)
  expect_true(TRUE)
})
