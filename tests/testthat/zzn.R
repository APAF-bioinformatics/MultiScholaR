# Audit probe (not for merge): the session follow-ups (comparisons in the window, in the project's file and in the session file).
source(testthat::test_path("zza.R"), local = TRUE); source(testthat::test_path("zzj-uxd.R"), local = TRUE)
znApp <- function(fam, tag, env = parent.frame()) { a <- zaApp(fam, tag, env); a$self <- a; evalq({
  file <- function() { f <- file.path(p$source_dir, "contrast_strings.tab"); if (file.exists(f)) gsub('"', "", readLines(f, warn = FALSE)) else "<no file>" }
  look <- function(d, tag) { go(d, "design"); x <- substr(txt(d, b("defined_contrasts_display")), 1, 200); go(d, "da"); say("   PAGE ", tag, ": design page {", x, "}; DA page {", substr(txt(d, id("da", "contrasts_display")), 1, 200), "}; status {", substr(txt(d, id("da", "da_status")), 1, 130), "}; project's file {", paste(file(), collapse = " / "), "}") }
  lists <- function(d, pairs, tag, locked = FALSE) { go(d, "design"); e2e_set_input_and_idle(d, b("main_tabs"), "Contrasts", timeout = T); for (i in 1:7) { d$get_js(sprintf("var e=document.getElementById('%s'); var b=e&&e.querySelector('button'); if(b) b.click(); true", b("defined_contrasts_display"))); Sys.sleep(1); e2e_wait_for_idle(d, timeout = T) }
    o <- e2e_selectize_option_values(d, b("contrast_group1"), timeout = T); for (x in pairs) { for (i in 1:2) e2e_set_selectize_values(d, b(paste0("contrast_group", i)), e2e_match_available_values(x[[i]], o), timeout = T, multiple = FALSE); e2e_click_input_id(d, b("add_contrast"), timeout = T); idle(d) }
    again(d, tag, locked) }
  again <- function(d, tag, locked = FALSE) { go(d, "design"); clear(d); if (locked) Sys.chmod(p$source_dir, "0555"); tryCatch({ e2e_click_input_id(d, b("save_results"), timeout = T); Sys.sleep(5); q <- dialog(d)$text; e2e_click_optional_input_id(d, id("design", "confirm_design_resave"), timeout = T); Sys.sleep(8); e2e_wait_for_idle(d, timeout = T) }, finally = if (locked) Sys.chmod(p$source_dir, "0755")); d$get_js("var b=document.querySelector('.modal-footer button[data-dismiss], .modal-footer button[data-bs-dismiss]'); if (b) b.click(); true"); say("\n== ", tag, if (locked) " (the project folder could not be written)", ": asked {", substr(q, 1, 200), "}; save said: ", substr(peek(d), 1, 420)); say("   the save's own words: ", paste(unique(trimws(sub("^× ", "", strsplit(peek(d), " ~ ", fixed = TRUE)[[1]]))), collapse = " | ")); look(d, "after the save") }
  export <- function(d, tag) { n <- length(tars()); go(d, "norm"); clear(d); e2e_click_testid(d, paste0(short, "-norm-export-session"), timeout = T); u <- Sys.time() + 240; while (length(tars()) <= n && Sys.time() < u) Sys.sleep(2); Sys.sleep(6); e2e_wait_for_idle(d, timeout = T); say("\n-- ", tag, ": Export said: ", substr(peek(d), 1, 260)); sess(tag) }
  # what the newest session file holds
  sess <- function(tag, f = utils::tail(tars(), 1)) { x <- tryCatch({ t <- tempfile("zn"); dir.create(t); u <- if (prot) openDIANativeSession(f, t) else openTrxSessionArchive(f, t, omic); m <- resolveDIAStateValue(u$manager$.context, u$manager$.context$native_metadata_reference); h <- (if (prot) m else m$bus)$contrasts_tbl$contrasts; r <- m$project_inputs$contrasts; closeDIAStateAdapter(u$manager); paste0("{", paste(h, collapse = " / "), "}", if (prot) paste0("; its record is that of ", if (is.null(m$project_inputs)) "nothing" else if (is.null(r)) "no list" else paste(c("the project's file now", "the list it holds")[c(identical(r, diaComparisonsDigest(file())), identical(r, diaComparisonsDigest(h)))], collapse = " and "))) }, error = function(e) paste("could not be read:", conditionMessage(e))); say("   SESSION FILES ", tag, ": ", length(tars()), "; ", basename(f), " holds ", x, "; the pointer names ", tryCatch(basename(readDIANativeLatestPath(file.path(p$source_dir, "filtered_session_latest.json"))), error = function(e) conditionMessage(e)), "; left over: ", length(list.files(file.path(p$source_dir, ".workflow-export")))) }
  ran <- function(d, tag) { t0 <- Sys.time(); da(d, tag); f <- list.files(p$da_output_dir, "[.](tsv|csv)$", full.names = TRUE); f <- f[file.mtime(f) >= t0 - 1]; say("   RUN MADE: ", paste(basename(f), substr(unname(tools::md5sum(f)), 1, 8), collapse = " | ")); for (z in f[grepl("long", f)]) { y <- if (grepl("csv$", z)) utils::read.csv(z, check.names = FALSE) else utils::read.delim(z, check.names = FALSE); k <- intersect(c("comparison", "friendly_name", "contrast"), names(y)); say("      ", basename(z), ": ", paste(k, vapply(k, function(i) paste(unique(y[[i]]), collapse = ","), ""), sep = "=", collapse = "; ")) }; look(d, "after Run") }
  copy <- function(d, tag) { go(d, "summary"); act(d, "save"); l <- act(d, "copy"); if (length(l$files)) press(d); x <- list.files(file.path(base, "results_summary"), "contrast", recursive = TRUE, full.names = TRUE); x <- x[!grepl("backup", x)]; for (z in x) say("   COPIED ", basename(z), ": ", paste(readLines(z, warn = FALSE), collapse = " / ")); sess(tag) }
  cancel <- function(d, tag, path = NULL) { s <- snap(); go(d, "da"); if (!is.null(path)) zz5Choose(d, omic, path, "typed"); clear(d); e2e_click_testid(d, paste0(short, "-da-load-session"), timeout = T); for (i in 1:20) { Sys.sleep(3); if (nzchar(dialog(d)$text)) break }; q <- dialog(d)$text; d$get_js("Array.from(document.querySelectorAll('.modal-footer button')).filter(function(e){return /cancel/i.test(e.innerText);}).forEach(function(e){e.click();}); true"); idle(d); say("\n== ", tag, ": asked {", substr(q, 1, 1100), "}; Cancel; said: ", substr(peek(d), 1, 300)); changed(s, snap(), "by asking and Cancel"); look(d, "after Cancel") }
  moved_list <- function() for (x in list.files(p$source_dir, "^replaced_by|^earlier_design", full.names = TRUE)) { f <- list.files(x, "^contrast_strings", recursive = TRUE, full.names = TRUE); say("   KEPT in ", basename(x), ": ", if (length(f)) paste(substring(f, nchar(x) + 2), "{", vapply(f, function(z) paste(readLines(z), collapse = " / "), ""), "}", collapse = "; ") else "no list") }
  opens <- function(d, tag, path = NULL) { load(d, tag, path); moved_list(); look(d, "after the load") }
}, a); a }
znBegin <- function(a) evalq({ d <- start("ZALABbefore"); fam$analyse(d, fam$seed, p); first <- strings(); pair <- zaPair(first[1]); A <- list(pair); B <- list(rev(pair)); say("\nZR ", tag, ": first {", paste(first, collapse = ", "), "}"); look(d, "first") }, a)

# a design save that could not write its files, then Copy without a new analysis
znFailedCopy <- function(fam, tag) { a <- znApp(fam, tag); znBegin(a); with(a, {
  copy(d, "1. the first Copy"); early <- tars()[1]
  part("2", { lists(d, B, "2. the other direction, not written", TRUE); copy(d, "2. Copy after it") })
  part("3", { opens(d, "3. the window's own session, same window"); copy(d, "3. Copy after that load") })
  part("4", { d <- start("ZALABbefore", TRUE); opens(d, "4. closed and reopened") })
  part("5", { opens(d, "5. the first session of this project", early); ran(d, "5. Run"); copy(d, "5. Copy") })
}); expect_true(TRUE) }
# a save that could not write its files, then the export of the Normalization page
znFailedExport <- function(fam, tag) { a <- znApp(fam, tag); znBegin(a); with(a, {
  part("2", { lists(d, B, "2. the other direction, not written", TRUE); export(d, "2. exported on the Normalization page") })
  part("3", { d <- start("ZALABbefore", TRUE); opens(d, "3. closed and reopened"); ran(d, "3. Run"); copy(d, "3. Copy") })
  part("4", { d <- start("ZALABbefore", TRUE); opens(d, "4. closed and reopened once more") })
}); expect_true(TRUE) }
# a failed save, the analysis, Save and Copy
znFailedRun <- function(fam, tag) { a <- znApp(fam, tag); znBegin(a); with(a, {
  part("2", { lists(d, B, "2. the other direction, not written", TRUE); ran(d, "2. Run"); copy(d, "2. Copy") })
  part("3", { d <- start("ZALABbefore", TRUE); opens(d, "3. closed and reopened") })
  part("4", { d <- start("ZALABthird"); f <- { use("ZALABbefore"); y <- utils::tail(tars(), 1); use("ZALABthird"); y }; opens(d, "4. that session in a new project", f); ran(d, "4. Run") })
}); expect_true(TRUE) }
# a failed save that is repeated
znRepeated <- function(fam, tag) { a <- znApp(fam, tag); znBegin(a); with(a, {
  copy(d, "1. the first Copy"); part("2", { lists(d, B, "2. the other direction, not written", TRUE); again(d, "2. saved again"); copy(d, "2. Copy") })
  part("3", { d <- start("ZALABbefore", TRUE); opens(d, "3. closed and reopened"); ran(d, "3. Run") })
}); expect_true(TRUE) }
# a project opened again from its session: the list changed there, with and without a written file
znReopened <- function(fam, tag) { a <- znApp(fam, tag); znBegin(a); with(a, {
  copy(d, "1. the first Copy")
  part("2", { d <- start("ZALABbefore", TRUE); opens(d, "2. closed and reopened"); lists(d, B, "2. the other direction saved"); copy(d, "2. Copy without a new analysis") })
  part("3", { d <- start("ZALABbefore", TRUE); opens(d, "3. closed and reopened"); early <- tars()[1]; if (!identical(length(tars()), 0L) && grepl("not opened", peek(d))) opens(d, "3. the first session", early) })
  part("4", { d <- start("ZALABfresh"); fam$analyse(d, fam$seed, p); copy(d, "4. another project, the first Copy"); d <- start("ZALABfresh", TRUE); opens(d, "4. closed and reopened"); lists(d, B, "4. the other direction, not written", TRUE); ran(d, "4. Run"); copy(d, "4. Copy") })
  part("5", { d <- start("ZALABfresh", TRUE); opens(d, "5. closed and reopened"); ran(d, "5. Run") })
}); expect_true(TRUE) }
# a Copy that is refused, or whose session file cannot be made
znStopped <- function(fam, tag) { a <- znApp(fam, tag); znBegin(a); with(a, {
  copy(d, "1. the first Copy"); h <- tools::md5sum(tars())
  part("2", { lists(d, B, "2. the other direction saved"); own <- zaOwn(self); go(d, "summary"); act(d, "save"); sess("2. after Save"); lists(d, A, "2. back again"); lists(d, B, "2. and again"); act2 <- { go(d, "summary"); act(d, "copy") }; d$get_js("Array.from(document.querySelectorAll('.modal-footer button')).filter(function(e){return e.innerText.trim()=='Cancel';}).forEach(function(e){e.click();}); true"); idle(d); sess("2. after a refused Copy"); say("   earlier files unchanged: ", identical(h, tools::md5sum(names(h)))) })
  unlink(file.path(p$da_output_dir, "Copy of my da_best 100% {x}'s (1)_long_annot.xlsx")); unlink(list.files(p$publication_graphs_dir, "^my favourite|^same_heatmap", recursive = TRUE, full.names = TRUE))
  part("3", { C <- list(pair, rev(pair)); lists(d, C, "3. both directions"); go(d, "summary"); h <- tools::md5sum(tars()); Sys.chmod(p$source_dir, "0555"); act(d, "copy"); Sys.chmod(p$source_dir, "0755"); sess("3. after a Copy that could not make it"); say("   earlier files unchanged: ", identical(h, tools::md5sum(names(h)))); f <- utils::tail(tars(), 1); d2 <- start("ZALABthird"); opens(d2, "3. that session file in a new project", f); ran(d2, "3. Run there") })
  part("4", { d <- start("ZALABbefore", TRUE); opens(d, "4. the project closed and reopened") })
}); expect_true(TRUE) }

# the other omics: what the load says of the comparisons
znOmics <- function(fam, tag) { a <- znApp(fam, tag); znBegin(a); with(a, {
  sess("first"); lists(d, B, "2. the other direction saved"); ran(d, "2. Run"); keep <- tools::md5sum(file.path(p$source_dir, "contrast_strings.tab"))
  part("2", { cancel(d, "2. the session, same window"); opens(d, "2. the session, same window"); z <- list.files(p$source_dir, "^contrast_strings", recursive = TRUE, full.names = TRUE); say("   the earlier list is kept unchanged: ", unname(keep) %in% unname(tools::md5sum(z[grepl("replaced_by", z)]))); ran(d, "2. Run after the load") })
  part("3", { lists(d, B, "3. the other direction saved again"); d <- start("ZALABbefore", TRUE); look(d, "3. reopened, before the load"); cancel(d, "3. reopened"); Sys.chmod(p$source_dir, "0555"); s <- snap(); load(d, "3. a load that cannot write"); Sys.chmod(p$source_dir, "0755"); changed(s, snap(), "by the failed load"); look(d, "3. after it"); opens(d, "3. the load"); ran(d, "3. Run") })
  part("4", { f <- tars()[1]; bad <- file.path(p$source_dir, "filtered_session_20200101_000000_native-export-0.msdia.tar"); writeBin(readBin(f, "raw", 20000), bad); lists(d, B, "4. the other direction"); s <- snap(); opens(d, "4. a damaged file", bad); changed(s, snap(), "by the damaged file"); unlink(bad) })
  part("5", { f <- tars()[1]; d <- start("ZALABthird"); opens(d, "5. in a new project", f) })
}); expect_true(TRUE) }
znOmicsLists <- function(fam, tag) { a <- znApp(fam, tag); znBegin(a); with(a, {
  AB <- list(pair, rev(pair)); part("2", { lists(d, AB, "2. both directions"); export(d, "2. exported"); two <- utils::tail(tars(), 1); lists(d, rev(AB), "2. the same two in the other order"); cancel(d, "2. that session", two); opens(d, "2. that session", two); ran(d, "2. Run") })
  part("3", { lists(d, list(), "3. every comparison removed"); cancel(d, "3. that session, same window", two); opens(d, "3. that session, same window", two); ran(d, "3. Run") })
  part("4", { lists(d, list(), "4. every comparison removed"); d <- start("ZALABbefore", TRUE); opens(d, "4. reopened, that session", two); look(d, "4.") })
  part("5", { lists(d, list(), "5. every comparison removed"); export(d, "5. exported without comparisons"); none <- utils::tail(tars(), 1); opens(d, "5. that session, nothing in the project either", none); lists(d, B, "5. one comparison saved"); cancel(d, "5. the session without comparisons", none); opens(d, "5. the session without comparisons", none); ran(d, "5. Run") })
  part("6", { lists(d, B, "6. one comparison saved"); d <- start("ZALABbefore", TRUE); opens(d, "6. reopened, the session without comparisons", none); ran(d, "6. Run"); go(d, "summary"); act(d, "save"); l <- act(d, "copy"); if (length(l$files)) press(d) })
}); expect_true(TRUE) }
# where no session file should be made: the normalised table reset, a design only, an imported design
znNone <- function(fam, tag) { a <- znApp(fam, tag); znBegin(a); with(a, {
  copy(d, "1. the first Copy")
  part("2", { go(d, "norm"); clear(d); say("   reset button: ", js(d, sprintf("!!document.getElementById('%s')", id("norm", "reset_normalization")))); e2e_click_input_id(d, id("norm", "reset_normalization"), timeout = T); Sys.sleep(5); say("   asked: ", dialog(d)$text); d$get_js("Array.from(document.querySelectorAll('.modal-footer button')).filter(function(e){return !/cancel|close|dismiss/i.test(e.innerText);}).forEach(function(e){e.click();}); true"); Sys.sleep(10); idle(d); say("   Reset said: ", substr(peek(d), 1, 400)); h <- tools::md5sum(tars()); lists(d, B, "2. the other direction saved after a reset"); copy(d, "2. Copy after a reset"); say("   earlier files unchanged: ", identical(h, tools::md5sum(names(h))), "; files now ", length(tars())) })
  part("3", { d <- start("ZALABbefore", TRUE); opens(d, "3. closed and reopened") })
  part("4", { d <- start("ZALABafter"); fam$analyse(d, fam$seed, p, design_only = TRUE); copy0 <- function(t) { go(d, "summary"); act(d, "save"); act(d, "copy"); say("   ", t, ": session files ", length(tars()), "; export folders left ", length(list.files(file.path(p$source_dir, ".workflow-export")))) }; copy0("4. only a design"); lists(d, B, "4. the other direction saved"); copy0("4. again") })
  part("5", { d <- start("ZALABafter", TRUE); .uxd_import(list(driver = d, omic = "proteomics", label = "ZALABafter"), p$source_dir); lists(d, A, "5. imported design, the first direction saved"); go(d, "summary"); act(d, "save"); act(d, "copy"); say("   5. imported design: session files ", length(tars())) })
}); expect_true(TRUE) }
# Copy without Save, after only the comparisons changed; with the older-files dialog; in a window opened again
znOnly <- function(fam, tag) { a <- znApp(fam, tag); znBegin(a); with(a, {
  only <- function(d, tag) { go(d, "summary"); l <- act(d, "copy"); if (length(l$files)) press(d); z <- list.files(file.path(base, "results_summary"), "[.]msdia[.]tar$", recursive = TRUE, full.names = TRUE); z <- z[!grepl("backup", z)]; say("   the copied session file is the project's newest: ", length(z) > 0 && identical(unname(tools::md5sum(utils::tail(z, 1))), unname(tools::md5sum(utils::tail(tars(), 1)))), " (", length(z), ")"); sess(tag) }
  only(d, "1. the first Copy"); only(d, "1. Copy once more")
  part("2", { lists(d, B, "2. the other direction saved"); only(d, "2. Copy only"); only(d, "2. Copy only once more"); d <- start("ZALABbefore", TRUE); opens(d, "2. closed and reopened"); ran(d, "2. Run") })
  part("3", { only(d, "3. Copy only, with older files"); d <- start("ZALABbefore", TRUE); opens(d, "3. closed and reopened") })
  part("4", { lists(d, list(pair, rev(pair)), "4. both directions saved in the reopened window"); only(d, "4. Copy only"); d <- start("ZALABbefore", TRUE); opens(d, "4. closed and reopened"); ran(d, "4. Run") })
}); expect_true(TRUE) }
