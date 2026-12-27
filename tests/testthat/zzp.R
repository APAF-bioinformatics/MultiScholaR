# Audit probe (not for merge): the Design page after a session load, and entries that were typed and not saved.
source(testthat::test_path("zzn.R"), local = TRUE)
# the family's own journey up to (not including) the first step that matches
zpUpto <- function(fam, what) { g <- fam$analyse; x <- as.list(body(g)); k <- which(vapply(x, function(e) grepl(what, paste(deparse(e, width.cutoff = 500L), collapse = " ")), NA))[1L]; stopifnot(!is.na(k), k > 2L); body(g) <- as.call(x[seq_len(k - 1L)]); g }
zpImport <- function(fam) zpUpto(fam, "design <- if|e2e_complete_prot_design|[.]uxn_watch|e2e_trx_design\\(")
zpExported <- function(fam) zpUpto(fam, "e2e_switch_workflow_tab\\(driver, omic, \"(de|differential_expression)\"")
# a proteomics .rds of the kind written before the session archives, made from a session file
zpRds <- function(tar, out, list_ = NULL, age = 0) { t <- tempfile("zp"); dir.create(t); u <- openDIANativeSession(tar, t); m <- u$manager; on.exit(closeDIAStateAdapter(m)); withDIAStateScope(m, function() { md <- resolveDIAStateValue(m$.context, m$.context$native_metadata_reference); cur <- m$current_state; st <- m$states; h <- unlist(m$getHistory()); h <- h[h %in% names(st)]; keep <- Filter(function(n) isS4(st[[n]]$data), h); st <- lapply(stats::setNames(keep, keep), function(n) { r <- st[[n]]; r <- r[!vapply(r, isSavedWorkflowReference, NA)]; r }); v <- md[!vapply(md, isSavedWorkflowReference, NA)]; v[c("project_inputs", "project_identity")] <- NULL; if (is.null(v$workflow_type)) v$workflow_type <- m$workflow_type; v$r6_complete_states <- st; v$r6_state_history <- as.list(keep); v$r6_current_state_name <- cur; v$current_s4_object <- st[[cur]]$data; v$correlation_filtered_s4 <- st[["correlation_filtered"]]$data %||% st[[cur]]$data; if (!is.null(list_)) v$contrasts_tbl <- list_; if (age) v$export_timestamp <- v$export_timestamp - age; saveRDS(v, out) }); out }
zpApp <- function(fam, tag, env = parent.frame()) { a <- znApp(fam, tag, env); a$self <- a; evalq({
  des <- { e <- environment(fam$analyse); if (!is.null(e$lane)) { x <- e2e_read_lane_design(e$lane); data.frame(run = as.character(x$sample), group = as.character(x$group)) } else data.frame(run = as.character(e$design$Run), group = as.character(e$design$group)) }
  has <- function(d, x) isTRUE(d$get_js(sprintf("!!document.getElementById('%s')", x)))
  page <- function(d, tag) { go(d, "design"); e2e_set_input_and_idle(d, b("main_tabs"), "Contrasts", timeout = T); w <- function(x) substr(txt(d, b(x)), 1, 230); say("   DESIGN ", tag, ": comparisons {", w("defined_contrasts_display"), "}; labels {", w("available_factors_display"), "}; info {", sub("Last modified.*", "", w("session_info")), "}; shown ", js(d, sprintf("var e=document.getElementById('%s'); !!e && e.offsetParent!==null", b("defined_contrasts_display"))), "; file {", paste(file(), collapse = " / "), "}") }
  # entries typed on the page and not saved: a new label and other comparisons
  typed <- function(d, pairs, tag, label = "ZUNSAVED") { go(d, "design"); if (!is.null(label)) { e2e_set_input_and_idle(d, b("main_tabs"), "Factors", timeout = T); e2e_set_input_and_idle(d, b("new_factor"), label, timeout = T); e2e_click_input_id(d, b("add_factor"), timeout = T); idle(d) }
    e2e_set_input_and_idle(d, b("main_tabs"), "Contrasts", timeout = T); for (i in 1:7) { d$get_js(sprintf("var e=document.getElementById('%s'); var b=e&&e.querySelector('button'); if(b) b.click(); true", b("defined_contrasts_display"))); Sys.sleep(1); e2e_wait_for_idle(d, timeout = T) }
    o <- e2e_selectize_option_values(d, b("contrast_group1"), timeout = T); for (x in pairs) { for (i in 1:2) e2e_set_selectize_values(d, b(paste0("contrast_group", i)), e2e_match_available_values(x[[i]], o), timeout = T, multiple = FALSE); e2e_click_input_id(d, b("add_contrast"), timeout = T); idle(d) }; say("\n== ", tag, " (typed, not saved)"); page(d, "typed") }
  groups <- function(d, tag) { go(d, "design"); e2e_set_input_and_idle(d, b("main_tabs"), "Factors", timeout = T); for (g in unique(des$group)) { e2e_set_input_and_idle(d, b("new_factor"), g, timeout = T); e2e_click_input_id(d, b("add_factor"), timeout = T) }; e2e_set_input_and_idle(d, b("main_tabs"), "Assign Metadata", timeout = T); o <- e2e_selectize_option_values(d, b("selected_runs"), timeout = T); for (g in unique(des$group)) { e2e_set_selectize_values(d, b("selected_runs"), e2e_match_available_values(des$run[des$group == g], o), timeout = T); e2e_wait_for_input_id(d, b("replicate_start"), timeout = T); e2e_set_selectize_values(d, b("factor1_select"), g, timeout = T, multiple = FALSE); e2e_click_input_id(d, b("assign_metadata"), timeout = T); idle(d) }; say("\n== ", tag, ": groups assigned, not saved"); page(d, "groups") }
  # what a save on the page says and changes
  save <- function(d, tag) { s <- snap(); again(d, tag); changed(s, snap(), "by that save"); page(d, "after that save"); l <- as.character(as.data.frame(d$get_logs())$message); l <- l[grepl("invalid hydration|Error saving|rror in", l)]; if (length(l)) say("   LOG: ", paste(unique(substr(utils::tail(l, 3), 1, 260)), collapse = " || ")) }
  opened <- function(d, tag, path = NULL) { load(d, tag, path); moved_list(); page(d, "after the load"); look(d, "after the load") }
  stops <- function(d, tag, path = NULL) { cancel(d, tag, path); page(d, "after Cancel") }
  reimport <- function(d, tag) { clear(d); zpImport(fam)(d, fam$seed, p); say("\n== ", tag, ": the same table imported again; said: ", substr(peek(d), 1, 500)); page(d, "after the import") }
  rds <- function() list.files(p$source_dir, "session_data_latest[.]rds$", full.names = TRUE)
  older <- function(name = "older.rds") { f <- file.path(p$source_dir, name); if (prot) zpRds(tars()[1], f, age = 60) else { if (!length(rds())) stop("this omic writes no .rds"); file.copy(rds()[1], f, copy.date = TRUE) }; say("   older file ", name, ": ", file.exists(f)); f }
}, a); a }
zpBegin <- function(a, upto = zpExported(a$fam)) { a$upto <- upto; evalq({ d <- start("ZALABbefore"); upto(d, fam$seed, p); { u <- Sys.time() + 300; while (!file.exists(file.path(p$source_dir, "filtered_session_latest.json")) && !length(rds()) && Sys.time() < u) Sys.sleep(1) }; Sys.sleep(5); idle(d); first <- strings(); pair <- zaPair(first[1]); A <- list(pair); B <- list(rev(pair)); AB <- list(pair, rev(pair)); say("\nZR ", tag, ": first {", paste(first, collapse = ", "), "}; session files ", paste(basename(c(tars(), rds())), collapse = ", ")); page(d, "first") }, a) }

# 3. unsaved entries in the window: the window's own session, the same table again, a copy of the .rds, a second load
zpOwn <- function(fam, tag, wide = fam$omic %in% c("lipidomics", "metabolomics")) { a <- zpApp(fam, tag); zpBegin(a); a$wide <- wide; with(a, {
  part("1", { typed(d, B, "1. entries before a load of the window's own session"); opened(d, "1. own session, no file chosen"); save(d, "1. Save after it") })
  part("2", { typed(d, AB, "2. entries before the same table is imported again", "ZSECOND"); reimport(d, "2."); save(d, "2. Save after it") })
  part("3", { typed(d, B, "3. entries before the window's first file is chosen by name", "ZTHIRD"); opened(d, "3. the first file, chosen", tars()[1]); save(d, "3. Save after it") })
}); expect_true(TRUE) }
zpFile <- function(fam, tag) { a <- zpApp(fam, tag); zpBegin(a); with(a, {
  f <- NULL; part("0", { f <- older() })
  if (!prot) part("1", { typed(d, B, "1. entries before the project's own .rds in its place"); opened(d, "1. own .rds", rds()[1]); save(d, "1. Save after it") })
  part("2", { typed(d, B, "2. entries before a copy of the .rds of this window", "ZSECOND"); opened(d, "2. the copy", f); save(d, "2. Save after it") })
  part("3", { typed(d, B, "3. entries on a page without imported data", "ZTHIRD"); save(d, "3. Save"); opened(d, "3. the same file once more", f) })
  part("4", { typed(d, B, "4. entries on a page without imported data, then the import", "ZFOURTH"); reimport(d, "4."); typed(d, B, "4. entries on the imported table", "ZFIFTH"); stops(d, "4. the file, cancelled", f); opened(d, "4. the file once more", f) })
  part("5", { reimport(d, "5."); d2 <- d; lists(d, B, "5. saved after the import"); page(d, "after it"); ran(d, "5. Run") })
}); expect_true(TRUE) }

# 2. the page after a load that replaced the analysis; refused and cancelled loads
zpAfter <- function(fam, tag, kind = "tar") { a <- zpApp(fam, tag); zpBegin(a, fam$analyse); a$kind <- kind; with(a, {
  f <- if (kind == "tar") tars()[1] else older(); bad <- file.path(p$source_dir, if (kind == "tar") "filtered_session_20200101_000000_native-export-0.msdia.tar" else "damaged.rds"); writeBin(readBin(f, "raw", 20000), bad)
  part("1", { lists(d, B, "1. the other direction saved"); ran(d, "1. Run"); typed(d, AB, "1. both, not saved"); stops(d, "1. the earlier file, cancelled", f); s <- snap(); opened(d, "1. a damaged file", bad); changed(s, snap(), "by the damaged file") })
  part("2", { opened(d, "2. the earlier file", f); ran(d, "2. Run"); save(d, "2. Save without a change"); typed(d, B, "2. a change after the load"); save(d, "2. Save with a change") })
  part("3", { reimport(d, "3."); fam$analyse(d, fam$seed, p, design_only = TRUE); page(d, "3. design entered and saved after the import"); look(d, "3."); lists(d, B, "3. the other direction saved") })
  part("4", { d <- start("ZALABbefore", TRUE); page(d, "4. reopened, before a load"); opened(d, "4. reopened, that file", f); typed(d, B, "4. entries in the reopened window", "ZREOPEN"); opened(d, "4. the same file once more", f) })
}); expect_true(TRUE) }

# 3. a project with only an import and unsaved groups, into which a session is loaded
zpNew <- function(fam, tag) { a <- zpApp(fam, tag); zpBegin(a); with(a, {
  far <- file.path(tempdir(), basename(tars()[1])); file.copy(tars()[1], far); far2 <- NULL; part("0", { o <- older(); far2 <- file.path(tempdir(), "older_elsewhere.rds"); file.copy(o, far2) })
  part("1", { d <- start("ZALABthird"); zpImport(fam)(d, fam$seed, p); groups(d, "1. a new project, only imported"); typed(d, B, "1. and a comparison", NULL); say("   project's files: ", paste(names(snap()), collapse = ", ")); opened(d, "1. another project's session file", far); save(d, "1. Save after it") })
  if (!is.null(far2)) part("2", { d <- start("ZALABfresh"); zpImport(fam)(d, fam$seed, p); groups(d, "2. a new project, only imported"); typed(d, B, "2. and a comparison", NULL); opened(d, "2. another project's .rds", far2); save(d, "2. Save after it") })
}); expect_true(TRUE) }

# 1. nits 2 and 3: a reopened window, Copy more than once, a Copy that cannot renew the file
zpCopy <- function(fam, tag) { a <- zpApp(fam, tag); zpBegin(a, fam$analyse); with(a, {
  cp <- function(t, lock = NULL) { go(d, "summary"); if (length(lock)) Sys.chmod(lock, "0555"); l <- act(d, "copy"); say("   SENTENCE shown: ", grepl("could not be brought up to date", peek(d)), "; full: ", peek(d)); if (length(lock)) Sys.chmod(lock, "0755"); if (length(l$files)) press(d); sess(t) }
  go(d, "summary"); act(d, "save"); cp("1. first Copy")
  part("2", { d <- start("ZALABbefore", TRUE); opens(d, "2. reopened"); cp("2. Copy, nothing changed"); lists(d, B, "2. the other direction saved"); cp("2. Copy, comparisons changed, project folder locked", p$source_dir); cp("2. Copy again, unlocked"); cp("2. Copy once more") })
  part("3", { lists(d, AB, "3. both saved"); cp("3. locked again", p$source_dir); export(d, "3. exported as the sentence says"); cp("3. Copy after the export") })
  part("4", { d <- start("ZALABbefore", TRUE); opens(d, "4. reopened"); lists(d, A, "4. the first direction saved"); export(d, "4. exported on the Normalization page"); lists(d, B, "4. and changed again"); cp("4. Copy after an export and a change"); cp("4. Copy once more") })
  part("5", { x <- file.path(p$source_dir, "filtered_session_latest.json"); k <- readLines(x, warn = FALSE); writeLines("{", x); lists(d, A, "5. with a damaged pointer"); cp("5. Copy with a damaged pointer"); writeLines(k, x) })
  part("6", { d <- start("ZALABbefore", TRUE); opens(d, "6. reopened") })
}); expect_true(TRUE) }

# 1. nit 5: a save that cannot be stored, whose earlier files cannot be put back either
zpDouble <- function(fam, tag) { a <- zpApp(fam, tag); with(a, {
  d <- start("ZALABbefore"); fam$analyse(d, fam$seed, p, design_only = TRUE); first <- strings(); pair <- zaPair(first[1]); A <- list(pair); B <- list(rev(pair)); say("\nZR ", tag, ": first {", paste(first, collapse = ", "), "}")
  stores <- list.dirs(p$source_dir); stores <- stores[basename(stores) == ".workflow-entities"]; say("   stores: ", paste(stores, collapse = " | ")); dirs <- function() unique(c(p$source_dir, unlist(lapply(stores, list.dirs)))); opn <- function() Sys.chmod(dirs(), "0755")
  half <- function(P, t, all = TRUE) { f <- file.path(p$source_dir, "contrast_strings.tab"); ref <- tempfile(); file.copy(f, ref); flag <- tempfile(); s0 <- tempfile(fileext = ".sh"); writeLines(c("for i in $(seq 1 60000); do", sprintf("if ! cmp -s '%s' '%s'; then", f, ref), if (all) sprintf("chmod 0555 '%s'", p$source_dir), sprintf("find '%s' -type d -exec chmod 0555 {} +", stores), sprintf("echo locked > '%s'; exit 0; fi; sleep 0.001; done", flag)), s0); system2("bash", s0, wait = FALSE); tryCatch(lists(d, P, t), finally = opn()); say("   locked half way: ", file.exists(flag), "; project's file {", paste(file(), collapse = " / "), "}"); page(d, "after it"); look(d, "after it") }
  part("1", half(B, "1. a save that cannot be stored; the files can be put back", FALSE))
  part("2", half(B, "2. a save that cannot be stored; the files cannot be put back"))
  part("3", { rest(d, fam$seed, p); .uxn_wait_for_file(file.path(p$source_dir, "filtered_session_latest.json")); sess("3. normalised and exported"); look(d, "3. analysed"); copy(d, "3. Copy") })
  part("4", { d <- start("ZALABbefore", TRUE); opens(d, "4. reopened"); ran(d, "4. Run") })
}); expect_true(TRUE) }

# 4. the cases without comparisons: what the analysis record says
zpNone <- function() { f <- get(".uxr_journey"); x <- deparse(body(f), width.cutoff = 500L); i <- grep("note\\(\"copy said\"", x); stopifnot(length(i) == 1L)
  x <- c(x[seq_len(i)], "zpRecord(driver, root, copied, note)", x[-seq_len(i)]); body(f) <- parse(text = x)[[1L]]; e <- new.env(parent = environment(f)); e$zpRecord <- zpRecord; environment(f) <- e; f }
zpRecord <- function(driver, root, copied, note) { say <- function(...) cat("\nREC ", ..., "\n", sep = ""); show <- function(when) { z <- list.files(root, "^analysis_record[.]json$", recursive = TRUE, full.names = TRUE); for (y in z) { u <- unlist(jsonlite::read_json(y, simplifyVector = FALSE)); k <- u[grepl("contrast|comparison", names(u), ignore.case = TRUE) | grepl("_vs_|every pair|-group", u)]; say(when, " ", substring(y, nchar(root) + 2), ": ", paste(names(k), substr(k, 1, 200), sep = "=", collapse = " ; ")) }; if (!length(z)) say(when, " no record file") }
  show("after Copy"); for (y in copied) say("copied table ", substring(y, nchar(root) + 2), ": ", paste(readLines(y, warn = FALSE), collapse = " // ")); e2e_switch_workflow_tab(driver, "proteomics", "session_summary"); e2e_click_testid(driver, "prot-summary-save-args", timeout = 240000L); Sys.sleep(12); e2e_wait_for_idle(driver, timeout = 600000L); show("after Save Workflow Arguments"); s <- list.files(root, "^study_parameters[.]txt$", recursive = TRUE, full.names = TRUE); for (y in s) { l <- readLines(y, warn = FALSE); say("settings ", substring(y, nchar(root) + 2), ": ", paste(trimws(l[grepl("omparison|ontrast|_vs_", l)]), collapse = " // ")) }; r <- list.files(root, "[.](tsv|csv)$", recursive = TRUE, full.names = TRUE); r <- r[grepl("da_proteins", r) & grepl("long", r)]; for (y in r) { t <- utils::read.delim(y, check.names = FALSE); k <- intersect(c("comparison", "friendly_name", "contrast"), names(t)); say("result ", basename(y), ": ", paste(k, vapply(k, function(i) paste(unique(t[[i]]), collapse = ","), ""), sep = "=", collapse = "; ")) } }

# 3. the same table imported again before any design is saved: entries that are typed and not saved
zpSame <- function(fam, tag) { a <- zpApp(fam, tag); with(a, {
  dlg <- function() substr(js(d, "Array.from(document.querySelectorAll('.modal-content')).map(function(e){return e.innerText;}).join(' ## ')"), 1, 600)
  again2 <- { g <- zpImport(fam); k <- which(vapply(as.list(body(g)), function(e) grepl("e2e_answer_start_again", paste(deparse(e), collapse = "")), NA)); if (length(k)) body(g) <- as.call(as.list(body(g))[seq_len(k[1] - 1L)]); g }
  d <- start("ZALABbefore"); zpImport(fam)(d, fam$seed, p); say("\nZR ", tag); pair <- unique(des$group)[1:2]; groups(d, "1. only imported"); typed(d, list(pair), "1. and a comparison")
  part("1", { clear(d); again2(d, fam$seed, p); Sys.sleep(8); say("\n== 1. the same table imported again: asks {", dlg(), "}; said: ", substr(peek(d), 1, 500)); e2e_answer_start_again(d); idle(d); page(d, "after the import"); save(d, "1. Save") })
  part("2", { typed(d, list(rev(pair)), "2. after a save, other entries", "ZSECOND"); clear(d); again2(d, fam$seed, p); Sys.sleep(8); say("\n== 2. the same table imported again: asks {", dlg(), "}; said: ", substr(peek(d), 1, 500)); d$get_js("Array.from(document.querySelectorAll('.modal-footer button')).filter(function(e){return /keep|cancel/i.test(e.innerText);}).forEach(function(e){e.click();}); true"); idle(d); page(d, "after Keep") })
}); expect_true(TRUE) }

# 2. a truly damaged .rds: half of a valid file, with unsaved entries on the page
zpBad <- function(fam, tag) { a <- zpApp(fam, tag); zpBegin(a); with(a, {
  f <- older(); bad <- file.path(p$source_dir, "damaged.rds"); writeBin(utils::head(readBin(f, "raw", file.size(f)), file.size(f) %/% 2), bad); say("   sizes: ", file.size(f), " and ", file.size(bad))
  part("1", { typed(d, B, "1. entries before a damaged file"); s <- snap(); opened(d, "1. a damaged .rds", bad); changed(s, snap(), "by the damaged file"); save(d, "1. Save after it") })
}); expect_true(TRUE) }
