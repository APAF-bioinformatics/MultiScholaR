# Audit probe (not for merge): study_parameters.txt, the renewed session file and the correlation figure.
source(testthat::test_path("zzn.R"), local = TRUE)
zoName <- "12_correlation_filtered_combined_plots.png"
zoApp <- function(fam, tag, env = parent.frame()) { a <- znApp(fam, tag, env); a$self <- a; evalq({
  h8 <- function(f) if (length(f)) substr(unname(tools::md5sum(f)), 1, 8) else "-"
  figs <- function() { f <- list.files(base, paste0("^", zoName, "$"), recursive = TRUE, full.names = TRUE, all.files = TRUE); list(run = f[!grepl("results_summary", f)], copy = f[grepl("results_summary", f) & !grepl("backup", f)]) }
  fig <- function(tag) { x <- figs(); n <- list.files(base, "^[.]correlation_figure[.]json$", recursive = TRUE, full.names = TRUE, all.files = TRUE); say("   FIGURE ", tag, ": run folders {", paste(basename(dirname(x$run)), h8(x$run), format(file.mtime(x$run), "%H:%M:%S"), collapse = " | "), "}; copied {", paste(h8(x$copy), collapse = ","), "}; note {", if (length(n)) { j <- tryCatch(jsonlite::read_json(n[1]), error = function(e) list(state = "?", folder = conditionMessage(e), md5 = "?")); paste(substr(j$table %||% j$state, 1, 12), j$folder, substr(j$md5, 1, 8)) } else "none", "}; run folders of the project {", paste(list.dirs(p$time_dir_root %||% dirname(if (length(x$run)) dirname(x$run[1]) else file.path(base, "x", "y")), recursive = FALSE, full.names = FALSE), collapse = ","), "}") }
  cop <- function(d, tag, save = TRUE) { go(d, "summary"); if (save) act(d, "save"); l <- act(d, "copy"); if (length(l$files)) { say("   LISTED ", length(l$files), ": ", paste(basename(l$files), collapse = " | ")); press(d) }; fig(tag) }
  no <- function(x) id("norm", x)
  normalise <- function(d, method = NULL, filter = "apply", threshold = 0.5, limpa = FALSE, tag = "") { go(d, "norm"); clear(d); if (!is.null(method)) e2e_set_input_and_idle(d, no("norm_method"), method, timeout = T); e2e_click_testid(d, "prot-norm-run", timeout = T); Sys.sleep(4); d$get_js("Array.from(document.querySelectorAll('.modal-footer button')).filter(function(e){return !/cancel|close|dismiss/i.test(e.innerText);}).forEach(function(e){e.click();}); true"); idle(d); say("\n== ", tag, ": Normalisation said: ", substr(peek(d), 1, 400)); if (filter != "none") filt(d, filter, threshold, limpa, tag) }
  filt <- function(d, filter = "apply", threshold = 0.5, limpa = FALSE, tag = "") { go(d, "norm"); e2e_set_input_and_idle(d, no("norm_qc_tabs"), "Correlation Filtering", timeout = T); clear(d); if (filter == "apply") { e2e_set_input_and_idle(d, no("min_pearson_correlation_threshold"), threshold, timeout = T); e2e_click_input_id(d, no("apply_correlation_filter"), timeout = T) } else e2e_click_input_id(d, no("skip_correlation_filter"), timeout = T); Sys.sleep(6); idle(d); say("\n-- ", tag, ": filter (", filter, ") said: ", substr(peek(d), 1, 300)); if (limpa) { e2e_click_input_id(d, no("apply_ruv_covariates"), timeout = T); Sys.sleep(6); idle(d) }; fig(paste(tag, "after the filter")) }
  reset <- function(d, tag) { go(d, "norm"); clear(d); e2e_click_input_id(d, no("reset_normalization"), timeout = T); Sys.sleep(5); d$get_js("Array.from(document.querySelectorAll('.modal-footer button')).filter(function(e){return !/cancel|close|dismiss/i.test(e.innerText);}).forEach(function(e){e.click();}); true"); Sys.sleep(8); idle(d); say("\n== ", tag, ": Reset said: ", substr(peek(d), 1, 300)); fig(tag) }
}, a); a }
zoFirst <- function(a) evalq({ limpa <- grepl("limpa", tag); d <- start("ZALABbefore"); fam$analyse(d, fam$seed, p); first <- strings(); pair <- zaPair(first[1]); A <- list(pair); B <- list(rev(pair)); say("\nZR ", tag, ": first {", paste(first, collapse = ", "), "}"); fig("after the first analysis") }, a)

# the figure in one window and in reopened ones
zoFigure <- function(fam, tag) { a <- zoApp(fam, tag); zoFirst(a); with(a, {
  part("1", { cop(d, "1. Copy in the same window"); act(d, "copy"); fig("1. Copy once more"); act(d, "report", 60); fig("1. after the report") })
  part("2", { d <- start("ZALABbefore", TRUE); fig("2. reopened, before anything"); load(d, "2. closed and reopened"); cop(d, "2. Copy in the reopened project") })
  part("3", { d <- start("ZALABbefore", TRUE); load(d, "3. reopened a second time"); cop(d, "3. Copy", FALSE); da(d, "3. Run"); cop(d, "3. Copy after a Run") })
  part("4", { normalise(d, if (limpa) NULL else "quantile", "none", tag = "4. normalised another way, no filter yet"); fig("4. before the filter"); cop(d, "4. Copy before the filter"); filt(d, "apply", 0.4, limpa, "4."); da(d, "4. Run"); cop(d, "4. Copy") })
  part("5", { d <- start("ZALABbefore", TRUE); load(d, "5. reopened"); cop(d, "5. Copy") })
  part("6", { reset(d, "6. normalisation reset"); cop(d, "6. Copy after the reset") })
}); expect_true(TRUE) }
# the project's folder renamed; another project's session; a project without the note
zoMoved <- function(fam, tag) { a <- zoApp(fam, tag); zoFirst(a); with(a, {
  part("1", { cop(d, "1. Copy in the same window"); archive <- utils::tail(tars(), 1); far <- file.path(tempdir(), basename(archive)); file.copy(archive, far) })
  part("2", { stop_app(); old <- base; new <- file.path(dirname(old), "ZALABafter"); say("   renamed ", file.rename(old, new)); d <- start("ZALABafter", TRUE); fig("2. renamed and reopened"); load(d, "2. the project's own session"); cop(d, "2. Copy in the renamed project"); da(d, "2. Run"); cop(d, "2. Copy after a Run") })
  part("3", { d <- start("ZALABthird"); load(d, "3. the session in a new project", far); fig("3. after the load"); cop(d, "3. Copy in the new project") })
  part("4", { d <- start("ZALABfresh"); fam$analyse(d, fam$seed, p); fig("4. another project, its own analysis"); normalise(d, if (limpa) NULL else "quantile", "apply", 0.4, limpa, "4. with its own normalisation"); load(d, "4. the first project's session in it", far); fig("4. after the load"); cop(d, "4. Copy after the load") })
  part("5", { use("ZALABafter"); stop_app(); n <- list.files(base, "^[.]correlation_figure[.]json$", recursive = TRUE, full.names = TRUE, all.files = TRUE); say("   the note taken away: ", paste(file.remove(n), collapse = ",")); d <- start("ZALABafter", TRUE); load(d, "5. a project without the note"); cop(d, "5. Copy") ; filt(d, "apply", 0.45, limpa, "5."); da(d, "5. Run"); cop(d, "5. Copy after the filter") })
}); expect_true(TRUE) }
