# Audit only, never merged. One app journey per lane; synthetic data, first group higher in more features. Usage: journey.R <lane>
full_id <- lane_id <- commandArgs(TRUE)[[1L]]; bare <- grepl("-(bare|hyphenbare)$", lane_id); late <- grepl("-late$", lane_id); gone <- grepl("-gone$", lane_id); noruv <- gone || grepl("-noruv$", lane_id); pages <- grepl("-pages$", lane_id); hyphen <- grepl("-hyphen", lane_id); named <- grepl("-[a-z]+$", lane_id) && !noruv; lane_id <- sub("-[a-z]+$", "", lane_id)
root_pkg <- getwd(); out <- file.path(root_pkg, "audit-out", full_id); dir.create(out, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", MULTISCHOLAR_E2E_RUV_PANEL = "1", TESTTHAT = "true", MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(out, "fail"))
library(testthat); setwd("tests/testthat"); suppressMessages(library(MultiScholaR))
env <- new.env(parent = asNamespace("MultiScholaR"))
for (f in list.files(".", "^helper.*[.]R$")) tryCatch(sys.source(f, env), error = function(e) message("helper ", f, ": ", conditionMessage(e)))
assign("lane_id", lane_id, env); assign("named", named, env); assign("bare", bare, env); assign("late", late, env); assign("noruv", noruv, env); assign("gone", gone, env); assign("pages", pages, env); assign("hyphen", hyphen, env); assign("out", out, env)
eval(quote({
say <- function(...) { l <- sprintf(...); cat(l, "\n", sep = "", file = file.path(out, "said.txt"), append = TRUE); message(l) }
T <- 300000L
lane <- read_e2e_manifest()[[lane_id]]; omic <- lane$omic_type; prot <- omic == "proteomics"; trx <- omic == "transcriptomics"
limpa <- lane_id == "prot_dia_limpa"
# names: long, one inside the other, starting with a number; with a dot; short
new <- switch(lane_id, prot_dia = c("Treated", "Control"), prot_lfq = c("2h_Knockout_high_dose_treated_with_compound", "2h_Knockout"),
  prot_tmt = c("KO.1", "KO"), prot_dia_limpa = c("KO", "WT"), lipid_canonical = c("2h_Knockout_high_dose_treated_with_compound", "2h_Knockout"),
  metab_gc = c("KO.1", "KO"), trx_screen = c("Sera.2h", "Sera"))
if (named) new <- c(if (hyphen) "KO-1" else "KO", "WT")
old <- if (trx) c("Sera", "RPMI") else c("KO", "WT")
pair <- new
fx <- file.path(tempfile("fx")); dir.create(fx); file.copy(.e2e_fixture_root(), fx, recursive = TRUE); fxr <- file.path(fx, "e2e")
assign(".e2e_fixture_root", local({ r <- fxr; function() r }), envir = environment(e2e_lane_seed_path))
seed <- file.path(fxr, lane$fixture_dir, lane$seed_file)
set.seed(1)
bump <- function(n) { f <- rep(1, n); k <- ceiling(n * 0.3); f[seq_len(k)] <- 8; f[k + seq_len(max(2, ceiling(n * 0.08)))] <- 1 / 8; f }
flat <- function(n, m) matrix(round(2^(rep(14 + 4 * runif(n), m) + rnorm(n * m, 0, 0.15)), 1), n, m)
put <- function(x, f) utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
if (omic == "lipidomics") for (s in c("seed_file", "assay2_file")) {
  f <- file.path(fxr, lane$fixture_dir, lane[[s]]); h <- utils::read.delim(f, check.names = FALSE)[rep(1, 60), ]
  h$LipidName <- sprintf("%s %d:%d", if (s == "seed_file") "PC" else "PI", 20 + (0:59) %/% 6, (0:59) %% 6); h$FattyAcid <- sub("^.. ", "", h$LipidName)
  h[8:13] <- flat(60, 6); h[11:13] <- round(h[11:13] * bump(60), 1); put(h, f)
} else if (omic == "metabolomics") {
  h <- utils::read.delim(seed, check.names = FALSE)[rep(1, 60), ]; h$Feature.Name <- sprintf("GC_Feature_%03d", 1:60); h$Retention.Time <- round(seq(2, 20, length.out = 60), 2)
  h[4:9] <- flat(60, 6); h[7:9] <- round(h[7:9] * bump(60), 1); put(h, seed)
} else if (trx) {
  h <- utils::read.delim(seed, check.names = FALSE); k <- grep("^Sera", names(h)); high <- which(rowMeans(h[-(1:2)]) > 20)
  f <- rep(1, nrow(h)); f[high] <- bump(length(high)); h[k] <- round(as.matrix(h[k]) * f); put(h, seed)
} else if (lane_id %in% c("prot_lfq", "prot_tmt")) {
  h <- utils::read.delim(seed, check.names = FALSE); k <- grep("KO_", names(h)); w <- grep("WT_", names(h))
  h[c(w, k)] <- flat(nrow(h), length(c(w, k))); h[k] <- round(as.matrix(h[k]) * bump(nrow(h)), 1); put(h, seed)
} else {
  h <- utils::read.delim(seed, check.names = FALSE); g <- unique(h$Protein.Group); f <- stats::setNames(bump(length(g)), g)
  ko <- grepl("^KO", h$Run); level <- stats::setNames(2^runif(length(g), -2, 2), g)
  for (q in c("Precursor.Quantity", "Precursor.Normalised")) { b <- tapply(h[[q]], h$Precursor.Id, stats::median); h[[q]] <- round(as.numeric(b[h$Precursor.Id]) * 2^rnorm(nrow(h), 0, 0.2) * ifelse(ko, f[h$Protein.Group], 1), 1) }
  put(h, seed)
}
design <- e2e_read_lane_design(lane); design$group <- unname(c(stats::setNames(new, old))[design$group])
# a third group, first in the alphabet, whose two samples are noise: the correlation filter takes all of it out
if (gone) { lost <- vapply(new, function(g) utils::tail(design$sample[design$group == g], 1L), ""); design$group[design$sample %in% lost] <- "Aaa"; new <- c("Aaa", new)
  say("group Aaa: %s", paste(lost, collapse = ", ")); set.seed(7)
  for (f in list.files(fxr, recursive = TRUE, full.names = TRUE)) if (basename(f) %in% basename(unlist(lane[c("seed_file", "assay2_file")]))) { h <- utils::read.delim(f, check.names = FALSE)
    if ("Run" %in% names(h)) for (s in lost) { i <- which(h$Run == s); say("rows of %s: %d", s, length(i)); for (q in c("Precursor.Quantity", "Precursor.Normalised")) h[[q]][i] <- round(2^stats::runif(length(i), 10, 24), 1) }
    else for (s in intersect(lost, names(h))) { say("column %s", s); h[[s]] <- round(2^stats::runif(nrow(h), 10, 24), 1) }
    put(h, f) } }
root <- tempfile("p"); dir.create(root); case <- paste0("AUDF-", lane_id)
d <- e2e_new_app_driver(case_id = case, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L, width = 1500L, height = 1000L)
js <- function(code) d$get_js(code); id <- function(s, x) e2e_input_id(omic, s, x)
idle <- function(s = 3) { try(e2e_wait_for_idle(d, timeout = T)); Sys.sleep(s); try(e2e_wait_for_idle(d, timeout = T)) }
q <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)
shot <- function(name, el = NULL) { if (!is.null(el)) js(sprintf("(function(){var e=document.getElementById(%s); if(e) e.scrollIntoView({block:'center'})})()", q(el))); Sys.sleep(1.5)
  try(d$get_screenshot(file.path(out, paste0(name, ".png")), selector = "viewport")) }
alts <- function(tag) { x <- js("JSON.stringify([...document.querySelectorAll('.shiny-plot-output, .shiny-image-output')].filter(e=>e.getClientRects().length).map(e=>{var i=e.querySelector('img');return e.id.replace(/^.*_workflow-/,'')+' => '+(e.getAttribute('aria-label')||'')+' :: '+(i?i.getAttribute('alt'):'(no img)')}))")
  say("ALT %s | %s", tag, paste(jsonlite::fromJSON(x), collapse = "\n      ")) }
notes <- function() js("[...document.querySelectorAll('.shiny-notification,.modal-body')].map(e=>e.innerText.replace(/\\s+/g,' ')).join(' || ')")
tab <- function(x) { if (prot) x <- c(import = "setup_import", design = "design_matrix", qc = "quality_control", norm = "normalization", de = "differential_expression", enrich = "enrichment_analysis", summary = "session_summary")[[x]]; e2e_switch_workflow_tab(d, omic, x, timeout = T); idle(1) }
press <- function(x) { js(sprintf("var b=document.getElementById(%s); if(b) b.click(); !!b", q(x))); idle(3) }
set <- function(s, x, v) tryCatch(e2e_set_input_and_idle(d, id(s, x), v, timeout = 90000L), error = function(e) say("!! set %s: %s", x, substr(conditionMessage(e), 1, 200)))
step <- function(name, code) tryCatch({ force(code); say("ok %s", name) }, error = function(e) { say("!! %s: %s", name, substr(conditionMessage(e), 1, 500)); shot(paste0("ERR-", name)); say("notes: %s", notes()) })
heads <- function(tag) say("HEADS %s | %s", tag, js("[...document.querySelectorAll('[id*=ruv_stage_heading]')].map(e=>e.id.replace(/^.*ruv_stage_heading_/,'')+'='+e.innerText.replace(/\\n/g,' / ')).join(' ; ')"))
P <- c(proteomics = "prot", lipidomics = "lipid", metabolomics = "metab", transcriptomics = "trx")[[omic]]
step("start", { e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 90000L); e2e_select_omics(d, omic, timeout = 60000L); e2e_complete_project_setup(d, case, root, timeout = 60000L); idle() 
  if (prot) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case)) })
step("import", { tab("import")
  if (trx) { e2e_upload_file(d, id("import", "assay1_file_std"), seed); idle(); e2e_click_testid(d, "trx-import-process", timeout = T) } else {
    e2e_upload_lane_inputs(d, lane); if (limpa) set("import", "dia_route", "DIA_LIMPA"); idle(); e2e_click_process_import(d, omic) }
  e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = T) })
B <- function(x) id("design", paste0("builder-", x)); sb <- function(x, v) e2e_set_input_and_idle(d, B(x), v, timeout = T); cb <- function(x) { e2e_click_input_id(d, B(x), timeout = T); idle(1) }
step("design", { tab("design"); sb("main_tabs", "Factors")
  for (g in new) { sb("new_factor", g); cb("add_factor") }
  sb("main_tabs", "Assign Metadata"); runs <- e2e_selectize_option_values(d, B("selected_runs"), timeout = T)
  for (g in new) { e2e_set_selectize_values(d, B("selected_runs"), e2e_match_available_values(design$sample[design$group == g], runs), timeout = T); e2e_wait_for_input_id(d, B("replicate_start"), timeout = T)
    e2e_set_selectize_values(d, B("factor1_select"), g, timeout = T, multiple = FALSE); cb("assign_metadata") }
  sb("main_tabs", "Contrasts"); idle(4)
  for (p in list(pair, rev(pair))) { for (i in 1:2) e2e_set_selectize_values(d, B(paste0("contrast_group", i)), p[[i]], timeout = T, multiple = FALSE); cb("add_contrast") }
  say("listed: %s", gsub("\\s+", " ", js(sprintf("document.getElementById(%s).innerText", q(B("defined_contrasts_display")))))); shot("design")
  cb("save_results"); e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = T); say("notes: %s", notes()) })
# a hand-written comparison whose name is the reverse of its expression, through the page's own import
named_import <- function() step("named", { src <- dirname(list.files(root, "^design_matrix[.]tab$", recursive = TRUE, full.names = TRUE)[[1L]]); folder <- file.path(root, "handmade"); dir.create(folder)
  file.copy(list.files(src, "^(design_matrix[.]tab|data_cln.*[.]tab|assay_manifest[.]txt|column_mapping[.]json|config[.]ini|manifest[.]json|group_order.*)$", full.names = TRUE), folder)
  writeLines(if (hyphen) c(if (!bare) "contrasts", paste0(if (!bare) "WT_vs_KO=", "groupKO-1-groupWT")) else if (bare) "groupKO-groupWT" else c("contrasts", "WT_vs_KO=groupKO-groupWT"), file.path(folder, "contrast_strings.tab"))
  e2e_click_input_id(d, id("design", "show_import_modal"), timeout = T); dir_input <- id("design", if (prot) "import_dir_text" else "import_dir"); e2e_wait_for_input_id(d, dir_input, timeout = T)
  e2e_set_input_and_idle(d, dir_input, folder, timeout = 60000L); e2e_click_input_id(d, id("design", "confirm_import"), timeout = T); e2e_answer_start_again(d); idle(8)
  say("notes after import: %s", notes()); say("listed after import: %s", gsub("\\s+", " ", js(sprintf("(document.getElementById(%s)||{innerText:'none'}).innerText", q(B("defined_contrasts_display")))))); shot("named-import")
  say("file: %s", paste(readLines(file.path(src, "contrast_strings.tab")), collapse = " ; ")) })
if (named && !late && !pages) named_import()
if (pages) {
  src <- dirname(list.files(root, "^design_matrix[.]tab$", recursive = TRUE, full.names = TRUE)[[1L]])
  sums <- function() { f <- list.files(root, recursive = TRUE, full.names = TRUE); f <- f[!grepl("handmade|designonly", f)]; stats::setNames(tools::md5sum(f), sub(root, "", f, fixed = TRUE)) }
  try_import <- function(tag, folder, lines, only = FALSE) step(tag, {
    if (folder != src) { dir.create(folder, showWarnings = FALSE); file.copy(list.files(src, if (only) "^design_matrix[.]tab$" else "^(design_matrix[.]tab|data_cln.*[.]tab|assay_manifest[.]txt|column_mapping[.]json|config[.]ini|manifest[.]json|group_order.*)$", full.names = TRUE), folder, overwrite = TRUE) }
    writeLines(lines, file.path(folder, "contrast_strings.tab")); js("document.querySelectorAll('.shiny-notification').forEach(e=>e.remove())"); before <- sums()
    e2e_click_input_id(d, id("design", "show_import_modal"), timeout = T); dir_input <- id("design", if (prot) "import_dir_text" else "import_dir"); e2e_wait_for_input_id(d, dir_input, timeout = T)
    e2e_set_input_and_idle(d, dir_input, folder, timeout = 60000L); e2e_click_input_id(d, id("design", "confirm_import"), timeout = T)
    Sys.sleep(2); say("%s | said at 2 s: %s", tag, notes()); e2e_answer_start_again(d); idle(8); say("%s | said after: %s", tag, notes()); shot(paste0("pages-", tag))
    after <- sums(); all <- union(names(before), names(after)); say("%s | files changed: %s", tag, paste(all[!mapply(identical, unname(before[all]), unname(after[all]))], collapse = " ; "))
    say("%s | listed: %s", tag, gsub("\\s+", " ", js(sprintf("(document.getElementById(%s)||{innerText:'none'}).innerText", q(B("defined_contrasts_display"))))))
    say("%s | project file: %s", tag, paste(readLines(file.path(src, "contrast_strings.tab")), collapse = " ; "))
    js("document.querySelectorAll('.shiny-notification').forEach(e=>e.remove())") })
  try_import("refuse-other", file.path(root, "handmade"), c("contrasts", "KO_vs_WT=groupKO-groupMISSING"))
  try_import("only-named", file.path(root, "designonly"), c("contrasts", "WT_vs_KO=groupKO-groupWT"), TRUE)
  try_import("only-refuse", file.path(root, "designonly"), c("contrasts", "KO_vs_WT=groupKO-groupMISSING"), TRUE)
  try_import("refuse-own", src, c("contrasts", "KO_vs_WT=groupKO-groupMISSING"))
  try_import("named-own", src, c("contrasts", "WT_vs_KO=groupKO-groupWT"))
  try(e2e_stop_driver(d)); quit("no", 0)
}
step("qc", { switch(lane_id, prot_dia = e2e_run_prot_dia_qc(d, timeout = T), prot_dia_limpa = e2e_run_prot_dia_limpa_qc(d, timeout = T), lipid_canonical = e2e_run_lipid_qc_finalize(d, timeout = T),
    metab_gc = e2e_run_metab_qc_finalize(d, timeout = T), trx_screen = { tab("qc"); e2e_click_testid(d, "trx-qc-apply-filter", timeout = T); e2e_wait_for_r6_state(d, omic, "trx_expression_filtered", timeout = T); set("qc", "trx_qc_tabs", "Finalize QC"); e2e_click_input_id(d, id("qc", "s4_finalize-finalize_qc"), timeout = T) },
    e2e_run_prot_protein_qc(d, timeout = T)); idle(8); alts("qc last step"); shot("qc-last")
  js("(function(){var e=[...document.querySelectorAll('.shiny-plot-output')].filter(e=>e.getClientRects().length)[0]; if(e) e.scrollIntoView({block:'start'})})()"); shot("qc-last-figure") })
if (late) { tab("design"); named_import() }
step("norm", { tab("norm")
  if (!prot && !trx) { set("norm", "apply_itsd", FALSE); set("norm", "norm_method", "none") }
  say("RUV designs: %s", js(sprintf("[...document.querySelectorAll('input[name=\"%s\"]')].map(e=>e.value+(e.disabled?'(off)':'')+(e.checked?'*':'')).join(' ')", id("norm", "ruv_design"))))
  set("norm", "ruv_design", if (noruv) "none" else "groups_all_features")
  say("k rules: %s", js(sprintf("[...document.querySelectorAll('input[name=\"%s\"]')].map(e=>e.value+(e.disabled?'(off)':'')+(e.checked?'*':'')).join(' ')", id("norm", "ruv_k_rule"))))
  # the bounded separation rule where it is offered (its figure is the canonical correlation plot), else the estimate
  if (lane_id %in% c("prot_dia", "lipid_canonical")) set("norm", "ruv_k_rule", "sweep_bounded")
  e2e_click_testid(d, paste0(P, "-norm-run"), timeout = T); idle(25)
  if (!limpa) try(e2e_wait_for_r6_state(d, omic, "ruv_corrected", timeout = 60000L)); say("notes: %s", notes())
  for (t in js(sprintf("[...document.querySelectorAll('#%s a')].map(e=>e.getAttribute('data-value')).join('@@')", id("norm", "norm_qc_tabs"))) |> strsplit("@@") |> unlist()) { set("norm", "norm_qc_tabs", t); idle(2); alts(paste("norm", t)); shot(paste0("norm-", gsub("\\W+", "_", t))) }
  alts("norm after tabs"); heads("after normalisation"); file.copy(list.files(root, "[.]png$", recursive = TRUE, full.names = TRUE) |> (\(f) f[grepl("_qc|qc_", dirname(f))])(), { dir.create(file.path(out, "qcpng"), showWarnings = FALSE); file.path(out, "qcpng") }) })
step("corr", { set("norm", "norm_qc_tabs", "Correlation Filtering"); if (limpa) { set("norm", "min_pearson_correlation_threshold", 0.3); press(id("norm", "apply_correlation_filter")); if (gone) press(id("norm", "confirm_correlation_loss")); idle(10); alts("before covariates"); press(id("norm", "apply_ruv_covariates")); idle(20) 
    for (t in c("RUV QC")) { set("norm", "norm_qc_tabs", t); alts("limpa covariates") } } else if (gone) { set("norm", "min_pearson_correlation_threshold", 0.6); press(id("norm", "apply_correlation_filter")); press(id("norm", "confirm_correlation_loss")); idle(10); say("filter: %s", notes()) } else if (!trx) press(id("norm", "skip_correlation_filter")); idle(10); set("norm", "norm_qc_tabs", "Correlation Filtering"); alts("final qc"); shot("final-qc", id("norm", "final_qc_plot"))
  for (t in js(sprintf("[...document.querySelectorAll('#%s a')].map(e=>e.getAttribute('data-value')).join('@@')", id("norm", "norm_qc_tabs"))) |> strsplit("@@") |> unlist()) { set("norm", "norm_qc_tabs", t); idle(1); shot(paste0("end-", gsub("\\W+", "_", t))) }; heads("at the end"); if (prot) { set("norm", "norm_qc_tabs", "Post-Normalisation QC"); alts("post norm"); shot("post-norm", id("norm", "post_norm_filtering_summary")) } })
drawn <- function(tag) { dir.create(file.path(out, tag), showWarnings = FALSE); f <- list.files(root, "[.]png$", recursive = TRUE, full.names = TRUE); file.copy(f[grepl("qc", dirname(f)) & !grepl("results_summary", f)], file.path(out, tag), overwrite = TRUE) }
if (!trx) step("reopen", { drawn("qc-after-filter"); press(id("norm", if (prot) "export_filtered_session" else "export_session")); idle(15); say("export: %s", notes())
  js("document.querySelectorAll('.shiny-notification').forEach(e=>e.remove())"); try(e2e_stop_driver(d))
  # a new run of the application, the saved project opened again
  d <- e2e_new_app_driver(case_id = case, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L, width = 1500L, height = 1000L); assign("d", d)
  e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 90000L); e2e_select_omics(d, omic, timeout = 60000L); e2e_complete_project_setup(d, case, root, timeout = 60000L); idle(5); say("project: %s", notes()); shot("re-start")
  js("(function(){var b=[...document.querySelectorAll('.modal button')].find(e=>/existing|reuse|keep|open|continue/i.test(e.innerText)); if(b) b.click(); return !!b})()"); idle(5)
  tab("de"); press(id("da", "load_filtered_session")); idle(15); say("reopened: %s", notes()); tab("norm")
  for (t in js(sprintf("[...document.querySelectorAll('#%s a')].map(e=>e.getAttribute('data-value')).join('@@')", id("norm", "norm_qc_tabs"))) |> strsplit("@@") |> unlist()) { set("norm", "norm_qc_tabs", t); idle(1); shot(paste0("re-", gsub("\\W+", "_", t))) }; heads("reopened") })
D <- function(x) id("da", x); opts <- function(x) unlist(strsplit(js(sprintf("(function(){var e=document.getElementById(%s); if(!e) return ''; var s=e.selectize; return s?Object.keys(s.options).join('@@'):[...e.options].map(o=>o.value).join('@@')})()", q(D(x)))) %||% "", "@@"))
step("da", { tab("de"); if (trx) e2e_click_testid(d, "trx-da-run", timeout = T) else e2e_click_da_run(d, omic, timeout = T); idle(15); if (prot) press(D("acknowledge_qvalue_warning"))
  e2e_wait_for_step_status(d, omic, if (prot) "differential_expression" else "differential_analysis", "complete", timeout = 600000L); idle(5); say("notes: %s", notes()); say("contrasts offered: %s", paste(opts("volcano_contrast"), collapse = " ; ")) })
glimma <- function() { x <- js("(function(){var r=[];document.querySelectorAll('iframe').forEach(function(f){try{if(f.getClientRects().length){var t=[...f.contentDocument.querySelectorAll('text, .role-title text')].map(e=>e.textContent).filter(t=>/Volcano|compared|_vs_/.test(t));r.push((f.getAttribute('title')||'')+' >> '+t.join(' | '))}}catch(e){r.push('x '+e)}});document.querySelectorAll('.shiny-html-output text').forEach(function(t){if(/Volcano|compared|_vs_/.test(t.textContent))r.push('page: '+t.textContent)});return r.join(' ## ')})()"); say("GLIMMA %s", x) }
step("volcano", { set("da", "da_results_tabs", "Volcano Plot"); n <- 0
  for (k in opts("volcano_contrast")) { n <- n + 1; set("da", "volcano_contrast", k); set("da", "volcano_interactive", FALSE); idle(4); say("chosen %s", k); alts(paste("volcano", k)); shot(paste0("volcano-", n))
    set("da", "volcano_interactive", TRUE); idle(8); glimma(); shot(paste0("glimma-", n)) } })
if (!trx) step("heatmap", { set("da", "da_results_tabs", "Heatmap"); n <- 0; for (k in opts("heatmap_contrast")) { n <- n + 1; set("da", "heatmap_contrast", k); idle(8); alts(paste("heatmap", k)); shot(paste0("heatmap-", n), D("heatmap_plot")); press(D("save_heatmap")); say("notes: %s", notes()) } })
if (lane_id == "prot_dia") step("enrich", { n <- 0; for (k in if (named) opts("volcano_contrast") else c(paste0(new[1], "_vs_", new[2]), paste0(new[2], "_vs_", new[1]))) { n <- n + 1; e2e_run_prot_enrichment_backend(d, "gprofiler2", organism_taxid = "9606", expected_contrast = k, timeout = T); idle(8)
    say("enrich %s | plot title: %s", k, js(sprintf("[...document.querySelectorAll('[id=\"%s\"] .gtitle')].map(e=>e.textContent).join(' | ')", id("enrich", "gprofiler_plot")))); shot(paste0("enrich-", n), id("enrich", "gprofiler_plot")) } })
step("summary", { tab("summary"); set("summary", "experiment_label", case)
  for (a in c("save-args", "copy-publication", "generate-report")) { js("document.querySelectorAll('.shiny-notification').forEach(e=>e.remove())"); e2e_click_testid(d, paste0(P, "-summary-", a), timeout = T); idle(12); say("%s: %s | %s", a, notes(), js(sprintf("(document.getElementById(%s)||{}).innerText", q(id("summary", "copy_status"))))) }
  e2e_wait_for_selector(d, paste0(P, "-summary-download-report"), timeout = T)
  r <- e2e_get_download(d, id("summary", "download_report"), artifact_dir = out, filename = "report.docx"); say("report %d bytes", file.size(r)) })
try(e2e_stop_driver(d))
for (f in list.files(root, "[.]html$", recursive = TRUE, full.names = TRUE)) if (grepl("Interactive_Volcano", f) && !grepl("results_summary", f)) { dir.create(file.path(out, "html"), showWarnings = FALSE); file.copy(f, file.path(out, "html")) }
# what is on disk: names, md5, the saved figures and the result tables
file.copy(list.files(root, "[.]png$", recursive = TRUE, full.names = TRUE) |> (\(f) f[grepl("qc", dirname(f)) & !grepl("results_summary", f)])(), file.path(out, "qcpng"), overwrite = TRUE)
files <- list.files(root, recursive = TRUE, full.names = TRUE)
rel <- sub(paste0(root, "/"), "", files, fixed = TRUE); writeLines(paste(rel, file.size(files)), file.path(out, "files.txt"))
for (i in grep("(Volcano_Plots|Heatmap|NumSig|num_sig|pval|p_value|Enrichment|athway|filter|progress|proteins_total|peptides_total).*[.](png|pdf)$", rel)) if (!grepl("multischolar|results_summary", rel[i]) && file.size(files[i]) < 5e6) { t <- file.path(out, "saved", rel[i]); dir.create(dirname(t), recursive = TRUE, showWarnings = FALSE); file.copy(files[i], t) }
for (i in grep("(_long|long_annot|num_sig).*[.](tsv|tab|csv)$|contrast.*tab$", rel)) { t <- file.path(out, "tables", basename(rel[i])); dir.create(dirname(t), showWarnings = FALSE); file.copy(files[i], t) }
}), env)
