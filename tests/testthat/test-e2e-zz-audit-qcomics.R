# Audit only: the running, refused, failed, reverted and re-imported states of the Quality control page of lipids and
# RNA in a browser, at several widths, with the keyboard. Writes text and pictures. Synthetic fixtures only.
library(testthat)
aqDir <- function() Sys.getenv("MULTISCHOLAR_AUDIT_DIR")
aqNote <- function(...) { line <- paste0(...); message("AQ ", line); cat(line, "\n", sep = "", file = file.path(aqDir(), "audit.txt"), append = TRUE) }
aqTry <- function(what, code) tryCatch(code, error = function(e) aqNote("SCRIPT ", what, ": ", substr(conditionMessage(e), 1, 400)))
aqState <- paste0("(function(){var v=function(e){return e.offsetParent!==null;};var t=function(e){return e.innerText.replace(/\\s+/g,' ').trim();};",
    "var f=function(s){return Array.from(document.querySelectorAll(s)).filter(v).map(t).join(' ## ');};",
    "var bar=Array.from(document.querySelectorAll('.omic-bar')).filter(v)[0];",
    "var btn=bar?Array.from(bar.querySelectorAll('button')).map(function(b){return b.innerText.trim()+(b.disabled?' [off]':'')+(getComputedStyle(b).fontWeight>=600?' [filled]':'');}).join(', '):'no bar';",
    "return 'NEXT: '+f('.omic-next')+' | STEPS: '+f('.omic-substeps ul.nav > li')+' | BUTTONS: '+btn+' | STATUS: '+f('.omic-bar .omic-status')+' | CARD: '+f('.omic-card').slice(0,420);})()")
aqSay <- function(driver, name) aqNote("STATE ", name, " :: ", as.character(driver$get_js(aqState)))
aqShot <- function(driver, name, wait = 4) {
    Sys.sleep(wait)
    aqSay(driver, name)
    driver$get_screenshot(file.path(aqDir(), paste0(name, ".png")), selector = "viewport")
}
aqWatch <- function(driver) driver$run_js(paste0("window.__aq=[];window.__aq0=performance.now();var last='';if(window.__aqo)window.__aqo.disconnect();",
    "var snap=function(){var s=", aqState, ";if(s!==last){last=s;window.__aq.push(Math.round(performance.now()-window.__aq0)+' ms '+s);}};",
    "window.__aqo=new MutationObserver(snap);window.__aqo.observe(document.body,{childList:true,subtree:true,characterData:true,attributes:true,attributeFilter:['disabled','class']});snap();"))
aqSeen <- function(driver, name) for (s in unlist(driver$get_js("window.__aq"))) aqNote("SEEN ", name, " ", s)
aqClick <- function(driver, id) driver$run_js(sprintf("document.getElementById('%s').click();", id))
aqWide <- function(driver, width, height = 768L, scale = 1) driver$get_chromote_session()$Emulation$setDeviceMetricsOverride(width = width,
    height = height, deviceScaleFactor = scale, mobile = FALSE)
aqWidths <- function(driver, name) {
    for (w in list(c(1366, 768, 1), c(1280, 720, 1), c(1024, 768, 1), c(683, 384, 2))) {
        aqWide(driver, w[1], w[2], w[3]); driver$run_js("window.scrollTo(0,0)")
        aqShot(driver, sprintf("%s-w%d", name, w[1]), 2)
        aqNote("WIDTH ", name, " ", w[1], " :: ", as.character(driver$get_js(paste0("(function(){var d=document.documentElement;",
            "var bar=Array.from(document.querySelectorAll('.omic-bar')).filter(function(e){return e.offsetParent!==null;})[0];var r=bar?bar.getBoundingClientRect():{};",
            "var tabs=Array.from(document.querySelectorAll('.omic-substeps ul.nav > li > a')).filter(function(e){return e.offsetParent!==null;}).map(function(a){var q=a.getBoundingClientRect();return Math.round(q.left)+'-'+Math.round(q.right)+'@'+Math.round(q.top)+(a.scrollWidth>a.clientWidth+1?' cut':'');}).join(' ');",
            "return 'page '+d.scrollWidth+' of '+d.clientWidth+'; bar '+[r.top,r.bottom,r.left,r.right].map(Math.round).join(' ')+' of '+innerHeight+'; tabs '+tabs;})()"))))
    }
    aqWide(driver, 1366L); driver$run_js("window.scrollTo(0,0)"); Sys.sleep(1)
}
aqTab <- function(driver, key = "Tab", code = 9L, text = NULL, n = 1L) {
    input <- driver$get_chromote_session()$Input
    for (i in seq_len(n)) {
        if (is.null(text)) input$dispatchKeyEvent(type = "rawKeyDown", key = key, code = key, windowsVirtualKeyCode = code) else
            input$dispatchKeyEvent(type = "keyDown", key = key, code = key, windowsVirtualKeyCode = code, text = text)
        input$dispatchKeyEvent(type = "keyUp", key = key, code = key, windowsVirtualKeyCode = code)
        Sys.sleep(0.15)
    }
}
aqFocus <- function(driver) as.character(driver$get_js(paste0("(function(){var e=document.activeElement;if(!e||e===document.body)return 'body';var r=e.getBoundingClientRect();",
    "var s=getComputedStyle(e);return e.tagName+' #'+e.id+' \"'+((e.getAttribute('aria-label')||e.innerText||e.value||'')+'').replace(/\\s+/g,' ').slice(0,50)+'\" outline '+s.outlineStyle+' '+s.outlineWidth+' box '+Math.round(r.top)+'-'+Math.round(r.bottom);})()")))
aqNames <- paste0("Array.from(document.querySelectorAll('.tab-pane.active .omic-substeps input, .tab-pane.active .omic-substeps select, .tab-pane.active .omic-substeps button, .tab-pane.active .omic-substeps ul.nav a')).filter(function(e){return e.offsetParent!==null;})",
    ".map(function(e){var l=e.id&&document.querySelector('label[for=\"'+e.id+'\"]');return e.tagName+' '+e.id.replace(/^.*-qc-/,'')+' = '+(e.getAttribute('aria-label')||(e.getAttribute('aria-labelledby')?'(labelledby) '+((document.getElementById(e.getAttribute('aria-labelledby'))||{}).innerText||'MISSING'):'')||(l&&l.innerText)||e.innerText||'NO NAME').replace(/\\s+/g,' ').slice(0,70);}).join(' ## ')")
aqContrast <- function(driver, where) for (dark in c(TRUE, FALSE)) {
    driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(dark))); Sys.sleep(1)
    aqNote("CONTRAST ", where, " ", if (dark) "dark" else "light", " :: ", gsub("\n", " ## ", uxfScanColours(driver, where, if (dark) "dark" else "light")))
}
aqStart <- function(omic, case_id) {
    skip_if(!nzchar(aqDir()), "MULTISCHOLAR_AUDIT_DIR is not set"); skip_if_no_e2e_browser()
    dir.create(aqDir(), showWarnings = FALSE, recursive = TRUE)
    root <- tempfile("audit-"); dir.create(root)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L, width = 1366L, height = 768L)
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    driver
}

test_that("lipids", {
    driver <- aqStart("lipidomics", "audit-qc-lipid"); on.exit(e2e_stop_driver(driver), add = TRUE)
    qc <- function(input) e2e_input_id("lipidomics", "qc", input)
    tabs <- MultiScholaR:::omicQcPageSteps(MultiScholaR:::omicGuiConfig("lipidomics"))
    open <- function(component) { e2e_set_input_and_idle(driver, qc("lipid_qc_tabs"), tabs$title[tabs$component == component], timeout = 120000L); Sys.sleep(2) }
    lane <- read_e2e_manifest()[["lipid_canonical"]]
    folder <- tempfile("files-"); dir.create(folder)
    copy <- function(name) { lines <- readLines(file.path(.e2e_fixture_root(), lane$fixture_dir, name))
        out <- file.path(folder, name); writeLines(c(lines, sub("\t[0-9]+$", "\t7", lines[2:3])), out); out }
    bring <- function() {
        e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
        imp <- function(input) e2e_input_id("lipidomics", "import", input)
        e2e_set_input_and_idle(driver, imp("vendor_format"), lane$import_tool)
        e2e_upload_file(driver, imp("assay1_file_std"), copy(lane$seed_file))
        e2e_upload_file(driver, imp("assay2_file_std"), copy(lane$assay2_file))
        e2e_set_input_and_idle(driver, imp("sanitize_names"), FALSE)
        e2e_click_process_import(driver, "lipidomics")
    }
    bring()
    e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, "lipidomics", "design_matrix", "complete", timeout = 180000L)
    e2e_switch_workflow_tab(driver, "lipidomics", "qc", timeout = 120000L)
    e2e_wait_for_js(driver, sprintf("!!document.getElementById('%s')", qc("intensity-apply_filter")), timeout = 120000L)
    aqTry("widths", { open("omic_qc_intensity"); aqWidths(driver, "lipid-ready") })
    aqTry("names", for (part in tabs$component) { open(part); aqNote("NAMES ", part, " :: ", as.character(driver$get_js(aqNames))) })
    aqTry("refused", { open("omic_qc_intensity"); e2e_set_input(driver, qc("intensity-min_groups"), 9); aqShot(driver, "lipid-refused")
        e2e_set_input(driver, qc("intensity-min_groups"), 1); Sys.sleep(2) })
    aqTry("duplicates", { open("omic_qc_duplicates"); aqShot(driver, "lipid-duplicates-before")
        aqClick(driver, qc("duplicates-detect_duplicates")); aqShot(driver, "lipid-duplicates-found") })
    aqTry("keyboard", {
        open("omic_qc_intensity")
        driver$run_js("window.scrollTo(0,0); document.activeElement.blur(); var h=document.querySelector('.omic-next'); h.setAttribute('tabindex','-1'); h.focus();")
        for (i in 1:28) { aqTab(driver); where <- aqFocus(driver); aqNote("KEY ", i, " ", where); if (grepl("apply_filter", where)) break }
        aqWatch(driver)
        aqTab(driver, "Enter", 13L, "\r")
        Sys.sleep(0.35); driver$get_screenshot(file.path(aqDir(), "lipid-filter-running.png"), selector = "viewport")
        e2e_wait_for_r6_state(driver, "lipidomics", "lipid_intensity_filtered", timeout = 180000L); Sys.sleep(8)
        aqSeen(driver, "filter by Enter")
        aqNote("KEY after the run ", aqFocus(driver))
        aqShot(driver, "lipid-filter-done")
        for (i in 1:12) { aqTab(driver); aqNote("KEY onward ", i, " ", aqFocus(driver)) }
    })
    aqTry("contrast", aqContrast(driver, "filter done"))
    aqTry("resolve", { open("omic_qc_duplicates"); aqWatch(driver)
        driver$run_js(sprintf("document.getElementById('%s').click(); document.getElementById('%s').click();", qc("duplicates-resolve_duplicates"), qc("duplicates-resolve_duplicates")))
        Sys.sleep(0.3); driver$get_screenshot(file.path(aqDir(), "lipid-resolve-running.png"), selector = "viewport")
        Sys.sleep(12); aqSeen(driver, "Resolve pressed twice"); aqShot(driver, "lipid-duplicates-done")
        aqNote("NOTICES ", as.character(driver$get_js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' ## ')"))) })
    aqTry("revert", { aqClick(driver, qc("duplicates-revert_duplicates")); Sys.sleep(3); aqClick(driver, qc("duplicates-revert_duplicates_confirm"))
        aqShot(driver, "lipid-duplicates-reverted-own-tab", 6)
        aqClick(driver, qc("duplicates-revert_duplicates")); Sys.sleep(3); aqClick(driver, qc("duplicates-revert_duplicates_confirm"))
        aqShot(driver, "lipid-duplicates-reverted-the-filter", 6)
        open("omic_qc_intensity"); aqShot(driver, "lipid-filter-reverted-elsewhere") })
    aqTry("samples", { open("omic_qc_samples"); aqClick(driver, qc("samples-check_samples")); Sys.sleep(8)
        e2e_set_selectize_values(driver, qc("samples-samples_to_remove"), c("KO_1", "KO_2", "KO_3")); aqShot(driver, "lipid-samples-whole-group")
        aqClick(driver, qc("samples-remove_samples")); aqShot(driver, "lipid-samples-failed", 8)
        aqClick(driver, qc("samples-check_samples")); aqShot(driver, "lipid-samples-failed-then-check", 8) })
    aqTry("finish", { open("omic_qc_finalize"); aqWatch(driver); aqClick(driver, qc("s4_finalize-finalize_qc")); Sys.sleep(3); aqShot(driver, "lipid-finish-question", 0)
        aqClick(driver, qc("s4_finalize-finalize_without_filter")); Sys.sleep(0.4)
        driver$get_screenshot(file.path(aqDir(), "lipid-finish-running.png"), selector = "viewport")
        e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 180000L); Sys.sleep(5)
        aqSeen(driver, "finish"); aqShot(driver, "lipid-finish-done") })
    aqTry("after the finish", { open("omic_qc_samples"); aqClick(driver, qc("samples-check_samples")); Sys.sleep(6)
        e2e_set_selectize_values(driver, qc("samples-samples_to_remove"), "KO_1"); Sys.sleep(1); aqClick(driver, qc("samples-remove_samples")); Sys.sleep(12)
        aqShot(driver, "lipid-samples-removed"); open("omic_qc_finalize"); aqShot(driver, "lipid-finish-after-a-later-step")
        aqNote("SUMMARY ", as.character(driver$get_js(sprintf("document.getElementById('%s').innerText.replace(/\\s+/g,' ')", qc("s4_finalize-data_summary")))))
        aqClick(driver, qc("s4_finalize-undo_last")); Sys.sleep(3); aqClick(driver, qc("s4_finalize-undo_last_confirm")); aqShot(driver, "lipid-finish-later-step-undone", 6)
        aqNote("PAGE STEPS ", as.character(driver$get_js("Array.from(document.querySelectorAll('ul.omic-steps > li')).filter(function(e){return e.offsetParent!==null;}).map(function(e){return e.innerText.replace(/\\s+/g,' ');}).join(' ## ')"))) })
    aqTry("new import", {
        open("omic_qc_samples"); aqClick(driver, qc("samples-check_samples")); Sys.sleep(6)
        aqClick(driver, qc("samples-revert_samples")); Sys.sleep(3); aqClick(driver, qc("samples-revert_samples_confirm")); Sys.sleep(5)
        aqClick(driver, qc("samples-check_samples")); Sys.sleep(6)
        e2e_set_selectize_values(driver, qc("samples-samples_to_remove"), c("KO_1", "KO_2", "KO_3")); aqClick(driver, qc("samples-remove_samples")); aqShot(driver, "lipid-failed-before-import", 8)
        e2e_switch_workflow_tab(driver, "lipidomics", "import", timeout = 120000L); bring(); e2e_answer_start_again(driver); Sys.sleep(8)
        e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L); Sys.sleep(10)
        e2e_switch_workflow_tab(driver, "lipidomics", "qc", timeout = 120000L); Sys.sleep(5)
        open("omic_qc_samples"); aqShot(driver, "lipid-new-import-samples") })
    expect_true(TRUE)
})

test_that("RNA", {
    skip_if(!nzchar(aqDir()), "MULTISCHOLAR_AUDIT_DIR is not set")
    helpers <- new.env(parent = environment())
    for (expr in parse(testthat::test_path("test-e2e-trx-journey.R"))) if (identical(expr[[1L]], as.name("<-"))) eval(expr, helpers)
    reference <- trxDeclReference("trx_edge_12")
    design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
    lines <- readLines(file.path(reference$dir, "counts.tsv"))
    counts <- file.path(tempfile("counts-"), "counts.tsv"); dir.create(dirname(counts)); writeLines(c(lines, lines[2:4]), counts)
    table <- utils::read.delim(counts, check.names = FALSE)
    totals <- colSums(table[vapply(table, is.numeric, TRUE)])
    driver <- aqStart("transcriptomics", "audit-qc-trx"); on.exit(e2e_stop_driver(driver), add = TRUE)
    aqNote("HAND total reads: ", paste(names(totals), totals, collapse = "; "), " | median ", stats::median(totals), " | rows ", nrow(table))
    qc <- function(input) e2e_input_id("transcriptomics", "qc", input)
    tabs <- MultiScholaR:::omicQcPageSteps(MultiScholaR:::omicGuiConfig("transcriptomics"))
    open <- function(component) { e2e_set_input_and_idle(driver, qc("trx_qc_tabs"), tabs$title[tabs$component == component], timeout = 120000L); Sys.sleep(2) }
    helpers$.e2e_trx_import(driver, counts, 300000L)
    e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = 300000L)
    helpers$.e2e_trx_design(driver, design, 300000L)
    e2e_wait_for_step_status(driver, "transcriptomics", "design_matrix", "complete", timeout = 300000L)
    e2e_switch_workflow_tab(driver, "transcriptomics", "qc", timeout = 120000L); Sys.sleep(5)
    aqTry("opened", { aqShot(driver, "trx-opened"); open("trx_qc_filter"); aqWidths(driver, "trx-ready")
        aqNote("READS ", as.character(driver$get_js(sprintf("document.getElementById('%s').innerText.replace(/\\s+/g,' ')", qc("filter-reads_before"))))) })
    aqTry("found", { open("omic_qc_duplicates"); aqClick(driver, qc("duplicates-detect_duplicates")); aqShot(driver, "trx-duplicates-found", 6)
        aqClick(driver, qc("duplicates-resolve_duplicates")); Sys.sleep(12); aqShot(driver, "trx-duplicates-done") })
    aqTry("filter", { open("trx_qc_filter"); aqShot(driver, "trx-filter-after-resolve")
        aqNote("READS ", as.character(driver$get_js(sprintf("document.getElementById('%s').innerText.replace(/\\s+/g,' ')", qc("filter-reads_before")))))
        aqWatch(driver); aqClick(driver, qc("filter-apply_filter")); Sys.sleep(0.5)
        driver$get_screenshot(file.path(aqDir(), "trx-filter-running.png"), selector = "viewport")
        e2e_wait_for_r6_state(driver, "transcriptomics", "trx_expression_filtered", timeout = 180000L); Sys.sleep(12)
        aqSeen(driver, "RNA filter"); aqShot(driver, "trx-filter-done") })
    aqTry("samples", { open("omic_qc_samples"); aqClick(driver, qc("samples-check_samples")); Sys.sleep(8)
        keep <- design$Run[design$group == "Sera"]; e2e_set_selectize_values(driver, qc("samples-samples_to_remove"), keep[-1]); aqShot(driver, "trx-samples-one-left")
        aqClick(driver, qc("samples-remove_samples")); aqShot(driver, "trx-samples-one-left-pressed", 8) })
    aqTry("contrast", aqContrast(driver, "RNA samples"))
    expect_true(TRUE)
})
