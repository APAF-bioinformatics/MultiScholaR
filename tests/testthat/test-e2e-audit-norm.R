library(testthat)
for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
out <- Sys.getenv("MULTISCHOLAR_SCREENS_DIR")
note <- function(...) { l <- paste0("AUDIT ", ...); message(l); cat(l, "\n", sep = "", file = file.path(out, "audit.txt"), append = TRUE) }
size <- function(d, w, h, scale = 1) d$get_chromote_session()$Emulation$setDeviceMetricsOverride(width = w, height = h, deviceScaleFactor = scale, mobile = FALSE)
shot <- function(d, n) { Sys.sleep(1); f <- d$get_chromote_session()$Page$captureScreenshot(format = "png"); writeBin(jsonlite::base64_dec(f$data), file.path(out, paste0(n, ".png"))) }
dark <- function(d, on) d$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(on)))
state <- function(d, n) note(n, ": ", d$get_js("(function(){var P=Array.from(document.querySelectorAll('.omic-bar')).filter(function(x){return x.getClientRects().length})[0];
 var t=function(e){return e?e.innerText.replace(/\\s+/g,' ').trim():''};
 var steps=Array.from(document.querySelectorAll('.nav a, .omic-steps a, [role=tab]')).filter(function(e){return e.getClientRects().length&&/Normalisation|Quality|Differential/.test(e.innerText)}).map(t).slice(0,6).join(' ; ');
 var fills=Array.from(document.querySelectorAll('.omic-bar button,.omic-next button,.omic-bar a.btn')).filter(function(e){return e.getClientRects().length&&getComputedStyle(e).backgroundColor=='rgb(31, 111, 168)'}).map(t).join(' ; ');
 var c=P&&P.closest('.tab-pane').querySelector('.omic-card');
 var btn=P?Array.from(P.querySelectorAll('button')).filter(function(e){return e.getClientRects().length}).map(function(e){var r=e.getBoundingClientRect();return t(e)+(e.disabled?'[off]':'')+' '+Math.round(r.left)+'-'+Math.round(r.right)+'/'+Math.round(r.bottom)}).join(' ; '):'';
 return 'STEPS '+steps+' || NEXT '+Array.from(document.querySelectorAll('.omic-next')).filter(function(e){return e.getClientRects().length}).map(t).join(' ')+' || FILLED '+fills+' || BTN '+btn+' || BAR '+Array.from(P?P.querySelectorAll('.omic-status'):[]).map(t).join(' ')+' || CARD '+t(c)+' || W '+document.documentElement.scrollWidth+'/'+window.innerWidth})()"))
contrast <- function(d, n) note(n, " contrast: ", d$get_js("(function(){
 var p=function(s){var m=s.match(/[\\d.]+/g).map(Number);return m.length<4?m.concat([1]):m};
 var L=function(c){var f=c.slice(0,3).map(function(v){v/=255;return v<=.03928?v/12.92:Math.pow((v+.055)/1.055,2.4)});return .2126*f[0]+.7152*f[1]+.0722*f[2]};
 var over=function(a,b){return [0,1,2].map(function(i){return a[i]*a[3]+b[i]*(1-a[3])}).concat([1])};
 var bg=function(e){var st=[];while(e){var c=p(getComputedStyle(e).backgroundColor);if(c[3]>0)st.push(c);if(c[3]==1)break;e=e.parentElement}var r=[255,255,255,1];while(st.length)r=over(st.pop(),r);return r};
 var out={};document.querySelectorAll('.tab-pane.active *').forEach(function(e){if(!e.getClientRects().length||e.disabled||e.closest('svg'))return;
 if(!Array.from(e.childNodes).some(function(x){return x.nodeType==3&&x.textContent.trim()}))return;var b=bg(e),c=over(p(getComputedStyle(e).color),b),x=L(b),y=L(c);var r=(Math.max(x,y)+.05)/(Math.min(x,y)+.05);
 if(r<4.5)out[r.toFixed(2)+' '+e.tagName+'.'+e.className+' '+e.textContent.trim().slice(0,40)]=1});return Object.keys(out).slice(0,30).join(' | ')})()"))
key <- function(d, k, code, vk) { s <- d$get_chromote_session(); s$Input$dispatchKeyEvent(type = "keyDown", key = k, code = code, windowsVirtualKeyCode = vk, text = if (k == "Enter") "\r" else NULL); s$Input$dispatchKeyEvent(type = "keyUp", key = k, code = code, windowsVirtualKeyCode = vk) }
focus <- function(d) d$get_js("(function(){var e=document.activeElement;return e.tagName+'#'+e.id+' '+(e.innerText||'').slice(0,50)})()")
sizes <- function(d, n) { for (s in list(c(1366, 768), c(1280, 720), c(1024, 768), c(683, 384))) { size(d, s[1], s[2], if (s[1] == 683) 2 else 1); Sys.sleep(1); state(d, paste0(n, "-", s[1])); shot(d, paste0(n, "-", s[1])) }
 dark(d, TRUE); size(d, 1366, 768); shot(d, paste0(n, "-1366-dark")); contrast(d, paste0(n, " dark")); dark(d, FALSE); contrast(d, paste0(n, " light")) }

test_that("limpa as users have it", {
  skip_if_no_e2e_browser()
  case_id <- "audit-norm-limpa"; lane <- read_e2e_manifest()[["prot_dia_limpa"]]
  root <- tempfile("audit-"); dir.create(root)
  d <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L, width = 1366L, height = 768L)
  on.exit(e2e_stop_driver(d), add = TRUE)
  norm <- function(i) e2e_input_id("proteomics", "norm", i)
  click <- function(i) d$run_js(sprintf("document.getElementById('%s').click()", norm(i)))
  ready <- function(i, t = 900000L) e2e_wait_for_js(d, script = sprintf("(function(){var b=document.getElementById('%s');return !!b&&b.getClientRects().length>0&&!b.disabled})()", norm(i)), timeout = t)
  poll <- function(n, secs) { seen <- ""; for (i in seq_len(secs * 2)) { now <- d$get_js("(function(){var P=Array.from(document.querySelectorAll('.omic-bar')).filter(function(x){return x.getClientRects().length})[0];return P.querySelector('.omic-status').innerText.replace(/\\s+/g,' ')+' // '+Array.from(document.querySelectorAll('.omic-next')).map(function(e){return e.innerText}).join(' ')})()"); if (!identical(now, seen)) { note(n, " +", i / 2, "s ", now); if (grepl("Running", now) && !grepl("Running", seen)) shot(d, paste0(n, "-running")); seen <- now }; Sys.sleep(.5); if (grepl("Step|Done|Not done", now) && i > 6) break } }
  e2e_with_failure_artifacts(d, case_id, {
    e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(d, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(d, case_id, root, timeout = 60000L)
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
    e2e_upload_lane_inputs(d, lane)
    e2e_set_input_and_idle(d, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(d, "proteomics")
    e2e_wait_for_step_status(d, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(d, lane, timeout = 120000L)
    e2e_run_prot_dia_limpa_qc(d, timeout = 180000L)
    e2e_switch_workflow_tab(d, "proteomics", "normalization"); Sys.sleep(5)
    sizes(d, "1-ready")
    e2e_choose_ruv_design(d, "proteomics", "groups_all_features", timeout = 120000L)
    state(d, "1b-design chosen")
    click("run_normalization"); poll("2-run", 600)
    ready("skip_correlation_filter"); Sys.sleep(15); state(d, "3-filter"); sizes(d, "3-filter")
    d$run_js(sprintf("document.getElementById('%s').focus()", norm("skip_correlation_filter")))
    note("focus before: ", focus(d)); key(d, "Enter", "Enter", 13); poll("4-skip", 120); Sys.sleep(8)
    note("focus after skip: ", focus(d)); sizes(d, "4-ruv")
    note("tab order: ", paste(vapply(1:6, function(i) { key(d, "Tab", "Tab", 9); focus(d) }, ""), collapse = " > "))
    click("apply_ruv_covariates"); poll("5-ruv", 300); Sys.sleep(8); sizes(d, "5-done")
    click("export_filtered_session"); Sys.sleep(40); state(d, "6-exported")
    click("run_normalization"); Sys.sleep(60); state(d, "7-run again after export"); shot(d, "7-again")
    d$run_js(sprintf("var x=document.getElementById('%s');x.closest('details').open=true;x.click()", norm("reset_normalization"))); Sys.sleep(15); state(d, "8-reset"); shot(d, "8-reset")
    expect_true(TRUE)
  })
})
