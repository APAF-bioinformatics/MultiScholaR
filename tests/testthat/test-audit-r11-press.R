# Audit probe (synthetic data only): run the normalisation, skip the correlation filter, export; what each press met.
for (e in parse(testthat::test_path("test-e2e-ux-fix-model.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
r11_say <- function(...) cat("\nR11|", format(Sys.time(), "%H:%M:%OS2"), ..., "\n")
r11_lane <- function(lane_id, i) {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; app <- .uxm_start(paste0("R11-", lane_id, i), "proteomics"); d <- app$driver
  n <- function(x) e2e_input_id("proteomics", "norm", x); T <- 240000L; app$lane_id <- lane_id
  e2e_wait_for_selector(d, "prot-tab-setup", timeout = 60000L); e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, "proteomics")
  e2e_wait_for_step_status(d, "proteomics", "setup_import", "complete", timeout = T); .uxm_design(app, lane)
  if (lane_id == "prot_dia") e2e_run_prot_dia_qc(d, timeout = T) else e2e_run_prot_protein_qc(d, timeout = T)
  e2e_wait_for_step_status(d, "proteomics", "quality_control", "complete", timeout = T)
  d$run_js(paste0("window.__log=[];var L=function(k,x){window.__log.push((performance.now()/1000).toFixed(2)+' '+k+' '+x)};",
    "document.addEventListener('click',function(e){var b=e.target.closest('button');if(b)L('click',b.id.replace(/.*-/,'')+' disabled='+b.disabled+' held='+b.classList.contains('msr-pressed')+' busy='+document.documentElement.classList.contains('shiny-busy'))},true);",
    "document.addEventListener('mousedown',function(e){L('mousedown',(e.target.closest('button')||e.target).id.replace(/.*-/,'')+' disabled='+!!(e.target.closest('button')||{}).disabled)},true);",
    "new MutationObserver(function(m){m.forEach(function(r){r.addedNodes.forEach(function(x){if(x.nodeType==1&&x.id&&x.id.indexOf('shiny-notification')==0)L('notice',(x.innerText||'').replace(/\\s+/g,' ').slice(0,160))});if(r.type=='attributes'&&/skip_correlation_filter|export_filtered_session/.test(r.target.id))L('attr',r.target.id.replace(/.*-/,'')+' disabled='+r.target.disabled+' '+(r.target.classList.contains('msr-pressed')?'held':''))})}).observe(document.documentElement,{childList:true,subtree:true,attributes:true,attributeFilter:['disabled','class']});true"))
  err <- tryCatch({ e2e_run_prot_normalization_export(d, timeout = T); e2e_wait_for_idle(d, timeout = T); "" }, error = conditionMessage)
  r11_say(lane_id, i, "at once:", substr(gsub("\\s+", " ", paste(.uxf0(d), collapse = " ")), 1, 500), err); Sys.sleep(40)
  r11_say(lane_id, i, "40 s later:", substr(gsub("\\s+", " ", paste(.uxf0(d), collapse = " ")), 1, 500))
  r11_say(lane_id, i, "log:", paste(unlist(d$get_js("window.__log")), collapse = "\n   "))
  before <- length(unlist(d$get_js("window.__log")))
  e2e_click_input_id(d, n("skip_correlation_filter"), timeout = T); Sys.sleep(12); e2e_click_norm_export(d, "proteomics"); Sys.sleep(20)
  r11_say(lane_id, i, "pressed again:", paste(utils::tail(unlist(d$get_js("window.__log")), -before), collapse = "\n   ")); succeed()
}
.uxf0 <- function(d) d$get_js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' || ')")
for (lane in c("prot_lfq", "prot_tmt", "prot_dia")) for (i in 1:2) test_that(paste("R11", lane, i), r11_lane(lane, i))
