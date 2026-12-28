# Independent audit, in a browser: the proteomics Quality control page. Synthetic fixtures only.
library(testthat)
skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")), "MULTISCHOLAR_SCREENS_DIR is not set")
# the layout author's own start, tab and picture helpers, without his tests
for (e in as.list(parse(testthat::test_path("test-e2e-ux-layout-screens-qcprot.R")))) {
  if (!identical(as.character(e[[1L]])[[1L]], "test_that")) eval(e)
}
qcId <- function(x) e2e_input_id("proteomics", "qc", x)
note <- function(name, ...) screensNote(name, paste0(...))
js <- function(driver, code) paste(as.character(unlist(driver$get_js(sprintf("(function(){%s})()", code)))), collapse = "\n")

contrastJs <- paste0(
  "var lum=function(c){var f=c.slice(0,3).map(function(v){v/=255;return v<=0.03928?v/12.92:Math.pow((v+0.055)/1.055,2.4);});return 0.2126*f[0]+0.7152*f[1]+0.0722*f[2];};",
  "var rgba=function(s){var m=s.match(/[0-9.]+/g);if(!m)return[0,0,0,0];m=m.map(Number);if(m.length<4)m.push(1);return m;};",
  "var back=function(e){var stack=[];while(e){var c=rgba(getComputedStyle(e).backgroundColor);if(c[3]>0){stack.push(c);if(c[3]>=1)break;}e=e.parentElement;}",
  "var b=[255,255,255,1];if(stack.length&&stack[stack.length-1][3]>=1)b=stack.pop();while(stack.length){var c=stack.pop();b=[0,1,2].map(function(i){return c[i]*c[3]+b[i]*(1-c[3]);}).concat(1);}return b;};",
  "var out=[],seen={};document.querySelectorAll('.omic-next, .omic-next *, .omic-substeps .nav *, .omic-substeps .tab-pane.active *').forEach(function(e){",
  "if(e.offsetParent===null)return;var t=Array.from(e.childNodes).filter(function(n){return n.nodeType===3&&n.textContent.trim();}).map(function(n){return n.textContent.trim();}).join(' ');",
  "if(!t&&e.tagName!=='INPUT')return;var r=e.getBoundingClientRect();if(r.width<2||r.height<2)return;var s=getComputedStyle(e);if(s.visibility==='hidden')return;",
  "var op=1,p=e;while(p){op*=parseFloat(getComputedStyle(p).opacity);p=p.parentElement;}",
  "var f=rgba(s.color),b=back(e);f=[0,1,2].map(function(i){return f[i]*f[3]*op+b[i]*(1-f[3]*op);});var a=lum(f),d=lum(b),k=(Math.max(a,d)+0.05)/(Math.min(a,d)+0.05);",
  "if(k<4.5){var off=!!e.closest(':disabled, .disabled');var key=(off?'off ':'')+e.tagName+'.'+e.className+' '+(t||e.value||'').slice(0,50)+' '+k.toFixed(2);if(!seen[key]){seen[key]=1;out.push(key);}}});return out.join(' || ');")

look <- function(driver, name, widths = c(1280L, 1024L)) {
  for (w in widths) {
    driver$set_window_size(width = w, height = 768L, wait = FALSE); Sys.sleep(1.5)
    driver$run_js("window.scrollTo(0,0)")
    Sys.sleep(1)
    screensShoot(driver, sprintf("%s-%d", name, w))
    note(sprintf("%s-%d", name, w), "sideways ", js(driver, "var d=document.documentElement;return d.scrollWidth+' of '+d.clientWidth;"),
      "; cut off: ", js(driver, paste0("return Array.from(document.querySelectorAll('.omic-substeps .nav a, .omic-bar button, .omic-bar span, .omic-next *, .omic-substeps .tab-pane.active .well *'))",
        ".filter(function(e){var r=e.getBoundingClientRect();return e.offsetParent!==null&&r.width>1&&(r.right>document.documentElement.clientWidth+1||r.left<-1);}).map(function(e){return e.tagName+' '+(e.innerText||e.id).slice(0,30);}).slice(0,8).join(' | ');")),
      "; main button: ", js(driver, "var b=Array.from(document.querySelectorAll('.omic-bar .omic-main button')).filter(function(e){return e.offsetParent!==null;})[0];if(!b)return 'none';var r=b.getBoundingClientRect();return [b.innerText,r.top,r.bottom,window.innerHeight].map(function(x){return typeof x==='number'?Math.round(x):x;}).join(' ');"),
      "; bar height ", js(driver, "var b=Array.from(document.querySelectorAll('.omic-bar')).filter(function(e){return e.offsetParent!==null;})[0];return b?Math.round(b.getBoundingClientRect().height):0;"))
  }
  driver$set_window_size(width = 1366L, height = 768L, wait = FALSE); Sys.sleep(1.5)
  for (theme in c("light", "dark")) {
    driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
    Sys.sleep(1)
    note(name, "contrast below 4.5, ", theme, ": ", js(driver, contrastJs))
  }
  driver$run_js("document.body.classList.remove('dark-mode')")
}

watch <- function(driver, name, seconds, until = function() FALSE) {
  start <- Sys.time(); last <- ""
  while (as.numeric(difftime(Sys.time(), start, units = "secs")) < seconds) {
    now <- paste0("bar: ", screensBar(driver), " | busy: ", js(driver, "return document.documentElement.classList.contains('shiny-busy');"),
      " | next: ", js(driver, "var e=document.querySelector('.omic-next');return e?getComputedStyle(e).visibility+' '+e.innerText:'none';"),
      " | card: ", js(driver, "var e=Array.from(document.querySelectorAll('.omic-substeps .omic-card')).filter(function(x){return x.offsetParent!==null;})[0];if(!e)return 'none';var b=getComputedStyle(e,'::before').content;return (b!=='none'?b:'')+' '+e.innerText.slice(0,80);"),
      " | notices: ", js(driver, "return Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText.slice(0,120);}).join(' / ');"),
      " | main off: ", js(driver, "var b=Array.from(document.querySelectorAll('.omic-bar .omic-main button')).filter(function(e){return e.offsetParent!==null;})[0];return b?b.disabled:'none';"))
    now <- gsub("\\s+", " ", now)
    if (!identical(now, last)) note(name, sprintf("%5.1f s ", as.numeric(difftime(Sys.time(), start, units = "secs"))), now)
    last <- now
    if (until()) break
    Sys.sleep(0.2)
  }
}
click <- function(driver, input) driver$run_js(sprintf("document.getElementById('%s').click()", qcId(input)))
section <- function(name, code) tryCatch({ force(code); invisible(TRUE) }, error = function(e) note(name, "STOPPED: ", conditionMessage(e)))
stateIs <- function(driver, state) tryCatch({ e2e_wait_for_r6_state(driver, "proteomics", state, timeout = 180000L); TRUE }, error = function(e) FALSE)

test_that("DIA in process: the question's run, the same refusal twice, widths, contrast, keyboard, lists", {
  screensQcCase("audit-qc-dia", function(driver) {
    set <- function(input, value) e2e_set_input_and_idle(driver, qcId(input), value, timeout = 60000L)
    screensQcStart(driver, "audit-qc-dia", read_e2e_manifest()[["prot_dia"]])
    # 1. the Q-value question
    section("section 1", {
    screensQcTab(driver, "peptide_qc", "Precursor Rollup")
    look(driver, "a1-rollup-ready")
    click(driver, "peptide_qc-rollup-apply_rollup")
    driver$wait_for_js(sprintf("!!document.getElementById('%s')", qcId("peptide_qc-rollup-rollup_without_qvalue")), timeout = 60000L)
    Sys.sleep(1)
    screensShoot(driver, "a2-question")
    note("a2-question", js(driver, "return document.querySelector('.modal').innerText.replace(/\\s+/g,' ');"))
    click(driver, "peptide_qc-rollup-rollup_without_qvalue")
    done <- FALSE
    watch(driver, "a3-question-run", 25)
    screensShoot(driver, "a3-after")
    expect_true(stateIs(driver, "precursor_rollup"))
    # for comparison: the same step's own button
    click(driver, "peptide_qc-rollup-revert_rollup"); Sys.sleep(2)
    click(driver, "peptide_qc-rollup-revert_rollup_confirm"); Sys.sleep(6)
    screensQcTab(driver, "peptide_qc", "Q-Value Filter")
    click(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter")
    watch(driver, "a4-own-button-run", 20)
    expect_true(stateIs(driver, "qvalue_filtered"))
    look(driver, "a5-qvalue-done")
    })
    # 2. the same refusal twice
    section("section 2", {
    screensQcTab(driver, "peptide_qc", "Imputation")
    set("peptide_qc-imputation-proportion_missing_values", 7)
    for (i in 1:2) {
      click(driver, "peptide_qc-imputation-apply_imputation")
      Sys.sleep(6)
      note(paste0("b1-refusal-", i), screensBar(driver), " | notices: ", js(driver, "return Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' / ');"))
      screensShoot(driver, paste0("b1-refusal-", i))
      if (i == 1L) look(driver, "b2-refused")
    }
    set("peptide_qc-imputation-proportion_missing_values", 0.5)
    })
    # 3. the lists
    section("section 3", {
    box <- qcId("peptide_qc-imputation-exclusion_column")
    note("c0-list", "selectize: ", js(driver, sprintf("return !!document.getElementById('%s').selectize;", box)), "; names: ", js(driver, sprintf("var s=document.getElementById('%s').selectize;return s?Object.keys(s.options).join(','):'';", box)))
    driver$run_js(sprintf("window.auditLog=[];window.auditT=Date.now();$(document).on('shiny:inputchanged',function(e){if(e.name.indexOf('exclusion_column')>=0)window.auditLog.push((Date.now()-window.auditT)+':'+e.value);});"))
    shown <- function(name) {
      driver$run_js(sprintf("var s=document.getElementById('%s').selectize; if(s){s.focus();s.open();}", box))
      Sys.sleep(1)
      screensShoot(driver, name)
      note(name, "offered: ", js(driver, sprintf("var s=document.getElementById('%s').selectize;return s?Array.from(s.$dropdown_content[0].querySelectorAll('[data-selectable]')).map(function(e){return e.textContent;}).join(', '):'';", box)),
        "; shown: ", js(driver, sprintf("var s=document.getElementById('%s').selectize;return s?s.$control[0].innerText+' value='+s.getValue():'';", box)))
      driver$run_js(sprintf("var s=document.getElementById('%s').selectize; if(s){s.close();s.blur();}", box))
    }
    shown("c1-none")
    driver$run_js(sprintf("document.getElementById('%s').selectize.setValue('group')", box)); Sys.sleep(4)
    shown("c2-group")
    chrome <- driver$get_chromote_session()
    key <- function(name, code, vk, text = NULL) {
      args <- list(type = "keyDown", key = name, code = code, windowsVirtualKeyCode = vk)
      if (!is.null(text)) args$text <- text
      do.call(chrome$Input$dispatchKeyEvent, args)
      chrome$Input$dispatchKeyEvent(type = "keyUp", key = name, code = code, windowsVirtualKeyCode = vk)
    }
    driver$run_js(sprintf("document.getElementById('%s').selectize.focus()", box)); Sys.sleep(1)
    key("Backspace", "Backspace", 8); Sys.sleep(3)
    shown("c3-after-backspace")
    # two choices close together, and two while R works
    driver$run_js(sprintf("window.auditLog=[];window.auditT=Date.now();var s=document.getElementById('%s').selectize;s.setValue('group');setTimeout(function(){s.setValue('Run');},80);", box))
    Sys.sleep(12)
    note("c4-two-choices", js(driver, "return window.auditLog.length+' changes: '+window.auditLog.slice(0,40).join(' ');"))
    driver$run_js(sprintf("window.auditLog=[];window.auditT=Date.now();document.getElementById('%s').click();var s=document.getElementById('%s').selectize;setTimeout(function(){s.setValue('replicates');},700);setTimeout(function(){s.setValue('group');},1600);",
      qcId("peptide_qc-imputation-apply_imputation"), box))
    Sys.sleep(25)
    note("c5-two-choices-while-running", js(driver, "return window.auditLog.length+' changes: '+window.auditLog.slice(0,60).join(' ')+' | last '+window.auditLog.slice(-4).join(' ');"), " | bar: ", screensBar(driver))
    })
    # 4. keyboard, from the step row
    section("section 4", {
    screensQcTab(driver, "peptide_qc", "Sample Quality")
    look(driver, "d1-sample-ready")
    driver$run_js("document.querySelector('.omic-substeps .nav li.active a').focus()")
    path <- character()
    for (i in 1:30) {
      key("Tab", "Tab", 9)
      Sys.sleep(0.1)
      path <- c(path, js(driver, "var e=document.activeElement,s=getComputedStyle(e);return e.tagName+' '+(e.innerText||e.id||'').replace(/\\s+/g,' ').slice(0,40)+' ['+(s.outlineStyle!=='none'&&parseFloat(s.outlineWidth)>0?'outline':(s.boxShadow!=='none'?'shadow':'NO FOCUS MARK'))+']';"))
    }
    note("d2-keyboard", paste(path, collapse = " > "))
    driver$run_js("document.querySelector('.omic-substeps .tab-pane.active details > summary').focus()")
    key("Enter", "Enter", 13, "\r"); Sys.sleep(1)
    note("d3-fold", "open after Enter: ", js(driver, "return document.querySelector('.omic-substeps .tab-pane.active details').open;"))
    driver$run_js("document.querySelector('.omic-substeps .nav li.active a').focus()")
    key("ArrowRight", "ArrowRight", 39); Sys.sleep(1)
    note("d4-arrow", js(driver, "return document.activeElement.innerText+' | open: '+document.querySelector('.omic-substeps .nav li.active a').innerText;"))
    })
    # 5. the protein filter, and the refusal without Imputation being done is in the author's pictures
    section("section 5", {
    screensQcTab(driver, "protein_qc", "Protein Intensity Filter")
    look(driver, "e1-protein-intensity")
    screensQcTab(driver, "protein_qc", "Accession Cleanup")
    look(driver, "e2-cleanup")
    })
  })
})

test_that("DIA with the worker: running, another tab at once, how long its button stays off", {
  screensQcCase("audit-qc-worker", function(driver) {
    screensQcStart(driver, "audit-qc-worker", read_e2e_manifest()[["prot_dia"]])
    screensQcTab(driver, "peptide_qc", "Q-Value Filter")
    click(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter")
    Sys.sleep(1.5)
    look(driver, "f1-running", widths = 1024L)
    watch(driver, "f2-running", 45)
    expect_true(stateIs(driver, "qvalue_filtered"))
    screensQcTab(driver, "peptide_qc", "Protein Evidence")
    click(driver, "peptide_qc-protein_peptide_filter-apply_protein_peptide_filter")
    Sys.sleep(0.8)
    driver$run_js("Array.from(document.querySelectorAll('.omic-substeps .nav a')).filter(function(e){return e.getAttribute('data-value')==='Precursor Rollup';})[0].click()")
    watch(driver, "f3-other-tab-at-once", 60)
    screensShoot(driver, "f3-other-tab")
  }, open = screensWorkerDriver)
})
