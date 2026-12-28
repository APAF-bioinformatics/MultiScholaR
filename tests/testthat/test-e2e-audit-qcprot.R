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

test_that("the repaired lists, keyboard, widths of the remaining pages", {
  screensQcCase("audit-qc-dia", function(driver) {
    screensQcStart(driver, "audit-qc-dia", read_e2e_manifest()[["prot_dia"]])
    chrome <- driver$get_chromote_session()
    key <- function(name, code, vk, text = NULL) {
      args <- list(type = "keyDown", key = name, code = code, windowsVirtualKeyCode = vk)
      if (!is.null(text)) args$text <- text
      do.call(chrome$Input$dispatchKeyEvent, args)
      chrome$Input$dispatchKeyEvent(type = "keyUp", key = name, code = code, windowsVirtualKeyCode = vk)
    }
    # 3. the lists, plain ones since a1949ea0e
    section("section 3", {
    screensQcTab(driver, "peptide_qc", "Imputation"); Sys.sleep(3)
    box <- qcId("peptide_qc-imputation-exclusion_column")
    driver$run_js("window.auditLog=[];window.auditT=Date.now();$(document).on('shiny:inputchanged',function(e){if(e.name.indexOf('exclusion_column')>=0)window.auditLog.push((Date.now()-window.auditT)+':'+e.value);});")
    shown <- function(name) note(name, js(driver, sprintf("var e=document.getElementById('%s');return 'selectize='+!!e.selectize+' offered: '+Array.from(e.options).map(function(o){return o.text;}).join(', ')+' | shown: '+(e.selectedOptions[0]||{text:'nothing'}).text+' | R has: '+JSON.stringify(Shiny.shinyapp.$inputValues['%s']);", box, box)))
    pick <- function(value, wait = 3) { driver$run_js(sprintf("var e=document.getElementById('%s');e.value='%s';e.dispatchEvent(new Event('change',{bubbles:true}));", box, value)); Sys.sleep(wait) }
    shown("c1-none")
    pick("group"); shown("c2-group"); screensShoot(driver, "c2-group")
    pick(""); shown("c3-none-again")
    driver$run_js("window.auditLog=[];window.auditT=Date.now();"); pick("group", 0.05); pick("Run", 10); shown("c4-two-choices")
    note("c4-two-choices", js(driver, "return window.auditLog.length+' changes: '+window.auditLog.slice(0,40).join(' ');"))
    driver$run_js(sprintf("window.auditLog=[];window.auditT=Date.now();document.getElementById('%s').click();", qcId("peptide_qc-imputation-apply_imputation")))
    Sys.sleep(0.7); pick("replicates", 0.8); pick("group", 15); shown("c5-two-choices-while-running")
    note("c5-two-choices-while-running", js(driver, "return window.auditLog.length+' changes: '+window.auditLog.slice(0,60).join(' ');"), " | bar: ", screensBar(driver))
    pick("")
    for (step in list(c("peptide_qc", "Replicate Filter", "peptide_qc-replicate_filter-replicate_group_column"), c("protein_qc", "Protein Replicate Filter", "protein_qc-replicate_filter-protein_grouping_variable"))) {
      screensQcTab(driver, step[[1]], step[[2]]); Sys.sleep(2); box <- qcId(step[[3]]); shown(paste("c6", step[[2]]))
    }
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

