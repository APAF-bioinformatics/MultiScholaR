# Audit journeys of Home and the setup window. Each part prints what the page says ("AUD ...") and never judges it.
library(testthat)
audOut <- function() Sys.getenv("AUDIT_HOME_OUT")
say <- function(what, value) message("AUD ", what, " => ", paste(value, collapse = " | "))
aud <- function(name, width = 1366L, height = 768L) {
    d <- e2e_new_app_driver(case_id = name, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = width, height = height)
    e2e_wait_for_selector(d, "tile-proteomics", timeout = 90000L)
    Sys.sleep(2)
    d
}
js <- function(d, code) d$get_js(code)
shot <- function(d, name) writeBin(jsonlite::base64_dec(d$get_chromote_session()$Page$captureScreenshot()$data),
    file.path(audOut(), paste0(name, ".png")))
txt <- function(d, sel) as.character(js(d, sprintf(paste0("Array.from(document.querySelectorAll('%s'))",
    ".filter(function(e){return e.offsetParent!==null;}).map(function(e){return e.innerText.replace(/\\s+/g,' ');}).join(' ## ')"), sel)))
click <- function(d, id) d$run_js(sprintf("document.getElementById('%s').click();", id))
until <- function(d, code, s = 60) { t0 <- Sys.time()
    while (!isTRUE(tryCatch(js(d, code), error = function(e) FALSE)) && difftime(Sys.time(), t0, units = "secs") < s) Sys.sleep(0.2)
    isTRUE(tryCatch(js(d, code), error = function(e) FALSE)) }
type <- function(d, id, value) {
    d$run_js(sprintf("var e=document.getElementById('%s');e.focus();e.select();", id))
    d$get_chromote_session()$Input$insertText(text = value)
}
# a real mouse press on a button, `hold` seconds between down and up
press <- function(d, id, hold = 0.08) {
    at <- js(d, sprintf("(function(){var r=document.getElementById('%s').getBoundingClientRect();return [r.left+r.width/2,r.top+r.height/2];})()", id))
    i <- d$get_chromote_session()$Input
    i$dispatchMouseEvent(type = "mouseMoved", x = at[[1]], y = at[[2]])
    i$dispatchMouseEvent(type = "mousePressed", x = at[[1]], y = at[[2]], button = "left", clickCount = 1L)
    Sys.sleep(hold)
    i$dispatchMouseEvent(type = "mouseReleased", x = at[[1]], y = at[[2]], button = "left", clickCount = 1L)
}
project <- function(root, name) {
    dir.create(file.path(root, name, "results"), recursive = TRUE)
    dir.create(file.path(root, name, "scripts", "proteomics"), recursive = TRUE)
    writeLines(name, file.path(root, name, "scripts", "proteomics", "mine.txt"))
}
menu <- function(d) txt(d, "#dynamic_menu a")

test_that("A. unticking an omic of the open project: menu against Home's next line", {
    root <- withr::local_tempdir(); d <- aud("aud-a"); on.exit(e2e_stop_driver(d))
    click(d, "proteomics_box"); click(d, "lipidomics_box"); Sys.sleep(1)
    click(d, "start_analysis"); until(d, "!!document.getElementById('experiment_label')"); Sys.sleep(1)
    type(d, "experiment_label", "first"); type(d, "project_dir", root); Sys.sleep(1)
    click(d, "confirm_setup"); until(d, "!!document.querySelector('#dynamic_menu a[data-value=lipidomics_tab]')", 120); Sys.sleep(6)
    d$run_js("document.querySelector('.sidebar-menu a[data-value=home]').click(); window.scrollTo(0,0);"); Sys.sleep(2)
    say("A open: page top", txt(d, "#shiny-tab-home > .row:first-child"))
    say("A open: menu", menu(d))
    click(d, "lipidomics_box"); Sys.sleep(3)
    say("A lipid unticked: menu", menu(d)); say("A lipid unticked: next", txt(d, "#home_next .omic-next"))
    shot(d, "A-unticked-one")
    click(d, "proteomics_box"); Sys.sleep(3)
    if (isTRUE(js(d, "document.getElementById('integration_box').classList.contains('selected')"))) { click(d, "integration_box"); Sys.sleep(3) }
    say("A all unticked: menu", menu(d)); say("A all unticked: next", txt(d, "#home_next .omic-next"))
    say("A all unticked: bar", txt(d, "#shiny-tab-home .omic-bar"))
    shot(d, "A-unticked-all")
    # after the project is open the intro still says to choose and press Start Analysis: what the press does
    click(d, "start_analysis"); Sys.sleep(2); say("A Start Analysis pressed", txt(d, ".modal-content")); shot(d, "A-start-while-open")
    expect_true(TRUE)
})

test_that("B. earlier-project window: a changed folder and a quick Continue", {
    root <- normalizePath(withr::local_tempdir()); project(root, "alpha"); project(root, "beta"); dir.create(file.path(root, "none"))
    d <- aud("aud-b"); on.exit(e2e_stop_driver(d))
    click(d, "proteomics_box"); Sys.sleep(1)
    open <- function() { click(d, "use_earlier_project"); until(d, "!!document.getElementById('browse_earlier_typed')"); Sys.sleep(1.5) }
    for (hold in c(0, 0.08, 0.2)) {
        open(); type(d, "browse_earlier_typed", file.path(root, "alpha")); press(d, "confirm_setup", hold); Sys.sleep(3)
        say(paste("B first folder, quick, hold", hold), txt(d, ".modal-content"))
        d$run_js("var c=document.querySelector('#cancel_reuse')||document.querySelector('.modal-footer [data-dismiss]');c.click();"); Sys.sleep(1.5)
        d$run_js("var c=document.querySelector('.modal-footer [data-dismiss]');if(c)c.click();"); Sys.sleep(1.5)
        for (second in c("beta", "none")) {
            open(); type(d, "browse_earlier_typed", file.path(root, "alpha")); Sys.sleep(2)
            type(d, "browse_earlier_typed", file.path(root, second)); press(d, "confirm_setup", hold); Sys.sleep(3)
            say(paste("B alpha then", second, "quick, hold", hold), txt(d, ".modal-content"))
            shot(d, paste0("B-", second, "-", hold))
            d$run_js("var c=document.querySelector('#cancel_reuse')||document.querySelector('.modal-footer [data-dismiss]');c.click();"); Sys.sleep(1.5)
            d$run_js("var c=document.querySelector('.modal-footer [data-dismiss]');if(c)c.click();"); Sys.sleep(1.5)
        }
    }
    expect_true(TRUE)
})

test_that("C. setup window: empty boxes, a folder that is no project, a read-only folder, Overwrite then Cancel", {
    root <- normalizePath(withr::local_tempdir()); project(root, "alpha"); dir.create(file.path(root, "photos")); writeLines("x", file.path(root, "photos", "x.txt"))
    shut <- file.path(root, "shut"); dir.create(shut)
    d <- aud("aud-c"); on.exit(e2e_stop_driver(d))
    click(d, "proteomics_box"); Sys.sleep(1); click(d, "start_analysis")
    until(d, "!!document.getElementById('experiment_label')"); Sys.sleep(1.5)
    say("C focus in", js(d, "document.activeElement.id+' '+document.activeElement.className"))
    ok <- file.path(root, "alpha")
    d$set_inputs(experiment_label = "", project_dir = root, wait_ = FALSE); Sys.sleep(1); click(d, "confirm_setup"); Sys.sleep(2)
    say("C empty label", txt(d, ".modal-content")); say("C empty label notes", txt(d, ".shiny-notification")); shot(d, "C-empty-label")
    d$set_inputs(experiment_label = "new", project_dir = "", wait_ = FALSE); Sys.sleep(1); click(d, "confirm_setup"); Sys.sleep(2)
    say("C empty folder", txt(d, ".modal-content")); say("C empty folder notes", txt(d, ".shiny-notification"))
    d$set_inputs(experiment_label = "a/b", project_dir = root, wait_ = FALSE); Sys.sleep(1); click(d, "confirm_setup"); Sys.sleep(2)
    say("C bad label", txt(d, ".modal-content")); shot(d, "C-bad-label")
    d$set_inputs(experiment_label = "good", wait_ = FALSE); Sys.sleep(1.5); say("C label repaired", txt(d, ".modal-content"))
    Sys.chmod(shut, "0555"); d$set_inputs(project_dir = shut, wait_ = FALSE); Sys.sleep(1.5); say("C read-only, before", txt(d, "#project_path_preview"))
    click(d, "confirm_setup"); Sys.sleep(4); say("C read-only", txt(d, ".modal-content")); Sys.chmod(shut, "0755")
    d$set_inputs(experiment_label = "photos", project_dir = root, wait_ = FALSE); Sys.sleep(1.5)
    say("C other folder, before", txt(d, ".modal-content")); click(d, "confirm_setup"); Sys.sleep(3); say("C other folder, after", txt(d, ".modal-content"))
    shot(d, "C-not-a-project"); click(d, "cancel_reuse"); Sys.sleep(2)
    d$set_inputs(experiment_label = "alpha", project_dir = root, wait_ = FALSE); Sys.sleep(1.5); click(d, "confirm_setup"); Sys.sleep(3)
    files <- function() { f <- list.files(ok, recursive = TRUE, full.names = TRUE); paste(basename(f), tools::md5sum(f)) }
    before <- files(); click(d, "overwrite_project"); Sys.sleep(2); say("C overwrite asks", txt(d, ".modal-content")); shot(d, "C-overwrite")
    d$run_js("document.querySelector('.modal-footer [data-dismiss]').click();"); Sys.sleep(2)
    expect_identical(files(), before); say("C after Cancel: bar", txt(d, "#shiny-tab-home .omic-bar"))
})

test_that("D. zoom 200 %, and contrast in both themes with each window open", {
    root <- normalizePath(withr::local_tempdir()); project(root, "alpha")
    contrast <- "(function(){function rgb(s){var m=s.match(/[0-9.]+/g);return m?m.map(Number):[0,0,0,0];}
      function lum(c){var v=c.slice(0,3).map(function(x){x/=255;return x<=0.03928?x/12.92:Math.pow((x+0.055)/1.055,2.4);});return 0.2126*v[0]+0.7152*v[1]+0.0722*v[2];}
      function behind(e){for(;e;e=e.parentElement){var s=getComputedStyle(e);if(s.backgroundImage!=='none')return null;var c=rgb(s.backgroundColor);if(c.length<4||c[3]>0.5)return c;}return [255,255,255];}
      var bad=[];document.querySelectorAll('body *').forEach(function(e){var own=Array.from(e.childNodes).filter(function(n){return n.nodeType===3&&n.textContent.trim();});
      if(e.tagName==='INPUT'&&e.value&&e.type==='text')own=[{textContent:e.value}];
      if(!own.length||e.offsetParent===null||e.closest('.msr-visually-hidden,script,style'))return;var s=getComputedStyle(e),b=behind(e);if(!b||s.visibility!=='visible')return;
      var x=lum(rgb(s.color)),y=lum(b),r=(Math.max(x,y)+0.05)/(Math.min(x,y)+0.05);var big=parseFloat(s.fontSize)>=24;
      if(r<(big?3:4.5))bad.push(r.toFixed(2)+' '+e.tagName+'#'+e.id+'.'+e.className+' '+own[0].textContent.trim().slice(0,40));});return bad.slice(0,12).join(' ; ');})()"
    d <- aud("aud-d"); on.exit(e2e_stop_driver(d))
    size <- function(w, h, k) d$get_chromote_session()$Emulation$setDeviceMetricsOverride(width = w, height = h, deviceScaleFactor = k, mobile = FALSE)
    look <- function(name) {
        for (dark in c(FALSE, TRUE)) { d$run_js(sprintf("document.body.classList.toggle('dark-mode',%s)", tolower(dark))); Sys.sleep(1)
            say(paste("D contrast", name, if (dark) "dark" else "light"), js(d, contrast)); shot(d, paste0("D-", name, if (dark) "-dark" else "-light")) }
        size(683L, 384L, 2); Sys.sleep(1.5)
        say(paste("D zoom", name), js(d, paste0("(function(){var e=document.querySelector('.modal-content')||document.getElementById('shiny-tab-home');var r=e.getBoundingClientRect();",
          "var c=document.getElementById('confirm_setup')||document.getElementById('start_analysis');c.scrollIntoView({block:'nearest'});var q=c.getBoundingClientRect();",
          "return 'width '+Math.round(r.left)+'-'+Math.round(r.right)+' of '+document.documentElement.clientWidth+'; button in view after scroll '+(q.top>=0&&q.bottom<=innerHeight&&q.right<=innerWidth);})()")))
        shot(d, paste0("D-", name, "-zoom200")); size(1366L, 768L, 1); Sys.sleep(1)
    }
    look("home"); click(d, "proteomics_box"); Sys.sleep(1); click(d, "start_analysis"); until(d, "!!document.getElementById('experiment_label')"); Sys.sleep(1)
    d$set_inputs(project_dir = file.path(root, "nowhere"), wait_ = FALSE); Sys.sleep(1); click(d, "confirm_setup"); Sys.sleep(2); look("setup-refused")
    d$run_js("document.querySelector('.modal-footer [data-dismiss]').click();"); Sys.sleep(1.5)
    click(d, "use_earlier_project"); until(d, "!!document.getElementById('browse_earlier_typed')"); Sys.sleep(1)
    d$set_inputs(browse_earlier_typed = file.path(root, "alpha"), wait_ = FALSE); Sys.sleep(2); look("earlier-found")
    click(d, "confirm_setup"); until(d, "!!document.getElementById('reuse_project')"); Sys.sleep(1)
    say("D exists: focus and Tab stops", js(d, "Array.from(document.querySelectorAll('.modal button')).map(function(b){return b.textContent.trim();}).join(', ')"))
    click(d, "reuse_project"); until(d, "!!document.querySelector('#dynamic_menu a[data-value=proteomics_tab]')", 120); Sys.sleep(6)
    d$run_js("document.querySelector('.sidebar-menu a[data-value=home]').click(); window.scrollTo(0,0);"); Sys.sleep(2); look("project-open")
    d$run_js("document.getElementById('log-terminal-header').focus();")
    i <- d$get_chromote_session()$Input
    i$dispatchKeyEvent(type = "keyDown", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L, text = "\r"); i$dispatchKeyEvent(type = "keyUp", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L)
    Sys.sleep(2); say("D log opened by Enter", js(d, paste0("document.getElementById('log-terminal-header').getAttribute('aria-expanded')+' shown '+(document.getElementById('log_terminal_content').offsetParent!==null)",
      "+' box '+JSON.stringify(document.getElementById('log-terminal-wrapper').getBoundingClientRect())+' scroll '+document.getElementById('log-content-wrapper').scrollHeight+'/'+document.getElementById('log-content-wrapper').clientHeight")))
    look("log-open"); expect_true(TRUE)
})

test_that("E. an earlier project reopened, a file imported and a design saved: is anything asked before files are replaced", {
    root <- normalizePath(withr::local_tempdir()); lane <- read_e2e_manifest()[["lipid_canonical"]]; label <- "study"
    base <- file.path(root, label)
    watch <- function(d) d$run_js(paste0("window.__seen=[];new MutationObserver(function(){document.querySelectorAll('.shiny-notification,.modal-content').forEach(function(e){",
        "var t=e.innerText.trim().replace(/\\s+/g,' ');if(t&&window.__seen.indexOf(t)<0)window.__seen.push(t);});}).observe(document.body,{childList:true,subtree:true,characterData:true});"))
    work <- function(d, lane) {
        e2e_wait_for_selector(d, "lipid-tab-import", timeout = 90000L); watch(d); e2e_upload_lane_inputs(d, lane)
        e2e_click_process_import(d, "lipidomics"); Sys.sleep(5); shot(d, paste0("E-import-pressed-", lane$assays[[1]]))
        say(paste("E window after Process,", lane$assays[[1]]), txt(d, ".modal-content"))
        e2e_wait_for_step_status(d, "lipidomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_lipid_design_from_manifest(d, lane, timeout = 180000L)
        e2e_wait_for_step_status(d, "lipidomics", "design_matrix", "complete", timeout = 180000L); Sys.sleep(5)
        say(paste("E all messages and windows,", lane$assays[[1]]), js(d, "window.__seen.join(' ## ')"))
    }
    hashes <- function() { f <- list.files(base, recursive = TRUE); stats::setNames(unname(tools::md5sum(file.path(base, f))), f) }
    d <- aud("aud-e1", 1440L, 1100L); click(d, "lipidomics_box"); Sys.sleep(1); e2e_complete_project_setup(d, label, root, timeout = 60000L)
    work(d, lane); e2e_stop_driver(d); before <- hashes(); say("E files of the first session", names(before))
    d <- aud("aud-e2", 1440L, 1100L); on.exit(e2e_stop_driver(d)); click(d, "lipidomics_box"); Sys.sleep(1)
    click(d, "use_earlier_project"); until(d, "!!document.getElementById('browse_earlier_typed')"); Sys.sleep(1.5)
    d$set_inputs(browse_earlier_typed = base, wait_ = FALSE); Sys.sleep(2); click(d, "confirm_setup"); until(d, "!!document.getElementById('reuse_project')"); Sys.sleep(1)
    say("E question", txt(d, ".modal-content")); click(d, "reuse_project"); Sys.sleep(8)
    now <- hashes(); say("E changed by Use Existing Project alone", names(before)[!(names(before) %in% names(now)) | now[names(before)] != before])
    say("E note on the page", txt(d, "#reopen_note_lipidomics"))
    lane$assays[[1]] <- "Second_Pos"; work(d, lane); after <- hashes()
    gone <- names(before)[!names(before) %in% names(after)]; same <- intersect(names(before), names(after))
    say("E removed files", gone); say("E replaced files", same[before[same] != after[same]]); expect_true(TRUE)
})
