# The control test (test tooling only). Runs in its own app session, never during the capture journey: it lists every
# button, input, tab, link and download in the live page, operates each, and records what happened.

.uxc <- new.env(parent = emptyenv())
.uxc$records <- list()
.uxc$journey_ops <- list()
.uxc$limit <- 120L          # seconds one operation may keep the app busy before it counts as hung
.uxc$page_seconds <- 420    # seconds for all controls of one page
.uxc$deadline <- Sys.time() + 86400
.uxc$stopped <- character()

uxControlsJs <- r"---(
(function(){
  function vis(el){try{return el.checkVisibility?el.checkVisibility({checkVisibilityCSS:true}):!!el.getClientRects().length;}catch(e){return false;}}
  function txt(el){return el?(el.innerText||el.textContent||'').replace(/\s+/g,' ').trim():'';}
  function label(el){var l='';if(el.id){var x=document.querySelector('label[for="'+(window.CSS?CSS.escape(el.id):el.id)+'"]');if(x)l=txt(x);}
    if(!l){var w=el.closest('label');if(w)l=txt(w);}if(!l){var b=el.closest('.shiny-input-container,.form-group');if(b){var c=b.querySelector('label');if(c)l=txt(c);}}
    return l||el.getAttribute('aria-label')||el.title||el.getAttribute('placeholder')||'';}
  var out=[],seen={},n=0;
  document.querySelectorAll('[data-uxk]').forEach(function(e){e.removeAttribute('data-uxk');});
  function push(el,kind,extra){
    var key=el.id||null; if(kind==='radio'){key=el.name;}
    var lab=(kind==='button'||kind==='download'||kind==='link'||kind==='tile')?(txt(el)||el.value||el.getAttribute('aria-label')||el.title||''):label(el);
    lab=lab.slice(0,120); if(!key){key='label:'+kind+':'+lab;}
    if(seen[key]){return;} seen[key]=1; el.setAttribute('data-uxk', String(++n));
    var box=el.closest('.shiny-input-container,.form-group');
    var r={key:key,k:n,id:el.id||null,kind:kind,label:lab,enabled:!(el.disabled||el.classList.contains('disabled')||el.getAttribute('aria-disabled')==='true'||(box&&box.classList.contains('shiny-input-disabled')))};
    for(var p in extra){r[p]=extra[p];} out.push(r);
  }
  document.querySelectorAll('input,select,textarea').forEach(function(el){
    if(el.type==='hidden'||el.closest('.selectize-control')){return;}
    if(el.readOnly&&el.closest('.input-group')&&el.closest('.input-group').querySelector('input[type=file]')){return;}
    var probe=el;if(el.classList.contains('selectized')){probe=el.nextElementSibling||el;}
    if(el.type==='file'||el.type==='checkbox'||el.type==='radio'||el.classList.contains('irs-hidden-input')||el.classList.contains('js-range-slider')){probe=el.closest('.shiny-input-container,.form-group,label,div')||el;}
    if(!vis(probe)){return;}
    if(el.classList.contains('js-range-slider')){push(el,'slider',{min:el.getAttribute('data-min'),max:el.getAttribute('data-max'),value:el.value});}
    else if(el.closest('.irs')){return;}
    else if(el.tagName==='SELECT'){var opts=el.selectize?Object.keys(el.selectize.options):Array.from(el.options).map(function(o){return o.value;});
      push(el,'select',{options:opts.slice(0,6),n_options:opts.length,value:el.selectize?[].concat(el.selectize.getValue()):Array.from(el.selectedOptions).map(function(o){return o.value;}),multiple:el.multiple});}
    else if(el.type==='checkbox'){push(el,'checkbox',{value:el.checked});}
    else if(el.type==='radio'){var all=Array.from(document.querySelectorAll('input[type=radio][name="'+el.name+'"]'));push(el,'radio',{options:all.map(function(a){return a.value;}),value:(all.filter(function(a){return a.checked;})[0]||{}).value||null});}
    else if(el.type==='file'){push(el,'file',{});}
    else if(el.type==='number'){push(el,'number',{value:el.value});}
    else if(el.type==='button'||el.type==='submit'){push(el,'button',{});}
    else {push(el,'text',{value:el.value,readonly:el.readOnly});}
  });
  document.querySelectorAll('button,a.btn,a.action-button,a.shiny-download-link,.action-button,a[href],.omic-selection-box,[onclick],summary').forEach(function(el){
    if(!vis(el)||el.closest('.sidebar-menu,.nav-tabs,.nav-pills,.selectize-control,.dataTables_paginate,.irs,.sF-modalContainer')||el.getAttribute('data-toggle')==='tab'){return;}
    if(el.matches('[onclick]')&&el.closest('.dataTables_wrapper,.js-plotly-plot')){return;}
    var kind=el.classList.contains('shiny-download-link')?'download':el.matches('.omic-selection-box')?'tile':
      (el.matches('a[href]')&&!el.matches('.btn,.action-button')&&!/^#?$/.test(el.getAttribute('href')||''))?'link':'button';
    push(el,kind,{href:el.getAttribute('href'),chooser:el.matches('.shinyFiles,.shinySave,.shinyDirectories')});
  });
  return JSON.stringify(out);
})()
)---"

uxControlList <- function(driver) {
  tryCatch(jsonlite::fromJSON(driver$get_js(uxControlsJs), simplifyVector = FALSE), error = function(e) list())
}

uxDismiss <- function(driver) {
  tryCatch(driver$get_js(paste0("(function(){var n=0;document.querySelectorAll('.shiny-notification-close').forEach(function(b){b.click();});",
    "Array.from(document.querySelectorAll('.modal.in, .modal.show, .sF-modalContainer')).forEach(function(m){",
    "var b=Array.from(m.querySelectorAll('button')).filter(function(x){return /^(cancel|close|dismiss|no|ok|×)$/i.test((x.innerText||'').trim())||x.getAttribute('data-dismiss')==='modal'||x.id==='sF-cancelButton';})[0];",
    "if(b){window.__uxClosed=(window.__uxClosed||[]).concat([{id:b.id||null,label:(b.innerText||'').trim()}]);b.click();n++;}else if(window.jQuery){jQuery(m).modal('hide');n++;}});return n;})()")), error = function(e) NULL)
  uxIdle(driver, duration = 400, timeout = 10000)
}

uxSelect <- function(control) sprintf("(document.getElementById(%s)||document.querySelector('[data-uxk=\"%d\"]'))",
  jsonlite::toJSON(control$id %||% "", auto_unbox = TRUE), control$k)

uxSetValue <- function(driver, control, value) {
  v <- jsonlite::toJSON(value, auto_unbox = TRUE)
  script <- switch(control$kind,
    select = sprintf("(function(){var el=%s;if(!el){return false;}var v=%s;if(el.selectize){el.selectize.setValue(v,false);}else{el.value=v;el.dispatchEvent(new Event('change',{bubbles:true}));}return true;})()", uxSelect(control), v),
    slider = sprintf("(function(){var el=%s;if(!el){return false;}var d=$(el).data('ionRangeSlider');if(!d){return false;}d.update({from:Number(%s)});$(el).trigger('change');return true;})()", uxSelect(control), v),
    radio = sprintf("(function(){var a=Array.from(document.querySelectorAll('input[type=radio][name=\"'+%s+'\"]')).filter(function(x){return x.value===%s;})[0];if(!a){return false;}a.click();return true;})()",
      jsonlite::toJSON(control$key, auto_unbox = TRUE), v),
    sprintf("(function(){var el=%s;if(!el){return false;}el.value=%s;['input','keyup','change'].forEach(function(t){el.dispatchEvent(new Event(t,{bubbles:true}));});if(window.jQuery){jQuery(el).trigger('change');}return true;})()", uxSelect(control), v))
  isTRUE(tryCatch(driver$get_js(script), error = function(e) FALSE))
}

uxClick <- function(driver, control) {
  isTRUE(tryCatch(driver$get_js(sprintf("(function(){var el=%s;if(!el){return false;}el.scrollIntoView({block:'center'});el.click();return true;})()",
    uxSelect(control))), error = function(e) FALSE))
}

# Hard limit on one call that has no timeout of its own (a download, a driver start or stop).
uxBounded <- function(expr, seconds) {
  setTimeLimit(elapsed = seconds, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf, transient = FALSE))
  expr
}

# Run one action and report what the page did in response. Returns within `limit` seconds plus the page reads.
uxObserve <- function(driver, action, project_root = NULL, limit = .uxc$limit) {
  before <- uxState(driver)
  if (is.null(before) || isTRUE(before$disconnected)) return(list(result = "app disconnected"))
  files_before <- if (!is.null(project_root)) list.files(project_root, recursive = TRUE) else character()
  uxNewConsole(driver)
  started <- Sys.time()
  done <- tryCatch(action(), error = function(e) e)
  Sys.sleep(0.3)
  idle <- uxIdle(driver, duration = 600, timeout = limit * 1000)
  seconds <- round(as.numeric(difftime(Sys.time(), started, units = "secs")), 1)
  after <- uxState(driver)
  console <- uxNewConsole(driver)
  if (!idle && isTRUE(.ux$idle_hung)) {
    return(list(result = sprintf("timed out: app still busy after %d s", limit), seconds = seconds, detail = .ux$idle_note,
      console = console))
  }
  if (is.null(after) || isTRUE(after$disconnected)) {
    return(list(result = "app disconnected", seconds = seconds, console = console))
  }
  uxNote(after)
  texts <- function(x) vapply(x, function(a) a$text %||% "", "")
  notes <- unique(c(texts(after$notifications_shown_since_last_capture), setdiff(texts(after$notifications), texts(before$notifications))))
  alerts <- setdiff(texts(after$alerts), texts(before$alerts))
  errors <- Filter(function(o) "error" %in% unlist(o$status), after$problem_outputs)
  modals <- setdiff(texts(after$modals), texts(before$modals))
  new_files <- if (!is.null(project_root)) setdiff(list.files(project_root, recursive = TRUE), files_before) else character()
  changed <- !identical(digest::digest(list(before$main_text, before$inputs, before$buttons, before$tab_path)),
    digest::digest(list(after$main_text, after$inputs, after$buttons, after$tab_path)))
  result <- if (inherits(done, "error")) paste("script could not operate it:", substr(conditionMessage(done), 1L, 300L))
    else if (isFALSE(done)) "script could not find the element"
    else if (length(modals)) "opened a dialog"
    else if (length(notes) || length(alerts)) "message shown"
    else if (length(errors)) "output error"
    else if (length(new_files)) "files written"
    else if (changed) "page changed"
    else "no visible response"
  out <- list(result = result, seconds = seconds)
  if (!idle) out$page_kept_updating <- .ux$idle_note
  if (length(notes)) out$messages <- as.list(substr(notes, 1L, 800L))
  if (length(alerts)) out$alerts <- as.list(substr(alerts, 1L, 800L))
  if (length(errors)) out$output_errors <- lapply(errors, function(o) list(id = o$id, text = o$text))
  if (length(modals)) out$dialog <- substr(modals[[1L]], 1L, 1500L)
  if (length(new_files)) out$new_files <- as.list(utils::head(new_files, 40L))
  if (length(console)) out$console_errors <- console
  out
}

uxSkipReason <- function(control) {
  text <- tolower(paste(control$label, control$id))
  if (control$kind == "link") return("external link or file link: not followed")
  if (grepl("\\bquit\\b|exit app|shut ?down|close app", text)) return("would end the application")
  if (!isTRUE(control$enabled)) return("disabled on this page when tested")
  if (isTRUE(control$readonly)) return("read-only field")
  NULL
}

uxRecord <- function(phase, page, control, record) {
  id <- paste(phase, control$key)
  .uxc$records[[id]] <- c(list(phase = phase, control = control$key, id = control$id, label = control$label, kind = control$kind, page = page), record)
  .ux$last_control <- paste(page, "::", control$key)
}

uxOperate <- function(driver, control, phase, page, x) {
  skip <- uxSkipReason(control)
  if (!is.null(skip)) return(uxRecord(phase, page, control, list(operated = FALSE, reason = skip)))
  root <- x$project_root
  observe <- function(action) {
    out <- uxObserve(driver, action, root)
    if (identical(out$result, "app disconnected") || startsWith(out$result, "timed out")) {
      uxRecord(phase, page, control, list(operated = TRUE, result = out$result, detail = out))
      stop(structure(class = c("ux_lost", "error", "condition"), list(message = paste0(out$result, ", operating ", control$key), call = NULL)))
    }
    out
  }
  record <- list(operated = TRUE)
  if (control$kind %in% c("button", "tile")) {
    record$first <- observe(function() uxClick(driver, control))
    record$result <- record$first$result
    dialog <- !is.null(record$first$dialog)
    if (dialog) {
      uxShot(driver, paste0("control_dialog_", control$key), paste("pressed", control$label), "dialog", force = TRUE, settle = FALSE)
    }
    uxDismiss(driver)
    again <- uxControlList(driver)
    same <- Filter(function(c) identical(c$key, control$key), again)
    if (!length(same) || !isTRUE(same[[1L]]$enabled)) {
      record$second <- list(result = if (length(same)) "disabled after the first press" else "gone after the first press")
    } else {
      control <- same[[1L]]
      if (dialog && !isTRUE(control$chooser)) {
        # second press, then confirm the dialog with its main button
        observe(function() uxClick(driver, control))
        record$dialog_confirm <- observe(function() isTRUE(driver$get_js(paste0("(function(){var m=document.querySelector('.modal.in, .modal.show');if(!m){return false;}",
          "var b=m.querySelector('.modal-footer .btn-primary, .modal-footer .btn-danger, .modal-footer .btn-warning, .modal-footer .btn-success, .modal-footer .action-button');",
          "if(!b){return false;}window.__uxConfirmed={id:b.id||null,label:(b.innerText||'').trim()};b.click();return true;})()"))))
      } else {
        record$second <- observe(function() uxClick(driver, control))
      }
      uxDismiss(driver)
    }
    if (dialog) uxRecordDialogButtons(driver, control, phase, page, record)
  } else if (control$kind == "download") {
    got <- tryCatch(uxBounded(driver$get_download(control$id), 60), error = function(e) e)
    record$result <- if (inherits(got, "error")) paste("download failed:", substr(conditionMessage(got), 1L, 400L))
      else sprintf("downloaded %s, %d bytes, opens: %s", basename(got), file.size(got), uxOpens(got))
  } else if (control$kind == "checkbox") {
    record$first <- observe(function() uxClick(driver, control))
    record$second <- observe(function() uxClick(driver, control))
    record$result <- record$first$result
  } else if (control$kind == "file") {
    bad <- uxBadFiles()
    record$bad_input <- lapply(names(bad), function(name) {
      uxProgress("[%s] bad input '%s' into %s", phase, name, control$key)  # names the file if the app hangs on it
      c(list(input = name),
        observe(function() { do.call(driver$upload_file, c(stats::setNames(list(bad[[name]]), control$id), list(wait_ = FALSE))); TRUE }))
    })
    record$result <- record$bad_input[[1L]]$result
    uxDismiss(driver)
  } else {
    original <- control$value
    values <- switch(control$kind,
      number = c("-1", "0", "1000000000000", ""),
      text = c("", "a b/c <d> ; é", strrep("x", 300)),
      slider = c(control$min, control$max),
      radio = setdiff(unlist(control$options), original),
      select = utils::head(setdiff(unlist(control$options), unlist(original)), 3L),
      character())
    if (!length(values)) return(uxRecord(phase, page, control, list(operated = FALSE, reason = "no other value to choose")))
    record$values <- lapply(values, function(v) {
      out <- c(list(value = substr(v, 1L, 60L)), observe(function() uxSetValue(driver, control, v)))
      uxDismiss(driver)
      out
    })
    record$result <- record$values[[1L]]$result
    if (!is.null(original)) uxSetValue(driver, control, if (control$kind == "select" && isTRUE(control$multiple)) as.list(unlist(original)) else unlist(original)[1L] %||% "")
    uxIdle(driver)
  }
  uxRecord(phase, page, control, record)
}

uxRecordDialogButtons <- function(driver, opener, phase, page, record) {
  pressed <- tryCatch(jsonlite::fromJSON(driver$get_js("JSON.stringify({closed:window.__uxClosed||[],confirmed:window.__uxConfirmed||null})"),
    simplifyVector = FALSE), error = function(e) NULL)
  driver$get_js("window.__uxClosed=[];window.__uxConfirmed=null;true")
  add <- function(button, result) {
    control <- list(key = button$id %||% paste0("label:button:", button$label), id = button$id, label = button$label, kind = "button")
    if (is.null(.uxc$records[[paste(phase, control$key)]])) {
      uxRecord(phase, page, control, list(operated = TRUE, result = result, dialog_of = opener$key))
    }
  }
  if (!is.null(pressed$confirmed)) add(pressed$confirmed, record$dialog_confirm$result %||% "pressed in the dialog")
  for (button in pressed$closed) add(button, "closed the dialog")
}

uxBadFiles <- local({
  files <- NULL
  function() {
    if (is.null(files)) {
      dir <- tempfile("ux-bad-")
      dir.create(dir)
      empty <- file.path(dir, "empty.tsv"); file.create(empty)
      garbage <- file.path(dir, "not_a_report.txt"); writeLines(c("this is not a table", "at all"), garbage)
      columns <- file.path(dir, "wrong_columns.tsv"); writeLines(c("alpha\tbeta\tgamma", "1\t2\t3", "4\t5\t6"), columns)
      binary <- file.path(dir, "binary.tsv"); writeBin(as.raw(sample(0:255, 4096, replace = TRUE)), binary)
      files <<- list(empty = empty, not_a_table = garbage, wrong_columns = columns, binary = binary)
    }
    files
  }
})

# Operate every control on the current page that this phase has not yet operated. Inputs first, buttons after, and the
# buttons that undo or remove work last.
uxSweepPage <- function(driver, state, phase, x, only = NULL) {
  page <- uxPageTitle(state)
  if (!is.null(only) && !grepl(only, page)) return(invisible())
  key <- uxPageKey(state)
  # Home's tiles add omics and start projects: swept by the shell route only, so other routes keep their own project.
  if (!isTRUE(.uxc$sweep_home) && any(vapply(state$tab_path, function(p) identical(p$value, "home"), logical(1)))) {
    for (c in uxControlList(driver)) {
      if (is.null(.uxc$records[[paste(phase, c$key)]])) uxRecord(phase, page, c, list(operated = FALSE, reason = "Home page: operated by the shell route"))
    }
    return(invisible())
  }
  started <- Sys.time()
  page_end <- min(started + .uxc$page_seconds, .uxc$deadline)
  operated <- 0L
  repeat {
    controls <- uxControlList(driver)
    todo <- Filter(function(c) is.null(.uxc$records[[paste(phase, c$key)]]), controls)
    if (!length(todo)) break
    rank <- vapply(todo, function(c) {
      if (grepl("reset|revert|undo|overwrite|clear|delete|remove|start over|new session|restart", tolower(paste(c$label, c$id)))) 4L
      else if (c$kind %in% c("button", "tile")) 3L
      else if (c$kind == "file") 2L
      else 1L
    }, integer(1))
    control <- todo[[order(rank)[[1L]]]]
    if (Sys.time() > page_end) {
      why <- if (Sys.time() > .uxc$deadline) "not operated, because timed out: the phase's time limit" else "not operated, because timed out: the page's time limit"
      for (c in todo) uxRecord(phase, page, c, list(operated = FALSE, reason = why))
      break
    }
    at <- Sys.time()
    failed <- tryCatch({ uxOperate(driver, control, phase, page, x); NULL }, error = function(e) e)
    if (inherits(failed, "ux_lost")) {
      uxProgress("[%s] control %s :: %s: %s", phase, page, control$key, conditionMessage(failed))
      uxWriteControls(x$dir)
      stop(failed)
    }
    if (!is.null(failed)) uxRecord(phase, page, control, list(operated = FALSE, reason = paste("script error:", substr(conditionMessage(failed), 1L, 300L))))
    operated <- operated + 1L
    uxProgress("[%s] control %s :: %s (%s) %.1f s: %s", phase, page, control$key, control$kind,
      as.numeric(difftime(Sys.time(), at, units = "secs")),
      substr(.uxc$records[[paste(phase, control$key)]]$result %||% .uxc$records[[paste(phase, control$key)]]$reason %||% "", 1L, 80L))
    uxWriteControls(x$dir)
    # an action may have moved to another page: go back
    now <- uxState(driver)
    if (!is.null(now) && !identical(uxPageKey(now), key)) for (p in state$tab_path) uxClickTab(driver, p$tabset, p$value)
  }
  if (operated) {
    uxProgress("[%s] page done %s: %d controls, %.0f s", phase, page, operated, as.numeric(difftime(Sys.time(), started, units = "secs")))
    uxWriteInventory()
  }
}

# A control-test phase: a fresh session brought to its starting point by `prepare`, then every page swept. After a hang
# or a disconnect the control concerned is already recorded; the session is rebuilt (at most `restarts` times) and the
# sweep goes on with what is left.
uxControlPhase <- function(name, make, prepare, close, seconds, only = NULL, finding = function(...) NULL, restarts = 3L, reverse = TRUE) {
  .uxc$deadline <- Sys.time() + seconds
  for (attempt in seq_len(restarts + 1L)) {
    x <- make(paste0(name, attempt))
    ready <- FALSE
    lost <- tryCatch({
      ready <- prepare(x)
      sweep <- function(driver, state) uxSweepPage(driver, state, name, x, only = only)
      first <- uxState(x$driver)
      if (!is.null(first)) sweep(x$driver, first)
      for (round in 1:2) uxWalk(x$driver, sweep, reverse = reverse)
      FALSE
    }, ux_lost = function(e) { finding(name, "control", conditionMessage(e)); TRUE },
      error = function(e) { finding(name, "sweep", conditionMessage(e)); FALSE })
    uxWriteControls(x$dir)
    close(x)
    if (!lost) return(ready)
    if (Sys.time() > .uxc$deadline) break
    uxProgress("[%s] browser restart %d of %d", name, attempt, restarts)
  }
  .uxc$stopped <- c(.uxc$stopped, sprintf("phase %s stopped: restart or time limit reached", name))
  FALSE
}

uxWriteControls <- function(dir) {
  records <- unname(.uxc$records)
  operated <- unique(unlist(lapply(records, function(r) if (isTRUE(r$operated)) r$control)))
  journey <- unique(unlist(.uxc$journey_ops))
  listed <- unique(c(names(.ux$controls_found), unlist(lapply(records, `[[`, "control"))))
  missing <- setdiff(listed, c(unlist(lapply(records, `[[`, "control"))))
  # a control without an id is keyed differently by the inventory and the sweep: match it by its label
  labels <- unlist(lapply(records, function(r) if (is.null(r$id)) r$label))
  same <- Filter(function(k) is.null(.ux$controls_found[[k]]$id) && isTRUE(.ux$controls_found[[k]]$label %in% labels), missing)
  missing <- setdiff(missing, same)
  listed <- setdiff(listed, same)
  extra <- lapply(missing, function(k) {
    c <- .ux$controls_found[[k]]
    list(phase = "inventory", control = k, id = c$id, label = c$label, kind = c$kind, page = c$page, operated = k %in% journey,
      reason = if (k %in% journey) "operated by the journey only" else if (!isTRUE(c$ever_enabled)) "never enabled when seen"
        else if (length(.uxc$stopped)) paste("not operated, because timed out:", paste(.uxc$stopped, collapse = "; "))
        else "seen on a page state that was gone when the control test swept (dialog, earlier step or internal widget control)")
  })
  jsonlite::write_json(list(controls = c(records, extra), total = length(listed), operated = length(union(operated, intersect(journey, listed)))),
    file.path(dir, "controls.json"), auto_unbox = TRUE, null = "null", pretty = TRUE)
}
