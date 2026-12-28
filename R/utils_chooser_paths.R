# KIT-380. Every file and folder chooser takes a typed or pasted path beside its Browse button. One resolver serves every
# box; the Home folder leads every chooser's list of places. All texts are DRAFT (plain words, for the owner to set).

#' The text box beside a chooser's Browse button (KIT-380, DRAFT label). `updateOn = "blur"` sends the path on Enter or when
#' the user leaves the box, so a half-typed path is never read.
#' @param ns The module's namespace function.
#' @param id The box's input id (before the namespace).
#' @param value The path the box starts with.
#' @noRd
chooserPathInput <- function(ns, id, value = "") {
  # KIT-380 (DRAFT): the label of the path box.
  shiny::textInput(ns(id), "Or type or paste the full path", value = value, width = "100%", updateOn = "blur")
}

#' The chooser's places with the user's home folder first (KIT-380). An existing place called Home is dropped, so the name
#' is not listed twice. Used only where the default volumes are taken, so a caller's own volumes stay as given.
#' @param volumes Named character vector of places, as `shinyFiles::getVolumes()()` gives.
#' @param home The user's home folder.
#' @return `c(Home = home, <the other places>)`.
#' @noRd
chooserVolumesWithHome <- function(volumes, home = fs::path_home()) {
  volumes <- if (is.null(names(volumes))) volumes else volumes[names(volumes) != "Home"]
  c(Home = as.character(home), volumes)
}

#' The default places of a file chooser: the home folder, then the system's volumes. A function, so the system is asked
#' when a chooser opens, as `shinyFiles::getVolumes()` is.
#' @noRd
chooserDefaultVolumes <- function() {
  chooserVolumesWithHome(shinyFiles::getVolumes()())
}

#' The one resolver of a typed or pasted path (KIT-380). It trims the spaces and the quotes Windows' "Copy as path" adds,
#' refuses a path that is not complete, expands `~` to the home folder, normalises the path, and checks that it is a file or
#' a folder as the chooser expects, and a file of one of the chooser's types. A refusal carries a plain sentence.
#' @param path The text the user typed or pasted.
#' @param kind "file" or "dir".
#' @param extensions File extensions the chooser takes (without the dot, any case), or NULL for any.
#' @param windows Whether the Windows rules apply (injectable for tests).
#' @param pathExpandFn Expands `~` (`fs::path_expand`; it agrees with `fs::path_home()`, the Home place).
#' @param fileExistsFn,dirExistsFn Existence checks.
#' @return `list(ok = TRUE, path)` with the normalised path, or `list(ok = FALSE, message)`.
#' @noRd
resolveChooserPath <- function(path, kind = c("file", "dir"), extensions = NULL,
                               windows = identical(.Platform$OS.type, "windows"),
                               pathExpandFn = fs::path_expand, fileExistsFn = file.exists,
                               dirExistsFn = dir.exists) {
  kind <- match.arg(kind)
  refuse <- function(message) list(ok = FALSE, message = message)
  noun <- if (identical(kind, "file")) "file" else "folder"
  # "Copy as path" puts double quotes around the path; spaces from pasting go as well.
  path <- if (length(path) >= 1L && !is.na(path[[1L]])) trimws(as.character(path[[1L]])) else ""
  path <- trimws(sub("^\"(.*)\"$", "\\1", path))
  if (!nzchar(path)) {
    # KIT-380 (DRAFT)
    return(refuse(sprintf("Type or paste the full path of the %s.", noun)))
  }
  if (grepl("^~", path)) path <- as.character(pathExpandFn(path))
  absolute <- if (windows) {
    grepl("^[A-Za-z]:[/\\\\]", path) || grepl("^[/\\\\]{2}[^/\\\\]", path)
  } else {
    fs::is_absolute_path(path)
  }
  if (!absolute) {
    # KIT-380 (DRAFT)
    start <- if (windows) "a drive letter such as C:\\ or with \\\\ for a network folder" else "/ or ~"
    return(refuse(sprintf("Type the full path, starting with %s. \"%s\" is not a full path.", start, path)))
  }
  path <- suppressWarnings(normalizePath(path, winslash = "/", mustWork = FALSE))
  is_dir <- isTRUE(dirExistsFn(path))
  is_file <- !is_dir && isTRUE(fileExistsFn(path))
  if (!is_dir && !is_file) {
    # KIT-380 (DRAFT): a Windows path of 260 characters or more is not opened unless Windows' long-path setting is on.
    if (windows && nchar(path) >= 260L) {
      return(refuse(sprintf(paste0(
        "No %s was found at \"%s\". This path has %d characters, and Windows cannot open a path of 260 characters ",
        "or more unless long paths are switched on in Windows. Move the %s to a shorter path."),
        noun, path, nchar(path), noun)))
    }
    return(refuse(sprintf("No %s was found at \"%s\".", noun, path)))
  }
  if (identical(kind, "file") && is_dir) {
    # KIT-380 (DRAFT)
    return(refuse(sprintf("\"%s\" is a folder; this box needs a file.", path)))
  }
  if (identical(kind, "dir") && is_file) {
    # KIT-380 (DRAFT)
    return(refuse(sprintf("\"%s\" is a file; this box needs a folder.", path)))
  }
  if (identical(kind, "file") && length(extensions) > 0L &&
      !tolower(tools::file_ext(path)) %in% tolower(extensions)) {
    # KIT-380 (DRAFT)
    return(refuse(sprintf("This box takes %s files; \"%s\" is not one of them.",
      paste0(".", unique(tolower(extensions)), collapse = ", "), path)))
  }
  list(ok = TRUE, path = path)
}

#' Take the text of a path box when it is new (KIT-380): resolve it, hand an accepted path to `accept`, and put the accepted
#' path back in the box; a refused path is shown as a notification, changes nothing, and the box goes back to the last
#' accepted path (`current()`). An empty box changes nothing and, after a path was taken, says what is still chosen; any
#' other text is resolved each time it is asked for, so a click
#' that finds a refused text still stops, whichever of the two ran first.
#' @param typed The box's text.
#' @param seen An environment holding the text last taken (`seen$value`) and whether it was refused (`seen$refused`).
#' @param current Function giving the last accepted path (NULL when there is none).
#' @param accept Function called with a newly accepted path.
#' @return TRUE when nothing was refused, FALSE when the text was refused.
#' @noRd
syncChooserTypedPath <- function(typed, seen, current, accept, kind, extensions = NULL, session, typedId,
                                 resolveFn = resolveChooserPath, notifyFn = shiny::showNotification) {
  typed <- if (is.null(typed) || length(typed) == 0L || is.na(typed[[1L]])) "" else as.character(typed[[1L]])
  if (!nzchar(trimws(typed))) {
    # Emptying the box does not take the choice back, so it says what is still chosen (once). DRAFT wording.
    held <- if (nzchar(trimws(seen$value %||% ""))) current()
    if (length(held) == 1L && nzchar(held)) {
      notifyFn(sprintf("The box is empty, but this %s is still chosen: %s. To use another, type its path or choose it.",
        if (identical(kind, "dir")) "folder" else "file", held), id = typedId, type = "warning", duration = 10)
      seen$value <- ""
    }
    return(invisible(TRUE))
  }
  # KIT-380 (I380-02): the text is resolved every time (accepting is idempotent), so a path entered again after its cause
  # is fixed is taken; the notification id keeps the observer and the click of one flush to one notification.
  seen$value <- typed
  seen$refused <- FALSE
  resolved <- resolveFn(typed, kind = kind, extensions = extensions)
  if (!isTRUE(resolved$ok)) {
    seen$refused <- TRUE
    notifyFn(resolved$message, id = typedId, type = "error", duration = 10)
    shiny::updateTextInput(session, typedId, value = current() %||% "")
    return(invisible(FALSE))
  }
  if (!identical(resolved$path, current())) accept(resolved$path)
  shiny::updateTextInput(session, typedId, value = resolved$path)
  invisible(TRUE)
}

#' G6-09. Tells the page which file types a box takes, so that the system's file window can show those first and all
#' files as second choice. A session that cannot send is left as it was.
#' @noRd
sendChooserTypes <- function(session, typedId, extensions) {
    tryCatch(session$sendCustomMessage("msr-chooser-types",
        list(box = session$ns(typedId), types = I(tolower(unique(extensions))))), error = function(e) NULL)
    invisible(NULL)
}

#' Register the observer of a path box (KIT-380).
#' @param input,session The module's.
#' @param typedId The box's input id.
#' @param seen An environment for the text last taken; share it with a caller that also calls the returned function.
#' @return A function with no arguments that takes the box's current text now (for a confirm button: it reads the box's
#'   value when it is clicked) and returns TRUE or FALSE as `syncChooserTypedPath()` does.
#' @noRd
registerChooserTypedPath <- function(input, session, typedId, kind, extensions = NULL, current, accept,
                                     seen = new.env(parent = emptyenv()), resolveFn = resolveChooserPath,
                                     notifyFn = shiny::showNotification) {
  sync <- function() {
    syncChooserTypedPath(input[[typedId]], seen, current, accept, kind, extensions, session, typedId,
      resolveFn, notifyFn)
  }
  shiny::observeEvent(input[[typedId]], sync())
  if (length(extensions) > 0L) sendChooserTypes(session, typedId, extensions)
  sync
}

#' A file chooser with its path box in one state (KIT-380): Browse and the box both set `path`, and Browse fills the box.
#' @param chooserId The shinyFilesButton's input id.
#' @param typedId The box's input id.
#' @param volumes The chooser's places (a vector or a function, as `shinyFiles::parseFilePaths` takes).
#' @param extensions File extensions the chooser takes.
#' @return `list(path, sync)`: the reactiveVal of the chosen file (NULL when none) and the function that takes the box's
#'   text now.
#' @noRd
registerChooserFilePath <- function(input, session, chooserId, typedId, volumes, extensions,
                                    parseFn = shinyFiles::parseFilePaths) {
  path <- shiny::reactiveVal(NULL)
  shiny::observeEvent(input[[chooserId]], {
    selection <- input[[chooserId]]
    if (is.null(selection) || is.integer(selection)) return(invisible(NULL))
    chosen <- parseFn(volumes, selection)
    if (nrow(chosen) != 1L) return(invisible(NULL))
    picked <- as.character(chosen$datapath[[1L]])
    path(picked)
    shiny::updateTextInput(session, typedId, value = picked)
  })
  sync <- registerChooserTypedPath(input, session, typedId, "file", extensions, current = path, accept = path)
  list(path = path, sync = sync)
}

#' KIT-382. The notice shown when the desktop shell's system file window cannot be opened (DRAFT; the owner sets the final
#' wording, WORDING-093).
#' @noRd
chooserShellNoticeText <- function() {
  # KIT-382 (DRAFT)
  paste("The window for choosing a file or folder could not be opened.",
    "Type or paste the full path in the box next to the button instead.")
}

#' KIT-382. Plain JavaScript (no dependency), in the page head like KIT-351's. In the desktop app the shell exposes
#' `window.msrShell.choosePath` (packaging/electron/preload.js); a click on a shinyFiles Browse button then opens the system's
#' own file or folder window, and the chosen path goes into the button's path box (KIT-380), where R takes it as a typed
#' path. Where `window.msrShell` is absent (a browser, an older shell) or the button has no box, nothing happens and
#' shinyFiles opens as before. The box is `#<id>_typed`, else `#<id without _file>_typed`, else, for `browse_dir`,
#' `#project_dir`. The click is taken in the capture phase, before shinyFiles' delegated handlers.
#' @noRd
chooserShellScript <- function() {
  paste0(
    "(function() {\n",
    "  function boxFor(id) {\n",
    "    var names = [id + '_typed'];\n",
    "    if (/_file$/.test(id)) names.push(id.replace(/_file$/, '') + '_typed');\n",
    "    if (id === 'browse_dir') names.push('project_dir');\n",
    "    for (var i = 0; i < names.length; i++) {\n",
    "      var box = document.getElementById(names[i]);\n",
    "      if (box) return box;\n",
    "    }\n",
    "    return null;\n",
    "  }\n",
    "  function notice() {\n",
    "    var old = document.getElementById('msr-chooser-notice');\n",
    "    if (old) old.remove();\n",
    "    var bar = document.createElement('div');\n",
    "    bar.id = 'msr-chooser-notice';\n",
    "    bar.setAttribute('role', 'alert');\n",
    "    bar.style.cssText = 'position:fixed;bottom:12px;right:12px;max-width:420px;z-index:2147483647;",
    "background:#fff8e1;color:#4e3b00;border:1px solid #e0c060;border-radius:6px;padding:10px 12px;",
    "font:13px/1.4 sans-serif;box-shadow:0 2px 8px rgba(0,0,0,0.2);';\n",
    "    bar.textContent = ", jsonlite::toJSON(chooserShellNoticeText(), auto_unbox = TRUE), ";\n",
    "    document.body.appendChild(bar);\n",
    "    setTimeout(function() { bar.remove(); }, 15000);\n",
    "  }\n",
    "  var types = {};\n",
    "  function arm() {\n",
    "    if (!window.Shiny || !window.Shiny.addCustomMessageHandler) return;\n",
    "    window.Shiny.addCustomMessageHandler('msr-chooser-types', function(message) {\n",
    "      types[message.box] = [].concat(message.types || []);\n",
    "    });\n",
    "  }\n",
    "  if (window.Shiny) arm(); else document.addEventListener('DOMContentLoaded', arm);\n",
    "  document.addEventListener('click', function(event) {\n",
    "    var shell = window.msrShell;\n",
    "    if (!shell || typeof shell.choosePath !== 'function') return;\n",
    "    var button = event.target && event.target.closest ? event.target.closest('.shinyFiles, .shinyDirectories') : null;\n",
    "    if (!button || !button.id) return;\n",
    "    var box = boxFor(button.id);\n",
    "    if (!box) return;\n",
    "    event.preventDefault();\n",
    "    event.stopImmediatePropagation();\n",
    "    var request = { kind: button.classList.contains('shinyDirectories') ? 'folder' : 'file' };\n",
    "    var title = button.getAttribute('data-title');\n",
    "    if (title) request.title = title.slice(0, 200);\n",
    "    if (request.kind === 'file' && types[box.id]) request.types = types[box.id];\n",
    "    Promise.resolve().then(function() { return shell.choosePath(request); }).then(function(path) {\n",
    "      if (typeof path !== 'string' || path === '') return;\n",
    "      box.value = path;\n",
    "      if (window.Shiny && window.Shiny.setInputValue) window.Shiny.setInputValue(box.id, path, { priority: 'event' });\n",
    "    }, notice);\n",
    "  }, true);\n",
    "})();\n"
  )
}

# VAL-1254: a saved session chosen with the browser's file box is read only once its upload has arrived. Until then the
# input holds nothing, or the file chosen before, and Load would read another session than the one on screen.

#' What Load says while the chosen session file is still on its way (DRAFT wording for the owner).
#' @noRd
sessionUploadingText <- function() "The file is still being uploaded. Wait until it is finished, then press Load again."

#' The page script that reports a file as chosen before its upload starts (also for a dropped file, which Shiny announces
#' as a jQuery `change`).
#' @noRd
sessionUploadWatchScript <- function() {
  paste0(
    # A browser reports no choice when the file chosen is the one the box already holds, so after a broken upload the
    # same file could not be chosen again: the box is emptied when it is opened.
    "$(document).on('click', 'input[type=file][id$=\\'session_archive_standard\\']', function() { this.value = ''; });\n",
    "$(document).on('change', 'input[type=file][id$=\\'session_archive_standard\\']', function() {\n",
    "  if (this.files && this.files.length && window.Shiny && Shiny.setInputValue) {\n",
    "    Shiny.setInputValue(this.id + '_chosen', Date.now(), {priority: 'event'});\n",
    "  }\n",
    "});\n")
}

#' The server's side: a file reported as chosen is pending until the file input holds a new value.
#' @param input The module's `input`.
#' @return `function()`: `TRUE` when Load may read the file box; while an upload is pending it says so and gives `FALSE`.
#' @noRd
registerSessionUploadGate <- function(input) {
  pending <- FALSE
  shiny::observeEvent(input$session_archive_standard_chosen, pending <<- TRUE, priority = 100)
  shiny::observeEvent(input$session_archive_standard, pending <<- FALSE, priority = 90)
  function() {
    if (pending) {
      logger::log_info("Load was pressed while the chosen session file was still uploading")
      shiny::showNotification(sessionUploadingText(), type = "error", duration = 8)
    }
    !pending
  }
}
