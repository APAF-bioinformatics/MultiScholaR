# Shared shinytest2 browser harness for GUI E2E tests.
# The helpers keep workflow tests readable and centralize failure artifacts.

.E2E_BROWSER_DEFAULT_TIMEOUT <- 30000L
.E2E_BROWSER_DEFAULT_LOAD_TIMEOUT <- 120000L
.E2E_VALID_OMICS <- c("proteomics", "metabolomics", "lipidomics", "transcriptomics")

e2e_browser_dependencies_available <- function() {
  if (!requireNamespace("shinytest2", quietly = TRUE)) {
    return(FALSE)
  }
  if (!requireNamespace("chromote", quietly = TRUE)) {
    return(FALSE)
  }

  chrome_path <- tryCatch(
    chromote::find_chrome(),
    error = function(e) ""
  )
  any(nzchar(chrome_path))
}

skip_if_no_e2e_browser <- function() {
  testthat::skip_if_not(
    e2e_browser_dependencies_available(),
    "shinytest2/chromote browser dependencies are not available"
  )
}

e2e_sanitize_id <- function(value) {
  gsub("[^A-Za-z0-9_.-]+", "_", as.character(value))
}

e2e_artifact_root <- function() {
  root <- Sys.getenv("MULTISCHOLAR_E2E_ARTIFACT_DIR", unset = "")
  if (!nzchar(root)) {
    root <- testthat::test_path("_e2e_artifacts")
  }
  root
}

e2e_case_artifact_dir <- function(case_id, create = TRUE) {
  path <- file.path(e2e_artifact_root(), e2e_sanitize_id(case_id))
  if (isTRUE(create) && !dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  path
}

e2e_selector <- function(test_id) {
  if (length(test_id) != 1L || !nzchar(test_id)) {
    stop("test_id must be a non-empty character scalar", call. = FALSE)
  }
  escaped <- gsub("\"", "\\\\\"", test_id, fixed = TRUE)
  sprintf("[data-testid=\"%s\"]", escaped)
}

e2e_input_selector <- function(input_id) {
  if (length(input_id) != 1L || !nzchar(input_id)) {
    stop("input_id must be a non-empty character scalar", call. = FALSE)
  }
  escaped <- gsub("\"", "\\\\\"", input_id, fixed = TRUE)
  sprintf("[id=\"%s\"]", escaped)
}

e2e_launch_spec <- function(launch_surface = c("run_app", "app_dir")) {
  launch_surface <- match.arg(launch_surface)
  project_dir <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)

  # An earlier version's app (uxb1-lanes.R): the installed package of the library UXB1_OLD_APP_LIB names. The app process
  # itself checks what it loaded and does not start when that is not v0.9.2; the line it writes to UXB1_VERSION is read
  # back by the journey. Without this the session would be made by the version under test.
  old_lib <- Sys.getenv("UXB1_OLD_APP_LIB")
  if (launch_surface == "run_app" && nzchar(old_lib)) return(local({
    app_project_dir <- project_dir
    lib <- old_lib
    proof <- Sys.getenv("UXB1_VERSION")
    panel <- !identical(Sys.getenv("MULTISCHOLAR_E2E_RUV_PANEL"), "0")
    function() {
      setwd(app_project_dir)
      options(multischolar.test_mode = TRUE, MultiScholaR.ruv_design_panel = panel)
      # base:: by name: shinytest2 replaces library() in the app process with one that loads this source tree
      base::library(MultiScholaR, lib.loc = lib)
      path <- normalizePath(getNamespaceInfo("MultiScholaR", "path"))
      # all three read from the package that is loaded, so that the line cannot say what is only asked for
      version <- as.character(utils::packageDescription("MultiScholaR", lib.loc = dirname(path), fields = "Version"))
      mark <- file.path(path, "E2E_COMMIT")
      commit <- if (file.exists(mark)) paste(readLines(mark), collapse = "") else "none"
      # a function this version has and v0.9.2 does not: the version number alone is the same in both
      new <- exists("reopenedProtDaFormula", asNamespace("MultiScholaR"))
      line <- paste(version, "commit", commit, "at", path, "| has this change:", new)
      cat(line, "\n", sep = "", file = proof, append = TRUE)
      if (version != "0.9.2" || !startsWith(commit, "d53c93f6") || new || !startsWith(path, normalizePath(lib))) {
        stop("the old app is not v0.9.2: ", line)
      }
      MultiScholaR::run_app(test_mode = TRUE)
    }
  }))

  switch(
    launch_surface,
    # KIT-134 P5: with MULTISCHOLAR_E2E_INSTALLED=1 the lanes drive the installed package (the bundle's),
    # not the source tree. Unset, nothing changes.
    run_app = if (identical(Sys.getenv("MULTISCHOLAR_E2E_INSTALLED"), "1")) local({
      app_project_dir <- project_dir
      said <- tempfile("e2e-installed-")
      structure(function() {
        setwd(app_project_dir)
        options(multischolar.test_mode = TRUE)
        options(MultiScholaR.ruv_design_panel = !identical(Sys.getenv("MULTISCHOLAR_E2E_RUV_PANEL"), "0")) # on, as users have it
        # base:: by name: shinytest2 replaces library() in the app process with one that loads this source tree
        base::library(MultiScholaR)
        path <- normalizePath(getNamespaceInfo("MultiScholaR", "path"))
        cat(path, "\n", sep = "", file = said)
        # an installed package has Meta/package.rds, a source tree does not
        if (!file.exists(file.path(path, "Meta", "package.rds"))) stop("not the installed package: ", path)
        MultiScholaR::run_app(test_mode = TRUE)
      }, said = said)
    }) else local({
      app_project_dir <- project_dir
      function() {
        setwd(app_project_dir)
        options(multischolar.test_mode = TRUE)
        options(MultiScholaR.ruv_design_panel = !identical(Sys.getenv("MULTISCHOLAR_E2E_RUV_PANEL"), "0")) # on, as users have it
        pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
        run_app(test_mode = TRUE)
      }
    }),
    app_dir = normalizePath(
      testthat::test_path("..", "..", "inst", "app"),
      mustWork = TRUE
    )
  )
}

e2e_platform_variant <- function() {
  r_version <- paste(R.version$major, R.version$minor, sep = ".")
  paste(
    e2e_sanitize_id(Sys.info()[["sysname"]]),
    paste0("r", e2e_sanitize_id(r_version)),
    sep = "-"
  )
}

e2e_new_app_driver <- function(
    case_id,
    launch_surface = c("run_app", "app_dir"),
    seed = 20260428L,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    load_timeout = .E2E_BROWSER_DEFAULT_LOAD_TIMEOUT,
    width = 1440L,
    height = 1100L,
    artifact_dir = e2e_case_artifact_dir(case_id),
    ...
) {
  skip_if_no_e2e_browser()
  launch_surface <- match.arg(launch_surface)
  if (!dir.exists(artifact_dir)) {
    dir.create(artifact_dir, recursive = TRUE, showWarnings = FALSE)
  }

  AppDriver <- shinytest2::AppDriver
  app_dir <- e2e_launch_spec(launch_surface)
  # an installed run says once per test process which folder the app loaded
  said <- attr(app_dir, "said")
  on.exit(if (!is.null(said) && file.exists(said) && !isTRUE(getOption("multischolar.e2e_installed_said"))) {
    cat("E2E installed package, app loaded from:", readLines(said), "\n")
    options(multischolar.e2e_installed_said = TRUE)
  })
  do.call(
    AppDriver$new,
    c(
      list(
        app_dir = app_dir,
        name = e2e_sanitize_id(case_id),
        variant = e2e_platform_variant(),
        seed = seed,
        timeout = timeout,
        load_timeout = load_timeout,
        width = width,
        height = height,
        screenshot_args = list(selector = "viewport"),
        expect_values_screenshot_args = FALSE,
        options = list(
          multischolar.test_mode = TRUE,
          shiny.testmode = TRUE
        )
      ),
      list(...)
    )
  )
}

e2e_driver_has_method <- function(driver, method) {
  is.function(driver[[method]])
}

e2e_call_driver_method <- function(driver, method, ..., required = TRUE) {
  if (!e2e_driver_has_method(driver, method)) {
    if (isTRUE(required)) {
      stop(
        sprintf("E2E driver does not expose method '%s'", method),
        call. = FALSE
      )
    }
    return(NULL)
  }

  driver[[method]](...)
}

e2e_wait_for_idle <- function(
    driver,
    duration = 200L,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  e2e_call_driver_method(
    driver,
    "wait_for_idle",
    duration = duration,
    timeout = timeout,
    required = FALSE
  )
  e2e_expect_output_states(driver)
  invisible(driver)
}

# Shiny in the browser drops a whole message when an output is invalidated while it renders, so what the page then shows
# may be stale. No journey may leave that line in the browser log.
e2e_expect_output_states <- function(driver) {
  if (!e2e_driver_has_method(driver, "get_logs")) return(invisible(driver))
  found <- grep("in an unexpected state", as.character(unlist(driver$get_logs(), use.names = FALSE)),
    value = TRUE, fixed = TRUE)
  if (length(found)) testthat::fail(paste(c("the browser dropped a message of the app:", unique(found)), collapse = "\n"))
  invisible(driver)
}

e2e_wait_for_js <- function(
    driver,
    script,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  e2e_call_driver_method(
    driver,
    "wait_for_js",
    script = script,
    timeout = timeout
  )
}

# What the page shows about an element (a CSS selector) and its notices, for the message of a wait that timed out.
e2e_page_state <- function(driver, selector) {
  script <- sprintf(paste0(
    "(function(){var el=document.querySelector(%s);",
    "return JSON.stringify({element: !el ? 'absent' : {bound: el.classList.contains('shiny-bound-input'),",
    " disabled: !!el.disabled, visible: !!(el.offsetParent || el.getClientRects().length), value: String(el.value)},",
    " notices: Array.from(document.querySelectorAll('.shiny-notification, .alert, .modal-title'))",
    ".filter(e => e.offsetParent || e.getClientRects().length).map(e => e.innerText.replace(/\\s+/g, ' ').slice(0, 300))});})()"),
    jsonlite::toJSON(selector, auto_unbox = TRUE))
  state <- tryCatch(e2e_call_driver_method(driver, "get_js", script = script, required = FALSE),
    error = function(e) conditionMessage(e))
  paste(as.character(state), collapse = " ")
}

# A wait for a condition of one element that says, when it times out, what the page showed.
e2e_wait_for_element <- function(driver, selector, condition, what, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  script <- sprintf("(function(){var el=document.querySelector(%s); return !!(el && (%s));})()",
    jsonlite::toJSON(selector, auto_unbox = TRUE), condition)
  tryCatch(e2e_wait_for_js(driver, script = script, timeout = timeout), error = function(e) {
    stop(sprintf("Timed out waiting for %s to be %s. Page: %s", selector, what, e2e_page_state(driver, selector)),
      call. = FALSE)
  })
}

# A notice, status or text can arrive after the page first looks idle (work in a worker). `read` is repeated until what it
# returns shows `shows` (a fixed text, or a function of the value) or the time is up; the last value read is returned, so
# that the caller's own expectation judges it.
e2e_read_until <- function(read, shows, timeout = 60000L) {
  ready <- if (is.function(shows)) shows else function(value) any(grepl(shows, value, fixed = TRUE))
  until <- Sys.time() + timeout / 1000
  repeat {
    value <- read()
    if (isTRUE(ready(value)) || Sys.time() >= until) return(value)
    Sys.sleep(0.25)
  }
}

e2e_wait_for_selector <- function(
    driver,
    test_id,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  selector <- e2e_selector(test_id)
  script <- sprintf(
    "document.querySelector(%s) !== null",
    jsonlite::toJSON(selector, auto_unbox = TRUE)
  )
  e2e_wait_for_js(driver, script = script, timeout = timeout)
}

e2e_wait_for_input_id <- function(
    driver,
    input_id,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  script <- sprintf(
    "document.getElementById(%s) !== null",
    jsonlite::toJSON(input_id, auto_unbox = TRUE)
  )
  e2e_wait_for_js(driver, script = script, timeout = timeout)
}

e2e_click_testid <- function(
    driver,
    test_id,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  if (grepl("-import-process$", test_id)) {
    # The button is off until a file is read; a click on it then is lost.
    e2e_wait_for_element(driver, e2e_selector(test_id), "el.classList.contains('shiny-bound-input') && !el.disabled",
      "bound and enabled", timeout)
  }
  e2e_call_driver_method(driver, "click", selector = e2e_selector(test_id))
  e2e_wait_for_idle(driver, timeout = timeout)
  invisible(driver)
}

e2e_click_input_id <- function(
    driver,
    input_id,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  e2e_wait_for_input_id(driver, input_id, timeout = timeout)
  if (grepl("-process_(import|data)$", input_id)) {
    e2e_wait_for_element(driver, e2e_input_selector(input_id), "el.classList.contains('shiny-bound-input') && !el.disabled",
      "bound and enabled", timeout)
  }
  e2e_call_driver_method(driver, "click", selector = e2e_input_selector(input_id))
  e2e_wait_for_idle(driver, timeout = timeout)
  invisible(driver)
}

e2e_trigger_action_input_id <- function(
    driver,
    input_id,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  e2e_wait_for_input_id(driver, input_id, timeout = timeout)
  e2e_call_driver_method(driver, "click", selector = e2e_input_selector(input_id))
  e2e_wait_for_idle(driver, timeout = timeout)
  script <- sprintf(
    paste(
      "(function(){",
      "var inputId = %s;",
      "var node = document.getElementById(inputId);",
      "if (!node) { return false; }",
      "if (window.Shiny && Shiny.setInputValue) {",
      "Shiny.setInputValue(inputId, Date.now() + Math.random(), { priority: 'event' });",
      "}",
      "return true;",
      "})()"
    ),
    jsonlite::toJSON(input_id, auto_unbox = TRUE)
  )
  e2e_call_driver_method(driver, "get_js", script = script)
  e2e_wait_for_idle(driver, timeout = timeout)
  invisible(driver)
}

e2e_wait_for_output_ready <- function(
    driver,
    output_id,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  script <- sprintf(
    paste(
      "(function(){",
      "var el = document.getElementById(%s);",
      "if (!el) { return false; }",
      "var text = (el.innerText || el.textContent || '').trim();",
      "var recalculating = el.classList && el.classList.contains('recalculating');",
      "return !recalculating && text.length > 0;",
      "})()"
    ),
    jsonlite::toJSON(output_id, auto_unbox = TRUE)
  )
  e2e_wait_for_js(driver, script = script, timeout = timeout)
  e2e_wait_for_idle(driver, timeout = timeout)
  invisible(driver)
}

e2e_click_optional_input_id <- function(
    driver,
    input_id,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  script <- sprintf(
    paste(
      "var node = document.getElementById(%s);",
      "if (node) { node.click(); true; } else { false; }"
    ),
    jsonlite::toJSON(input_id, auto_unbox = TRUE)
  )
  clicked <- e2e_call_driver_method(driver, "get_js", script = script, required = FALSE)
  if (isTRUE(clicked)) {
    e2e_wait_for_idle(driver, timeout = timeout)
  }
  invisible(clicked)
}

e2e_set_input <- function(
    driver,
    input_id,
    value,
    wait = TRUE,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    allow_no_input_binding = FALSE,
    priority = c("input", "event")
) {
  priority <- match.arg(priority)
  # An input of a window or page drawn a moment ago is not bound yet, and a value set then is lost. An idle server does
  # not mean the browser has bound it.
  if (!allow_no_input_binding) {
    e2e_wait_for_element(driver, e2e_input_selector(input_id), "el.classList.contains('shiny-bound-input')", "bound",
      timeout)
  }
  args <- list(value)
  names(args) <- input_id
  args$wait_ <- wait
  args$timeout_ <- timeout
  args$allow_no_input_binding_ <- allow_no_input_binding
  args$priority_ <- priority
  do.call(driver$set_inputs, args)
  invisible(driver)
}

e2e_set_selectize_values <- function(
    driver,
    input_id,
    values,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    multiple = TRUE
) {
  input_js <- jsonlite::toJSON(input_id, auto_unbox = TRUE)
  values_js <- jsonlite::toJSON(as.character(values), auto_unbox = FALSE)
  multiple_js <- if (isTRUE(multiple)) "true" else "false"
  set_script <- sprintf(
    paste(
      "(function(){",
      "var inputId = %s;",
      "var values = %s.map(String);",
      "var multiple = %s;",
      "var payload = multiple ? values : (values.length > 0 ? values[0] : '');",
      "var el = document.getElementById(inputId);",
      "if (!el) { return false; }",
      "if (el.selectize) {",
      "values.forEach(function(value) {",
      "if (!Object.prototype.hasOwnProperty.call(el.selectize.options, value)) {",
      "el.selectize.addOption({ value: value, label: value, text: value });",
      "}",
      "});",
      "el.selectize.setValue(payload, false);",
      "el.selectize.refreshOptions(false);",
      "} else {",
      "Array.from(el.options).forEach(function(option) {",
      "option.selected = values.indexOf(String(option.value)) !== -1;",
      "});",
      "values.forEach(function(value) {",
      "if (!Array.from(el.options).some(function(option) { return String(option.value) === value; })) {",
      "var option = new Option(value, value, true, true);",
      "el.add(option);",
      "}",
      "});",
      "el.dispatchEvent(new Event('change', { bubbles: true }));",
      "}",
      "if (window.Shiny && Shiny.setInputValue) {",
      "Shiny.setInputValue(inputId, payload, { priority: 'event' });",
      "}",
      "return true;",
      "})()"
    ),
    input_js,
    values_js,
    multiple_js
  )
  value_script <- sprintf(
    paste(
      "(function(){",
      "var inputId = %s;",
      "var expected = %s.map(String);",
      "var el = document.getElementById(inputId);",
      "if (!el) { return false; }",
      "var actual = [];",
      "if (el.selectize) {",
      "actual = el.selectize.getValue();",
      "actual = Array.isArray(actual) ? actual.map(String) : [String(actual)];",
      "} else {",
      "actual = Array.from(el.selectedOptions).map(function(option) { return String(option.value); });",
      "}",
      "return actual.length === expected.length && expected.every(function(value) {",
      "return actual.indexOf(value) !== -1;",
      "});",
      "})()"
    ),
    input_js,
    values_js
  )

  e2e_wait_for_input_id(driver, input_id, timeout = timeout)
  e2e_call_driver_method(driver, "get_js", script = set_script)
  e2e_wait_for_js(driver, script = value_script, timeout = timeout)
  e2e_wait_for_idle(driver, timeout = timeout)
  invisible(driver)
}

e2e_selectize_option_values <- function(
    driver,
    input_id,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  input_js <- jsonlite::toJSON(input_id, auto_unbox = TRUE)
  script <- sprintf(
    paste(
      "(function(){",
      "var el = document.getElementById(%s);",
      "if (!el) { return []; }",
      "if (el.selectize) { return Object.keys(el.selectize.options || {}); }",
      "return Array.from(el.options).map(function(option) { return String(option.value); });",
      "})()"
    ),
    input_js
  )

  e2e_wait_for_input_id(driver, input_id, timeout = timeout)
  result <- e2e_call_driver_method(driver, "get_js", script = script, required = FALSE)
  as.character(unlist(result, use.names = FALSE))
}

e2e_wait_for_select_options <- function(
    driver,
    input_id,
    expected_values,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  input_js <- jsonlite::toJSON(input_id, auto_unbox = TRUE)
  values_js <- jsonlite::toJSON(as.character(expected_values), auto_unbox = FALSE)
  script <- sprintf(
    paste(
      "(function(){",
      "var el = document.getElementById(%s);",
      "if (!el) { return false; }",
      "var expected = %s.map(String);",
      "var values = [];",
      "if (el.selectize) {",
      "values = Object.keys(el.selectize.options || {}).map(String);",
      "} else {",
      "values = Array.from(el.options || []).map(function(option) { return String(option.value); });",
      "}",
      "return expected.every(function(value) { return values.indexOf(value) !== -1; });",
      "})()"
    ),
    input_js,
    values_js
  )

  e2e_wait_for_input_id(driver, input_id, timeout = timeout)
  e2e_wait_for_js(driver, script = script, timeout = timeout)
  e2e_selectize_option_values(driver, input_id, timeout = timeout)
}

e2e_match_available_values <- function(values, available) {
  values <- as.character(values)
  available <- as.character(available)
  if (length(available) == 0L) {
    return(values)
  }

  vapply(values, function(value) {
    exact <- available[available == value]
    if (length(exact) > 0L) {
      return(exact[[1L]])
    }

    case_insensitive <- available[tolower(available) == tolower(value)]
    if (length(case_insensitive) > 0L) {
      return(case_insensitive[[1L]])
    }

    suffix_match <- available[endsWith(tolower(available), paste0("_", tolower(value)))]
    if (length(suffix_match) > 0L) {
      return(suffix_match[[1L]])
    }

    value
  }, character(1), USE.NAMES = FALSE)
}

e2e_set_input_and_idle <- function(
    driver,
    input_id,
    value,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    priority = c("input", "event")
) {
  priority <- match.arg(priority)
  e2e_set_input(
    driver = driver,
    input_id = input_id,
    value = value,
    wait = FALSE,
    timeout = timeout,
    priority = priority
  )
  e2e_wait_for_idle(driver, timeout = timeout)
  invisible(driver)
}

# A file or a press sent to an import page whose inputs are not bound yet, or whose module server has not started, is
# lost, and the step then stays "pending" until the test times out. The module's stepper is drawn by its server.
e2e_wait_for_import_ready <- function(driver, input_id, timeout = 120000L) {
  omic <- sub("_workflow-.*$", "", input_id)
  script <- sprintf(paste0(
    "(function(){var steps=document.getElementById(%s), input=document.getElementById(%s);",
    "return !!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected() && steps && steps.children.length > 0",
    " && input && input.classList.contains('shiny-bound-input')",
    " && !document.documentElement.classList.contains('shiny-busy'));})()"),
    jsonlite::toJSON(paste0(omic, "_workflow-workflow_progress"), auto_unbox = TRUE),
    jsonlite::toJSON(input_id, auto_unbox = TRUE))
  e2e_wait_for_js(driver, script = script, timeout = timeout)
}

e2e_upload_file <- function(
    driver,
    input_id,
    path,
    wait = TRUE,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  if (!file.exists(path)) {
    stop(sprintf("Upload file does not exist: %s", path), call. = FALSE)
  }
  if (grepl("^(proteomics|metabolomics|lipidomics|transcriptomics)_workflow-(setup_import|import)-", input_id)) {
    e2e_wait_for_import_ready(driver, input_id, timeout = max(timeout, 120000L))
  }
  args <- list(path)
  names(args) <- input_id
  args$wait_ <- wait
  args$timeout_ <- timeout
  # The driver waits for any two output messages, not for this file. This input's own progress bar says when the upload
  # is over: complete, or an error (a refused file goes on, as before). An earlier file's text is cleared first.
  bar <- sprintf("var p=document.getElementById(%s), b=p && p.querySelector('.progress-bar');",
    jsonlite::toJSON(paste0(input_id, "_progress"), auto_unbox = TRUE))
  on_bar <- function(code) paste0("(function(){", bar, code, "})()")
  has_bar <- isTRUE(wait) && isTRUE(e2e_call_driver_method(driver, "get_js", required = FALSE, script = on_bar(paste0(
    "if (!b) return false; b.textContent=''; b.style.width='0%'; b.classList.remove('progress-bar-danger');",
    " b.dataset.e2eUpload='1'; return true;"))))
  do.call(driver$upload_file, args)
  if (has_bar) {
    limit <- max(timeout, 120000L)
    # A bar drawn anew since then has no mark: nothing more can be told from it.
    tryCatch(e2e_wait_for_js(driver, script = on_bar(paste0("return !b || !b.dataset.e2eUpload ||",
      " b.textContent==='Upload complete' || b.classList.contains('progress-bar-danger');")), timeout = limit),
      error = function(e) {
        shown <- tryCatch(e2e_call_driver_method(driver, "get_js", script = on_bar("return b ? b.style.width : 'no bar';")),
          error = function(e) "unknown")
        stop(sprintf("Timed out after %.0f s: the upload of '%s' to %s has not ended; it stands at %s.\n%s", limit / 1000,
          basename(path), input_id, paste(as.character(shown), collapse = " "), e2e_app_state(driver)), call. = FALSE)
      })
  }
  invisible(driver)
}

e2e_input_id <- function(omic, step, input) {
  if (!omic %in% .E2E_VALID_OMICS) {
    stop(sprintf("Unsupported omic: %s", omic), call. = FALSE)
  }

  step_id <- switch(
    step,
    import = switch(
      omic,
      proteomics = "setup_import",
      metabolomics = "import",
      lipidomics = "import",
      transcriptomics = "import"
    ),
    design = switch(
      omic,
      proteomics = "design_matrix",
      metabolomics = "design",
      lipidomics = "design",
      transcriptomics = "design"
    ),
    qc = switch(
      omic,
      proteomics = "quality_control",
      metabolomics = "qc",
      lipidomics = "qc",
      transcriptomics = "qc"
    ),
    norm = switch(
      omic,
      proteomics = "normalization",
      metabolomics = "norm",
      lipidomics = "norm",
      transcriptomics = "norm"
    ),
    da = switch(
      omic,
      proteomics = "differential_expression",
      metabolomics = "de",
      lipidomics = "de",
      transcriptomics = "de"
    ),
    enrich = switch(
      omic,
      proteomics = "enrichment_analysis",
      metabolomics = "enrichment",
      lipidomics = "enrichment",
      transcriptomics = "enrichment"
    ),
    summary = switch(
      omic,
      proteomics = "session_summary",
      metabolomics = "summary",
      lipidomics = "summary",
      transcriptomics = "summary"
    ),
    stop(sprintf("Unsupported workflow step: %s", step), call. = FALSE)
  )

  paste0(omic, "_workflow-", step_id, "-", input)
}

e2e_lane_seed_path <- function(lane, fixture_root = .e2e_fixture_root()) {
  normalizePath(
    file.path(fixture_root, lane$fixture_dir, lane$seed_file),
    mustWork = TRUE
  )
}

e2e_lane_design_path <- function(lane, fixture_root = .e2e_fixture_root()) {
  normalizePath(
    file.path(fixture_root, lane$fixture_dir, "design.tsv"),
    mustWork = TRUE
  )
}

e2e_project_base_dir <- function(project_dir, experiment_label) {
  file.path(normalizePath(project_dir, mustWork = TRUE), experiment_label)
}

e2e_proteomics_project_paths <- function(project_dir, experiment_label) {
  base_dir <- e2e_project_base_dir(project_dir, experiment_label)
  list(
    base_dir = base_dir,
    source_dir = file.path(base_dir, "scripts", "proteomics"),
    data_dir = file.path(base_dir, "data", "proteomics"),
    results_dir = file.path(base_dir, "results", "proteomics"),
    results_summary_dir = file.path(base_dir, "results_summary", "proteomics"),
    da_output_dir = file.path(base_dir, "results", "proteomics", "da_proteins"),
    pathway_dir = file.path(base_dir, "results", "proteomics", "pathway_enrichment")
  )
}

# KIT-101 F-28: the proteomics lanes run offline (W2: no network in any lane). Each lane places the entry suite's
# UniProt cache (guiEntryInstallUniprotCache, helper-gui-entry.R) before its import; this asserts that the design step
# read it and did not query UniProt.
e2e_assert_no_uniprot_network <- function(driver) {
  messages <- as.character(unlist(driver$get_logs(), use.names = FALSE))
  testthat::expect_true(
    any(grepl("Cache hit, loading from cache", messages, fixed = TRUE)) &&
      !any(grepl("Fetching UniProt annotations", messages, fixed = TRUE)),
    info = "the design step must read the installed UniProt cache and not query the UniProt REST API"
  )
  invisible(driver)
}

e2e_metabolomics_project_paths <- function(project_dir, experiment_label) {
  base_dir <- e2e_project_base_dir(project_dir, experiment_label)
  list(
    base_dir = base_dir,
    source_dir = file.path(base_dir, "scripts", "metabolomics"),
    data_dir = file.path(base_dir, "data", "metabolomics"),
    results_dir = file.path(base_dir, "results", "metabolomics"),
    results_summary_dir = file.path(base_dir, "results_summary", "metabolomics"),
    da_output_dir = file.path(base_dir, "results", "metabolomics", "da_metabolites"),
    publication_graphs_dir = file.path(base_dir, "results", "metabolomics", "publication_graphs"),
    metabolite_qc_dir = file.path(base_dir, "results", "metabolomics", "metabolite_qc"),
    pathway_dir = file.path(base_dir, "results", "metabolomics", "pathway_enrichment")
  )
}

e2e_lipidomics_project_paths <- function(project_dir, experiment_label) {
  base_dir <- e2e_project_base_dir(project_dir, experiment_label)
  list(
    base_dir = base_dir,
    source_dir = file.path(base_dir, "scripts", "lipidomics"),
    data_dir = file.path(base_dir, "data", "lipidomics"),
    results_dir = file.path(base_dir, "results", "lipidomics"),
    results_summary_dir = file.path(base_dir, "results_summary", "lipidomics"),
    da_output_dir = file.path(base_dir, "results", "lipidomics", "da_lipids"),
    publication_graphs_dir = file.path(base_dir, "results", "lipidomics", "publication_graphs"),
    lipid_qc_dir = file.path(base_dir, "results", "lipidomics", "lipid_qc"),
    pathway_dir = file.path(base_dir, "results", "lipidomics", "pathway_enrichment")
  )
}

e2e_assert_project_dirs_exist <- function(
    paths,
    required = c(
      "base_dir",
      "source_dir",
      "data_dir",
      "results_dir",
      "results_summary_dir",
      "da_output_dir"
    )
) {
  for (name in required) {
    testthat::expect_true(
      dir.exists(paths[[name]]),
      info = sprintf("Expected project directory '%s' to exist at %s", name, paths[[name]])
    )
  }
  invisible(paths)
}

e2e_seed_report_template <- function(lane, project_base_dir) {
  source <- normalizePath(
    file.path(.e2e_fixture_root(), "report_templates", lane$report_template),
    mustWork = TRUE
  )
  dest_dir <- file.path(project_base_dir, "scripts", lane$omic_type)
  if (!dir.exists(dest_dir)) {
    dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  }
  dest <- file.path(dest_dir, lane$report_template)
  file.copy(source, dest, overwrite = TRUE)
  e2e_assert_file_nonempty(dest)
}

# KIT-101 F-21: the proteomics session export is the native archive (runDIANativeSessionExport), not the legacy
# filtered_session_data_latest.rds. The archive the latest pointer names exists, is non-empty and has the pointer's
# bytes and sha256; the export's summary names the same archive. `session_data` holds the summary's data fields.
e2e_assert_prot_filtered_session_artifacts <- function(project_base_dir) {
  source_dir <- file.path(project_base_dir, "scripts", "proteomics")
  latest <- file.path(source_dir, "filtered_session_latest.json")
  summary <- file.path(source_dir, "filtered_session_summary.txt")

  e2e_assert_file_nonempty(latest)
  e2e_assert_file_nonempty(summary)

  pointer <- jsonlite::read_json(latest)
  testthat::expect_identical(pointer$schema, "multischolar.dia_native_latest.v1")
  testthat::expect_identical(pointer$status, "complete")
  testthat::expect_match(pointer$archive, "^filtered_session_[0-9]{8}_[0-9]{6}_native-export-[A-Za-z0-9_-]+[.]msdia[.]tar$")
  archive <- file.path(source_dir, pointer$archive)
  e2e_assert_file_nonempty(archive)
  testthat::expect_equal(file.info(archive)$size, as.numeric(pointer$bytes))
  testthat::expect_identical(digest::digest(file = archive, algo = "sha256"), pointer$sha256)

  lines <- readLines(summary, warn = FALSE)
  field <- function(label) {
    pattern <- paste0("^(- )?", label, ": ")
    sub(pattern, "", grep(pattern, lines, value = TRUE)[1L])
  }
  testthat::expect_identical(field("Session File"), pointer$archive)
  session_data <- list(workflow_type = field("Workflow Type"), report_template = field("Report Template"),
    final_protein_count = as.integer(field("Proteins")), final_sample_count = as.integer(field("Samples")),
    limpa_applied = identical(field("limpa DPC-Quant"), "yes"))

  invisible(list(archive = archive, latest = latest, summary = summary, session_data = session_data))
}

e2e_assert_metab_filtered_session_artifacts <- function(project_base_dir, expected_assays = NULL) {
  source_dir <- file.path(project_base_dir, "scripts", "metabolomics")
  latest <- file.path(source_dir, "metab_filtered_session_data_latest.rds")
  summary <- file.path(source_dir, "metab_filtered_session_summary.txt")

  e2e_assert_file_nonempty(latest)
  e2e_assert_file_nonempty(summary)

  session_data <- readRDS(latest)
  testthat::expect_identical(session_data$omic_type, "metabolomics")
  testthat::expect_true("r6_current_state_name" %in% names(session_data))
  testthat::expect_true("current_s4_object" %in% names(session_data))
  testthat::expect_true("assay_names" %in% names(session_data))
  testthat::expect_true(isTRUE(session_data$normalization_complete))
  testthat::expect_true(isTRUE(session_data$correlation_filtering_complete))
  testthat::expect_identical(session_data$normalization_method, "none")
  testthat::expect_identical(session_data$ruv_mode, "skip")
  testthat::expect_false(isTRUE(session_data$itsd_applied))
  if (!is.null(expected_assays)) {
    testthat::expect_setequal(session_data$assay_names, unlist(expected_assays))
  }

  invisible(list(latest = latest, summary = summary, session_data = session_data))
}

e2e_assert_lipid_filtered_session_artifacts <- function(project_base_dir, expected_assays = NULL) {
  source_dir <- file.path(project_base_dir, "scripts", "lipidomics")
  latest <- file.path(source_dir, "lipid_filtered_session_data_latest.rds")
  summary <- file.path(source_dir, "lipid_filtered_session_summary.txt")

  e2e_assert_file_nonempty(latest)
  e2e_assert_file_nonempty(summary)

  session_data <- readRDS(latest)
  testthat::expect_identical(session_data$omic_type, "lipidomics")
  testthat::expect_true("r6_current_state_name" %in% names(session_data))
  testthat::expect_true("current_s4_object" %in% names(session_data))
  testthat::expect_true("assay_names" %in% names(session_data))
  testthat::expect_true(isTRUE(session_data$normalization_complete))
  testthat::expect_true(isTRUE(session_data$correlation_filtering_complete))
  testthat::expect_identical(session_data$normalization_method, "none")
  testthat::expect_identical(session_data$ruv_mode, "skip")
  testthat::expect_false(isTRUE(session_data$itsd_applied))
  if (!is.null(expected_assays)) {
    testthat::expect_setequal(session_data$assay_names, unlist(expected_assays))
  }

  invisible(list(latest = latest, summary = summary, session_data = session_data))
}

# The upload is over before the file is read: a choice set before the list holds it is silently dropped.
e2e_wait_for_option <- function(driver, input_id, value, timeout = 120000L) {
  e2e_wait_for_js(driver, script = sprintf(
    "(function(){var s=document.getElementById(%s); return !!(s && s.selectize && s.selectize.options[%s]);})()",
    jsonlite::toJSON(input_id, auto_unbox = TRUE), jsonlite::toJSON(value, auto_unbox = TRUE)), timeout = timeout)
}

e2e_upload_lane_inputs <- function(driver, lane) {
  seed_path <- e2e_lane_seed_path(lane)
  omic <- lane$omic_type

  if (identical(omic, "proteomics")) {
    e2e_upload_file(
      driver,
      e2e_input_id("proteomics", "import", "search_results_standard"),
      seed_path
    )
    if (!is.null(lane$fasta_file)) {
      fasta_path <- normalizePath(
        file.path(.e2e_fixture_root(), lane$fixture_dir, lane$fasta_file),
        mustWork = TRUE
      )
      e2e_upload_file(
        driver,
        e2e_input_id("proteomics", "import", "fasta_file_standard"),
        fasta_path
      )
    }
    e2e_set_input(
      driver,
      e2e_input_id("proteomics", "import", "format_override"),
      lane$import_tool
    )
    return(invisible(driver))
  }

  if (identical(omic, "metabolomics")) {
    metab_import <- function(input) e2e_input_id("metabolomics", "import", input)
    assay_names <- unlist(lane$assays)
    assay_names <- assay_names[!is.na(assay_names) & nzchar(assay_names)]

    if (length(assay_names) > 0L) {
      e2e_set_input_and_idle(driver, metab_import("assay1_name"), assay_names[[1]])
    }
    e2e_set_input_and_idle(
      driver,
      metab_import("vendor_format"),
      lane$import_tool
    )
    e2e_upload_file(
      driver,
      metab_import("assay1_file_std"),
      seed_path
    )

    if (!is.null(lane$assay2_file) && length(assay_names) >= 2L) {
      assay2_path <- normalizePath(
        file.path(.e2e_fixture_root(), lane$fixture_dir, lane$assay2_file),
        mustWork = TRUE
      )
      e2e_set_input_and_idle(driver, metab_import("assay2_name"), assay_names[[2]])
      e2e_upload_file(
        driver,
        metab_import("assay2_file_std"),
        assay2_path
      )
    }

    if (identical(lane$import_tool, "custom")) {
      e2e_wait_for_option(driver, metab_import("metabolite_id_col_custom"), "Feature.Name")
      e2e_set_input_and_idle(driver, metab_import("metabolite_id_col_custom"), "Feature.Name")
      e2e_set_input_and_idle(driver, metab_import("annotation_col_custom"), "")
      e2e_set_input_and_idle(driver, metab_import("sample_cols_pattern"), "^(WT|KO)_")
      e2e_set_input_and_idle(driver, metab_import("is_pattern"), "^ITSD|_d[0-9]+$")
      e2e_set_input_and_idle(driver, metab_import("sanitize_names"), FALSE)
    }

    return(invisible(driver))
  }

  if (identical(omic, "lipidomics")) {
    lipid_import <- function(input) e2e_input_id("lipidomics", "import", input)
    assay_names <- unlist(lane$assays)
    assay_names <- assay_names[!is.na(assay_names) & nzchar(assay_names)]

    if (length(assay_names) > 0L) {
      e2e_set_input_and_idle(driver, lipid_import("assay1_name"), assay_names[[1]])
    }
    e2e_set_input_and_idle(
      driver,
      lipid_import("vendor_format"),
      lane$import_tool
    )
    e2e_upload_file(
      driver,
      lipid_import("assay1_file_std"),
      seed_path
    )

    if (!is.null(lane$assay2_file) && length(assay_names) >= 2L) {
      assay2_path <- normalizePath(
        file.path(.e2e_fixture_root(), lane$fixture_dir, lane$assay2_file),
        mustWork = TRUE
      )
      e2e_set_input_and_idle(driver, lipid_import("assay2_name"), assay_names[[2]])
      e2e_upload_file(
        driver,
        lipid_import("assay2_file_std"),
        assay2_path
      )
    }

    e2e_set_input_and_idle(
      driver,
      lipid_import("sanitize_names"),
      FALSE
    )
    return(invisible(driver))
  }

  stop(sprintf("Unsupported lane omic_type: %s", omic), call. = FALSE)
}

e2e_select_omics <- function(
    driver,
    omics,
    assert_digest = FALSE,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  bad_omics <- setdiff(omics, .E2E_VALID_OMICS)
  if (length(bad_omics) > 0L) {
    stop(
      sprintf("Unsupported omics requested: %s", paste(bad_omics, collapse = ", ")),
      call. = FALSE
    )
  }

  for (omic in omics) {
    e2e_click_testid(driver, paste0("tile-", omic), timeout = timeout)
  }

  if (isTRUE(assert_digest)) {
    e2e_assert_state_digest(
      driver,
      selected_omics = omics,
      timeout = timeout
    )
  }

  invisible(driver)
}

e2e_complete_project_setup <- function(
    driver,
    experiment_label,
    project_dir,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  if (!dir.exists(project_dir)) {
    stop(sprintf("project_dir does not exist: %s", project_dir), call. = FALSE)
  }

  e2e_click_testid(driver, "btn-start-analysis", timeout = timeout)
  # The setup window is drawn after the press: typing waits until its boxes are shown and bound.
  e2e_wait_for_js(driver, paste0("(function(){var e=document.getElementById('experiment_label');",
    "return !!e && e.offsetParent !== null && !!window.jQuery(e).data('shinyInputBinding');})()"), timeout = timeout)
  e2e_set_input(driver, "experiment_label", experiment_label, timeout = timeout)
  e2e_set_input(driver, "project_dir", normalizePath(project_dir), timeout = timeout)
  e2e_click_testid(driver, "btn-confirm-setup", timeout = timeout)
  invisible(driver)
}

e2e_switch_workflow_tab <- function(driver, omic, tab_value, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  input <- switch(
    omic,
    proteomics = "proteomics_workflow-workflow_tabs",
    metabolomics = "metabolomics_workflow-metabolomics_tabs",
    lipidomics = "lipidomics_workflow-lipidomics_tabs",
    transcriptomics = "transcriptomics_workflow-transcriptomics_tabs",
    stop(sprintf("Unsupported omic: %s", omic), call. = FALSE)
  )
  ui_value <- switch(
    omic,
    proteomics = c(
      setup_import = "setup",
      design_matrix = "design",
      quality_control = "qc",
      normalization = "normalization",
      differential_expression = "da",
      enrichment_analysis = "enrichment",
      session_summary = "session_summary"
    )[[tab_value]] %||% tab_value,
    tab_value
  )
  input_js <- jsonlite::toJSON(input, auto_unbox = TRUE)
  value_js <- jsonlite::toJSON(ui_value, auto_unbox = TRUE)
  exists_script <- sprintf(
    "(function(){var tabs=document.getElementById(%s);return !!(tabs && tabs.querySelector('a[data-value=\"' + %s + '\"]'));})()",
    input_js,
    value_js
  )
  click_script <- sprintf(
    "(function(){var tabs=document.getElementById(%s);var tab=tabs && tabs.querySelector('a[data-value=\"' + %s + '\"]');if(!tab){return false;}tab.click();return true;})()",
    input_js,
    value_js
  )
  e2e_wait_for_js(driver, script = exists_script, timeout = timeout)
  e2e_call_driver_method(driver, "get_js", script = click_script, required = FALSE)
  e2e_wait_for_idle(driver, timeout = timeout)
  invisible(driver)
}

e2e_click_process_import <- function(driver, omic) {
  test_id <- switch(
    omic,
    proteomics = "prot-import-process",
    metabolomics = "metab-import-process",
    lipidomics = "lipid-import-process",
    stop(sprintf("Unsupported omic: %s", omic), call. = FALSE)
  )
  e2e_click_testid(driver, test_id)
}

# With an analysis open, an import or a folder of another project asks first: answer it when it asks.
e2e_answer_start_again <- function(driver, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  # The question arrives after the press has reached the server.
  Sys.sleep(3)
  e2e_wait_for_idle(driver, timeout = timeout)
  asked <- isTRUE(driver$get_js(
    paste0("(function(){var b=document.querySelector('[id$=\"reimport_confirm\"], [id$=\"foreign_design_confirm\"]');",
      " if (b) b.click(); return !!b;})()")))
  if (asked) {
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = timeout)
  }
  message("start-again question answered: ", asked, "; page says: ", substr(as.character(driver$get_js(paste0(
    "Array.from(document.querySelectorAll('.modal-body, .shiny-notification')).map(function(e){return e.innerText;})",
    ".join(' | ')"))), 1L, 600L))
  invisible(asked)
}

e2e_click_norm_export <- function(driver, omic) {
  test_id <- switch(
    omic,
    proteomics = "prot-norm-export-session",
    metabolomics = "metab-norm-export-session",
    lipidomics = "lipid-norm-export-session",
    stop(sprintf("Unsupported omic: %s", omic), call. = FALSE)
  )
  # The button is off until Apply or Skip has finished, and a click on a button that is off is lost.
  e2e_wait_for_js(driver, sprintf(paste0("(function() { var b = document.querySelector('[data-testid=\"%s\"]'); ",
    "return !!b && !b.disabled && !b.classList.contains('disabled'); })()"), test_id), timeout = 240000L)
  e2e_click_and_report_wait(driver, test_id)
}

# The click and the same 30 s wait as `e2e_click_testid()`. This wait has stopped when the press was queued behind a
# normalisation run still going and was carried out 42 to 58 s later, with its file and notice. When it fails, the state
# is written to the test's output, the app is given more time, and the test then fails with the first error all the same.
e2e_click_and_report_wait <- function(driver, test_id) {
  # When the page reports busy and idle, from before the click.
  try(driver$get_js(paste0("window.__busy=[]; window.__from=performance.now(); if (!window.__busyOn) { window.__busyOn=true;",
    "$(document).on('shiny:busy shiny:idle', function(e){window.__busy.push([e.type.slice(6),",
    "Math.round(performance.now()-window.__from)]);}); } true")), silent = TRUE)
  clicked <- Sys.time()
  failed <- tryCatch({
    e2e_call_driver_method(driver, "click", selector = e2e_selector(test_id))
    e2e_wait_for_idle(driver)
    NULL
  }, error = function(error) error)
  if (is.null(failed)) return(invisible(driver))
  e2e_report_stopped_wait(driver, test_id, clicked, failed)
  stop(failed)
}

e2e_report_stopped_wait <- function(driver, test_id, clicked, failed, waits = c(30, 60, 180, 300)) {
  elapsed <- function() round(as.numeric(difftime(Sys.time(), clicked, units = "secs")), 1)
  say <- function(...) cat("\nSTOPPEDWAIT", ..., "\n")
  show <- function(x) for (line in x) say("  ", substr(line, 1L, 300L))
  try_show <- function(expr) show(tryCatch(expr, error = function(e) paste("not readable:", conditionMessage(e))))
  say(test_id, "after", elapsed(), "s:", conditionMessage(failed))
  try_show(utils::capture.output(print(failed$parent)))
  files <- function() {
    found <- list.files(tempdir(), "[.]msdia[.]tar|session_data.*[.]rds|session_latest[.]json|[.]partial|[.]tmp$",
      recursive = TRUE, full.names = TRUE)
    found <- found[file.mtime(found) >= clicked - 2]
    if (!length(found)) return("no session file written or changed since the click")
    vapply(found, function(file) {
      readable <- tryCatch({
        if (grepl("[.]msdia[.]tar$", file)) paste("archive of", length(utils::untar(file, list = TRUE)), "entries")
        else if (grepl("[.]rds$", file)) paste("rds reads,", length(readRDS(file)), "fields")
        else if (grepl("[.]json$", file)) paste("json reads,", length(jsonlite::read_json(file)), "fields")
        else "not checked"
      }, error = function(e) paste("NOT READABLE:", conditionMessage(e)), warning = function(w) paste("NOT READABLE:",
        conditionMessage(w)))
      sprintf("%s (%.0f bytes, written %.1f s after the click): %s", sub(tempdir(), "", file, fixed = TRUE),
        file.size(file), as.numeric(difftime(file.mtime(file), clicked, units = "secs")), readable)
    }, character(1), USE.NAMES = FALSE)
  }
  state <- function() {
    say("at", elapsed(), "s")
    try_show(paste("page:", driver$get_js(paste0(
      "JSON.stringify({busy: document.documentElement.classList.contains('shiny-busy'), shown: Array.from(",
      "document.querySelectorAll('.shiny-notification, .modal-body, .progress-message, .progress-detail'))",
      ".map(function(e){return e.textContent.replace(/\\s+/g,' ').trim().slice(0,200);}),",
      "disconnected: !!document.getElementById('shiny-disconnected-overlay'),",
      "recalculating: Array.from(document.querySelectorAll('.recalculating')).map(function(e){return e.id;}).slice(0,10),",
      "busyIdleChanges: (window.__busy||[]).length, lastChanges: (window.__busy||[]).slice(-20)})"))))
    try_show(files())
    try_show(system("ps -eo pid,ppid,stat,pcpu,pmem,rss,etime,comm --sort=-pcpu | head -12", intern = TRUE))
    try_show(system("free -m; df -h /tmp", intern = TRUE))
  }
  state()
  for (wait in waits) {
    idle <- tryCatch({
      driver$wait_for_idle(duration = 200, timeout = wait * 1000)
      TRUE
    }, error = function(e) FALSE)
    say("waited up to", wait, "s more: idle", idle, "at", elapsed(), "s")
    state()
    if (idle) break
  }
  say("app log")
  try_show(utils::tail(utils::capture.output(print(driver$get_logs())), 250L))
  invisible(driver)
}

e2e_click_da_load_session <- function(driver, omic, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  test_id <- switch(
    omic,
    proteomics = "prot-da-load-session",
    metabolomics = "metab-da-load-session",
    lipidomics = "lipid-da-load-session",
    stop(sprintf("Unsupported omic: %s", omic), call. = FALSE)
  )
  e2e_click_testid(driver, test_id, timeout = timeout)
}

e2e_click_da_run <- function(driver, omic, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  if (identical(omic, "metabolomics")) {
    return(e2e_trigger_action_input_id(
      driver,
      e2e_input_id("metabolomics", "da", "run_da_analysis"),
      timeout = timeout
    ))
  }

  test_id <- switch(
    omic,
    proteomics = "prot-da-run",
    metabolomics = "metab-da-run",
    lipidomics = "lipid-da-run",
    stop(sprintf("Unsupported omic: %s", omic), call. = FALSE)
  )
  e2e_click_testid(driver, test_id, timeout = timeout)
}

e2e_click_summary_action <- function(driver, omic, action) {
  prefix <- switch(
    omic,
    proteomics = "prot",
    metabolomics = "metab",
    lipidomics = "lipid",
    stop(sprintf("Unsupported omic: %s", omic), call. = FALSE)
  )
  suffix <- switch(
    action,
    save_workflow_args = "summary-save-args",
    copy_publication = "summary-copy-publication",
    generate_report = "summary-generate-report",
    download_report = "summary-download-report",
    export_session = "summary-export-state",
    stop(sprintf("Unsupported summary action: %s", action), call. = FALSE)
  )
  e2e_click_testid(driver, paste(prefix, suffix, sep = "-"))
}

e2e_read_lane_design <- function(lane) {
  utils::read.table(
    e2e_lane_design_path(lane),
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    comment.char = "",
    quote = ""
  )
}

# The design table of the Design page as shown (its current page of rows), one row per sample, under the file's column names
# (the page words its headings, omicsDesignColumnHeads()).
e2e_design_table <- function(driver, table_id) {
  rows <- e2e_call_driver_method(driver, "get_js", script = sprintf(paste0(
    "(function(){var t=document.getElementById(%s); t=t&&(t.querySelector('.dataTables_scrollBody table')||t.querySelector('table'));",
    "if(!t){return '[]';} var h=Array.from(t.querySelectorAll('thead tr:last-child th'))",
    ".map(function(x){return x.textContent.trim();}); return JSON.stringify(Array.from(t.querySelectorAll('tbody tr')).filter(function(r){",
    "return r.children.length===h.length;}).map(function(r){var o={}; Array.from(r.children).forEach(function(c,i){if(h[i]){o[h[i]]=",
    "c.textContent.trim();}}); return o;}));})()"), jsonlite::toJSON(table_id, auto_unbox = TRUE)))
  table <- as.data.frame(jsonlite::fromJSON(as.character(rows)))
  words <- c(Sample = "Run", Group = "group", "Factor 1" = "factor1", "Factor 2" = "factor2", "Factor 3" = "factor3",
    "Biological replicate" = "replicates", "Technical replicate" = "tech_reps", Batch = "batch",
    "Sample type" = "sample_role")
  shown <- names(table) %in% names(words)
  names(table)[shown] <- unname(words[names(table)[shown]])
  table
}

# Every Assign of a design helper reached the design table: `assigned` is the list of samples by group; each of them must be
# listed, by name, with that group. Read after the last Assign, not between two of them: a wait there would hide a page
# that loses the next choice.
e2e_expect_assigned <- function(driver, builder, assigned, timeout = 60000L) {
  want <- stats::setNames(rep(names(assigned), lengths(assigned)), unlist(assigned, use.names = FALSE))
  # the table shows ten rows a page: all of them for the check, then as before
  rows <- function(n) e2e_call_driver_method(driver, "get_js", script = sprintf(paste0(
    "(function(){var t=document.getElementById(%2$s); t=t&&(t.querySelector('.dataTables_scrollBody table')||t.querySelector('table'));",
    "if(t&&$(t).DataTable().page.len()!==%1$d){$(t).DataTable().page.len(%1$d).draw();} return true;})()"), n, jsonlite::toJSON(builder("data_table"), auto_unbox = TRUE)))
  shows <- function(table) identical(as.character(table$group[match(names(want), table$Run)]), unname(want))
  # a table drawn again meanwhile is back at ten rows
  table <- e2e_read_until(function() {
    rows(1000L)
    e2e_design_table(driver, builder("data_table"))
  }, shows, timeout)
  if (!shows(table)) stop("The design table does not show every assignment. Expected: ", paste(names(want), want, sep = "=",
    collapse = ", "), ". Shown: ", paste(table$Run, table$group, sep = "=", collapse = ", "), call. = FALSE)
  rows(10L)
  invisible(table)
}

e2e_complete_prot_design_from_manifest <- function(
    driver,
    lane,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    listed = TRUE
) {
  design <- e2e_read_lane_design(lane)
  groups <- unique(design$group)
  builder <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))

  e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
  e2e_wait_for_selector(driver, "prot-tab-design", timeout = timeout)

  e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
  for (group in groups) {
    e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = timeout)
    e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
  }

  e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
  available_runs <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
  assigned <- list()
  for (group in groups) {
    group_design <- design[design$group == group, , drop = FALSE]
    selected_runs <- e2e_match_available_values(group_design$sample, available_runs)
    assigned[[group]] <- selected_runs
    e2e_set_selectize_values(driver, builder("selected_runs"), selected_runs, timeout = timeout)
    e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
    e2e_set_selectize_values(
      driver,
      builder("factor1_select"),
      group,
      timeout = timeout,
      multiple = FALSE
    )
    e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
  }
  e2e_expect_assigned(driver, builder, assigned)

  # a lane without comparisons saves the design as it is: every pair of groups is then compared
  if (!length(lane$expected_contrasts)) {
    e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
    return(invisible(driver))
  }

  contrast <- lane$expected_contrasts[[1]]
  contrast_parts <- strsplit(contrast, "_vs_", fixed = TRUE)[[1]]
  if (length(contrast_parts) != 2L) {
    stop(sprintf("Unsupported expected_contrasts format: %s", contrast), call. = FALSE)
  }

  e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
  # A late refresh of these two boxes after a design change empties a choice already made: choose once they are still.
  e2e_wait_for_js(driver, sprintf(paste0("(function(){var e=[%s,%s].map(function(i){return document.getElementById(i);});",
    "var now=e.map(function(x){return x.innerHTML;}).join('|'); if(window.__seen!==now){window.__seen=now; window.__since=Date.now();}",
    "return Date.now()-window.__since>3000;})()"), jsonlite::toJSON(builder("contrast_group1"), auto_unbox = TRUE),
    jsonlite::toJSON(builder("contrast_group2"), auto_unbox = TRUE)), timeout = timeout)
  contrast_choices <- e2e_selectize_option_values(driver, builder("contrast_group1"), timeout = timeout)
  contrast_group1 <- e2e_match_available_values(contrast_parts[[1]], contrast_choices)
  contrast_group2 <- e2e_match_available_values(contrast_parts[[2]], contrast_choices)
  e2e_set_selectize_values(
    driver,
    builder("contrast_group1"),
    contrast_group1,
    timeout = timeout,
    multiple = FALSE
  )
  e2e_set_selectize_values(
    driver,
    builder("contrast_group2"),
    contrast_group2,
    timeout = timeout,
    multiple = FALSE
  )
  e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
  # The comparison is listed before Save.
  if (listed) e2e_wait_for_js(driver, sprintf("(document.getElementById(%s)||{}).textContent.indexOf(%s)!==-1",
    jsonlite::toJSON(builder("defined_contrasts_display"), auto_unbox = TRUE),
    jsonlite::toJSON(contrast_group1, auto_unbox = TRUE)), timeout = timeout)
  e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
  invisible(driver)
}

# The proteomics design saved as above, for a caller that holds back the Add Contrast press in the browser: the
# comparison is then never listed, so Save is pressed without waiting for it.
e2e_complete_prot_design_without_comparisons <- function(driver, lane, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  e2e_complete_prot_design_from_manifest(driver, lane, timeout = timeout, listed = FALSE)
}

e2e_complete_metab_design_from_manifest <- function(
    driver,
    lane,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  design <- e2e_read_lane_design(lane)
  groups <- unique(design$group)
  builder <- function(input) e2e_input_id("metabolomics", "design", paste0("builder-", input))

  e2e_switch_workflow_tab(driver, "metabolomics", "design", timeout = timeout)
  e2e_wait_for_selector(driver, "metab-tab-design", timeout = timeout)

  e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
  for (group in groups) {
    e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = timeout)
    e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
  }

  e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
  available_runs <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
  assigned <- list()
  for (group in groups) {
    group_design <- design[design$group == group, , drop = FALSE]
    selected_runs <- e2e_match_available_values(group_design$sample, available_runs)
    assigned[[group]] <- selected_runs
    e2e_set_selectize_values(driver, builder("selected_runs"), selected_runs, timeout = timeout)
    e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
    e2e_set_selectize_values(
      driver,
      builder("factor1_select"),
      group,
      timeout = timeout,
      multiple = FALSE
    )
    e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
  }
  e2e_expect_assigned(driver, builder, assigned)

  contrast <- lane$expected_contrasts[[1]]
  contrast_parts <- strsplit(contrast, "_vs_", fixed = TRUE)[[1]]
  if (length(contrast_parts) != 2L) {
    stop(sprintf("Unsupported expected_contrasts format: %s", contrast), call. = FALSE)
  }

  e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
  contrast_choices <- e2e_selectize_option_values(driver, builder("contrast_group1"), timeout = timeout)
  contrast_group1 <- e2e_match_available_values(contrast_parts[[1]], contrast_choices)
  contrast_group2 <- e2e_match_available_values(contrast_parts[[2]], contrast_choices)
  e2e_set_selectize_values(
    driver,
    builder("contrast_group1"),
    contrast_group1,
    timeout = timeout,
    multiple = FALSE
  )
  e2e_set_selectize_values(
    driver,
    builder("contrast_group2"),
    contrast_group2,
    timeout = timeout,
    multiple = FALSE
  )
  e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
  e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
  invisible(driver)
}

e2e_complete_lipid_design_from_manifest <- function(
    driver,
    lane,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  design <- e2e_read_lane_design(lane)
  groups <- unique(design$group)
  builder <- function(input) e2e_input_id("lipidomics", "design", paste0("builder-", input))

  e2e_switch_workflow_tab(driver, "lipidomics", "design", timeout = timeout)
  e2e_wait_for_selector(driver, "lipid-tab-design", timeout = timeout)

  e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
  for (group in groups) {
    e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = timeout)
    e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
  }

  e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
  available_runs <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
  assigned <- list()
  for (group in groups) {
    group_design <- design[design$group == group, , drop = FALSE]
    selected_runs <- e2e_match_available_values(group_design$sample, available_runs)
    assigned[[group]] <- selected_runs
    e2e_set_selectize_values(driver, builder("selected_runs"), selected_runs, timeout = timeout)
    e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
    e2e_set_selectize_values(
      driver,
      builder("factor1_select"),
      group,
      timeout = timeout,
      multiple = FALSE
    )
    e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
  }
  e2e_expect_assigned(driver, builder, assigned)

  contrast <- lane$expected_contrasts[[1]]
  contrast_parts <- strsplit(contrast, "_vs_", fixed = TRUE)[[1]]
  if (length(contrast_parts) != 2L) {
    stop(sprintf("Unsupported expected_contrasts format: %s", contrast), call. = FALSE)
  }

  e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
  contrast_choices <- e2e_selectize_option_values(driver, builder("contrast_group1"), timeout = timeout)
  contrast_group1 <- e2e_match_available_values(contrast_parts[[1]], contrast_choices)
  contrast_group2 <- e2e_match_available_values(contrast_parts[[2]], contrast_choices)
  e2e_set_selectize_values(
    driver,
    builder("contrast_group1"),
    contrast_group1,
    timeout = timeout,
    multiple = FALSE
  )
  e2e_set_selectize_values(
    driver,
    builder("contrast_group2"),
    contrast_group2,
    timeout = timeout,
    multiple = FALSE
  )
  e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
  e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
  invisible(driver)
}

e2e_run_prot_dia_qc <- function(
    driver,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    replicate_column = NULL,
    protein_min_groups = 1
) {
  qc <- function(input) e2e_input_id("proteomics", "qc", input)

  peptide_steps <- list(
    list(tab = "Q-Value Filter", action = "peptide_qc-qvalue_filter-apply_qvalue_filter", state = "qvalue_filtered"),
    list(tab = "Precursor Rollup", action = "peptide_qc-rollup-apply_rollup", state = "precursor_rollup"),
    list(tab = "Intensity Filter", action = "peptide_qc-intensity_filter-apply_intensity_filter", state = "intensity_filtered", configure = function() {
      e2e_set_input_and_idle(driver, qc("peptide_qc-intensity_filter-use_strict_mode"), FALSE, timeout = timeout)
      e2e_set_input_and_idle(driver, qc("peptide_qc-intensity_filter-min_reps_per_group"), 1, timeout = timeout)
      e2e_set_input_and_idle(driver, qc("peptide_qc-intensity_filter-min_groups"), 1, timeout = timeout)
      e2e_set_input_and_idle(driver, qc("peptide_qc-intensity_filter-intensity_cutoff_percentile"), 0.1, timeout = timeout)
    }),
    list(tab = "Protein Peptides", action = "peptide_qc-protein_peptide_filter-apply_protein_peptide_filter", state = "protein_peptide_filtered", configure = function() {
      e2e_set_input_and_idle(driver, qc("peptide_qc-protein_peptide_filter-min_peptides_per_protein"), 1, timeout = timeout)
      e2e_set_input_and_idle(driver, qc("peptide_qc-protein_peptide_filter-min_peptidoforms_per_protein"), 1, timeout = timeout)
    }),
    list(tab = "Sample Quality", action = "peptide_qc-sample_filter-apply_sample_filter", state = "sample_filtered", configure = function() {
      e2e_set_input_and_idle(driver, qc("peptide_qc-sample_filter-min_peptides_per_sample"), 1, timeout = timeout)
    }),
    list(tab = "Replicate Filter", action = "peptide_qc-replicate_filter-apply_replicate_filter", state = "replicate_filtered", configure = if (!is.null(replicate_column)) function() {
      e2e_set_input_and_idle(driver, qc("peptide_qc-replicate_filter-replicate_group_column"), replicate_column, timeout = timeout)
    }),
    list(tab = "Imputation", action = "peptide_qc-imputation-apply_imputation", state = "imputed", configure = function() {
      e2e_set_input_and_idle(driver, qc("peptide_qc-imputation-proportion_missing_values"), 1.0, timeout = timeout)
    })
  )

  protein_steps <- c(
    list(list(tab = "IQ Protein Rollup", action = "protein_qc-rollup-apply_iq_rollup", state = "protein_s4_created")),
    e2e_prot_protein_qc_steps(driver, timeout, min_groups = protein_min_groups)
  )

  e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
  e2e_wait_for_selector(driver, "prot-tab-qc", timeout = timeout)
  e2e_set_input_and_idle(driver, qc("qc_tabs_lfq"), "Peptide QC", timeout = timeout)
  for (step in peptide_steps) {
    e2e_set_input_and_idle(driver, qc("peptide_qc-peptide_filter_tabs"), step$tab, timeout = timeout)
    if (is.function(step$configure)) {
      step$configure()
    }
    e2e_click_input_id(driver, qc(step$action), timeout = timeout)
    e2e_wait_for_r6_state(driver, "proteomics", step$state, timeout = timeout)
  }

  e2e_set_input_and_idle(driver, qc("qc_tabs_lfq"), "Protein QC", timeout = timeout)
  e2e_run_prot_protein_qc_steps(driver, protein_steps, timeout)

  invisible(driver)
}

# KIT-180 (VAL-26): the four protein QC steps the DIA route (after its IQ rollup) and the TMT and LFQ routes share, in
# tab order, with the e2e lanes' permissive intensity settings and one core (the browser lanes prove the route, not the
# defaults). One list both helpers read, so the routes cannot drift.
e2e_prot_protein_qc_steps <- function(driver, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT, min_groups = 1) {
  qc <- function(input) e2e_input_id("proteomics", "qc", input)
  list(
    list(tab = "Accession Cleanup", action = "protein_qc-cleanup-apply_accession_cleanup", state = "protein_accession_cleaned"),
    list(tab = "Protein Intensity Filter", action = "protein_qc-intensity_filter-apply_protein_intensity_filter", state = "protein_intensity_filtered", configure = function() {
      e2e_set_input_and_idle(driver, qc("protein_qc-intensity_filter-use_strict_mode"), FALSE, timeout = timeout)
      e2e_set_input_and_idle(driver, qc("protein_qc-intensity_filter-min_reps_per_group"), 1, timeout = timeout)
      e2e_set_input_and_idle(driver, qc("protein_qc-intensity_filter-min_groups"), min_groups, timeout = timeout)
      e2e_set_input_and_idle(driver, qc("protein_qc-intensity_filter-proteins_intensity_cutoff_percentile"), 0.1, timeout = timeout)
    }),
    list(tab = "Duplicate Removal", action = "protein_qc-duplicate_removal-apply_duplicate_removal", state = "duplicates_removed"),
    list(tab = "Protein Replicate Filter", action = "protein_qc-replicate_filter-apply_protein_replicate_filter", state = "protein_replicate_filtered", configure = function() {
      e2e_set_input_and_idle(driver, qc("protein_qc-replicate_filter-parallel_cores"), 1, timeout = timeout)
    })
  )
}

# Each protein QC step: its sub-tab, its settings, its Apply, then a wait for its R6 state.
e2e_run_prot_protein_qc_steps <- function(driver, steps, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  qc <- function(input) e2e_input_id("proteomics", "qc", input)
  for (step in steps) {
    e2e_set_input_and_idle(driver, qc("protein_qc-protein_filter_tabs"), step$tab, timeout = timeout)
    if (is.function(step$configure)) {
      step$configure()
    }
    click_fn <- if (identical(step$action, "protein_qc-replicate_filter-apply_protein_replicate_filter")) {
      e2e_trigger_action_input_id
    } else {
      e2e_click_input_id
    }
    click_fn(driver, qc(step$action), timeout = timeout)
    e2e_wait_for_r6_state(driver, "proteomics", step$state, timeout = timeout)
  }
  invisible(driver)
}

# KIT-180 (VAL-26): the TMT and LFQ routes' protein-level QC: the one "Protein QC" group of `qc_tabs_tmt` and its four
# steps.
e2e_run_prot_protein_qc <- function(driver, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  qc <- function(input) e2e_input_id("proteomics", "qc", input)
  e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
  e2e_wait_for_selector(driver, "prot-tab-qc", timeout = timeout)
  e2e_set_input_and_idle(driver, qc("qc_tabs_tmt"), "Protein QC", timeout = timeout)
  e2e_run_prot_protein_qc_steps(driver, e2e_prot_protein_qc_steps(driver, timeout), timeout)
}

e2e_run_prot_dia_limpa_qc <- function(driver, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  # KIT-104 F-25: the DIA_LIMPA route's seven sub-tabs (getProtQc{Peptide,Protein}ModuleSpecs("DIA_LIMPA")) by the
  # journey driver's action ids (workflow_kit_driver.R), at their defaults as the entry lane runs them, each waited on
  # its R6 state. The lane waits on the route's last QC state, peptide_count_filtered, never on the QC tab status
  # (KIT-104 D12; P-16).
  qc <- function(input) e2e_input_id("proteomics", "qc", input)
  groups <- list(
    list(title = "Peptide QC", tabs = "peptide_qc-peptide_filter_tabs", steps = list(
      list(tab = "Q-Value Filter", action = "peptide_qc-qvalue_filter-apply_qvalue_filter", state = "qvalue_filtered"),
      list(tab = "Precursor Rollup", action = "peptide_qc-rollup-apply_rollup", state = "precursor_rollup"),
      list(tab = "Log2 Matrix", action = "peptide_qc-log2_matrix-apply_log2_matrix", state = "log2_matrix"),
      list(tab = "Peptide Accession Cleanup", action = "peptide_qc-accession_cleanup-apply_peptide_accession",
        state = "peptide_accession_cleaned"))),
    list(title = "Protein QC", tabs = "protein_qc-protein_filter_tabs", steps = list(
      list(tab = "DPC Quantification", action = "protein_qc-dpc_quant-apply_dpc_quant", state = "protein_dpc_quant"),
      list(tab = "Between-Sample Normalisation", action = "protein_qc-normalisation-apply_protein_normalisation",
        state = "protein_normalised"),
      list(tab = "Peptide Count Filter", action = "protein_qc-peptide_count-apply_peptide_count",
        state = "peptide_count_filtered"))))

  e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
  e2e_wait_for_selector(driver, "prot-tab-qc", timeout = timeout)
  for (group in groups) {
    e2e_set_input_and_idle(driver, qc("qc_tabs_lfq"), group$title, timeout = timeout)
    for (step in group$steps) {
      e2e_set_input_and_idle(driver, qc(group$tabs), step$tab, timeout = timeout)
      e2e_click_input_id(driver, qc(step$action), timeout = timeout)
      e2e_wait_for_r6_state(driver, "proteomics", step$state, timeout = timeout)
    }
  }
  invisible(driver)
}

# Chooses on the Normalization tab how unwanted variation is removed, with the tab's own control, as a user does.
# Every journey says which design it runs: none relies on the default or on the older radio. NULL leaves the choice the
# app ships with (the journeys that test the default).
# `ruv_k` types the number of factors, for a journey that must apply RUV where the estimate may be none.
e2e_choose_ruv_design <- function(driver, omic, design, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT, ruv_k = NULL) {
  if (is.null(design)) return(invisible(driver))
  id <- e2e_input_id(omic, "norm", "ruv_design")
  radio <- jsonlite::toJSON(sprintf("#%s input[value=\"%s\"]", id, design), auto_unbox = TRUE)
  e2e_wait_for_element(driver, e2e_input_selector(id), "el.classList.contains('shiny-bound-input')", "bound", timeout)
  e2e_wait_for_js(driver, sprintf("!!document.querySelector(%s) && !document.querySelector(%s).disabled", radio, radio),
    timeout = timeout)
  driver$get_js(sprintf("var r=document.querySelector(%s); if (r && !r.checked) r.click(); true", radio))
  e2e_wait_for_idle(driver, timeout = timeout)
  e2e_wait_for_js(driver, sprintf("!!document.querySelector(%s) && document.querySelector(%s).checked", radio, radio),
    timeout = timeout)
  if (!is.null(ruv_k)) {
    e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "ruv_k_rule"), "user", timeout = timeout)
    e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "ruv_k_user"), ruv_k, timeout = timeout)
  }
  invisible(driver)
}

# Run, Apply and Skip are waited for by what the tab says when its step has ended. A wait for idle does not say that: a
# press made while the step still runs is queued behind it and carried out when it ends (42 to 58 s later on a runner
# with RUV), so a later wait (the export's) would time the whole run. Each wait is at least four minutes.
e2e_wait_for_norm_step <- function(driver, omic, step, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  e2e_wait_for_element(driver, e2e_input_selector(e2e_input_id(omic, "norm", "norm_next_step")),
    sprintf("el.textContent.indexOf('Step %d of 2 done') >= 0", step), paste("at step", step, "of 2"),
    max(timeout, 240000L))
}

# Proteomics has no such line: its tab says it in a notice, which is gone after 10 s. The notices are written down from
# before the press: `e2e_note_notices()`, the press, `e2e_wait_for_noted()`.
e2e_note_notices <- function(driver) {
  e2e_call_driver_method(driver, "get_js", script = paste0(
    "window.__noted = []; clearInterval(window.__noting); window.__noting = setInterval(function() {",
    "document.querySelectorAll('.shiny-notification-content-text').forEach(function(c) {",
    "if (c.textContent && window.__noted.indexOf(c.textContent) < 0) window.__noted.push(c.textContent); }); }, 50); true"))
}

e2e_wait_for_noted <- function(driver, pattern, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  script <- sprintf("(window.__noted || []).some(function(t) { return new RegExp(%s).test(t); })",
    jsonlite::toJSON(pattern, auto_unbox = TRUE))
  tryCatch(e2e_wait_for_js(driver, script = script, timeout = max(timeout, 240000L)), error = function(e) {
    stop(sprintf("Timed out waiting for a notice matching '%s'. Notices: %s", pattern,
      paste(unlist(driver$get_js("window.__noted || []")), collapse = " // ")), call. = FALSE)
  })
}

.E2E_PROT_NORMALISED <- "Normali[sz]ation completed|Normali[sz]ation and RUV correction completed|Normali[sz]ation stage ready"
.E2E_PROT_FILTER_SKIPPED <- "Correlation filtering skipped"

e2e_run_prot_dia_limpa_normalization_export <- function(driver, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    ruv_design = "groups_all_features") {
  # KIT-104 F-25: the DIA_LIMPA normalisation as the entry lane runs it (guiEntryProtSteps): the run at the tab's
  # defaults (the route sets the RUV mode to covariates), the correlation filter at 0.5, the RUV-III covariates, then
  # the session export, waited on its notification.
  norm <- function(input) e2e_input_id("proteomics", "norm", input)
  e2e_switch_workflow_tab(driver, "proteomics", "normalization")
  e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = timeout)
  e2e_choose_ruv_design(driver, "proteomics", ruv_design, timeout = timeout)
  e2e_note_notices(driver)
  e2e_click_testid(driver, "prot-norm-run", timeout = timeout)
  e2e_wait_for_noted(driver, .E2E_PROT_NORMALISED, timeout)
  e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = timeout)
  e2e_set_input_and_idle(driver, norm("min_pearson_correlation_threshold"), 0.5, timeout = timeout)
  e2e_click_input_id(driver, norm("apply_correlation_filter"), timeout = timeout)
  e2e_wait_for_r6_state(driver, "proteomics", "correlation_filtered", timeout = timeout)
  e2e_click_input_id(driver, norm("apply_ruv_covariates"), timeout = timeout)
  e2e_wait_for_r6_state(driver, "proteomics", "ruv_covariates", timeout = timeout)
  e2e_click_norm_export(driver, "proteomics")
  e2e_wait_for_js(driver, sprintf(
    "Array.from(document.querySelectorAll('.shiny-notification')).some(function(n){return (n.textContent||'').indexOf(%s)!==-1;})",
    jsonlite::toJSON("Filtered session data exported successfully!", auto_unbox = TRUE)), timeout = timeout)
  invisible(driver)
}

e2e_run_prot_normalization_export <- function(
    driver,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    ruv_design = "none",
    ruv_k = NULL
) {
  e2e_switch_workflow_tab(driver, "proteomics", "normalization")
  e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = timeout)
  e2e_choose_ruv_design(driver, "proteomics", ruv_design, timeout = timeout, ruv_k = ruv_k)
  e2e_note_notices(driver)
  e2e_click_testid(driver, "prot-norm-run", timeout = timeout)
  e2e_wait_for_noted(driver, .E2E_PROT_NORMALISED, timeout)
  e2e_set_input_and_idle(
    driver,
    e2e_input_id("proteomics", "norm", "norm_qc_tabs"),
    "Correlation Filtering",
    timeout = timeout
  )
  e2e_click_input_id(driver, e2e_input_id("proteomics", "norm", "skip_correlation_filter"), timeout = timeout)
  e2e_wait_for_noted(driver, .E2E_PROT_FILTER_SKIPPED, timeout)
  e2e_click_norm_export(driver, "proteomics")
  invisible(driver)
}

e2e_run_prot_dia_normalization_export <- e2e_run_prot_normalization_export

# G1-32: with no filter applied the app asks first; the journeys that filter nothing answer "Finish anyway".
e2e_finish_without_filter <- function(driver, qc, timeout) {
  id <- qc("s4_finalize-finalize_without_filter")
  # The question can arrive after the page first looks idle; a journey that applied a filter is not asked.
  tryCatch(e2e_wait_for_js(driver, script = sprintf("!!document.getElementById('%s')", id), timeout = 30000L),
    error = function(e) NULL)
  if (isTRUE(e2e_call_driver_method(driver, "get_js", script = sprintf("!!document.getElementById('%s')", id)))) {
    e2e_click_input_id(driver, id, timeout = timeout)
  }
}

e2e_run_metab_qc_finalize <- function(driver, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  qc <- function(input) e2e_input_id("metabolomics", "qc", input)

  e2e_switch_workflow_tab(driver, "metabolomics", "qc", timeout = timeout)
  e2e_wait_for_selector(driver, "metab-tab-qc", timeout = timeout)
  e2e_set_input_and_idle(driver, qc("metab_qc_tabs"), "Finalise QC", timeout = timeout)
  e2e_click_input_id(driver, qc("s4_finalize-finalize_qc"), timeout = timeout)
  e2e_finish_without_filter(driver, qc, timeout)
  invisible(driver)
}

e2e_run_lipid_qc_finalize <- function(driver, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  qc <- function(input) e2e_input_id("lipidomics", "qc", input)

  e2e_switch_workflow_tab(driver, "lipidomics", "qc", timeout = timeout)
  e2e_wait_for_selector(driver, "lipid-tab-qc", timeout = timeout)
  e2e_set_input_and_idle(driver, qc("lipid_qc_tabs"), "Finalise QC", timeout = timeout)
  e2e_click_input_id(driver, qc("s4_finalize-finalize_qc"), timeout = timeout)
  e2e_finish_without_filter(driver, qc, timeout)
  invisible(driver)
}

e2e_run_metab_normalization_export <- function(
    driver,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    ruv_design = "none"
) {
  norm <- function(input) e2e_input_id("metabolomics", "norm", input)

  e2e_switch_workflow_tab(driver, "metabolomics", "norm", timeout = timeout)
  e2e_wait_for_selector(driver, "metab-tab-norm", timeout = timeout)
  e2e_set_input_and_idle(driver, norm("apply_itsd"), FALSE, timeout = timeout)
  e2e_set_input_and_idle(driver, norm("norm_method"), "none", timeout = timeout)
  e2e_choose_ruv_design(driver, "metabolomics", ruv_design, timeout = timeout)
  e2e_click_testid(driver, "metab-norm-run", timeout = timeout)
  e2e_wait_for_norm_step(driver, "metabolomics", 1L, timeout)
  e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = timeout)
  e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = timeout)
  e2e_wait_for_norm_step(driver, "metabolomics", 2L, timeout)
  e2e_click_norm_export(driver, "metabolomics")
  invisible(driver)
}

e2e_run_lipid_normalization_export <- function(
    driver,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    ruv_design = "none"
) {
  norm <- function(input) e2e_input_id("lipidomics", "norm", input)

  e2e_switch_workflow_tab(driver, "lipidomics", "norm", timeout = timeout)
  e2e_wait_for_selector(driver, "lipid-tab-norm", timeout = timeout)
  e2e_set_input_and_idle(driver, norm("apply_itsd"), FALSE, timeout = timeout)
  e2e_set_input_and_idle(driver, norm("norm_method"), "none", timeout = timeout)
  e2e_choose_ruv_design(driver, "lipidomics", ruv_design, timeout = timeout)
  e2e_click_testid(driver, "lipid-norm-run", timeout = timeout)
  e2e_wait_for_norm_step(driver, "lipidomics", 1L, timeout)
  e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = timeout)
  e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = timeout)
  e2e_wait_for_norm_step(driver, "lipidomics", 2L, timeout)
  e2e_click_norm_export(driver, "lipidomics")
  invisible(driver)
}

e2e_run_metab_da <- function(driver, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  e2e_switch_workflow_tab(driver, "metabolomics", "de", timeout = timeout)
  e2e_wait_for_selector(driver, "metab-tab-de", timeout = timeout)
  e2e_click_da_load_session(driver, "metabolomics", timeout = timeout)
  e2e_click_da_run(driver, "metabolomics", timeout = timeout)
  invisible(driver)
}

e2e_run_lipid_da <- function(driver, expected_assays = NULL, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  e2e_switch_workflow_tab(driver, "lipidomics", "de", timeout = timeout)
  e2e_wait_for_selector(driver, "lipid-tab-de", timeout = timeout)
  e2e_click_da_load_session(driver, "lipidomics", timeout = timeout)
  e2e_click_da_run(driver, "lipidomics", timeout = timeout)

  if (!is.null(expected_assays)) {
    assay_values <- unlist(expected_assays)
    expected_plot_values <- c("Combined", assay_values)
    expected_table_values <- c("All", assay_values)

    plot_controls <- c("volcano_assay", "heatmap_assay")
    for (control in plot_controls) {
      available <- e2e_wait_for_select_options(
        driver,
        e2e_input_id("lipidomics", "da", control),
        expected_plot_values,
        timeout = timeout
      )
      testthat::expect_true(
        all(expected_plot_values %in% available),
        info = sprintf(
          "Expected lipid DA %s choices %s; saw %s",
          control,
          paste(expected_plot_values, collapse = ", "),
          paste(available, collapse = ", ")
        )
      )
    }

    table_available <- e2e_wait_for_select_options(
      driver,
      e2e_input_id("lipidomics", "da", "table_assay"),
      expected_table_values,
      timeout = timeout
    )
    testthat::expect_true(
      all(expected_table_values %in% table_available),
      info = sprintf(
        "Expected lipid DA table assay choices %s; saw %s",
        paste(expected_table_values, collapse = ", "),
        paste(table_available, collapse = ", ")
      )
    )
  }

  invisible(driver)
}

e2e_run_metab_summary_report <- function(
    driver,
    lane,
    project_base_dir,
    experiment_label,
    case_id,
    description,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  e2e_switch_workflow_tab(driver, "metabolomics", "summary", timeout = timeout)
  e2e_wait_for_selector(driver, "metab-tab-summary", timeout = timeout)
  e2e_set_input_and_idle(
    driver,
    e2e_input_id("metabolomics", "summary", "experiment_label"),
    experiment_label,
    timeout = timeout
  )
  e2e_set_input_and_idle(
    driver,
    e2e_input_id("metabolomics", "summary", "description"),
    description,
    timeout = timeout
  )
  e2e_seed_report_template(lane, project_base_dir)
  e2e_click_summary_action(driver, "metabolomics", "save_workflow_args")
  e2e_click_summary_action(driver, "metabolomics", "copy_publication")
  e2e_click_summary_action(driver, "metabolomics", "generate_report")
  e2e_wait_for_selector(driver, "metab-summary-download-report", timeout = timeout)
  report_download <- e2e_get_download(
    driver,
    e2e_input_id("metabolomics", "summary", "download_report"),
    artifact_dir = e2e_case_artifact_dir(case_id),
    filename = paste0("downloaded-", lane$report_template)
  )
  e2e_assert_file_nonempty(report_download)
  e2e_click_summary_action(driver, "metabolomics", "export_session")

  invisible(report_download)
}

e2e_run_lipid_summary_report <- function(
    driver,
    lane,
    project_base_dir,
    experiment_label,
    case_id,
    description,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  e2e_switch_workflow_tab(driver, "lipidomics", "summary", timeout = timeout)
  e2e_wait_for_selector(driver, "lipid-tab-summary", timeout = timeout)
  e2e_set_input_and_idle(
    driver,
    e2e_input_id("lipidomics", "summary", "experiment_label"),
    experiment_label,
    timeout = timeout
  )
  e2e_set_input_and_idle(
    driver,
    e2e_input_id("lipidomics", "summary", "description"),
    description,
    timeout = timeout
  )
  e2e_seed_report_template(lane, project_base_dir)
  e2e_click_summary_action(driver, "lipidomics", "save_workflow_args")
  e2e_click_summary_action(driver, "lipidomics", "copy_publication")
  e2e_click_summary_action(driver, "lipidomics", "generate_report")
  e2e_wait_for_selector(driver, "lipid-summary-download-report", timeout = timeout)
  report_download <- e2e_get_download(
    driver,
    e2e_input_id("lipidomics", "summary", "download_report"),
    artifact_dir = e2e_case_artifact_dir(case_id),
    filename = paste0("downloaded-", lane$report_template)
  )
  e2e_assert_file_nonempty(report_download)
  e2e_click_summary_action(driver, "lipidomics", "export_session")

  invisible(report_download)
}

e2e_run_prot_da <- function(driver, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
  e2e_wait_for_selector(driver, "prot-tab-da", timeout = timeout)
  e2e_click_da_load_session(driver, "proteomics")
  e2e_wait_for_js(driver, paste("Array.from(document.querySelectorAll('.shiny-notification')).some(function(n){return",
    "/Next: (press 'Run differential abundance'|open 'Summary and report')/.test(n.textContent||'');})"), timeout = timeout)
  for (step in c("setup_import", "design_matrix", "quality_control", "normalization")) {
    e2e_wait_for_step_status(driver, "proteomics", step, "complete", timeout = timeout)
  }
  e2e_click_da_run(driver, "proteomics")
  e2e_click_optional_input_id(
    driver,
    e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"),
    timeout = timeout
  )
  invisible(driver)
}

e2e_wait_for_output_text <- function(
    driver,
    output_id,
    pattern,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    fixed = TRUE
) {
  deadline <- Sys.time() + (timeout / 1000)
  last_value <- NULL

  repeat {
    e2e_wait_for_idle(driver, timeout = timeout)
    last_value <- e2e_call_driver_method(
      driver,
      "get_value",
      output = output_id,
      required = FALSE
    )
    if (!is.null(last_value) && !is.list(last_value)) {
      text <- paste(as.character(last_value), collapse = "\n")
      if (grepl(pattern, text, fixed = fixed)) {
        return(text)
      }
    }
    if (Sys.time() >= deadline) {
      break
    }
    Sys.sleep(0.25)
  }

  stop(
    sprintf("Output %s did not match %s. Last value: %s", output_id, pattern, paste(last_value, collapse = "\n")),
    call. = FALSE
  )
}

e2e_run_prot_enrichment_backend <- function(
    driver,
    backend = c("gprofiler2", "clusterprofiler"),
    organism_taxid = NULL,
    expected_contrast = "KO_vs_WT",
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  backend <- match.arg(backend)
  enrich <- function(input) e2e_input_id("proteomics", "enrich", input)
  organism_taxid <- organism_taxid %||% if (identical(backend, "gprofiler2")) "9606" else "999999"

  e2e_switch_workflow_tab(driver, "proteomics", "enrichment_analysis", timeout = timeout)
  e2e_wait_for_selector(driver, "prot-tab-enrichment", timeout = timeout)
  e2e_set_input_and_idle(driver, enrich("organism_taxid"), organism_taxid, timeout = timeout)
  e2e_set_input_and_idle(driver, enrich("enrichment_method_tabs"), backend, timeout = timeout)
  contrast_input_js <- jsonlite::toJSON(enrich("selected_contrast"), auto_unbox = TRUE)
  contrast_value_js <- jsonlite::toJSON(expected_contrast, auto_unbox = TRUE)
  e2e_wait_for_js(
    driver,
    script = sprintf(
      "(function(){var el=document.getElementById(%s);return !!(el && Array.from(el.options || []).some(function(o){return o.value === %s;}));})()",
      contrast_input_js,
      contrast_value_js
    ),
    timeout = timeout
  )
  e2e_set_input_and_idle(driver, enrich("selected_contrast"), expected_contrast, timeout = timeout)
  e2e_set_input_and_idle(driver, enrich("up_cutoff"), 0, timeout = timeout)
  e2e_set_input_and_idle(driver, enrich("down_cutoff"), 0, timeout = timeout)
  e2e_set_input_and_idle(driver, enrich("q_cutoff"), 0.05, timeout = timeout)
  e2e_click_input_id(driver, enrich("run_enrichment_analysis"), timeout = timeout)
  status_text <- e2e_wait_for_output_text(
    driver,
    enrich("enrichment_status"),
    sprintf("Method: %s", backend),
    timeout = timeout
  )

  invisible(list(status_text = status_text, backend = backend, organism_taxid = organism_taxid))
}

e2e_run_prot_summary_report <- function(
    driver,
    lane,
    project_base_dir,
    experiment_label,
    case_id = "E2E-004-proteomics-dia-report",
    description = "E2E-004 canonical DIA GUI workflow",
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
  e2e_wait_for_selector(driver, "prot-tab-session-summary", timeout = timeout)
  e2e_set_input_and_idle(
    driver,
    e2e_input_id("proteomics", "summary", "experiment_label"),
    experiment_label,
    timeout = timeout
  )
  e2e_set_input_and_idle(
    driver,
    e2e_input_id("proteomics", "summary", "description"),
    description,
    timeout = timeout
  )
  e2e_seed_report_template(lane, project_base_dir)
  e2e_click_summary_action(driver, "proteomics", "save_workflow_args")
  e2e_click_summary_action(driver, "proteomics", "copy_publication")
  e2e_click_summary_action(driver, "proteomics", "generate_report")
  e2e_wait_for_selector(driver, "prot-summary-download-report", timeout = timeout)
  report_download <- e2e_get_download(
    driver,
    e2e_input_id("proteomics", "summary", "download_report"),
    artifact_dir = e2e_case_artifact_dir(case_id),
    filename = paste0("downloaded-", lane$report_template)
  )
  e2e_assert_file_nonempty(report_download)
  e2e_click_summary_action(driver, "proteomics", "export_session")

  invisible(report_download)
}

e2e_run_prot_da_summary_report <- function(
    driver,
    lane,
    project_base_dir,
    experiment_label,
    case_id = "E2E-004-proteomics-dia-report",
    description = "E2E-004 canonical DIA GUI workflow",
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  e2e_run_prot_da(driver, timeout = timeout)
  e2e_run_prot_summary_report(
    driver = driver,
    lane = lane,
    project_base_dir = project_base_dir,
    experiment_label = experiment_label,
    case_id = case_id,
    description = description,
    timeout = timeout
  )
}

e2e_state_digest <- function(driver, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  deadline <- Sys.time() + (timeout / 1000)
  raw <- NULL

  repeat {
    e2e_wait_for_idle(driver, timeout = timeout)
    raw <- e2e_call_driver_method(
      driver,
      "get_value",
      output = "test_state_digest"
    )

    if (is.list(raw)) {
      return(raw)
    }
    if (!is.null(raw) && nzchar(raw)) {
      return(jsonlite::fromJSON(raw, simplifyVector = FALSE))
    }
    if (Sys.time() >= deadline) {
      break
    }
    Sys.sleep(0.25)
  }

  stop("test_state_digest output was empty", call. = FALSE)
}

e2e_assert_state_digest <- function(
    driver,
    selected_omics = NULL,
    initialized_omics = NULL,
    required_project_dir_keys = NULL,
    workflow_types = NULL,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT
) {
  digest <- e2e_state_digest(driver, timeout = timeout)

  if (!is.null(selected_omics)) {
    testthat::expect_setequal(unlist(digest$selected_omics), selected_omics)
  }
  if (!is.null(initialized_omics)) {
    testthat::expect_setequal(unlist(digest$initialized_omics), initialized_omics)
  }
  if (!is.null(required_project_dir_keys)) {
    testthat::expect_true(all(required_project_dir_keys %in% unlist(digest$project_dir_keys)))
  }
  if (!is.null(workflow_types)) {
    for (omic in names(workflow_types)) {
      testthat::expect_identical(
        digest$workflow_type_per_omic[[omic]],
        workflow_types[[omic]]
      )
    }
  }

  invisible(digest)
}

e2e_digest_step_status <- function(digest, omic, step) {
  statuses <- digest$step_status_per_omic[[omic]]
  if (is.null(statuses)) {
    return(NULL)
  }
  statuses[[step]]
}

e2e_digest_r6_current_state <- function(digest, omic) {
  current_states <- digest$r6_current_state_per_omic
  if (!is.null(current_states) && !is.null(current_states[[omic]])) {
    return(current_states[[omic]])
  }
  digest$r6_current_state_name %||% NULL
}

e2e_digest_r6_state_history <- function(digest, omic) {
  histories <- digest$r6_state_history_per_omic
  if (!is.null(histories) && !is.null(histories[[omic]])) {
    return(as.character(unlist(histories[[omic]], use.names = FALSE)))
  }
  as.character(unlist(digest$r6_state_history %||% character(), use.names = FALSE))
}

e2e_assert_step_statuses <- function(driver, omic, expected, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  digest <- e2e_state_digest(driver, timeout = timeout)
  for (step in names(expected)) {
    testthat::expect_identical(
      e2e_digest_step_status(digest, omic, step),
      expected[[step]],
      info = sprintf("Expected %s/%s to be %s", omic, step, expected[[step]])
    )
  }
  invisible(digest)
}

e2e_wait_for_r6_state <- function(
    driver,
    omic,
    state,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    interval = 0.25
) {
  deadline <- Sys.time() + (timeout / 1000)
  last_current <- NULL
  last_history <- character()

  repeat {
    digest <- tryCatch(e2e_state_digest(driver, timeout = timeout), error = function(e) NULL)
    if (!is.null(digest)) {
      last_current <- e2e_digest_r6_current_state(digest, omic)
      last_history <- e2e_digest_r6_state_history(digest, omic)
      if (identical(last_current, state) || state %in% last_history) {
        return(invisible(digest))
      }
    }
    if (Sys.time() >= deadline) {
      break
    }
    Sys.sleep(interval)
  }

  testthat::fail(sprintf(
    "Timed out waiting for %s R6 state %s; last current was %s; history was [%s]",
    omic,
    state,
    last_current %||% "<NULL>",
    paste(last_history, collapse = " -> ")
  ))
}

#' KIT-285 observation (test tooling): the R, Rscript, chrome, node and app processes alive, with their CPU seconds, as one line.
e2e_obs_processes <- function() {
  if (!requireNamespace("ps", quietly = TRUE)) return("ps unavailable")
  processes <- tryCatch(ps::ps(), error = function(e) NULL)
  if (is.null(processes)) return("ps failed")
  keep <- grepl("^(R|Rscript|Rterm|Rgui|rsession|chrome|chromium|chrome-headless-shell|node|MultiScholaR)([.]exe)?$", processes$name, ignore.case = TRUE)
  processes <- processes[keep, , drop = FALSE]
  if (!nrow(processes)) return("none")
  paste(sprintf("%s:%d:%.0fs", processes$name, processes$pid, processes$user + processes$system), collapse = ",")
}

#' Append one observation line to MULTISCHOLAR_E2E_OBS_FILE (set by run-e2e.R); nothing when it is not set.
e2e_obs <- function(...) {
  path <- Sys.getenv("MULTISCHOLAR_E2E_OBS_FILE")
  if (nzchar(path)) cat(sprintf(...), "\n", sep = "", file = path, append = TRUE)
  invisible()
}

#' KIT-285 diagnosis (test tooling only; nothing here changes the application or a result). Writes one `<lane>-<n>-<tag>.diag` file next to the
#' observation file, for run-e2e.R's step to print: every process with its parent, age, CPU seconds and command line; the files under the lane's
#' project folder and the temporary folder that match worker, request, lock, pid, session, journal, handoff or log, with size and mtime, the text of
#' the small ones and the tail of the logs; the application's state digest (its notifications, history and step status); the browser driver's log.
#' `options(multischolar.e2e.diag_roots)` names the folders to scan (the lane sets it).
e2e_diag_dump <- function(driver, tag) {
  obs <- Sys.getenv("MULTISCHOLAR_E2E_OBS_FILE")
  if (!nzchar(obs)) return(invisible())
  n <- getOption("multischolar.e2e.obs_n", 0L)
  out <- file.path(dirname(obs), sprintf("%s-%d-%s.diag", sub("[.]obs$", "", basename(obs)), n, tag))
  lines <- character()
  add <- function(...) lines <<- c(lines, sprintf(...))
  squash <- function(x, n = 600L) { x <- gsub("[\r\n\t]+", " ", paste(as.character(x), collapse = " ")); if (nchar(x) > n) paste0(substr(x, 1L, n), "...") else x }
  add("time %s; tag %s; session %d", format(Sys.time(), "%H:%M:%S"), tag, n)
  add("== processes (pid, ppid, name, age s, cpu s, command line)")
  try(local({
    processes <- ps::ps()
    keep <- grepl("^(R|Rscript|Rterm|Rgui|rsession|chrome|chromium|chrome-headless-shell|node|MultiScholaR|cmd|powershell|pwsh|conhost)([.]exe)?$", processes$name, ignore.case = TRUE)
    for (i in which(keep)) {
      handle <- processes$ps_handle[[i]]
      command <- tryCatch(paste(ps::ps_cmdline(handle), collapse = " "), error = function(e) "<no access>")
      age <- tryCatch(round(as.numeric(difftime(Sys.time(), ps::ps_create_time(handle), units = "secs"))), error = function(e) NA)
      if (grepl("chrome", processes$name[[i]], ignore.case = TRUE) && !grepl("--type=renderer|--headless", command) && processes$user[[i]] + processes$system[[i]] < 5) next
      add("%d %d %s %s %.0f %s", processes$pid[[i]], processes$ppid[[i]], processes$name[[i]], age, processes$user[[i]] + processes$system[[i]], squash(command, 500L))
    }
  }), silent = TRUE)
  roots <- unique(c(getOption("multischolar.e2e.diag_roots", character()), tempdir()))
  # the machine's temporary folder holds browser profiles with many thousands of files: only its R, application and worker folders are scanned
  roots <- unique(unlist(lapply(roots[dir.exists(roots)], function(root) {
    if (!identical(tolower(basename(root)), "temp") && !identical(basename(root), "tmp")) return(root)
    children <- list.dirs(root, recursive = FALSE, full.names = TRUE)
    c(children[grepl("Rtmp|multischolar|wfx|E2E|worker|MultiScholaR", basename(children))])
  })))
  add("== files under %s (name matches worker|request|lock|pid|session|journal|handoff|accepted|pending|proposed|monitor|[.]log; size, mtime)", squash(roots, 300L))
  shown <- 0L
  for (root in roots[dir.exists(roots)]) {
    files <- list.files(root, recursive = TRUE, all.files = TRUE, full.names = TRUE, include.dirs = FALSE)
    files <- files[grepl("worker|request|lock|[.]pid|session|journal|handoff|accepted|pending|proposed|monitor|[.]log$", basename(files), ignore.case = TRUE)]
    files <- files[!grepl("[.]duckdb|[.]parquet|[.]qs2|[.]png|[.]pdf|[.]docx|[.]xlsx", files)]
    for (file in utils::head(files[order(file.mtime(files), decreasing = TRUE)], 120L)) {
      info <- file.info(file)
      add("%s | %d bytes | %s", sub(root, "<root>", file, fixed = TRUE), info$size, format(info$mtime, "%H:%M:%S"))
      shown <- shown + 1L
      # a log is printed by its tail whatever its size (the application's stderr log, where its errors go, is over 20,000 bytes)
      if (info$size > 0 && grepl("[.]log$", file, ignore.case = TRUE) && info$size < 20000000) {
        text <- tryCatch(utils::tail(readLines(file, warn = FALSE), 80L), error = function(e) "<unreadable>")
        for (line in text) add("    %s", squash(line, 400L))
      } else if (info$size > 0 && info$size < 20000) {
        if (grepl("[.](json|txt|pid)$|lock", file, ignore.case = TRUE)) {
          text <- tryCatch(utils::tail(readLines(file, warn = FALSE), 60L), error = function(e) "<unreadable>")
          for (line in text) add("    %s", squash(line, 400L))
        } else if (grepl("[.]rds$", file)) {
          text <- tryCatch(utils::capture.output(utils::str(readRDS(file), max.level = 2L, vec.len = 3L, give.attr = FALSE)), error = function(e) "<unreadable>")
          for (line in utils::head(text, 40L)) add("    %s", squash(line, 300L))
        }
      }
    }
  }
  add("== state digest of the application")
  digest <- tryCatch(e2e_state_digest(driver, timeout = 20000L), error = function(e) paste("<error>", conditionMessage(e)))
  json <- tryCatch(jsonlite::toJSON(digest, auto_unbox = TRUE, null = "null"), error = function(e) paste("<unprintable>", conditionMessage(e)))
  for (piece in substring(as.character(json), seq(1L, max(1L, nchar(json)), by = 1500L), seq(1500L, max(1500L, nchar(json) + 1499L), by = 1500L))) add("%s", piece)
  add("== browser driver log (last 150 entries: location level message)")
  logs <- tryCatch(e2e_call_driver_method(driver, "get_logs", required = FALSE), error = function(e) NULL)
  if (is.data.frame(logs) && nrow(logs)) {
    for (i in utils::tail(seq_len(nrow(logs)), 150L)) add("%s %s %s", as.character(logs$location[[i]]), as.character(logs$level[[i]]), squash(logs$message[[i]], 500L))
  } else add("%s", squash(utils::capture.output(utils::str(logs)), 300L))
  writeLines(lines, out)
  invisible()
}

e2e_wait_for_step_status <- function(
    driver,
    omic,
    step,
    status,
    timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    interval = 0.25,
    observe = FALSE
) {
  started <- Sys.time()
  deadline <- started + (timeout / 1000)
  last_status <- NULL
  next_poll <- 0
  samples <- 0L
  if (observe) {
    options(multischolar.e2e.obs_n = getOption("multischolar.e2e.obs_n", 0L) + 1L)
    e2e_obs("wait %s/%s start; processes %s", omic, step, e2e_obs_processes())
    e2e_diag_dump(driver, "start")
  }
  dumped <- character()

  repeat {
    digest <- tryCatch(e2e_state_digest(driver, timeout = timeout), error = function(e) NULL)
    if (!is.null(digest)) {
      last_status <- e2e_digest_step_status(digest, omic, step)
      if (identical(last_status, status)) {
        if (observe) e2e_obs("wait %s/%s: %s after %.0f s", omic, step, status, as.numeric(difftime(Sys.time(), started, units = "secs")))
        return(invisible(digest))
      }
    }
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    if (observe && elapsed >= next_poll) {
      # a status poll every 30 s; after 240 s two samples of the processes' CPU seconds, 60 s apart
      e2e_obs("wait %s/%s t=%.0f s status=%s", omic, step, elapsed, last_status %||% "<NULL>")
      if (elapsed >= 240 && samples < 2L && elapsed >= 240 + 60 * samples) {
        e2e_obs("wait %s/%s t=%.0f s processes %s", omic, step, elapsed, e2e_obs_processes())
        samples <- samples + 1L
      }
      next_poll <- next_poll + 30
      for (mark in c(120, 300)) if (elapsed >= mark && !(as.character(mark) %in% dumped)) { dumped <- c(dumped, as.character(mark)); e2e_diag_dump(driver, sprintf("t%d", mark)) }
    }
    if (Sys.time() >= deadline) {
      break
    }
    Sys.sleep(interval)
  }
  if (observe) {
    e2e_obs("wait %s/%s: still %s at %.0f s; processes %s", omic, step, last_status %||% "<NULL>", as.numeric(difftime(Sys.time(), started, units = "secs")), e2e_obs_processes())
    e2e_diag_dump(driver, "end")
  }

  testthat::fail(sprintf(
    "Timed out waiting for %s/%s to become %s; last status was %s. Page: %s\n%s",
    omic,
    step,
    status,
    last_status %||% "<NULL>",
    e2e_page_state(driver, "body"),
    e2e_app_state(driver)
  ))
}

# What the app itself shows and has logged when a step did not finish: the import button, each chosen file and how far
# its upload is, the import tab's own message, open windows, the runner's memory, disk and R and browser processes, and
# the end of the app's log. The log is last and kept short: an error text is cut after 8190 bytes.
e2e_app_state <- function(driver, log_lines = 20L) {
  read <- function(expr) tryCatch(paste(as.character(expr), collapse = "\n"), error = function(e) conditionMessage(e))
  page <- read(e2e_call_driver_method(driver, "get_js", required = FALSE, script = paste0(
    "(function(){var all=s=>Array.from(document.querySelectorAll(s));",
    "var text=e=>e.innerText.replace(/\\s+/g,' ').slice(0,600);",
    "return JSON.stringify({connected: !!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected()),",
    " busy: document.documentElement.classList.contains('shiny-busy'),",
    " buttons: all('[data-testid$=\"-import-process\"]').map(b=>({disabled: !!b.disabled,",
    "  bound: b.classList.contains('shiny-bound-input'), pressed: window.jQuery ? jQuery(b).data('val') || 0 : null})),",
    " files: all('input[type=file]').map(i=>{var p=document.getElementById(i.id+'_progress'), g=i.closest('.input-group');",
    "  var bar=p && p.querySelector('.progress-bar'), name=g && g.querySelector('input[type=text]');",
    "  return {input: i.id, file: name ? name.value : '', upload: bar ? (bar.textContent+' '+bar.style.width).trim() : ''};})",
    "  .filter(f=>f.file || f.upload),",
    " import_status: all('[id$=\"-import_status\"]').map(text).filter(t=>t),",
    " windows: all('.modal.in, .modal.show').map(text)});})()")))
  logs <- tryCatch(e2e_call_driver_method(driver, "get_logs", required = FALSE),
    error = function(e) list(location = "shiny", level = "stderr", message = conditionMessage(e)))
  # The driver gives all of the app's stderr (its messages, warnings and errors) before all of its stdout, without times.
  log_end <- function(stream, n) read({
    lines <- as.character(logs$message[logs$location == "shiny" & logs$level == stream])
    substr(utils::tail(lines[nzchar(trimws(lines))], n), 1L, 200L)
  })
  shell <- function(command) read(suppressWarnings(system(command, intern = TRUE)))
  paste(c("App state:", page, "Memory (MiB):", shell("free -m"), "Disk:", shell("df -h /tmp"),
    "R and browser processes (KiB):",
    shell("ps -eo pid,rss,etime,comm --sort=-rss | grep -E 'RSS|R$|Rscript|hrom' | head -8"),
    "App log, printed lines (end):", log_end("stdout", 5L),
    "App log, messages, warnings and errors (end):", log_end("stderr", log_lines)), collapse = "\n")
}

e2e_collect_console_errors <- function(driver, allow = character()) {
  logs <- e2e_call_driver_method(driver, "get_logs", required = FALSE)
  if (is.null(logs) || length(logs) == 0L) {
    return(character())
  }

  log_entries <- lapply(logs, function(item) {
    if (is.list(item)) {
      level <- unlist(item$level %||% "", use.names = FALSE)
      level <- if (length(level) > 0L) tolower(as.character(level[[1L]])) else ""
      list(
        level = level,
        text = paste(unlist(item), collapse = " ")
      )
    } else {
      list(
        level = "",
        text = as.character(item)
      )
    }
  })

  javascript_error_pattern <- "\\b(uncaught|typeerror|referenceerror|syntaxerror|rangeerror|securityerror)\\b"
  errors <- unlist(lapply(log_entries, function(item) {
    high_severity <- item$level %in% c("error", "severe")
    javascript_exception <- any(grepl(javascript_error_pattern, item$text, ignore.case = TRUE))
    if (high_severity || javascript_exception) item$text else character()
  }), use.names = FALSE)

  if (length(allow) > 0L) {
    for (pattern in allow) {
      errors <- errors[!grepl(pattern, errors, ignore.case = TRUE)]
    }
  }

  errors
}

e2e_assert_no_console_errors <- function(driver, allow = character()) {
  errors <- e2e_collect_console_errors(driver, allow = allow)
  testthat::expect_equal(errors, character())
  invisible(driver)
}

e2e_collect_notifications <- function(driver) {
  script <- paste(
    "Array.from(document.querySelectorAll('.shiny-notification')).map(function(node) {",
    "return {",
    "text: (node.textContent || '').trim(),",
    "className: node.className || ''",
    "};",
    "}).filter(function(item) { return item.text.length > 0; })"
  )

  result <- e2e_call_driver_method(
    driver,
    "get_js",
    script = script,
    required = FALSE
  )
  if (is.null(result)) list() else result
}

e2e_assert_no_error_notifications <- function(driver) {
  notifications <- e2e_collect_notifications(driver)
  if (length(notifications) == 0L) {
    return(invisible(driver))
  }

  text <- unlist(lapply(notifications, function(item) {
    paste(unlist(item), collapse = " ")
  }), use.names = FALSE)
  errors <- text[grepl("error|failed|exception", text, ignore.case = TRUE)]
  testthat::expect_equal(errors, character())
  invisible(driver)
}

e2e_get_download <- function(
    driver,
    output_id,
    artifact_dir = e2e_case_artifact_dir(output_id),
    filename = NULL,
    ...
) {
  # The button is shown before Shiny gives it an address; until then a download has nothing to ask for.
  # The attribute is read: the `href` property of a link whose address is still "" is the page's own address.
  e2e_wait_for_js(driver, sprintf("!!(document.getElementById(%s) && document.getElementById(%s).getAttribute('href'))",
    encodeString(output_id, quote = '"'), encodeString(output_id, quote = '"')), timeout = 30000L)
  path <- e2e_call_driver_method(driver, "get_download", output_id, ...)
  if (is.null(filename)) {
    return(path)
  }

  if (!dir.exists(artifact_dir)) {
    dir.create(artifact_dir, recursive = TRUE, showWarnings = FALSE)
  }
  dest <- file.path(artifact_dir, filename)
  file.copy(path, dest, overwrite = TRUE)
  dest
}

e2e_assert_file_nonempty <- function(path) {
  testthat::expect_true(file.exists(path))
  testthat::expect_gt(file.info(path)$size, 0)
  invisible(path)
}

e2e_capture_failure_artifacts <- function(
    driver,
    case_id,
    reason = "failure",
    artifact_dir = e2e_case_artifact_dir(case_id)
) {
  if (!dir.exists(artifact_dir)) {
    dir.create(artifact_dir, recursive = TRUE, showWarnings = FALSE)
  }

  reason_path <- file.path(artifact_dir, "failure-reason.txt")
  writeLines(as.character(reason), reason_path)

  tryCatch(
    {
      html <- e2e_call_driver_method(driver, "get_html", "html", required = FALSE)
      if (!is.null(html)) {
        writeLines(as.character(html), file.path(artifact_dir, "dom.html"))
      }
    },
    error = function(e) NULL
  )

  tryCatch(
    {
      logs <- e2e_call_driver_method(driver, "get_logs", required = FALSE)
      if (!is.null(logs)) {
        jsonlite::write_json(
          logs,
          file.path(artifact_dir, "browser-logs.json"),
          auto_unbox = TRUE,
          pretty = TRUE
        )
      }
    },
    error = function(e) NULL
  )

  tryCatch(
    {
      e2e_call_driver_method(
        driver,
        "get_screenshot",
        file.path(artifact_dir, "screenshot.png"),
        selector = "viewport",
        required = FALSE
      )
    },
    error = function(e) NULL
  )

  invisible(artifact_dir)
}

e2e_with_failure_artifacts <- function(
    driver,
    case_id,
    expr,
    artifact_dir = e2e_case_artifact_dir(case_id)
) {
  tryCatch(
    force(expr),
    error = function(e) {
      e2e_capture_failure_artifacts(
        driver = driver,
        case_id = case_id,
        reason = conditionMessage(e),
        artifact_dir = artifact_dir
      )
      if (inherits(e, "expectation")) {
        stop(conditionMessage(e), call. = FALSE)
      }
      stop(e)
    }
  )
}

e2e_stop_driver <- function(driver) {
  # every journey fails if the app could not make a next line (helper-ux-layout-next-line.R)
  if (exists("expect_next_line_made", mode = "function") && !is.null(driver)) expect_next_line_made(driver)
  e2e_call_driver_method(driver, "stop", required = FALSE)
  invisible(NULL)
}
