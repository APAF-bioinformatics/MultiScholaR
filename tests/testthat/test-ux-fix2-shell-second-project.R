# UX audit, round two, lane "shell", G1-41: finished projects one after the other in one running app. The journeys are
# those of the e2e files, run in one driver: after each, "Start another project" loads the page again in the same R
# process, the next project gets its own folder, and no file of an earlier project changes.

# The test blocks of an e2e file, not run: `run(desc, tag, label)` runs one in the shared driver, with its project under
# `tempdir()/<tag>` and, when `label` is given, under that experiment label.
uxf2Journeys <- function(file, driver, envir) {
  env <- new.env(parent = envir)
  blocks <- list()
  env$test_that <- function(desc, code) blocks[[desc]] <<- substitute(code)
  env$library <- function(...) invisible(NULL)
  env$e2e_new_app_driver <- function(...) driver
  env$e2e_stop_driver <- function(...) invisible(NULL)
  sys.source(testthat::test_path(file), envir = env)
  function(desc, tag, label = NULL) {
    env$tempdir <- function() {
      root <- file.path(base::tempdir(), tag)
      dir.create(root, showWarnings = FALSE)
      root
    }
    block <- blocks[[grep(desc, names(blocks), fixed = TRUE)]]
    if (!is.null(label)) {
      for (i in seq_along(block)) {
        line <- block[[i]]
        if (is.call(line) && identical(line[[1L]], as.name("<-")) && identical(line[[2L]], as.name("case_id"))) {
          block[[i]][[3L]] <- label
        }
      }
    }
    run <- new.env(parent = env)
    eval(block, run)
    file.path(run$project_root, run$case_id)
  }
}

uxf2Hashes <- function(folders) {
  files <- sort(list.files(folders, recursive = TRUE, full.names = TRUE, all.files = TRUE))
  stats::setNames(unname(tools::md5sum(files)), files)
}

uxf2StartAnother <- function(driver, label) {
  js <- function(code) driver$get_js(code)
  wait <- function(code, seconds = 90) {
    end <- Sys.time() + seconds
    repeat {
      if (isTRUE(tryCatch(js(code), error = function(e) FALSE))) return(TRUE)
      if (Sys.time() > end) return(FALSE)
      Sys.sleep(1)
    }
  }
  driver$run_js("document.querySelector('.sidebar-menu a[data-value=\"home\"]').click();")
  Sys.sleep(2)
  # A lost-connection box on the old page is kept across the reload, where it can still be read.
  driver$run_js(paste(
    "window.msrOldPage = true; sessionStorage.removeItem('msrBox');",
    "new MutationObserver(function() { if (document.getElementById('msr-disconnect-box'))",
    "sessionStorage.setItem('msrBox', 'shown'); }).observe(document.body, {childList: true});"
  ))
  driver$run_js("document.getElementById('start_analysis').click();")
  expect_true(wait(sprintf(
    "(document.getElementById('shiny-modal') || {textContent: ''}).textContent.indexOf('The project %s is open') >= 0", label
  )), info = paste("question for", label))
  Sys.sleep(1)
  driver$run_js("document.getElementById('start_other_project').click();")
  expect_true(wait(paste(
    "!window.msrOldPage && !!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected())",
    "&& !!document.getElementById('lipidomics_box') && !!document.getElementById('msr-announce')"
  ), 180), info = "fresh page")
  Sys.sleep(5)
  # shinytest2 puts its page script in once, after the first load; the reloaded page needs it again.
  driver$run_js(paste(readLines(system.file("internal", "js", "shiny-tracer.js", package = "shinytest2")), collapse = "\n"))
  Sys.sleep(1)
  # shinytest2 reads the app's values from the address of the session it started with; the new page has its own.
  driver$.__enclos_env__$private$shiny_test_url <- driver$get_chromote_session()$Runtime$evaluate(
    "Shiny.shinyapp.getTestSnapshotBaseUrl({fullUrl: true})", returnByValue = TRUE)$result$value
  expect_true(js("sessionStorage.getItem('msrBox') === null && !document.getElementById('msr-disconnect-box')"),
    info = "no lost-connection box")
  expect_equal(js("document.querySelectorAll('.omic-selection-box.selected').length"), 0)
  expect_equal(js("document.querySelectorAll('#dynamic_tabs .tab-pane[id^=\"shiny-tab-\"]').length"), 0)
}

uxf2Table <- function(folder) {
  files <- sort(list.files(file.path(folder, "results"), pattern = "^de_.*[.]tsv$", recursive = TRUE, full.names = TRUE))
  stats::setNames(lapply(files, utils::read.delim, check.names = FALSE), basename(files))
}

test_that("G1-41: finished projects one after the other in one running app, every omic", {
  skip_if_no_e2e_browser()
  driver <- e2e_new_app_driver("ux-fix2-shell-second-project", launch_surface = "run_app", timeout = 60000L,
    load_timeout = 180000L)
  withr::defer(driver$stop())
  journeys <- function(file) uxf2Journeys(file, driver, environment())
  lipid <- journeys("test-e2e-lipidomics-canonical.R")
  metab <- journeys("test-e2e-metabolomics-lc-gc.R")
  trx <- journeys("test-e2e-trx-journey.R")
  dia <- journeys("test-e2e-proteomics-dia.R")
  limpa <- journeys("test-e2e-proteomics-dia-limpa.R")
  other <- journeys("test-e2e-proteomics-tmt-lfq.R")
  lipid_label <- "E2E-009-lipid_canonical"
  runs <- list(
    "lipidomics, first" = function() lipid("LCMS positive plus negative", "one"),
    "lipidomics again, same label, another folder" = function() lipid("LCMS positive plus negative", "two"),
    "metabolomics" = function() metab("metabolomics LC lane", "three"),
    "transcriptomics, the lipidomics label" = function() trx("E2E-KIT097", "four", lipid_label),
    "proteomics DIA" = function() dia("E2E-004", "five"),
    "proteomics DIA-limpa" = function() limpa("E2E-006", "six"),
    "proteomics TMT" = function() other("Discoverer TMT", "seven"),
    "proteomics LFQ" = function() other("MaxQuant LFQ", "eight")
  )
  folders <- character()
  for (name in names(runs)) {
    message("UXF2 run: ", name, " ", format(Sys.time()))
    before <- uxf2Hashes(folders)
    if (length(folders)) uxf2StartAnother(driver, basename(folders[[length(folders)]]))
    folder <- tryCatch(runs[[name]](), skip = function(condition) {
      fail(paste(name, "was skipped:", conditionMessage(condition)))
      NULL
    }, error = function(condition) {
      fail(paste(name, "failed:", conditionMessage(condition)))
      NULL
    })
    # Every file of every earlier project: same names, same bytes.
    after <- uxf2Hashes(folders)
    changed <- union(setdiff(names(before), names(after)), setdiff(names(after), names(before)))
    changed <- union(changed, names(before)[before != after[names(before)]])
    expect_identical(as.character(changed[!is.na(changed)]), character(), info = paste("earlier projects after", name))
    message("UXF2 done: ", name, " ", format(Sys.time()), " files of earlier projects: ", length(after))
    if (is.null(folder)) break
    expect_true(dir.exists(folder), info = name)
    folders <- c(folders, folder)
  }
  expect_length(folders, length(runs))
  expect_identical(anyDuplicated(folders), 0L)
  # The repeated analysis, in its own folder, gives the first one's numbers.
  if (length(folders) >= 2L) {
    first <- uxf2Table(folders[[1L]])
    second <- uxf2Table(folders[[2L]])
    expect_gt(length(first), 0L)
    expect_identical(names(second), names(first))
    for (table in names(first)) expect_equal(second[[table]], first[[table]], info = table)
  }
  # A project with an Integration page can be left too.
  if (length(folders) == length(runs)) {
    uxf2StartAnother(driver, basename(folders[[length(folders)]]))
    for (box in c("lipidomics_box", "metabolomics_box")) {
      driver$run_js(sprintf("document.getElementById('%s').click();", box))
      Sys.sleep(1)
    }
    root <- file.path(tempdir(), "nine")
    dir.create(root, showWarnings = FALSE)
    e2e_complete_project_setup(driver, "together", root, timeout = 60000L)
    e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 120000L)
    before <- uxf2Hashes(folders)
    uxf2StartAnother(driver, "together")
    expect_identical(uxf2Hashes(folders), before)
  }
})
