library(testthat)

# In the running app, with the upload slowed by the browser: while a chosen file is uploading the import button is off
# with the reason, and a press sends nothing; it comes on by itself. Lines starting `UXU` are what was found.

.uxu_state <- function(driver, button, input) driver$get_js(sprintf(paste0(
  "(function(){var b=document.getElementById(%s), i=document.getElementById(%s), p=document.getElementById(%s), ",
  "n=document.getElementById(%s);",
  "return {off: !!b && b.classList.contains('msr-loading'), disabled: !!b && b.disabled, ",
  "presses: b ? Number(window.jQuery(b).data('val') || 0) : -1, note: n ? n.innerText : '', ",
  "uploading: !!p && p.classList.contains('active') && p.style.visibility === 'visible', ",
  "bar: p ? p.innerText : '', said: Array.from(document.querySelectorAll('.shiny-notification-content-text'))",
  ".map(function(e){return e.innerText;}).join(' | ')};})()"),
  jsonlite::toJSON(button, auto_unbox = TRUE), jsonlite::toJSON(input, auto_unbox = TRUE),
  jsonlite::toJSON(paste0(input, "_progress"), auto_unbox = TRUE),
  jsonlite::toJSON(paste0(button, "-loading"), auto_unbox = TRUE)))

# The sentence under the page's action bar that says why the button is off.
.uxu_why <- function(driver, button) driver$get_js(sprintf(
  "(function(){var w=document.querySelector('[data-omic-why=\"' + %s + '\"]'); return w ? w.textContent : '';})()",
  jsonlite::toJSON(button, auto_unbox = TRUE)))

.uxu_print <- function(label, state) cat("\nUXU", label, jsonlite::toJSON(state, auto_unbox = TRUE), "\n")

.uxu_speed <- function(driver, bytes_per_second) driver$get_chromote_session()$Network$emulateNetworkConditions(
  offline = FALSE, latency = 0, downloadThroughput = -1, uploadThroughput = bytes_per_second)

.uxu_upload <- function(driver, input, path) {
  do.call(driver$upload_file, c(stats::setNames(list(path), input), list(wait_ = FALSE)))
}

.uxu_until <- function(driver, button, input, uploading, seconds = 90) {
  end <- Sys.time() + seconds
  repeat {
    state <- .uxu_state(driver, button, input)
    if (identical(isTRUE(state$uploading), uploading) || Sys.time() > end) return(state)
    Sys.sleep(0.2)
  }
}

# One slow upload: the button's state during it, a press during it, and its state once the file has arrived.
.uxu_slow <- function(driver, label, button, input, path) {
  .uxu_speed(driver, 300000)
  .uxu_upload(driver, input, path)
  during <- .uxu_until(driver, button, input, TRUE)
  .uxu_print(paste(label, "during"), during)
  driver$run_js(sprintf("document.getElementById(%s).click();", jsonlite::toJSON(button, auto_unbox = TRUE)))
  Sys.sleep(1)
  pressed <- .uxu_state(driver, button, input)
  .uxu_print(paste(label, "after a press"), pressed)
  after <- .uxu_until(driver, button, input, FALSE)
  .uxu_speed(driver, -1)
  e2e_wait_for_idle(driver, timeout = 120000L)
  .uxu_print(paste(label, "arrived"), .uxu_state(driver, button, input))
  expect_true(during$uploading, label = label)
  expect_true(during$off, label = label)
  expect_match(during$note, "still loading", fixed = TRUE, label = label)
  expect_true(pressed$uploading, label = label)
  expect_identical(as.numeric(pressed$presses), as.numeric(during$presses), label = label)
  expect_false(after$off, label = label)
  expect_identical(after$note, "", label = label)
}

.uxu_file <- function(root, name, header, row, megabytes) {
  path <- file.path(root, name)
  writeLines(c(header, rep(row, ceiling(megabytes * 1e6 / (nchar(row) + 1)))), path)
  path
}

.uxu_app <- function(omic, code) {
  skip_if_no_e2e_browser()
  root <- file.path(tempdir(), paste0("uxu-", omic, "-", Sys.getpid()))
  dir.create(root)
  driver <- e2e_new_app_driver(case_id = paste0("UXU-", omic), launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_with_failure_artifacts(driver, paste0("UXU-", omic), {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, "uxu", root, timeout = 60000L)
    driver$get_chromote_session()$Network$enable()
    code(driver, root)
  })
}

test_that("UXU proteomics: the import button waits for a first, a second and a replaced file", {
  .uxu_app("proteomics", function(driver, root) {
    button <- e2e_input_id("proteomics", "import", "process_data")
    report <- e2e_input_id("proteomics", "import", "search_results_standard")
    fasta <- e2e_input_id("proteomics", "import", "fasta_file_standard")
    e2e_wait_for_input_id(driver, report, timeout = 120000L)
    e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "format_override"), "diann",
      timeout = 60000L)
    first <- .uxu_file(root, "report.tsv", "Run\tProtein.Group\tPrecursor.Id", "a\tP00001\tPEPTIDE2", 3)
    sequences <- .uxu_file(root, "synthetic.fasta", ">sp|P00001|ONE_HUMAN One OS=Homo sapiens OX=9606 GN=ONE",
      "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIA", 2)
    .uxu_slow(driver, "first file", button, report, first)
    # On this page a button that still lacks a file is off and says which, so there is nothing to press.
    expect_true(.uxu_state(driver, button, report)$disabled)
    expect_match(e2e_read_until(function() .uxu_why(driver, button), "FASTA", 60000L), "FASTA", fixed = TRUE)
    .uxu_slow(driver, "second file", button, fasta, sequences)
    second <- .uxu_file(root, "report2.tsv", "Run\tProtein.Group\tPrecursor.Id", "b\tP00001\tPEPTIDE2", 3)
    .uxu_slow(driver, "replaced file", button, report, second)

    # A broken replacement: the button stays off and says why, and the earlier file is not imported in its place.
    press <- function() driver$run_js(sprintf("document.getElementById(%s).click();",
      jsonlite::toJSON(button, auto_unbox = TRUE)))
    broken <- function(label, path) {
      driver$get_chromote_session()$Network$setBlockedURLs(urls = list("*/upload/*"))
      .uxu_upload(driver, report, path)
      Sys.sleep(5)
      driver$get_chromote_session()$Network$setBlockedURLs(urls = list())
      state <- .uxu_state(driver, button, report)
      .uxu_print(label, state)
      state
    }
    failed <- broken("failed upload", first)
    press()
    Sys.sleep(1)
    pressed <- .uxu_state(driver, button, report)
    .uxu_print("failed upload, after a press", pressed)
    expect_false(failed$uploading)
    expect_true(failed$off)
    expect_match(failed$note, "did not arrive", fixed = TRUE)
    expect_identical(as.numeric(pressed$presses), as.numeric(failed$presses))
    # The same file can be chosen again, and the button is free once it has arrived.
    .uxu_upload(driver, report, first)
    Sys.sleep(5)
    again <- .uxu_state(driver, button, report)
    .uxu_print("same file again", again)
    expect_false(again$off)
    expect_identical(again$note, "")
    # Closing the file window without a choice empties the box; a press then asks for the file.
    broken("failed once more", second)
    driver$run_js(sprintf("document.getElementById(%s).dispatchEvent(new Event('cancel', {bubbles: true}));",
      jsonlite::toJSON(report, auto_unbox = TRUE)))
    emptied <- .uxu_state(driver, button, report)
    .uxu_print("box emptied", emptied)
    expect_false(emptied$off)
    e2e_wait_for_idle(driver, timeout = 120000L)
    expect_true(.uxu_state(driver, button, report)$disabled)
    why <- e2e_read_until(function() .uxu_why(driver, button), "search results", 60000L)
    cat("\nUXU reason after the box was emptied:", why, "\n")
    expect_match(why, "search results", fixed = TRUE)
  })
})

test_that("UXU metabolomics: the import button waits for a second assay file", {
  .uxu_app("metabolomics", function(driver, root) {
    button <- e2e_input_id("metabolomics", "import", "process_import")
    assay1 <- e2e_input_id("metabolomics", "import", "assay1_file_std")
    assay2 <- e2e_input_id("metabolomics", "import", "assay2_file_std")
    e2e_wait_for_input_id(driver, assay1, timeout = 120000L)
    small <- .uxu_file(root, "assay1.csv", "Name,s1,s2,s3", "compound,1,2,3", 1e-6)
    .uxu_upload(driver, assay1, small)
    .uxu_until(driver, button, assay1, FALSE)
    e2e_wait_for_idle(driver, timeout = 120000L)
    Sys.sleep(2)
    .uxu_print("first assay read", .uxu_state(driver, button, assay1))
    large <- .uxu_file(root, "assay2.csv", "Name,s1,s2,s3", "compound,1,2,3", 3)
    .uxu_slow(driver, "second assay", button, assay2, large)
  })
})

# The page's own "Ready"/"Next" words, seen or not, while a second upload of the table is under way.
.uxu_words <- function(driver) driver$get_js(paste0("Array.from(document.querySelectorAll('.omic-bar .omic-status'))",
  ".filter(function(e){return e.offsetParent !== null && getComputedStyle(e).visibility === 'visible';}).length"))

test_that("UXU transcriptomics: the import button waits for a count table, first and replaced; a failed one is dropped", {
  .uxu_app("transcriptomics", function(driver, root) {
    button <- e2e_input_id("transcriptomics", "import", "process_import")
    counts <- e2e_input_id("transcriptomics", "import", "assay1_file_std")
    e2e_wait_for_input_id(driver, counts, timeout = 120000L)
    header <- "gene_id,s1,s2,s3"
    first <- .uxu_file(root, "counts.csv", header, "gene,1,2,3", 3)
    .uxu_slow(driver, "count table", button, counts, first)
    second <- .uxu_file(root, "counts2.csv", header, "gene,4,5,6", 3)
    .uxu_speed(driver, 300000)
    .uxu_upload(driver, counts, second)
    .uxu_until(driver, button, counts, TRUE)
    expect_identical(as.integer(.uxu_words(driver)), 0L)
    .uxu_until(driver, button, counts, FALSE)
    .uxu_speed(driver, -1)
    e2e_wait_for_idle(driver, timeout = 120000L)
    expect_identical(as.integer(.uxu_words(driver)), 1L)

    driver$get_chromote_session()$Network$setBlockedURLs(urls = list("*/upload/*"))
    .uxu_upload(driver, counts, first)
    Sys.sleep(5)
    driver$get_chromote_session()$Network$setBlockedURLs(urls = list())
    failed <- .uxu_state(driver, button, counts)
    .uxu_print("failed count table", failed)
    expect_match(failed$note, "did not arrive", fixed = TRUE)
    driver$run_js(sprintf("document.getElementById(%s).dispatchEvent(new Event('cancel', {bubbles: true}));",
      jsonlite::toJSON(counts, auto_unbox = TRUE)))
    e2e_wait_for_idle(driver, timeout = 120000L)
    emptied <- .uxu_state(driver, button, counts)
    .uxu_print("box emptied", emptied)
    expect_false(emptied$off)
    # Nothing is left chosen, so the earlier table cannot be imported behind an empty box.
    expect_true(emptied$disabled)
  })
})
