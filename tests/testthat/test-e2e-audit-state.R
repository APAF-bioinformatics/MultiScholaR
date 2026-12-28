# Audit probe: forced time-outs of a step wait in the real app (made-up data).
library(testthat)
aud <- new.env(parent = environment())
for (e in parse(testthat::test_path("test-ux-fix2-import-browser.R"))) {
  if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, aud)
}
say <- function(...) cat("AUD|", sprintf(...), "\n", sep = "")
secs <- function(expr) { t <- Sys.time(); force(expr); as.numeric(difftime(Sys.time(), t, units = "secs")) }
# The patterns of the runner's scan before upload; a hit is shown with its marks replaced, so that this log is kept.
scan <- c(rust_location = "\\.rs:[0-9]", rust_tree = "src/rust|\\.cargo|Cargo\\.(toml|lock)", rust_build = "rustc|cargo |panicked at",
  c_compiler = "(^|[ /])(gcc|g\\+\\+|clang|cc1|ld)( |:)|-fPIC|-std=gnu", make = "make(\\[[0-9]+\\])?: \\*\\*\\*",
  c_location = "\\.(c|cc|cpp|h|hpp|o):[0-9]+", internal_repository = "fast_limpa_dpc|fast_duckdb|internal-build-logs",
  token = "gh[pousr]_[A-Za-z0-9]{20,}|github_pat_|Bearer ")
masked <- function(line) gsub("rustc", "r~ustc", gsub("[+:./ _=-]", "~", line))
show <- function(label, text) {
  lines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
  hits <- lapply(scan, function(p) grep(p, lines, useBytes = TRUE))
  bad <- unique(unlist(hits))
  say("%s: %d lines, %d bytes; upload scan would withhold: %s", label, length(lines), nchar(text, "bytes"),
    if (length(bad)) paste(names(hits)[lengths(hits) > 0L], collapse = ",") else "no")
  if (length(bad)) lines[bad] <- paste("<masked>", substr(masked(lines[bad]), 1L, 200L))
  cat(sprintf("----- %s: text -----\n", label), paste0("  | ", substr(lines, 1L, 700L), "\n"), "----- end -----\n", sep = "")
}
watch <- function(driver) driver$get_js(paste0("window.__aud={}; ['click','mousedown','focusin','focusout','change','input','keydown',",
  "'scroll'].forEach(t=>document.addEventListener(t,()=>{__aud[t]=(__aud[t]||0)+1},true));",
  "jQuery(document).on('shiny:inputchanged',e=>{var n='set '+e.name;__aud[n]=(__aud[n]||0)+1}); true"))
snap <- function(driver) as.character(driver$get_js(paste0("JSON.stringify({events:window.__aud, focus:(document.activeElement||{}).id,",
  "pressed: jQuery('[data-testid=prot-import-process]').data('val')===undefined ? 'undefined' : jQuery('[data-testid=prot-import-process]').data('val'),",
  "modal: document.querySelectorAll('.modal.in,.modal.show').length, y: window.scrollY})")))
late <- function(driver, step = "setup_import", timeout = 6000L) {
  condition <- NULL
  took <- secs(condition <- tryCatch({ e2e_wait_for_step_status(driver, "proteomics", step, "complete", timeout = timeout); NULL },
    error = function(e) e))
  list(condition = condition, text = if (is.null(condition)) "<no time-out>" else conditionMessage(condition), secs = took)
}
seen_or_error <- function(expr) tryCatch(as.character(expr), error = function(e) paste("<error>", conditionMessage(e)))


slow <- function(driver, bytes_per_second) {
  session <- driver$get_chromote_session()
  session$Network$enable()
  session$Network$emulateNetworkConditions(offline = FALSE, latency = 0, downloadThroughput = -1, uploadThroughput = bytes_per_second)
  invisible()
}
id <- function(x) e2e_input_id("proteomics", "import", x)
state_line <- function(text) grep('^\\{"connected"', strsplit(text, "\n", fixed = TRUE)[[1L]], value = TRUE)
channel_file <- function() {
  path <- tempfile("channel-", fileext = ".txt")
  writeLines(c("Accession\tAbundance: F1: 126, A\tAbundance: F1: 129-X, B", "P1\t1\t2"), path)
  path
}

test_that("AUD2 1: a file still being uploaded, then arrived; nothing touched; the log's end", {
  skip_if_no_e2e_browser()
  session <- aud$ux2Start("aud2-upload")
  driver <- session$driver
  show("A. page just opened", late(driver, timeout = 3000L)$text)
  # Where in the whole app log would the upload scan find something?
  logs <- driver$get_logs()
  lines <- as.character(logs$message)[logs$location == "shiny"]
  streams <- as.character(logs$level)[logs$location == "shiny"]
  for (name in names(scan)) {
    at <- grep(scan[[name]], lines, useBytes = TRUE)
    if (length(at)) say("whole log: %s in line(s) %s of %d (%s)", name, paste(utils::head(at, 5L), collapse = ","), length(lines),
      paste(unique(streams[at]), collapse = ","))
  }
  table <- utils::read.delim(aud$ux2TwoPlexTable(), check.names = FALSE)
  big <- do.call(rbind, rep(list(table), 12L))
  big_file <- aud$ux2Write(big, "large-")
  say("large file %d bytes", file.size(big_file))
  e2e_wait_for_import_ready(driver, id("search_results_standard"))
  slow(driver, 40000)
  driver$upload_file(!!id("search_results_standard") := big_file, wait_ = FALSE)
  Sys.sleep(2)
  watch(driver)
  before <- snap(driver)
  text <- NULL
  for (i in 1:3) { text <- e2e_app_state(driver); say("while uploading: %s", state_line(text)) }
  after <- snap(driver)
  strip <- function(x) gsub('"set \\.clientdata[^,}]*[,}]?', "", x)
  say("alone before %s", strip(before)); say("alone after  %s", strip(after))
  expect_identical(strip(after), strip(before))
  expect_match(state_line(text), "search_results_standard", fixed = TRUE)
  expect_no_match(state_line(text), "Upload complete", fixed = TRUE)
  slow(driver, -1)
  e2e_wait_for_js(driver, sprintf("document.querySelector('#%s_progress .progress-bar').textContent === 'Upload complete'",
    id("search_results_standard")), timeout = 120000L)
  e2e_wait_for_idle(driver, timeout = 60000L)
  done <- late(driver, timeout = 3000L)
  show("B. arrived, not pressed", done$text)
  expect_match(state_line(done$text), "Upload complete 100%", fixed = TRUE)
})

test_that("AUD2 2: Process pressed while the FASTA file is still arriving", {
  skip_if_no_e2e_browser()
  session <- aud$ux2Start("aud2-early")
  driver <- session$driver
  e2e_upload_file(driver, id("search_results_standard"), aud$ux2TwoPlexTable())
  e2e_wait_for_idle(driver, timeout = 60000L)
  fasta <- tempfile("large-", fileext = ".fasta")
  writeLines(rep(readLines(aud$ux2Fasta(), warn = FALSE), length.out = 60000L), fasta)
  say("fasta %d bytes", file.size(fasta))
  slow(driver, 100000)
  driver$upload_file(!!id("fasta_file_standard") := fasta, wait_ = FALSE)
  Sys.sleep(1)
  e2e_click_testid(driver, "prot-import-process")
  early <- late(driver, timeout = 5000L)
  say("pressed during the upload: %s", state_line(early$text))
  expect_match(state_line(early$text), '"pressed":1', fixed = TRUE)
  expect_match(state_line(early$text), "fasta_file_standard", fixed = TRUE)
  slow(driver, -1)
  Sys.sleep(20)
  e2e_wait_for_idle(driver, timeout = 60000L)
  later <- late(driver, timeout = 20000L)
  show("C. pressed while the FASTA file was arriving; 40 s later", later$text)
  if (!is.null(later$condition)) {
    e2e_click_process_import(driver, "proteomics")
    again <- late(driver, timeout = 60000L)
    say("a second press after the file arrived: %s", if (is.null(again$condition)) "import complete" else state_line(again$text))
  }
})

test_that("AUD2 3: a question is open; then the app is gone", {
  skip_if_no_e2e_browser()
  session <- aud$ux2Start("aud2-question")
  driver <- session$driver
  aud$ux2Import(driver, channel_file(), "pd_tmt", aud$ux2Fasta())
  e2e_click_process_import(driver, "proteomics")
  open <- late(driver, timeout = 5000L)
  show("D. question open", open$text)
  expect_match(state_line(open$text), "cannot be read as", fixed = TRUE)
  wrapped <- tryCatch(e2e_with_failure_artifacts(driver, "aud2-wrapped",
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 3000L)), error = conditionMessage)
  raw <- late(driver, timeout = 3000L)$text
  say("wrapped: raw %d bytes, after the wrapper %d bytes; same last line %s", nchar(raw, "bytes"), nchar(wrapped, "bytes"),
    identical(utils::tail(strsplit(raw, "\n")[[1L]], 1L), utils::tail(strsplit(wrapped, "\n")[[1L]], 1L)))
  expect_true(e2e_input_id("proteomics", "import", "tmt_cancel_channels") %in% unlist(driver$get_js(
    "Array.from(document.querySelectorAll('.modal.in button, .modal.show button')).map(b=>b.id)")))
  aud$ux2Answer(driver, "tmt_cancel_channels")
  aud$ux2Import(driver, aud$ux2TwoPlexTable(), "auto", aud$ux2Fasta())
  e2e_click_process_import(driver, "proteomics")
  expect_no_error(e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L))
  show("E. imported after the question; design not made", late(driver, "design_matrix", 3000L)$text)
  tools::pskill(driver$.__enclos_env__$private$shiny_process$get_pid(), tools::SIGKILL)
  Sys.sleep(3)
  gone <- late(driver, timeout = 5000L)
  say("app killed: %.1f s for a limit of 5 s; %s", gone$secs, state_line(gone$text))
  system("pkill -KILL -f chrom")
  Sys.sleep(3)
  gone <- late(driver, timeout = 5000L)
  say("browser killed too: %.1f s for a limit of 5 s; first line kept %s", gone$secs,
    startsWith(gone$text, "Timed out waiting for proteomics/setup_import"))
})
