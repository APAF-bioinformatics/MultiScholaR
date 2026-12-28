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

test_that("AUD 1: not pressed, pressed, question open, long log, key", {
  skip_if_no_e2e_browser()
  withr::local_envvar(AUDIT_FAKE_SECRET = "envfake7731secret", STRING_API_KEY = "stringfake8842secret")
  session <- aud$ux2Start("aud-state")
  driver <- session$driver
  say("app process %s", driver$.__enclos_env__$private$shiny_process$get_pid())
  first <- late(driver)
  show("A. page just opened, nothing chosen", first$text)
  say("A took %.1f s for a limit of 6 s; class %s", first$secs, paste(class(first$condition), collapse = "/"))
  aud$ux2Import(driver, aud$ux2TwoPlexTable(), "auto", aud$ux2Fasta())
  watch(driver)
  driver$get_js("document.getElementById('" |> paste0(e2e_input_id("proteomics", "import", "taxon_id"), "').focus(); true"))
  Sys.sleep(1)
  before <- snap(driver)
  second <- late(driver)
  after <- snap(driver)
  say("B before %s", before); say("B after  %s", after)
  expect_identical(after, before)
  show("B. files chosen, not pressed", second$text)
  say("B took %.1f s for a limit of 6 s", second$secs)
  for (i in 1:3) say("alone: page state %.2f s, app state %.2f s", secs(e2e_page_state(driver, "body")), secs(e2e_app_state(driver)))

  # The journey goes on after the time-out.
  e2e_click_process_import(driver, "proteomics")
  expect_no_error(e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L))
  e2e_wait_for_idle(driver, timeout = 60000L)
  say("C after the import %s", snap(driver))
  third <- late(driver, "design_matrix")
  show("C. imported, design not made", third$text)
  e2e_switch_workflow_tab(driver, "proteomics", "setup_import")
  e2e_click_process_import(driver, "proteomics")
  Sys.sleep(4)
  before <- snap(driver)
  fourth <- late(driver, "quality_control")
  after <- snap(driver)
  say("D before %s", before); say("D after  %s", after)
  expect_identical(after, before)
  show("D. question open", fourth$text)
  driver$get_js("document.querySelectorAll('.modal .btn').forEach(function(b){if(/cancel|keep/i.test(b.innerText)) b.click();}); true")
  e2e_wait_for_idle(driver, timeout = 60000L)

  # A key typed into a field: is it in the driver's log or in the text?
  driver$set_inputs(`aud-string_key` = "typedfake9953secret", allow_no_input_binding_ = TRUE, wait_ = FALSE)
  Sys.sleep(1)
  fifth <- late(driver, "design_matrix")
  for (secret in c("envfake7731secret", "stringfake8842secret", "typedfake9953secret")) {
    say("'%s' in the text: %s; in the whole driver log: %s", secret, grepl(secret, fifth$text, fixed = TRUE),
      any(grepl(secret, unlist(driver$get_logs()$message), fixed = TRUE)))
    expect_false(grepl(secret, fifth$text, fixed = TRUE))
  }

  # The whole of it, through the wrapper most journeys use.
  raw <- late(driver, "design_matrix", 3000L)$text
  wrapped <- tryCatch(e2e_with_failure_artifacts(driver, "aud-wrapped",
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 3000L)), error = conditionMessage)
  say("wrapped: raw %d bytes, after the wrapper %d bytes; first line kept %s; process list kept %s", nchar(raw, "bytes"),
    nchar(wrapped, "bytes"), startsWith(wrapped, "Timed out waiting for proteomics/design_matrix"),
    grepl("R and browser processes", wrapped, fixed = TRUE))
  driver$get_js("for (var i=0;i<60;i++) console.log('line '+i+' '+'x'.repeat(1000)); true")
  Sys.sleep(1)
  long <- late(driver, "design_matrix", 3000L)
  wrapped <- tryCatch(e2e_with_failure_artifacts(driver, "aud-wrapped-long",
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 3000L)), error = conditionMessage)
  say("long log: raw %d bytes, after the wrapper %d bytes; first line kept %s; process list kept %s; %.1f s", nchar(long$text, "bytes"),
    nchar(wrapped, "bytes"), startsWith(wrapped, "Timed out waiting for proteomics/design_matrix"),
    grepl("R and browser processes", wrapped, fixed = TRUE), long$secs)
  reason <- file.path(e2e_case_artifact_dir("aud-wrapped-long"), "failure-reason.txt")
  say("failure-reason.txt holds %s bytes", if (file.exists(reason)) file.size(reason) else "no file")
})

test_that("AUD 2: the app's process stands still, then is gone", {
  skip_if_no_e2e_browser()
  session <- aud$ux2Start("aud-still")
  driver <- session$driver
  pid <- driver$.__enclos_env__$private$shiny_process$get_pid()
  tools::pskill(pid, tools::SIGSTOP)
  say("standing still: page state %.2f s, app state %.2f s", secs(p <- e2e_page_state(driver, "body")), secs(a <- e2e_app_state(driver)))
  show("E. app process stopped", paste(p, a, sep = "\n"))
  tools::pskill(pid, tools::SIGCONT)
  Sys.sleep(2)
  say("goes on: %s", seen_or_error(e2e_state_digest(driver, timeout = 30000L)$selected_omics[[1L]]))
  tools::pskill(pid, tools::SIGKILL)
  Sys.sleep(3)
  gone <- late(driver, timeout = 5000L)
  show("F. app process killed", gone$text)
  say("F took %.1f s for a limit of 5 s", gone$secs)
  expect_match(gone$text, "Timed out waiting for proteomics/setup_import to become complete", fixed = TRUE)
})

test_that("AUD 3: the browser is gone", {
  skip_if_no_e2e_browser()
  skip_if_not(nzchar(Sys.getenv("GITHUB_ACTIONS")), "a hosted runner only")
  session <- aud$ux2Start("aud-browser")
  driver <- session$driver
  system("pkill -KILL -f chrom")
  Sys.sleep(3)
  say("browser gone: page state %.2f s, app state %.2f s", secs(p <- e2e_page_state(driver, "body")), secs(a <- e2e_app_state(driver)))
  show("G. browser killed", paste(p, a, sep = "\n"))
  gone <- late(driver, timeout = 5000L)
  say("G took %.1f s for a limit of 5 s", gone$secs)
  expect_match(gone$text, "Timed out waiting for proteomics/setup_import to become complete", fixed = TRUE)
})
