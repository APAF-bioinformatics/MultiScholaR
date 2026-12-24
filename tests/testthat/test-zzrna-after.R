# After a load: ticks, undo, normalisation again, reset, import again, another omic.
test_that("after a load", {
  skip_if_no_e2e_browser(); root <- file.path(tempdir(), "zzafter"); dir.create(root)
  x <- zzData(file.path(root, "data"), per = 4L, tech = 2L, groups = c("zeta", "alpha"), seed = 21L)
  drivers <- list(); on.exit(for (d in drivers) try(e2e_stop_driver(d))); qc <- function(i) zzId("qc", i); labels <- c("AftOne", "AftTwo", "AftThree", "AftFour")
  hashes <- function(p) { f <- sort(list.files(p$da, pattern = "[.](csv|tsv)$", recursive = TRUE)); stats::setNames(unname(tools::md5sum(file.path(p$da, f))), f) }
  revert <- function(d, tag) { zzTab(d, "qc"); e2e_set_input_and_idle(d, qc("trx_qc_tabs"), "Expression Filter", timeout = zzT); e2e_click_input_id(d, qc("filter-revert_filter"), timeout = zzT); Sys.sleep(2)
    e2e_click_optional_input_id(d, qc("filter-confirm_revert"), timeout = zzT); zz(tag, "note:", zzText(d, qc("filter-revert_note"))); zzNotes(d, tag); zzStatus(d, tag) }
  zzRun("after", {
    p <- zzPaths(root, labels[[1]]); d <- zzStart(labels[[1]], root); drivers$a <- d
    zzImport(d, x); zzDesign(d, x, list(c("zeta", "alpha"))); zzQc(d); zzNorm(d, "groups_all_features"); one <- zzExport(d, p, "aft norm"); zzDa(d, "u"); a <- hashes(p)
    zzNorm(d); zzNotes(d, "UNINT norm again"); zzDa(d, "u2"); a2 <- hashes(p); zz("UNINT norm again same tables:", identical(a, a2))
    e2e_stop_driver(d)
    q <- zzPaths(root, labels[[2]]); d <- zzStart(labels[[2]], root); drivers$b <- d; zzLoad(d, one, "AFT load")
    zzNorm(d); zzNotes(d, "AFT norm again"); zzStatus(d, "AFT norm again"); zz("AFT norm again log:", substr(zzText(d, zzId("norm", "norm_log")), 1, 400)); zzDa(d, "AFT norm again"); zz("AFT norm again same tables:", identical(a, hashes(q)))
    zzTab(d, "norm"); e2e_click_testid(d, "trx-norm-reset", timeout = zzT); Sys.sleep(3); zzNotes(d, "AFT reset"); zzStatus(d, "AFT reset"); zzNorm(d, "groups_all_features"); zzDa(d, "AFT reset+norm"); zz("AFT reset+norm same tables:", identical(a, hashes(q)))
    zzNorm(d, "none"); zzDa(d, "AFT none"); zz("AFT none now differs (expected TRUE):", !identical(a, hashes(q)))
    zzLoad(d, NULL, "AFT load own project without a file"); e2e_stop_driver(d)
    s <- zzPaths(root, labels[[3]]); d <- zzStart(labels[[3]], root); drivers$c <- d; zzLoad(d, one, "REV load"); for (i in 1:3) revert(d, paste("REV revert", i))
    zzQc(d); zzNorm(d, "groups_all_features"); zzDa(d, "REV redone"); zz("REV redone same tables:", identical(a, hashes(s))); e2e_stop_driver(d)
    s <- zzPaths(root, labels[[4]]); d <- zzStart(labels[[4]], root); drivers$e <- d; zzLoad(d, one, "IMP load"); zzTab(d, "design"); zz("IMP design page:", substr(zzText(d, "transcriptomics_workflow-design-builder-defined_contrasts_display"), 1, 200))
    zzTab(d, "import"); zz("IMP import page:", substr(gsub("[[:space:]]+", " ", zzJs(d, "document.querySelector('#transcriptomics_workflow-transcriptomics_tabs') ? document.querySelector('.tab-pane.active .tab-pane.active, .tab-pane.active').innerText : ''")), 1, 900))
    e2e_upload_file(d, zzId("import", "assay1_file_std"), x$counts); e2e_wait_for_idle(d, timeout = zzT); e2e_click_testid(d, "trx-import-process", timeout = zzT); Sys.sleep(5); e2e_wait_for_idle(d, timeout = zzT); zzNotes(d, "IMP import again"); zzStatus(d, "IMP import again")
    zz("IMP modal:", gsub("[[:space:]]+", " ", zzJs(d, "Array.from(document.querySelectorAll('.modal.show, .modal.in')).map(e=>e.innerText).join(' ')")))
    zzJs(d, "document.querySelectorAll('[data-testid=\"tile-lipidomics\"]').length > 0 && (document.querySelector('[data-testid=\"tile-lipidomics\"]').click(), true)"); Sys.sleep(10); zzNotes(d, "ADD omic"); zz("ADD omic digest:", substr(tryCatch(jsonlite::toJSON(e2e_state_digest(d), auto_unbox = TRUE), error = function(e) conditionMessage(e)), 1, 1500))
    zzStatus(d, "ADD omic")
  }); expect_true(TRUE)
})
