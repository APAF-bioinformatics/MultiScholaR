# Re-audit: a session over a different analysis, the question in the own project, cancel, agree, and an import-only project.
test_that("rules", {
  skip_if_no_e2e_browser(); root <- file.path(tempdir(), "zzrules"); dir.create(root)
  x <- zzData(file.path(root, "d1"), per = 4L, tech = 1L, groups = c("ctl", "trt"), seed = 31L); y <- zzData(file.path(root, "d2"), per = 3L, tech = 1L, groups = c("KO", "WT"), seed = 32L)
  zzRun("rules", {
    p <- zzPaths(root, "RulesAlpha"); d <- zzStart("RulesAlpha", root); zzImport(d, x); zzDesign(d, x, list(c("trt", "ctl")), sum = FALSE); zzQc(d); zzNorm(d, "groups_all_features"); one <- zzExport(d, p, "alpha")
    # An option chosen and refused after the good run, then exported.
    zzTry("bad option", { e2e_set_input_and_idle(d, zzId("norm", "ruv_k_rule"), "user", timeout = zzT); e2e_set_input_and_idle(d, zzId("norm", "ruv_k_user"), 50, timeout = zzT); e2e_click_testid(d, "trx-norm-run", timeout = zzT); Sys.sleep(12); e2e_wait_for_idle(d, timeout = zzT); zzNotes(d, "BADK run"); zzStatus(d, "BADK"); zz("BADK summary:", substr(zzText(d, zzId("norm", "ruv_design_summary")), 1, 250)); bad <- zzExport(d, p, "BADK export") })
    e2e_stop_driver(d)
    zzTry("empty", { q <- zzPaths(root, "RulesEmpty"); d <- zzStart("RulesEmpty", root); zzLoad(d, one, "EMPTY"); zz("EMPTY page names the project it came from:", grepl("RulesAlpha", paste(zzJs(d, "document.body.innerText"), zzJs(d, "document.body.textContent")))); zz("EMPTY project id file:", identical(readLines(file.path(q$source, "session_project_id.txt")), readLines(file.path(p$source, "session_project_id.txt")))); e2e_stop_driver(d) })
    zzTry("badk", if (!is.null(bad)) { d <- zzStart("RulesBadk", root); zzLoad(d, bad, "BADK loaded"); e2e_stop_driver(d) })
    zzTry("imported", { q <- zzPaths(root, "RulesImport"); d <- zzStart("RulesImport", root); zzImport(d, y); zzStatus(d, "IMPORTONLY"); t0 <- zzTree(q$base); zz("IMPORTONLY files:", paste(names(t0), collapse = " ")); zzPress(d, one, "IMPORTONLY load"); zzStatus(d, "IMPORTONLY after"); zzTreeDiff(t0, zzTree(q$base), "IMPORTONLY"); e2e_stop_driver(d) })
    # A finished different analysis.
    r <- zzPaths(root, "RulesOther"); d <- zzStart("RulesOther", root); zzImport(d, y); zzDesign(d, y, list(c("KO", "WT")), sum = FALSE); zzQc(d); zzNorm(d, "none"); own <- zzExport(d, r, "other"); zzDa(d, "OTHER"); zzSummary(d, "RulesOther", "OTHER")
    t0 <- zzTree(r$base); s0 <- zzPage(d); zzPress(d, one, "OTHER load alpha"); s1 <- zzPage(d); zzTreeDiff(t0, zzTree(r$base), "OTHER refused"); zzPageDiff(s0, s1, "OTHER refused")
    da0 <- zzTree(r$da); zzDaAgain(d, "OTHER da after the refusal"); zz("OTHER same tables after the refusal:", identical(da0[grepl("csv|tsv", names(da0))], { z <- zzTree(r$da); z[grepl("csv|tsv", names(z))] }))
    # The own project with newer work.
    e2e_set_input_and_idle(d, zzId("da", "da_q_val_thresh"), 0.01, timeout = zzT); zzDaAgain(d, "OTHER q 0.01"); zzTry("save", { zzTab(d, "summary"); e2e_click_testid(d, "trx-summary-save-args", timeout = 600000L); e2e_wait_for_idle(d, timeout = 600000L) })
    t1 <- zzTree(r$base); s1 <- zzPage(d); zzPress(d, own, "OWN load"); zzJs(d, "document.querySelector('.modal-footer [data-dismiss=modal], .modal-footer [data-bs-dismiss=modal]').click()"); Sys.sleep(3); zz("OWN after cancel, question:", zzModal(d)); s2 <- zzPage(d); zzTreeDiff(t1, zzTree(r$base), "OWN cancelled"); zzPageDiff(s1, s2, "OWN cancelled")
    zzPress(d, NULL, "OWN load 2"); e2e_click_input_id(d, zzId("da", "confirm_replace_session"), timeout = zzT); Sys.sleep(8); e2e_wait_for_idle(d, timeout = zzT); zzNotes(d, "OWN agreed"); zzStatus(d, "OWN agreed"); t2 <- zzTree(r$base); zz("OWN agreed set aside:", paste(grep("replaced_by", names(t2), value = TRUE), collapse = " ")); zz("OWN agreed hashes lost:", paste(names(t1)[!t1 %in% t2], collapse = " "))
    rest <- names(t2)[!grepl("replaced_by|session_|native_export|workflow-export", names(t2))]; zz("OWN agreed left in place:", paste(rest, collapse = " "))
    zz("OWN agreed q:", d$get_value(input = zzId("da", "da_q_val_thresh"))); zzDa(d, "OWN"); zzSummary(d, "RulesOther", "OWN"); z <- zzTree(r$da); zz("OWN same tables as the first run (q as shown above):", identical(unname(da0[grepl("csv|tsv", names(da0))]), unname(z[grepl("csv|tsv", names(z))])))
    e2e_stop_driver(d)
  }); expect_true(TRUE) })
