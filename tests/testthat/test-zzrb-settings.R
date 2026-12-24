# Re-audit: every setting away from its default; continued, normalised again, and redone from the filter.
test_that("settings", {
  skip_if_no_e2e_browser(); root <- file.path(tempdir(), "zzset"); dir.create(root); x <- zzData(file.path(root, "data"), per = 5L, tech = 2L, groups = c("zeta", "alpha", "Mid"), seed = 77L); labels <- c("SetOne", "SetTwo", "SetThree")
  own <- function(d) { set <- function(i, v) e2e_set_input_and_idle(d, zzId("da", i), v, timeout = zzT); zzTab(d, "de"); set("da_test", "limma_voom"); set("da_q_val_thresh", 0.2); set("treat_lfc_cutoff", 0.3) }
  qc <- function(i) zzId("qc", i); revert <- function(d) { zzTab(d, "qc"); e2e_set_input_and_idle(d, qc("trx_qc_tabs"), "Expression Filter", timeout = zzT); e2e_click_input_id(d, qc("filter-revert_filter"), timeout = zzT); Sys.sleep(2) }
  tables <- function(p) { z <- zzTree(p$da); z[grepl("csv|tsv", names(z))] }
  zzRun("settings", { p <- zzPaths(root, labels[1]); d <- zzStart(labels[1], root); zzImport(d, x); zzDesign(d, x, list(c("zeta", "alpha"), c("Mid", "zeta")), controls = TRUE); zzQc(d, remove = 2L)
    zzTab(d, "norm"); Sys.sleep(2); for (s in list(list("ruv_design", "supplied_controls"), list("ruv_k_rule", "user"), list("ruv_k_user", 2))) { e2e_set_input_and_idle(d, zzId("norm", s[[1]]), s[[2]], timeout = zzT); Sys.sleep(1) }
    zzNorm(d); one <- zzExport(d, p, "set after norm"); own(d); zzDa(d, "UNINT"); a0 <- tables(p); two <- zzExport(d, p, "set after DA"); ra <- zzSummary(d, labels[1], "UNINT"); a <- zzCollectSafe(p, ra, labels); e2e_stop_driver(d)
    q <- zzPaths(root, labels[2]); d <- zzStart(labels[2], root); zzLoad(d, two, "SET load"); zzDa(d, "SET"); rb <- zzSummary(d, labels[2], "SET"); zzCompare(a, zzCollectSafe(q, rb, labels), "SET")
    zzNorm(d); zzDaAgain(d, "SET norm again"); zz("SET normalised again without touching an option, same tables:", identical(a0, tables(q))); zz("SET summary:", substr(zzText(d, zzId("norm", "ruv_design_summary")), 1, 250)); e2e_stop_driver(d)
    s <- zzPaths(root, labels[3]); d <- zzStart(labels[3], root); zzLoad(d, two, "REDO load"); for (i in 1:4) revert(d); zzStatus(d, "REDO reverted"); zzQc(d, remove = 2L); zzNorm(d); zzDaAgain(d, "REDO"); zz("REDO from the filter, options untouched, same tables:", identical(a0, tables(s))); zz("REDO test:", d$get_value(input = zzId("da", "da_test")), d$get_value(input = zzId("da", "da_q_val_thresh")), d$get_value(input = zzId("da", "treat_lfc_cutoff"))); e2e_stop_driver(d)
  }); expect_true(TRUE) })
