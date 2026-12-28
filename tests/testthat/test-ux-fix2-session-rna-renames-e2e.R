library(testthat)

# The design audit's exchanged-names steps in RNA: a session exported, then two sample names exchanged and their groups
# with them, saved; the project reopened, that session loaded and the same data imported again. No sample is in a group
# that is not its own.

test_that("UXC transcriptomics: a session saved before names were exchanged brings its own names", {
  skip_if_no_e2e_browser()
  skipWithoutTrxDeclReference()
  h <- new.env(parent = environment())
  for (file in c("test-e2e-trx-journey.R", "test-e2e-ux-fix2-design-reopen.R")) {
    for (e in parse(testthat::test_path(file))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, h)
  }
  omic <- "transcriptomics"
  timeout <- 300000L
  reference <- trxDeclReference("trx_edge_12")
  counts <- file.path(reference$dir, "counts.tsv")
  design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  expected <- stats::setNames(design$group, design$Run)[order(design$Run)]
  groups <- c("RPMI", "Sera")
  pair <- vapply(groups, function(group) design$Run[design$group == group][[1L]], "")
  root <- file.path(tempdir(), paste0("uxc-trx-", Sys.getpid()))
  dir.create(root)
  by_name <- function(dir) {
    table <- utils::read.delim(file.path(dir, "design_matrix.tab"))
    stats::setNames(table$group, table$Run)[order(table$Run)]
  }

  first <- h$.uxp_start("trx_edge_12", omic, root, FALSE)
  e2e_with_failure_artifacts(first$driver, first$label, {
    h$.e2e_trx_import(first$driver, counts, timeout)
    e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = timeout)
    h$.e2e_trx_design(first$driver, design, timeout)
    e2e_wait_for_step_status(first$driver, omic, "design_matrix", "complete", timeout = timeout)
    h$.e2e_trx_qc(first$driver, timeout)
    e2e_wait_for_step_status(first$driver, omic, "quality_control", "complete", timeout = timeout)
    h$.uxp_tab(first, "norm")
    e2e_choose_ruv_design(first$driver, omic, "groups_all_features", timeout = timeout)
    e2e_click_testid(first$driver, "trx-norm-run", timeout = timeout)
    e2e_wait_for_step_status(first$driver, omic, "normalization", "complete", timeout = timeout)
    e2e_click_testid(first$driver, "trx-norm-export-session", timeout = timeout)
    until <- Sys.time() + 300
    while (!file.exists(file.path(first$source_dir, "filtered_session_latest.json"))) {
      if (Sys.time() > until) stop("Timed out waiting for the session file", call. = FALSE)
      Sys.sleep(1)
    }
    e2e_wait_for_idle(first$driver, timeout = timeout)

    h$.uxp_design_tab(first)
    h$.uxp_set(first, "main_tabs", "Rename Samples")
    for (step in list(c(pair[[1L]], "uxc_held"), c(pair[[2L]], pair[[1L]]), c("uxc_held", pair[[2L]]))) {
      e2e_set_selectize_values(first$driver, h$.uxp_id(first, "sample_to_rename"), step[[1L]], timeout = 60000L,
        multiple = FALSE)
      h$.uxp_set(first, "new_sample_name", step[[2L]])
      h$.uxp_click(first, "rename_sample")
      e2e_wait_for_idle(first$driver, timeout = 120000L)
    }
    h$.uxp_set(first, "main_tabs", "Assign Metadata")
    for (side in 1:2) {
      e2e_set_selectize_values(first$driver, h$.uxp_id(first, "selected_runs"), pair[[side]], timeout = 60000L)
      e2e_wait_for_input_id(first$driver, h$.uxp_id(first, "replicate_start"), timeout = 60000L)
      e2e_set_selectize_values(first$driver, h$.uxp_id(first, "factor1_select"), groups[[side]], timeout = 60000L,
        multiple = FALSE)
      h$.uxp_click(first, "assign_metadata")
      e2e_wait_for_idle(first$driver, timeout = 120000L)
    }
    h$.uxp_click(first, "save_results")
    e2e_wait_for_idle(first$driver, timeout = 120000L)
    try(e2e_click_input_id(first$driver, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 20000L))
    e2e_wait_for_idle(first$driver, timeout = 240000L)
    Sys.sleep(5)
    cat("UXC trx after the second save:", paste(names(by_name(first$source_dir)), by_name(first$source_dir), sep = "=",
      collapse = " "), "\n")
    expect_identical(by_name(first$source_dir), expected)
  })
  e2e_stop_driver(first$driver)

  second <- h$.uxp_start("trx_edge_12", omic, root, TRUE)
  e2e_with_failure_artifacts(second$driver, second$label, {
    h$.uxp_tab(second, "de")
    e2e_click_testid(second$driver, "trx-da-load-session", timeout = timeout)
    said <- ""
    until <- Sys.time() + 600
    while (!grepl("loaded[.]", said) && Sys.time() < until) {
      Sys.sleep(1)
      for (confirm in c("confirm_load_session", "confirm_replace_session")) second$driver$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true",
        jsonlite::toJSON(e2e_input_id(omic, "da", confirm), auto_unbox = TRUE)))
      said <- h$.uxp_said(second)
    }
    cat("UXC trx load said:", substr(said, 1L, 600L), "\n")
    e2e_wait_for_idle(second$driver, timeout = 240000L)
    h$.uxp_page(second, "after the session is loaded")
    h$.uxp_tab(second, "import")
    h$.e2e_trx_import(second$driver, counts, timeout)
    e2e_wait_for_step_status(second$driver, omic, "setup_import", "complete", timeout = timeout)
    # The design table shows ten rows at a time; all of them are read.
    h$.uxp_page(second, "after the data are imported again")
    second$driver$get_js("window.jQuery('table.dataTable').DataTable().page.len(100).draw(); true")
    Sys.sleep(3)
    e2e_wait_for_idle(second$driver, timeout = 240000L)
    rows <- paste0(" ", names(expected), " ", expected, " ")
    page <- e2e_read_until(function() h$.uxp_page(second, "after the data are imported again, every row"),
      function(page) all(vapply(rows, grepl, NA, x = page$table, fixed = TRUE)))
    cat("UXC trx said:", substr(h$.uxp_said(second), 1L, 600L), "\n")
    for (sample in names(expected)) expect_match(page$table, paste0(" ", sample, " ", expected[[sample]], " "),
      fixed = TRUE, info = sample)
    h$.uxp_click(second, "save_results")
    e2e_wait_for_idle(second$driver, timeout = 120000L)
    try(e2e_click_input_id(second$driver, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 20000L))
    e2e_wait_for_idle(second$driver, timeout = 240000L)
    Sys.sleep(5)
    cat("UXC trx saved:", paste(names(by_name(second$source_dir)), by_name(second$source_dir), sep = "=",
      collapse = " "), "\n")
    expect_identical(by_name(second$source_dir), expected)
  })
})
