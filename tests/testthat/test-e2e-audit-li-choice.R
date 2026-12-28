library(testthat)
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)
# Audit: options after a load, a second load and a new import; Normalization and differential pages.
go <- function(omic, lane_id) {
  skip_if_no_e2e_browser()
  family <- if (omic == "transcriptomics") .uxn_rna() else .uxn_wide(omic)
  root <- file.path(tempdir(), paste0("AUDF-", omic, "-", Sys.getpid())); dir.create(root)
  label <- paste0("AF-", omic); paths <- family$paths(root, label)
  run <- function(code, reopen = FALSE) { driver <- .uxn_start(omic, label, root, reopen); on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, label, code(driver)) }
  run(function(driver) { family$analyse(driver, family$seed, paths, ready = function(driver) .uxn_choose(driver, omic, family$choices))
    .uxn_export_again(driver, omic, paths, family$export) })
  .uxn_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json"))
  archives <- .uxn_archives(paths); archive <- archives[[which.max(as.numeric(file.mtime(archives)))]]
  page <- function(driver) { p <- .uxn_page(driver, omic, family$norm_tab, family$da_tab); p[grep("^(ruv_|da_|treat|norm_method|k_pen|formula)", names(p))] }
  show <- function(tag, p) cat("\nAUDF", omic, tag, "|", paste(names(p), p, sep = "=", collapse = "; "), "\n")
  altered <- .uxn_alter(family$seed)
  run(reopen = TRUE, function(driver) {
    family$analyse(driver, altered, paths, design_only = TRUE)
    family$load(driver, archive); one <- page(driver); show("load 1", one)
    .uxn_choose(driver, omic, list(da = list(da_q_val_thresh = 0.3)))
    family$load(driver, archive); two <- page(driver); show("load 2", two)
    # away and back by hand on the Normalization page; the cutoff is left as the load filled it
    .uxn_choose(driver, omic, list(norm = list(ruv_k_user = 3))); .uxn_choose(driver, omic, list(norm = list(ruv_k_user = 2)))
    family$analyse(driver, altered, paths, design_only = TRUE)
    after <- page(driver); show("after new import", after)
    expect_identical(unname(after[["treat_lfc_cutoff"]]), "0")
    expect_identical(unname(after[["ruv_k_user"]]), "2")
    expect_identical(unname(after[["da_q_val_thresh"]]), if (identical(two[["da_q_val_thresh"]], "0.3")) "0.3" else "0.05")
  })
}
for (omic in c("lipidomics", "transcriptomics")) local({ omic <- omic; test_that(paste("F", omic), { go(omic) }) })
