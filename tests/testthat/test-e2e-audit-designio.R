library(testthat)
# AUDIT PROBE (branch audit-designio-1225, never merged). Lines starting `APR` are what the run found.
for (.apr_call in parse(testthat::test_path("test-e2e-ux-fix-model.R"))) {
  if (is.call(.apr_call) && identical(.apr_call[[1L]], as.name("<-"))) eval(.apr_call)
}
.apr_ini <- function(app) paste(grep("formula", readLines(file.path(app$paths$source_dir, "config.ini")), value = TRUE), collapse = " / ")
.apr_results <- function(app, route) {
  file <- e2e_get_download(app$driver, e2e_input_id(app$omic, "da", "download_da_results"),
    artifact_dir = e2e_case_artifact_dir(app$label), filename = paste0(route, "-da.download"))
  if (identical(readBin(file, "raw", 2L), charToRaw("PK"))) {
    sheet <- paste0(file, ".xlsx"); file.copy(file, sheet, overwrite = TRUE); as.data.frame(openxlsx::read.xlsx(sheet))
  } else utils::read.delim(file, sep = if (grepl("\t", readLines(file, n = 1L))) "\t" else ",", check.names = FALSE)
}
.apr_run <- function(app, route) {
  .uxm_tab(app, "da")
  e2e_click_da_load_session(app$driver, app$omic); e2e_wait_for_idle(app$driver, timeout = 240000L)
  cat("APR", app$omic, route, "box after Load Filtered Session:", .uxm_box(app), "| config.ini:", .apr_ini(app), "\n")
  e2e_click_da_run(app$driver, app$omic, timeout = 60000L)
  if (identical(app$omic, "proteomics")) e2e_click_optional_input_id(app$driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 30000L)
  e2e_wait_for_step_status(app$driver, app$omic, if (identical(app$omic, "proteomics")) "differential_expression" else "differential_analysis", "complete", timeout = 300000L)
  .apr_results(app, route)
}
.apr_import <- function(app, folder) {
  .uxm_tab(app, "design")
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "show_import_modal"), timeout = 120000L)
  e2e_set_input_and_idle(app$driver, e2e_input_id(app$omic, "design", if (identical(app$omic, "proteomics")) "import_dir_text" else "import_dir"), folder, timeout = 60000L)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_import"), timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
  .uxm_said(app, paste("APR after importing", basename(folder)))
  e2e_wait_for_step_status(app$driver, app$omic, "design_matrix", "complete", timeout = 180000L)
}
.apr_typed <- function(app, lane) {
  if (identical(app$omic, "proteomics")) guiEntryInstallUniprotCache(app$paths)
  e2e_upload_lane_inputs(app$driver, lane)
  e2e_click_process_import(app$driver, app$omic)
  e2e_wait_for_step_status(app$driver, app$omic, "setup_import", "complete", timeout = 180000L)
  .uxm_design(app, lane)
}
.apr_files <- "^(design_matrix|contrast_strings|data_cln.*|assay_manifest|column_mapping|manifest|config)\\.(tab|txt|json|ini)$"
.apr_design <- function(folder) utils::read.delim(file.path(folder, "design_matrix.tab"), colClasses = "character", check.names = FALSE)

# B: design formula with batch; normalised; then only the formula is changed on the Design page and saved; exported; loaded.
.apr_formula <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  app <- .uxm_start(paste0("APRB-", lane_id), omic); app$lane_id <- lane_id
  e2e_with_failure_artifacts(app$driver, app$label, {
    .apr_typed(app, lane)
    .uxm_qc_norm(app)
    builder <- function(input) e2e_input_id(omic, "design", paste0("builder-", input))
    .uxm_tab(app, "design")
    e2e_set_input_and_idle(app$driver, builder("main_tabs"), "Formula", timeout = 60000L)
    e2e_set_input_and_idle(app$driver, builder("formula_string"), "~ 0 + group", timeout = 60000L)
    e2e_click_input_id(app$driver, builder("save_results"), timeout = 120000L)
    e2e_wait_for_idle(app$driver, timeout = 120000L)
    .uxm_said(app, "APR after saving the formula without batch")
    e2e_click_input_id(app$driver, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 60000L)
    e2e_wait_for_idle(app$driver, timeout = 120000L)
    .uxm_said(app, "APR after confirming")
    .uxm_tab(app, "da")
    cat("APR", omic, "box after the save:", .uxm_box(app), "| config.ini:", .apr_ini(app), "\n")
    if (identical(omic, "proteomics")) e2e_switch_workflow_tab(app$driver, omic, "normalization") else e2e_switch_workflow_tab(app$driver, omic, "norm", timeout = 120000L)
    e2e_wait_for_idle(app$driver, timeout = 120000L)
    Sys.sleep(2)
    e2e_click_norm_export(app$driver, omic)
    e2e_wait_for_idle(app$driver, timeout = 240000L); Sys.sleep(3)
    .uxm_said(app, "APR after the second export")
    results <- .apr_run(app, "formula")
    .uxm_said(app, "APR after the run")
    cat("APR", omic, "after the run: box", .uxm_box(app), "| config.ini:", .apr_ini(app), "| rows", nrow(results), "\n")
    expect_identical(.uxm_box(app), "~ 0 + group")
    app$design_dir <- app$paths$source_dir
    .uxm_compare(app, lane, "APR-formula")
  })
}

# A: a project with a saved design imports a folder in which two samples' names were corrected (values and groups follow);
# then the project's own folder is opened in a new project.
.apr_mix <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  Y <- file.path(tempdir(), paste0("apr-corrected-", lane_id, "-", Sys.getpid()))
  X <- file.path(tempdir(), paste0("apr-projectfolder-", lane_id, "-", Sys.getpid()))
  app <- .uxm_start(paste0("APRA-", lane_id), omic); app$lane_id <- lane_id
  right <- NULL; names2 <- NULL
  e2e_with_failure_artifacts(app$driver, app$label, {
    .apr_typed(app, lane)
    dir.create(Y); file.copy(list.files(app$paths$source_dir, pattern = .apr_files, full.names = TRUE), Y)
    design <- .apr_design(Y)
    names2 <- c(design$Run[design$group == "KO"][[1L]], design$Run[design$group == "WT"][[1L]])
    at <- match(names2, design$Run)
    for (column in setdiff(names(design), "Run")) design[[column]][at] <- design[[column]][rev(at)]
    utils::write.table(design, file.path(Y, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    for (file in list.files(Y, pattern = "^data_cln", full.names = TRUE)) {
      data <- utils::read.delim(file, check.names = FALSE, colClasses = "character")
      if (all(names2 %in% names(data))) names(data)[match(names2, names(data))] <- rev(names2) else {
        old <- data$Run; data$Run[old == names2[[1L]]] <- names2[[2L]]; data$Run[old == names2[[2L]]] <- names2[[1L]] }
      utils::write.table(data, file, sep = "\t", row.names = FALSE, quote = FALSE)
    }
    before <- tools::md5sum(list.files(app$paths$source_dir, pattern = .apr_files, full.names = TRUE))
    .apr_import(app, Y)
    after <- tools::md5sum(names(before))
    ofY <- tools::md5sum(file.path(Y, basename(names(before))))
    cat("APR", omic, "two samples with corrected names:", paste(names2, collapse = ", "), "\n")
    for (i in seq_along(before)) cat("APR", omic, "project folder after the import:", basename(names(before))[[i]], if (identical(unname(before[i]), unname(after[i]))) "UNCHANGED (the earlier design's)" else "replaced",
      if (identical(unname(before[i]), unname(ofY[i]))) "(the same file in both folders)", "\n")
    dir.create(X); file.copy(list.files(app$paths$source_dir, pattern = .apr_files, full.names = TRUE), X)
    .uxm_qc_norm(app)
    right <- .apr_run(app, "imported")
  })
  e2e_stop_driver(app$driver)
  second <- .uxm_start(paste0("APRAB-", lane_id), omic); second$lane_id <- lane_id
  e2e_with_failure_artifacts(second$driver, second$label, {
    if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(second$paths)
    .apr_import(second, X)
    .uxm_qc_norm(second)
    wrong <- .apr_run(second, "reopened")
    id <- intersect(c("lipid_id", "metabolite_id", "Protein.Ids"), names(right))[[1L]]
    key <- function(t) paste(t[[id]], t[["assay"]] %||% "")
    fc <- intersect(c("logFC", "log2FC"), names(right))[[1L]]
    both <- intersect(key(right), key(wrong)); a <- right[match(both, key(right)), ]; b <- wrong[match(both, key(wrong)), ]
    cat("APR", omic, "features in both", length(both), "; comparison", unique(a$comparison), "/", unique(b$comparison), "; max |fold change difference|", max(abs(a[[fc]] - b[[fc]]), na.rm = TRUE),
      "; features whose sign differs", sum(sign(a[[fc]]) != sign(b[[fc]]), na.rm = TRUE), "\n")
    cat("APR", omic, "first five, corrected folder:", format(a[[fc]][1:5], digits = 4), "| project folder reopened:", format(b[[fc]][1:5], digits = 4), "\n")
    expect_equal(b[[fc]], a[[fc]], tolerance = 1e-6)
  })
}

test_that("APR lipidomics formula", .apr_formula("lipid_canonical", "lipidomics"))
test_that("APR metabolomics formula", .apr_formula("metab_lc", "metabolomics"))
test_that("APR LFQ formula", .apr_formula("prot_lfq", "proteomics"))
test_that("APR lipidomics mixed folder", .apr_mix("lipid_canonical", "lipidomics"))
test_that("APR metabolomics mixed folder", .apr_mix("metab_lc", "metabolomics"))
test_that("APR LFQ mixed folder", .apr_mix("prot_lfq", "proteomics"))
