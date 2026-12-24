test_that("probe: the interactive volcano of the desktop audit's small lipid set", {
  testthat::skip_if_not(workflowOwnerCapable())
  ns <- asNamespace("MultiScholaR")
  read <- function(n) as.data.frame(readr::read_tsv(testthat::test_path("zzglim", n), show_col_types = FALSE))
  design <- read("design.tab")
  for (logged in c(TRUE)) for (omic in c("lipid")) {
    lg <- function(t) { for (s in intersect(design$Run, names(t))) t[[s]] <- log2(t[[s]] + 1); t }
    pos <- lg(read("pos.tab")); neg <- lg(read("neg.tab"))
    object <- methods::new("LipidomicsAssayData", lipid_data = list(LCMS_Pos = pos, LCMS_Neg = neg), design_matrix = design,
      sample_id = "Run", group_id = "group", lipid_id_column = names(pos)[1], annotation_id_column = names(pos)[2])
    paths <- list(source_dir = tempfile(), da_output_dir = tempfile(), publication_graphs_dir = tempfile())
    for (p in paths) dir.create(p)
    workflow <- list2env(list(contrasts_tbl = data.frame(contrasts = "groupKO-groupWT", friendly_names = "KO_vs_WT"),
      design_matrix = design, config_list = list(da = list(mode = "probe")),
      tab_status = list(normalization = "complete", differential_analysis = "pending")), parent = emptyenv())
    workflow <- omicsTestOwner(object, "lipid_correlation_filtered", workflow = workflow, omic_type = "lipidomics", experiment_paths = paths)
    testthat::local_mocked_bindings(showNotification = function(ui, ...) { cat("NOTE:", paste(as.character(ui), collapse = " "), "\n"); "id" },
      removeNotification = function(...) NULL, .package = "shiny")
    logger::log_threshold(logger::INFO)
    logger::log_appender(logger::appender_stdout)
    shiny::testServer(function(input, output, session) {
      ns$mod_lipid_da_server("de", workflow, paths, "lipidomics", "probe")
    }, {
      session$setInputs(`de-da_q_val_thresh` = 0.05, `de-treat_lfc_cutoff` = 0, `de-formula_string` = "~ 0 + group", `de-volcano_interactive` = TRUE)
      session$flushReact()
      session$setInputs(`de-run_da_analysis` = 1L)
      session$flushReact()
      for (assay in c("LCMS_Pos", "LCMS_Neg")) {
        session$setInputs(`de-volcano_contrast` = "KO_vs_WT", `de-volcano_assay` = assay)
        session$flushReact()
        out <- tryCatch(output[["de-volcano_glimma"]], error = function(e) conditionMessage(e))
        cat("VOLCANO", assay, ":", substr(paste(as.character(out$html %||% out), collapse = " "), 1, 300), "\n")
      }
    })
  }
  expect_true(TRUE)
})
