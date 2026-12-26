# Audit probe (synthetic data only): what forgets the not-tested comparisons, and that the current results' own lines stay.
for (f in c("test-kit204-prot-da-not-tested.R", "test-omic-da-module.R")) for (e in parse(testthat::test_path(f)))
  if (is.call(e) && (identical(e[[1L]], as.name("<-")) || identical(e[[1L]], as.name("library")))) eval(e)
r12_say <- function(...) cat("\nR12|", ..., "\n")
said <- "The comparison B_vs_A was not tested: no sample is in group B."
test_that("R12 the real cut, an import and an undo of a later step, per omic", {
  for (omic in c("metabolomics", "transcriptomics", "lipidomics", "proteomics")) {
    key <- omicGuiConfig(omic)$da$status_key
    status <- stats::setNames(as.list(rep("complete", 6)), c("setup_import", "design_matrix", "quality_control", "normalization", key, "session_summary"))
    wd <- shiny::reactiveValues(state_manager = NULL, tab_status = status, config_list = list())
    server <- function(input, output, session) { mod_omic_da_server("de", wd, list(), omic, "x", omicGuiConfig(omic)$da) }
    utils::capture.output(log <- local({ out <- character(); shiny::testServer(server, {
      session$flushReact(); ns <- session$makeScope("de"); held <- function() paste(shiny::isolate(omicDaNotTestedHeld(ns)()), collapse = " ")
      act <- list(
        "undo of the summary only" = function() wd$analysis_undone <- list(count = 90L, steps = "session_summary"),
        "tables updated only" = function() wd$state_update_trigger <- Sys.time(),
        "late filter cut (markStepsUndone)" = function() markStepsUndone(wd, "raw_data_s4", notify = function(...) NULL, undone = c("normalized", "correlation_filtered")),
        "new import (announceOmicRestart)" = function() announceOmicRestart(wd))
      for (n in names(act)) { omicDaNotTested(ns)(said); session$flushReact(); act[[n]](); session$flushReact(); out <<- c(out, paste(omic, "|", n, "| held after:", if (nzchar(held())) "KEPT" else "forgotten")) }
    }); out }))
    for (l in log) r12_say(l)
    expect_identical(sub(".*: ", "", log), c("KEPT", "KEPT", "forgotten", "forgotten"), info = omic)
  }
})
test_that("R12 metabolomics load, done and refused", {
  held <- function() { s <- shiny::getDefaultReactiveDomain(); s$userData[[grep("daNotTested$", ls(s$userData), value = TRUE)[[1L]]]] }
  run <- function(setup) omicDaW1Drive(setup, list(seed = function(ctx) { v <- held(); v(said) }, load = omicDaW1FeatureSteps("main")$load,
    look = function(ctx) ctx$keep("nt", shiny::isolate(held()()))))$captures$look$nt
  env <- environment()
  a <- run(omicDaW1FeatureSetup("metab", env = env)); b <- run(omicDaW1FeatureSetup("metab", session_assays = c("LCMS_Pos", "LCMS_Neg"), env = env))
  r12_say("metabolomics load done:", paste(a, collapse = " "), "| refused:", paste(b, collapse = " ")); expect_identical(a, character())
})
test_that("R12 the current results' own lines stay, on the page, in the record and in the report", {
  design <- k204Design(); design$batch <- rep(c("b1", "b2"), c(8L, 4L)); f <- k204Owner(k204Object(k204Values(complete = TRUE), design))
  f$da$contrasts_available <- k204Pairs; f$workflow$contrasts_tbl <- data.frame(contrasts = k204Pairs)
  k204Quiet(runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group + batch", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), f$da, f$workflow, f$paths, f$workflow$contrasts_tbl, NULL, publish = FALSE))
  wd <- shiny::reactiveValues(state_manager = f$manager, tab_status = list(), config_list = list(), design_matrix = design)
  lines <- function(x) length(gregexpr("was not tested", x, fixed = TRUE)[[1L]][gregexpr("was not tested", x, fixed = TRUE)[[1L]] > 0])
  shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) registerOmicDaPreRunWarnings(output, wd, "proteomics", input, omicDaNotTested(session))), {
    session$flushReact(); omicDaNotTested(session)(said); session$flushReact(); before <- as.character(output$da_residual_df_lines$html)
    omicDaForgetNotTested(session); session$flushReact(); after <- as.character(output$da_residual_df_lines$html)
    r12_say("page lines before:", lines(before), "| after the forgetting:", lines(after), "|", gsub("\\s+", " ", gsub("<[^>]+>", "", after)))
    expect_identical(lines(after), 2L); expect_false(grepl("B_vs_A", after))
  })
  source_dir <- f$paths$source_dir
  record <- buildWorkflowAnalysisRecord(f$manager)
  writeLines(jsonlite::toJSON(record, auto_unbox = TRUE, digits = I(17), null = "null", na = "null", force = TRUE), file.path(source_dir, "analysis_record.json"))
  text <- daResidualDfReportParagraph(source_dir, "proteins"); r12_say("report paragraph:", gsub("\\s+", " ", text)); expect_identical(lines(text), 2L)
  r12_say("copied table:", paste(k204Copied(f)$table$contrasts, collapse = ","))
})
