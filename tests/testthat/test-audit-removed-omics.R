library(testthat)
for (e in parse(testthat::test_path("test-ux-fix2-da-no-samples.R"))) {
  if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}
plain <- function(x) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(x, collapse = " || ")))
say <- function(...) cat("AUD |", paste(..., sep = " | "), "\n")
audModals <- function(env = parent.frame()) {
  shown <- new.env(parent = emptyenv()); shown$html <- character()
  testthat::local_mocked_bindings(showModal = function(ui, ...) shown$html <- c(shown$html, as.character(ui)),
    removeModal = function(...) invisible(NULL), .package = "shiny", .env = env)
  shown
}
# replicates correlate at about 0.99, except the samples in `noisy` (per assay); `empty` hold no value in that assay
audObject <- function(omic, noisy, empty = list(), groups = rep(c("A", "B", "C"), each = 4L)) {
  object <- omicsDaContrastsFixture(omic); slot <- if (omic == "lipid") "lipid_data" else "metabolite_data"
  object@design_matrix$group <- groups
  s <- as.character(object@design_matrix$Run)
  assays <- methods::slot(object, slot)
  for (a in names(assays)) withr::with_seed(match(a, names(assays)), {
    profile <- rnorm(60L, 10, 3)
    for (x in s) assays[[a]][[x]] <- profile + rnorm(60L, 0, .3)
    for (x in noisy[[a]]) assays[[a]][[x]] <- rnorm(60L, 10, 3)
    for (x in empty[[a]]) assays[[a]][[x]] <- NA_real_
  })
  methods::slot(object, slot) <- assays
  object
}
A <- paste0("S", 1:4)
cases <- list(
  none = list(noisy = list(), asks = 0L),
  one_sample_both = list(noisy = list(pos = "S1", neg = "S1"), asks = 0L),
  one_left = list(noisy = list(pos = "S1", neg = "S1"), asks = 0L, groups = c("A", "A", "A", "single", rep(c("B", "C"), each = 4L))),
  group_both = list(noisy = list(pos = A, neg = A), asks = 1L),
  group_one_assay = list(noisy = list(pos = A), asks = 1L),
  group_mixed = list(noisy = list(pos = A, neg = A[1:2]), asks = 1L),
  pooled = list(noisy = list(pos = A, neg = A), asks = 1L, groups = rep(c("Pool", "B", "C"), each = 4L)),
  two_groups = list(noisy = list(pos = c(A, paste0("S", 5:8)), neg = A), asks = 1L),
  # S1, S2 fail in both assays; S3, S4 hold no value in pos and pass in neg: pos has no value of the group left
  empty_there = list(noisy = list(pos = A[1:2], neg = A[1:2]), empty = list(pos = A[3:4]), asks = 1L),
  all = list(noisy = list(pos = paste0("S", 1:12), neg = paste0("S", 1:12)), asks = 0L))
if (!nzchar(Sys.getenv("AUD_EXPORT_ONLY"))) for (omic in c("lipid", "metab")) for (name in names(cases)) local({
  omic <- omic; name <- name; case <- cases[[name]]
  test_that(paste("audit", omic, name), {
    make <- omicsDaContrastsFixture
    object <- audObject(omic, case$noisy, case$empty %||% list(), case$groups %||% rep(c("A", "B", "C"), each = 4L))
    build <- noSamplesCase; environment(build) <- list2env(list(omicsDaContrastsFixture = function(omic) object), parent = environment(noSamplesCase))
    fx <- build(omic); m <- fx$workflow$state_manager; shown <- audModals()
    notes <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) { notes <<- c(notes, plain(as.character(ui))); "id" }, removeNotification = function(...) NULL, .package = "shiny")
    table <- function() { o <- m$getState(); substr(digest::digest(list(methods::slot(o, if (omic == "lipid") "lipid_data" else "metabolite_data"), as.data.frame(o@design_matrix)), algo = "sha256"), 1, 16) }
    has_list <- exists("omicsCorrelationRemoval", asNamespace("MultiScholaR"))
    suppressMessages(suppressWarnings(shiny::testServer(fx$norm, args = list(id = "norm", workflow_data = fx$workflow, experiment_paths = fx$paths, omic_type = fx$type, experiment_label = "test"), {
      nd <- session$returned
      nd$post_norm_obj <- getWorkflowStateReference(m, paste0(omic, "_normalized")); nd$normalization_complete <- TRUE
      text <- function() if (has_list) plain(output$correlation_removed_samples$html) else "<base>"
      k <- 0L; go <- function(id) { k <<- k + 1L; do.call(session$setInputs, stats::setNames(list(k), id)) }
      session$setInputs(ruv_grouping_variable = "group", min_pearson_correlation_threshold = 0)
      go("apply_correlation_filter")   # an earlier filter that removed nothing
      say(omic, name, "at 0:", m$current_state, "LIST", text())
      st <- fx$workflow$tab_status; st$differential_analysis <- "complete"; fx$workflow$tab_status <- st
      full <- function() list(snapshot = digest::digest(m$.context$snapshot), tabs = fx$workflow$tab_status, summary = output$correlation_filter_summary, list = text(),
        fields = digest::digest(list(nd$correlation_results, nd$correlation_filtered_obj, nd$correlation_filtering_complete)))
      before <- full(); notes <<- character()
      session$setInputs(min_pearson_correlation_threshold = 0.5)
      go("apply_correlation_filter")
      say(omic, name, "asks", length(shown$html), plain(shown$html))
      if (has_list) expect_identical(length(shown$html), case$asks)
      if (length(shown$html)) {
        now <- full(); say(omic, name, "after question changed:", paste(names(now)[!mapply(identical, now, before)], collapse = ","), "notes", paste(notes, collapse = " // "))
        go("cancel_correlation_loss"); now <- full(); expect_true(identical(now, before), label = paste(omic, name, "Cancel leaves everything"))
        k0 <- length(shown$html); go("apply_correlation_filter"); expect_identical(length(shown$html), k0 + 1L); go("confirm_correlation_loss")
      }
      say(omic, name, "applied:", m$current_state, table(), "LIST", text(), "SUMMARY", plain(output$correlation_filter_summary), "NOTES", paste(notes, collapse = " // "), "TABS", paste(names(fx$workflow$tab_status), unlist(fx$workflow$tab_status), collapse = " "))
      go("skip_correlation_filter"); say(omic, name, "skipped:", m$current_state, table(), "LIST", text())
      if (has_list) expect_no_match(text(), "Removed")
    })))
  })
})

# Cancel, then the export: which threshold does the saved session name?
for (omic in c("lipid", "metab")) local({
  omic <- omic
  test_that(paste("audit", omic, "the session exported after Cancel names the threshold the table was filtered with"), {
    object <- audObject(omic, list(pos = A, neg = A))
    build <- noSamplesCase; environment(build) <- list2env(list(omicsDaContrastsFixture = function(omic) object), parent = environment(noSamplesCase))
    fx <- build(omic); m <- fx$workflow$state_manager; shown <- audModals()
    fx$workflow$contrasts_tbl <- NULL
    suppressMessages(suppressWarnings(shiny::testServer(fx$norm, args = list(id = "norm", workflow_data = fx$workflow, experiment_paths = fx$paths, omic_type = fx$type, experiment_label = "test"), {
      nd <- session$returned
      nd$post_norm_obj <- getWorkflowStateReference(m, paste0(omic, "_normalized")); nd$normalization_complete <- TRUE
      session$setInputs(norm_method = "none", ruv_mode = "skip", apply_itsd = FALSE, ruv_grouping_variable = "group", min_pearson_correlation_threshold = 0.1)
      session$setInputs(apply_correlation_filter = 1L); before <- nd$ruv_run_inputs$min_pearson_correlation_threshold; k <- length(shown$html)
      if (k) session$setInputs(confirm_correlation_loss = 1L)
      # the noisy group still passes at a low threshold or is confirmed; what counts is the last applied one
      applied <- 0.1
      session$setInputs(min_pearson_correlation_threshold = 0.6); session$setInputs(apply_correlation_filter = 2L)
      asked <- length(shown$html) - k
      session$setInputs(cancel_correlation_loss = 1L)
      say(omic, "asked at 0.6:", asked, "kept threshold", nd$ruv_run_inputs$min_pearson_correlation_threshold, "applied", applied, "state", m$current_state)
      session$setInputs(export_session = 1L); session$flushReact()
      files <- list.files(fx$paths$source_dir, pattern = "summary.*txt$", full.names = TRUE)
      for (f in files) say(omic, "summary file", basename(f), paste(grep("orrelation", readLines(f, warn = FALSE), value = TRUE), collapse = " // "))
      if (asked) expect_identical(nd$ruv_run_inputs$min_pearson_correlation_threshold, applied)
    })))
  })
})
