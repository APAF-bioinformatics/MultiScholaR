library(testthat)
# Audit: the correlation filter's removed samples and question, proteomics (audit branch only).
for (e in parse(testthat::test_path("test-ux-stopped-filter.R"))) {
  if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}
audModals <- function(env = parent.frame()) {
  shown <- new.env(parent = emptyenv()); shown$html <- character()
  testthat::local_mocked_bindings(showModal = function(ui, ...) shown$html <- c(shown$html, as.character(ui)),
    removeModal = function(...) invisible(NULL), .package = "shiny", .env = env)
  shown
}
plain <- function(x) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(x, collapse = " || ")))
say <- function(...) cat("AUD |", paste(..., sep = " | "), "\n", file = stderr())
removedText <- function(seen) if (is.function(seen$removed_text)) tryCatch(plain(seen$removed_text()), error = function(e) paste("<none>", conditionMessage(e))) else "<base>"
hash <- function(m) { s <- usfState(list(manager = m)); d <- as.data.frame(s@protein_quant_table); substr(digest::digest(list(d, as.data.frame(s@design_matrix)), algo = "sha256"), 1, 16) }
dims <- function(m) { s <- usfState(list(manager = m)); sprintf("%s %dx%d", m$current_state, nrow(s@protein_quant_table), usfSamples(s)) }
sampleBest <- function(object) {
  pairs <- protNormCoreQuiet(pearsonCorForSamplePairs(object, tech_rep_remove_regex = "pool", correlation_group = "group"))
  n <- paste0(object@sample_id, c(".x", ".y"))
  best <- tapply(rep(pairs$pearson_correlation, 2L), c(as.character(pairs[[n[1]]]), as.character(pairs[[n[2]]])), max)
  design <- as.data.frame(object@design_matrix)
  data.frame(sample = names(best), best = as.numeric(best), group = design$group[match(names(best), as.character(design[[object@sample_id]]))])
}
for (case in list(c("LFQ", "worker", "skip"), c("LFQ", "process", "manual"), c("TMT", "process", "skip"), c("DIA", "worker", "manual"),
  c("DIA", "process", "skip"), c("DIA_LIMPA", "worker", "covariates"), c("DIA_LIMPA", "process", "correction"))) local({
  type <- case[[1L]]; managed <- case[[2L]] == "worker"; ruv <- case[[3L]]; limpa <- type == "DIA_LIMPA"
  tag <- paste(case, collapse = "/")
  test_that(paste("audit", tag), {
    skip_if_not(workflowOwnerCapable())
    shown <- audModals()
    norm <- function(press) do.call(press, c(list("run_normalization"), if (!limpa) list(ruv_mode = ruv)))
    r <- usfDrive(make = if (limpa) protNormW1LimpaOwner else protNormCoreOwner, type = if (!limpa) type, managed = managed, steps = function(press, seen) {
      m <- seen$fixture$manager; w <- seen$fixture$workflow
      full <- function() list(snapshot = digest::digest(m$.context$snapshot), tabs = shiny::isolate(w$tab_status), summary = seen$correlation_text(), ruv = tryCatch(seen$ruv_text(), error = function(e) ""),
        list = removedText(seen), files = tools::md5sum(list.files(seen$fixture$root, recursive = TRUE, full.names = TRUE, pattern = "[.](tsv|png|pdf|RDS|tab|txt|xlsx)$")))
      asks <- function() length(shown$html)
      go <- function(button, ...) { k <- asks(); press(button, ...); if (asks() > k) { say(tag, "ASKED", plain(shown$html[asks()])); press("confirm_correlation_loss") } }
      norm(press)
      say(tag, "normalised", dims(m), hash(m))
      b <- sampleBest(usfState(list(manager = m))); say(tag, "best", paste(b$sample, b$group, round(b$best, 4), collapse = "; "))
      gmax <- sort(tapply(b$best, b$group, max)); lossT <- mean(gmax[1:2])
      cand <- sort(unique(b$best)); someT <- NA
      for (x in cand) { t <- x + 1e-9; gone <- b$best < t; if (any(gone) && all(tapply(!gone, b$group, any))) someT <- t }
      say(tag, "thresholds some", format(someT, digits = 12), "group loss", format(lossT, digits = 12), names(gmax)[1])
      # a plain filter
      go("apply_correlation_filter", min_pearson_correlation_threshold = if (is.na(someT)) 0.5 else someT)
      say(tag, "some", dims(m), hash(m), "asks", asks(), removedText(seen), gsub("\\s+", " ", seen$correlation_text()))
      expected <- if (is.na(someT)) b$sample[b$best < 0.5] else b$sample[b$best < someT]
      say(tag, "expected removed", paste(expected, collapse = ","))
      seen$some_asks <- asks()
      if (limpa) { press("apply_ruv_covariates", ruv_mode = ruv); say(tag, "covariates", dims(m), hash(m), removedText(seen)) }
      # a later step's marks, then the question and Cancel over an earlier filter's result
      st <- shiny::isolate(w$tab_status); st$differential_expression <- "complete"; st$enrichment_analysis <- "complete"; w$tab_status <- st
      session_before <- full(); head_before <- hash(m); notes <- length(seen$log$notes)
      press("apply_correlation_filter", min_pearson_correlation_threshold = lossT)
      if (asks() > seen$some_asks) {
        now <- full(); say(tag, "after question, changed:", paste(names(now)[!mapply(identical, now, session_before)], collapse = ","))
        press("cancel_correlation_loss"); now <- full()
        seen$cancel_changed <- names(now)[!mapply(identical, now, session_before)]
        say(tag, "after cancel, changed:", paste(seen$cancel_changed, collapse = ","), "notes", paste(utils::tail(seen$log$notes, length(seen$log$notes) - notes), collapse = " // "))
        # asked again, then twice pressed
        k <- asks(); press("apply_correlation_filter"); say(tag, "asked again after cancel", asks() - k)
        if (!managed) { real <- get("workflowPressRefused", asNamespace("MultiScholaR")); testthat::with_mocked_bindings({ press("confirm_correlation_loss"); say(tag, "confirm while a step runs, changed:", paste(names(full())[!mapply(identical, full(), session_before)], collapse = ",")) }, workflowPressRefused = function(...) TRUE, .package = "MultiScholaR") }
        press("confirm_correlation_loss"); c1 <- digest::digest(m$.context$snapshot); press("confirm_correlation_loss"); say(tag, "second confirm changed", !identical(c1, digest::digest(m$.context$snapshot)))
        say(tag, "tabs", paste(names(shiny::isolate(w$tab_status)), unlist(shiny::isolate(w$tab_status)), collapse = " "))
      } else say(tag, "no question shown")
      say(tag, "loss", dims(m), hash(m), removedText(seen))
      rec <- function() { steps <- withDIAStateScope(m, function() buildWorkflowAnalysisRecord(m))$steps
        for (s in Filter(function(s) identical(s$state, "correlation_filtered"), steps)) say(tag, "record", s$dimensions$columns, "removed_from_design", paste(unlist(s$outcomes$correlation_removed_from_design), collapse = ",")); kept <- setdiff(names(usfState(list(manager = m))@protein_quant_table), usfState(list(manager = m))@protein_id_column); seen$record_ok <- c(seen$record_ok, any(vapply(Filter(function(s) identical(s$state, "correlation_filtered"), steps), function(s) setequal(unlist(s$outcomes$correlation_removed_from_design), setdiff(b$sample, kept)), logical(1)))) }
      rec()
      # a lower threshold after a higher one
      go("apply_correlation_filter", min_pearson_correlation_threshold = if (is.na(someT)) 0 else someT)
      say(tag, "back to some", dims(m), hash(m), removedText(seen)); rec()
      # everything
      k <- asks(); before <- hash(m); notes <- length(seen$log$notes)
      press("apply_correlation_filter", min_pearson_correlation_threshold = 1.01)
      say(tag, "all: asks", asks() - k, "unchanged", identical(before, hash(m)), paste(utils::tail(seen$log$notes, length(seen$log$notes) - notes), collapse = " // "), removedText(seen))
      seen$all_asks <- asks() - k; seen$all_same <- identical(before, hash(m))
      # a second normalisation, then what the page says
      norm(press)
      seen$after_norm <- removedText(seen); seen$norm_samples <- usfSamples(usfState(list(manager = m)))
      say(tag, "after a second normalisation", dims(m), "LIST:", seen$after_norm, "SUMMARY:", gsub("\\s+", " ", seen$correlation_text()))
      go("apply_correlation_filter", min_pearson_correlation_threshold = if (is.na(someT)) 0.5 else someT)
      press("skip_correlation_filter"); seen$after_skip <- removedText(seen)
      say(tag, "after skip", dims(m), hash(m), "LIST:", seen$after_skip)
      go("apply_correlation_filter"); notes <- length(seen$log$notes); press("reset_normalization"); seen$after_reset <- removedText(seen)
      seen$reset_notes <- paste(utils::tail(seen$log$notes, length(seen$log$notes) - notes), collapse = " // "); say(tag, "reset notes", seen$reset_notes, "TABS", paste(names(shiny::isolate(w$tab_status)), unlist(shiny::isolate(w$tab_status)), collapse = " "))
      say(tag, "after reset", m$current_state, "LIST:", seen$after_reset)
    })
    if (is.function(r$removed_text)) {
      expect_identical(r$some_asks, 0L)
      expect_length(r$cancel_changed, 0L)
      expect_no_match(r$after_skip, "Removed"); expect_no_match(r$after_reset, "Removed")
      if (r$norm_samples == 12L) expect_no_match(r$after_norm, "Removed") else expect_match(r$after_norm, "Removed")
      expect_true(all(r$record_ok))
    }
    expect_no_match(r$reset_notes, "Error resetting")
    expect_identical(r$all_asks, 0L); expect_true(r$all_same)
  })
})

# What the differential analysis says about a comparison whose group the filter removed (request stage, as the author's test).
for (n in c(2L, 3L)) for (kind in c("character", "factor")) local({
  n <- n; kind <- kind
  test_that(paste("audit DA text", n, "groups,", kind), {
    fixture <- protNormCoreOwner(); object <- fixture$original
    design <- as.data.frame(object@design_matrix); s <- as.character(design[[object@sample_id]])
    groups <- rep(c("KO", "WT", "Het")[seq_len(n)], length.out = length(s)); design$group <- if (kind == "factor") factor(groups) else groups
    keep <- groups != "KO"; object@design_matrix <- design[keep, , drop = FALSE]
    object@protein_quant_table <- object@protein_quant_table[, c(object@protein_id_column, s[keep]), drop = FALSE]
    testthat::local_mocked_bindings(assertDIAExportReady = function(...) invisible(NULL), isSavedWorkflowReference = function(...) TRUE,
      readDIAStateMetadata = function(...) list(data = list()), readDIAExecutionComponents = function(...) object, .package = "MultiScholaR")
    contrasts <- data.frame(contrasts = c("KO_vs_WT=groupKO-groupWT", if (n == 3L) "Het_vs_WT=groupHet-groupWT"))
    text <- tryCatch({ diaDaRequest(NULL, list(formula_string = "~ 0 + group"), list(current_s4_object = "x"), list(), contrasts, data.frame()); "<no error>" }, error = conditionMessage)
    say("DATEXT", n, kind, text); expect_match(text, "has no sample|no samples left|Only one group has samples")
  })
})
