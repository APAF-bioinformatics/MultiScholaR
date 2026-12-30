library(testthat)
# Audit probe (throwaway): prints what each import route leaves on the bus and tells the page. Never merged.
for (f in c("test-ux-fix2-design-folder.R", "test-kit368-builder-adopts-import.R")) for (x in parse(test_path(f)))
  if (is.call(x) && identical(x[[1L]], as.name("<-"))) eval(x)
say <- function(...) cat("AUDIT", ..., "\n")
one <- function(omic, case) {
  seen <- kit368Events()
  project <- .uxds_project(omic); w <- project$workflow; m <- w$state_manager; st <- project$config$design$state_name
  if (is.null(project$session$ns)) project$session$ns <- function(id) id
  if (is.null(project$session$userData)) project$session$userData <- new.env(parent = emptyenv())
  local_mocked_bindings(registerOmicsDesignResaveConfirmation = function(...) invisible(NULL))
  dom <- function(x) shiny::withReactiveDomain(project$session, suppressMessages(x))
  dom(withWorkflowStateScope(m, function() m$saveState("later_step", m$getState(st), shiny::isolate(w$config_list), "later")))
  folder <- withr::local_tempdir()
  rev <- sub("^(group[^-]+)-(group.+)$", "\\2-\\1", project$contrast)
  only <- grepl("design-only", case)
  file.copy(if (only) file.path(project$folder, intersect(c("design_matrix.tab", "config.ini", "manifest.json"), list.files(project$folder)))
    else list.files(project$folder, full.names = TRUE), folder)
  if (grepl("formula", case)) { writeLines(project$contrast, file.path(folder, "contrast_strings.tab"))
    writeLines(c("[deAnalysisParameters]", "formula_string = ~ 0 + group + replicates"), file.path(folder, "config.ini"))
  } else writeLines(rev, file.path(folder, "contrast_strings.tab"))
  signal <- shiny::reactiveVal(NULL)
  if (grepl("write-fails", case)) local_mocked_bindings(writeOmicsImportedDesign = function(...) stop("the file is open in another program"))
  dom(runOmicsDesignImport(w, project$paths, folder, NULL, project$config, project$session, designImported = signal))
  pending <- project$session$userData[[omicsDesignResaveKey(project$session)]]
  if (is.function(pending)) { say(omic, case, "asked first; confirmed"); dom(tryCatch(pending(), error = function(e) say("confirm error:", conditionMessage(e)))) }
  s <- shiny::isolate(signal())
  say(omic, "|", case, "| saved:", project$contrast, "| bus:", paste(shiny::isolate(w$contrasts_tbl)$contrasts, collapse = ","),
    "| bus formula:", resolveOmicsDesignFormula(shiny::isolate(w$config_list)), "| page signalled:", !is.null(s),
    "| signal:", paste(s$contrasts_tbl$contrasts, collapse = ","), "| kept:", !is.null(s$kept), "| kept formula:", s$kept$formula,
    "| file:", paste(readLines(file.path(project$folder, "contrast_strings.tab")), collapse = ","))
  say(omic, "|", case, "| said:", paste(substr(seen$events, 1L, 220L), collapse = " || "))
}
for (omic in c("lipidomics", "metabolomics", "transcriptomics"))
  for (case in c("full", "full formula", "full write-fails", "design-only", "design-only formula")) local({
    omic <- omic; case <- case
    test_that(paste("AUDIT", omic, case), { skip_if_not(workflowOwnerCapable()); one(omic, case); expect_true(TRUE) })
  })
test_that("AUDIT builder", {
  runs <- paste0("s", 1:8)
  for (case in c("none unsaved", "unsaved added", "unsaved removed", "unsaved = imported", "formula only + unsaved")) local({
    seen <- kit368Events(); h <- kit368WideBuilder(runs, "lipidomics"); d <- kit368Design(runs, rep(c("Ctrl", "Trt"), c(5L, 3L)))
    shiny::testServer(mod_omic_design_builder_server, args = h$args, {
      session$flushReact(); h$tables(h$assays); session$flushReact()
      kit368Import(h$signal, d, c("Ctrl", "Trt"), data.frame(contrasts = "groupTrt-groupCtrl"), design_rv = h$design)
      session$flushReact()
      session$setInputs(new_factor = "typed"); session$setInputs(add_factor = 1L); session$setInputs(formula_string = "~ 0 + group")
      row <- function(a, b) data.frame(contrast_name = paste0(a, ".vs.", b), numerator = a, denominator = b)
      say("builder", case, "| start:", contrasts()$contrast_name)
      if (case %in% c("unsaved added", "formula only + unsaved")) contrasts(rbind(contrasts(), row("Ctrl", "typed")))
      if (case == "unsaved = imported") contrasts(row("Ctrl", "Trt"))
      if (case == "unsaved removed") contrasts(contrasts()[0L, ])
      removed_samples("s8"); session$flushReact(); seen$events <- character()
      formula <- case == "formula only + unsaved"
      bus <- new.env(); bus$design_matrix <- d
      bus$contrasts_tbl <- data.frame(contrasts = if (formula) "groupTrt-groupCtrl" else "groupCtrl-groupTrt")
      signalOmicsDesignImported(h$signal, bus, kept = list(comparisons = !formula,
        previous = data.frame(contrasts = "groupTrt-groupCtrl"), formula = if (formula) "~ 0 + group + batch"))
      session$flushReact()
      say("builder", case, "| listed:", paste(contrasts()$contrast_name, collapse = ","), "| labels:", paste(factors(), collapse = ","),
        "| removed:", removed_samples(), "| said:", paste(seen$events, collapse = " || "))
    })
  })
  expect_true(TRUE)
})
