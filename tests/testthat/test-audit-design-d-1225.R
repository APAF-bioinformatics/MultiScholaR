# Audit probe (branch audit-design-c-1225 only): the Design page driven through each omic's module server.
# It asserts nothing about the outcome; lines starting `AUD` say what was seen. MULTISCHOLAR_AUD_LANE names the lane.

aud_log <- new.env(); aud_log$lines <- character()
aud_say <- function(...) aud_log$lines <- c(aud_log$lines, paste("AUD", aud_log$tag, paste(..., collapse = " ")))
aud_show <- function() { cat(aud_log$lines, sep = "\n"); cat("\n"); aud_log$lines <- character() }
aud_try <- function(what, expr) tryCatch(expr, error = function(e) aud_say("ERROR in", what, ":", substr(conditionMessage(e), 1L, 400L)))

aud_new <- function(lane_id, until, actions) {
  kit247Lane(lane_id, until, function(api, probe) {
    prot <- identical(probe$lane$omic_type, "proteomics")
    tab <- if (prot) "design_matrix-" else "design-"
    a <- list2env(list(api = api, probe = probe, prot = prot, tab = tab)) # shared by the helpers
    a$b <- function(name) paste0(tab, "builder-", name)
    a$set <- function(...) { v <- list(...); names(v) <- a$b(names(v)); api$set(v) }
    a$click <- function(name) kit247Click(api, a$b(name))
    a$click_tab <- function(name) kit247Click(api, paste0(tab, name))
    a$runs <- function() setdiff(api$choices(a$b("selected_runs")), "")
    a$rename <- function(from, to) { a$set(sample_to_rename = from, new_sample_name = to); a$click("rename_sample") }
    a$swap <- function(x, y) { a$rename(x, "tmpswap"); a$rename(y, x); a$rename("tmpswap", y) }
    a$assign <- function(runs, f1, f2 = "", f3 = "", start = 1L) {
      a$set(selected_runs = runs, factor1_select = f1, factor2_select = f2, factor3_select = f3, replicate_start = start)
      a$click("assign_metadata")
    }
    a$factor <- function(x) { a$set(new_factor = x); a$click("add_factor") }
    a$contrast <- function(x, y) { a$set(contrast_group1 = x, contrast_group2 = y); a$click("add_contrast") }
    a$remove <- function(x) { a$set(samples_to_remove = x); a$click("remove_samples") }
    a$reset <- function(scope) { a$set(reset_scope = scope); a$click("reset_changes"); a$click("confirm_reset") }
    a$notes <- function(when) { n <- probe$notes(); aud_say(when, "| messages:", if (length(n)) paste(substr(n, 1L, 420L), collapse = " || ") else "<none>"); probe$clear_notes() }
    a$save <- function(when) { probe$clear_notes(); m <- probe$modals(); a$click("save_results"); probe$flush()
      a$notes(paste(when, "save, windows opened", probe$modals() - m)) }
    a$lines <- function() shiny::isolate({
      html <- tryCatch(api$session$rootScope()$getOutput(paste0(if (prot) "proteomics" else probe$lane$omic_type, "_workflow-", a$b("defined_contrasts_display"))),
        error = function(e) conditionMessage(e))
      gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", paste(as.character(unlist(html)), collapse = " "))) })
    # each sample's values as one number, to know whose values a name carries
    a$print_of <- function(table) {
      if (is.data.frame(table)) {
        q <- names(table)[vapply(table, is.numeric, NA)]
        q <- intersect(c("Precursor.Normalised", "Precursor.Quantity", "Abundance", "Intensity", "Quantity", "PG.MaxLFQ"), q)[1L] %||% q[[length(q)]]
        if (is.na(q)) q <- names(table)[vapply(table, is.numeric, NA)][[1L]]
        v <- tapply(table[[q]], as.character(table$Run), sum, na.rm = TRUE)
        stats::setNames(as.numeric(v), names(v))
      } else {
        t1 <- as.data.frame(table[[1L]]); n <- names(t1)[vapply(t1, is.numeric, NA)]
        vapply(t1[n], sum, 0, na.rm = TRUE)
      }
    }
    a$bus_table <- function(field) shiny::isolate({
      m <- api$workflow_data$state_manager
      if (prot) withDIAStateScope(m, function() as.data.frame(resolveDIAOwnedValue(api$workflow_data[[field]]))) else
        getWorkflowOmicsBusTables(api$workflow_data, field) })
    # design rows with the group, and whose imported values each name now has
    a$truth <- function(when, reference) aud_try(paste("truth", when), {
      d <- as.data.frame(probe$bus("design_matrix")); v <- a$print_of(a$bus_table("data_cln"))
      who <- vapply(as.character(d$Run), function(r) { if (is.na(v[r])) return("NO-VALUES")
        k <- names(reference)[which(abs(reference - v[[r]]) <= 1e-9 * max(1, abs(v[[r]])))]; paste(k, collapse = "/") }, "")
      aud_say(when, "| name<-values of:group:", paste(sprintf("%s<-%s:%s", d$Run, who, d$group), collapse = " "))
    })
    a$folder <- function(edit = NULL) { target <- tempfile("aud-folder-"); dir.create(target)
      files <- list.files(probe$paths$source_dir, pattern = "^(design_matrix|data_cln.*|contrast_strings|assay_manifest|column_mapping|manifest|config)\\.(tab|txt|json|ini)$", full.names = TRUE)
      file.copy(files, target); if (is.function(edit)) edit(target); target }
    a$import <- function(folder, when) {
      probe$clear_notes(); m <- probe$modals()
      if (prot) { api$set(list(`design_matrix-import_dir_text` = folder, `design_matrix-import_taxon_id` = 9606L, `design_matrix-import_organism_name` = "Homo sapiens"))
        kit247Click(api, "design_matrix-confirm_import") } else { api$set(list(`design-import_dir` = folder)); kit247Click(api, "design-confirm_import") }
      probe$flush(); a$notes(paste(when, "import, windows opened", probe$modals() - m)) }
    a$file <- function(name) { p <- file.path(probe$paths$source_dir, name); if (file.exists(p)) paste(readLines(p, warn = FALSE), collapse = " ; ") else "<no file>" }
    # the metabolomics fixture with its annotation column named (folder import without one fails before and after this lane)
    if (identical(lane_id, "metab_lc") && !is.null(shiny::isolate(api$workflow_data$column_mapping))) shiny::isolate({
      m <- api$workflow_data$column_mapping; m$annotation_col <- "Adduct"; api$workflow_data$column_mapping <- m; probe$flush() })
    a$design <- guiEntryReadDesign(api)
    if (prot && length(a$runs())) a$design$sample <- e2e_match_available_values(a$design$sample, a$runs())
    a$groups <- split(a$design$sample, a$design$group)
    a$reference <- tryCatch(a$print_of(a$bus_table("data_tbl")), error = function(e) { aud_say("no reference:", conditionMessage(e)); NULL })
    # the lane's design; trx: technical replicates left unmarked, so that every run is a row
    a$fill <- function(names = NULL, contrast = TRUE) {
      g <- names(a$groups); label <- if (is.null(names)) g else names
      for (x in label) a$factor(x)
      for (i in seq_along(g)) a$assign(a$groups[[g[[i]]]], label[[i]])
      if (contrast) a$contrast(label[[1L]], label[[2L]])
      a$set(formula_string = "~ 0 + group") }
    # RIGHT when every named sample has values, and the group its values were given
    a$truth0 <- a$truth
    a$truth <- function(when, reference) { a$truth0(when, reference); aud_try(paste("check", when), {
      d <- as.data.frame(probe$bus("design_matrix")); v <- a$print_of(a$bus_table("data_cln")); g <- stats::setNames(rep(names(a$groups0), lengths(a$groups0)), unlist(a$groups0))
      ok <- vapply(seq_len(nrow(d)), function(i) { r <- as.character(d$Run)[[i]]; if (is.na(v[r])) return(FALSE)
        k <- names(reference)[which(abs(reference - v[[r]]) <= 1e-9 * max(1, abs(v[[r]])))]; length(k) > 0L && all(g[k] == as.character(d$group)[[i]]) }, NA)
      aud_say(when, "| CHECK", if (all(ok)) "RIGHT" else paste("WRONG", sum(!ok), "of", length(ok))) }) }
    a$groups0 <- a$groups
    a$record <- function(when) aud_try("record", { r <- shiny::isolate(api$workflow_data$design_renames); m <- shiny::isolate(api$workflow_data$column_mapping); h <- function(x) if (is.null(x)) "NULL" else if (!length(x)) "{}" else paste(names(x), unlist(x), sep = "=>", collapse = ", ")
      f <- file.path(probe$paths$source_dir, "manifest.json"); j <- if (file.exists(f)) tryCatch(jsonlite::read_json(f), error = function(e) NULL)
      aud_say(when, "| RECORD bus:", if (is.null(r)) "NULL" else paste(h(r$renames), "from_original", r$from_original), "| manifest:", if ("sample_renames" %in% names(j)) h(j$sample_renames) else "none", "| mapping: renames", h(m$sample_renames), "folder", h(m$folder_renames), "unknown", isTRUE(m$folder_unknown)) })
    a$kind <- function(kind) { g <- a$groups; x <- g[[1L]][[1L]]; y <- g[[2L]][[1L]]; z <- g[[2L]][[2L]]
      if (kind == "swap") a$swap(x, y); if (kind == "plain") a$rename(x, "plain name")
      if (kind == "rotation") { a$rename(x, "tmprot"); a$rename(y, x); a$rename(z, y); a$rename("tmprot", z) } }
    a$again <- function(when) { api$set(stats::setNames(list(if (prot) "setup" else "import"), api$tabs)); probe$clear_notes(); probe$steps$import$run(api); kit247Click(api, if (prot) "setup_import-process_data" else "import-process_import"); probe$flush()
      api$set(stats::setNames(list("design"), api$tabs)); a$notes(paste(when, "data imported")); a$reference <- a$print_of(a$bus_table("data_tbl")); a$set(formula_string = "~ 0 + group"); aud_say(when, "listed:", paste(a$runs(), collapse = " "), "| comparisons:", a$lines()) }
    a$undo <- function(when) { probe$clear_notes(); a$reset("last_save"); a$notes(paste(when, "UNDO")); aud_say(when, "after Undo listed:", paste(a$runs(), collapse = " "), "| comparisons:", a$lines()) }
    a$more <- function() a$contrast(names(a$groups0)[[2L]], names(a$groups0)[[1L]])
    api$set(stats::setNames(list("design"), api$tabs))
    aud_try("scenario", actions(a))
    TRUE
  })
}

aud_lane <- Sys.getenv("MULTISCHOLAR_AUD_LANE", "lipid_canonical")
aud_only <- strsplit(Sys.getenv("MULTISCHOLAR_AUD_ONLY", ""), ",")[[1L]]
aud_test <- function(tag, code) if (!length(aud_only) || substr(tag, 1L, 1L) %in% aud_only) test_that(paste("AUD", aud_lane, tag), {
  aud_log$tag <- paste(aud_lane, tag); on.exit(aud_show()); aud_try("lane", code); expect_true(TRUE) })

aud_test("A-swap", {
  kept <- new.env()
  aud_new(aud_lane, "import", function(a) {
    a$fill(); x <- a$groups[[1L]][[1L]]; y <- a$groups[[2L]][[1L]]
    a$swap(x, y); a$notes("after swap")
    a$save("swapped"); a$truth("saved", a$reference); aud_say("column_mapping:", substr(a$file("column_mapping.json"), 1L, 600L))
    kept$folder <- a$folder(); kept$reference <- a$reference
    a$contrast(names(a$groups)[[2L]], names(a$groups)[[1L]]); a$save("again in the same session"); a$truth("saved again", a$reference)
  })
  aud_new(aud_lane, "import_refusal", function(a) {
    a$import(kept$folder, "folder in a new project"); a$truth("opened", kept$reference)
    aud_say("listed:", a$runs()); a$contrast(names(a$groups)[[2L]], names(a$groups)[[1L]])
    a$set(formula_string = "~ 0 + group"); a$save("after opening"); a$truth("saved after opening", kept$reference)
    aud_say("contrasts:", a$file("contrast_strings.tab"))
  })
})

aud_test("B-one-rename", {
  kept <- new.env()
  aud_new(aud_lane, "import", function(a) {
    a$fill(); a$rename(a$groups[[1L]][[1L]], "sample one"); a$save("renamed"); a$truth("saved", a$reference)
    kept$folder <- a$folder(); kept$reference <- a$reference
    a$rename("sample one", "Sample One"); a$save("renamed again (case)"); a$truth("saved", a$reference)
    a$reset("sample_names"); a$save("after names reset"); a$truth("saved", a$reference)
  })
  aud_new(aud_lane, "import_refusal", function(a) {
    a$import(kept$folder, "folder in a new project"); a$truth("opened", kept$reference)
    aud_say("listed:", a$runs()); a$contrast(names(a$groups)[[2L]], names(a$groups)[[1L]])
    a$set(formula_string = "~ 0 + group"); a$save("after opening"); a$truth("saved after opening", kept$reference)
    aud_say("contrasts:", a$file("contrast_strings.tab"))
    a$reset("all"); aud_say("after All changes listed:", a$runs()); a$notes("reset")
    a$fill(); a$save("after All changes"); a$truth("saved after All changes", kept$reference)
  })
})

aud_test("C-unsaved-rename-then-design-file", {
  aud_new(aud_lane, "import", function(a) {
    a$fill(); a$save("first"); folder <- a$folder(function(d) unlink(file.path(d, c("assay_manifest.txt", "column_mapping.json",
      list.files(d, "^data_cln"), "manifest.json"))))
    x <- a$groups[[1L]][[1L]]; y <- a$groups[[2L]][[1L]]
    a$rename(x, "newname"); a$import(folder, "design file after an unsaved rename"); aud_say("listed:", a$runs())
    a$contrast(names(a$groups)[[2L]], names(a$groups)[[1L]]); a$save("after the design file"); a$truth("saved", a$reference)
    a$reset("all"); a$fill(); a$save("clean"); a$truth("clean", a$reference)
    a$swap(x, y); a$import(folder, "design file after an unsaved swap"); a$truth("bus", a$reference)
    a$contrast(names(a$groups)[[2L]], names(a$groups)[[1L]]); a$save("after swap + design file"); a$truth("saved", a$reference)
    a$import(folder, "the design file once more"); a$truth("bus", a$reference)
    a$save("once more"); a$truth("saved", a$reference)
  })
})

aud_test("D-cancel", {
  steps <- vapply(guiEntrySteps(guiEntryLane(aud_lane)), `[[`, "", "id")
  aud_new(aud_lane, steps[[match("design", steps) + 1L]], function(a) {
    r <- a$runs(); aud_say("listed:", r); x <- r[[1L]]
    before <- a$file("design_matrix.tab")
    a$rename(x, "renamed x"); a$save("changed"); a$click_tab("cancel_design_resave"); a$notes("cancelled")
    aud_say("file unchanged after Cancel:", identical(before, a$file("design_matrix.tab")))
    a$save("the same design again after Cancel"); a$click_tab("cancel_design_resave"); a$notes("cancelled again")
    a$reset("last_save"); aud_say("listed after Undo:", a$runs()); a$save("after Undo")
    aud_say("file unchanged after Undo and Save:", identical(before, a$file("design_matrix.tab")))
    a$rename(x, "renamed y"); a$save("changed 2"); a$click_tab("confirm_design_resave"); a$notes("confirmed")
    aud_say("history:", a$probe$history()); a$truth("after confirm", a$reference)
  })
})

aud_test("E-refused-twice", {
  aud_new(aud_lane, "import", function(a) {
    a$fill(); a$set(formula_string = "~ 0 + group + nonsense"); a$save("bad formula"); a$save("bad formula again")
    aud_say("bus design:", is.null(a$probe$bus("design_matrix")), "design file:", substr(a$file("design_matrix.tab"), 1L, 60L), "contrasts file:", a$file("contrast_strings.tab"),
      "formula in config:", a$probe$bus("config_list")$deAnalysisParameters$formula_string, "config.ini:", grepl("nonsense", a$file("config.ini")))
    a$set(formula_string = "~ 0 + group"); a$save("good formula"); a$save("good formula again")
  })
})

aud_test("F-resets", {
  aud_new(aud_lane, "import", function(a) {
    all <- a$runs(); a$fill(); x <- a$groups[[1L]][[1L]]; y <- a$groups[[2L]][[1L]]
    a$set(selected_runs = all, batch_value = "B1"); a$click("assign_batch")
    a$save("one batch, all"); a$rename(x, "nx"); a$remove(y); a$set(formula_string = "~ group"); a$save("renamed, one removed")
    aud_say("design:", a$file("design_matrix.tab"))
    a$reset("sample_names"); a$save("names reset"); aud_say("design:", a$file("design_matrix.tab")); aud_say("removed kept:", !y %in% as.data.frame(a$probe$bus("design_matrix"))$Run)
    aud_say("comparisons:", a$lines())
    a$reset("all"); aud_say("listed", length(a$runs()), "of", length(all), "; formula box:", a$api$input(a$b("formula_string")), "; comparisons:", a$lines())
    a$save("right after All changes")
    a$reset("last_save"); aud_say("Undo after All: listed", a$runs(), "; formula box:", a$api$input(a$b("formula_string")), "; comparisons:", a$lines())
    a$save("after Undo"); aud_say("design:", a$file("design_matrix.tab")); a$truth("after Undo", a$reference)
    a$rename(a$groups[[1L]][[2L]], "nz"); a$reset("factors"); aud_say("factors reset: listed", a$runs(), "; comparisons:", a$lines()); a$save("after factors reset")
  })
})

aud_test("G-removed-then-imported-again", {
  aud_new(aud_lane, "import", function(a) {
    a$fill(); y <- a$groups[[2L]][[1L]]; a$remove(y); a$save("removed one"); aud_say("n saved", nrow(a$probe$bus("design_matrix")))
    a$api$set(stats::setNames(list(if (a$prot) "setup" else "import"), a$api$tabs)); a$probe$clear_notes()
    a$probe$steps$import$run(a$api); kit247Click(a$api, if (a$prot) "setup_import-process_data" else "import-process_import"); a$notes("the data imported again")
    a$api$set(stats::setNames(list("design"), a$api$tabs)); aud_say("listed:", a$runs()); aud_say("comparisons:", a$lines())
    a$set(formula_string = "~ 0 + group"); a$save("as listed"); aud_say("rows on the bus:", nrow(a$probe$bus("design_matrix")))
    a$remove(y); a$save("removed again"); a$truth("saved", a$reference)
  })
})

aud_test("H-names", {
  da <- aud_lane %in% c("lipid_canonical", "trx_screen", "prot_lfq")
  for (pair in list(c("KO", "KO2"), c("KO-1", "WT"), c("1h", "2h"), c("group1", "group2"), c("KO 2", "WT"), c("KO.1", "KO_1"))) {
    kept <- new.env(); say <- paste(pair, collapse = " / ")
    aud_new(aud_lane, "import", function(a) {
      a$fill(pair); a$save(say); aud_say(say, "contrasts:", a$file("contrast_strings.tab"), "| page:", a$lines()); kept$folder <- a$folder()
      if (da && !is.null(a$probe$bus("design_matrix"))) aud_try(paste("DA", say), {
        ids <- names(a$probe$steps); go <- ids[(match("design", ids) + 1L):match("da", ids)]
        for (id in go[!grepl("refusal", go)]) { s <- a$probe$steps[[id]]; if (!is.null(s$tab)) a$api$set(stats::setNames(list(s$tab), a$probe$tabs))
          a$probe$clear_notes(); aud_try(id, { s$run(a$api); a$probe$flush() }); n <- a$probe$note_types() == "error"; if (any(n)) aud_say(say, id, "error:", substr(a$probe$notes()[n], 1L, 300L)) }
        files <- list.files(a$probe$paths$base_dir, pattern = "^(da|de)_.*long.*[.]tsv$|_annot.*[.]tsv$", recursive = TRUE, full.names = TRUE)
        for (f in utils::head(files, 2L)) { t <- utils::read.delim(f, check.names = FALSE); fc <- intersect(c("logFC", "log2FC"), names(t))
          aud_say(say, basename(f), "rows", nrow(t), "comparison", unique(as.character(t[[intersect(c("comparison", "contrast"), names(t))[1L]]])),
            "mean logFC", if (length(fc)) signif(mean(t[[fc[[1L]]]], na.rm = TRUE), 8), "md5", unname(tools::md5sum(f))) }
        if (!length(files)) aud_say(say, "no result file")
      })
    })
    if (!is.null(kept$folder)) aud_new(aud_lane, "import_refusal", function(a) { a$import(kept$folder, paste(say, "opened")); aud_say(say, "page after opening:", a$lines())
      a$set(formula_string = "~ 0 + group"); a$save(paste(say, "saved again")); aud_say(say, "contrasts:", a$file("contrast_strings.tab")) })
  }
})

aud_test("I-three-factors", {
  kept <- new.env()
  aud_new(aud_lane, "import", function(a) {
    for (x in c("KO", "WT", "m", "zz", "aa")) a$factor(x)
    g <- a$groups; h <- lapply(g, function(r) list(r[seq_len(length(r) %/% 2L)], r[-seq_len(length(r) %/% 2L)]))
    a$assign(h[[1L]][[1L]], "KO", "m", "aa"); a$assign(h[[1L]][[2L]], "KO", "m", "zz"); a$assign(h[[2L]][[1L]], "WT", "m", "zz"); a$assign(h[[2L]][[2L]], "WT", "m", "aa")
    a$contrast("KO_m_zz", "WT_m_zz"); a$set(formula_string = "~ 0 + group"); a$save("three factors")
    aud_say("manifest:", a$file("manifest.json")); kept$folder <- a$folder(); kept$old <- a$folder(function(d) unlink(file.path(d, "manifest.json")))
  })
  for (what in c("folder", "old")) aud_new(aud_lane, "import_refusal", function(a) {
    a$import(kept[[what]], what); aud_say(what, "labels offered:", a$api$choices(a$b("factor3_select"))); a$set(formula_string = "~ 0 + group"); a$save(what)
    aud_say(what, "manifest:", a$file("manifest.json")); aud_say(what, "contrasts:", a$file("contrast_strings.tab")) })
})

aud_test("J-old-rna", {
  stopifnot(identical(aud_lane, "trx_screen"))
  for (form in c("~ 0 + batch + group", "~ group + batch")) for (names in list(c("RPMI", "Sera"), c("group1", "group2"))) {
    kept <- new.env()
    aud_new(aud_lane, "import", function(a) {
      a$fill(names); a$set(selected_runs = a$runs()[c(TRUE, FALSE)], batch_value = "B1"); a$click("assign_batch")
      a$set(selected_runs = a$runs()[c(FALSE, TRUE)], batch_value = "B2"); a$click("assign_batch"); a$save("first")
      kept$folder <- a$folder(function(d) { writeLines(paste0(names[[1L]], "-", names[[2L]]), file.path(d, "contrast_strings.tab"))
        ini <- readLines(file.path(d, "config.ini")); writeLines(sub("^formula_string *=.*", paste("formula_string =", form), ini), file.path(d, "config.ini")) })
    })
    aud_new(aud_lane, "import_refusal", function(a) {
      a$import(kept$folder, form); aud_say(form, "page:", a$lines())
      ids <- names(a$probe$steps); go <- ids[(match("design", ids) + 1L):match("summary_save", ids)]
      for (id in go[!grepl("refusal", go)]) { s <- a$probe$steps[[id]]; a$api$set(stats::setNames(list(s$tab), a$probe$tabs)); a$probe$clear_notes()
        aud_try(id, { s$run(a$api); a$probe$flush() }); n <- a$probe$note_types() == "error"; if (any(n)) aud_say(form, id, "error:", substr(a$probe$notes()[n], 1L, 300L)) }
      for (f in c("study_parameters.txt", "config.ini")) { l <- strsplit(a$file(f), " ; ", fixed = TRUE)[[1L]]; aud_say(form, f, ":", grep("formula", l, ignore.case = TRUE, value = TRUE)) }
      rec <- file.path(a$probe$paths$source_dir, "analysis_record.json")
      if (file.exists(rec)) { l <- jsonlite::toJSON(jsonlite::read_json(rec)$analyses$differential_abundance$parameters, auto_unbox = TRUE); aud_say("record formulas:", unique(regmatches(l, gregexpr("~[^\"]*", l))[[1L]])) }
      a$api$set(stats::setNames(list("design"), a$api$tabs)); a$save("saved again"); aud_say("contrasts:", a$file("contrast_strings.tab"), "| config:", grep("formula_string", strsplit(a$file("config.ini"), " ; ", fixed = TRUE)[[1L]], value = TRUE))
    })
  }
})

aud_test("K-undo", {
  kept <- new.env()
  aud_new(aud_lane, "import", function(a) {
    a$fill(); g <- a$groups; x <- g[[1L]][[1L]]; y <- g[[2L]][[1L]]; z <- g[[2L]][[2L]]
    a$rename(x, "unsaved"); a$reset("last_save"); aud_say("undo before any save, listed:", a$runs())
    a$fill(); a$save("first"); a$rename(x, "unsaved"); a$reset("last_save"); a$save("undo of an unsaved rename"); a$truth("saved", a$reference)
    a$swap(x, y); a$save("swap"); a$truth("saved", a$reference)
    a$rename(x, "t"); a$rename(y, x); a$rename(z, y); a$rename("t", z); a$truth("three-way unsaved: bus", a$reference); a$reset("last_save")
    a$save("undo of the three-way"); a$truth("saved", a$reference)
    a$rename(x, "t"); a$rename(y, x); a$rename(z, y); a$rename("t", z); a$save("three-way on the swap"); a$truth("saved", a$reference)
    kept$folder <- a$folder(function(d) { f <- file.path(d, "column_mapping.json"); if (file.exists(f)) { m <- jsonlite::read_json(f, simplifyVector = TRUE)
      m$sample_renames <- as.list(stats::setNames(c(y, x), c(x, y))); jsonlite::write_json(m, f, auto_unbox = TRUE) } }); kept$reference <- a$reference
    a$reset("last_save"); a$save("undo with nothing to undo"); a$truth("saved", a$reference)
    a$reset("sample_names"); a$save("names reset"); a$truth("saved", a$reference)
  })
  aud_new(aud_lane, "import_refusal", function(a) { a$import(kept$folder, "folder with an old rename record"); a$truth("opened", kept$reference)
    a$contrast(names(a$groups)[[2L]], names(a$groups)[[1L]]); a$set(formula_string = "~ 0 + group"); a$save("after opening"); a$truth("saved after opening", kept$reference)
    x <- a$runs()[[1L]]; a$rename(x, "after opening"); a$reset("last_save"); a$save("undo after opening"); a$truth("saved", kept$reference)
    a$rename(x, "after opening"); a$save("renamed after opening"); a$truth("saved", kept$reference)
    a$reset("sample_names"); a$save("names reset after opening"); a$truth("saved", kept$reference) })
})

aud_test("L-refused-names", {
  aud_new(aud_lane, "import", function(a) {
    a$fill(); x <- a$groups[[1L]][[1L]]; y <- a$groups[[2L]][[1L]]; a$save("first"); a$probe$clear_notes()
    other <- if (a$prot) c("Protein.Ids", "Run") else { t1 <- as.data.frame(a$bus_table("data_cln")[[1L]]); setdiff(names(t1), a$runs()) }
    raw <- if (a$prot) character() else setdiff(names(as.data.frame(a$bus_table("data_tbl")[[1L]])), c(other, a$runs()))
    aud_say("other columns:", other, "| only in the imported table:", raw)
    for (to in c(other[[1L]], paste0(" ", other[[1L]], " "), tolower(other[[1L]]), utils::head(raw, 1L), y, paste0(y, " "), paste0(" ", y), "   ", tolower(y), toupper(y))) {
      a$rename(x, to); now <- setdiff(a$runs(), unlist(a$groups)); a$notes(sprintf("%s -> [%s], new names [%s]", x, to, paste(now, collapse = "|")))
      if (length(now)) { a$save("after it"); a$truth("saved", a$reference); a$rename(now, x); a$probe$clear_notes() }
    }
    a$rename(x, "  outer  "); aud_say("outer spaces listed as:", sprintf("[%s]", setdiff(a$runs(), unlist(a$groups)))); a$save("outer"); a$truth("saved", a$reference)
  })
})

aud_test("M-bulk", {
  aud_new(aud_lane, "import", function(a) {
    a$fill(); a$save("first"); r <- a$runs(); x <- r[[1L]]; y <- r[[2L]]
    a$rename(x, "p_q_r"); a$rename(y, "q_r")
    for (mode in c("range", "after_underscore", "before_underscore")) { a$set(samples_to_transform = c("p_q_r", "q_r"), transform_mode = mode, range_start = 2, range_end = 3); a$click("bulk_rename"); a$notes(mode)
      aud_say(mode, "listed:", setdiff(a$runs(), r)); a$save(mode); a$truth(mode, a$reference); a$reset("sample_names"); a$rename(x, "p_q_r"); a$rename(y, "q_r"); a$probe$clear_notes() }
  })
})

aud_test("N-numeric-batch", {
  stopifnot(identical(aud_lane, "prot_dia"))
  home <- environment(kit247Lane); original <- get("guiEntryFixtureDir", home)
  for (kind in c("text", "number", "number with gaps")) {
    dir <- tempfile("aud-batch-"); dir.create(dir); file.copy(list.files(original(guiEntryLane("prot_dia")), full.names = TRUE), dir)
    f <- file.path(dir, "report.tsv"); t <- utils::read.delim(f, check.names = FALSE); n <- match(t$Run, unique(t$Run)) %% 2L + 1L
    t$Batch <- switch(kind, text = paste0("b", n), number = n, "number with gaps" = ifelse(n == 1L, NA, n)); utils::write.table(t, f, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
    assign("guiEntryFixtureDir", function(lane) dir, home)
    aud_try(kind, aud_new("prot_dia", "import", function(a) { aud_say(kind, "listed:", a$runs()); a$fill(); a$save(kind); aud_say(kind, "design:", substr(a$file("design_matrix.tab"), 1L, 700L))
      a$reset("all"); a$notes("reset"); aud_say(kind, "after All changes, listed:", a$runs()); a$fill(); a$save("after All changes"); aud_say(kind, "design:", substr(a$file("design_matrix.tab"), 1L, 700L)) }))
  }
  assign("guiEntryFixtureDir", original, home)
})

aud_test("O-new-file-after-removal", {
  home <- environment(kit247Lane); original <- get("guiEntryFixtureDir", home); on.exit(assign("guiEntryFixtureDir", original, home))
  dir <- tempfile("aud-new-"); dir.create(dir); file.copy(list.files(original(guiEntryLane(aud_lane)), full.names = TRUE), dir); assign("guiEntryFixtureDir", function(lane) dir, home)
  aud_new(aud_lane, "import", function(a) {
    a$fill(); y <- a$groups[[2L]][[1L]]; a$rename(a$groups[[1L]][[1L]], "renamed x"); a$remove(y); a$save("removed one, renamed one")
    seed <- file.path(dir, guiEntryLane(aud_lane)$seed_file); l <- readLines(seed); writeLines(l[-length(l)], seed)
    a$api$set(stats::setNames(list(if (a$prot) "setup" else "import"), a$api$tabs)); a$probe$clear_notes(); a$probe$steps$import$run(a$api); kit247Click(a$api, if (a$prot) "setup_import-process_data" else "import-process_import"); a$notes("a changed file imported")
    a$api$set(stats::setNames(list("design"), a$api$tabs)); aud_say("removed was", y, "| listed:", a$runs()); aud_say("comparisons:", a$lines())
    if (!a$prot) aud_say("record on the bus:", names(unlist(shiny::isolate(a$api$workflow_data$column_mapping$sample_renames))))
    a$reference <- a$print_of(a$bus_table("data_tbl")); a$fill(); a$save("designed again"); a$truth("saved", a$reference)
  })
})

# a name that differs only by case from another sample or from a data column, through to the differential analysis
aud_test("P-case-variants", {
  results <- list(); renames <- list(none = NULL, `another sample's name in the other case` = "sample", `a data column's name in the other case` = "column")
  for (kind in names(renames)) aud_try(kind, aud_new(aud_lane, "import", function(a) {
    a$fill(); x <- a$groups[[1L]][[1L]]; y <- a$groups[[2L]][[2L]]
    t1 <- as.data.frame(a$bus_table("data_tbl")[[1L]]); id <- setdiff(names(t1), a$runs())[[1L]]; swap_case <- function(v) if (identical(toupper(v), v)) tolower(v) else toupper(v)
    to <- switch(renames[[kind]] %||% "none", none = x, sample = swap_case(y), column = swap_case(id)); if (!identical(to, x)) { a$rename(x, to); a$notes(kind) }
    a$save(kind); a$truth(kind, a$reference); ids <- names(a$probe$steps); go <- ids[(match("design", ids) + 1L):match("da", ids)]
    for (step in go[!grepl("refusal", go)]) { s <- a$probe$steps[[step]]; if (!is.null(s$tab)) a$api$set(stats::setNames(list(s$tab), a$probe$tabs))
      a$probe$clear_notes(); aud_try(step, { s$run(a$api); a$probe$flush() }); n <- a$probe$note_types() == "error"; if (any(n)) aud_say(kind, step, "error:", substr(a$probe$notes()[n], 1L, 300L)) }
    files <- sort(list.files(a$probe$paths$base_dir, pattern = "^(da|de)_.*long.*[.]tsv$|_annot.*[.]tsv$", recursive = TRUE, full.names = TRUE))
    results[[kind]] <<- lapply(stats::setNames(files, basename(files)), utils::read.delim, check.names = FALSE)
    aud_say(kind, "files:", basename(files)) ; for (f in names(results[[kind]])) { t <- results[[kind]][[f]]; r <- results$none[[f]]; num <- intersect(names(t)[vapply(t, is.numeric, NA)], names(r))
      if (!is.null(r)) aud_say(kind, f, "rows", nrow(t), "/", nrow(r), "| largest difference:", if (nrow(t) == nrow(r)) { k <- names(t)[[1L]]; r <- r[match(t[[k]], r[[k]]), ]; signif(max(0, unlist(lapply(num, function(n) abs(t[[n]] - r[[n]]))), na.rm = TRUE), 3) }, "| columns only here:", setdiff(names(t), names(r)), "| only in the reference:", setdiff(names(r), names(t))) }
  }))
})


aud_kinds <- c("swap", "rotation", "plain")
# proteomics: the folder is opened in a project that has its data (the harness builds no builder without)
aud_open_at <- if (startsWith(aud_lane, "prot") && !nzchar(Sys.getenv("MULTISCHOLAR_AUD_EMPTY"))) "import" else "import_refusal"
aud_dir <- function(code) { home <- environment(kit247Lane); original <- get("guiEntryFixtureDir", home); on.exit(assign("guiEntryFixtureDir", original, home))
  dir <- tempfile("aud-new-"); dir.create(dir); file.copy(list.files(original(guiEntryLane(aud_lane)), full.names = TRUE), dir); assign("guiEntryFixtureDir", function(lane) dir, home)
  seed <- file.path(dir, guiEntryLane(aud_lane)$seed_file); code(function(edit) writeLines(edit(readLines(seed)), seed)) }

# S: saved in the project, the data imported again (same or changed file), then Undo or the list as shown, then Save
aud_test("S-imported-again", for (kind in aud_kinds) for (what in strsplit(Sys.getenv("MULTISCHOLAR_AUD_WHAT", "same,changed"), ",")[[1L]]) for (way in c("undo", "listed")) aud_dir(function(change) {
  w <- paste(kind, what, way)
  aud_new(aud_lane, "import", function(a) { a$fill(); a$kind(kind); a$save(w); a$truth(paste(w, "first save"), a$reference); a$record(paste(w, "first save"))
    if (what == "changed") change(function(l) l[-length(l)])
    a$again(w); a$record(paste(w, "after the import")); if (way == "undo") a$undo(w); a$save(paste(w, "second")); a$truth(paste(w, "second save"), a$reference); a$record(paste(w, "second save")) })
}))

# T: the saved folder opened in a new project: Undo at once; or saved, data imported, Undo; or renamed again first
aud_test("T-folder", for (kind in aud_kinds) { kept <- new.env()
  aud_new(aud_lane, "import", function(a) { a$fill(); a$kind(kind); a$save(kind); kept$folder <- a$folder(); kept$reference <- a$reference; kept$groups <- a$groups0 })
  for (way in c("undo at once", "saved then data", "renamed then data")) { w <- paste(kind, way); aud_new(aud_lane, aud_open_at, function(a) {
    a$groups0 <- kept$groups; a$import(kept$folder, w); a$truth(paste(w, "opened"), kept$reference); a$record(paste(w, "opened")); a$set(formula_string = "~ 0 + group")
    if (way == "undo at once") { a$undo(w); a$more(); a$save(w); a$truth(paste(w, "saved"), kept$reference); a$record(w) } else {
      if (way == "renamed then data") a$rename(kept$groups[[2L]][[3L]], "later name")
      a$more(); a$save(w); a$truth(paste(w, "saved"), kept$reference); a$record(paste(w, "saved"))
      a$again(w); a$record(paste(w, "data imported")); a$undo(w); a$save(paste(w, "end")); a$truth(paste(w, "END"), a$reference); a$record(paste(w, "END")) } }) } })

# U: a folder of an older version (no record)
aud_test("U-old-folder", for (kind in c("none", "swap")) { kept <- new.env()
  aud_new(aud_lane, "import", function(a) { a$fill(); a$kind(kind); a$save(kind); kept$reference <- a$reference; kept$groups <- a$groups0
    kept$folder <- a$folder(function(d) { f <- file.path(d, "manifest.json"); m <- jsonlite::read_json(f); m$sample_renames <- NULL; jsonlite::write_json(m, f, auto_unbox = TRUE, pretty = TRUE) }) })
  aud_new(aud_lane, aud_open_at, function(a) { a$groups0 <- kept$groups; w <- paste("old", kind); a$import(kept$folder, w); a$truth(paste(w, "opened"), kept$reference); a$record(paste(w, "opened")); a$set(formula_string = "~ 0 + group")
    a$undo(paste(w, "right after opening")); a$more(); a$save(w); a$truth(paste(w, "saved"), kept$reference); a$record(paste(w, "saved"))
    a$again(w); a$undo(paste(w, "after data")); a$save(paste(w, "after data")); a$truth(paste(w, "after data"), a$reference); a$record(paste(w, "after data"))
    a$import(kept$folder, paste(w, "WAY OUT")); aud_say(w, "WAY OUT listed:", a$runs(), "| comparisons:", a$lines()); a$truth(paste(w, "WAY OUT"), kept$reference); a$undo(paste(w, "WAY OUT")); a$more(); a$save(paste(w, "WAY OUT")); a$truth(paste(w, "WAY OUT saved"), kept$reference) }) })

# V: records that could become stale
aud_test("V-stale", {
  end <- function(a, w) { a$record(paste(w, "saved")); a$again(w); a$undo(w); a$save(paste(w, "end")); a$truth(paste(w, "END"), a$reference); a$record(paste(w, "END")) }
  aud_new(aud_lane, "import", function(a) { w <- "two in a row"; x <- a$groups[[1L]][[1L]]; a$fill(); a$rename(x, "p1"); a$save(w); a$rename("p1", "q1"); a$save(w); a$truth(w, a$reference); end(a, w) })
  aud_new(aud_lane, "import", function(a) { w <- "swap, one removed"; a$fill(); a$kind("swap"); a$remove(a$groups[[2L]][[1L]]); a$save(w); a$truth(w, a$reference); end(a, w) })
  aud_new(aud_lane, "import", function(a) { w <- "removed, its name given to another"; x <- a$groups[[1L]][[1L]]; y <- a$groups[[2L]][[1L]]; a$fill(); a$remove(y); a$rename(x, y); a$save(w); a$truth(w, a$reference); end(a, w) })
  aud_new(aud_lane, "import", function(a) { w <- "Undo then rename"; a$fill(); a$kind("swap"); a$save(w); a$again(w); a$undo(w); a$rename(a$groups[[1L]][[2L]], "k1"); a$save(w); a$truth(w, a$reference); end(a, w) })
  aud_new(aud_lane, "import", function(a) { w <- "all changes after a swap"; a$fill(); a$kind("swap"); a$save(w); a$reset("all"); a$fill(); a$save(w); a$truth(w, a$reference); end(a, w) })
  aud_dir(function(change) aud_new(aud_lane, "import", function(a) { w <- "new file with another sample in place of one"; y <- a$groups[[2L]][[1L]]; a$fill(); a$kind("swap"); a$save(w)
    change(function(l) gsub(y, "NewSample_9", l, fixed = TRUE)); a$groups0[[2L]] <- c(a$groups0[[2L]], "NewSample_9"); end(a, w) }))
})

# W: a damaged record
aud_test("W-damaged", { kept <- new.env()
  aud_new(aud_lane, "import", function(a) { a$fill(); a$kind("swap"); a$save("swap"); kept$reference <- a$reference; kept$groups <- a$groups0; kept$make <- lapply(c(half = 1, twice = 2, array = 3, stranger = 4, text = 5, broken = 6, both_empty = 7), function(n) a$folder(function(d) {
      f <- file.path(d, "manifest.json"); m <- jsonlite::read_json(f); r <- m$sample_renames
      m$sample_renames <- switch(n, r[1L], stats::setNames(rep(r[1L], 2L), names(r)), unname(r), list(nobody = "somebody"), "text", r, list(a = "", b = NULL))
      jsonlite::write_json(m, f, auto_unbox = TRUE, pretty = TRUE); if (n == 6) writeLines(utils::head(readLines(f), -2L), f) })) })
  for (n in names(kept$make)) aud_new(aud_lane, aud_open_at, function(a) { a$groups0 <- kept$groups; a$import(kept$make[[n]], n); a$record(paste(n, "opened")); a$truth(paste(n, "opened"), kept$reference); a$set(formula_string = "~ 0 + group")
    a$more(); a$save(n); a$record(paste(n, "saved")); a$again(n); a$undo(n); a$save(paste(n, "end")); a$truth(paste(n, "END"), a$reference) }) })

# X: ordinary journeys, no renames: the files on disk, to be compared with staging's
aud_test("X-ordinary", { kept <- new.env()
  files <- function(a, w) for (f in sort(list.files(a$probe$paths$source_dir, pattern = "^(design_matrix|data_cln.*|contrast_strings|assay_manifest|column_mapping|manifest|config)\\.(tab|txt|json|ini)$"))) { p <- file.path(a$probe$paths$source_dir, f)
    l <- gsub(dirname(a$probe$paths$base_dir), "<dir>", readLines(p, warn = FALSE), fixed = TRUE); aud_say(w, "FILE", f, digest::digest(l), if (f %in% c("manifest.json", "column_mapping.json", "contrast_strings.tab")) substr(paste(l, collapse = " "), 1L, 700L)) }
  aud_new(aud_lane, "import", function(a) { a$fill(); a$save("plain"); files(a, "plain"); kept$folder <- a$folder(); a$more(); a$save("second comparison"); files(a, "second comparison") })
  aud_new(aud_lane, "import", function(a) { all <- a$runs(); a$fill(); a$set(selected_runs = all[c(TRUE, FALSE)], batch_value = "B1"); a$click("assign_batch"); a$set(selected_runs = all[c(FALSE, TRUE)], batch_value = "B2"); a$click("assign_batch"); a$remove(a$groups[[2L]][[1L]]); a$save("batch, one removed"); files(a, "batch, one removed") })
  aud_new(aud_lane, "import_refusal", function(a) { a$import(kept$folder, "opened"); files(a, "opened"); a$more(); a$set(formula_string = "~ 0 + group"); a$save("opened, saved"); files(a, "opened, saved") })
})

# Y: a project without a record (as an older session leaves it), then the data imported again, Undo, Save
aud_test("Y-old-then-import", for (kind in c("none", "swap", "plain")) for (what in c("same", "changed")) aud_dir(function(change) {
  w <- paste(kind, what)
  aud_new(aud_lane, "import", function(a) { a$fill(); a$kind(kind); a$save(w); a$truth(paste(w, "first"), a$reference)
    # what the values say right after the save, before any import
    byval <- shiny::isolate(withDIAStateScope(a$api$workflow_data$state_manager, function() omicsDesignRecordByValues(a$api$workflow_data$data_tbl, a$api$workflow_data$data_cln, a$api$workflow_data$column_mapping)))
    aud_say(w, "| BY VALUES after the save:", if (is.null(byval)) "NULL" else paste("{", paste(names(byval$renames), byval$renames, sep = "=>", collapse = ", "), "}"))
    shiny::isolate(a$api$workflow_data$design_renames <- NULL); a$probe$flush()
    if (what == "changed") change(function(l) l[-length(l)])
    a$again(w); a$record(paste(w, "after the import")); a$undo(w); a$save(paste(w, "after Undo")); a$truth(paste(w, "END"), a$reference); a$record(paste(w, "END")) })
}))

# Z: new data imported, the save refused; what can be run from there
aud_test("Z-refused-save-then-on", for (kind in c("none", "swap")) for (deep in c(FALSE, TRUE)) aud_dir(function(change) {
  w <- paste(kind, if (deep) "analysed before" else "design only")
  steps <- vapply(guiEntrySteps(guiEntryLane(aud_lane)), `[[`, "", "id"); d <- match("design", steps); n <- grep("norm", steps)[[1L]]
  go <- setdiff(steps[(d + 1L):match("da", steps)], grep("refusal", steps, value = TRUE))
  aud_new(aud_lane, "import", function(a) { a$fill(); a$kind(kind); a$save(w)
    run <- function(tag) for (id in go) { s <- a$probe$steps[[id]]; if (is.null(s)) next; if (!is.null(s$tab)) a$api$set(stats::setNames(list(s$tab), a$probe$tabs)); a$probe$clear_notes()
      aud_try(paste(tag, id), { s$run(a$api); a$probe$flush() }); aud_say(w, tag, id, "|", paste(substr(a$probe$notes(), 1L, 220L), collapse = " || ")) }
    if (deep) run("BEFORE")
    a$api$set(stats::setNames(list("design"), a$api$tabs)); change(function(l) l[-length(l)])
    a$again(w); a$save(paste(w, "as listed")); a$truth(paste(w, "held"), a$reference)
    m <- shiny::isolate(a$api$workflow_data$state_manager); aud_say(w, "tab status:", paste(names(shiny::isolate(a$api$workflow_data$tab_status)), unlist(shiny::isolate(a$api$workflow_data$tab_status)), collapse = ", "), "| states:", paste(tryCatch(a$probe$history(), error = function(e) conditionMessage(e)), collapse = " > "))
    stamp <- Sys.time(); Sys.sleep(1.1); run("ON")
    f <- list.files(a$probe$paths$base_dir, recursive = TRUE, full.names = TRUE); f <- f[file.mtime(f) > stamp]; aud_say(w, "written after the refused save:", paste(utils::head(basename(f), 25L), collapse = ", ")) })
}))

# R: what the project keeps about its import when its own folder is opened
aud_test("R-import-record", aud_new(aud_lane, "import", function(a) { m <- function() { x <- getDIAImportMetadata(shiny::isolate(a$api$workflow_data$state_manager)); substr(gsub("[[:space:]]+", " ", paste(utils::capture.output(utils::str(x$import_summary, give.attr = FALSE, vec.len = 6)), collapse = " ")), 1L, 1500L) }
  a$fill(); a$save("first"); aud_say("import record BEFORE:", m()); aud_say("mapping BEFORE:", jsonlite::toJSON(shiny::isolate(a$api$workflow_data$column_mapping), auto_unbox = TRUE))
  a$import(a$folder(), "own folder"); aud_say("import record AFTER:", m()); aud_say("mapping AFTER:", jsonlite::toJSON(shiny::isolate(a$api$workflow_data$column_mapping), auto_unbox = TRUE)) }))

# Q: the data imported again and not saved; then the project's OWN folder opened with Import Existing Design
aud_test("Q-own-folder-after-import", for (kind in c("none", "swap", "plain")) aud_new(aud_lane, "import", function(a) {
  a$fill(); a$kind(kind); a$save(kind); a$truth(paste(kind, "first"), a$reference); a$again(kind); aud_say(kind, "files:", list.files(a$probe$paths$source_dir)); a$import(a$probe$paths$source_dir, paste(kind, "own folder")); a$truth(paste(kind, "OWN FOLDER"), a$reference); a$record(paste(kind, "own folder"))
  a$more(); a$save(paste(kind, "after")); a$truth(paste(kind, "OWN FOLDER saved"), a$reference) }))

# V: the project's OWN folder opened straight after a save (no data import between), one comparison added, saved; the file as written
aud_test("V-own-folder-then-save", for (kind in c("none", "swap")) aud_new(aud_lane, "import", function(a) {
  a$fill(); a$kind(kind); a$save(kind); a$truth(paste(kind, "first"), a$reference); aud_say(kind, "FILE first:", a$file("design_matrix.tab"))
  a$import(a$probe$paths$source_dir, paste(kind, "own folder")); a$truth(paste(kind, "OWN FOLDER"), a$reference)
  a$more(); a$save(paste(kind, "after")); aud_say(kind, "FILE after:", a$file("design_matrix.tab")); a$truth(paste(kind, "OWN FOLDER saved"), a$reference) }))
