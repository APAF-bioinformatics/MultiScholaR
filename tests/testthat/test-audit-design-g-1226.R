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


# ---- round G: failed saves, date columns ----
aug_kit <- function(a) {
  wd <- a$api$workflow_data; iso <- shiny::isolate; dir <- a$probe$paths$source_dir
  m <- function() iso(wd$state_manager)
  a$head <- function() aud_try("head", { obj <- withDIAStateScope(m(), function() m()$getState(if (a$prot) protDesignStateName(m()) else intersect(c(omicGuiConfig(a$probe$lane$omic_type)$design$state_name), unlist(m()$getHistory()))[1L]))
    d <- as.data.frame(obj@design_matrix); stats::setNames(as.character(d$group), as.character(d$Run))[order(as.character(d$Run))] })
  a$disk <- function() { d <- utils::read.delim(file.path(dir, "design_matrix.tab"), colClasses = "character", check.names = FALSE); stats::setNames(d$group, d$Run)[order(d$Run)] }
  a$bus <- function() { d <- as.data.frame(a$probe$bus("design_matrix")); stats::setNames(as.character(d$group), as.character(d$Run))[order(as.character(d$Run))] }
  a$snap <- function() { f <- list.files(dir, full.names = TRUE); f <- f[!file.info(f)$isdir]
    list(files = tools::md5sum(f), bus = lapply(stats::setNames(nm = c("design_matrix", "contrasts_tbl", "config_list", "column_mapping", "design_renames", "ruv_control_list")), function(x) iso(wd[[x]])),
      values = tryCatch(a$print_of(a$bus_table("data_cln")), error = function(e) conditionMessage(e)), head = a$head(), status = iso(wd$tab_status), history = unlist(m()$getHistory())) }
  a$differs <- function(x, y) { d <- names(x)[!vapply(names(x), function(k) identical(x[[k]], y[[k]]), NA)]
    if (!length(d)) return("NOTHING")
    paste(vapply(d, function(k) if (k == "files") { n <- union(names(x$files), names(y$files)); paste0("files(", paste(basename(n[!vapply(n, function(i) identical(unname(x$files[i]), unname(y$files[i])), NA)]), collapse = ","), ")") } else if (k == "bus") paste0("bus(", paste(names(x$bus)[!vapply(names(x$bus), function(i) identical(x$bus[[i]], y$bus[[i]]), NA)], collapse = ","), ")") else k, ""), collapse = " ") }
  # fitted groups, session groups and the file: units of a summed RNA design are compared by group counts only
  a$same <- function() { h <- a$head(); b <- a$bus(); d <- a$disk(); paste0("bus=file ", identical(b, d), ", fit=bus ", if (identical(names(h), names(b))) identical(h, b) else paste("by units", paste(names(table(h)), table(h), collapse = "/"))) }
  a$savec <- function(when) { a$save(when); try(a$click_tab("confirm_design_resave"), silent = TRUE); a$probe$flush(); substr(paste(a$probe$notes(), collapse = " || "), 1L, 330L) }
  g <- a$groups; a$x <- g[[1L]][[1L]]; a$y <- g[[2L]][[1L]]; a$flip <- 0L
  a$exchange <- function() { a$flip <- a$flip + 1L; n <- names(a$groups); to <- if (a$flip %% 2L) rev(n[1:2]) else n[1:2]; a$assign(a$x, to[[1L]], start = 50L + a$flip); a$assign(a$y, to[[2L]], start = 50L + a$flip) }
  a
}
aug_fail <- function(fn, k) { real <- get(fn, envir = asNamespace("MultiScholaR")); n <- 0L; hit <- FALSE
  list(fun = function(...) { n <<- n + 1L; if (n == k) { hit <<- TRUE; stop("AUDIT forced failure in ", fn) }; real(...) }, hit = function() hit) }

aug_points <- function(prot) c(if (prot) c("writeDIADesignTable", "buildProtDesignStateCheckpoint") else c("writeOmicsDesignArtifacts", "bindWorkflowOwnerTypeAtDesign", "bindWorkflowOmicsOwnerAtImport"),
  "writeOmicsDesignContrastsFile", "writeOmicsDesignControlList", "omicsDesignManifestRenames", "saveDIAOwnedValue", "saveWorkflowOwnedValue", "publishWorkflowStateHead", "publishDIAStateHead", "commitDIAReferenceState",
  "rememberOmicsDesignCommit", if (prot) c("notifyProtDesignLog2Counts", "completeProtDesignPostCheckpoint") else "omicsDesignSavedMessage")

# F: every point of the save made to fail (the k-th call of each function), then the same save again
aud_test("F-forced-failures", for (deep in c(FALSE, TRUE)) aud_new(aud_lane, "import", function(a) {
  a$fill(); a$save("first"); aug_kit(a); w <- if (deep) "analysed" else "design only"; aud_say(w, "after the first save:", a$same())
  if (deep) { steps <- vapply(guiEntrySteps(guiEntryLane(aud_lane)), `[[`, "", "id"); go <- setdiff(steps[(match("design", steps) + 1L):match("da", steps)], grep("refusal", steps, value = TRUE))
    for (id in go) { s <- a$probe$steps[[id]]; if (is.null(s)) next; if (!is.null(s$tab)) a$api$set(stats::setNames(list(s$tab), a$probe$tabs)); aud_try(id, { s$run(a$api); a$probe$flush() }) }
    a$api$set(stats::setNames(list("design"), a$api$tabs)) }
  for (fn in Filter(function(x) exists(x, envir = asNamespace("MultiScholaR")), aug_points(a$prot))) { a$exchange()
    for (k in 1:6) { before <- a$snap(); f <- aug_fail(fn, k)
      said <- do.call(testthat::with_mocked_bindings, c(list(quote(a$savec("x"))), stats::setNames(list(f$fun), fn), list(.package = "MultiScholaR")))
      after <- a$snap(); aud_say(w, "FAIL", fn, k, if (f$hit()) "HIT" else "not reached", "| changed:", a$differs(before, after), "|", a$same(), "| said:", said)
      if (!f$hit()) break }
    if (f$hit()) { said <- a$savec("again"); aud_say(w, "AGAIN after", fn, "|", a$same(), "| said:", said) } }
}))

# N: the first save of a project fails, then succeeds
aud_test("N-no-earlier-design", aud_new(aud_lane, "import", function(a) { a$fill(); dir <- a$probe$paths$source_dir; f0 <- tools::md5sum(list.files(dir, full.names = TRUE))
  fn <- "publishWorkflowStateHead"; for (fn in c(if (a$prot) "buildProtDesignStateCheckpoint" else "bindWorkflowOwnerTypeAtDesign", "omicsDesignManifestRenames")) {
    f <- aug_fail(fn, 1L); do.call(testthat::with_mocked_bindings, c(list(quote(a$save("x"))), stats::setNames(list(f$fun), fn), list(.package = "MultiScholaR")))
    f1 <- tools::md5sum(list.files(dir, full.names = TRUE)); aud_say("NO EARLIER", fn, f$hit(), "| files as before:", identical(f0, f1), paste(setdiff(basename(names(f1)), basename(names(f0))), collapse = ","), "| bus design NULL:", is.null(a$probe$bus("design_matrix")), "| status:", paste(unlist(shiny::isolate(a$api$workflow_data$tab_status)), collapse = ","), "| said:", paste(a$probe$notes(), collapse = " || ")) }
  a$save("then"); aug_kit(a); a$truth("NO EARLIER then saved", a$reference); aud_say("NO EARLIER then:", a$same()) }))

# D: a corrected design with date, time and date-time columns; the design file only, and the whole folder; then the own folder of a project whose design has them
aud_test("D-dates", for (how in c("design only", "whole folder", "own folder", "plain")) aud_new(aud_lane, "import", function(a) {
  a$fill(); a$save("first"); aug_kit(a); dir <- a$probe$paths$source_dir
  edit <- function(folder, swap = TRUE, dates = TRUE) { p <- file.path(folder, "design_matrix.tab"); d <- utils::read.delim(p, colClasses = "character", check.names = FALSE); d$tech_rep_group <- NULL
    if (swap) { i <- match(c(a$x, a$y), d$Run); if (anyNA(i)) i <- c(which(d$group == d$group[[1L]])[1L], which(d$group != d$group[[1L]])[1L]); cols <- intersect(c("group", "factor1", "replicates"), names(d)); d[i, cols] <- d[rev(i), cols] }
    if (dates) { d$visit <- sprintf("2026-03-%02d", seq_len(nrow(d))); d$visit[2L] <- NA; d$taken <- paste0("2026-03-", sprintf("%02d", seq_len(nrow(d))), "T10:30:00Z"); d$clock <- sprintf("%02d:30:00", seq_len(nrow(d))); d$age <- 30 + seq_len(nrow(d)); d$dose <- 0.5 * seq_len(nrow(d)) }
    utils::write.table(d, p, sep = "\t", row.names = FALSE, quote = FALSE); stats::setNames(d$group, d$Run)[order(d$Run)] }
  if (how == "own folder") { want <- edit(dir); a$import(dir, how) } else { folder <- if (how == "design only") { t <- tempfile("aug-"); dir.create(t); file.copy(file.path(dir, c("design_matrix.tab", "contrast_strings.tab")), t); t } else a$folder()
    want <- edit(folder, dates = how != "plain"); a$import(folder, how); try(a$click_tab("confirm_design_resave"), silent = TRUE); a$probe$flush() }
  t <- as.data.frame(a$probe$bus("design_matrix")); aud_say("DATES", how, "after the import |", a$same(), "| bus as asked:", identical(a$bus(), want), "| types:", paste(names(t), vapply(t, function(x) class(x)[1L], ""), sep = ":", collapse = " "))
  a$more(); said <- a$savec(how); t <- as.data.frame(a$probe$bus("design_matrix")); aud_say("DATES", how, "after Save |", a$same(), "| bus as asked:", identical(a$bus(), want), "| visit:", paste(t$visit, collapse = ","), "| taken:", t$taken[1L], "| clock:", t$clock[1L], "| said:", said); aud_say("DATES", how, "file:", substr(a$file("design_matrix.tab"), 1L, 300L))
  steps <- vapply(guiEntrySteps(guiEntryLane(aud_lane)), `[[`, "", "id"); go <- setdiff(steps[(match("design", steps) + 1L):match("da", steps)], grep("refusal", steps, value = TRUE))
  for (id in go) { s <- a$probe$steps[[id]]; if (is.null(s)) next; if (!is.null(s$tab)) a$api$set(stats::setNames(list(s$tab), a$probe$tabs)); a$probe$clear_notes(); aud_try(paste("step", id), { s$run(a$api); a$probe$flush() }); aud_say("DATES", how, id, "|", substr(paste(a$probe$notes(), collapse = " || "), 1L, 160L)) }
  h <- tryCatch({ m <- shiny::isolate(a$api$workflow_data$state_manager); o <- withDIAStateScope(m, function() m$getState()); d <- as.data.frame(o@design_matrix); z <- stats::setNames(as.character(d$group), as.character(d$Run)); z[order(names(z))] }, error = function(e) conditionMessage(e))
  aud_say("DATES", how, "END last state's design | n", length(h), "| as asked:", identical(h, want[names(want) %in% names(h)]), "|", a$same())
}))

# P: the save fails after the design file was written, and that file can no longer be written over; then a file that cannot be set aside
aud_test("P-cannot-put-back", aud_new(aud_lane, "import", function(a) { a$fill(); a$save("first"); aug_kit(a); p <- file.path(a$probe$paths$source_dir, "design_matrix.tab")
  a$exchange(); before <- a$snap(); testthat::with_mocked_bindings(a$savec("P"), writeOmicsDesignContrastsFile = function(...) { unlink(p); dir.create(p); writeLines("x", file.path(p, "x")); stop("AUDIT forced failure") }, .package = "MultiScholaR")
  aud_say("PUT BACK FAILS | changed:", a$differs(before, a$snap()), "|", a$same()); aud_say("FOLDER HOLDS:", list.files(dirname(p), recursive = TRUE)); unlink(p, recursive = TRUE); a$savec("P2"); aud_say("PUT BACK FAILS, saved again |", a$same())
  a$exchange(); before <- a$snap(); m <- file.path(a$probe$paths$source_dir, "manifest.json"); Sys.chmod(m, "0000"); a$savec("P3"); Sys.chmod(m, "0644"); aud_say("NOT SET ASIDE | changed:", a$differs(before, a$snap()), "|", a$same()) }))

# W: the whole folder (groups exchanged) opened over a saved design, then Save pressed with nothing else changed
aud_test("W-folder-then-plain-save", for (dates in c(FALSE, TRUE)) aud_new(aud_lane, "import", function(a) { a$fill(); a$save("first"); aug_kit(a); f <- a$folder(); p <- file.path(f, "design_matrix.tab"); d <- utils::read.delim(p, colClasses = "character", check.names = FALSE); d$tech_rep_group <- NULL
  i <- match(c(a$x, a$y), d$Run); cols <- intersect(c("group", "factor1", "replicates"), names(d)); d[i, cols] <- d[rev(i), cols]; if (dates) d$visit <- sprintf("2026-03-%02d", seq_len(nrow(d))); utils::write.table(d, p, sep = "\t", row.names = FALSE, quote = FALSE); want <- stats::setNames(d$group, d$Run)[order(d$Run)]
  a$import(f, "W"); aud_say("PLAIN SAVE dates", dates, "after the import |", a$same(), "| bus as asked:", identical(a$bus(), want)); a$save("W"); aud_say("PLAIN SAVE dates", dates, "after Save |", a$same(), "| bus as asked:", identical(a$bus(), want), "| file as asked:", identical(a$disk(), want), "| comparisons:", a$lines())
}))
