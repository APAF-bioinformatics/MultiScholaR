missingRouteAgain <- function(api) {
  set <- api$set
  api$set <- function(values) {
    for (id in names(values)) {
      if (is.integer(values[[id]]) && length(values[[id]]) == 1L &&
          grepl("-apply_|detect_|resolve_|finalize_qc|analyze_is|run_normalization|export_|load_filtered|run_da", id)) {
        current <- suppressWarnings(as.integer(api$input(id)))
        values[[id]] <- if (length(current) == 1L && !is.na(current)) current + 1L else values[[id]]
      }
    }
    set(values)
  }
  api
}

missingRouteInputs <- function(lane) {
  if (identical(lane$omic_type, "proteomics")) {
    if (isTRUE(lane$use_limpa)) list() else list(`normalization-ruv_mode` = "manual", `normalization-ruv_k` = 1L,
      `normalization-ruv_percentage` = 20L)
  } else {
    list(`norm-apply_itsd` = TRUE, `norm-norm_method` = "cyclicloess", `norm-ruv_mode` = "manual", `norm-ruv_k` = 1L)
  }
}

missingRouteResults <- function(probe) {
  dirs <- unlist(probe$paths[grep("^da_", names(probe$paths))])
  files <- list.files(dirs, pattern = "[.](tsv|tab|csv)$", recursive = TRUE, full.names = TRUE)
  stats::setNames(lapply(files, function(file) utils::read.delim(file, check.names = FALSE)), basename(files))
}

kit247ExportedDesign <- function(probe, edit) {
    source <- probe$paths$source_dir
    target <- file.path(tempfile("k247-export-"))
    dir.create(target)
    files <- list.files(source, pattern = "^(design_matrix|data_cln.*|contrast_strings|assay_manifest|column_mapping|config)\\.(tab|txt|json|ini)$")
    file.copy(file.path(source, files), target)
    design <- utils::read.delim(file.path(target, "design_matrix.tab"), stringsAsFactors = FALSE, check.names = FALSE)
    design <- edit(design)
    utils::write.table(design, file.path(target, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    target
}

kit247Import <- function(api, lane, folder) {
    api$set(stats::setNames(list("design"), api$tabs))
    if (identical(lane$omic_type, "proteomics")) {
        api$set(list(`design_matrix-import_dir_text` = folder, `design_matrix-import_taxon_id` = 9606L,
            `design_matrix-import_organism_name` = "Homo sapiens"))
        kit247Click(api, "design_matrix-confirm_import")
        kit247Click(api, "design_matrix-foreign_design_confirm") # G1-07: asked for a folder outside the project
    } else {
        api$set(list(`design-import_dir` = folder))
        kit247Click(api, "design-confirm_import")
        kit247Click(api, "design-foreign_design_confirm") # G1-07
    }
}


# every step after the design, with what the app said at each; `skip` leaves steps out
auditPipeline <- function(api, probe, inputs, skip = character(), last = NULL) {
  steps <- probe$steps; ids <- names(steps); said <- list()
  for (id in ids[seq(match("design", ids) + 1L, if (is.null(last)) length(ids) else match(last, ids))]) {
    step <- steps[[id]]
    if (step$kind != "action" || id %in% skip) next
    probe$clear_notes()
    if (!is.null(step$tab)) api$set(stats::setNames(list(step$tab), probe$tabs))
    r <- try(if (identical(id, "norm")) {
      prot <- identical(probe$lane$omic_type, "proteomics")
      if (prot || !identical(probe$lane$omic_type, "transcriptomics")) {
        api$defaults(if (prot) mod_prot_norm_ui else get(paste0("mod_", if (identical(probe$lane$omic_type, "lipidomics"))
          "lipid" else "metab", "_norm_ui"), asNamespace("MultiScholaR")), if (prot) "normalization" else "norm")
        if (length(inputs)) api$set(inputs)
        kit247Click(api, if (prot) "normalization-run_normalization" else "norm-run_normalization")
      } else step$run(api)
    } else step$run(api), silent = TRUE)
    probe$flush()
    said[[id]] <- paste(c(if (inherits(r, "try-error")) paste("ERROR", r), probe$notes()), collapse = " | ")
  }
  said
}
auditTable <- function(object) {
  for (slot in c("protein_quant_table", "peptide_data")) if (methods::.hasSlot(object, slot)) return(as.data.frame(methods::slot(object, slot)))
  for (slot in c("lipid_data", "metabolite_data", "count_data")) if (methods::.hasSlot(object, slot)) return(as.data.frame(methods::slot(object, slot)[[1L]]))
  NULL
}
auditCollect <- function(probe) {
  states <- list()
  for (name in unlist(probe$history())) states[[name]] <- tryCatch({
    object <- probe$manager()$getState(name); table <- auditTable(object)
    drop <- intersect(names(table), c("replicates", "tech_rep_group", "tech_reps")); table[drop] <- NULL
    list(table = table, imputed = if ("is_imputed" %in% names(table)) sum(table$is_imputed %in% TRUE), rows = nrow(table),
      summary = tryCatch(object@args$peptideMissingValueImputation$imputation_summary, error = function(e) NULL),
      design = if (methods::.hasSlot(object, "design_matrix")) as.data.frame(object@design_matrix))
  }, error = function(e) list(error = conditionMessage(e)))
  root <- probe$paths$source_dir
  base <- dirname(dirname(root))
  text <- function(pattern) { f <- list.files(base, pattern = pattern, recursive = TRUE, full.names = TRUE)
    stats::setNames(lapply(f, function(x) readLines(x, warn = FALSE)), f) }
  manifests <- list.files(base, pattern = "^integration_input[.]json$", recursive = TRUE, full.names = TRUE)
  integration <- lapply(manifests, function(m) tryCatch({
    input <- readIntegrationInput(dirname(m))
    column <- input$manifest$biological_sample_column
    key <- as.character(input$samples[[column]])
    values <- matrix(stats::rnorm(3 * length(key)), 3, dimnames = list(letters[1:3], input$samples[[input$manifest$sample_id_column]]))
    list(column = column, key = key, runs = length(key), after_averaging = ncol(integrationAverageRuns(values, key)))
  }, error = function(e) conditionMessage(e)))
  list(history = unlist(probe$history()), states = states, da = missingRouteResults(probe), integration = integration,
    params = text("^study_parameters[.]txt$"), record = text("^analysis_record[.]json$"),
    facts = tryCatch({ f <- reportStepFacts(root); list(rep = reportPeptideReplicateText(f), imp = reportImputationText(f)) }, error = function(e) conditionMessage(e)))
}
auditNumeric <- function(a, b) {
  if (is.null(a) || is.null(b)) return("missing on one side")
  if (!identical(dim(a), dim(b))) return(sprintf("dims %s vs %s", paste(dim(a), collapse = "x"), paste(dim(b), collapse = "x")))
  r <- all.equal(a, b, tolerance = 1e-8, check.attributes = FALSE); if (isTRUE(r)) "same" else paste(utils::head(r, 2), collapse = "; ")
}
auditCompare <- function(label, a, b) {
  for (name in union(names(a$states), names(b$states))) cat("AUD", label, "state", name, ":", auditNumeric(a$states[[name]]$table, b$states[[name]]$table),
    "| imputed", a$states[[name]]$imputed %||% "-", "vs", b$states[[name]]$imputed %||% "-", "\n")
  for (name in union(names(a$da), names(b$da))) cat("AUD", label, "da", name, ":", auditNumeric(a$da[[name]], b$da[[name]]), "\n")
}
auditShow <- function(label, x) {
  cat("AUD", label, "history:", paste(x$history, collapse = " > "), "\n")
  for (i in x$integration) cat("AUD", label, "integration:", if (is.list(i)) paste("column", i$column, "runs", i$runs, "after averaging", i$after_averaging, "keys", paste(unique(i$key), collapse = ",")) else i, "\n")
  cat("AUD", label, "report:", paste(unlist(x$facts), collapse = " || "), "\n")
  for (f in names(x$params)) for (l in grep("replicate|imput", x$params[[f]], value = TRUE, ignore.case = TRUE)) cat("AUD", label, basename(f), ":", l, "\n")
  for (f in names(x$record)) for (l in unique(grep("eplicate_filter|OnlyOneReplicate|imputation", x$record[[f]], value = TRUE))[1:25]) if (!is.na(l)) cat("AUD", label, "record :", substr(l, 1, 250), "\n")
}
auditAllMissing <- function(lane_id) {
  lane <- guiEntryLane(lane_id)
  inputs <- missingRouteInputs(lane)
  numbered <- function(skip) kit247Lane(lane_id, "design", function(api, probe) {
    said <- auditPipeline(api, probe, inputs, skip); c(auditCollect(probe), list(said = said)) })
  full <- numbered(character())
  none <- if (identical(lane_id, "prot_dia")) numbered("qc_peptide_replicate_filter") else NULL
  missing <- kit247Lane(lane_id, "design", function(api, probe) {
    folder <- kit247ExportedDesign(probe, function(design) { design$replicates <- NA; design$tech_reps <- NULL; design$tech_rep_group <- NULL; design })
    probe$clear_notes()
    kit247Import(api, probe$lane, folder)
    kit247Confirm(api, probe$lane)
    probe$flush()
    imported <- paste(probe$notes(), collapse = " | ")
    design <- as.data.frame(probe$bus("design_matrix"))
    said <- if (all(is.na(design$replicates))) auditPipeline(missingRouteAgain(api), probe, inputs)
    c(auditCollect(probe), list(said = said, imported = imported, bus = design))
  })
  cat("AUD", lane_id, "steps:", paste(names(full$said), collapse = ","), "\n")
  cat("AUD", lane_id, "import of the folder without numbers said:", missing$imported, "\n")
  cat("AUD", lane_id, "design in use:", paste(missing$bus$group, missing$bus$replicates, sep = "/", collapse = " "), "\n")
  for (id in names(missing$said)) cat("AUD", lane_id, "missing", id, ":", substr(missing$said[[id]], 1, 500), "\n")
  for (id in names(full$said)) if (grepl("rror|fail|not ", full$said[[id]])) cat("AUD", lane_id, "numbered", id, ":", substr(full$said[[id]], 1, 300), "\n")
  auditShow(paste(lane_id, "numbered"), full); auditShow(paste(lane_id, "missing"), missing)
  auditCompare(paste(lane_id, "numbered vs missing"), full, missing)
  if (!is.null(none)) auditCompare(paste(lane_id, "numbered without the replicate filter vs missing"), none, missing)
  testthat::expect_true(length(full$da) > 0L)
}
auditWayOut <- function(lane_id) {
  lane <- guiEntryLane(lane_id); short <- if (identical(lane$omic_type, "lipidomics")) "lipid" else "metab"
  inputs <- if (short == "metab") list(`norm-apply_itsd` = TRUE, `norm-norm_method` = "cyclicloess", `norm-ruv_mode` = "skip") else missingRouteInputs(lane)
  fresh <- kit247Lane(lane_id, "design", function(api, probe) {
    said <- auditPipeline(api, probe, inputs, last = "da")
    list(object = probe$manager()$getState(paste0(short, "_correlation_filtered")), contrasts = probe$bus("contrasts_tbl"), da = missingRouteResults(probe), said = said, history = unlist(probe$history()))
  })
  cat("AUD", lane_id, "fresh history:", paste(fresh$history, collapse = " > "), "\n")
  object <- fresh$object; design <- object@design_matrix
  design$replicates[design$group %in% "KO"] <- NA; design$tech_reps <- NULL
  design$tech_rep_group <- paste(design$group, design$replicates, sep = "_"); object@design_matrix <- design
  slot <- if (short == "lipid") "lipid_data" else "metabolite_data"
  data <- list(omic_type = lane$omic_type, current_s4_object = object, r6_current_state_name = paste0(short, "_correlation_filtered"),
    contrasts_tbl = fresh$contrasts, assay_names = names(methods::slot(object, slot)),
    feature_counts = vapply(methods::slot(object, slot), nrow, integer(1)), normalization_complete = TRUE, correlation_filtering_complete = TRUE)
  out <- kit247Lane(lane_id, "import_refusal", function(api, probe) {
    out <- list()
    saveRDS(data, file.path(probe$paths$source_dir, paste0(short, "_filtered_session_data_latest.rds")))
    ui <- get(paste0("mod_", short, "_da_ui"), asNamespace("MultiScholaR"))
    api$set(stats::setNames(list("de"), probe$tabs)); api$defaults(ui, "de")
    probe$clear_notes(); kit247Click(api, "de-load_filtered_session"); kit247Click(api, "de-confirm_load_session"); kit247Click(api, "de-confirm_replace_session"); probe$flush()
    out$loaded <- probe$notes(); out$head <- probe$head()
    probe$clear_notes(); api$set(list(`de-formula_string` = "~ 0 + group", `de-da_q_val_thresh` = 0.05, `de-treat_lfc_cutoff` = 0)); kit247Click(api, "de-run_da_analysis"); probe$flush()
    out$refused <- probe$notes()
    api$set(stats::setNames(list("design"), probe$tabs))
    out$choices <- api$choices("design-builder-selected_runs")
    number <- function() { design <- guiEntryReadDesign(api); for (group in unique(design$group)) {
      api$set(stats::setNames(list(design$sample[design$group == group], group, "", "", 1L), paste0("design-builder-", c("selected_runs", "factor1_select", "factor2_select", "factor3_select", "replicate_start"))))
      kit247Click(api, "design-builder-assign_metadata") }
      probe$clear_notes(); kit247Click(api, "design-builder-save_results"); kit247Confirm(api, probe$lane); probe$flush(); probe$notes() }
    out$saved <- try(number(), silent = TRUE)
    out$after <- probe$head(); out$history <- unlist(probe$history()); out$design <- as.data.frame(probe$bus("design_matrix"))
    if (!identical(out$after, kit247DesignState(probe$lane))) {
      again <- missingRouteAgain(api)
      probe$clear_notes(); api$set(stats::setNames(list("import"), probe$tabs)); probe$steps$import$run(api); kit247Click(api, "import-confirm_reimport"); kit247Click(api, "import-reimport_confirm"); probe$flush(); out$import <- probe$notes()
      api$set(stats::setNames(list("design"), probe$tabs)); out$choices2 <- api$choices("design-builder-selected_runs")
      design <- guiEntryReadDesign(api)
      probe$clear_notes(); kit247DesignActions(api, design, list(c("KO", "WT")), "design-builder-", FALSE); kit247Confirm(api, probe$lane); probe$flush(); out$saved2 <- probe$notes(); out$after2 <- probe$head()
    }
    out$said <- auditPipeline(missingRouteAgain(api), probe, inputs, last = "da")
    out$da <- missingRouteResults(probe); out
  })
  for (n in c("loaded", "head", "refused", "choices", "saved", "after", "history", "import", "choices2", "saved2", "after2")) cat("AUD", lane_id, "wayout", n, ":", paste(out[[n]], collapse = " | "), "\n")
  cat("AUD", lane_id, "wayout design:", paste(out$design$Run, out$design$group, out$design$replicates, sep = "/", collapse = " "), "\n")
  for (id in names(out$said)) cat("AUD", lane_id, "wayout step", id, ":", substr(out$said[[id]], 1, 300), "\n")
  auditCompare(paste(lane_id, "wayout vs fresh"), list(da = fresh$da), list(da = out$da))
  testthat::expect_true(length(fresh$da) > 0L)
}
auditSaid <- new.env()
say <- function(...) auditSaid$x <- c(auditSaid$x, paste(...))
auditDerived <- function(lane_id) {
  out <- kit247Lane(lane_id, "design", function(api, probe) {
    read <- function() { f <- list.files(probe$paths$source_dir, pattern = "^(design_matrix|data_cln.*|contrast_strings|assay_manifest|column_mapping)[.](tab|txt|json)$", full.names = TRUE); stats::setNames(unname(tools::md5sum(f)), basename(f)) }
    show <- function(tag) { say("AUD", lane_id, tag, "files:", paste(names(read()), substr(read(), 1, 10), collapse = " "), "\n")
      say("AUD", lane_id, tag, "design_matrix.tab:", paste(readLines(file.path(probe$paths$source_dir, "design_matrix.tab"), n = 4), collapse = " // "), "\n")
      d <- as.data.frame(probe$manager()$getState()@design_matrix)
      say("AUD", lane_id, tag, "state design:", digest::digest(d[order(names(d))]), "columns", paste(names(d), collapse = ","), "tech", paste(unique(d$tech_rep_group), collapse = ","), "table", digest::digest(auditTable(probe$manager()$getState())), "\n") }
    show("saved")
    prefix <- if (identical(probe$lane$omic_type, "proteomics")) "design_matrix-" else "design-"
    folder <- kit247ExportedDesign(probe, identity)
    probe$clear_notes(); kit247Import(api, probe$lane, folder); kit247Confirm(api, probe$lane); probe$flush()
    say("AUD", lane_id, "import said:", paste(probe$notes(), collapse = " | "), "\n"); show("imported")
    probe$clear_notes(); kit247Click(api, paste0(prefix, "builder-save_results")); kit247Confirm(api, probe$lane); probe$flush()
    say("AUD", lane_id, "resave said:", paste(probe$notes(), collapse = " | "), "\n"); show("resaved")
    TRUE
  })
  cat(auditSaid$x, sep = ""); auditSaid$x <- NULL
  testthat::expect_true(out)
}

# both arms imported from an edited folder: numbers shifted by ten against numbers emptied
auditImported <- function(lane_id) {
  lane <- guiEntryLane(lane_id); inputs <- missingRouteInputs(lane)
  arm <- function(edit) kit247Lane(lane_id, "design", function(api, probe) {
    folder <- kit247ExportedDesign(probe, function(design) { design$replicates <- edit(design$replicates); design$tech_reps <- NULL; design$tech_rep_group <- NULL; design })
    kit247Import(api, probe$lane, folder); kit247Confirm(api, probe$lane); probe$flush()
    said <- auditPipeline(missingRouteAgain(api), probe, inputs, skip = "qc_peptide_replicate_filter", last = "da")
    list(da = missingRouteResults(probe), design = as.data.frame(probe$bus("design_matrix")), said = said) })
  a <- arm(function(x) as.integer(x) + 10L); b <- arm(function(x) NA)
  cat("AUD", lane_id, "designs:", paste(a$design$replicates, collapse = ","), "/", paste(b$design$replicates, collapse = ","), "\n")
  for (f in names(a$da)) {
    x <- a$da[[f]]; y <- b$da[[f]]; id <- names(x)[1L]
    cat("AUD", lane_id, f, "rows", nrow(x), nrow(y), "ids", length(unique(x[[id]])), length(unique(y[[id]])), "as written:", auditNumeric(x, y), "\n")
    if (setequal(x[[id]], y[[id]])) { x <- x[do.call(order, unname(as.list(x[c(id, "comparison")[c(TRUE, "comparison" %in% names(x))]]))), ]; y <- y[do.call(order, unname(as.list(y[c(id, "comparison")[c(TRUE, "comparison" %in% names(y))]]))), ] }
    num <- names(x)[vapply(x, is.numeric, NA)]
    cat("AUD", lane_id, f, "ordered by id, numbers:", auditNumeric(x[num], y[num]), "\n")
    q <- intersect(c("fdr_qvalue", "adj.P.Val"), names(x))[1L]
    if (!is.na(q)) cat("AUD", lane_id, "below 0.05:", sum(x[[q]] < 0.05, na.rm = TRUE), "numbered,", sum(y[[q]] < 0.05, na.rm = TRUE), "missing\n")
  }
  testthat::expect_gt(length(a$da), 0L)
}

auditFolder <- function(probe, edit) kit247ExportedDesign(probe, edit)
auditTry <- function(api, probe, folder) {
  before <- list(probe$head(), unlist(probe$history()), digest::digest(as.data.frame(probe$bus("design_matrix"))))
  probe$clear_notes(); kit247Import(api, probe$lane, folder); kit247Confirm(api, probe$lane); probe$flush()
  list(notes = probe$notes(), kept = identical(before, list(probe$head(), unlist(probe$history()), digest::digest(as.data.frame(probe$bus("design_matrix"))))))
}
auditSame <- function(label, a, b) for (f in union(names(a), names(b))) {
  x <- a[[f]]; y <- b[[f]]
  cat("AUD", label, f, "rows", NROW(x), NROW(y), ":", auditNumeric(x, y), "| fdr<0.05:", sum(x$fdr_qvalue < 0.05, na.rm = TRUE), sum(y$fdr_qvalue < 0.05, na.rm = TRUE), "\n") }
plain <- function(d, n) { d$replicates <- n; d$tech_reps <- NULL; d$tech_rep_group <- NULL; d }

# 1: emptied folder refused by the import; the corrected folder gives the numbered project's results
auditQImport <- function(lane_id) {
  lane <- guiEntryLane(lane_id); inputs <- missingRouteInputs(lane)
  fresh <- kit247Lane(lane_id, "design", function(api, probe) { r <- auditTry(api, probe, auditFolder(probe, function(d) plain(d, d$replicates + 10L)))
    said <- auditPipeline(missingRouteAgain(api), probe, inputs, last = "da"); missingRouteResults(probe) })
  out <- kit247Lane(lane_id, "design", function(api, probe) {
    o <- list(first = auditTry(api, probe, auditFolder(probe, function(d) plain(d, NA))),
      dash = auditTry(api, probe, auditFolder(probe, function(d) plain(d, "-"))))
    o$second <- auditTry(api, probe, auditFolder(probe, function(d) plain(d, d$replicates + 10L)))
    auditPipeline(missingRouteAgain(api), probe, inputs, last = "da"); o$da <- missingRouteResults(probe); o })
  for (n in c("first", "dash", "second")) cat("AUD", lane_id, "import", n, "kept", out[[n]]$kept, ":", paste(out[[n]]$notes, collapse = " | "), "\n")
  auditSame(paste(lane_id, "refused then corrected vs numbered"), fresh, out$da)
  # a project made from the emptied folder by an earlier version
  old <- kit247Lane(lane_id, "design", function(api, probe) {
    o <- list()
    made <- function() { testthat::local_mocked_bindings(omicsDesignSaveRefusal = function(...) NULL, omicsMissingNumberRefusal = function(...) NULL, .package = "MultiScholaR")
      r <- auditTry(api, probe, auditFolder(probe, function(d) plain(d, NA))); auditPipeline(missingRouteAgain(api), probe, inputs, last = "da"); r }
    o$made <- made()$notes; o$missing <- all(is.na(as.data.frame(probe$bus("design_matrix"))$replicates))
    press <- function(tab, id) { probe$clear_notes(); h <- probe$head(); api$set(stats::setNames(list(tab), probe$tabs)); kit247Click(api, id); probe$flush(); paste(c(identical(h, probe$head()), probe$notes()), collapse = " | ") }
    o$load <- press("da", "differential_expression-load_filtered_session")
    if (identical(lane_id, "prot_dia")) { o$filter <- press("qc", "quality_control-peptide_qc-replicate_filter-apply_replicate_filter"); o$impute <- press("qc", "quality_control-peptide_qc-imputation-apply_imputation") }
    o$norm <- press("normalization", "normalization-run_normalization")
    if (identical(lane_id, "prot_dia_limpa")) o$ruv <- press("normalization", "normalization-apply_ruv_covariates")
    o$da_press <- press("da", "differential_expression-run_da_analysis")
    design <- guiEntryReadDesign(api); design$sample <- e2e_match_available_values(design$sample, api$choices("design_matrix-builder-selected_runs"))
    api$set(stats::setNames(list("design"), probe$tabs))
    for (group in unique(design$group)) { api$set(stats::setNames(list(design$sample[design$group == group], group, "", "", 11L), paste0("design_matrix-builder-", c("selected_runs", "factor1_select", "factor2_select", "factor3_select", "replicate_start")))); kit247Click(api, "design_matrix-builder-assign_metadata") }
    o$save <- press("design", "design_matrix-builder-save_results"); kit247Confirm(api, probe$lane); probe$flush(); o$save2 <- probe$notes()
    auditPipeline(missingRouteAgain(api), probe, inputs, last = "da"); o$da <- missingRouteResults(probe); o })
  for (n in setdiff(names(old), "da")) cat("AUD", lane_id, "older project", n, ":", paste(old[[n]], collapse = " | "), "\n")
  auditSame(paste(lane_id, "older project numbered on the page vs numbered"), fresh, old$da)
  testthat::expect_gt(length(fresh), 0L)
}

# 3: the pooled or QC way out: three runs of one group become a group of their own without numbers
auditQPooled <- function(lane_id) {
  out <- kit247Lane(lane_id, "design", function(api, probe) {
    prot <- identical(probe$lane$omic_type, "proteomics"); pre <- if (prot) "design_matrix-builder-" else "design-builder-"
    pool <- function(name, role = NULL, marks = FALSE, rename = FALSE) function(d) { at <- which(d$group == "WT"); at <- utils::tail(at, 2L)
      d$replicates <- as.integer(d$replicates); d$group[at] <- name; d$factor1[at] <- name; d$replicates[at] <- NA; d$tech_rep_group <- NULL
      if (marks) d$tech_reps <- NA else d$tech_reps <- NULL
      if (!is.null(role)) { d$sample_role <- "sample"; d$sample_role[at] <- role }; d }
    o <- list(); go <- function(tag, edit) { r <- auditTry(api, probe, auditFolder(probe, edit)); o[[paste("import", tag)]] <<- paste(c(if (r$kept) "NOT TAKEN" else "taken", r$notes), collapse = " | ") }
    save <- function(tag, button = "save_results") { probe$clear_notes(); h <- length(unlist(probe$history())); api$set(stats::setNames(list("design"), probe$tabs)); kit247Click(api, paste0(pre, button)); probe$flush()
      first <- probe$notes(); if (button == "save_results") { m <- api$modals() ; }; o[[paste("save", tag, button)]] <<- paste(first, collapse = " | ") }
    source <- probe$paths$source_dir; keep <- tempfile("keep"); dir.create(keep); file.copy(list.files(source, pattern = "[.](tab|txt|json|ini)$", full.names = TRUE), keep)
    back <- function() file.copy(list.files(keep, full.names = TRUE), source, overwrite = TRUE)
    go("Reference, no type", pool("Reference")); back()
    go("Reference, typed pooled, with the app's marks column", pool("Reference", "pooled", TRUE)); back()
    go("QC, no type, with the app's marks column", pool("QC", NULL, TRUE)); back()
    go("Reference, typed pooled, no marks column", pool("Reference", "pooled"))
    save("typed pooled"); kit247Confirm(api, probe$lane); probe$flush(); o$confirm1 <- paste(probe$notes(), collapse = " | "); back()
    go("QC, no type, no marks column", pool("QC"))
    save("QC"); save("QC, answered pooled/QC", "sample_roles_use"); kit247Confirm(api, probe$lane); probe$flush(); o$confirm2 <- paste(probe$notes(), collapse = " | ")
    d <- as.data.frame(probe$bus("design_matrix")); o$design <- paste(d$Run, d$group, d$replicates, d$sample_role, sep = "/", collapse = " ")
    # an older project with an unnumbered Reference group: what the page offers for the type
    ui <- as.character(htmltools::renderTags(if (prot) mod_prot_design_ui("design_matrix") else get(paste0("mod_", if (identical(probe$lane$omic_type, "lipidomics")) "lipid" else "metab", "_design_ui"))("design"))$html)
    o$ui <- paste("sample type on the static page:", grepl("sample[ _]?(type|role)", ui, ignore.case = TRUE)); o })
  for (n in names(out)) cat("AUD", lane_id, n, ":", out[[n]], "\n")
  testthat::expect_true(length(out) > 3L)
}

# 3: an older proteomics .rds
auditQRds <- function(lane_id) {
  lane <- guiEntryLane(lane_id); inputs <- missingRouteInputs(lane)
  fresh <- kit247Lane(lane_id, "design", function(api, probe) { auditPipeline(api, probe, inputs, last = "da")
    list(object = probe$manager()$getState("correlation_filtered"), contrasts = probe$bus("contrasts_tbl"), config = probe$bus("config_list"), da = missingRouteResults(probe)) })
  object <- fresh$object; d <- object@design_matrix; d$replicates <- NA; d$tech_rep_group <- paste(d$group, "NA", sep = "_"); object@design_matrix <- d
  data <- list(r6_current_state_name = "correlation_filtered", r6_complete_states = list(correlation_filtered = list(data = object, config = list(), description = "filtered")),
    r6_state_history = "correlation_filtered", current_s4_object = object, correlation_filtered_s4 = object, contrasts_tbl = fresh$contrasts, design_matrix = as.data.frame(d),
    config_list = fresh$config, export_timestamp = Sys.time(), normalization_method = "cyclicloess", ruv_mode = "skip", ruv_applied = FALSE, workflow_type = lane$workflow_type, use_limpa = FALSE, limpa_applied = FALSE,
    final_protein_count = nrow(object@protein_quant_table), final_sample_count = nrow(d))
  out <- kit247Lane(lane_id, "import_refusal", function(api, probe) {
    saveRDS(data, file.path(probe$paths$source_dir, "filtered_session_data_latest.rds")); o <- list()
    press <- function(tab, id) { probe$clear_notes(); h <- probe$head(); api$set(stats::setNames(list(tab), probe$tabs)); kit247Click(api, id); probe$flush(); paste(c(probe$head(), probe$notes()), collapse = " | ") }
    api$defaults(mod_prot_da_ui, "differential_expression")
    o$load <- press("da", "differential_expression-load_filtered_session"); for (b in c("confirm_load_session", "confirm_replace_session")) o[[b]] <- press("da", paste0("differential_expression-", b))
    api$set(list(`differential_expression-formula_string` = "~ 0 + group", `differential_expression-da_q_val_thresh` = 0.05, `differential_expression-treat_lfc_cutoff` = 0))
    o$da_press <- press("da", "differential_expression-run_da_analysis"); o$norm <- press("normalization", "normalization-run_normalization")
    o$save <- press("design", "design_matrix-builder-save_results")
    probe$clear_notes(); api$set(stats::setNames(list("setup"), probe$tabs)); probe$steps$import$run(api); for (b in c("reimport_confirm", "confirm_reimport")) kit247Click(api, paste0("setup_import-", b)); probe$flush(); o$import <- probe$notes()
    api$set(stats::setNames(list("design"), probe$tabs)); design <- guiEntryReadDesign(api); design$sample <- e2e_match_available_values(design$sample, api$choices("design_matrix-builder-selected_runs"))
    probe$clear_notes(); kit247DesignActions(api, design, list(c("KO", "WT")), "design_matrix-builder-", FALSE); kit247Confirm(api, probe$lane); probe$flush(); o$saved <- c(probe$head(), probe$notes())
    o$pipe <- unlist(auditPipeline(missingRouteAgain(api), probe, inputs, last = "da")[c("norm", "da")]); o$da <- missingRouteResults(probe); o })
  for (n in setdiff(names(out), "da")) cat("AUD", lane_id, "rds", n, ":", paste(out[[n]], collapse = " | "), "\n")
  auditSame(paste(lane_id, "rds way out vs fresh"), fresh$da, out$da)
  testthat::expect_gt(length(fresh$da), 0L)
}

# 4: one run without a number on DIA, a design file without a replicates column, and older column sets
auditQFilter <- function() {
  out <- kit247Lane("prot_dia", "design", function(api, probe) { o <- list()
    d0 <- NULL; r <- auditTry(api, probe, auditFolder(probe, function(d) { d0 <<- d; plain(d, replace(d$replicates, c(2L, 7L), NA)) }))
    o$import <- r$notes; o$expected <- as.data.frame(probe$bus("design_matrix"))$Run[c(2L, 7L)]
    o$steps <- unlist(auditPipeline(missingRouteAgain(api), probe, list(), last = "qc_peptide_replicate_filter")["qc_peptide_replicate_filter"]); o })
  for (n in names(out)) cat("AUD filter", n, ":", paste(out[[n]], collapse = " | "), "\n")
  testthat::expect_true(length(out) > 0L)
}
auditQNoColumn <- function(lane_id) {
  out <- kit247Lane(lane_id, "design", function(api, probe) { o <- list()
    one <- function(tag, edit) { r <- auditTry(api, probe, auditFolder(probe, edit)); o[[tag]] <<- paste(c(if (r$kept) "NOT TAKEN" else "taken", r$notes), collapse = " | ") }
    one("no replicates column", function(d) { d$replicates <- NULL; d$tech_reps <- NULL; d$tech_rep_group <- NULL; d })
    one("four old columns only", function(d) { d <- d[c("Run", "group", "factor1", "replicates")]; d$replicates <- d$replicates + 10L; d })
    one("shared real number per group", function(d) plain(d, 1L))
    one("dash in batch and factor2", function(d) { d <- plain(d, d$replicates + 20L); d$factor2 <- "-"; d$factor3 <- "N/A"; d }); o })
  for (n in names(out)) cat("AUD", lane_id, n, ":", out[[n]], "\n")
  testthat::expect_true(length(out) == 4L)
}

# an older project whose Reference group has no numbers: refused; the type set with the page's control; saved; analysed
auditQControl <- function(lane_id) {
  lane <- guiEntryLane(lane_id); inputs <- missingRouteInputs(lane); prot <- identical(lane$omic_type, "proteomics")
  pre <- if (prot) "design_matrix-builder-" else "design-builder-"
  for (marks in c(TRUE, FALSE)) {
  out <- kit247Lane(lane_id, "design", function(api, probe) { o <- list()
    made <- function() { testthat::local_mocked_bindings(omicsDesignSaveRefusal = function(...) NULL, omicsMissingNumberRefusal = function(...) NULL, .package = "MultiScholaR")
      validate <- get("validateOmicsDesignAlignment", asNamespace("MultiScholaR"))
      testthat::local_mocked_bindings(validateOmicsDesignAlignment = function(...) { a <- list(...); a$requireReplicates <- FALSE; do.call(validate, a) }, .package = "MultiScholaR")
      auditTry(api, probe, auditFolder(probe, function(d) { at <- utils::tail(which(d$group == "WT"), 2L); d$replicates <- as.integer(d$replicates); d$group[at] <- "Reference"; d$factor1[at] <- "Reference"; d$replicates[at] <- NA; d$tech_rep_group <- NULL
        if (marks) d$tech_reps <- NA else d$tech_reps <- NULL; d })) }
    o$made <- made()$notes
    show <- function(tag) { d <- as.data.frame(probe$bus("design_matrix")); o[[tag]] <<- paste(d$Run, d$group, d$replicates, d$sample_role, sep = "/", collapse = " ") }
    show("design1"); runs <- { d <- as.data.frame(probe$bus("design_matrix")); d$Run[d$group %in% "Reference"] }
    press <- function(tab, id) { probe$clear_notes(); api$set(stats::setNames(list(tab), probe$tabs)); kit247Click(api, id); probe$flush(); probe$notes() }
    norm <- function() press(if (prot) "normalization" else "norm", if (prot) "normalization-run_normalization" else "norm-run_normalization")
    o$norm_refused <- norm()
    api$set(stats::setNames(list("design"), probe$tabs)); set <- list(runs, "pooled"); names(set) <- paste0(pre, c("sample_role_runs", "sample_role_type")); api$set(set)
    o$type_said <- press("design", paste0(pre, "set_sample_role"))
    o$save_after_type <- press("design", paste0(pre, "save_results")); kit247Confirm(api, probe$lane); probe$flush(); o$confirmed <- probe$notes(); show("design2")
    o$norm_after <- norm(); o })
  for (n in names(out)) cat("AUD", lane_id, "marks column", marks, n, ":", paste(out[[n]], collapse = " | "), "\n") }
  testthat::expect_true(length(out) > 3L)
}
