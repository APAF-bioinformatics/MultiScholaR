# Audit only (audit-model-1224; never merged). Lines starting AUD are the evidence; nothing is asserted.
aud <- function(...) cat("AUD", ..., "\n", file = stderr())
audTry <- function(expr) tryCatch(expr, error = function(e) paste("<error>", gsub("[[:space:]]+", " ", conditionMessage(e))))
audEnv <- new.env(parent = globalenv())
audLoad <- function() {
  if (exists("ready", envir = audEnv)) return(invisible())
  parent.env(audEnv) <- environment(audScenario)
  for (e in parse(testthat::test_path("test-kit277-resave-carried-through.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, audEnv)
  # The lane driver with a chosen project folder (a second call on the same folder is a reopened project) and no steps.
  text <- deparse(audEnv$kit277Lane, width.cutoff = 500L)
  text <- sub("root <- normalizePath(withr::local_tempdir(pattern = paste0(\"k277-\", lane_id, \"-\")))", "root <- AUDROOT", text, fixed = TRUE)
  text <- sub("prefix_steps <- standard[seq_len(match(until, ids))]", "prefix_steps <- if (is.null(until)) list() else standard[seq_len(match(until, ids))]", text, fixed = TRUE)
  text <- gsub("utils::capture.output(shiny::testServer", "utils::capture.output(type = \"output\", shiny::testServer", text, fixed = TRUE)
  stopifnot(any(grepl("AUDROOT", text)), any(grepl("is.null(until)", text, fixed = TRUE)))
  audEnv$laneText <- text
  audEnv$ready <- TRUE
}
audLane <- function(lane_id, root, until, actions) {
  audLoad()
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  env <- new.env(parent = audEnv); env$AUDROOT <- normalizePath(root)
  fn <- eval(parse(text = audEnv$laneText), env)
  tryCatch(fn(lane_id, until, function(api, probe) tryCatch(actions(audApi(api), probe), error = function(e) {
    aud(lane_id, "SCENARIO ERROR", conditionMessage(e)); aud("  calls", paste(utils::head(vapply(sys.calls(), function(x) substr(deparse(x)[1L], 1, 80), ""), 0), collapse = " < ")) })),
    error = function(e) aud(lane_id, "LANE ERROR", conditionMessage(e)))
}
# A press always raises its counter.
audApi <- function(api) {
  raw <- api$set
  buttons <- "(-|^)(apply_[a-z_]+|run_[a-z_]+|save_results|save_workflow_args|finalize_qc|detect_duplicates|resolve_duplicates|export_session|export_filtered_session|load_filtered_session|copy_to_publication|generate_report|add_factor|assign_metadata|assign_batch|add_contrast|process_import|process_data|confirm_import|confirm_design_resave|acknowledge_qvalue_warning|skip_correlation_filter)$"
  api$set <- function(values) {
    for (id in names(values)) if (grepl(buttons, id)) {
      now <- suppressWarnings(as.integer(api$input(id))); values[[id]] <- if (length(now) == 1L && !is.na(now)) now + 1L else 1L
    }
    raw(values)
  }
  api$press <- function(id) api$set(stats::setNames(list(1L), id))
  api
}
audProt <- function(lane) identical(lane$omic_type, "proteomics")
audP <- function(lane) if (audProt(lane)) "design_matrix-builder-" else "design-builder-"
audDaDefaults <- function(api, lane) if (audProt(lane)) api$defaults(mod_prot_da_ui, "differential_expression") else
  api$defaults(get(paste0("mod_", if (lane$omic_type == "lipidomics") "lipid" else "metab", "_da_ui")), "de")
audBatches <- function(n) list(`3` = c("1", "2", "10", "1", "10", "10"), `4` = c("1", "2", "10", "1", "2", "10", "10", "1"),
  `5` = c("1", "2", "10", "1", "2", "2", "10", "10", "1", "10"))[[as.character(n)]]
# Save (or save again) the design; `batches` in the order of design.tsv (WT, KO).
audDesign <- function(api, lane, batches, formula, assign = TRUE, contrast = TRUE) {
  b <- function(x) paste0(audP(lane), x)
  design <- guiEntryReadDesign(api)
  if (audProt(lane)) design$sample <- e2e_match_available_values(design$sample, api$choices("design_matrix-builder-selected_runs"))
  api$set(stats::setNames(list("design"), api$tabs))
  if (assign) for (group in unique(design$group)) {
    api$set(stats::setNames(list(group), b("new_factor"))); api$press(b("add_factor"))
    api$set(stats::setNames(list(design$sample[design$group == group], group, "", "", 1L),
      b(c("selected_runs", "factor1_select", "factor2_select", "factor3_select", "replicate_start"))))
    api$press(b("assign_metadata"))
  }
  if (!is.null(batches)) for (value in unique(batches)) {
    api$set(stats::setNames(list(design$sample[batches == value], value), b(c("selected_runs", "batch_value")))); api$press(b("assign_batch"))
  }
  if (contrast) { api$set(stats::setNames(list("KO", "WT"), b(c("contrast_group1", "contrast_group2")))); api$press(b("add_contrast")) }
  if (!is.null(formula)) api$set(stats::setNames(list(formula), b("formula_string")))
  api$press(b("save_results"))
}
audConfirm <- function(api, lane) api$press(if (audProt(lane)) "design_matrix-confirm_design_resave" else "design-confirm_design_resave")
audSteps <- function(api, probe, ids = NULL, setup = NULL) {
  all <- names(probe$steps)
  if (is.null(ids)) ids <- all[(match("design", all) + 1L):(match("da", all) - 1L)]
  ids <- ids[!grepl(if (isTRUE(getOption("aud.noexport"))) "refusal|da_load|export" else "refusal|da_load", ids)]
  for (id in ids) {
    step <- probe$steps[[id]]
    api$set(stats::setNames(list(step$tab), probe$tabs))
    if (id == "norm" && !is.null(setup)) {
      inner <- api; inner$set <- function(values) { if (any(grepl("run_normalization$", names(values)))) api$set(setup); api$set(values) }
      step$run(inner)
    } else step$run(api)
    probe$flush()
  }
  invisible(ids)
}
audIni <- function(probe) audTry({ x <- readLines(file.path(probe$paths$source_dir, "config.ini")); paste(trimws(sub("^[^=]*=", "", grep("^\\s*formula_string", x, value = TRUE))), collapse = " | ") })
audTab <- function(api, lane) api$set(stats::setNames(list(audEnv$kit277DaTab(lane)), api$tabs))
audState <- function(api, probe, label) {
  lane <- probe$lane; probe$flush()
  box <- audTry(audEnv$kit277Box(api, lane))
  aud(lane$lane_id, "|", label, "| box:", box, "| design box:", audTry(api$input(paste0(audP(lane), "formula_string"))),
    "| bus:", audTry(audEnv$kit277BusFormula(probe)), "| config.ini:", audIni(probe), "| fitted:", audTry(audEnv$kit277DaFormula(probe$manager())), "| head:", audTry(probe$head()))
  invisible(box)
}
audNotes <- function(probe, label) { n <- probe$notes(); aud(probe$lane$lane_id, "|", label, "| notes:", substr(gsub("[[:space:]]+", " ", paste(n, collapse = " || ")), 1L, 1100L)); probe$clear_notes() }
audRunDa <- function(api, probe, formula = NULL) {
  lane <- probe$lane; audTab(api, lane)
  if (!is.null(formula)) api$set(stats::setNames(list(formula), audEnv$kit277BoxId(lane)))
  probe$clear_notes(); before <- length(api$modals())
  api$press(if (audProt(lane)) "differential_expression-run_da_analysis" else "de-run_da_analysis")
  if (audProt(lane) && length(api$modals()) > before) api$press("differential_expression-acknowledge_qvalue_warning")
  probe$flush()
}
# The state the test ran on, as an object, and its results through the package's reader; the reference fit is limma's or
# limpa's own on a model matrix built here from text labels.
audObject <- function(probe) withWorkflowStateScope(probe$manager(), function() probe$manager()$getState())
audResultsFile <- function(probe) {
  f <- list.files(probe$paths$base_dir, pattern = "[.](tsv|csv|tab)$", recursive = TRUE, full.names = TRUE)
  keep <- vapply(f, function(x) any(grepl("raw_pvalue|P[.]Value", readLines(x, n = 1L, warn = FALSE))), logical(1))
  f <- f[keep]; f[order(file.mtime(f), decreasing = TRUE)]
}
audReference <- function(probe, formula, numeric = FALSE, contrast = "groupKO-groupWT", labels = NULL, extra = NULL) {
  object <- audObject(probe); design <- as.data.frame(object@design_matrix)
  if (!is.null(extra)) design <- extra(design)
  if (is.null(labels)) labels <- intersect(names(design), c("group", "factor1", "factor2", "factor3", "batch", "tech_rep_group", "replicates", "replicate", "donor", "PatientID", "Block_No", "Batch", "batch_id", "patient_number", "donors", "mice"))
  for (l in intersect(labels, names(design))) design[[l]] <- if (numeric && l == "batch") as.numeric(as.character(design[[l]])) else factor(as.character(design[[l]]))
  rownames(design) <- design[[object@sample_id]]
  w <- grep("^W[0-9]+$", names(design), value = TRUE)
  x <- stats::model.matrix(stats::as.formula(paste(c(formula, w), collapse = " + ")), design)
  tables <- if (methods::is(object, "ProteinQuantitativeData")) list(protein = object@protein_quant_table) else if (methods::is(object, "LipidomicsAssayData")) object@lipid_data else object@metabolite_data
  id <- if (methods::is(object, "ProteinQuantitativeData")) object@protein_id_column else if (methods::is(object, "LipidomicsAssayData")) object@lipid_id_column else object@metabolite_id_column
  lapply(tables, function(t) {
    t <- as.data.frame(t); runs <- intersect(rownames(x), names(t)); m <- as.matrix(t[, runs]); rownames(m) <- as.character(t[[id]])
    model <- x[runs, , drop = FALSE]
    limpa <- object@args$limpa_dpc_quant_results$quantified_elist
    fit <- if (!is.null(limpa) && identical(probe$lane$lane_id, "prot_dia_limpa")) { keep <- intersect(rownames(limpa$E), rownames(m)); limpa::dpcDE(limpa[keep, runs], model, plot = FALSE) } else
      limma::lmFit(if (!is.null(object@args$ruv_uncorrected_quant)) object@args$ruv_uncorrected_quant[, runs] else m, model)
    fit <- suppressWarnings(limma::contrasts.fit(fit, { cm <- matrix(0, ncol(model), 1L, dimnames = list(colnames(model), contrast)); s <- strsplit(contrast, "-", fixed = TRUE)[[1L]]; cm[s[1L], 1L] <- 1; cm[s[2L], 1L] <- -1; cm }))
    fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
    list(columns = colnames(model), rank_df = nrow(model) - qr(model)$rank, p = fit$p.value[, 1L], fc = fit$coefficients[, 1L], df = fit$df.residual)
  })
}
audTables <- function(probe) {
  f <- grep("/da_|long|DA_|/da/", audResultsFile(probe), value = TRUE)
  out <- list()
  for (x in f) { t <- tryCatch(as.data.frame(vroom::vroom(x, show_col_types = FALSE, .name_repair = "minimal")), error = function(e) NULL); if (!is.null(t) && nrow(t)) out[[sub(paste0(probe$paths$base_dir, "/"), "", x, fixed = TRUE)]] <- t }
  out
}
audFit <- function(probe, label, formula, ...) {
  lane <- probe$lane$lane_id
  audTry2 <- function(e) tryCatch(e, error = function(err) { aud(lane, "|", label, "| FIT CHECK ERROR", gsub("\\s+", " ", conditionMessage(err))); NULL })
  tables <- audTry2(audTables(probe)); if (!length(tables)) return(aud(lane, "|", label, "| no result table on disk"))
  ref <- audTry2(audReference(probe, formula, ...)); num <- audTry2(suppressWarnings(audReference(probe, formula, numeric = TRUE)))
  none <- audTry2(audReference(probe, "~ 0 + group"))
  if (is.null(ref)) return(invisible())
  for (file in utils::head(names(tables), 4L)) for (assay in names(ref)) {
    t <- tables[[file]]; if ("assay" %in% names(t)) t <- t[as.character(t$assay) == assay, ]
    fc <- intersect(c("logFC", "log2FC"), names(t))[1L]; p <- intersect(c("raw_pvalue", "P.Value"), names(t))[1L]
    id <- names(t)[which.max(vapply(t, function(z) sum(as.character(z) %in% names(ref[[assay]]$p)), 0))]
    if (is.na(fc) || is.na(p)) next
    d <- function(r) { if (is.null(r)) return("n/a"); i <- match(as.character(t[[id]]), names(r[[assay]]$p)); sprintf("dFC %.2g dP %.2g", max(abs(t[[fc]] - r[[assay]]$fc[i]), na.rm = TRUE), max(abs(t[[p]] - r[[assay]]$p[i]), na.rm = TRUE)) }
    dq <- { rp <- ref[[assay]]$p; i <- match(as.character(t[[id]]), names(rp)); bh <- stats::p.adjust(rp, "BH"); qv <- tryCatch(qvalue::qvalue(rp)$qvalues, error = function(e) rep(NA_real_, length(rp))); cb <- intersect(c("fdr_value_bh_adjustment", "fdr_value_bh", "adj.P.Val"), names(t))[1L]; cq <- intersect(c("fdr_qvalue", "q.value"), names(t))[1L]; m <- function(a, b) suppressWarnings(max(abs(a - b), na.rm = TRUE)); paste("dBH", if (!is.na(cb)) signif(m(t[[cb]], bh[i]), 2), "dq", if (!is.na(cq)) paste(signif(m(t[[cq]], qv[i]), 2), "(to BH", signif(m(t[[cq]], bh[i]), 2), ")")) }
    aud(lane, "|", label, "|", file, assay, "rows", nrow(t), "NA p", sum(is.na(t[[p]])), "| as asked:", d(ref), dq, "| batch numeric:", d(num), "| no batch:", d(none), "| own df", ref[[assay]]$rank_df, "cols", paste(ref[[assay]]$columns, collapse = ","))
  }
}
audRecords <- function(api, probe, label) {
  lane <- probe$lane; pre <- if (audProt(lane)) "session_summary" else "summary"
  api$set(stats::setNames(list(pre), api$tabs))
  api$set(stats::setNames(list(lane$lane_id, "audit"), paste0(pre, c("-experiment_label", "-description"))))
  probe$clear_notes()
  for (b in c("-save_workflow_args", "-copy_to_publication", "-generate_report")) audTry(api$press(paste0(pre, b)))
  audNotes(probe, paste(label, "summary"))
  src <- probe$paths$source_dir
  study <- audTry(readLines(file.path(src, "study_parameters.txt"), warn = FALSE))
  aud(lane$lane_id, "|", label, "| study_parameters:", paste(unique(trimws(grep("~ *0", study, value = TRUE))), collapse = " ; "))
  rec <- audTry({ r <- jsonlite::read_json(file.path(src, "analysis_record.json"))$analyses$differential_abundance
    f <- Filter(function(e) identical(e$name, "formula"), r$parameters)[[1L]]$value; paste(unlist(f$value), "df", substr(jsonlite::toJSON(r$model$da_residual_df, auto_unbox = TRUE), 1, 330)) })
  aud(lane$lane_id, "|", label, "| analysis_record:", rec, "| config.ini:", audIni(probe))
  docx <- list.files(probe$paths$base_dir, pattern = "_report_.*[.](docx|html)$", recursive = TRUE, full.names = TRUE)
  nt <- audTry(substr(jsonlite::toJSON(jsonlite::read_json(file.path(src, "analysis_record.json"))$analyses$differential_abundance$model[c("not_estimable")], auto_unbox = TRUE), 1, 500)); aud(lane$lane_id, "|", label, "| record not_estimable:", nt)
  for (x in docx) { txt <- audTry({ if (grepl("docx$", x)) { u <- tempfile(); utils::unzip(x, files = "word/document.xml", exdir = u); y <- paste(readLines(file.path(u, "word/document.xml"), warn = FALSE), collapse = "") } else y <- paste(readLines(x, warn = FALSE), collapse = " ")
    y <- strsplit(y, "</w:p>|</p>|</tr>")[[1L]]; y <- gsub("<[^>]+>", " ", y); grep("~ *0|not tested:|used as|left out", y, value = TRUE) })
    full <- gsub("\\s+", " ", paste(txt, collapse = " ")); for (z in unique(regmatches(full, gregexpr("'[^']{1,40}' (is used as|holds numbers)[^.]*[.]|[^.]{0,160}not tested[^.]*[.]|Differential abundance [^.]{0,600}[.]|The residual degrees of freedom could not.{0,200}", full, perl = TRUE))[[1L]])) aud(lane$lane_id, "|", label, "| REPORT SENTENCE:", z)
    aud(lane$lane_id, "|", label, "| report", basename(x), ":", substr(paste(gsub("\\s+", " ", txt), collapse = " ; "), 1, 1500)) }
}
audFolder <- function(probe, edit = identity, formula = NULL, name = "saved") {
  target <- tempfile(paste0("aud-", name, "-")); dir.create(target); src <- probe$paths$source_dir
  file.copy(file.path(src, list.files(src, pattern = "^(design_matrix|data_cln.*|contrast_strings|assay_manifest|column_mapping|manifest|config)\\.(tab|txt|json|ini)$")), target)
  d <- utils::read.delim(file.path(target, "design_matrix.tab"), colClasses = "character", check.names = FALSE)
  utils::write.table(edit(d), file.path(target, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
  if (!is.null(formula)) { x <- readLines(file.path(target, "config.ini")); x[grep("^\\s*formula_string", x)] <- paste("formula_string =", formula); writeLines(x, file.path(target, "config.ini")) }
  target
}
audImport <- function(api, lane, folder) audEnv$kit277Import(api, lane, folder)
audFiles <- function(probe) { f <- list.files(probe$paths$base_dir, recursive = TRUE, full.names = TRUE); f <- f[!grepl("[.]multischolar|[.]workflow|duckdb|qs2|[.]log$", f)]; tools::md5sum(f) }

audScenario <- function(lane_id, part) {
  base <- file.path(tempdir(), paste0("aud-", lane_id, "-", part)); keep <- new.env()
  F1 <- "~ 0 + group + batch"; F0 <- "~ 0 + group"
  start <- function(api, probe) audDaDefaults(api, probe$lane)
  n <- c(prot_dia = 4, prot_dia_limpa = 4, prot_tmt = 5, prot_lfq = 5, prot_lfq_fragpipe = 5, lipid_canonical = 3, metab_lc = 3)[[lane_id]]
  B <- audBatches(n)
  if (part == "routes") {
    audLane(lane_id, base, "import", function(api, probe) {
      lane <- probe$lane; start(api, probe); probe$clear_notes()
      audDesign(api, lane, B, F1); audNotes(probe, "1 design saved"); keep$folder <- audFolder(probe)
      audSteps(api, probe); audNotes(probe, "1 steps"); audState(api, probe, "1 typed, before DA")
      if (lane_id == "prot_lfq") aud("inproc runner:", is.null(workflowSessionApplication(api$session)))
      audRunDa(api, probe); audNotes(probe, "1 DA"); audState(api, probe, "1 typed, after DA"); audFit(probe, "1 typed", F1); audRecords(api, probe, "1 typed")
      # edited on the analysis page
      audRunDa(api, probe, F0); audNotes(probe, "2 edited DA"); audState(api, probe, "2 edited to group only, after DA"); audFit(probe, "2 edited", F0); audRecords(api, probe, "2 edited")
      api$set(stats::setNames(list("design"), api$tabs)); audState(api, probe, "2b tab left and reopened")
      # undo: the normalisation run again
      ids <- names(probe$steps); audSteps(api, probe, ids[match("norm", ids):(match("da", ids) - 1L)]); audState(api, probe, "3 normalisation run again (last edit: group only)")
      audRunDa(api, probe); audNotes(probe, "3 DA"); audState(api, probe, "3 after DA"); audFit(probe, "3 after undo", F0)
      # design saved again: formula only, then (no DA between) a changed batch and the other formula
      audDesign(api, lane, NULL, F1, assign = FALSE, contrast = FALSE); audConfirm(api, lane); audNotes(probe, "4 formula-only save"); audState(api, probe, "4 formula-only save of group + batch")
      B2 <- B; B2[1:2] <- B[2:1]
      audDesign(api, lane, B2, F0, assign = FALSE, contrast = FALSE); audConfirm(api, lane); audNotes(probe, "5 changed design"); audState(api, probe, "5 changed batches, formula group only saved")
      audSteps(api, probe); audState(api, probe, "5 before DA (last saved: group only)"); audRunDa(api, probe); audNotes(probe, "5 DA"); audState(api, probe, "5 after DA"); audFit(probe, "5", F0)
      # second import after a formula-only save
      audDesign(api, lane, NULL, F1, assign = FALSE, contrast = FALSE); audConfirm(api, lane); audNotes(probe, "6 formula-only save"); audState(api, probe, "6 formula-only save of group + batch")
      other <- audFolder(probe, function(d) { d$batch[1:3] <- d$batch[c(3, 1, 2)]; d }, F0, "other"); audImport(api, lane, other); audConfirm(api, lane); audNotes(probe, "6 import"); audState(api, probe, "6 folder with group only imported")
      audSteps(api, probe); audState(api, probe, "6 before DA (folder: group only)"); audRunDa(api, probe); audNotes(probe, "6 DA"); audState(api, probe, "6 after DA"); audFit(probe, "6", F0)
      # the raw data imported again, then the design saved
      probe$steps[["import"]]$run(api); audNotes(probe, "7 raw data imported again"); audState(api, probe, "7 raw data imported again")
    })
    if (is.null(keep$folder)) return(invisible())
    audLane(lane_id, paste0(base, "-new"), NULL, function(api, probe) {
      lane <- probe$lane; start(api, probe); probe$clear_notes(); audImport(api, lane, keep$folder); audNotes(probe, "8 folder in a new project"); audState(api, probe, "8 folder in a new project")
      audSteps(api, probe, setdiff(names(probe$steps)[(match("design", names(probe$steps)) + 1L):(match("da", names(probe$steps)) - 1L)], "")); audNotes(probe, "8 steps"); audState(api, probe, "8 before DA")
      audRunDa(api, probe); audNotes(probe, "8 DA"); audState(api, probe, "8 after DA"); audFit(probe, "8 folder", F1); audRecords(api, probe, "8 folder")
    })
  }
  if (part == "reopen") {
    audLane(lane_id, base, "import", function(api, probe) { lane <- probe$lane; start(api, probe); audDesign(api, lane, B, F1); audSteps(api, probe); audRunDa(api, probe); audState(api, probe, "A session exported, DA run") ; audFit(probe, "A", F1) })
    open <- function(label, then = NULL, want) audLane(lane_id, base, NULL, function(api, probe) {
      lane <- probe$lane; start(api, probe); probe$clear_notes(); audTab(api, lane)
      api$press(if (audProt(lane)) "differential_expression-load_filtered_session" else "de-load_filtered_session"); audNotes(probe, paste(label, "load"))
      audState(api, probe, paste(label, "loaded")); if (!is.null(then)) then(api, probe)
      audRunDa(api, probe); audNotes(probe, paste(label, "DA")); audState(api, probe, paste(label, "after DA")); audFit(probe, label, want); audRecords(api, probe, label)
      api$set(stats::setNames(list("design"), api$tabs)); audState(api, probe, paste(label, "tab left and reopened"))
    })
    open("B reopened", NULL, F1)
    open("C reopened, edited to group only", function(api, probe) api$set(stats::setNames(list(F0), audEnv$kit277BoxId(probe$lane))), F0)
    open("D reopened after that edit", NULL, F0)
  }
  if (part == "labels") {
    withr::local_options(aud.noexport = startsWith(lane_id, "prot"))
    odd <- c("01", "1.0", "1e3", "TRUE", "day 1", "batch10")
    audLane(lane_id, base, "import", function(api, probe) { lane <- probe$lane; start(api, probe); audDesign(api, lane, B, F1); keep$folder <- audFolder(probe) ; aud(lane_id, "| design columns:", paste(names(utils::read.delim(file.path(keep$folder, "design_matrix.tab"))), collapse = ",")) })
    probe <- list(paths = list(source_dir = keep$folder))
      run <- function(label, edit, formula, extra = NULL, contrast = "groupKO-groupWT", contrasts_file = NULL, labels = NULL, files = NULL) {
        folder <- audFolder(probe, edit, formula, "lab"); if (!is.null(contrasts_file)) writeLines(contrasts_file, file.path(folder, "contrast_strings.tab")); if (!is.null(files)) files(folder)
        audLane(lane_id, paste0(base, "-", gsub("[^a-z]", "", label)), NULL, function(api, probe) {
          lane <- probe$lane; start(api, probe); probe$clear_notes(); audImport(api, lane, folder); audNotes(probe, paste(label, "import"))
          audSteps(api, probe); audNotes(probe, paste(label, "steps")); d <- audTry(as.data.frame(audObject(probe)@design_matrix))
          if (is.data.frame(d)) for (col in setdiff(names(d), "Run")) aud(lane_id, "|", label, "| column", col, class(d[[col]])[1L], paste(utils::head(unique(d[[col]]), 6), collapse = " / "))
          aud(lane_id, "|", label, "| planned lines:", audTry(paste(daPlannedColumnUseLines(d, formula), collapse = " || "))); before <- audFiles(probe); audRunDa(api, probe); audNotes(probe, paste(label, "DA")); audState(api, probe, label); after <- audFiles(probe)
          aud(lane_id, "|", label, "| files changed by the run:", sum(!names(after) %in% names(before)) + sum(before[intersect(names(before), names(after))] != after[intersect(names(before), names(after))]), paste(utils::head(basename(setdiff(names(after), names(before))), 5), collapse = ","))
          audPage(probe, label); if (label %in% c("three groups partial", "donor number", "log age", "assay short")) audRecords(api, probe, label)
          audFit(probe, label, formula, contrast = contrast, labels = labels); if (label %in% c("donor number", "numeric age", "replicates term", "confounded full", "three groups partial")) audDirect(probe, label, formula)
          t <- audTables(probe); if (length(t)) aud(lane_id, "|", label, "| result columns:", substr(paste(names(t[[1L]]), collapse = ", "), 1, 700))
        })
      }
      three <- function(d) { d$group <- as.character(d$group); d$group[ave(seq_len(nrow(d)), d$group, FUN = function(i) seq_along(i) > ceiling(length(i) * 2 / 3)) == 1] <- "ZZ"; d$factor1 <- d$group; d$batch <- ifelse(d$group == "ZZ", "2", "1"); d$replicates <- ave(seq_len(nrow(d)), d$group, FUN = seq_along); d }
      age <- function(d) { d$age <- c(31, 45, 52, 38, 60, 41, 33, 47, 55, 36)[seq_len(nrow(d))]; d }; plate <- function(d) { d$plate <- rep(c(1, 2, 5), 4)[seq_len(nrow(d))]; d }
      run("replicates term", function(d) d, "~ 0 + group + replicates")
      run("numeric age", age, "~ 0 + group + age")
      run("donor number", function(d) { d$donor <- d$replicates; d }, "~ 0 + group + donor")
      run("patient id capitals", function(d) { d$PatientID <- 100 + as.integer(d$replicates); d }, "~ 0 + group + PatientID")
      run("block with age", function(d) { d <- age(d); d$Block_No <- rep(c(1, 2), length.out = nrow(d)); d }, "~ 0 + group + Block_No + age")
      run("plate slope", plate, "~ 0 + group + plate")
      run("plate factor", plate, "~ 0 + group + factor(plate)")
      run("log age", age, "~ 0 + group + log2(age)")
      run("confounded full", function(d) { d$batch <- ifelse(d$group == "KO", "1", "2"); d }, F1)
      run("three groups partial", three, F1, contrasts_file = c("groupKO-groupWT", "groupZZ-groupWT"))
      run("bad column", function(d) d, "~ 0 + group + nosuch")
      run("broken formula", function(d) d, "~ 0 + group +")
      run("empty formula", function(d) d, "")
      if (!startsWith(lane_id, "prot")) run("assay short", function(d) { g <- unique(d$group); d$batch <- ""; d$batch[d$group == g[1]] <- c("1", "1", "2"); d$batch[d$group == g[2]] <- c("2", "3", "3"); keep$drop <- d$Run[d$group == g[1]][3]; d }, F1,
        files = function(folder) { f <- list.files(folder, pattern = "^data_cln", full.names = TRUE); aud(lane_id, "| data files", paste(basename(f), collapse = ",")); x <- utils::read.delim(f[1], check.names = FALSE); aud(lane_id, "| dropped", keep$drop, "from", basename(f[1]), keep$drop %in% names(x)); if (keep$drop %in% names(x)) utils::write.table(x[names(x) != keep$drop], f[1], sep = "\t", row.names = FALSE, quote = FALSE) })
  }
  if (part == "names") {
    withr::local_options(aud.noexport = startsWith(lane_id, "prot"))
    audLane(lane_id, base, "import", function(api, probe) { lane <- probe$lane; start(api, probe); audDesign(api, lane, B, F1); keep$folder <- audFolder(probe) })
    probe <- list(paths = list(source_dir = keep$folder))
    cols <- function(d) { d$replicates <- ave(seq_len(nrow(d)), d$group, FUN = seq_along); r <- as.integer(d$replicates); k <- seq_len(nrow(d))
      d$Batch <- r; d$batch_id <- r; d$patient_number <- r; d$mice <- r; d$replicate <- r; d$rep <- r; d$plate <- rep(c(1, 2, 5), 4)[k]; d$age <- c(31, 45, 52, 38, 60, 41, 33, 47, 55, 36)[k]; d$Donor <- paste0("d", r); d[["Patient age"]] <- d$age; d }
    cases <- c(tdonor = "Donor", rep = "rep", plate = "plate", age = "age", ageplate = "age + plate", Batch = "Batch", batchid = "batch_id", patno = "patient_number", mice = "mice", replicate = "replicate",
      log2 = "log2(age)", scale = "scale(age)", fplate = "factor(plate)", cut = "cut(age, 2)", over = "I(age > 40)", space = "`Patient age`")
    if (nzchar(Sys.getenv("AUD_STAGING")) || !exists("daPlannedColumnUseLines")) cases <- cases[1:5]
    for (k in names(cases)) { formula <- paste("~ 0 + group +", cases[[k]]); folder <- audFolder(probe, cols, formula, "nam")
      audLane(lane_id, paste0(base, "-", k), NULL, function(api, probe) { lane <- probe$lane; start(api, probe); probe$clear_notes(); audImport(api, lane, folder); audNotes(probe, paste(k, "import"))
        audSteps(api, probe); probe$clear_notes(); d <- audTry(as.data.frame(audObject(probe)@design_matrix)); aud(lane_id, "|", k, "| planned lines:", audTry(paste(daPlannedColumnUseLines(d, formula), collapse = " || ")))
        audRunDa(api, probe, formula); audNotes(probe, paste(k, "DA")); audPage(probe, k); audFit(probe, k, formula, labels = c("group", "factor1", "factor2", "factor3", "batch", "replicates", "Batch", "batch_id", "patient_number", "mice", "replicate", "Donor")) }) }
    audit_dump_hashes()
  }
  if (part == "insession") audLane(lane_id, base, "import", function(api, probe) { lane <- probe$lane; start(api, probe); audDesign(api, lane, B, F1); audSteps(api, probe); audState(api, probe, "I1 normalised with group + batch")
    audDesign(api, lane, NULL, F0, assign = FALSE, contrast = FALSE); audConfirm(api, lane); audNotes(probe, "I2 formula-only save"); audState(api, probe, "I2 group only saved")
    ids <- names(probe$steps); audSteps(api, probe, ids[match("norm", ids):(match("da", ids) - 1L)]); audNotes(probe, "I3 normalised again"); audState(api, probe, "I3 before the load")
    audTab(api, lane); api$press("differential_expression-load_filtered_session"); audNotes(probe, "I4 load"); audState(api, probe, "I4 loaded"); audRunDa(api, probe); audNotes(probe, "I5 DA"); audState(api, probe, "I5 after DA"); audFit(probe, "I5", F0) })
  if (part == "bad") audLane(lane_id, base, "import", function(api, probe) {
    lane <- probe$lane; start(api, probe); audDesign(api, lane, B, F1); audSteps(api, probe); audRunDa(api, probe); audState(api, probe, "good run")
    for (f in c("~ 0 + group + nosuch", "~ 0 + group +", "hello", "", "~ group + batch", "group ~ batch")) {
      before <- audFiles(probe); audRunDa(api, probe, f); audNotes(probe, paste0("bad on analysis page [", f, "]")); audState(api, probe, paste0("bad [", f, "]")); after <- audFiles(probe)
      same <- intersect(names(before), names(after)); ch <- c(setdiff(names(after), names(before)), setdiff(names(before), names(after)), same[before[same] != after[same]])
      aud(lane_id, "| bad [", f, "] files changed:", length(ch), paste(utils::head(basename(ch), 6), collapse = ","))
      audRunDa(api, probe, F1)
    }
    for (f in c("~ 0 + group + nosuch", "~ 0 + group +", "")) {
      before <- audFiles(probe); audDesign(api, lane, NULL, f, assign = FALSE, contrast = FALSE); audConfirm(api, lane); audNotes(probe, paste0("bad saved on Design [", f, "]")); audState(api, probe, paste0("bad design [", f, "]")); after <- audFiles(probe)
      same <- intersect(names(before), names(after)); ch <- c(setdiff(names(after), names(before)), same[before[same] != after[same]]); aud(lane_id, "| bad design [", f, "] files changed:", paste(utils::head(basename(ch), 6), collapse = ","))
    }
    for (f in c("~ 0 + group + nosuch", "~ 0 + group +", "hello", "")) {
      folder <- audFolder(probe, identity, f, "badf"); before <- audFiles(probe); audImport(api, lane, folder); audNotes(probe, paste0("bad folder [", f, "] asked")); audConfirm(api, lane); audNotes(probe, paste0("bad folder [", f, "]")); audState(api, probe, paste0("bad folder [", f, "]")); after <- audFiles(probe)
      same <- intersect(names(before), names(after)); ch <- c(setdiff(names(after), names(before)), same[before[same] != after[same]]); aud(lane_id, "| bad folder [", f, "] files changed:", paste(utils::head(basename(ch), 6), collapse = ","))
    }
    audRunDa(api, probe); audNotes(probe, "after the bad folders DA"); audState(api, probe, "after the bad folders DA"); audFit(probe, "after the bad folders", F1)
  })
  if (part == "ruv") {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    for (mode in c("batch_in_model", "groups_all_features_batch")) { pre <- if (startsWith(lane_id, "prot")) "normalization-" else "norm-"
      setup <- stats::setNames(list(mode, "user", 1L), paste0(pre, c("ruv_design", "ruv_k_rule", "ruv_k_user")))
      audLane(lane_id, paste0(base, "-", mode), "import", function(api, probe) {
      options(MultiScholaR.ruv_design_panel = TRUE); lane <- probe$lane; start(api, probe); audDesign(api, lane, B, F1); keep[[mode]] <- audFolder(probe)
      audSteps(api, probe, setup = setup); audNotes(probe, paste(mode, "steps")); audRunDa(api, probe); audNotes(probe, paste(mode, "DA")); audState(api, probe, mode)
      aud(lane_id, "|", mode, "| RUV args:", audTry(substr(jsonlite::toJSON(audObject(probe)@args$ruvCovariates[c("ruv_design", "k", "ruv_batch_column", "ruv_batch_levels")], auto_unbox = TRUE), 1, 300))); audFit(probe, mode, F1)
      t1 <- audTables(probe); keep$t <- lapply(t1, function(t) t[vapply(t, is.numeric, NA)]) })
      if (!is.null(keep[[mode]])) audLane(lane_id, paste0(base, "-", mode, "-folder"), NULL, function(api, probe) { options(MultiScholaR.ruv_design_panel = TRUE); start(api, probe); audImport(api, probe$lane, keep[[mode]]); audSteps(api, probe, setup = setup); audRunDa(api, probe); audNotes(probe, paste(mode, "folder DA")); audState(api, probe, paste(mode, "folder"))
        t2 <- lapply(audTables(probe), function(t) t[vapply(t, is.numeric, NA)]); aud(lane_id, "|", mode, "| folder tables equal the typed ones:", paste(vapply(intersect(names(keep$t), names(t2)), function(k) isTRUE(all.equal(keep$t[[k]], t2[[k]], tolerance = 1e-12)), NA), collapse = ",")) })
    }
  }
  if (part == "wdf") {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE); pre <- if (startsWith(lane_id, "prot")) "normalization-" else "norm-"
    for (k in 2 * n - c(4L, 3L)) { setup <- stats::setNames(list("groups_all_features", "user", k), paste0(pre, c("ruv_design", "ruv_k_rule", "ruv_k_user"))); label <- paste("columns", 4 + k, "samples", 2 * n)
      audLane(lane_id, paste0(base, "-", k), "import", function(api, probe) { options(MultiScholaR.ruv_design_panel = TRUE); start(api, probe); audDesign(api, probe$lane, B, F1); audSteps(api, probe, setup = setup); audNotes(probe, paste(label, "steps"))
        aud(lane_id, "|", label, "| RUV args:", audTry(substr(jsonlite::toJSON(audObject(probe)@args$ruvCovariates[c("ruv_design", "k")], auto_unbox = TRUE), 1, 200)), audTry(substr(jsonlite::toJSON(lapply(audObject(probe)@args$ruvFactors, function(f) c(f$status, ncol(f$W))), auto_unbox = TRUE), 1, 200)))
        audRunDa(api, probe); audNotes(probe, paste(label, "DA")); audPage(probe, label); t <- audTables(probe)
        for (f in utils::head(names(t), 3)) aud(lane_id, "|", label, "| table", f, "rows", nrow(t[[f]]), "NA p", sum(is.na(t[[f]]$raw_pvalue)), "NA fc", sum(is.na(t[[f]][[intersect(c("logFC", "log2FC"), names(t[[f]]))[1]]]))) }) }
  }
  if (part == "same") { pre <- if (startsWith(lane_id, "prot")) "normalization-" else "norm-"
    cases <- list(textF1 = list(paste0("b", B), F1, NULL), numF0 = list(B, F0, NULL),
      textModel = list(paste0("b", B), F1, "batch_in_model"), textFeatures = list(paste0("b", B), F1, "groups_all_features_batch"),
      numModel = list(B, F1, "batch_in_model"), numFeatures = list(B, F1, "groups_all_features_batch"))
    if (nzchar(Sys.getenv("AUD_RUV_ONLY"))) cases <- cases[3:6]
    for (k in names(cases)) { x <- cases[[k]]; withr::local_options(MultiScholaR.ruv_design_panel = !is.null(x[[3]]))
      setup <- if (!is.null(x[[3]])) stats::setNames(list(x[[3]], "user", 1L), paste0(pre, c("ruv_design", "ruv_k_rule", "ruv_k_user")))
      audLane(lane_id, paste0(base, "-", k), "import", function(api, probe) { options(MultiScholaR.ruv_design_panel = !is.null(x[[3]])); start(api, probe); audDesign(api, probe$lane, x[[1]], x[[2]]); audSteps(api, probe, setup = setup); audNotes(probe, paste(k, "steps")); audRunDa(api, probe, x[[2]]); audNotes(probe, paste(k, "DA")); audFit(probe, k, x[[2]]) }) }
    audit_dump_hashes()
  }
  testthat::succeed()
}

audPage <- function(probe, label) aud(probe$lane$lane_id, "|", label, "| analysis page lines:", audTry(gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(as.character(omicDaResidualDfTags(probe$manager(), probe$lane$omic_type)), collapse = " ")))))

# A script's own call of runTestsContrasts on the tested matrices, against the app's tables.
audDirect <- function(probe, label, formula) audTry({
  lane <- probe$lane$lane_id; object <- audObject(probe); design <- as.data.frame(object@design_matrix); rownames(design) <- design[[object@sample_id]]
  prot <- methods::is(object, "ProteinQuantitativeData"); lip <- methods::is(object, "LipidomicsAssayData")
  data <- if (prot) list(protein = object@protein_quant_table) else if (lip) object@lipid_data else object@metabolite_data
  id <- if (prot) object@protein_id_column else if (lip) object@lipid_id_column else object@metabolite_id_column
  tables <- audTables(probe)
  for (assay in names(data)) { t <- as.data.frame(data[[assay]]); runs <- intersect(rownames(design), names(t)); m <- as.matrix(t[, runs]); rownames(m) <- as.character(t[[id]]); said <- character()
    contrasts <- if (label == "three groups partial") c("groupKO-groupWT", "groupZZ-groupWT") else "groupKO-groupWT"
    out <- withCallingHandlers(suppressMessages(tryCatch(runTestsContrasts(m, contrasts, design[runs, ], formula, eBayes_trend = TRUE, eBayes_robust = TRUE), error = function(e) paste("<error>", conditionMessage(e)))), warning = function(w) { said <<- c(said, conditionMessage(w)); invokeRestart("muffleWarning") })
    aud(lane, "|", label, "| script", assay, "| warnings:", paste(unique(said), collapse = " || ")); if (is.character(out)) { aud(lane, "|", label, "| script", out); next }
    for (k in seq_along(out$results)) { r <- as.data.frame(out$results[[k]]); r$.id <- if (id %in% names(r)) r[[id]] else rownames(r)
      for (f in utils::head(names(tables), 3)) { a <- tables[[f]]; if ("assay" %in% names(a)) a <- a[a$assay == assay, ]; key <- names(a)[which.max(vapply(a, function(z) sum(as.character(z) %in% r$.id), 0))]; i <- match(as.character(a[[key]]), r$.id); fc <- intersect(c("logFC", "log2FC"), names(a))[1]
        aud(lane, "|", label, "| script", assay, contrasts[k], "vs", f, "dFC", signif(suppressWarnings(max(abs(a[[fc]] - r$logFC[i]), na.rm = TRUE)), 2), "dP", signif(suppressWarnings(max(abs(a$raw_pvalue - r$raw_pvalue[i]), na.rm = TRUE)), 2), "NA fc in script", sum(is.na(r$logFC)), "of", nrow(r)) } } }
})
