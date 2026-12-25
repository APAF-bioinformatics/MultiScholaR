# Independent audit of the quality-control and normalisation lane (test tooling only, throwaway branch). Synthetic data only.
feature <- omic %in% c("lipidomics", "metabolomics")
trx <- omic == "transcriptomics"
prefix <- switch(omic, proteomics = "prot", lipidomics = "lipid", metabolomics = "metab", "trx")
qcset <- function() id("qc", switch(omic, lipidomics = "lipid_qc_tabs", metabolomics = "metab_qc_tabs", "trx_qc_tabs"))
has <- function(what) grepl(what, argument, fixed = TRUE)

# ---- synthetic tables written over the lane's fixture, in the runner's own checkout only -----------------------------
fixture_table <- function(kind, assay, n = 40L) {
  set.seed(100L + assay)
  samples <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")
  load <- c(1, 1.3, 0.8, 1.1, 0.7, 1.25)
  real <- t(vapply(seq_len(n), function(i) {
    mean <- 2^stats::runif(1, 11, 17); effect <- if (i %% 4L == 0L) 3 else 1
    mean * load * c(1, 1, 1, effect, effect, effect) * 2^stats::rnorm(6, 0, 0.12)
  }, numeric(6)))
  if (has("noisy")) real[, 6L] <- real[, 6L] * 2^stats::rnorm(n, 0, 1.4)        # one poor sample: KO_3
  names_real <- sprintf("%s_%02d", if (assay == 1L) "Feat_P" else "Feat_N", seq_len(n))
  names_real[[3L]] <- if (assay == 1L) "Ceramide_d18" else "Alanine_like"      # a real compound that ends like a label
  names_real[[4L]] <- "Sphinganine_ISTDlike"                                    # contains the pattern in its middle
  ann <- rep(c("Lipid A", "Lipid B", "Sugar", "Acid"), length.out = n)
  ann[c(7L, 8L)] <- ""                                                         # not annotated
  standards <- if (assay == 1L || kind == "both") 3L else 0L
  if (standards) {
    s <- t(vapply(seq_len(standards), function(i) c(20000, 30000, 26000)[[i]] * load * 2^stats::rnorm(6, 0, 0.03), numeric(6)))
    if (kind %in% c("anno", "noanno")) s[2L, 5L] <- NA
    real <- rbind(real, s)
    names_real <- c(names_real, c("ITSD_one", "ITSD_two", "ITSD_three")[seq_len(standards)])
    ann <- c(ann, rep("ISTD", standards))
  }
  real <- round(real); colnames(real) <- samples
  list(name = names_real, ann = ann, values = as.data.frame(real))
}
write_fixture <- function(kind) {
  root <- file.path("tests", "testdata", "e2e", lane$fixture_dir)
  for (assay in 1:2) {
    t <- fixture_table(kind, assay)
    n <- length(t$name)
    table <- if (omic == "lipidomics") data.frame(LipidName = t$name, LipidClass = t$ann, FattyAcid = "16:0", IonType = "[M+H]+",
      BaseRt = round(seq(1, 20, length.out = n), 2), CalcMz = round(seq(300, 900, length.out = n), 3), Grade = "A", t$values, check.names = FALSE) else
      data.frame(Feature.Name = t$name, Annotation = t$ann, Retention.Time = round(seq(1, 20, length.out = n), 2), t$values, check.names = FALSE)
    if (omic == "metabolomics" && !kind %in% c("anno", "both")) table$Annotation <- NULL
    utils::write.table(table, file.path(root, if (assay == 1L) lane$seed_file else lane$assay2_file), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    file.copy(file.path(root, if (assay == 1L) lane$seed_file else lane$assay2_file), file.path(out, paste0("input-assay", assay, ".tsv")), overwrite = TRUE)
  }
  base_upload <- h$e2e_upload_lane_inputs
  assign("e2e_upload_lane_inputs", function(driver, lane) {
    base_upload(driver, lane)
    put <- function(name, value) h$e2e_set_input_and_idle(driver, h$e2e_input_id(omic, "import", name), value)
    if (omic == "metabolomics" && kind %in% c("anno", "both")) put("annotation_col_custom", "Annotation")
    # with an annotation column: the pattern of the standards' annotation; without: the lane's name pattern
    if (kind %in% c("anno", "both")) put("is_pattern", "ISTD|ITSD")
    if (kind == "noanno") put("is_pattern", "^ITSD|_d[0-9]+$|ISTD")
    writeLines(as.character(driver$get_js("document.body.innerText")), file.path(out, "page-import.txt"))
  }, envir = h)
}
# RNA: repeated gene identifiers, so that the duplicate warning is seen
repeat_genes <- function() {
  path <- file.path("tests", "testdata", "e2e", lane$fixture_dir, lane$seed_file)
  lines <- readLines(path)
  cells <- strsplit(lines[2:6], "\t", fixed = TRUE)
  writeLines(c(lines, vapply(cells, paste, "", collapse = "\t")), path)
}

# ---- reading a page --------------------------------------------------------------------------------------------------
pages <- 0L
page <- function(x, label, picture = TRUE) {
  pages <<- pages + 1L
  value <- js(x, "(function(){var t=Array.from(document.querySelectorAll('.tab-pane.active,.tab-content')).length;return document.body.innerText;})()")
  writeLines(as.character(value %||% ""), file.path(out, sprintf("page-%02d-%s.txt", pages, label)), useBytes = TRUE)
  if (picture) shot(x, sprintf("p%02d-%s", pages, label), label)
}
anchors <- function(x, tabset) strsplit(js(x, sprintf("(function(){var t=document.getElementById(%s);return t?Array.from(t.querySelectorAll('a')).map(function(a){return a.getAttribute('data-value');}).join('|'):'';})()", q(tabset))) %||% "", "|", fixed = TRUE)[[1L]]
go_back <- function(x) {
  js(x, "(function(){var b=Array.from(document.querySelectorAll('.modal button')).filter(function(b){return b.checkVisibility()&&/Go back/.test(b.innerText);})[0];if(b){b.click();}return !!b;})()")
  settle(x, 60)
}
value_of <- function(x, input) js(x, sprintf("(function(){var e=document.querySelector('input[name=\"'+%s+'\"]:checked')||document.getElementById(%s);return e?(e.type==='checkbox'?String(e.checked):e.value):null;})()", q(input), q(input)))
norm_state <- function(x, label) note(paste("NORM INPUTS", label), lapply(c(design = "ruv_design", k = "ruv_k_rule", itsd = "apply_itsd", method = "norm_method", mode = "ruv_mode"), function(name) value_of(x, id("norm", name))))
status <- function(x, label) note(paste("QC STATUS", label), js(x, "Array.from(document.querySelectorAll('[id$=qc_step_status]')).map(function(e){return e.innerText.replace(/\\s+/g,' ');}).join(' || ')"))
fold <- function(x, open = TRUE) { js(x, sprintf("(function(){document.querySelectorAll('details.ruv-design-fold').forEach(function(d){d.open=%s;});return true;})()", if (open) "true" else "false")); settle(x, 30) }
now <- function(x, label) note(paste("RUV NOW", label), list(line = text_of(x, id("norm", "ruv_design_now")), radio = value_of(x, id("norm", "ruv_design")),
  disabled = js(x, sprintf("Array.from(document.querySelectorAll('input[name=\"'+%s+'\"]')).map(function(e){return e.value+(e.disabled?' (off)':'');}).join(' | ')", q(id("norm", "ruv_design"))))))

# a real person's typing: the number box beside a slider, then at once the button
type_then_press <- function(x, slider, value, button, wait_ms, label) {
  js(x, listener)
  got <- js(x, sprintf("(function(){var n=document.querySelector('input.slider-number[data-slider=\"'+%s+'\"]');if(!n){return 'no box';}n.focus();n.value=%s;n.dispatchEvent(new Event('change',{bubbles:true}));setTimeout(function(){document.getElementById(%s).click();},%d);return 'box '+n.value;})()", q(slider), q(as.character(value)), q(button), wait_ms))
  Sys.sleep(2); settle(x, 300)
  note(paste("TYPED", label), list(typed = value, wait_ms = wait_ms, got = got, box = js(x, sprintf("document.querySelector('input.slider-number[data-slider=\"'+%s+'\"]').value", q(slider))),
    server = tryCatch(x$driver$get_value(input = slider), error = function(e) conditionMessage(e)),
    messages = js(x, "JSON.stringify(window.__ve.n.slice(-4))")))
}

run_norm <- function(x, label, how = "skip") {
  go(x, tabs$norm); norm_state(x, label); now(x, paste(label, "before"))
  press(x, id("norm", "run_normalization"), paste(label, "run"), 900)
  if (isTRUE(js(x, sprintf("!!document.getElementById(%s)", q(id("norm", "run_without_standards")))))) {
    page(x, paste0(label, "-question"))
    before <- probe(x, paste0(label, "-question"))
    go_back(x)
    after <- probe(x, paste0(label, "-went-back"))
    note(paste(label, "go back left all as it was"), identical(history(before), history(after)))
    press(x, id("norm", "run_normalization"), paste(label, "run again"), 900)
    press(x, id("norm", "run_without_standards"), paste(label, "Run anyway"), 900)
  }
  now(x, paste(label, "after"))
  probe(x, paste0(label, "-run"))
  if (!trx) correlation(x, how, label)
}
norm_pages <- function(x, label) {
  go(x, tabs$norm)
  fold(x, FALSE); page(x, paste0(label, "-norm-closed"))
  fold(x, TRUE); page(x, paste0(label, "-norm-open"))
  for (name in anchors(x, id("norm", "norm_qc_tabs"))) { tab(x, id("norm", "norm_qc_tabs"), name); settle(x, 90, 3000); page(x, paste0(label, "-norm-", gsub("[^A-Za-z]+", "", name))) }
  fold(x, FALSE)
}
to_end <- function(x, label, report = TRUE) {
  if (limpa) step(paste(label, "covariates"), covariates(x, label))
  if (!trx) step(paste(label, "export"), export(x, label))
  step(paste(label, "da"), analyse(x, label))
  step(paste(label, "summary"), { summarise(x, label, report); page(x, paste0(label, "-summary")) })
}
finalise <- function(x, label) {
  qc_tab(x, "", "Finalize QC")
  press(x, id("qc", "s4_finalize-finalize_qc"), paste(label, "Finalize QC"), 300)
  if (isTRUE(js(x, sprintf("!!document.getElementById(%s)", q(id("qc", "s4_finalize-finalize_without_filter")))))) press(x, id("qc", "s4_finalize-finalize_without_filter"), paste(label, "Finish anyway"), 300)
  status(x, label); page(x, paste0(label, "-finalised")); probe(x, paste0(label, "-finalised"))
}
undo_filter <- function(x, label) {
  page_name <- if (trx) "Expression Filter" else "Intensity Filter"
  qc_tab(x, "", page_name)
  undo_until(x, id("qc", if (trx) "filter-revert_filter" else "intensity-revert_filter"), if (trx) "trx_expression_filtered" else paste0(prefix, "_intensity_filtered"), label, 8L)
  status(x, label)
}
apply_filter <- function(x, label) {
  qc_tab(x, "", if (trx) "Expression Filter" else "Intensity Filter")
  if (feature) set(x, id("qc", "intensity-intensity_cutoff_percentile"), 5)
  press(x, id("qc", if (trx) "filter-apply_filter" else "intensity-apply_filter"), paste(label, "filter"), 600)
  page(x, paste0(label, "-filter")); probe(x, paste0(label, "-filter"))
}
pick_design <- function(x, design) { go(x, tabs$norm); fold(x, TRUE); set(x, id("norm", "ruv_design"), design); now(x, paste("chose", design)) }

# ---- the cases -------------------------------------------------------------------------------------------------------
feature_app <- function(x) {
  go(x, tabs$qc); status(x, "start")
  note("QC tabs", anchors(x, qcset()))
  for (name in anchors(x, qcset())) { qc_tab(x, "", name); page(x, paste0("qc-", gsub("[^A-Za-z]+", "", name))) }
  if (feature) step("internal standards tab", {
    qc_tab(x, "", "Internal Standards")
    press(x, id("qc", "itsd-analyze_is"), "Analyze Internal Standards", 300); page(x, "itsd-tab")
    note("itsd tab", list(text_of(x, id("qc", "itsd-is_results")), text_of(x, id("qc", "itsd-is_summary"))))
  })
  step("question at the end", {
    qc_tab(x, "", "Finalize QC"); before <- probe(x, "before-finalise")
    press(x, id("qc", "s4_finalize-finalize_qc"), "Finalize QC, nothing applied", 300); page(x, "finalise-question")
    go_back(x); after <- probe(x, "finalise-went-back")
    note("finalise: go back left all as it was", identical(history(before), history(after)))
    press(x, id("qc", "s4_finalize-finalize_qc"), "Finalize QC pressed again", 300); go_back(x)
  })
  if (trx) step("duplicates", {
    qc_tab(x, "", "Duplicate Genes"); note("dup page", visible_alerts(x))
    button <- js(x, "(function(){var b=Array.from(document.querySelectorAll('.tab-pane.active button')).filter(function(e){return e.checkVisibility()&&/uplicat/.test(e.innerText)&&!/Revert/.test(e.innerText);});return b.map(function(e){return e.id;}).join('|');})()")
    note("dup buttons", button)
    for (b in strsplit(button, "|", fixed = TRUE)[[1L]]) press(x, b, paste("duplicates", b), 300)
    page(x, "duplicates-after"); probe(x, "duplicates-after")
  })
  step("filter", apply_filter(x, "first"))
  step("finalise", finalise(x, "first"))
  step("normalise", { run_norm(x, "first"); norm_pages(x, "first") })
  step("rest", to_end(x, "first"))
  step("repeat, all equal", { run_norm(x, "repeat"); analyse(x, "repeat") })
  if (feature) {
    step("a filter that drops samples, twice", {
      for (label in c("drop1", "drop2")) {
        run_norm(x, label)
        tab(x, id("norm", "norm_qc_tabs"), "Correlation Filtering")
        set(x, id("norm", "min_pearson_correlation_threshold"), if (has("noisy")) 0.9 else 1)
        press(x, id("norm", "apply_correlation_filter"), paste(label, "correlation at 1"), 600); probe(x, paste0(label, "-dropped")); page(x, paste0(label, "-dropped"))
        analyse(x, label); export(x, label)
      }
    })
    step("another method and back", {
      go(x, tabs$norm); was <- value_of(x, id("norm", "norm_method"))
      set(x, id("norm", "norm_method"), if (identical(was, "quantile")) "cyclicloess" else "quantile"); run_norm(x, "othermethod"); analyse(x, "othermethod")
      go(x, tabs$norm); set(x, id("norm", "norm_method"), was); run_norm(x, "methodback"); analyse(x, "methodback")
    })
  }
  step("filter undone, finished without", { undo_filter(x, "undone"); finalise(x, "nofilter"); run_norm(x, "nofilter"); norm_pages(x, "nofilter"); to_end(x, "nofilter") })
  step("one sample removed", {
    undo_filter(x, "undone2"); qc_tab(x, "", "Sample Quality")
    if (isTRUE(js(x, sprintf("!!document.getElementById(%s)", q(id("qc", "samples-check_samples")))))) {
      press(x, id("qc", "samples-check_samples"), "Check Samples", 600); page(x, "samples-checked")
      samples <- js(x, sprintf("Object.keys(document.getElementById(%s).selectize.options).join('|')", q(id("qc", "samples-samples_to_remove"))))
      js(x, sprintf("(function(){document.getElementById(%s).selectize.setValue([%s]);return true;})()", q(id("qc", "samples-samples_to_remove")), q(strsplit(samples, "|", fixed = TRUE)[[1L]][[1L]]))); settle(x)
      press(x, id("qc", "samples-remove_samples"), "one sample removed", 600); probe(x, "one-removed")
    }
    apply_filter(x, "second"); finalise(x, "second"); run_norm(x, "onelesssample"); to_end(x, "onelesssample")
  })
}

prot_app <- function(x) {
  dia <- lane$workflow_type == "DIA"
  go(x, tabs$qc); status(x, "start")
  for (group in c(if (dia) "peptide", "protein")) {
    tab(x, id("qc", if (dia) "qc_tabs_lfq" else "qc_tabs_tmt"), if (group == "peptide") "Peptide QC" else "Protein QC")
    for (name in anchors(x, id("qc", sprintf("%s_qc-%s_filter_tabs", group, group)))) { qc_tab(x, group, name); page(x, paste0("qc-", gsub("[^A-Za-z]+", "", name)), FALSE) }
  }
  rollup <- id("qc", "peptide_qc-rollup-apply_rollup")
  if (dia) step("rollup before the Q-value filter", {
    qc_tab(x, "peptide", "Precursor Rollup")
    before <- probe(x, "before-rollup")
    press(x, rollup, "rollup, no Q-value filter", 300); page(x, "qvalue-question"); go_back(x)
    after <- probe(x, "rollup-went-back"); note("rollup: go back left all as it was", identical(history(before), history(after)))
  })
  step("qc", stages$qc(x)); status(x, "qc done"); probe(x, "qc"); page(x, "qc-done")
  step("normalise", { run_norm(x, "first"); norm_pages(x, "first") })
  step("rest", to_end(x, "first"))
  step("repeat, all equal", { run_norm(x, "repeat"); if (limpa) covariates(x, "repeat"); analyse(x, "repeat") })
  step("other method and back", if (!limpa) {
    go(x, tabs$norm); was <- value_of(x, id("norm", "norm_method"))
    set(x, id("norm", "norm_method"), if (identical(was, "none")) "cyclicloess" else "none"); page(x, "method-changed"); run_norm(x, "othermethod"); analyse(x, "othermethod")
    to_end(x, "othermethod")
    go(x, tabs$norm); set(x, id("norm", "norm_method"), was); run_norm(x, "methodback"); analyse(x, "methodback")
  })
  step("last filter undone", {
    go(x, tabs$qc)
    if (limpa) { qc_tab(x, "protein", "Peptide Count Filter"); undo_until(x, id("qc", "protein_qc-peptide_count-revert_peptide_count"), "peptide_count_filtered", "undo-last", 8L) }
    else { qc_tab(x, "protein", "Protein Replicate Filter"); undo_until(x, id("qc", "protein_qc-replicate_filter-revert_protein_replicate_filter"), "protein_replicate_filtered", "undo-last", 8L) }
    status(x, "last filter undone"); run_norm(x, "lastundone"); to_end(x, "lastundone")
  })
}

# DIA: on without the Q-value filter, then the filter after all
skip_qvalue <- function(x) {
  rollup <- id("qc", "peptide_qc-rollup-apply_rollup")
  qc_tab(x, "peptide", "Precursor Rollup"); before <- probe(x, "start")
  press(x, rollup, "rollup", 300); page(x, "question")
  confirm <- js(x, "(function(){var b=Array.from(document.querySelectorAll('.modal button')).filter(function(b){return b.checkVisibility()&&/Go on without/.test(b.innerText);})[0];return b?b.id:null;})()")
  press(x, confirm, "Go on without it", 600); probe(x, "went-on"); status(x, "went on"); page(x, "went-on")
  if (has("late")) {
    qc_tab(x, "peptide", "Q-Value Filter"); page(x, "qvalue-tab-late")
    press(x, id("qc", "peptide_qc-qvalue_filter-apply_qvalue_filter"), "Q-value filter after all", 600); page(x, "qvalue-late"); probe(x, "qvalue-late"); status(x, "late")
    note("alerts after the late filter", visible_alerts(x))
    qc_tab(x, "peptide", "Precursor Rollup")
    undo(x, id("qc", "peptide_qc-rollup-revert_rollup"), "undo rollup"); probe(x, "rollup-undone")
    qc_tab(x, "peptide", "Q-Value Filter")
    press(x, id("qc", "peptide_qc-qvalue_filter-apply_qvalue_filter"), "Q-value filter after Undo", 600); probe(x, "qvalue-after-undo"); page(x, "qvalue-after-undo")
  } else {
    qc_tab(x, "peptide", "Precursor Rollup")
    apply_all <- if (limpa) list(c("peptide", "Log2 Matrix", "peptide_qc-log2_matrix-apply_log2_matrix"), c("peptide", "Peptide Accession Cleanup", "")) else list()
    # every remaining step in the order of the tabs, by its own Apply button
    for (group in c("peptide", "protein")) {
      tab(x, id("qc", "qc_tabs_lfq"), if (group == "peptide") "Peptide QC" else "Protein QC")
      for (name in anchors(x, id("qc", sprintf("%s_qc-%s_filter_tabs", group, group)))) {
        if (grepl("Q-Value|Precursor", name)) next
        qc_tab(x, group, name)
        button <- js(x, sprintf("(function(){var p=document.querySelectorAll('.tab-pane.active button[id*=\"%s_qc-\"][id*=\"-apply_\"]');var b=Array.from(p).filter(function(e){return e.checkVisibility();})[0];return b?b.id:null;})()", group))
        if (!is.character(button)) { note("no button", name); next }
        press(x, button, paste("step", name), 900)
        again <- js(x, "(function(){var b=Array.from(document.querySelectorAll('.modal button')).filter(function(b){return b.checkVisibility()&&/Go on without/.test(b.innerText);})[0];return b?b.id:null;})()")
        if (is.character(again) && nzchar(again)) press(x, again, paste("asked again at", name), 900)
      }
    }
    status(x, "all"); page(x, "all-steps"); probe(x, "all-steps")
    run_norm(x, "first"); to_end(x, "first")
  }
}

# saved tables by hash, base against head: the shipped choice, then an RUV approach
hashes <- function(x) {
  step("qc", { if (omic == "proteomics" || trx) stages$qc(x) else { apply_filter(x, "hash"); finalise(x, "hash") } }); probe(x, "qc")
  if (feature) { go(x, tabs$norm); set(x, id("norm", "apply_itsd"), has("itsd")) }
  step("default", { run_norm(x, "default"); if (limpa) covariates(x, "default"); analyse(x, "default"); summarise(x, "default", FALSE) })
  design <- if (limpa) "none" else "groups_all_features"
  step("ruv", { pick_design(x, design); run_norm(x, "ruv", "apply"); if (limpa) covariates(x, "ruv"); analyse(x, "ruv"); summarise(x, "ruv", FALSE) })
  if (!trx && !limpa) step("method", { pick_design(x, "none"); set(x, id("norm", "norm_method"), "quantile"); run_norm(x, "quantile"); analyse(x, "quantile") })
}

# the number box beside the sliders
typed <- function(x) {
  if (feature) {
    slider <- id("qc", "intensity-intensity_cutoff_percentile"); button <- id("qc", "intensity-apply_filter"); qc_tab(x, "", "Intensity Filter")
    n <- 0L
    for (wait in c(0L, 80L, 200L, 600L)) { n <- n + 1L; value <- c(30, 40, 20, 35)[[n]]
      type_then_press(x, slider, value, button, wait, paste("intensity", wait)); note(paste("filter text", wait), visible_alerts(x)); page(x, paste0("typed-", wait)); probe(x, paste0("typed-", wait))
      undo(x, id("qc", "intensity-revert_filter"), "undo") }
    for (bad in c("250", "-3", "12.5", "", "abc")) type_then_press(x, slider, bad, id("qc", "intensity-revert_filter"), 5000L, paste("odd value", bad))
  }
}
# the same with real key and mouse events of the browser: click in the box, type, click the button (90 ms press)
mouse <- function(b, at, count = 1L, hold = 0.09) {
  b$Input$dispatchMouseEvent(type = "mouseMoved", x = at[[1L]], y = at[[2L]])
  b$Input$dispatchMouseEvent(type = "mousePressed", x = at[[1L]], y = at[[2L]], button = "left", clickCount = count)
  Sys.sleep(hold)
  b$Input$dispatchMouseEvent(type = "mouseReleased", x = at[[1L]], y = at[[2L]], button = "left", clickCount = count)
}
by_hand <- function(x) {
  slider <- id("qc", "intensity-intensity_cutoff_percentile"); button <- id("qc", "intensity-apply_filter"); qc_tab(x, "", "Intensity Filter")
  b <- x$driver$get_chromote_session()
  box <- sprintf("document.querySelector('input.slider-number[data-slider=\"'+%s+'\"]')", q(slider)); press_it <- sprintf("document.getElementById(%s)", q(button))
  for (way in c("click at once", "Tab, two seconds, click")) {
    value <- if (way == "click at once") "30" else "40"
    js(x, sprintf("(function(){var e=%s;e.scrollIntoView({block:'center'});return true;})()", press_it)); Sys.sleep(1)
    spot <- function(find) as.numeric(strsplit(js(x, sprintf("(function(){var r=%s.getBoundingClientRect();return (r.left+r.width/2)+'|'+(r.top+r.height/2);})()", find)), "|", fixed = TRUE)[[1L]])
    at <- spot(box); to <- spot(press_it); note(paste("places", way), list(at, to, js(x, "window.innerWidth+'x'+window.innerHeight")))
    mouse(b, at); js(x, sprintf("(function(){%s.select();return true;})()", box)); b$Input$insertText(text = value); Sys.sleep(0.6)
    seen <- js(x, sprintf("%s.value", box))
    if (way != "click at once") { js(x, sprintf("(function(){%s.blur();return true;})()", box)); Sys.sleep(2) }
    mouse(b, to); Sys.sleep(3); settle(x, 300)
    note(paste("BY HAND", way), list(typed = value, box_before = seen, box_after = js(x, sprintf("%s.value", box)), server_after = tryCatch(x$driver$get_value(input = slider), error = function(e) conditionMessage(e))))
    page(x, paste0("hand-", gsub("[^a-z]+", "", way))); probe(x, paste("hand", gsub("[^a-z]+", "", way)))
    undo(x, id("qc", "intensity-revert_filter"), "undo")
  }
}
# RUV: another approach chosen, section closed, run; an unavailable approach pressed; design changed after a choice
ruv_shown <- function(x) {
  step("qc", stages$qc(x)); probe(x, "qc")
  go(x, tabs$norm); norm_pages(x, "shown")
  for (design in c("groups_all_features", "technical_replicates", "supplied_controls")) step(paste("choose", design), {
    pick_design(x, design); settle(x, 30, 3000); now(x, paste("settled", design)); fold(x, FALSE); page(x, paste0("closed-", design))
    press(x, id("norm", "run_normalization"), paste("run with", design), 900); now(x, paste("ran", design)); probe(x, paste0("ran-", design)); page(x, paste0("ran-", design))
  })
  if (limpa) step("choice changed between run and covariates", {
    pick_design(x, "groups_all_features"); press(x, id("norm", "run_normalization"), "run", 900); pick_design(x, "none"); fold(x, FALSE)
    correlation(x, "skip", "changed"); covariates(x, "changed"); page(x, "changed"); analyse(x, "changed")
  })
}

# ---- the re-audit of the follow-up branch ----------------------------------------------------------------------------
# the installed app's worker route (tooling of the undo lane's audit)
managed_driver <- function(case_id) {
  folder <- file.path(tempdir(), paste0("managed-", sample(1e6, 1L))); dir.create(folder)
  port <- httpuv::randomPort()
  managed$process <- callr::r_bg(function(folder, port, probe_file, probe_dir, panel) {
    options(warn = 1, multischolar.test_mode = TRUE, shiny.testmode = TRUE, multischolar.workflow_launcher = "process")
    if (!panel) options(MultiScholaR.ruv_design_panel = FALSE)
    library(MultiScholaR)
    probe <- new.env(); sys.source(probe_file, envir = probe); probe$uxveInstallProbe(probe_dir)
    MultiScholaR:::launchWorkflowApplication(folder, mode = "gui", port = port)
  }, args = list(folder = folder, port = port, probe_file = file.path(package, "tests/ux-verify-e/probe.R"), probe_dir = probe_dir, panel = panel),
    stdout = file.path(out, "managed-stdout.log"), stderr = file.path(out, "managed-stderr.log"))
  end <- Sys.time() + 180
  while (Sys.time() < end && inherits(try(suppressWarnings(readLines(sprintf("http://127.0.0.1:%d", port), n = 1L, warn = FALSE)), silent = TRUE), "try-error")) Sys.sleep(2)
  if (!managed$process$is_alive()) stop("the managed app stopped: ", paste(utils::tail(readLines(file.path(out, "managed-stderr.log")), 15), collapse = " / "))
  shinytest2::AppDriver$new(sprintf("http://127.0.0.1:%d", port), name = "managed", timeout = 120000, load_timeout = 300000, width = 1440, height = 900)
}

wire <- "(function(){if(window.__ws){return true;}window.__ws=[];var s=WebSocket.prototype.send;WebSocket.prototype.send=function(d){try{window.__ws.push(String(d));}catch(e){}return s.apply(this,arguments);};return true;})()"
boxes_seen <- function(x) { v <- js(x, "Array.from(document.querySelectorAll('input.slider-number')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.getAttribute('data-slider');}).join('|')"); if (nzchar(v)) strsplit(v, "|", fixed = TRUE)[[1L]] else character() }
# every message the browser sends is kept: the typed value has to leave before, or with, the button's press
type_and_click <- function(x, slider, button, how, fraction) {
  b <- x$driver$get_chromote_session(); js(x, wire)
  b$Emulation$setDeviceMetricsOverride(width = 1440, height = 5000, deviceScaleFactor = 1, mobile = FALSE); Sys.sleep(1); js(x, "window.scrollTo(0,0)"); Sys.sleep(0.5)
  box <- sprintf("document.querySelector('input.slider-number[data-slider=\"'+%s+'\"]')", q(slider)); target <- sprintf("document.getElementById(%s)", q(button))
  value <- js(x, sprintf("(function(){var s=document.getElementById(%s);var a=+s.getAttribute('data-min'),b=+s.getAttribute('data-max'),t=+s.getAttribute('data-step');return String(+(a+t*Math.round((b-a)*%f/t)).toFixed(4));})()", q(slider), fraction))
  spot <- function(find) as.numeric(strsplit(js(x, sprintf("(function(){var r=%s.getBoundingClientRect();return (r.left+r.width/2)+'|'+(r.top+r.height/2);})()", find)), "|", fixed = TRUE)[[1L]])
  at <- spot(box); to <- spot(target)
  hit <- function(p, find) js(x, sprintf("(function(){var e=document.elementFromPoint(%f,%f),t=%s;return !!e&&(e===t||t.contains(e));})()", p[[1L]], p[[2L]], find))
  hits <- c(hit(at, box), hit(to, target))
  mouse(b, at); js(x, sprintf("(function(){%s.select();return true;})()", box)); b$Input$insertText(text = value); Sys.sleep(0.6)
  js(x, "window.__ws.length=0")
  if (how == "Enter, then mouse") for (t in c("keyDown", "keyUp")) b$Input$dispatchKeyEvent(type = t, key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L, text = if (t == "keyDown") "\r")
  if (how == "keyboard only") { js(x, sprintf("(function(){%s.focus();return true;})()", target)); for (t in c("keyDown", "keyUp")) b$Input$dispatchKeyEvent(type = t, key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L, text = if (t == "keyDown") "\r") } else mouse(b, to)
  Sys.sleep(2)
  sent <- js(x, sprintf("(function(){var s=%s,b=%s,sa=-1,ba=-1,v=null,sb=-1;window.__ws.forEach(function(m,i){var d;try{d=JSON.parse(m).data;}catch(e){return;}if(!d){return;}Object.keys(d).forEach(function(k){var n=k.split(':')[0];if(n===s&&sa<0){sa=i;v=d[k];}if(n===b&&ba<0){ba=i;}});});return JSON.stringify({value_message:sa,value:v,button_message:ba});})()", q(slider), q(button)))
  if (is.character(sent)) sent <- tryCatch(jsonlite::fromJSON(sent), error = function(e) sent)
  settle(x, 900)
  ok <- is.list(sent) && isTRUE(sent$value_message >= 0) && isTRUE(sent$button_message >= sent$value_message) && isTRUE(abs(as.numeric(sent$value) - as.numeric(value)) < 1e-9)
  note(paste("BOX", sub(".*-", "", slider), how), list(ok = ok, typed = value, sent = sent, hits = hits, box_after = js(x, sprintf("%s.value", box)), server_after = tryCatch(x$driver$get_value(input = slider), error = function(e) conditionMessage(e))))
  try(b$Emulation$clearDeviceMetricsOverride())
}
three_ways <- function(x, slider, button, after = function() NULL) {
  ways <- c("mouse", "Enter, then mouse", "keyboard only")
  for (i in seq_along(ways)) step(paste(slider, ways[[i]]), { type_and_click(x, slider, button, ways[[i]], c(0.3, 0.45, 0.2)[[i]]); after() })
}
all_boxes <- function(x) {
  groups <- if (omic == "proteomics") c(if (lane$workflow_type == "DIA") "peptide", "protein") else ""
  go(x, tabs$qc)
  for (g in groups) {
    if (nzchar(g)) tab(x, id("qc", if (lane$workflow_type == "DIA") "qc_tabs_lfq" else "qc_tabs_tmt"), if (g == "peptide") "Peptide QC" else "Protein QC")
    for (name in anchors(x, if (nzchar(g)) id("qc", sprintf("%s_qc-%s_filter_tabs", g, g)) else qcset())) {
      qc_tab(x, g, name); found <- boxes_seen(x); note(paste("boxes on", g, name), found)
      for (s in found) three_ways(x, s, id("qc", "intensity-apply_filter"), function() { page(x, paste0("box-", sub(".*-", "", s)), FALSE); probe(x, "box"); undo(x, id("qc", "intensity-revert_filter"), "undo") })
    }
  }
  if (feature) { apply_filter(x, "boxes"); finalise(x, "boxes") } else stages$qc(x)
  go(x, tabs$norm); fold(x, TRUE); note("boxes on normalisation", boxes_seen(x))
  if (!panel) for (mode in c("automatic", "manual")) step(paste("RUV", mode), {
    set(x, id("norm", "ruv_mode"), mode); settle(x, 30); found <- boxes_seen(x); note(paste("boxes in RUV mode", mode), found)
    for (s in found) three_ways(x, s, id("norm", "run_normalization"), function() probe(x, paste0("ruv-", mode)))
  })
  if (!trx) step("correlation", {
    if (!panel) set(x, id("norm", "ruv_mode"), "skip")
    press(x, id("norm", "run_normalization"), "run", 900); tab(x, id("norm", "norm_qc_tabs"), "Correlation Filtering"); found <- boxes_seen(x); note("boxes on correlation", found)
    for (s in found) three_ways(x, s, id("norm", "apply_correlation_filter"), function() { page(x, "box-correlation", FALSE); probe(x, "box-correlation") })
  })
}
listing <- function(x) { f <- list.files(x$project_root, recursive = TRUE, full.names = TRUE); f <- f[!grepl("cache|log|\\.duckdb|store", f)]; sprintf("%s %s", tools::md5sum(f), substring(f, nchar(x$project_root) + 2L)) }
# a threshold that would remove every sample, on a head with a filter and results; then the threshold the message names
refused <- function(x) {
  step("qc", if (feature) { apply_filter(x, "refuse"); finalise(x, "refuse") } else if (isTRUE(managed$on) && lane$workflow_type == "DIA") steps_all(x, "") else stages$qc(x))
  step("run", { go(x, tabs$norm); press(x, id("norm", "run_normalization"), "run", 900) })
  ask <- function(label, threshold) {
    go(x, tabs$norm); tab(x, id("norm", "norm_qc_tabs"), "Correlation Filtering"); set(x, id("norm", "min_pearson_correlation_threshold"), threshold)
    before <- probe(x, paste0(label, "-before")); files_before <- listing(x); text_before <- text_of(x, id("norm", "correlation_filter_summary")); heading <- text_of(x, id("norm", "final_qc_heading"))
    press(x, id("norm", "apply_correlation_filter"), label, 900)
    shown <- js(x, "JSON.stringify(Array.from(document.querySelectorAll('#shiny-notification-panel .shiny-notification')).map(function(e){return e.innerText.replace(/\\s+/g,' ').trim();}))")
    shown <- tryCatch(as.character(jsonlite::fromJSON(shown)), error = function(e) shown)
    after <- probe(x, paste0(label, "-after")); files_after <- listing(x); page(x, label)
    note(paste("REFUSAL", label), list(messages_on_page = sum(grepl("would remove all", shown)), shown = shown, history_same = identical(history(before), history(after)), current_same = identical(before$current_state, after$current_state),
      da_before = before$da_status, da_after = after$da_status, files_gone_or_changed = setdiff(files_before, files_after), files_new = setdiff(files_after, files_before), text_same = identical(text_before, text_of(x, id("norm", "correlation_filter_summary"))),
      heading = c(heading, text_of(x, id("norm", "final_qc_heading")))))
    grep("would remove all", shown, value = TRUE)
  }
  step("on the run alone", said <<- ask("refused-on-run", 1))
  step("on a filtered table with results", { correlation(x, "apply", "kept"); note("heading after a filter that keeps all", text_of(x, id("norm", "final_qc_heading"))); if (limpa) covariates(x, "kept"); analyse(x, "kept"); files(x, "kept"); ask("refused-on-filtered", 1) })
  step("results after the refusal", { analyse(x, "after-refusal") })
  step("the threshold it names", {
    value <- as.numeric(sub(".*a threshold of ([0-9.]+) or lower.*", "\\1", said[[1L]])); note("named threshold", value)
    go(x, tabs$norm); tab(x, id("norm", "norm_qc_tabs"), "Correlation Filtering"); set(x, id("norm", "min_pearson_correlation_threshold"), value)
    press(x, id("norm", "apply_correlation_filter"), "named threshold", 900); probe(x, "named"); page(x, "named")
  })
}
steps_all <- function(x, skip = "Q-Value|Precursor", label = "step") {
  go(x, tabs$qc)
  for (group in c("peptide", "protein")) {
    tab(x, id("qc", "qc_tabs_lfq"), if (group == "peptide") "Peptide QC" else "Protein QC")
    for (name in anchors(x, id("qc", sprintf("%s_qc-%s_filter_tabs", group, group)))) {
      if (nzchar(skip) && grepl(skip, name)) next
      qc_tab(x, group, name)
      button <- js(x, sprintf("(function(){var p=document.querySelectorAll('.tab-pane.active button[id*=\"%s_qc-\"][id*=\"-apply_\"]');var b=Array.from(p).filter(function(e){return e.checkVisibility();})[0];return b?b.id:null;})()", group))
      if (!is.character(button)) { note("no button", name); next }
      r <- press(x, button, paste(label, name), 900)
      if (length(r$seen$modals)) { page(x, paste0("question-", gsub("[^A-Za-z]", "", name))); js(x, "(function(){var b=document.querySelector('.modal button[data-dismiss],.modal button[data-bs-dismiss]');if(b){b.click();}return true;})()"); settle(x, 30) }
    }
  }
}
late_qvalue <- function(x) {
  qv <- id("qc", "peptide_qc-qvalue_filter-apply_qvalue_filter"); rollup <- id("qc", "peptide_qc-rollup-apply_rollup")
  step("without", { qc_tab(x, "peptide", "Precursor Rollup"); press(x, rollup, "rollup", 300)
    b <- js(x, "(function(){var b=Array.from(document.querySelectorAll('.modal button')).filter(function(b){return b.checkVisibility()&&/Go on without/.test(b.innerText);})[0];return b?b.id:null;})()")
    press(x, b, "Go on without it", 600); steps_all(x); status(x, "without"); run_norm(x, "without"); to_end(x, "without") })
  step("late", { qc_tab(x, "peptide", "Q-Value Filter"); before <- probe(x, "late-before"); press(x, qv, "Q-value filter late", 900); page(x, "late"); probe(x, "late-after"); status(x, "late")
    note("late result text", js(x, "Array.from(document.querySelectorAll('.tab-pane.active pre')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.innerText;}).join(' || ')")) })
  step("stale: DA", { go(x, tabs$da); page(x, "late-da"); press(x, id("da", "run_da_analysis"), "DA on the late filter", 600); probe(x, "late-da") })
  step("stale: correlation", { go(x, tabs$norm); tab(x, id("norm", "norm_qc_tabs"), "Correlation Filtering"); press(x, id("norm", "apply_correlation_filter"), "correlation on the late filter", 600); probe(x, "late-correlation") })
  step("stale: normalisation", { go(x, tabs$norm); press(x, id("norm", "run_normalization"), "normalisation on the late filter", 900); probe(x, "late-norm"); page(x, "late-norm") })
  step("stale: summary", { export(x, "late"); summarise(x, "late", TRUE); probe(x, "late-summary") })
  step("again", { qc_tab(x, "peptide", "Precursor Rollup"); steps_all(x, "Q-Value", "again"); status(x, "again"); run_norm(x, "again"); to_end(x, "again") })
  step("limit pressed again", { qc_tab(x, "peptide", "Q-Value Filter"); press(x, qv, "Q-value filter pressed again after all", 900); page(x, "third"); probe(x, "third") })
}
nits <- function(x) {
  step("tab", { qc_tab(x, "", "Internal Standards"); press(x, id("qc", "itsd-analyze_is"), "Analyze", 300); page(x, "itsd-tab"); note("itsd tab", list(text_of(x, id("qc", "itsd-is_results")), text_of(x, id("qc", "itsd-is_summary")))) })
  step("qc", { apply_filter(x, "nits"); finalise(x, "nits") })
  step("run", { go(x, tabs$norm); set(x, id("norm", "apply_itsd"), TRUE); run_norm(x, "nits", "apply"); note("heading, filter that keeps all", text_of(x, id("norm", "final_qc_heading"))); norm_pages(x, "nits") })
  step("finish on a normalised table", { qc_tab(x, "", "Finalize QC"); note("processing history", text_of(x, id("qc", "s4_finalize-state_history"))); before <- probe(x, "finish-before"); press(x, id("qc", "s4_finalize-finalize_qc"), "Finalize QC on a normalised table", 300); page(x, "finish"); after <- probe(x, "finish-after"); note("finish changed nothing", identical(history(before), history(after))) })
  step("end", to_end(x, "nits"))
  step("skip", { correlation(x, "skip", "nits-skip"); note("heading after skip", text_of(x, id("norm", "final_qc_heading"))) })
}
nofilter <- function(x) {
  step("qc without a filter", finalise(x, "nofilter"))
  step("run", { go(x, tabs$norm); set(x, id("norm", "apply_itsd"), TRUE); press(x, id("norm", "run_normalization"), "run", 900); page(x, "nofilter-norm") })
  step("finish on a normalised table", { qc_tab(x, "", "Finalize QC"); before <- probe(x, "nf-before"); press(x, id("qc", "s4_finalize-finalize_qc"), "Finalize QC on a normalised table", 300); page(x, "nf-finish"); note("finish changed nothing", identical(history(before), history(probe(x, "nf-after")))) })
}
said <- character()

run_case <- function() {
  if (has("managed")) managed$on <- TRUE
  x <- context(paste0("aud_", gsub("[^a-z]", "_", case)))
  on.exit(stop_app(x))
  if (grepl("^(anno|noanno|both)", argument)) write_fixture(sub("-.*", "", argument))
  if (has("repeatgenes")) repeat_genes()
  if (!step("prepare", prepare(x))) return(invisible())
  switch(case,
    "audit-app" = if (omic == "proteomics") prot_app(x) else feature_app(x),
    "audit-hash" = hashes(x),
    "audit-qvalue" = step("q-value", skip_qvalue(x)),
    "audit-typed" = step("typed", typed(x)),
    "audit-boxes" = all_boxes(x), "audit-refuse" = refused(x), "audit-late" = late_qvalue(x), "audit-nits" = nits(x), "audit-nofilter" = nofilter(x),
    "audit-hand" = step("by hand", by_hand(x)),
    "audit-ruv" = ruv_shown(x),
    "audit-itsd" = {
      step("tab", { qc_tab(x, "", "Internal Standards"); press(x, id("qc", "itsd-analyze_is"), "Analyze", 300); page(x, "itsd-tab")
        note("itsd tab", list(text_of(x, id("qc", "itsd-is_results")), text_of(x, id("qc", "itsd-is_summary")))) })
      step("qc", { apply_filter(x, "itsd"); finalise(x, "itsd") })
      step("selection", { go(x, tabs$norm); tab(x, id("norm", "norm_qc_tabs"), "ITSD Selection"); page(x, "itsd-selection") })
      step("run", { set(x, id("norm", "apply_itsd"), TRUE); run_norm(x, "itsd"); norm_pages(x, "itsd") }); step("rest", to_end(x, "itsd"))
      step("none", { go(x, tabs$norm); set(x, id("norm", "norm_method"), "none"); run_norm(x, "none"); page(x, "none"); to_end(x, "none") })
      step("no itsd", { go(x, tabs$norm); set(x, id("norm", "apply_itsd"), FALSE); run_norm(x, "noitsd"); page(x, "noitsd"); analyse(x, "noitsd"); summarise(x, "noitsd", FALSE) })
    },
    stop("unknown case"))
}
