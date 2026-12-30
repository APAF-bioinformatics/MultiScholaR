# Audit: what a sample with no value for a protein becomes in Duplicate Removal, and what the later steps make of it.
# Every step is the package's own kernel, as the tabs run it. Synthetic data only.
suppressPackageStartupMessages({library(testthat); library(MultiScholaR)})
quick <- identical(commandArgs(TRUE), "quick")
source_lines <- readLines("tests/testthat/test-kit280-prot-threshold-values.R")
kit <- new.env(parent = asNamespace("MultiScholaR"))
eval(parse(text = source_lines[seq_len(grep("^# ---- T1", source_lines)[1L] - 1L)]), kit)
ns <- asNamespace("MultiScholaR")
quiet <- kit$k280Quiet
say <- function(...) cat(paste0(..., collapse = ""), "\n", sep = "")
say("tree ", system2("git", c("rev-parse", "HEAD"), stdout = TRUE))

kinds <- function(x) { x <- unlist(x, use.names = FALSE); c(value = sum(is.finite(x)), `NA` = sum(is.na(x) & !is.nan(x)), `NaN` = sum(is.nan(x)),
  `-Inf` = sum(x == -Inf, na.rm = TRUE), Inf_ = sum(x == Inf, na.rm = TRUE), zero = sum(x == 0, na.rm = TRUE)) }
show <- function(x) paste(names(x)[x > 0], x[x > 0], sep = " ", collapse = ", ")
numbers <- function(object) object@protein_quant_table[setdiff(names(object@protein_quant_table), "Protein.Ids")]

say("\n== 1. one small table: protein DUP on two rows, both missing in s2; protein ONE on one row, missing in s2")
small <- data.frame(Protein.Ids = c("DUP", "DUP", "ONE", "FULL"), s1 = c(20, 21, 22, 23), s2 = c(NA, NA, NA, 24), s3 = c(20, NA, 22, 25))
for (method in c("mean", "median", "max", "sum", "min")) {
  notes <- character()
  out <- withCallingHandlers(ns$resolveProteinDuplicateRows(small, "Protein.Ids", get(method))$table,
    warning = function(w) { notes <<- c(notes, gsub("\\s+", " ", conditionMessage(w))); invokeRestart("muffleWarning") })
  out <- as.data.frame(out)
  say(sprintf("%-6s DUP in s2: %-5s ONE in s2: %-5s warning: %s", method, out$s2[out$Protein.Ids == "DUP"], out$s2[out$Protein.Ids == "ONE"],
    if (length(notes)) substr(notes[[1L]], 1, 230) else "none"))
}

marker <- ns$workflowReplayRuleMarkers$duplicate_removal_missing
if (!is.null(marker)) withr::with_options(stats::setNames(list(marker$earlier), marker$option),
  say("trial repair, replay of an earlier record: max gives ", suppressWarnings(as.data.frame(ns$resolveProteinDuplicateRows(small, "Protein.Ids", max)$table)$s2[1L])))

build <- function(sizes, n = 400L, seed = 11L) {
  design <- kit$k280Design(sizes)
  table <- withr::with_seed(seed, {
    level <- stats::rnorm(n, 22, 2); effect <- c(rep(1.2, 40L), rep(0, n - 40L))
    x <- level + outer(effect, as.numeric(design$group == "treated")) + matrix(stats::rnorm(n * nrow(design), sd = 0.35), n)
    x[matrix(stats::runif(length(x)), n) < stats::plogis(-1.4 * (level - 19.8))] <- NA
    x
  })
  colnames(table) <- design$Run
  ids <- sprintf("P%03d", seq_len(n)); ids[n - 0:5] <- ids[1:6] # six proteins on two rows
  table[1L, 2L] <- NA; table[n, 2L] <- NA                      # P001 missing on both rows of one sample
  keep <- rowSums(!is.na(table)) > 0L
  list(object = kit$k280Object(data.frame(Protein.Ids = ids, table, check.names = FALSE)[keep, ], design), design = design)
}
kept_missing <- function(method) { fn <- get(method); function(x, na.rm = TRUE) if (all(is.na(x))) NA_real_ else fn(x, na.rm = na.rm) }

route <- function(object, method, arm, intensity = list(), order = c("intensity", "duplicates"), ruv = "skip", figures = FALSE) {
  root <- withr::local_tempdir(); manager <- kit$k280Owner(root); on.exit(ns$closeDIAStateAdapter(manager), add = TRUE)
  manager$saveState("protein_accession_cleaned", object, list(), "fixture")
  workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list()))
  head <- function() ns$getDIAStateReference(manager)
  finish <- function(value) ns$finishDIAReferenceProteinStep(workflow, value, publish = FALSE)
  out <- list()
  resolver <- if (arm == "repair") kept_missing else base::get
  quiet(ns$withDIAStateScope(manager, function() {
    for (step in order) if (step == "intensity") finish(ns$computeDIAReferenceProteinIntensityFilter(manager, head(), utils::modifyList(
      list(strict_mode = FALSE, min_reps_per_group = 2L, min_groups = 2L, proteins_intensity_cutoff_percentile = 1), intensity))) else {
      out$before <<- nrow(manager$getState(manager$current_state)@protein_quant_table)
      finish(ns$computeDIAReferenceProteinDuplicateRemoval(manager, head(), list(aggregation_method = method), aggregation_resolver = resolver))
      out$dedup <<- manager$getState("duplicates_removed")
      out$figure <<- ns$readDIAProteinProgress(manager, head())
    }
    out$pre <<- manager$getState(manager$current_state)
    ns$completeDIAProteinAction(workflow, ns$computeDIAReferenceProteinReplicateFilter(manager, head(),
      list(grouping_variable = "group", parallel_cores = 1L), variant = "rows"), publish = FALSE)
    out$filtered <<- manager$getState("protein_replicate_filtered")
    file <- file.path(root, "remove_proteins_with_only_one_rep.tsv")
    ns$writeDIADesignTable(manager, ns$readDIAStateMetadata(manager, head())$data$components$protein_quant_table, file, vroom::vroom_write)
    cells <- unlist(strsplit(readLines(file)[-1L], "\t"))
    out$export <<- c(`-Inf` = sum(cells == "-Inf"), `NaN` = sum(cells == "NaN"), `NA` = sum(cells == "NA"), Inf_ = sum(cells == "Inf"), zero = sum(cells == "0"))
    if (figures) {
      out$figures <<- lapply(stats::setNames(nm = c("pca", "rle", "density", "correlation")), function(type) {
        notes <- character()
        value <- tryCatch(withCallingHandlers({
          p <- ns$resolveProtNormQcPlotValue(out$filtered, list(color_var = "group", shape_var = NULL), type, ns$plotPca, ns$plotRle,
            ns$buildProtNormDensityPlot, ns$buildProtNormCorrelationPlot, ns$buildProtNormQcPlotProduct)
          f <- tempfile(fileext = ".png"); grDevices::png(f); print(p); grDevices::dev.off()
          list(md5 = unname(tools::md5sum(f)))
        }, warning = function(w) { notes <<- unique(c(notes, conditionMessage(w))); invokeRestart("muffleWarning") }),
          error = function(e) list(error = conditionMessage(e)))
        c(value, list(notes = notes))
      })
    }
    parameters <- list(norm_method = if (ruv == "none") "none" else "cyclicloess", ruv_mode = if (ruv == "manual") "manual" else "skip",
      auto_percentage_min = NULL, auto_percentage_max = NULL, separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL,
      ruv_percentage = if (ruv == "manual") 20 else NULL, ruv_k = if (ruv == "manual") 1 else NULL, grouping = "group")
    run <- ns$computeDIAReferenceNormalization(manager, head(), parameters)
    commit <- ns$diaNormalizationCommit(manager, parameters, run)
    if (!is.null(commit)) ns$commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
    out$normalised <<- manager$getState(manager$current_state)
    correlated <- ns$computeDIAReferenceCorrelation(manager, run$value$final, "group", 0.1)
    commit <- ns$diaCorrelationCommit(manager, correlated$final, 0.1, FALSE)
    if (!is.null(commit)) ns$commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
    contrasts <- data.frame(contrasts = "treated_vs_control", full_format = "treated_vs_control=grouptreated-groupcontrol",
      friendly_names = "treated_vs_control", stringsAsFactors = FALSE)
    da <- new.env(parent = emptyenv()); da$current_s4_object <- head(); da$contrasts_available <- contrasts$contrasts
    workflow$contrasts_tbl <- contrasts
    manifest <- ns$runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), da, workflow,
      manager$.context$experiment_paths, contrasts = contrasts, publish = FALSE)
    out$da <<- as.data.frame(ns$readDIAContrastOutput(manifest$results[[1L]], "da_proteins_long")$da_proteins_long)
  }))
  out
}

compare <- function(label, fixture, method, ..., figures = FALSE) {
  say("\n-- ", label, " | method ", method)
  runs <- lapply(c(now = "now", repair = "repair"), function(arm) tryCatch(route(fixture$object, method, arm, ..., figures = figures),
    error = function(e) list(failed = conditionMessage(e))))
  for (arm in names(runs)) if (!is.null(runs[[arm]]$failed)) say("   ", arm, " STOPPED: ", runs[[arm]]$failed)
  if (any(vapply(runs, function(r) !is.null(r$failed), logical(1)))) return(invisible(runs))
  now <- runs$now; ref <- runs$repair
  say("   table after Duplicate Removal: now ", show(kinds(numbers(now$dedup))), " | missing kept ", show(kinds(numbers(ref$dedup))))
  say("   proteins per sample in the step's figure: now ", paste(range(now$figure$proteins_per_run$n_proteins), collapse = "-"), " | missing kept ",
    paste(range(ref$figure$proteins_per_run$n_proteins), collapse = "-"))
  say("   proteins after Duplicate Removal ", nrow(now$dedup@protein_quant_table), "/", nrow(ref$dedup@protein_quant_table),
    "; going into the Replicate Filter ", nrow(now$pre@protein_quant_table), "/", nrow(ref$pre@protein_quant_table),
    "; after it ", nrow(now$filtered@protein_quant_table), "/", nrow(ref$filtered@protein_quant_table), "  (now/missing kept)")
  say("   exported remove_proteins_with_only_one_rep.tsv: now ", show(now$export), " | missing kept ", show(ref$export))
  if (figures) for (type in names(now$figures)) { a <- now$figures[[type]]; b <- ref$figures[[type]]
    say("   figure before normalisation, ", type, ": ", if (!is.null(a$error)) paste("ERROR", a$error) else if (identical(a$md5, b$md5)) "same picture" else "DIFFERENT picture",
      if (length(setdiff(a$notes, b$notes))) paste0(" | extra warnings: ", paste(substr(setdiff(a$notes, b$notes), 1, 140), collapse = " / ")),
      if (!is.null(b$error)) paste(" | missing kept ERROR", b$error)) }
  say("   after normalisation: now ", show(kinds(numbers(now$normalised))), " | missing kept ", show(kinds(numbers(ref$normalised))))
  id <- intersect(c("Protein.Ids", "uniprot_acc"), names(now$da))[[1L]]
  same <- intersect(now$da[[id]], ref$da[[id]]); a <- now$da[match(same, now$da[[id]]), ]; b <- ref$da[match(same, ref$da[[id]]), ]
  gap <- function(x, y) { d <- abs(x - y); if (all(is.na(d))) NA else max(d, na.rm = TRUE) }
  p <- intersect(c("raw_pvalue", "P.Value"), names(a))[[1L]]; q <- intersect(c("fdr_qvalue", "adj.P.Val"), names(a))[[1L]]; f <- intersect(c("log2FC", "logFC"), names(a))[[1L]]
  hits <- function(d) sum(d[[q]] < 0.05, na.rm = TRUE)
  say(sprintf("   limma: rows %d/%d; significant (q<0.05) %d/%d; proteins in both: largest change of log2 fold change %.3g, of p %.3g, of q %.3g; significance flips %d; missingness differs %d",
    nrow(now$da), nrow(ref$da), hits(now$da), hits(ref$da), gap(a[[f]], b[[f]]), gap(a[[p]], b[[p]]), gap(a[[q]], b[[q]]),
    sum((a[[q]] < 0.05) != (b[[q]] < 0.05), na.rm = TRUE), sum(is.na(a[[p]]) != is.na(b[[p]]))))
  extra <- setdiff(now$da[[id]], ref$da[[id]])
  if (length(extra)) { e <- now$da[now$da[[id]] %in% extra, ]; counts <- numbers(fixture$object); groups <- fixture$design$group
    n <- vapply(split(seq_along(groups), groups), function(j) vapply(e[[id]], function(k) sum(apply(!is.na(as.matrix(counts[fixture$object@protein_quant_table$Protein.Ids == k, j, drop = FALSE])), 2, any)), numeric(1)), numeric(nrow(e)))
    n <- matrix(n, nrow(e), dimnames = list(NULL, sort(unique(groups))))
    say("   proteins only in the present result: ", length(extra), "; with a p-value ", sum(!is.na(e[[p]])), "; significant ", sum(e[[q]] < 0.05, na.rm = TRUE), "; examples:")
    top <- utils::head(order(e[[p]]), 4L)
    for (i in top) say(sprintf("     %s measured control %d, treated %d: log2FC %.3f p %.3g q %.3g", e[[id]][i], n[i, 1L], n[i, 2L], e[[f]][i], e[[p]][i], e[[q]][i]))
  }
  if (length(setdiff(ref$da[[id]], now$da[[id]]))) say("   proteins missing from the present result: ", length(setdiff(ref$da[[id]], now$da[[id]])))
  invisible(runs)
}

unequal <- build(c(control = 6L, treated = 3L)); equal <- build(c(control = 4L, treated = 4L))
if (quick) { compare("6 against 3 samples, default settings", unequal, "max", figures = TRUE); quit(status = 0) }
say("\n== 2. page methods, all steps with the default settings")
for (m in c("mean", "median", "max")) compare("6 against 3 samples, default settings", unequal, m, figures = m != "median")
for (m in c("mean", "max")) compare("4 against 4 samples, default settings", equal, m, figures = m == "max")
say("\n== 3. other settings, other order, other normalisation")
compare("4 against 4, Protein Intensity Filter not pressed", equal, "max", order = "duplicates")
compare("4 against 4, Protein Intensity Filter not pressed", equal, "mean", order = "duplicates")
compare("4 against 4, Min Replicates 1", equal, "max", intensity = list(min_reps_per_group = 1L))
compare("4 against 4, Min Groups 1", equal, "max", intensity = list(min_groups = 1L))
compare("6 against 3, Duplicate Removal before the Intensity Filter", unequal, "max", order = c("duplicates", "intensity"))
compare("6 against 3, RUV-III manual, k 1", unequal, "max", ruv = "manual")
compare("6 against 3, RUV-III manual, k 1", unequal, "mean", ruv = "manual")
compare("6 against 3, normalisation None", unequal, "max", ruv = "none")
say("\n== 4. methods the page does not offer (accepted from a script or a record)")
for (m in c("sum", "min")) compare("6 against 3 samples, default settings", unequal, m)
say("\nfinished")
