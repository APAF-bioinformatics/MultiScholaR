# Audit probe: stores and records written by an earlier version (run in that version's working copy).
out <- commandArgs(TRUE)[[1L]]; dir.create(out, recursive = TRUE, showWarnings = FALSE); Sys.setenv(NOT_CRAN = "true")
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
n <- 60L
idsOf <- function(kind) { k <- seq_len(n); switch(kind,
  int = as.character(k), big = as.character(c(k[1:50], c(100000, 200000, 1e6, 3e5, 4e5, 5e5, 6e5, 7e5, 8e5, 9e5)) |> format(scientific = FALSE, trim = TRUE)),
  long = paste0("1234567890123456", sprintf("%04d", k)), decimal = sprintf("%d.%d", k, 5L),
  zeros = sprintf("%05d", k), somezero = c("007", as.character(2:n)), lowzero = c(sprintf("%03d", 1:6), as.character(7:n)), text = paste0("F", k)) }
make <- function(kind, class) { set.seed(7L); d <- kit172Design(); g <- d$group
  level <- stats::runif(n, 0, 12); level[1:6] <- -4 # the first six features are the lowest: the filter removes them
  x <- 2^(matrix(level, n, nrow(d)) + matrix(stats::rnorm(n * nrow(d), 0, 0.3), n)); x[8:12, 1:2] <- NA; colnames(x) <- d$Run
  ann <- if (kind %in% c("text", "zeros")) rep_len(c("PC", "PE"), n) else as.character(seq_len(n) + 5000L)
  t <- data.frame(id = idsOf(kind), ann = ann, x, check.names = FALSE); t <- rbind(t, { u <- t[c(20, 30, 40), ]; u$ann <- if (kind %in% c("text", "zeros")) u$ann else as.character(1:3); u[, -(1:2)] <- u[, -(1:2)] * 1.05; u[1, 3] <- NA; u })
  names(t)[1:2] <- if (class == "lipid") c("LipidName", "LipidClass") else c("Metabolite", "Ontology"); rownames(t) <- NULL
  f <- tempfile(fileext = ".tsv"); utils::write.table(t, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  as.data.frame(vroom::vroom(f, delim = "\t", show_col_types = FALSE, altrep = FALSE)) }
objectOf <- function(kind, class) { d <- kit172Design(); a <- list(formula_string = "~ 0 + group"); t <- list(LCMS_Pos = make(kind, class))
  if (class == "lipid") createLipidomicsAssayData(t, d, "LipidName", "LipidClass", "Run", "group", "tech_rep_group", "Unknown", "^IS_", args = list(deAnalysisParameters = a)) else
    createMetaboliteAssayData(t, d, "Metabolite", "Ontology", "Run", "group", "tech_rep_group", "Unknown", "^IS_", args = list(deAnalysisParameters = a)) }
for (class in c("lipid", "metab")) for (kind in c("int", "big", "long", "decimal", "zeros", "somezero", "lowzero", "text")) tryCatch({
  root <- file.path(out, paste(class, kind, sep = "_")); dir.create(root); fx <- kit172Owner(root, objectOf(kind, class), class); b <- kit172Binding(class); o <- fx$owner; cfg <- fx$workflow$config_list
  kit172Quiet({ runWorkflowOmicsReferenceIntensityFilter(b, o, 10, 0.5, cfg); runWorkflowOmicsReferenceDuplicateResolution(b, o, cfg)
    commitWorkflowOmicsStoreStep(o, paste0(b$prefix, "_qc_finalize"), paste0(b$prefix, "_qc_complete"), cfg, "QC complete")
    runWorkflowOmicsReferenceLog2(b, o, 0, cfg); runWorkflowOmicsReferenceBetweenSampleNormalisation(b, o, "cyclicloess", cfg)
    runWorkflowOmicsReferenceCorrelation(b, o, "group", 0.1, cfg)
    runWorkflowOmicsReferenceDaAnalysis(b, o, getWorkflowStateReference(o), list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), kit172Contrasts()) })
  writeWorkflowAnalysisRecord(o, file.path(root, "analysis_record.json"))
  states <- list(); for (s in as.character(unlist(o$getHistory()))) states[[s]] <- tryCatch(as.data.frame(methods::slot(o$getState(s), b$data_slot)[[1L]]), error = function(e) conditionMessage(e))
  saveRDS(list(states = states, paths = fx$paths, source_dir = fx$source_dir), file.path(root, "origin.rds")); closeDIAStateAdapter(o)
  cat("MADE", class, kind, "id", class(states[[2]][[1]]), "| rows", paste(vapply(states, NROW, 1L), collapse = " "), "\n")
}, error = function(e) cat("MAKE-ERROR", class, kind, conditionMessage(e), "\n"))
