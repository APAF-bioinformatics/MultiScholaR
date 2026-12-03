# KIT-295 (coordinator ruling 2026-12-03): the design-to-matrix name matching, counts only, for the units a ticket prepares, in the
# redo (no lifecycle run). For each prepared unit with a design file and a counts table: the design's rows, its replicate units, the
# counts table's column names, and how many design samples match them (exact, lowercased, after the leading-zero key of the
# collapse). Names are counted, never written; no value of any table. Usage: Rscript names-check.R <ticket> <dataset args> <out dir>
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
source("docs/qa/workflow-execution/kit/kit-295/k295-cell.R")
source("docs/qa/workflow-execution/kit/kit-295/plan-writer.R")
k295Prelude()
a <- commandArgs(trailingOnly = TRUE)
n <- as.integer(a[[1L]]); extra_s <- a[[2L]]; out <- a[[3L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
root <- normalizePath(".")
env <- msrval::valTicketEnv(file.path(root, K295_KIT, sprintf("kit-%d", n), "prepare.R"))
data_dir <- k295FetchTicket(n)
extra <- list()
if (nzchar(extra_s) && extra_s != "-") {
    for (kv in strsplit(extra_s, ";", fixed = TRUE)[[1L]]) {
        p <- strsplit(kv, "=", fixed = TRUE)[[1L]]
        tok <- strsplit(p[[2L]], ",", fixed = TRUE)[[1L]]
        extra[[p[[1L]]]] <- if (all(grepl("^[0-9]+$", tok))) as.integer(tok) else tok
    }
}
utils::capture.output(prep <- do.call(env$prepareInputs, c(list(data_dir, file.path(k295Tmp(), "val-private", sprintf("names-%d", n))), extra)))
rows <- lapply(names(prep$units), function(u) {
    un <- prep$units[[u]]
    dp <- un$design_path
    cf <- NULL
    for (nm in c("counts", "assay1", "baseline_quant")) if (is.null(cf) && !is.null(un$files[[nm]]) && file.exists(un$files[[nm]])) cf <- un$files[[nm]]
    if (is.null(dp) || !file.exists(dp)) return(data.frame(unit = u, note = "no design file", stringsAsFactors = FALSE))
    des <- utils::read.delim(dp, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
    cols <- if (!is.null(cf) && file.exists(cf)) names(utils::read.delim(cf, nrows = 1L, check.names = FALSE, quote = "")) else character()
    cols <- setdiff(cols, c("GeneID", "GeneName", "feature_id", "assay", "Name", "Symbol", "metabolite", "hmdb", "annotation", "Accession", "accession"))
    ser <- if (length(cols)) k295SchemaCheck(des$sample, cols) else NULL
    cfg <- tryCatch(k295ConfigFor(k295PlanConfig(file.path(root, K295_DIR, "plan-config.tsv")), u), error = function(e) NULL)
    col <- if (length(cols)) k295CollapseDesign(des, cols, if (!is.null(cfg)) cfg$rep_col else "") else des
    ser2 <- if (length(cols)) k295SchemaCheck(col$sample, cols) else NULL
    data.frame(unit = u, design_rows = nrow(des), replicate_units = if ("tech_rep_group" %in% names(des)) length(unique(des$tech_rep_group)) else NA_integer_,
               table_columns = length(cols), matched_exact = ser$matched_exact %||% NA, matched_lowercased = ser$matched_lowercased %||% NA,
               unmatched_design = ser$unmatched_design %||% NA, matched_after_collapse = ser2$matched_lowercased %||% NA,
               unmatched_after_collapse = ser2$unmatched_design %||% NA, unmatched_matrix_after_collapse = ser2$unmatched_matrix %||% NA,
               matrix_source = if (!length(cols)) "none" else if (!is.null(un$files[["counts"]])) "counts" else if (!is.null(un$files[["assay1"]])) "assay1" else "baseline_quant",
               verdict = if (!length(cols)) "a run is needed to know the matrix" else if (isTRUE(ser2$unmatched_design == 0L)) "all design samples match" else "UNMATCHED after the collapse",
               note = "", stringsAsFactors = FALSE)
})
rows <- Filter(Negate(is.null), rows)
k295Write(do.call(rbind, lapply(rows, function(r) { for (m in c("design_rows", "replicate_units", "table_columns", "matched_exact", "matched_lowercased", "unmatched_design",
    "matched_after_collapse", "unmatched_after_collapse", "unmatched_matrix_after_collapse", "matrix_source", "verdict", "note")) if (!m %in% names(r)) r[[m]] <- NA; r })),
    file.path(out, "design-names.tsv"))
