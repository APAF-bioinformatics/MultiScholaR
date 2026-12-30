# Audit: comparisons files with names, read by both importers, then judged by the run's own rule. "NMF" lines.
library(testthat)
test_that("NMF", {
  sets <- list(plain = c("KO", "WT"), three = c("A", "B", "groupA"), four = c("A", "B", "groupA", "groupB"), digits = c("1h", "11h", "grp_1h"), num = c("1", "2", "group1"))
  for (set in names(sets)) { g <- sets[[set]]; d <- data.frame(Run = paste0("S", seq_len(3 * length(g))), group = rep(g, each = 3), stringsAsFactors = FALSE)
    set.seed(3); y <- matrix(rnorm(20 * nrow(d), 20), 20, dimnames = list(sprintf("P%05d", 1:20), d$Run)); y <- y + rep(rep(seq_along(g), each = 3), each = 20)
    for (i in seq_along(g)) for (j in seq_along(g)) if (i != j) {
      bare <- paste0("group", g[i], "-group", g[j]); rows <- list()
      for (form in c("bare", "named")) for (reader in c("prot", "omics")) {
        p <- tempfile(); writeLines(if (form == "named") c("contrasts", paste0("mine=", bare)) else bare, p)
        t <- tryCatch((if (reader == "prot") readProtDesignImportedContrasts else readOmicsDesignImportContrasts)(p, d$group), error = function(e) conditionMessage(e))
        note <- attr(t, "import_note"); attr(t, "import_note") <- NULL
        if (is.character(t)) { rows[[paste(form, reader)]] <- paste("IMPORT REFUSED", t); next }
        s <- daSplitEstimableDesign(d, "~ 0 + group", t$full_format, names = t$friendly_names)
        said <- if (!length(s$contrasts)) "refused at the run" else { o <- module_ci_prot_da_object(design = d, protein_quant_table = data.frame(uniprot_acc = rownames(y), y, row.names = NULL))
          r <- tryCatch({ utils::capture.output(v <- suppressWarnings(suppressMessages(differentialAbundanceAnalysis(o, contrasts_tbl = data.frame(contrasts = t$full_format), formula_string = "~ 0 + group", da_q_val_thresh = .05, treat_lfc_cutoff = 0)))); v }, error = function(e) conditionMessage(e))
          if (is.character(r)) paste("RUN ERROR", substr(r, 1, 120)) else { x <- r$contrasts_results_table; if (!is.data.frame(x)) x <- x[[1]]; fc <- x$logFC[match(rownames(y), x$uniprot_acc)]
            paste(if (max(abs(fc - (rowMeans(y[, d$group == g[i]]) - rowMeans(y[, d$group == g[j]])))) < 1e-8) "right" else "WRONG", unique(as.character(x$comparison))) } }
        rows[[paste(form, reader)]] <- paste(t$friendly_names, "|", said); if (form == "named" && reader == "omics") message("NMF note ", set, " | ", note) }
      for (n in names(rows)) message("NMF ", set, " | ", g[i], " minus ", g[j], " | ", n, " | ", rows[[n]])
      expect_length(unique(unlist(rows)), 1L) } } })
