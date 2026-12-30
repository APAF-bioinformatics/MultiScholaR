# Audit: each sample column of the proteomics long table against the values that went in. "DNP" lines.
library(testthat)
test_that("DNP", {
  sets <- list(letters = c("a", "b", "c"), works = c("1h", "24h", "3d"), contain = c("1h", "11h", "21h"), numbers = c("1", "2", "10"), decimal = c("0.5", "1", "5"), mixed = c("KO", "1", "WT1"),
    clash = c("1", "grp_1", "KO"), tail = c("1", "KOgrp_1", "KO"), prefixed = c("1", "2", "group1"), group1 = c("A", "groupA", "KO"))
  s <- c("S10", "S2", "x.1h", "S1", "S 3", "S9", "S11", "S4", "S20"); at <- c(1, 2, 3, 1, 2, 1, 3, 1, 2) # unequal, interleaved: 4, 3, 2
  set.seed(4); y <- matrix(rnorm(30 * 9, 20), 30, dimnames = list(sprintf("P%05d", 1:30), s)); y <- y + rep(at, each = 30); y[cbind(1:9, 1:9)] <- NA
  for (set in names(sets)) for (pairs in list(list(c(2, 1)), list(c(1, 3)), list(c(3, 2)), list(c(2, 1), c(1, 3)))) { g <- sets[[set]]
    d <- data.frame(Run = s, group = g[at], replicates = ave(at, at, FUN = seq_along), stringsAsFactors = FALSE)
    full <- vapply(pairs, function(p) sprintf("%s_vs_%s=group%s-group%s", gsub(".", "_", g[p[1]], fixed = TRUE), gsub(".", "_", g[p[2]], fixed = TRUE), g[p[1]], g[p[2]]), "")
    o <- module_ci_prot_da_object(design = d, protein_quant_table = data.frame(uniprot_acc = rownames(y), y, check.names = FALSE, row.names = NULL))
    r <- tryCatch({ utils::capture.output(v <- suppressWarnings(suppressMessages(differentialAbundanceAnalysis(o, contrasts_tbl = data.frame(contrasts = full, full_format = full), formula_string = "~ 0 + group", da_q_val_thresh = .05, treat_lfc_cutoff = 0)))); v }, error = function(e) gsub("\\s+", " ", conditionMessage(e)))
    head <- paste("DNP", set, "|", paste(full, collapse = " ; "), "|"); if (is.character(r)) { message(head, " ERROR ", substr(r, 1, 200)); next }
    long <- as.data.frame(r$da_proteins_long); value <- grep("^(log2norm|raw)\\.", names(long)); bad <- character(); empty <- 0L
    for (k in value) { n <- names(long)[k]; for (cmp in unique(long$comparison)) { row <- long$comparison == cmp; x <- long[row, k]; id <- long$uniprot_acc[row]
      hit <- s[vapply(s, function(q) isTRUE(all.equal(unname(y[id, q]), x)), logical(1))]
      if (all(is.na(x))) { empty <- empty + 1L; if (!grepl("[0-9]+[.](left|right)$", n)) bad <- c(bad, paste(n, "EMPTY")); next }
      if (length(hit) != 1L) { bad <- c(bad, paste(n, "matches", length(hit))); next }
      num <- unique(long$numerator[row]); den <- unique(long$denominator[row]); grp <- d$group[d$Run == hit]; body <- sub("^(log2norm|raw)[.]", "", n)
      if (grepl("^[0-9]+[.](left|right)$", body)) { want <- if (grepl("left$", body)) num else den; k2 <- as.integer(sub("[.].*", "", body)); if (!identical(sort(d$Run[d$group == want], method = "radix")[k2], hit)) bad <- c(bad, paste(n, "holds", hit, grp)) }
      else if (!identical(body, paste0(hit, ".", grp)) || !grp %in% c(num, den)) bad <- c(bad, paste(n, "holds", hit, grp)) } }
    before <- list(table = data.frame(uniprot_acc = rownames(y), y - 10, check.names = FALSE), id_column = "uniprot_acc"); l <- if (length(full) == 1L && exists("labelProtDaBeforeColumns")) labelProtDaBeforeColumns(long, before, "uniprot_acc")
    bn <- if (!is.null(l)) grep("^log2_before", names(l$table), value = TRUE); bbad <- 0L; for (n in bn) { a <- sub("^log2_before_normalisation", "log2norm", n); if (!isTRUE(all.equal(l$table[[n]], long[[a]] - 10))) bbad <- bbad + 1L }
    message(head, " columns ", length(value), " empty ", empty, " headings ", paste(names(long)[value][1:3], collapse = ","), " | bad: ", paste(unique(bad), collapse = "; "), " | before-columns ", length(bn), " wrong ", bbad, " ", l$reason, " | position digest ", digest::digest(unname(as.list(long[value]))), " other ", digest::digest(as.list(long[-value])),
      " | numerator ", paste(unique(long$numerator), collapse = ","), " | grp_ in: ", paste(names(Filter(function(z) any(grepl("(^|[^A-Za-z])grp_[0-9]|groupgrp_[0-9]", if (is.data.frame(z)) c(names(z), unlist(lapply(z, as.character))) else names(z))), r)), collapse = ",")) }
  expect_true(TRUE) })
