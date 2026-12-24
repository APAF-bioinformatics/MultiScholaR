# Audit probe only (never merged): the browser journey on made-up plex tables, and the fit computed again with limma alone.
aipPlexTable <- function(kind) {
  t <- utils::read.delim(ux2TwoPlexTable(), check.names = FALSE); a <- grep("^Abundance: ", names(t))
  name <- sub("^Abundance: F[12]: [^,]+, ", "", names(t)[a])
  ch <- c("126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N")
  if (kind == "confounded") names(t)[a] <- sprintf("Abundance: F%d: %s, %s", ifelse(grepl("^WT", name), 1L, 2L), ch, name)
  if (kind == "lone") names(t)[a[[10L]]] <- sub("F[12]: [^,]+", "F3: 126", names(t)[a[[10L]]])
  if (kind == "someF") names(t)[a[[10L]]] <- "Abundance.131_KO_5"
  if (kind == "ownF") names(t)[a] <- sprintf("Abundance: F%d: %s, %s", seq_along(a), ch, name)
  if (kind == "single") { # ten samples in two plexes and one more plex of which only a reference channel is left
    t[["Abundance: F3: 126, Pool"]] <- rowMeans(t[a], na.rm = TRUE)
  }
  path <- tempfile(paste0(kind, "-"), fileext = ".txt"); utils::write.table(t, path, sep = "\t", row.names = FALSE, quote = FALSE); path
}
aipRefit <- function(run, label) {
  design <- run$design; design <- design[!is.na(design$group) & nzchar(design$group), ]; design$batch <- as.character(design$batch); design$batch[is.na(design$batch)] <- ""; say <- function(...) cat("AIP|", label, " ", paste0(...), "\n", sep = "", file = stderr())
  say("design groups ", paste(design$Run, design$group, design$batch, sep = "/", collapse = " "))
  f <- list.files(run$root, pattern = "[.](tsv|tab|csv|txt)$", recursive = TRUE, full.names = TRUE)
  read <- function(p) tryCatch(suppressWarnings(as.data.frame(vroom::vroom(p, show_col_types = FALSE, .name_repair = "minimal"))), error = function(e) NULL)
  tables <- lapply(stats::setNames(f, f), read); tables <- Filter(function(x) is.data.frame(x) && nrow(x) > 50L, tables)
  wide <- Filter(function(x) all(design$Run %in% names(x)), tables)
  da <- Filter(function(x) any(c("raw_pvalue", "P.Value") %in% names(x)), tables)
  say("wide tables: ", paste(basename(names(wide)), collapse = ", ")); say("result tables: ", paste(basename(names(da)), collapse = ", "))
  for (w in names(wide)) {
    x <- wide[[w]]; id <- names(x)[[which(vapply(x, is.character, NA))[[1L]]]]; m <- as.matrix(x[design$Run]); rownames(m) <- x[[id]]
    storage.mode(m) <- "double"; if (stats::median(m, na.rm = TRUE) > 60) m <- log2(m)
    for (model in c("~ 0 + group", "~ 0 + group + batch")) {
      if (grepl("batch", model) && length(unique(stats::na.omit(design$batch[nzchar(design$batch)]))) < 2L) next
      d <- data.frame(group = factor(design$group), batch = factor(design$batch)); mm <- stats::model.matrix(stats::as.formula(model), d)
      if (qr(mm)$rank < ncol(mm)) { say(basename(w), " ", model, " not full rank"); next }
      fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(m, mm), limma::makeContrasts(groupKO - groupWT, levels = colnames(mm))), trend = TRUE, robust = TRUE)
      # The contrast as a coefficient: limma's contrasts.fit is only approximate for proteins with missing values once batch is in the model.
      d$group <- stats::relevel(d$group, "WT"); exact <- limma::eBayes(limma::lmFit(m, stats::model.matrix(stats::as.formula(sub("0 [+] ", "", model)), d)), trend = TRUE, robust = TRUE)
      say(basename(w), " ", model, " proteins with a missing value ", sum(rowSums(is.na(m)) > 0L))
      p <- exact$p.value[, "groupKO"]; q <- tryCatch(qvalue::qvalue(p)$qvalues, error = function(e) rep(NA, length(p)))
      line <- sprintf("%s [%s] n=%d BH<0.05: %d q<0.05: %d", basename(w), model, length(p), sum(stats::p.adjust(p, "BH") < 0.05, na.rm = TRUE), sum(q < 0.05, na.rm = TRUE))
      for (r in names(da)) {
        y <- da[[r]]; pc <- intersect(c("raw_pvalue", "P.Value"), names(y))[[1L]]
        key <- names(y)[[which.max(vapply(y, function(z) sum(as.character(z) %in% names(p)), 0))]]; i <- match(as.character(y[[key]]), names(p))
        line <- c(line, sprintf("max|dp| to %s %.2g", basename(r), max(abs(y[[pc]] - p[i]), na.rm = TRUE)))
      }
      say(paste(line, collapse = " | "))
    }
  }
}
aipPlex <- function(kind) {
  for (e in parse(testthat::test_path("test-ux-fix2-import-browser.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, globalenv())
  skip_if_no_e2e_browser()
  table <- if (kind %in% c("two", "empty")) ux2TwoPlexTable() else aipPlexTable(kind)
  run <- ux2Analyse(paste0("aip-", kind), table, empty_batch = identical(kind, "empty"))
  e2e_switch_workflow_tab(run$driver, "proteomics", "setup_import"); e2e_wait_for_idle(run$driver, timeout = 60000L)
  cat("AIP|", kind, " page after the analysis: ", ux2Text(run$driver, e2e_input_id("proteomics", "import", "data_summary")), "\n", sep = "", file = stderr())
  aipRefit(run, kind); testthat::expect_true(TRUE)
}
